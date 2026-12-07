"""Reproduce the METABRIC / PRISM review case. Run with python -m scripts.verify_pairwise_spearman."""
import argparse
import hashlib
import json
import platform

import numpy as np
import pandas as pd
import scipy
from scipy.stats import false_discovery_control, spearmanr, t

from app.core.config import settings
from app.services.analysis import analysis_service as analysis
from app.services.gene_set import gene_set_analysis_service as sets

GENES = ["ESR1", "PGR", "FOXA1"]
ATOL = 1e-10


def compare(actual, reference):
    np.testing.assert_allclose(actual, reference, atol=ATOL, rtol=0, equal_nan=True)
    return float(np.nanmax(np.abs(np.asarray(actual) - np.asarray(reference))))


def reference_pairs(frame, targets, minimum):
    """Independent scalar SciPy reference, including feature-specific sample counts."""
    records = []
    for name in frame:
        x = frame[name].to_numpy()
        for gene in GENES:
            y = targets[gene].to_numpy()
            keep = np.isfinite(x) & np.isfinite(y)
            a, b = x[keep], y[keep]
            n = len(a)
            rho = p = np.nan
            if n >= minimum and a.min() != a.max() and b.min() != b.max():
                rho, p = spearmanr(a, b)
                # Match the platform's documented numerical cap for the asymptotic t test.
                if abs(rho) > .999999:
                    rc = .999999
                    p = 2 * t.sf(rc * np.sqrt((n - 2) / (1 - rc**2)), n - 2)
            records.append((name, gene, n, rho, p))
    return pd.DataFrame(records, columns=["feature", "query", "n", "rho", "p"])


def verify(output_dir):
    context = analysis._build_patient_context(datasets=["METABRIC"], subtype="All",
                                               mutation_filters={}, stage_filters={}, target_modality="gene_expression")
    matrix = context["expression"]
    candidates = matrix.drop(columns=GENES)
    met = reference_pairs(candidates, matrix[GENES], 5)
    actual, counts = sets._feature_target_correlations(matrix, GENES)
    met["computed_rho"] = actual.loc[candidates.columns, GENES].to_numpy().ravel()
    np.testing.assert_array_equal(counts.loc[candidates.columns, GENES].to_numpy().ravel(), met.n)
    met_error = compare(met.computed_rho, met.rho)
    if len(met) != 61146 or met.rho.notna().sum() != 61146:
        raise ValueError("Unexpected METABRIC comparison count")
    supported = met[met.rho >= .30].groupby("feature", sort=True).rho.agg(["count", "mean", "max"])
    expected = supported[supported["count"] >= 2].sort_values(["count", "mean", "max"], ascending=False)
    shared = sets._similarity_payload(matrix=matrix, resolved=GENES, target_modality="gene_expression",
                                      max_clusters=6, similar_limit=12)["similar_features"]["shared_results"]
    np.testing.assert_array_equal([v["name"] for v in shared], expected.index[:12])

    cells = analysis._build_cellline_context(subtype="All", apply_subtype_filter=False)
    drugs = cells["drug_sensitivity"]
    targets = cells["expression"].loc[drugs.index, GENES]
    ref = reference_pairs(drugs, targets, 3)
    valid = ref.loc[ref.rho.notna()].copy()
    valid["fdr"] = valid.groupby("query").p.transform(lambda p: false_discovery_control(p))
    frames = []
    for gene in GENES:
        values = analysis._correlate_matrix(matrix=drugs, target=targets[gene], method="spearman", entity_type="drug")
        frames.append(values.rename(columns={"name": "feature"}).assign(query=gene))
    joined = valid.merge(pd.concat(frames), on=["feature", "query"], how="outer",
                         validate="one_to_one", indicator=True, suffixes=("_ref", "_app"))
    if len(joined) != 4635 or not joined._merge.eq("both").all():
        raise ValueError("Unexpected PRISM eligibility or test count")
    np.testing.assert_array_equal(joined.n_ref, joined.n_app)
    errors = {k: compare(joined[a], joined[b]) for k, a, b in [
        ("rho", "r", "rho"), ("p", "p_value", "p"), ("fdr", "fdr_app", "fdr_ref")]}
    hits = valid[valid.rho <= -.30].assign(significant=lambda f: f.fdr <= .10)
    ranking = hits.groupby("feature").agg(n=("query", "size"), q_hits=("significant", "sum"), median=("rho", "median"))
    ranking = ranking[ranking.n >= 2].sort_values(["n", "q_hits", "median"], ascending=[False, False, True])
    actual_hits = sets._shared_drug_sensitivity_payload(resolved=GENES, target_modality="gene_expression",
                                                        ccle_subtype="All", minimum=2, limit=len(drugs.columns))
    np.testing.assert_array_equal([v["drug_name"] for v in actual_hits["results"]], ranking.index)
    files = ["metabric_expression", "metabric_clinical", "ccle_expression", "ccle_drug_sensitivity", "ccle_metadata"]
    hashes = {}
    for name in files:
        with (settings.processed_dir / "parquet" / (name + ".parquet")).open("rb") as handle:
            hashes[name + ".parquet"] = hashlib.file_digest(handle, "sha256").hexdigest()
    report = dict(status="passed", queries=GENES, subtype="All", mutation_filters={}, stage_filters={},
                  modality="gene_expression", absolute_tolerance=ATOL, python=platform.python_version(),
                  numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__, input_sha256=hashes,
                  metabric=dict(samples=len(matrix), features=matrix.shape[1], valid_pairs=len(met),
                                max_abs_rho_error=met_error, total_shared=len(expected), top12=list(expected.index[:12])),
                  prism=dict(cell_lines=len(drugs), drugs=drugs.shape[1], attempted=len(ref), valid=len(valid),
                             valid_per_query=valid.groupby("query").size().to_dict(), max_abs_errors=errors,
                             total_shared=len(ranking), top20=list(ranking.index[:20])))
    output_dir.mkdir(parents=True, exist_ok=True)
    met.to_csv(output_dir / "metabric-pairs.csv", index=False)
    joined.drop(columns="_merge").to_csv(output_dir / "prism-valid.csv", index=False)
    expected.to_csv(output_dir / "metabric-shared.csv")
    ranking.to_csv(output_dir / "prism-shared.csv")
    (output_dir / "validation.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    from pathlib import Path
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", required=True, type=Path)
    verify(parser.parse_args().output_dir)
