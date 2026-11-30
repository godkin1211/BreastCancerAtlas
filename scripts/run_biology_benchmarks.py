from __future__ import annotations

from pathlib import Path
import json

from app.main import app
from scripts.inprocess_api_client import InProcessApiClient
from app.core.config import settings


def load_cases() -> list[dict]:
    baseline_path = settings.project_root / "tests" / "baselines" / "accepted_queries.json"
    payload = json.loads(baseline_path.read_text(encoding="utf-8"))
    return payload["cases"]


def _match_exact(rows: list[dict], targets: list[str]) -> list[str]:
    names = {row["name"] for row in rows}
    return [target for target in targets if target in names]


def _match_substrings(rows: list[dict], targets: list[str]) -> list[str]:
    row_names = [row["name"] for row in rows]
    matched: list[str] = []
    for target in targets:
        if any(target.lower() in name.lower() for name in row_names):
            matched.append(target)
    return matched


def _positive_rows(block: dict) -> list[dict]:
    rows = block.get("full_results") or block.get("top_positive", [])
    return [row for row in rows if (row.get("r") or 0) > 0]


def _rows_by_exact(rows: list[dict], targets: list[str]) -> dict[str, dict]:
    lookup = {str(row["name"]).upper(): row for row in rows}
    return {
        target: lookup[target.upper()]
        for target in targets
        if target.upper() in lookup
    }


def _rows_by_substring(rows: list[dict], targets: list[str]) -> dict[str, dict]:
    matched: dict[str, dict] = {}
    for target in targets:
        for row in rows:
            if target.lower() in str(row["name"]).lower():
                matched[target] = row
                break
    return matched


def _max_fdr(rows: dict[str, dict]) -> float | None:
    finite = [
        float(row["fdr"])
        for row in rows.values()
        if row.get("fdr") is not None
    ]
    if not finite:
        return None
    return max(finite)


def evaluate_case(client: InProcessApiClient, case: dict) -> dict:
    response = client.post("/api/v1/analyze/correlation", json=case["request"])
    if response.status_code != 200:
        return {
            "case": case["name"],
            "status_code": response.status_code,
            "passed": False,
            "checks": [],
            "response_text": response.text,
            "warnings": [],
            "confidence": {},
        }

    payload = response.json()
    expectations = case["expectations"]
    result = payload["result"]
    cohort = payload["cohort_definition"]
    patient_support = result.get("patient_dataset_support", {})
    patient_subtype_summary = payload.get("statistics", {}).get("patient_target_subtype_summary", {})

    checks = []

    patient_sample_count = cohort["patient_sample_count"]
    checks.append(
        {
            "name": "patient_sample_floor",
            "passed": patient_sample_count >= expectations.get("patient_sample_floor", 0),
            "observed": patient_sample_count,
            "expected": expectations.get("patient_sample_floor"),
        }
    )

    if "ccle_sample_floor" in expectations:
        ccle_sample_count = cohort["ccle_sample_count"]
        checks.append(
            {
                "name": "ccle_sample_floor",
                "passed": ccle_sample_count >= expectations["ccle_sample_floor"],
                "observed": ccle_sample_count,
                "expected": expectations["ccle_sample_floor"],
            }
        )

    checks.append(
        {
            "name": "target_scoring",
            "passed": payload["method"]["target_scoring"] == expectations["method_target_scoring"],
            "observed": payload["method"]["target_scoring"],
            "expected": expectations["method_target_scoring"],
        }
    )

    for dataset_name, sample_floor in expectations.get("patient_dataset_sample_floors", {}).items():
        support = patient_support.get(dataset_name, {})
        observed = support.get("sample_count")
        checks.append(
            {
                "name": f"{dataset_name.lower()}_patient_sample_floor",
                "passed": observed is not None and observed >= sample_floor,
                "observed": observed,
                "expected": sample_floor,
            }
        )

    gene_matches = _match_exact(result["gene_gene"]["top_positive"], expectations.get("gene_positive_exact", []))
    checks.append(
        {
            "name": "gene_positive_matches",
            "passed": len(gene_matches) >= expectations.get("gene_positive_min_matches", 0),
            "observed": gene_matches,
            "expected": expectations.get("gene_positive_min_matches"),
        }
    )
    gene_match_rows = _rows_by_exact(result["gene_gene"]["top_positive"], gene_matches)
    if "gene_positive_max_matched_fdr" in expectations:
        max_fdr = _max_fdr(gene_match_rows)
        checks.append(
            {
                "name": "gene_positive_max_matched_fdr",
                "passed": bool(gene_match_rows) and max_fdr is not None and max_fdr <= expectations["gene_positive_max_matched_fdr"],
                "observed": max_fdr,
                "expected": expectations["gene_positive_max_matched_fdr"],
            }
        )

    pathway_matches = _match_substrings(
        result["gene_pathway"]["top_positive"],
        expectations.get("pathway_positive_substrings", []),
    )
    checks.append(
        {
            "name": "pathway_positive_matches",
            "passed": len(pathway_matches) >= expectations.get("pathway_positive_min_matches", 0),
            "observed": pathway_matches,
            "expected": expectations.get("pathway_positive_min_matches"),
        }
    )
    pathway_match_rows = _rows_by_substring(result["gene_pathway"]["top_positive"], pathway_matches)
    if "pathway_positive_max_matched_fdr" in expectations:
        max_fdr = _max_fdr(pathway_match_rows)
        checks.append(
            {
                "name": "pathway_positive_max_matched_fdr",
                "passed": bool(pathway_match_rows) and max_fdr is not None and max_fdr <= expectations["pathway_positive_max_matched_fdr"],
                "observed": max_fdr,
                "expected": expectations["pathway_positive_max_matched_fdr"],
            }
        )

    if expectations.get("drug_negative_substrings"):
        drug_matches = _match_substrings(
            result["gene_drug"]["top_negative"],
            expectations["drug_negative_substrings"],
        )
        checks.append(
            {
                "name": "drug_negative_matches",
                "passed": len(drug_matches) >= expectations.get("drug_negative_min_matches", 0),
                "observed": drug_matches,
                "expected": expectations.get("drug_negative_min_matches"),
            }
        )
        drug_match_rows = _rows_by_substring(result["gene_drug"]["top_negative"], drug_matches)
        if "drug_negative_max_matched_fdr" in expectations:
            max_fdr = _max_fdr(drug_match_rows)
            checks.append(
                {
                    "name": "drug_negative_max_matched_fdr",
                    "passed": bool(drug_match_rows) and max_fdr is not None and max_fdr <= expectations["drug_negative_max_matched_fdr"],
                    "observed": max_fdr,
                    "expected": expectations["drug_negative_max_matched_fdr"],
                }
            )

    for dataset_name, support in patient_support.items():
        positive_gene_rows = _positive_rows(support.get("gene_gene", {}))
        positive_pathway_rows = _positive_rows(support.get("gene_pathway", {}))
        if expectations.get("per_dataset_gene_positive_exact"):
            matched = _match_exact(
                positive_gene_rows,
                expectations["per_dataset_gene_positive_exact"],
            )
            checks.append(
                {
                    "name": f"{dataset_name.lower()}_gene_positive_matches",
                    "passed": len(matched) >= expectations.get("per_dataset_gene_positive_min_matches", 0),
                    "observed": matched,
                    "expected": expectations.get("per_dataset_gene_positive_min_matches"),
                }
            )
        if expectations.get("per_dataset_pathway_positive_substrings"):
            matched = _match_substrings(
                positive_pathway_rows,
                expectations["per_dataset_pathway_positive_substrings"],
            )
            checks.append(
                {
                    "name": f"{dataset_name.lower()}_pathway_positive_matches",
                    "passed": len(matched) >= expectations.get("per_dataset_pathway_positive_min_matches", 0),
                    "observed": matched,
                    "expected": expectations.get("per_dataset_pathway_positive_min_matches"),
                }
            )

    for dataset_name, floors in expectations.get("per_dataset_gene_min_r_exact", {}).items():
        support = patient_support.get(dataset_name, {})
        lookup = _rows_by_exact(_positive_rows(support.get("gene_gene", {})), list(floors.keys()))
        for gene_name, minimum_r in floors.items():
            observed = lookup.get(gene_name, {}).get("r")
            checks.append(
                {
                    "name": f"{dataset_name.lower()}_{gene_name.lower()}_min_r",
                    "passed": observed is not None and observed >= minimum_r,
                    "observed": observed,
                    "expected": minimum_r,
                }
            )

    for dataset_name, floors in expectations.get("per_dataset_pathway_min_r_substrings", {}).items():
        support = patient_support.get(dataset_name, {})
        lookup = _rows_by_substring(_positive_rows(support.get("gene_pathway", {})), list(floors.keys()))
        for pathway_name, minimum_r in floors.items():
            observed = lookup.get(pathway_name, {}).get("r")
            checks.append(
                {
                    "name": f"{dataset_name.lower()}_{pathway_name.lower()}_min_r",
                    "passed": observed is not None and observed >= minimum_r,
                    "observed": observed,
                    "expected": minimum_r,
                }
            )

    if expectations.get("replicated_gene_exact"):
        pooled_positive_rows = _positive_rows(result["gene_gene"])
        matched_rows = _rows_by_exact(pooled_positive_rows, expectations["replicated_gene_exact"])
        replicated = [
            name
            for name, row in matched_rows.items()
            if row.get("replication_status") == "replicated"
        ]
        checks.append(
            {
                "name": "replicated_gene_matches",
                "passed": len(replicated) >= expectations.get("replicated_gene_min_matches", 0),
                "observed": replicated,
                "expected": expectations.get("replicated_gene_min_matches"),
            }
        )

    if expectations.get("require_all_patient_target_items_per_dataset"):
        requested_items = payload["statistics"]["patient_target_resolution"]["requested_items"]
        for dataset_name, support in patient_support.items():
            resolved = sorted(support.get("target_resolution", {}).get("resolved_items", []))
            checks.append(
                {
                    "name": f"{dataset_name.lower()}_target_resolution_complete",
                    "passed": sorted(requested_items) == resolved,
                    "observed": resolved,
                    "expected": sorted(requested_items),
                }
            )

    for dataset_name, summary in patient_subtype_summary.items():
        for ordering in expectations.get("per_dataset_subtype_orderings", []):
            higher = ordering["higher"]
            lower = ordering["lower"]
            min_margin = ordering.get("min_margin", 0.0)
            observed = None
            passed = False
            if higher in summary and lower in summary:
                higher_mean = summary[higher]["mean_target_score"]
                lower_mean = summary[lower]["mean_target_score"]
                if higher_mean is not None and lower_mean is not None:
                    observed = higher_mean - lower_mean
                    passed = observed >= min_margin
            checks.append(
                {
                    "name": f"{dataset_name.lower()}_{higher.lower()}_gt_{lower.lower()}",
                    "passed": passed,
                    "observed": observed,
                    "expected": min_margin,
                }
            )

    return {
        "case": case["name"],
        "status_code": response.status_code,
        "passed": response.status_code == 200 and all(check["passed"] for check in checks),
        "checks": checks,
        "warnings": payload.get("warnings", []),
        "confidence": {
            "gene_gene": result["gene_gene"]["confidence"],
            "gene_pathway": result["gene_pathway"]["confidence"],
            "gene_drug": result["gene_drug"]["confidence"],
        },
    }


def main() -> None:
    cases = load_cases()
    with InProcessApiClient(app) as client:
        report = {
            "cases": [evaluate_case(client, case) for case in cases],
        }

    report["passed"] = all(case["passed"] for case in report["cases"])
    output = settings.processed_dir / "biology_benchmark_report.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"Wrote {output}")
    print(json.dumps({"passed": report["passed"], "case_count": len(report["cases"])}, indent=2))


if __name__ == "__main__":
    main()
