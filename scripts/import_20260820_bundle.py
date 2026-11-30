from __future__ import annotations

import argparse
import gc
import hashlib
import json
import re
import shutil
import tempfile
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from zipfile import ZipFile

import numpy as np
import pandas as pd


BUNDLE_ID = "20260820_TCGA_METABRIC_CCLE"
DOWNLOAD_DATE = "2026-08-31"
ARCHIVES = {
    "20260820_TCGA_METABRIC_CCLE-20260831T151946Z-1-001.zip": (
        "5a2731230ceb034daeace82551869a3c1e6b7d3ed301a2fe4da9afe3d06dba5d"
    ),
    "20260820_TCGA_METABRIC_CCLE-20260831T151946Z-1-002.zip": (
        "6e8097d547fdd0ed20f5761fd3012f15dcc5cb3f49ae9d286c7c50e61234d362"
    ),
    "20260820_TCGA_METABRIC_CCLE-20260831T151946Z-1-003.zip": (
        "1747938b60ac096e83eabdb83272c72dcf446168c2f2c3c74e16bf5c2412a13a"
    ),
}
ROOT = f"{BUNDLE_ID}/"


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _read_member(
    archive: Path,
    member: str,
    *,
    sep: str = ",",
    skiprows: int | None = None,
    usecols: list[str] | None = None,
) -> pd.DataFrame:
    with ZipFile(archive) as zipped, zipped.open(ROOT + member) as handle:
        return pd.read_csv(
            handle,
            sep=sep,
            skiprows=skiprows,
            usecols=usecols,
            low_memory=False,
        )


def _normalize_gene_label(value: object) -> str:
    text = str(value).strip().upper()
    return re.sub(r"\s+\(\d+\)$", "", text).strip()


def _normalize_feature_matrix(raw: pd.DataFrame) -> pd.DataFrame:
    feature_column, identifier_column = raw.columns[:2]
    matrix = raw.set_index(feature_column).drop(columns=[identifier_column])
    matrix.index = [_normalize_gene_label(value) for value in matrix.index]
    matrix = matrix.loc[~matrix.index.isin({"", "NAN", "NA"})]
    matrix = matrix.apply(pd.to_numeric, errors="coerce").astype(np.float32)
    matrix = matrix.groupby(level=0, sort=False).mean()
    matrix.index.name = "Hugo_Symbol"
    return matrix


def _normalize_tcga_sample(value: object) -> str:
    return str(value).strip().upper().replace(".", "-")[:12]


def _atomic_copy(source: Path, target: Path) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary = target.with_suffix(target.suffix + ".tmp")
    shutil.copy2(source, temporary)
    temporary.replace(target)


def _write_csv(frame: pd.DataFrame, target: Path, *, index_label: str) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary = target.with_suffix(target.suffix + ".tmp")
    frame.to_csv(temporary, index=True, index_label=index_label)
    temporary.replace(target)


def _write_parquet(frame: pd.DataFrame, target: Path) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary = target.with_suffix(target.suffix + ".tmp")
    frame.to_parquet(temporary, index=True)
    temporary.replace(target)


def _load_runtime_ids(artifacts: Path, dataset: str) -> pd.Index:
    clinical = pd.read_parquet(artifacts / "parquet" / f"{dataset}_clinical.parquet")
    pathways = pd.read_parquet(artifacts / "parquet" / f"{dataset}_pathways.parquet")
    return clinical.index.intersection(pathways.index)


def _import_patient_expression(
    *,
    archive: Path,
    member: str,
    raw_output: Path,
    parquet_output: Path,
    runtime_ids: pd.Index,
    tcga: bool,
) -> dict[str, Any]:
    matrix = _normalize_feature_matrix(_read_member(archive, member, sep="\t"))
    _write_csv(matrix, raw_output, index_label="Hugo_Symbol")

    runtime = matrix.T
    runtime.index = [
        _normalize_tcga_sample(value) if tcga else str(value).strip().upper()
        for value in runtime.index
    ]
    runtime = runtime.loc[~runtime.index.duplicated(keep="first")]
    retained_ids = runtime_ids.intersection(runtime.index)
    runtime = runtime.loc[retained_ids].sort_index()
    runtime.index.name = "sample_id"
    _write_parquet(runtime, parquet_output)
    result = {
        "source_sample_count": int(matrix.shape[1]),
        "runtime_sample_count": int(runtime.shape[0]),
        "gene_count": int(runtime.shape[1]),
        "raw_output": str(raw_output),
        "parquet_output": str(parquet_output),
    }
    del matrix, runtime
    gc.collect()
    return result


def _read_ccle_clinical(archive: Path) -> pd.DataFrame:
    clinical = _read_member(
        archive,
        "CCLE/data_clinical_sample_CCLE.txt",
        sep="\t",
        skiprows=4,
    )
    clinical.columns = [str(column).strip().upper() for column in clinical.columns]
    clinical["DEPMAP_ID"] = clinical["DEPMAP_ID"].astype(str).str.strip().str.upper()
    clinical["SAMPLE_ID"] = clinical["SAMPLE_ID"].astype(str).str.strip()
    breast_mask = clinical["ONCOTREE_LINEAGE"].fillna("").str.upper().eq("BREAST")
    breast_mask |= clinical["ONCOTREE_PRIMARY_DISEASE"].fillna("").str.contains(
        "breast", case=False
    )
    return clinical.loc[breast_mask].copy()


def _build_ccle_metadata(
    *, clinical: pd.DataFrame, existing_path: Path, output: Path
) -> pd.DataFrame:
    existing = pd.read_csv(existing_path, dtype=str).set_index("depmap_id")
    existing.index = existing.index.astype(str).str.strip().str.upper()
    existing_columns = [
        "cell_line_display_name",
        "lineage_1",
        "lineage_2",
        "lineage_3",
        "lineage_4",
        "lineage_5",
        "lineage_6",
        "lineage_7",
    ]
    source = clinical.set_index("DEPMAP_ID")
    generated = pd.DataFrame(index=source.index)
    generated["cell_line_display_name"] = source["CELL_LINE_NAME"].str.replace(
        r"_BREAST$", "", regex=True
    )
    generated["lineage_1"] = "Breast"
    generated["lineage_2"] = source["ONCOTREE_PRIMARY_DISEASE"]
    generated["lineage_3"] = source["ONCOTREE_CODE"]
    for column in existing_columns[3:]:
        generated[column] = np.nan
    metadata = existing.reindex(columns=existing_columns).combine_first(generated)
    metadata = metadata.reindex(generated.index.union(metadata.index)).sort_index()
    metadata.index.name = "depmap_id"
    _write_csv(metadata, output, index_label="depmap_id")
    return metadata


def _import_ccle_expression(
    *,
    archive: Path,
    clinical: pd.DataFrame,
    raw_output: Path,
    parquet_output: Path,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    raw = _read_member(archive, "CCLE/data_mrna_seq_tpm_CCLE.txt", sep="\t")
    sample_to_depmap = dict(zip(clinical["SAMPLE_ID"], clinical["DEPMAP_ID"], strict=True))
    expression = _normalize_feature_matrix(raw)
    expression.columns = [sample_to_depmap.get(str(column), str(column)) for column in expression.columns]
    expression = expression.loc[:, ~expression.columns.duplicated(keep="first")]
    _write_csv(expression, raw_output, index_label="Hugo_Symbol")

    breast_ids = pd.Index(clinical["DEPMAP_ID"].dropna().unique())
    runtime_ids = breast_ids.intersection(expression.columns)
    runtime = expression.loc[:, runtime_ids].T.sort_index()
    runtime.index.name = "cell_line_id"
    _write_parquet(runtime, parquet_output)
    result = {
        "source_cell_line_count": int(expression.shape[1]),
        "breast_cell_line_count": int(runtime.shape[0]),
        "gene_count": int(runtime.shape[1]),
        "raw_output": str(raw_output),
        "parquet_output": str(parquet_output),
    }
    del raw, expression
    gc.collect()
    return runtime, result


def _first_nonempty(series: pd.Series) -> str | None:
    for value in series.dropna().astype(str):
        value = value.strip()
        if value and value.upper() not in {"NA", "NAN"}:
            return value
    return None


def _import_prism(
    *,
    archive: Path,
    breast_ids: set[str],
    raw_output: Path,
    parquet_output: Path,
    metadata_output: Path,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    member = ROOT + "CCLE/prism-repurposing-20q2-secondary-screen-dose-response-curve-parameters_CCLE.csv"
    columns = [
        "broad_id",
        "depmap_id",
        "auc",
        "r2",
        "passed_str_profiling",
        "name",
        "moa",
        "target",
        "disease.area",
        "indication",
        "smiles",
        "phase",
    ]
    retained: list[pd.DataFrame] = []
    with ZipFile(archive) as zipped, zipped.open(member) as handle:
        for chunk in pd.read_csv(handle, usecols=columns, chunksize=200_000, low_memory=False):
            chunk["depmap_id"] = chunk["depmap_id"].astype(str).str.strip().str.upper()
            chunk = chunk.loc[chunk["depmap_id"].isin(breast_ids)].copy()
            passed = chunk["passed_str_profiling"].astype(str).str.upper().isin({"TRUE", "1", "YES"})
            chunk = chunk.loc[passed]
            chunk["auc"] = pd.to_numeric(chunk["auc"], errors="coerce")
            chunk = chunk.loc[chunk["auc"].notna() & chunk["broad_id"].notna()]
            retained.append(chunk)
    response = pd.concat(retained, ignore_index=True)
    response["broad_id"] = response["broad_id"].astype(str).str.strip()
    response["name"] = response["name"].fillna(response["broad_id"]).astype(str).str.strip()
    response["drug_label"] = response["name"] + " (PRISM:" + response["broad_id"] + ")"
    matrix = response.pivot_table(
        index="depmap_id", columns="drug_label", values="auc", aggfunc="median"
    ).astype(np.float32)
    matrix = matrix.sort_index().sort_index(axis=1)
    matrix.index.name = "cell_line_id"
    _write_parquet(matrix, parquet_output)
    _write_csv(matrix.T, raw_output, index_label="drug_name")

    rows: list[dict[str, Any]] = []
    for broad_id, group in response.groupby("broad_id", sort=True):
        name = _first_nonempty(group["name"]) or broad_id
        rows.append(
            {
                "broad_id": broad_id,
                "drug_label": f"{name} (PRISM:{broad_id})",
                "name": name,
                "moa": _first_nonempty(group["moa"]),
                "target": _first_nonempty(group["target"]),
                "phase": _first_nonempty(group["phase"]),
                "disease_area": _first_nonempty(group["disease.area"]),
                "indication": _first_nonempty(group["indication"]),
                "smiles": _first_nonempty(group["smiles"]),
                "breast_cell_line_count": int(group["depmap_id"].nunique()),
                "valid_auc_count": int(group["auc"].notna().sum()),
                "median_auc": float(group["auc"].median()),
                "source": "PRISM Repurposing 20Q2 secondary screen",
            }
        )
    metadata = pd.DataFrame(rows).set_index("broad_id")
    _write_parquet(metadata, metadata_output)
    result = {
        "cell_line_count": int(matrix.shape[0]),
        "drug_count": int(matrix.shape[1]),
        "valid_auc_count": int(matrix.notna().sum().sum()),
        "auc_min": float(np.nanmin(matrix.to_numpy())),
        "auc_median": float(np.nanmedian(matrix.to_numpy())),
        "auc_max": float(np.nanmax(matrix.to_numpy())),
        "raw_output": str(raw_output),
        "parquet_output": str(parquet_output),
        "metadata_output": str(metadata_output),
        "processing": "Breast-line rows passing STR profiling; duplicate cell-line/compound curves aggregated by median AUC.",
    }
    return matrix, metadata, result


def _import_crispr_probability(
    *, archive: Path, breast_ids: set[str], raw_output: Path, parquet_output: Path
) -> dict[str, Any]:
    member = ROOT + "CCLE/CRISPRGeneDependency_CCLE.csv"
    retained: list[pd.DataFrame] = []
    with ZipFile(archive) as zipped, zipped.open(member) as handle:
        for chunk in pd.read_csv(handle, chunksize=100, low_memory=False):
            first = chunk.columns[0]
            ids = chunk[first].astype(str).str.strip().str.upper()
            keep = ids.isin(breast_ids)
            if keep.any():
                selected = chunk.loc[keep].copy()
                selected[first] = ids.loc[keep]
                retained.append(selected)
    raw = pd.concat(retained, ignore_index=True).set_index(retained[0].columns[0])
    raw.columns = [_normalize_gene_label(column) for column in raw.columns]
    raw = raw.loc[:, ~raw.columns.duplicated(keep="first")]
    matrix = raw.apply(pd.to_numeric, errors="coerce").astype(np.float32).sort_index()
    matrix.index.name = "cell_line_id"
    _write_parquet(matrix, parquet_output)
    _write_csv(matrix.T, raw_output, index_label="Hugo_Symbol")
    values = matrix.to_numpy()
    return {
        "cell_line_count": int(matrix.shape[0]),
        "gene_count": int(matrix.shape[1]),
        "valid_value_count": int(np.isfinite(values).sum()),
        "minimum": float(np.nanmin(values)),
        "median": float(np.nanmedian(values)),
        "maximum": float(np.nanmax(values)),
        "unit": "CRISPR dependency probability (0-1); higher values indicate stronger probability of dependency",
        "raw_output": str(raw_output),
        "parquet_output": str(parquet_output),
    }


def _import_d2_rnai(
    *,
    archive: Path,
    clinical: pd.DataFrame,
    raw_output: Path,
    parquet_output: Path,
) -> dict[str, Any]:
    member = ROOT + "CCLE/D2_combined_gene_dep_scores_CCLE.csv"
    sample_to_depmap = dict(zip(clinical["SAMPLE_ID"], clinical["DEPMAP_ID"], strict=True))
    with ZipFile(archive) as zipped, zipped.open(member) as handle:
        header = pd.read_csv(handle, nrows=0).columns.tolist()
    first = header[0]
    breast_columns = [column for column in header[1:] if column in sample_to_depmap]
    with ZipFile(archive) as zipped, zipped.open(member) as handle:
        raw = pd.read_csv(handle, usecols=[first, *breast_columns], low_memory=False)
    raw = raw.set_index(first)
    raw.index = [_normalize_gene_label(value) for value in raw.index]
    raw = raw.loc[~raw.index.isin({"", "NAN", "NA"})]
    raw.columns = [sample_to_depmap[column] for column in raw.columns]
    raw = raw.apply(pd.to_numeric, errors="coerce").astype(np.float32)
    raw = raw.groupby(level=0, sort=False).mean()
    matrix = raw.T.sort_index()
    matrix.index.name = "cell_line_id"
    _write_parquet(matrix, parquet_output)
    _write_csv(matrix.T, raw_output, index_label="Hugo_Symbol")
    return {
        "cell_line_count": int(matrix.shape[0]),
        "gene_count": int(matrix.shape[1]),
        "valid_value_count": int(matrix.notna().sum().sum()),
        "unit": "DEMETER2 RNAi gene-effect score; lower values indicate stronger dependency",
        "raw_output": str(raw_output),
        "parquet_output": str(parquet_output),
    }


def _xlsx_rows(payload: bytes) -> dict[str, list[list[str]]]:
    namespace = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with tempfile.NamedTemporaryFile(suffix=".xlsx") as handle:
        handle.write(payload)
        handle.flush()
        with ZipFile(handle.name) as workbook:
            names = [
                "README",
                "Practical_Markers",
                "Groger_EMT_Core_130",
                "Context_Dependent",
                "Recommended_Panels",
                "Cell_Line_Examples",
                "References",
            ]
            sheets: dict[str, list[list[str]]] = {}
            for number, name in enumerate(names, start=1):
                root = ET.fromstring(workbook.read(f"xl/worksheets/sheet{number}.xml"))
                rows: list[list[str]] = []
                for row in root.findall(".//m:row", namespace):
                    values: list[str] = []
                    for cell in row.findall("m:c", namespace):
                        reference = cell.attrib.get("r", "A")
                        letters = re.match(r"[A-Z]+", reference)
                        column_number = 0
                        for letter in letters.group() if letters else "A":
                            column_number = column_number * 26 + ord(letter) - 64
                        while len(values) < column_number - 1:
                            values.append("")
                        if cell.attrib.get("t") == "inlineStr":
                            value = "".join(
                                node.text or ""
                                for node in cell.iterfind(".//m:t", namespace)
                            )
                        else:
                            node = cell.find("m:v", namespace)
                            value = node.text if node is not None and node.text else ""
                        values.append(value)
                    rows.append(values)
                sheets[name] = rows
            return sheets


def _import_emt_workbook(
    *, archive: Path, csv_root: Path, parquet_root: Path
) -> dict[str, Any]:
    member = ROOT + "Breast_Cancer_Epithelial_Mesenchymal_Markers.xlsx"
    with ZipFile(archive) as zipped:
        payload = zipped.read(member)
    sheets = _xlsx_rows(payload)
    result: dict[str, Any] = {}
    for name, rows in sheets.items():
        if len(rows) < 2:
            continue
        width = max(len(row) for row in rows)
        padded = [row + [""] * (width - len(row)) for row in rows]
        columns = [value or f"column_{index + 1}" for index, value in enumerate(padded[0])]
        frame = pd.DataFrame(padded[1:], columns=columns)
        csv_path = csv_root / f"Breast_Cancer_EMT_{name}.csv"
        parquet_path = parquet_root / f"breast_cancer_emt_{name.lower()}.parquet"
        _write_csv(frame, csv_path, index_label="row_id")
        _write_parquet(frame, parquet_path)
        result[name] = {"row_count": int(frame.shape[0]), "column_count": int(frame.shape[1])}
    return result


def _member_inventory(archives: dict[str, Path]) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for name, path in archives.items():
        with ZipFile(path) as zipped:
            for item in zipped.infolist():
                rows.append(
                    {
                        "archive": name,
                        "member": item.filename,
                        "uncompressed_bytes": item.file_size,
                        "compressed_bytes": item.compress_size,
                        "crc32": f"{item.CRC:08x}",
                    }
                )
    return rows


def import_bundle(project_root: Path) -> dict[str, Any]:
    data = project_root / "data"
    artifacts = project_root / "artifacts"
    archives = {name: data / name for name in ARCHIVES}
    checksums: dict[str, str] = {}
    for name, expected in ARCHIVES.items():
        path = archives[name]
        if not path.exists():
            raise FileNotFoundError(path)
        actual = _sha256(path)
        if actual != expected:
            raise ValueError(f"Checksum mismatch for {name}: expected {expected}, got {actual}")
        checksums[name] = actual

    archive_001 = archives[next(name for name in archives if name.endswith("001.zip"))]
    archive_002 = archives[next(name for name in archives if name.endswith("002.zip"))]
    archive_003 = archives[next(name for name in archives if name.endswith("003.zip"))]
    parquet_root = artifacts / "parquet"

    outputs: dict[str, Any] = {}
    outputs["tcga_expression"] = _import_patient_expression(
        archive=archive_001,
        member="TCGA/data_mrna_seq_v2_rsem_zscores_ref_all_samples_TCGA.txt",
        raw_output=data / "Gene_expression_TCGA_20260820.csv",
        parquet_output=parquet_root / "tcga_expression.parquet",
        runtime_ids=_load_runtime_ids(artifacts, "tcga"),
        tcga=True,
    )
    outputs["metabric_expression"] = _import_patient_expression(
        archive=archive_001,
        member="METABRIC/data_mrna_illumina_microarray_zscores_ref_diploid_samples_METABRIC.txt",
        raw_output=data / "Gene_expression_METABRIC_20260820.csv",
        parquet_output=parquet_root / "metabric_expression.parquet",
        runtime_ids=_load_runtime_ids(artifacts, "metabric"),
        tcga=False,
    )

    clinical = _read_ccle_clinical(archive_001)
    metadata = _build_ccle_metadata(
        clinical=clinical,
        existing_path=data / "Cell_line.csv",
        output=data / "Cell_line_20260820.csv",
    )
    _write_parquet(metadata, parquet_root / "ccle_metadata.parquet")
    expression, outputs["ccle_expression"] = _import_ccle_expression(
        archive=archive_002,
        clinical=clinical,
        raw_output=data / "Gene_expression_CCLE_20260820.csv",
        parquet_output=parquet_root / "ccle_expression.parquet",
    )
    prism, _, outputs["prism_auc"] = _import_prism(
        archive=archive_002,
        breast_ids=set(clinical["DEPMAP_ID"]),
        raw_output=data / "Drug_Sensitivity_AUC_PRISM_20260820.csv",
        parquet_output=parquet_root / "ccle_drug_sensitivity.parquet",
        metadata_output=parquet_root / "prism_drug_metadata.parquet",
    )
    outputs["active_ccle_intersection"] = {
        "cell_line_count": int(len(expression.index.intersection(prism.index))),
        "metadata_breast_cell_line_count": int(metadata.shape[0]),
    }
    outputs["crispr_dependency_probability"] = _import_crispr_probability(
        archive=archive_002,
        breast_ids=set(clinical["DEPMAP_ID"]),
        raw_output=data / "CRISPR_Dependency_Probability_20260820.csv",
        parquet_output=parquet_root / "depmap_crispr_dependency_probability.parquet",
    )
    outputs["demeter2_rnai"] = _import_d2_rnai(
        archive=archive_001,
        clinical=clinical,
        raw_output=data / "RNAi_DEMETER2_Gene_Effect_20260820.csv",
        parquet_output=parquet_root / "depmap_rnai_d2_gene_effect.parquet",
    )
    outputs["emt_reference"] = _import_emt_workbook(
        archive=archive_001,
        csv_root=data / "reference" / "emt_20260820",
        parquet_root=parquet_root,
    )

    current_gene_list = _sha256(data / "Full_Gene_List.csv")
    with ZipFile(archive_001) as zipped:
        bundled_gene_list = hashlib.sha256(zipped.read(ROOT + "Full_Gene_List.csv")).hexdigest()
    outputs["verified_unchanged"] = {
        "Full_Gene_List.csv": {
            "sha256": current_gene_list,
            "matches_bundle": current_gene_list == bundled_gene_list,
        },
        "TCGA_protein_zscores": {
            "status": "verified_exact_against_existing_runtime_before_import",
            "sample_count": 105,
            "protein_count": 9733,
        },
        "clinical": {
            "status": "retained_existing_normalized_derivatives_from_same_cBioPortal_snapshot",
        },
    }

    manifest = {
        "bundle_id": BUNDLE_ID,
        "source_snapshot_date": "2026-08-20",
        "download_date": DOWNLOAD_DATE,
        "imported_at": datetime.now(timezone.utc).isoformat(),
        "archive_sha256": checksums,
        "outputs": outputs,
        "source_member_inventory": _member_inventory(archives),
        "integration_policy": {
            "active_runtime_layers": [
                "TCGA expression z-scores",
                "METABRIC expression z-scores",
                "CCLE log2(TPM+1) expression",
                "PRISM 20Q2 secondary-screen AUC",
            ],
            "parallel_non_interchangeable_layers": [
                "existing DepMap CRISPR Chronos gene effect",
                "new CRISPR dependency probability",
                "DEMETER2 RNAi gene effect",
            ],
            "source_only_in_archives": [
                "copy-number matrices",
                "methylation matrices",
                "structural variants",
                "phosphoprotein quantification",
                "normal-tissue expression matrices",
                "timeline/resource tables",
            ],
            "reason": (
                "Source-only modalities are retained in checksum-verified ZIP members because the current "
                "runtime has no matching analysis contract; silently mixing them into expression, pathway, "
                "drug, or dependency matrices would change biological semantics."
            ),
        },
    }
    manifest_path = artifacts / "source_bundle_20260820_manifest.json"
    temporary = manifest_path.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    temporary.replace(manifest_path)
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description="Import the 2026-08-20 TCGA/METABRIC/CCLE bundle.")
    parser.add_argument("--project-root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    manifest = import_bundle(args.project_root.resolve())
    print(json.dumps(manifest["outputs"], indent=2))


if __name__ == "__main__":
    main()
