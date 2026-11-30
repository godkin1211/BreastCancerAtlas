from __future__ import annotations

from dataclasses import asdict
from pathlib import Path
import json
import logging
import re

import numpy as np
import pandas as pd

from app.core.config import settings
from app.services.catalog import CellLineCatalog, PatientDataset, RuntimeCatalog


logger = logging.getLogger(__name__)

ENCODINGS = ("utf-8-sig", "utf-8", "latin1", "cp1252", "cp950")

TCGA_SUBTYPE_MAP = {
    "BRCA_LUMA": "LumA",
    "BRCA_LUMB": "LumB",
    "BRCA_HER2": "HER2",
    "BRCA_BASAL": "Basal-like",
    "BRCA_NORMAL": "Normal",
}

METABRIC_SUBTYPE_MAP = {
    "LUMA": "LumA",
    "LUMB": "LumB",
    "HER2": "HER2",
    "BASAL": "Basal-like",
    "NORMAL": "Normal",
}

UNASSIGNED_SUBTYPE = "Unassigned/Unknown"
CANONICAL_SUBTYPES = ["LumA", "LumB", "HER2", "Basal-like", "Normal", UNASSIGNED_SUBTYPE]
STAGE_ORDER = ["Stage 0", "Stage I", "Stage II", "Stage III", "Stage IV"]
T_STAGE_ORDER = ["T0", "T1", "T2", "T3", "T4"]
N_STAGE_ORDER = ["N0", "N1", "N2", "N3"]
M_STAGE_ORDER = ["M0", "M1"]

TP53_VARIANT_TYPE_FIELD = "TP53_VARIANT_TYPE"
TP53_FUNCTIONAL_EFFECT_FIELD = "TP53_FUNCTIONAL_EFFECT"
TP53_FILTER_FIELDS = (
    "TP53",
    TP53_VARIANT_TYPE_FIELD,
    TP53_FUNCTIONAL_EFFECT_FIELD,
)
TP53_FILTER_VALUE_ORDER = {
    "TP53": ["MUT", "WT"],
    TP53_VARIANT_TYPE_FIELD: [
        "Missense mutation",
        "Nonsense mutation",
        "Frameshift mutation",
        "Splice-site mutation",
        "In-frame indel",
        "Splice-region variant",
        "Silent mutation",
        "UTR / non-coding variant",
        "Other / unclassified variant",
    ],
    TP53_FUNCTIONAL_EFFECT_FIELD: [
        "Predicted protein-altering",
        "Predicted loss-of-function",
        "Other predicted protein-altering",
        "Non-protein-altering",
        "Uncertain functional effect",
    ],
}


def validate_tp53_mutation_filters(mutation_filters: dict[str, str]) -> None:
    unsupported = sorted(set(mutation_filters).difference(TP53_FILTER_FIELDS))
    if unsupported:
        raise ValueError(
            "Only TP53 mutation filters are supported. Unsupported field(s): "
            + ", ".join(unsupported)
        )
    for field, value in mutation_filters.items():
        requested = str(value).strip().upper()
        if not requested:
            continue
        allowed = {
            option.upper(): option
            for option in TP53_FILTER_VALUE_ORDER.get(field, [])
        }
        if requested not in allowed:
            raise ValueError(
                f"Unsupported {field} value: {value}. Allowed values: "
                + ", ".join(allowed.values())
            )


def tp53_mutation_filter_mask(
    clinical: pd.DataFrame,
    field: str,
    value: str,
) -> pd.Series:
    validate_tp53_mutation_filters({field: value})
    if field not in clinical.columns:
        return pd.Series(False, index=clinical.index)
    requested = str(value).strip().upper()
    if not requested:
        return pd.Series(True, index=clinical.index)
    return clinical[field].map(
        lambda raw: requested
        in {
            token.strip().upper()
            for token in str(raw).split("|")
            if token.strip() and token.strip().upper() not in {"NA", "NAN", "NONE"}
        }
    )


def _clean_identifier(value: object) -> str:
    return str(value).strip().strip('"').strip("'").upper()


def _normalize_drug_label(value: object) -> str:
    return re.sub(r"[^A-Z0-9]+", "", str(value).upper())


def _drug_label_variants(value: object) -> set[str]:
    text = str(value).strip()
    if not text or text.upper() == "NAN":
        return set()
    pieces = {text}
    pieces.update(re.findall(r"\(([^)]{2,80})\)", text))
    pieces.add(re.sub(r"\s*\([^)]*\)", "", text).strip())
    for piece in list(pieces):
        pieces.add(re.sub(r"^(ADO|FAM)[- ]+", "", piece, flags=re.IGNORECASE))
        pieces.add(re.sub(r"[- ]+NXKI$", "", piece, flags=re.IGNORECASE))
    return {
        normalized
        for normalized in (_normalize_drug_label(piece) for piece in pieces)
        if len(normalized) >= 4
    }


def _cytosig_asset_summary(path: Path) -> dict[str, int]:
    """Return lightweight dimensions without loading the signature matrix into memory."""
    if not path.exists():
        return {"gene_count": 0, "cytokine_count": 0}
    with path.open("r", encoding="utf-8") as handle:
        header = next(handle, "").rstrip("\n\r").split("\t")
        gene_count = sum(1 for line in handle if line.strip())
    return {
        "gene_count": gene_count,
        "cytokine_count": len([column for column in header if column.strip()]),
    }


def _chip_atlas_asset_summary(path: Path) -> dict[str, object]:
    """Return manifest-backed ChIP-Atlas dimensions without loading the TSV."""
    if not path.exists():
        return {"antigen_count": 0, "target_row_count": 0}
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {"antigen_count": 0, "target_row_count": 0}
    return {
        "antigen_count": int(payload.get("antigen_count", 0) or 0),
        "source_antigen_count": payload.get("source_antigen_count"),
        "antigens_with_binding_count": payload.get("antigens_with_binding_count"),
        "unavailable_antigens": payload.get("unavailable_antigens", []),
        "source_antigen_class": payload.get("source_antigen_class"),
        "selection_mode": payload.get("selection_mode"),
        "target_row_count": int(payload.get("target_row_count", 0) or 0),
        "download_date": payload.get("download_date"),
        "genome_build": payload.get("genome_build"),
        "tss_window_kb": payload.get("tss_window_kb"),
        "source_url": payload.get("source_url"),
        "license": payload.get("license"),
        "output_sha256": payload.get("output_sha256"),
        "processing_summary": payload.get("processing_summary"),
    }


def _source_bundle_summary(path: Path) -> dict[str, object]:
    if not path.exists():
        return {}
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}
    outputs = payload.get("outputs", {})
    return {
        "bundle_id": payload.get("bundle_id"),
        "source_snapshot_date": payload.get("source_snapshot_date"),
        "download_date": payload.get("download_date"),
        "imported_at": payload.get("imported_at"),
        "archive_sha256": payload.get("archive_sha256", {}),
        "integration_policy": payload.get("integration_policy", {}),
        "crispr_dependency_probability": outputs.get(
            "crispr_dependency_probability", {}
        ),
        "demeter2_rnai": outputs.get("demeter2_rnai", {}),
        "prism_auc": outputs.get("prism_auc", {}),
        "emt_reference": outputs.get("emt_reference", {}),
    }


def _tp53_mutation_asset_summary(path: Path) -> dict[str, object]:
    if not path.exists():
        return {}
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}
    return {
        "source": payload.get("source"),
        "gene": payload.get("gene"),
        "genome_build": payload.get("genome_build"),
        "event_count": int(payload.get("event_count", 0) or 0),
        "sample_count": int(payload.get("sample_count", 0) or 0),
        "datasets": payload.get("datasets", {}),
        "classification_policy": payload.get("classification_policy", {}),
    }


def _normalize_tcga_sample_id(sample_id: object) -> str:
    return _clean_identifier(sample_id).replace(".", "-")[:12]


def _normalize_stage(value: object) -> str | None:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return None
    text = _clean_identifier(value)
    if text in {"", "NA", "NAN", "STAGE X", "X", "NX", "MX", "TX"}:
        return None
    numeric_match = re.match(r"^([0-4])(?:\.0+)?$", text)
    if numeric_match:
        stage_digit = numeric_match.group(1)
        roman_lookup = {
            "0": "0",
            "1": "I",
            "2": "II",
            "3": "III",
            "4": "IV",
        }
        return f"Stage {roman_lookup[stage_digit]}"
    replacements = {
        "0": "Stage 0",
        "1": "Stage I",
        "2": "Stage II",
        "3": "Stage III",
        "4": "Stage IV",
        "STAGE 0": "Stage 0",
        "STAGE I": "Stage I",
        "STAGE IA": "Stage I",
        "STAGE IB": "Stage I",
        "STAGE II": "Stage II",
        "STAGE IIA": "Stage II",
        "STAGE IIB": "Stage II",
        "STAGE III": "Stage III",
        "STAGE IIIA": "Stage III",
        "STAGE IIIB": "Stage III",
        "STAGE IIIC": "Stage III",
        "STAGE IV": "Stage IV",
        "STAGE IVA": "Stage IV",
        "STAGE IVB": "Stage IV",
    }
    return replacements.get(text, text.title())


def _normalize_anatomic_stage(value: object, prefix: str) -> str | None:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return None
    text = _clean_identifier(value)
    if text in {"", "NA", "NAN", f"{prefix}X", "X"}:
        return None
    match = re.match(rf"^{prefix}(IS|0|1|2|3|4)", text)
    if not match:
        return None
    stage = match.group(1)
    if prefix == "T" and stage == "IS":
        return "Tis"
    return f"{prefix}{stage}"


def _normalize_event(value: object) -> float | None:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return None
    text = _clean_identifier(value)
    if text in {"", "NA", "NAN"}:
        return None
    if text in {"1", "DECEASED", "DEAD", "EVENT", "YES", "TRUE", "MUT"}:
        return 1.0
    if text in {"0", "LIVING", "ALIVE", "NONE", "NO", "FALSE", "WT"}:
        return 0.0
    try:
        return float(text)
    except ValueError:
        return None


def _split_pathway_key(raw_value: object) -> tuple[str, str | None]:
    text = str(raw_value).strip()
    if "=" not in text:
        return text, None
    name, external_id = text.split("=", 1)
    return name.strip(), external_id.strip() or None


def _rename_duplicate_labels(labels: list[str]) -> list[str]:
    counters: dict[str, int] = {}
    renamed: list[str] = []
    for label in labels:
        counters[label] = counters.get(label, 0) + 1
        if counters[label] == 1:
            renamed.append(label)
            continue
        renamed.append(f"{label} ({counters[label]})")
    return renamed


class DataLoader:
    def __init__(self):
        self.catalog: RuntimeCatalog | None = None
        self.survival_source_fingerprint = ""

    def load(self, force_reload: bool = False) -> RuntimeCatalog:
        if self.catalog is not None and not force_reload:
            return self.catalog

        from app.services.survival_cache import source_fingerprint
        survival_fingerprint = source_fingerprint()

        paths = settings.raw_data_paths
        logger.info("Loading runtime catalog from %s", settings.data_dir)

        interactions = self._read_csv(paths["interaction_path"])
        drug_metadata = self._load_prism_drug_metadata()
        fda_drug_approvals = self._load_fda_drug_approvals()
        breast_cancer_drug_markers = self._load_breast_cancer_drug_markers(
            paths["breast_cancer_drugs_path"]
        )
        pathway_catalog, pathway_gene_map, raw_pathway_rename = self._load_pathway_catalog(
            paths["pathway_list_path"]
        )
        if self._has_runtime_parquet_artifacts():
            logger.info("Loading matrices from runtime parquet artifacts")
            tcga = self._load_patient_dataset_from_artifacts("TCGA")
            metabric = self._load_patient_dataset_from_artifacts("METABRIC")
            cell_lines = self._load_cell_line_catalog_from_artifacts()
        else:
            tcga = self._load_patient_dataset(
                name="TCGA",
                expression_path=paths["tcga_expr_path"],
                clinical_path=paths["tcga_clinical_path"],
                pathway_path=paths["tcga_pathway_path"],
                rename_pathways=raw_pathway_rename,
                tcga_ids=True,
                proteomics_path=paths["tcga_protein_path"],
                protein_pathway_path=paths["tcga_protein_pathway_path"],
            )
            metabric = self._load_patient_dataset(
                name="METABRIC",
                expression_path=paths["metabric_expr_path"],
                clinical_path=paths["metabric_clinical_path"],
                pathway_path=paths["metabric_pathway_path"],
                rename_pathways=raw_pathway_rename,
                tcga_ids=False,
            )
            cell_lines = self._load_cell_line_catalog(
                expression_path=paths["ccle_expr_path"],
                drug_path=paths["ccle_drug_path"],
                metadata_path=paths["ccle_cell_line_path"],
                dependency_path=paths["ccle_dependency_path"],
            )

        tcga = self._attach_tp53_variant_annotations(tcga)
        metabric = self._attach_tp53_variant_annotations(metabric)

        protein_gene_map = self._load_protein_gene_map(paths["tcga_protein_path"])
        gene_catalog = self._build_gene_catalog(tcga, metabric, cell_lines)
        gene_to_drugs = self._build_gene_to_drugs(
            interactions,
            prism_drug_metadata=drug_metadata,
        )
        mutation_features = self._collect_mutation_features(tcga, metabric)
        mutation_catalog = self._build_mutation_catalog(
            patients={"TCGA": tcga, "METABRIC": metabric},
            mutation_features=mutation_features,
        )
        dataset_manifest = self._build_manifest(
            tcga=tcga,
            metabric=metabric,
            cell_lines=cell_lines,
            interactions=interactions,
            fda_drug_approvals=fda_drug_approvals,
            pathway_catalog=pathway_catalog,
            protein_gene_map=protein_gene_map,
            mutation_catalog=mutation_catalog,
        )

        self.catalog = RuntimeCatalog(
            patients={"TCGA": tcga, "METABRIC": metabric},
            cell_lines=cell_lines,
            interactions=interactions,
            gene_catalog=gene_catalog,
            pathway_catalog=pathway_catalog,
            pathway_gene_map=pathway_gene_map,
            protein_gene_map=protein_gene_map,
            gene_to_drugs=gene_to_drugs,
            dataset_manifest=dataset_manifest,
            drug_metadata=drug_metadata,
            fda_drug_approvals=fda_drug_approvals,
            breast_cancer_drug_markers=breast_cancer_drug_markers,
            mutation_features=mutation_features,
            mutation_catalog=mutation_catalog,
        )
        self.survival_source_fingerprint = survival_fingerprint
        return self.catalog

    def get_catalog(self) -> RuntimeCatalog:
        return self.load()

    def _read_csv(self, path: Path, index_col: int | str | None = None) -> pd.DataFrame:
        last_error: Exception | None = None
        for encoding in ENCODINGS:
            try:
                return pd.read_csv(path, encoding=encoding, index_col=index_col)
            except UnicodeDecodeError as exc:
                last_error = exc
                continue
        raise RuntimeError(f"Unable to decode {path}") from last_error

    def _load_breast_cancer_drug_markers(self, path: Path) -> set[str]:
        if not path.exists():
            return set()
        last_error: Exception | None = None
        for encoding in ("cp950", "big5", "utf-8-sig", "utf-8", "latin1", "cp1252"):
            try:
                raw = pd.read_csv(path, encoding=encoding)
                break
            except UnicodeDecodeError as exc:
                last_error = exc
        else:
            raise RuntimeError(f"Unable to decode {path}") from last_error
        if raw.empty:
            return set()
        drug_column = next(
            (
                column
                for column in raw.columns
                if "藥物名稱" in str(column) or "drug" in str(column).lower()
            ),
            raw.columns[-1],
        )
        markers: set[str] = set()
        for value in raw[drug_column].dropna():
            for token in re.split(r"[,，;；、]", str(value)):
                markers.update(_drug_label_variants(token))
        return markers

    def _load_prism_drug_metadata(self) -> pd.DataFrame:
        path = self._artifact_root() / "prism_drug_metadata.parquet"
        if not path.exists():
            return pd.DataFrame()
        metadata = self._read_parquet(path)
        metadata.index = metadata.index.astype(str)
        metadata.index.name = "broad_id"
        return metadata.sort_index()

    def _load_fda_drug_approvals(self) -> pd.DataFrame:
        path = self._artifact_root() / "fda_drug_approvals.parquet"
        if not path.exists():
            return pd.DataFrame()
        return self._read_parquet(path).sort_values(
            ["normalized_name", "match_basis", "application_number"]
        ).reset_index(drop=True)

    def _read_parquet(self, path: Path) -> pd.DataFrame:
        return pd.read_parquet(path)

    def _artifact_root(self) -> Path:
        return settings.processed_dir / "parquet"

    def _has_runtime_parquet_artifacts(self) -> bool:
        root = self._artifact_root()
        required = [
            root / "tcga_expression.parquet",
            root / "tcga_clinical.parquet",
            root / "tcga_pathways.parquet",
            root / "tcga_proteomics.parquet",
            root / "tcga_protein_pathways.parquet",
            root / "metabric_expression.parquet",
            root / "metabric_clinical.parquet",
            root / "metabric_pathways.parquet",
            root / "ccle_expression.parquet",
            root / "ccle_drug_sensitivity.parquet",
            root / "ccle_metadata.parquet",
            root / "ccle_dependency_scores.parquet",
            root / "ccle_dependency_metadata.parquet",
        ]
        return all(path.exists() for path in required)

    def _read_matrix_csv(
        self,
        path: Path,
        *,
        tcga_ids: bool,
        rename_features: dict[str, str] | None = None,
    ) -> pd.DataFrame:
        matrix = self._read_csv(path, index_col=0)
        if "source" in matrix.columns:
            matrix = matrix.drop(columns=["source"])

        feature_labels = [str(idx).strip() for idx in matrix.index]
        if rename_features is not None:
            feature_labels = [rename_features.get(label, label) for label in feature_labels]
            feature_labels = _rename_duplicate_labels(feature_labels)
        matrix.index = feature_labels
        matrix = matrix[~matrix.index.duplicated(keep="first")]
        matrix = matrix.apply(pd.to_numeric, errors="coerce").astype(np.float32)
        matrix = matrix.T
        if tcga_ids:
            matrix.index = [_normalize_tcga_sample_id(idx) for idx in matrix.index]
        else:
            matrix.index = [_clean_identifier(idx) for idx in matrix.index]
        matrix = matrix[~matrix.index.duplicated(keep="first")]
        matrix.index.name = "sample_id"
        return matrix.sort_index()

    def _empty_matrix(self) -> pd.DataFrame:
        return pd.DataFrame(index=pd.Index([], name="sample_id"))

    def _read_proteomics_csv(self, path: Path) -> pd.DataFrame:
        raw = self._read_csv(path)
        raw.columns = [str(column).strip() for column in raw.columns]
        columns_by_upper = {column.upper(): column for column in raw.columns}
        gene_column = columns_by_upper.get("GENE_SYMBOL") or raw.columns[0]
        protein_column = columns_by_upper.get("PROTEIN_NAME")
        metadata_columns = {gene_column}
        if protein_column is not None:
            metadata_columns.add(protein_column)
        sample_columns = [column for column in raw.columns if column not in metadata_columns]

        feature_labels = raw[gene_column].astype(str).str.strip().str.upper()
        valid_rows = feature_labels.ne("") & feature_labels.ne("NAN")
        values = raw.loc[valid_rows, sample_columns].apply(pd.to_numeric, errors="coerce")
        values.index = feature_labels.loc[valid_rows]
        values = values.groupby(level=0).mean().astype(np.float32)
        matrix = values.T
        matrix.index = [_normalize_tcga_sample_id(idx) for idx in matrix.index]
        matrix = matrix[~matrix.index.duplicated(keep="first")]
        matrix.index.name = "sample_id"
        return matrix.sort_index()

    def _load_protein_gene_map(self, path: Path) -> pd.DataFrame:
        if not path.exists():
            return pd.DataFrame(columns=["gene_symbol", "protein_name", "source"])
        raw = self._read_csv(path)
        raw.columns = [str(column).strip() for column in raw.columns]
        columns_by_upper = {column.upper(): column for column in raw.columns}
        gene_column = columns_by_upper.get("GENE_SYMBOL") or raw.columns[0]
        protein_column = columns_by_upper.get("PROTEIN_NAME")
        if protein_column is None:
            protein_column = gene_column
        mapping = pd.DataFrame(
            {
                "gene_symbol": raw[gene_column].astype(str).str.strip().str.upper(),
                "protein_name": raw[protein_column].astype(str).str.strip(),
            }
        )
        mapping = mapping.loc[
            mapping["gene_symbol"].ne("") & mapping["gene_symbol"].ne("NAN")
        ].copy()
        mapping["source"] = path.name
        return mapping.drop_duplicates().sort_values(["gene_symbol", "protein_name"]).reset_index(drop=True)

    def _load_patient_dataset(
        self,
        *,
        name: str,
        expression_path: Path,
        clinical_path: Path,
        pathway_path: Path,
        rename_pathways: dict[str, str],
        tcga_ids: bool,
        proteomics_path: Path | None = None,
        protein_pathway_path: Path | None = None,
    ) -> PatientDataset:
        expression = self._read_matrix_csv(
            expression_path,
            tcga_ids=tcga_ids,
        )
        pathways = self._read_matrix_csv(
            pathway_path,
            tcga_ids=tcga_ids,
            rename_features=rename_pathways,
        )
        clinical_raw = self._read_csv(clinical_path)
        clinical = self._normalize_clinical(
            dataset_name=name,
            frame=clinical_raw,
            tcga_ids=tcga_ids,
        )

        sample_ids = clinical.index.intersection(expression.index)
        sample_ids = sample_ids.intersection(pathways.index)
        clinical = clinical.loc[sample_ids].sort_index()
        expression = expression.loc[sample_ids].sort_index()
        pathways = pathways.loc[sample_ids].sort_index()

        proteomics = self._empty_matrix()
        protein_pathways = self._empty_matrix()
        if proteomics_path is not None and proteomics_path.exists():
            proteomics = self._read_proteomics_csv(proteomics_path)
            protein_sample_ids = clinical.index.intersection(proteomics.index)
            if protein_pathway_path is not None and protein_pathway_path.exists():
                protein_pathways = self._read_matrix_csv(
                    protein_pathway_path,
                    tcga_ids=tcga_ids,
                    rename_features=rename_pathways,
                )
                protein_sample_ids = protein_sample_ids.intersection(protein_pathways.index)
            proteomics = proteomics.loc[protein_sample_ids].sort_index()
            if not protein_pathways.empty:
                protein_pathways = protein_pathways.loc[protein_sample_ids].sort_index()

        return PatientDataset(
            name=name,
            expression=expression,
            pathways=pathways,
            clinical=clinical,
            proteomics=proteomics,
            protein_pathways=protein_pathways,
        )

    def _load_patient_dataset_from_artifacts(self, name: str) -> PatientDataset:
        root = self._artifact_root()
        prefix = name.lower()
        expression = self._read_parquet(root / f"{prefix}_expression.parquet").sort_index()
        pathways = self._read_parquet(root / f"{prefix}_pathways.parquet").sort_index()
        clinical = self._read_parquet(root / f"{prefix}_clinical.parquet").sort_index()
        proteomics_path = root / f"{prefix}_proteomics.parquet"
        protein_pathways_path = root / f"{prefix}_protein_pathways.parquet"
        proteomics = self._read_parquet(proteomics_path).sort_index() if proteomics_path.exists() else self._empty_matrix()
        protein_pathways = (
            self._read_parquet(protein_pathways_path).sort_index()
            if protein_pathways_path.exists()
            else self._empty_matrix()
        )
        clinical = self._reharmonize_patient_subtype_columns(name, clinical)
        clinical = self._reharmonize_stage_columns(clinical)
        expression.index.name = "sample_id"
        pathways.index.name = "sample_id"
        clinical.index.name = "sample_id"
        proteomics.index.name = "sample_id"
        protein_pathways.index.name = "sample_id"
        return PatientDataset(
            name=name,
            expression=expression,
            pathways=pathways,
            clinical=clinical,
            proteomics=proteomics,
            protein_pathways=protein_pathways,
        )

    def _attach_tp53_variant_annotations(
        self,
        dataset: PatientDataset,
    ) -> PatientDataset:
        path = self._artifact_root() / "tp53_variant_events.parquet"
        if not path.exists():
            logger.warning(
                "TP53 variant-event artifact is unavailable; only source alteration status can be filtered."
            )
            return dataset

        events = self._read_parquet(path)
        required = {
            "dataset",
            "sample_id",
            "variant_category",
            "functional_effect",
            "predicted_protein_altering",
        }
        if not required.issubset(events.columns):
            logger.warning(
                "TP53 variant-event artifact is missing required columns: %s",
                sorted(required.difference(events.columns)),
            )
            return dataset

        events = events.loc[
            events["dataset"].astype(str).str.upper().eq(dataset.name.upper())
        ].copy()
        if events.empty:
            return dataset
        events["sample_id"] = events["sample_id"].astype(str).str.upper()

        variant_order = TP53_FILTER_VALUE_ORDER[TP53_VARIANT_TYPE_FIELD]
        functional_order = TP53_FILTER_VALUE_ORDER[TP53_FUNCTIONAL_EFFECT_FIELD]

        def join_values(values: pd.Series, order: list[str]) -> str | None:
            observed = {
                str(value).strip()
                for value in values.dropna()
                if str(value).strip()
            }
            ordered = [value for value in order if value in observed]
            ordered.extend(sorted(observed.difference(ordered)))
            return "|".join(ordered) or None

        variant_by_sample = events.groupby("sample_id")["variant_category"].apply(
            lambda values: join_values(values, variant_order)
        )

        def functional_values(group: pd.DataFrame) -> str | None:
            observed = {
                str(value).strip()
                for value in group["functional_effect"].dropna()
                if str(value).strip()
            }
            if group["predicted_protein_altering"].fillna(False).astype(bool).any():
                observed.add("Predicted protein-altering")
            ordered = [value for value in functional_order if value in observed]
            ordered.extend(sorted(observed.difference(ordered)))
            return "|".join(ordered) or None

        functional_by_sample = events.groupby("sample_id").apply(
            functional_values,
            include_groups=False,
        )
        clinical = dataset.clinical.copy()
        clinical[TP53_VARIANT_TYPE_FIELD] = clinical.index.to_series().map(
            variant_by_sample
        )
        clinical[TP53_FUNCTIONAL_EFFECT_FIELD] = clinical.index.to_series().map(
            functional_by_sample
        )
        dataset.clinical = clinical
        return dataset

    def _normalize_clinical(
        self,
        *,
        dataset_name: str,
        frame: pd.DataFrame,
        tcga_ids: bool,
    ) -> pd.DataFrame:
        columns = {str(col).strip().upper(): col for col in frame.columns}
        sample_column = (
            columns.get("SAMPLE_ID")
            or columns.get("SAMPLE")
            or columns.get("PATIENT_ID")
            or columns.get("ID")
            or frame.columns[0]
        )
        clinical = frame.copy()
        clinical = clinical.set_index(sample_column)
        if tcga_ids:
            clinical.index = [_normalize_tcga_sample_id(idx) for idx in clinical.index]
        else:
            clinical.index = [_clean_identifier(idx) for idx in clinical.index]
        clinical = clinical[~clinical.index.duplicated(keep="first")]
        clinical.index.name = "sample_id"

        normalized = pd.DataFrame(index=clinical.index)
        normalized["dataset"] = dataset_name

        pam50_source = columns.get("PAM50")
        subtype_source = columns.get("SUBTYPE")
        pam50_values = clinical[pam50_source].astype(str).str.strip() if pam50_source else ""
        subtype_values = (
            clinical[subtype_source].astype(str).str.strip() if subtype_source else ""
        )
        normalized["raw_subtype"] = pam50_values if pam50_source else subtype_values
        normalized["secondary_subtype"] = subtype_values if subtype_source else None
        normalized["canonical_subtype"] = normalized["raw_subtype"].apply(
            lambda value: self._canonical_patient_subtype(dataset_name, value)
        )
        fallback_mask = normalized["canonical_subtype"].eq(UNASSIGNED_SUBTYPE) & normalized[
            "secondary_subtype"
        ].notna()
        normalized.loc[fallback_mask, "canonical_subtype"] = normalized.loc[
            fallback_mask, "secondary_subtype"
        ].apply(lambda value: self._canonical_patient_subtype(dataset_name, value))

        stage_col = columns.get("STAGE") or columns.get("TUMOR_STAGE")
        normalized["overall_stage"] = (
            clinical[stage_col].apply(_normalize_stage) if stage_col else None
        )
        normalized["t_stage"] = (
            clinical[columns["T_STAGE"]].apply(lambda value: _normalize_anatomic_stage(value, "T"))
            if "T_STAGE" in columns
            else None
        )
        normalized["n_stage"] = (
            clinical[columns["N_STAGE"]].apply(lambda value: _normalize_anatomic_stage(value, "N"))
            if "N_STAGE" in columns
            else None
        )
        normalized["m_stage"] = (
            clinical[columns["M_STAGE"]].apply(lambda value: _normalize_anatomic_stage(value, "M"))
            if "M_STAGE" in columns
            else None
        )

        for metric in ("OS", "DFS", "DSS", "PFS"):
            months_col = columns.get(f"{metric}_MONTHS")
            status_col = columns.get(f"{metric}_STATUS")
            normalized[f"{metric.lower()}_months"] = (
                pd.to_numeric(clinical[months_col], errors="coerce")
                if months_col
                else np.nan
            )
            normalized[f"{metric.lower()}_event"] = (
                clinical[status_col].apply(_normalize_event) if status_col else np.nan
            )

        if dataset_name == "METABRIC":
            normalized["overall_stage"] = normalized["overall_stage"].fillna(
                clinical.get(columns.get("TUMOR_STAGE"), pd.Series(index=clinical.index))
                .apply(_normalize_stage)
            )

        base_columns = {
            "SAMPLE_ID",
            "SAMPLE",
            "PATIENT_ID",
            "ID",
            "PAM50",
            "SUBTYPE",
            "STAGE",
            "T_STAGE",
            "N_STAGE",
            "M_STAGE",
            "TUMOR_STAGE",
            "OS_MONTHS",
            "OS_STATUS",
            "DFS_MONTHS",
            "DFS_STATUS",
            "DSS_MONTHS",
            "DSS_STATUS",
            "PFS_MONTHS",
            "PFS_STATUS",
            "COHORT",
            "NEOPLASM_HISTOLOGIC_GRADE",
            "INFERRED_MENOPAUSAL_STATE",
            "NOTTINGHAM_PROGNOSTIC_INDEX",
        }
        for normalized_name, original_name in columns.items():
            if normalized_name in base_columns:
                continue
            values = clinical[original_name].astype(str).str.strip()
            if values.dropna().empty:
                continue
            normalized[original_name] = values.replace({"nan": np.nan, "NA": np.nan})

        return normalized

    def _reharmonize_patient_subtype_columns(
        self,
        dataset_name: str,
        clinical: pd.DataFrame,
    ) -> pd.DataFrame:
        normalized = clinical.copy()
        if "raw_subtype" not in normalized.columns:
            return normalized
        normalized["canonical_subtype"] = normalized["raw_subtype"].apply(
            lambda value: self._canonical_patient_subtype(dataset_name, value)
        )
        if "secondary_subtype" in normalized.columns:
            fallback_mask = normalized["canonical_subtype"].eq(UNASSIGNED_SUBTYPE) & normalized[
                "secondary_subtype"
            ].notna()
            normalized.loc[fallback_mask, "canonical_subtype"] = normalized.loc[
                fallback_mask, "secondary_subtype"
            ].apply(lambda value: self._canonical_patient_subtype(dataset_name, value))
        return normalized

    def _reharmonize_stage_columns(self, clinical: pd.DataFrame) -> pd.DataFrame:
        normalized = clinical.copy()
        if "overall_stage" in normalized.columns:
            normalized["overall_stage"] = normalized["overall_stage"].apply(_normalize_stage)
        if "t_stage" in normalized.columns:
            normalized["t_stage"] = normalized["t_stage"].apply(
                lambda value: _normalize_anatomic_stage(value, "T")
            )
        if "n_stage" in normalized.columns:
            normalized["n_stage"] = normalized["n_stage"].apply(
                lambda value: _normalize_anatomic_stage(value, "N")
            )
        if "m_stage" in normalized.columns:
            normalized["m_stage"] = normalized["m_stage"].apply(
                lambda value: _normalize_anatomic_stage(value, "M")
            )
        return normalized

    def _canonical_patient_subtype(self, dataset_name: str, raw_value: object) -> str:
        if raw_value is None or (isinstance(raw_value, float) and np.isnan(raw_value)):
            return UNASSIGNED_SUBTYPE
        text = _clean_identifier(raw_value)
        if dataset_name == "TCGA":
            if text in TCGA_SUBTYPE_MAP:
                return TCGA_SUBTYPE_MAP[text]
        else:
            if text in METABRIC_SUBTYPE_MAP:
                return METABRIC_SUBTYPE_MAP[text]
        if text == "HER2+":
            return "HER2"
        if text in {"HER2-", "NA", "NC", ""}:
            return UNASSIGNED_SUBTYPE
        return UNASSIGNED_SUBTYPE

    def _load_cell_line_catalog(
        self,
        *,
        expression_path: Path,
        drug_path: Path,
        metadata_path: Path,
        dependency_path: Path | None = None,
    ) -> CellLineCatalog:
        expression = self._read_matrix_csv(
            expression_path,
            tcga_ids=False,
        )
        drug_sensitivity = self._read_matrix_csv(
            drug_path,
            tcga_ids=False,
        )
        metadata = self._read_csv(metadata_path)
        metadata.columns = [str(column).strip() for column in metadata.columns]
        depmap_col = next(
            (column for column in metadata.columns if column.lower() == "depmap_id"),
            metadata.columns[0],
        )
        metadata = metadata.set_index(depmap_col)
        metadata.index = [_clean_identifier(idx) for idx in metadata.index]
        metadata = metadata[~metadata.index.duplicated(keep="first")]
        metadata.index.name = "cell_line_id"
        metadata["raw_subtype"] = metadata.apply(self._raw_ccle_subtype, axis=1)
        metadata["canonical_subtype"] = metadata.apply(
            self._canonical_ccle_subtype,
            axis=1,
        )
        full_metadata = metadata.copy()

        dependency_scores = self._empty_matrix()
        dependency_metadata = self._empty_matrix()
        if dependency_path is not None and dependency_path.exists():
            dependency_scores, dependency_metadata = self._read_dependency_scores_csv(dependency_path)
            dependency_metadata = self._harmonize_dependency_metadata(
                dependency_metadata=dependency_metadata,
                cell_line_metadata=full_metadata,
            )

        sample_ids = metadata.index.intersection(expression.index)
        sample_ids = sample_ids.intersection(drug_sensitivity.index)
        metadata = metadata.loc[sample_ids].sort_index()
        expression = expression.loc[sample_ids].sort_index()
        drug_sensitivity = drug_sensitivity.loc[sample_ids].sort_index()
        return CellLineCatalog(
            expression=expression,
            drug_sensitivity=drug_sensitivity,
            metadata=metadata,
            dependency_scores=dependency_scores,
            dependency_metadata=dependency_metadata,
        )

    def _load_cell_line_catalog_from_artifacts(self) -> CellLineCatalog:
        root = self._artifact_root()
        expression = self._read_parquet(root / "ccle_expression.parquet").sort_index()
        drug_sensitivity = self._read_parquet(root / "ccle_drug_sensitivity.parquet").sort_index()
        metadata = self._read_parquet(root / "ccle_metadata.parquet").sort_index()
        dependency_scores = self._read_parquet(root / "ccle_dependency_scores.parquet").sort_index()
        dependency_metadata = self._read_parquet(root / "ccle_dependency_metadata.parquet").sort_index()
        metadata["raw_subtype"] = metadata.apply(self._raw_ccle_subtype, axis=1)
        metadata["canonical_subtype"] = metadata.apply(self._canonical_ccle_subtype, axis=1)
        dependency_metadata = self._harmonize_dependency_metadata(
            dependency_metadata=dependency_metadata,
            cell_line_metadata=metadata,
        )
        sample_ids = metadata.index.intersection(expression.index)
        sample_ids = sample_ids.intersection(drug_sensitivity.index)
        metadata = metadata.loc[sample_ids].sort_index()
        expression = expression.loc[sample_ids].sort_index()
        drug_sensitivity = drug_sensitivity.loc[sample_ids].sort_index()
        expression.index.name = "cell_line_id"
        drug_sensitivity.index.name = "cell_line_id"
        metadata.index.name = "cell_line_id"
        dependency_scores.index.name = "cell_line_id"
        dependency_metadata.index.name = "cell_line_id"
        return CellLineCatalog(
            expression=expression,
            drug_sensitivity=drug_sensitivity,
            metadata=metadata,
            dependency_scores=dependency_scores,
            dependency_metadata=dependency_metadata,
        )

    def _read_dependency_scores_csv(self, path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
        last_error: Exception | None = None
        for encoding in ENCODINGS:
            try:
                raw = pd.read_csv(path, encoding=encoding, index_col=0, dtype=str, low_memory=False)
                break
            except UnicodeDecodeError as exc:
                last_error = exc
                continue
        else:
            raise RuntimeError(f"Unable to decode {path}") from last_error
        raw.index = [str(index).strip() for index in raw.index]
        raw.columns = [_clean_identifier(column) for column in raw.columns]
        metadata_rows = {index.upper(): index for index in raw.index[:2]}
        cell_line_row = metadata_rows.get("CELLLINE")
        subtype_row = metadata_rows.get("SUBTYPE")

        cell_line_ids = pd.Index(raw.columns.astype(str), name="cell_line_id")
        dependency_metadata = pd.DataFrame(index=cell_line_ids)
        dependency_metadata["dependency_cell_line_name"] = (
            raw.loc[cell_line_row].astype(str).str.strip().to_numpy()
            if cell_line_row in raw.index
            else cell_line_ids.astype(str)
        )
        dependency_metadata["dependency_raw_subtype"] = (
            raw.loc[subtype_row].astype(str).str.strip().to_numpy()
            if subtype_row in raw.index
            else "Unknown"
        )
        dependency_metadata["dependency_source"] = path.name

        matrix = raw.drop(index=[row for row in (cell_line_row, subtype_row) if row in raw.index])
        gene_labels = pd.Series(matrix.index.astype(str).str.strip().str.upper(), index=matrix.index)
        valid_rows = gene_labels.ne("") & gene_labels.ne("NAN")
        matrix = matrix.loc[valid_rows].copy()
        matrix.index = gene_labels.loc[valid_rows].to_numpy()
        matrix = matrix.apply(pd.to_numeric, errors="coerce")
        matrix = matrix.groupby(level=0).mean().astype(np.float32).T
        matrix.index = [_clean_identifier(index) for index in matrix.index]
        matrix = matrix[~matrix.index.duplicated(keep="first")]
        matrix.index.name = "cell_line_id"
        dependency_metadata.index = [_clean_identifier(index) for index in dependency_metadata.index]
        dependency_metadata = dependency_metadata[~dependency_metadata.index.duplicated(keep="first")]
        dependency_metadata.index.name = "cell_line_id"
        return matrix.sort_index(), dependency_metadata.sort_index()

    def _harmonize_dependency_metadata(
        self,
        *,
        dependency_metadata: pd.DataFrame,
        cell_line_metadata: pd.DataFrame,
    ) -> pd.DataFrame:
        if dependency_metadata.empty:
            return dependency_metadata
        harmonized = dependency_metadata.copy()
        if "cell_line_display_name" in cell_line_metadata.columns:
            harmonized["cell_line_display_name"] = cell_line_metadata["cell_line_display_name"].reindex(
                harmonized.index
            )
        harmonized["cell_line_display_name"] = harmonized["cell_line_display_name"].fillna(
            harmonized.get("dependency_cell_line_name", pd.Series(index=harmonized.index))
        )
        harmonized["raw_subtype"] = cell_line_metadata.get(
            "raw_subtype",
            pd.Series(index=cell_line_metadata.index),
        ).reindex(harmonized.index)
        harmonized["raw_subtype"] = harmonized["raw_subtype"].fillna(
            harmonized["dependency_raw_subtype"]
        )
        harmonized["canonical_subtype"] = cell_line_metadata.get(
            "canonical_subtype",
            pd.Series(index=cell_line_metadata.index),
        ).reindex(harmonized.index)
        missing_subtype = harmonized["canonical_subtype"].isna()
        harmonized.loc[missing_subtype, "canonical_subtype"] = harmonized.loc[
            missing_subtype
        ].apply(self._canonical_dependency_subtype, axis=1)
        harmonized["canonical_subtype"] = harmonized["canonical_subtype"].fillna(
            UNASSIGNED_SUBTYPE
        )
        return harmonized.sort_index()

    def _canonical_dependency_subtype(self, row: pd.Series) -> str:
        raw = str(row.get("dependency_raw_subtype", "")).strip().upper()
        if "BASAL" in raw:
            return "Basal-like"
        if raw == "HER2_AMP":
            return "HER2"
        if raw == "LUMINAL_HER2_AMP":
            return "LumB"
        if raw == "LUMINAL":
            return "LumA"
        return UNASSIGNED_SUBTYPE

    def _raw_ccle_subtype(self, row: pd.Series) -> str:
        for column in ("lineage_6", "lineage_5", "lineage_4", "lineage_7"):
            if column in row and pd.notna(row[column]) and str(row[column]).strip():
                return str(row[column]).strip()
        return "Unknown"

    def _canonical_ccle_subtype(self, row: pd.Series) -> str:
        lineage_4 = str(row.get("lineage_4", "")).strip().upper()
        lineage_5 = str(row.get("lineage_5", "")).strip().upper()
        lineage_6 = str(row.get("lineage_6", "")).strip().upper()
        lineage_7 = str(row.get("lineage_7", "")).strip().upper()

        if "BASAL" in lineage_6:
            return "Basal-like"
        if "ERNEG HER2POS" in lineage_5 or lineage_4 == "HER2" or lineage_7 == "HER2+":
            return "HER2"
        if "ERPOS HER2POS" in lineage_5 or "LUMINAL HER2 AMP" in lineage_6:
            return "LumB"
        if "ERPOS HER2NEG" in lineage_5 or lineage_4 == "LUMINAL":
            return "LumA"
        return UNASSIGNED_SUBTYPE

    def _load_pathway_catalog(
        self,
        path: Path,
    ) -> tuple[pd.DataFrame, dict[str, list[str]], dict[str, str]]:
        raw = self._read_csv(path)
        columns = [str(column).strip() for column in raw.columns]
        raw.columns = columns

        composite_col = columns[0]
        source_col = next((col for col in columns if col.lower() == "source"), columns[1])
        genes_col = next(
            (
                col
                for col in columns
                if "hgnc" in col.lower() or "gene" in col.lower() or "symbol" in col.lower()
            ),
            columns[-1],
        )

        pathway_rows: list[dict[str, object]] = []
        pathway_gene_map: dict[str, list[str]] = {}
        raw_to_clean: dict[str, str] = {}

        labels = []
        for raw_key in raw[composite_col].astype(str):
            label, _ = _split_pathway_key(raw_key)
            labels.append(label)
        display_labels = _rename_duplicate_labels(labels)

        for index, row in raw.iterrows():
            raw_key = str(row[composite_col]).strip()
            pathway_name, pathway_id = _split_pathway_key(raw_key)
            display_name = display_labels[index]
            genes = sorted(
                {
                    gene.strip().upper()
                    for gene in str(row[genes_col]).split(",")
                    if gene.strip()
                }
            )
            pathway_rows.append(
                {
                    "pathway_name": display_name,
                    "pathway_id": pathway_id,
                    "source": row.get(source_col),
                    "member_count": len(genes),
                    "raw_key": raw_key,
                }
            )
            pathway_gene_map[display_name] = genes
            raw_to_clean[raw_key] = display_name

        return pd.DataFrame(pathway_rows), pathway_gene_map, raw_to_clean

    def _build_gene_catalog(
        self,
        tcga: PatientDataset,
        metabric: PatientDataset,
        cell_lines: CellLineCatalog,
    ) -> pd.DataFrame:
        genes = sorted(
            set(tcga.expression.columns)
            | set(metabric.expression.columns)
            | set(cell_lines.expression.columns)
            | set(tcga.proteomics.columns)
            | set(cell_lines.dependency_scores.columns)
        )
        return pd.DataFrame(
            {
                "gene_symbol": genes,
                "has_patient_expression": [
                    gene in tcga.expression.columns or gene in metabric.expression.columns
                    for gene in genes
                ],
                "has_ccle_expression": [gene in cell_lines.expression.columns for gene in genes],
                "has_protein_expression": [gene in tcga.proteomics.columns for gene in genes],
                "has_dependency_score": [
                    gene in cell_lines.dependency_scores.columns for gene in genes
                ],
            }
        )

    def _build_gene_to_drugs(
        self,
        interactions: pd.DataFrame,
        *,
        prism_drug_metadata: pd.DataFrame | None = None,
    ) -> dict[str, list[dict[str, str]]]:
        if interactions.empty and (
            prism_drug_metadata is None or prism_drug_metadata.empty
        ):
            return {}
        gene_column = next(
            (
                column
                for column in interactions.columns
                if column.lower() in {"gene_name", "gene_claim_name", "gene"}
            ),
            interactions.columns[0],
        )
        drug_column = next(
            (
                column
                for column in interactions.columns
                if column.lower() in {"drug_name", "drug_claim_name", "drug"}
            ),
            interactions.columns[-1],
        )
        interaction_type_col = next(
            (column for column in interactions.columns if column.lower() == "interaction_type"),
            None,
        )
        approved_col = next(
            (column for column in interactions.columns if column.lower() == "approved"),
            None,
        )
        immunotherapy_col = next(
            (column for column in interactions.columns if column.lower() == "immunotherapy"),
            None,
        )
        anti_neoplastic_col = next(
            (column for column in interactions.columns if column.lower() == "anti_neoplastic"),
            None,
        )

        gene_to_drugs: dict[str, list[dict[str, str]]] = {}
        for _, row in interactions.iterrows():
            gene = _clean_identifier(row[gene_column])
            if not gene:
                continue
            drug_record = {
                "drug_name": str(row[drug_column]).strip(),
                "interaction_type": (
                    str(row[interaction_type_col]).strip()
                    if interaction_type_col is not None and pd.notna(row[interaction_type_col])
                    else "unspecified"
                ),
                "approved": (
                    str(row[approved_col]).strip()
                    if approved_col is not None and pd.notna(row[approved_col])
                    else "unknown"
                ),
                "immunotherapy": (
                    str(row[immunotherapy_col]).strip()
                    if immunotherapy_col is not None and pd.notna(row[immunotherapy_col])
                    else "unknown"
                ),
                "anti_neoplastic": (
                    str(row[anti_neoplastic_col]).strip()
                    if anti_neoplastic_col is not None and pd.notna(row[anti_neoplastic_col])
                    else "unknown"
                ),
            }
            existing = gene_to_drugs.setdefault(gene, [])
            if drug_record not in existing:
                existing.append(drug_record)

        if prism_drug_metadata is not None and not prism_drug_metadata.empty:
            for _, row in prism_drug_metadata.iterrows():
                target_text = str(row.get("target", "")).strip()
                if not target_text or target_text.upper() in {"NAN", "NA"}:
                    continue
                drug_label = str(row.get("drug_label", row.get("name", ""))).strip()
                phase = str(row.get("phase", "")).strip()
                moa = str(row.get("moa", "")).strip()
                for target in re.split(r"[,;/]", target_text):
                    gene = _clean_identifier(target)
                    if not gene or gene in {"NA", "NAN"}:
                        continue
                    drug_record = {
                        "drug_name": drug_label,
                        "interaction_type": moa if moa and moa.upper() != "NAN" else "PRISM annotated target",
                        "approved": "TRUE" if phase.upper() == "LAUNCHED" else "unknown",
                        "immunotherapy": "unknown",
                        "anti_neoplastic": "unknown",
                        "source": "PRISM Repurposing 20Q2",
                        "phase": phase if phase.upper() != "NAN" else "",
                    }
                    existing = gene_to_drugs.setdefault(gene, [])
                    if drug_record not in existing:
                        existing.append(drug_record)
        return gene_to_drugs

    def _collect_mutation_features(
        self,
        tcga: PatientDataset,
        metabric: PatientDataset,
    ) -> list[str]:
        shared_columns = set(tcga.clinical.columns).intersection(
            metabric.clinical.columns
        )
        return [field for field in TP53_FILTER_FIELDS if field in shared_columns]

    def _build_mutation_catalog(
        self,
        *,
        patients: dict[str, PatientDataset],
        mutation_features: list[str],
    ) -> list[dict]:
        catalog: list[dict] = []
        for feature in mutation_features:
            per_dataset: dict[str, dict[str, int]] = {}
            combined_counts: dict[str, int] = {}
            available_datasets: list[str] = []
            for dataset_name, dataset in patients.items():
                if feature not in dataset.clinical.columns:
                    continue
                values = (
                    dataset.clinical[feature]
                    .dropna()
                    .astype(str)
                    .str.strip()
                    .replace({"": np.nan, "nan": np.nan, "NA": np.nan})
                    .dropna()
                )
                if values.empty:
                    continue
                tokens = (
                    values.str.split("|")
                    .explode()
                    .astype(str)
                    .str.strip()
                    .loc[lambda series: series.ne("")]
                )
                raw_counts = {str(key): int(value) for key, value in tokens.value_counts().items()}
                value_order = TP53_FILTER_VALUE_ORDER.get(feature, [])
                ordered_values = [value for value in value_order if value in raw_counts]
                ordered_values.extend(sorted(set(raw_counts).difference(ordered_values)))
                per_dataset[dataset_name] = {
                    value: raw_counts[value] for value in ordered_values
                }
                available_datasets.append(dataset_name)
                for key, value in per_dataset[dataset_name].items():
                    combined_counts[key] = combined_counts.get(key, 0) + value
            if not available_datasets:
                continue
            catalog.append(
                {
                    "field": feature,
                    "label": self._mutation_filter_label(feature),
                    "description": self._mutation_filter_description(feature),
                    "value_interpretation": self._mutation_filter_value_interpretation(feature),
                    "value_labels": self._mutation_filter_value_labels(feature),
                    "value_order": TP53_FILTER_VALUE_ORDER.get(feature, []),
                    "filter_group": "TP53",
                    "counts_may_overlap": feature != "TP53",
                    "available_datasets": available_datasets,
                    "combined_value_counts": combined_counts,
                    "by_dataset": per_dataset,
                }
            )
        return catalog

    def _mutation_filter_label(self, feature: str) -> str:
        labels = {
            "TP53": "Alteration status",
            TP53_VARIANT_TYPE_FIELD: "Variant type",
            TP53_FUNCTIONAL_EFFECT_FIELD: "Predicted functional effect",
        }
        return labels.get(feature, feature)

    def _mutation_filter_description(self, feature: str) -> str:
        descriptions = {
            "TP53": (
                "Dataset-provided TP53 alteration status. MUT/WT is retained as the source cohort call."
            ),
            TP53_VARIANT_TYPE_FIELD: (
                "Sample-level TP53 consequence categories derived from the source Variant_Classification field. "
                "A sample can contain more than one category."
            ),
            TP53_FUNCTIONAL_EFFECT_FIELD: (
                "Consequence-based TP53 grouping for cohort filtering. This is not an experimental functional assay, "
                "pathogenicity classification, or clinical actionability call."
            ),
        }
        return descriptions.get(feature, feature)

    def _mutation_filter_value_interpretation(self, feature: str) -> dict[str, str]:
        if feature == "TP53":
            return {
                "MUT": "Flagged as TP53-altered in the source clinical cohort file.",
                "WT": "Not flagged as TP53-altered in the source clinical cohort file; a silent or UTR record may still exist.",
            }
        if feature == TP53_VARIANT_TYPE_FIELD:
            return {
                "Missense mutation": "Amino-acid substitution (source class: Missense_Mutation).",
                "Nonsense mutation": "Premature stop-gain (source class: Nonsense_Mutation).",
                "Frameshift mutation": "Frameshift insertion or deletion.",
                "Splice-site mutation": "Canonical splice-site variant.",
                "In-frame indel": "In-frame insertion or deletion.",
                "Splice-region variant": "Splice-region record outside the canonical splice-site group.",
                "Silent mutation": "Synonymous coding variant.",
                "UTR / non-coding variant": "UTR, intronic, or RNA-classified record.",
                "Other / unclassified variant": "Source variant class not covered by the named groups.",
            }
        if feature == TP53_FUNCTIONAL_EFFECT_FIELD:
            return {
                "Predicted protein-altering": "At least one missense, nonsense, frameshift, canonical splice-site, or in-frame TP53 event.",
                "Predicted loss-of-function": "At least one nonsense, frameshift, or canonical splice-site TP53 event. This is a consequence-based prediction, not a functional assay.",
                "Other predicted protein-altering": "At least one missense or in-frame TP53 event; excludes the loss-of-function-like consequence group unless the sample has both event classes.",
                "Non-protein-altering": "At least one silent or UTR/non-coding TP53 record.",
                "Uncertain functional effect": "At least one splice-region or otherwise unclassified TP53 record.",
            }
        return {}

    def _mutation_filter_value_labels(self, feature: str) -> dict[str, str]:
        if feature == "TP53":
            return {
                "MUT": "Mutated / altered (MUT)",
                "WT": "Wild type (WT)",
            }
        return {}

    def _dataset_provenance(self, dataset_name: str) -> dict[str, object]:
        bundle = _source_bundle_summary(
            settings.processed_dir / "source_bundle_20260820_manifest.json"
        )
        source_version = bundle.get("bundle_id") or "20260820_TCGA_METABRIC_CCLE"
        download_date = bundle.get("download_date") or "2026-08-31"
        if dataset_name == "TCGA":
            return {
                "source_portal": "cBioPortal-derived local export",
                "source_version": source_version,
                "download_date": download_date,
                "local_files": [
                    "Clinical_data_TCGA.csv",
                    "Gene_expression_TCGA_20260820.csv",
                    "Signaling_pathway_TCGA.csv",
                    "protein_zscores_TCGA.csv",
                    "Signaling_pathway_Protein.csv",
                ],
                "expression_unit": "cBioPortal RSEM gene-level z-scores relative to all samples",
                "protein_expression_unit": "TCGA protein z-score values from the local protein matrix, keyed by Gene_Symbol and Protein_Name",
                "pathway_unit": "ssGSEA-like pathway scores from the local matrix asset",
                "processing_summary": (
                    "Expression was refreshed from the checksum-verified 2026-08-20 source bundle. "
                    "The existing protein matrix was retained after exact value verification, and existing pathway scores were retained because the bundle did not contain replacement pathway scores. "
                    "Protein-expression target queries are TCGA-only because no METABRIC or CCLE protein matrix is currently loaded. "
                    "Pooled patient analyses intersect retained features across cohorts and remain exploratory rather than batch-adjusted."
                ),
                "subtype_semantics": (
                    "Canonical patient subtype is a transcriptomic harmonization layer derived from source PAM50-like labels. "
                    "It is not a pathology receptor-status assay call."
                ),
            }
        if dataset_name == "METABRIC":
            return {
                "source_portal": "cBioPortal-derived local export",
                "source_version": source_version,
                "download_date": download_date,
                "local_files": [
                    "Clinical_data_METABRIC.csv",
                    "Gene_expression_METABRIC_20260820.csv",
                    "Signaling_pathway_METABRIC.csv",
                ],
                "expression_unit": "cBioPortal Illumina microarray gene-level z-scores relative to diploid samples",
                "pathway_unit": "ssGSEA-like pathway scores from the local matrix asset",
                "processing_summary": (
                    "Expression was refreshed from the checksum-verified 2026-08-20 source bundle. "
                    "Existing pathway scores were retained because the bundle did not contain replacement pathway scores. "
                    "Pooled patient analyses intersect retained features across cohorts and remain exploratory rather than batch-adjusted."
                ),
                "subtype_semantics": (
                    "Canonical patient subtype is a transcriptomic harmonization layer derived from source PAM50-like labels. "
                    "It is not a pathology receptor-status assay call."
                ),
            }
        if dataset_name == "CCLE":
            return {
                "source_portal": "CCLE / DepMap and PRISM Repurposing",
                "source_version": source_version,
                "download_date": download_date,
                "local_files": [
                    "Cell_line_20260820.csv",
                    "Gene_expression_CCLE_20260820.csv",
                    "Drug_Sensitivity_AUC_PRISM_20260820.csv",
                    "Knockdown Dependency Score.csv",
                    "CRISPR_Dependency_Probability_20260820.csv",
                    "RNAi_DEMETER2_Gene_Effect_20260820.csv",
                ],
                "expression_unit": "CCLE log2(TPM+1) cell-line expression",
                "drug_sensitivity_unit": "PRISM 20Q2 secondary-screen dose-response AUC; lower AUC indicates greater sensitivity",
                "dependency_unit": "DepMap CRISPR Chronos dependency scores; lower and more negative values indicate stronger dependency after gene knockout",
                "supplemental_dependency_layers": {
                    "crispr_dependency_probability": "0-1 probability; higher indicates stronger probability of dependency",
                    "demeter2_rnai_gene_effect": "RNAi gene-effect score; lower indicates stronger dependency",
                },
                "processing_summary": (
                    "CCLE expression and PRISM AUC were refreshed from the checksum-verified bundle. PRISM duplicate curves were aggregated by median AUC after STR-profile filtering. "
                    "Chronos, CRISPR dependency probability, and DEMETER2 RNAi are retained as separate non-interchangeable layers. "
                    "The platform computes exploratory target-score versus AUC association and does not infer direct drug targeting or patient response."
                ),
                "subtype_semantics": (
                    "Canonical CCLE subtype is a heuristic lineage-alignment proxy mapped onto patient-style labels. "
                    "It is not equivalent to pathology assay calls or patient PAM50 assignments."
                ),
            }
        return {}

    def _knowledge_layer_provenance(self) -> dict[str, dict[str, object]]:
        chip_atlas = _chip_atlas_asset_summary(
            settings.data_dir / "chip_atlas" / "manifest.json"
        )
        return {
            "pathways": {
                "source_name": "Local pathway gene catalog",
                "source_version": None,
                "download_date": None,
                "local_files": ["Full_Gene_List.csv"],
                "processing_summary": (
                    "Pathway names and gene membership are loaded from the local pathway catalog used to score ssGSEA-like pathway matrices."
                ),
            },
            "drug_interactions": {
                "source_name": "DGIdb-derived local interaction table",
                "source_version": None,
                "download_date": None,
                "local_files": ["interactions.csv"],
                "processing_summary": (
                    "DGIdb-derived interactions are used as annotation support only. They are not equivalent to breast-cancer clinical actionability."
                ),
            },
            "protein_gene_mapping": {
                "source_name": "TCGA protein matrix feature metadata",
                "source_version": None,
                "download_date": None,
                "local_files": ["protein_zscores_TCGA.csv"],
                "processing_summary": (
                    "Protein features are mapped to queryable gene symbols through the Gene_Symbol and Protein_Name columns in the local TCGA protein z-score matrix."
                ),
            },
            "cytosig_cytokine_response": {
                "source_name": "CytoSig via the OmniPath/pypath annotation resource",
                "source_version": "signature.centroid (downloaded 2026-08-03)",
                "download_date": "2026-08-03",
                "local_files": ["omnipath_cytosig_signature.tsv", "omnipath_cytosig_README.md"],
                "source_url": "https://github.com/data2intelligence/CytoSig/blob/master/CytoSig/signature.centroid",
                "sha256": "60a3152afe429a7dbb41fa0597ab9730141ce858af16a35f7063e64bfc239bde",
                "license": "GPL-3.0 upstream repository; OmniPath metadata also marks attribution, share-alike, non-profit use",
                "context_scope": "generic_human",
                "processing_summary": (
                    "Non-zero entries in the CytoSig centroid matrix are exposed as signed gene-by-cytokine consensus perturbation signatures. "
                    "They are not p-values, dose-response estimates, or breast-cancer/subtype-specific observations."
                ),
            },
            "chip_atlas_tf_target": {
                "source_name": "ChIP-Atlas Target Genes",
                "source_version": (
                    f"{chip_atlas.get('genome_build')}; TSS +/-{chip_atlas.get('tss_window_kb')} kb"
                ),
                "download_date": chip_atlas.get("download_date"),
                "local_files": [
                    "chip_atlas/target_genes_analysis.json",
                    "chip_atlas/tf_target_summary.tsv.gz",
                    "chip_atlas/manifest.json",
                ],
                "source_url": chip_atlas.get("source_url"),
                "sha256": chip_atlas.get("output_sha256"),
                "license": chip_atlas.get("license"),
                "context_scope": "generic_human",
                "processing_summary": (
                    f"{chip_atlas.get('processing_summary') or 'Positive ChIP binding scores are summarized by TF-target pair.'} "
                    "Near-TSS binding does not establish regulatory direction, functional effect, or breast-cancer-subtype specificity."
                ),
            },
        }

    def _subtype_counts(self, frame: pd.DataFrame) -> dict[str, int]:
        if "canonical_subtype" not in frame.columns:
            return {}
        counts = (
            frame["canonical_subtype"]
            .fillna(UNASSIGNED_SUBTYPE)
            .value_counts()
            .reindex(CANONICAL_SUBTYPES, fill_value=0)
        )
        return {
            subtype: int(count)
            for subtype, count in counts.items()
            if int(count) > 0
        }

    def _available_survival_endpoints(self, clinical: pd.DataFrame) -> list[dict]:
        items: list[dict] = []
        for endpoint in ("OS", "DFS", "DSS", "PFS"):
            time_column = f"{endpoint.lower()}_months"
            event_column = f"{endpoint.lower()}_event"
            if time_column not in clinical.columns or event_column not in clinical.columns:
                continue
            valid = (
                pd.to_numeric(clinical[time_column], errors="coerce").notna()
                & pd.to_numeric(clinical[event_column], errors="coerce").notna()
            )
            count = int(valid.sum())
            if count == 0:
                continue
            items.append({"key": endpoint, "sample_count": count})
        return items

    def _available_stage_features(self, clinical: pd.DataFrame) -> list[dict]:
        labels = {
            "overall_stage": "Overall Stage",
            "t_stage": "T Stage",
            "n_stage": "N Stage",
            "m_stage": "M Stage",
        }
        items: list[dict] = []
        for feature, label in labels.items():
            if feature not in clinical.columns:
                continue
            count = int(clinical[feature].dropna().shape[0])
            if count == 0:
                continue
            items.append({"key": feature, "label": label, "sample_count": count})
        return items

    def _build_manifest(
        self,
        *,
        tcga: PatientDataset,
        metabric: PatientDataset,
        cell_lines: CellLineCatalog,
        interactions: pd.DataFrame,
        fda_drug_approvals: pd.DataFrame,
        pathway_catalog: pd.DataFrame,
        protein_gene_map: pd.DataFrame,
        mutation_catalog: list[dict],
    ) -> dict:
        patient_survival = {}
        patient_stage = {}
        for dataset in (tcga, metabric):
            patient_survival[dataset.name] = self._available_survival_endpoints(dataset.clinical)
            patient_stage[dataset.name] = self._available_stage_features(dataset.clinical)

        combined_survival: dict[str, dict[str, object]] = {}
        for dataset_name, items in patient_survival.items():
            for item in items:
                entry = combined_survival.setdefault(
                    item["key"],
                    {"key": item["key"], "label": item["key"], "available_datasets": [], "sample_count_by_dataset": {}},
                )
                entry["available_datasets"].append(dataset_name)
                entry["sample_count_by_dataset"][dataset_name] = item["sample_count"]

        combined_stage: dict[str, dict[str, object]] = {}
        for dataset_name, items in patient_stage.items():
            for item in items:
                entry = combined_stage.setdefault(
                    item["key"],
                    {
                        "key": item["key"],
                        "label": item["label"],
                        "available_datasets": [],
                        "sample_count_by_dataset": {},
                    },
                )
                entry["available_datasets"].append(dataset_name)
                entry["sample_count_by_dataset"][dataset_name] = item["sample_count"]

        cytosig_summary = _cytosig_asset_summary(
            settings.raw_data_paths["cytosig_signature_path"]
        )
        chip_atlas_summary = _chip_atlas_asset_summary(
            settings.data_dir / "chip_atlas" / "manifest.json"
        )
        source_bundle = _source_bundle_summary(
            settings.processed_dir / "source_bundle_20260820_manifest.json"
        )
        tp53_mutation_summary = _tp53_mutation_asset_summary(
            settings.processed_dir / "tp53_mutation_manifest.json"
        )

        return {
            "platform_name": settings.app_name,
            "runtime_mode": settings.deployment_mode,
            "source_bundle": source_bundle,
            "runtime_profile": {
                "deployment": settings.deployment_mode,
                "query_model": "artifact-first parquet with in-memory cache; raw CSV fallback",
                "agent_access": [
                    "OpenAPI JSON from FastAPI",
                    "semantic/schema/*.json",
                    "semantic/subtype_mapping.json",
                    "artifacts/metadata.duckdb (optional build output)",
                ],
            },
            "canonical_subtypes": {
                "patient": ["All", *CANONICAL_SUBTYPES],
                "cell_line": ["All", *CANONICAL_SUBTYPES],
            },
            "clinical_guardrails": {
                "research_use_only": "Research use only. Not for diagnosis, prognosis, or treatment selection.",
                "patient_subtype_note": (
                    "Patient subtype labels are transcriptomic canonical groups harmonized from source PAM50-like labels. "
                    "They should not be read as pathology receptor-status calls."
                ),
                "cell_line_subtype_note": (
                    "CCLE subtype labels are heuristic cell-line subtype proxies aligned to patient-style labels. "
                    "They are not pathology assay calls."
                ),
                "drug_panel_note": (
                    "CCLE drug output uses PRISM secondary-screen AUC and is an exploratory expression-versus-AUC association panel; it should not be read as direct target-actionability or predicted patient response."
                ),
                "druggability_note": "DGIdb interaction coverage is annotation support, not clinical actionability.",
                "fda_note": (
                    "FDA Verified requires an exact normalized Drugs@FDA brand-name, active-ingredient, or "
                    "derived base-ingredient match. Not verified means unknown, not confirmed unapproved."
                ),
                "cytosig_note": (
                    "CytoSig values are generic-human consensus expression signatures after cytokine perturbation. "
                    "They are not breast-cancer/subtype-specific observations, p-values, or dose-response estimates."
                ),
                "chip_atlas_note": (
                    "ChIP-Atlas values summarize generic-human ChIP binding near target TSSs for available Target Genes antigens (TFs and others). "
                    "They do not establish activation, repression, functional regulation, or breast-cancer-subtype specificity."
                ),
                "tp53_mutation_note": (
                    "TP53 variant types come from source Variant_Classification values. Predicted functional-effect groups "
                    "are consequence-based filters, not experimental functional assays, pathogenicity classifications, "
                    "or clinical actionability calls."
                ),
            },
            "datasets": [
                {
                    "name": tcga.name,
                    "sample_count": int(tcga.clinical.shape[0]),
                    "gene_count": int(tcga.expression.shape[1]),
                    "pathway_count": int(tcga.pathways.shape[1]),
                    "protein_sample_count": int(tcga.proteomics.shape[0]),
                    "protein_count": int(tcga.proteomics.shape[1]),
                    "protein_pathway_count": int(tcga.protein_pathways.shape[1]),
                    "canonical_subtype_counts": self._subtype_counts(tcga.clinical),
                    "survival_endpoints": patient_survival[tcga.name],
                    "stage_features": patient_stage[tcga.name],
                    "provenance": self._dataset_provenance(tcga.name),
                },
                {
                    "name": metabric.name,
                    "sample_count": int(metabric.clinical.shape[0]),
                    "gene_count": int(metabric.expression.shape[1]),
                    "pathway_count": int(metabric.pathways.shape[1]),
                    "protein_sample_count": int(metabric.proteomics.shape[0]),
                    "protein_count": int(metabric.proteomics.shape[1]),
                    "protein_pathway_count": int(metabric.protein_pathways.shape[1]),
                    "canonical_subtype_counts": self._subtype_counts(metabric.clinical),
                    "survival_endpoints": patient_survival[metabric.name],
                    "stage_features": patient_stage[metabric.name],
                    "provenance": self._dataset_provenance(metabric.name),
                },
                {
                    "name": "CCLE",
                    "sample_count": int(cell_lines.metadata.shape[0]),
                    "gene_count": int(cell_lines.expression.shape[1]),
                    "drug_count": int(cell_lines.drug_sensitivity.shape[1]),
                    "drug_source": "PRISM Repurposing 20Q2 secondary screen",
                    "dependency_cell_line_count": int(cell_lines.dependency_scores.shape[0]),
                    "dependency_gene_count": int(cell_lines.dependency_scores.shape[1]),
                    "canonical_subtype_counts": self._subtype_counts(cell_lines.metadata),
                    "dependency_canonical_subtype_counts": self._subtype_counts(
                        cell_lines.dependency_metadata
                    ),
                    "supplemental_dependency_layers": {
                        "crispr_dependency_probability": source_bundle.get(
                            "crispr_dependency_probability", {}
                        ),
                        "demeter2_rnai_gene_effect": source_bundle.get(
                            "demeter2_rnai", {}
                        ),
                    },
                    "subtype_annotation": "heuristic alignment to patient-style labels",
                    "provenance": self._dataset_provenance("CCLE"),
                },
                {
                    "name": "OmniPath / CytoSig",
                    "kind": "knowledge_base",
                    "gene_count": cytosig_summary["gene_count"],
                    "cytokine_count": cytosig_summary["cytokine_count"],
                    "context_scope": "generic_human",
                    "provenance": self._knowledge_layer_provenance()[
                        "cytosig_cytokine_response"
                    ],
                },
                {
                    "name": "ChIP-Atlas Target Genes",
                    "kind": "knowledge_base",
                    "tf_count": chip_atlas_summary["antigen_count"],
                    "antigen_count": chip_atlas_summary["antigen_count"],
                    "source_antigen_count": chip_atlas_summary.get("source_antigen_count"),
                    "source_antigen_class": chip_atlas_summary.get("source_antigen_class"),
                    "selection_mode": chip_atlas_summary.get("selection_mode"),
                    "unavailable_antigens": chip_atlas_summary.get("unavailable_antigens", []),
                    "tf_target_count": chip_atlas_summary["target_row_count"],
                    "genome_build": chip_atlas_summary.get("genome_build"),
                    "tss_window_kb": chip_atlas_summary.get("tss_window_kb"),
                    "context_scope": "generic_human",
                    "provenance": self._knowledge_layer_provenance()[
                        "chip_atlas_tf_target"
                    ],
                },
                {
                    "name": "FDA Drugs@FDA",
                    "kind": "regulatory_database",
                    "matched_term_count": int(fda_drug_approvals.shape[0]),
                    "normalized_name_count": int(fda_drug_approvals["normalized_name"].nunique()) if not fda_drug_approvals.empty else 0,
                    "snapshot_date": str(fda_drug_approvals["snapshot_date"].iloc[0]) if not fda_drug_approvals.empty else None,
                    "source_url": "https://www.fda.gov/drugs/drug-approvals-and-databases/drugsfda-data-files",
                },
                {
                    "name": "TP53 Variant Events",
                    "kind": "clinical_annotation",
                    "gene": "TP53",
                    "event_count": tp53_mutation_summary.get("event_count", 0),
                    "sample_count": tp53_mutation_summary.get("sample_count", 0),
                    "genome_build": tp53_mutation_summary.get("genome_build"),
                    "available_datasets": sorted(
                        tp53_mutation_summary.get("datasets", {}).keys()
                    ),
                    "classification_policy": tp53_mutation_summary.get(
                        "classification_policy", {}
                    ),
                },
            ],
            "knowledge_layers": {
                "pathways": int(pathway_catalog.shape[0]),
                "drug_interactions": int(interactions.shape[0]),
                "fda_drug_approval_terms": int(fda_drug_approvals.shape[0]),
                "protein_gene_mappings": int(protein_gene_map.shape[0]),
                "cytosig_genes": cytosig_summary["gene_count"],
                "cytosig_cytokines": cytosig_summary["cytokine_count"],
                "chip_atlas_tfs": chip_atlas_summary["antigen_count"],
                "chip_atlas_tf_targets": chip_atlas_summary["target_row_count"],
                "tp53_variant_events": tp53_mutation_summary.get("event_count", 0),
                "provenance": self._knowledge_layer_provenance(),
            },
            "analysis_capabilities": {
                "target_modalities": [
                    {
                        "key": "gene_expression",
                        "label": "Gene expression",
                        "available_datasets": [
                            dataset.name
                            for dataset in (tcga, metabric)
                            if dataset.expression.shape[1] > 0
                        ],
                        "sample_count_by_dataset": {
                            dataset.name: int(dataset.expression.shape[0])
                            for dataset in (tcga, metabric)
                            if dataset.expression.shape[1] > 0
                        },
                    },
                    {
                        "key": "protein_expression",
                        "label": "Protein expression",
                        "available_datasets": [
                            dataset.name
                            for dataset in (tcga, metabric)
                            if dataset.proteomics.shape[1] > 0
                        ],
                        "sample_count_by_dataset": {
                            dataset.name: int(dataset.proteomics.shape[0])
                            for dataset in (tcga, metabric)
                            if dataset.proteomics.shape[1] > 0
                        },
                        "feature_count": int(tcga.proteomics.shape[1]),
                        "mapping_source": "protein_zscores_TCGA.csv Gene_Symbol and Protein_Name columns",
                    },
                ],
                "gene_set_analysis": {
                    "minimum_input_count": 2,
                    "maximum_input_count": 200,
                    "dataset_scope": "exactly_one_patient_dataset",
                    "similarity": "Spearman profile correlation",
                    "distance": "sqrt(2 * (1 - rho))",
                    "clustering": "average-linkage hierarchical clustering with silhouette-supported cuts",
                    "similar_feature_search": "direct per-input Spearman correlations with shared and target-specific views",
                    "input_interactions": "source-backed input-target pairs only; no neighbor expansion or similarity-inferred edges",
                    "shared_rbp_evidence": "source-wide RNA-protein partners; pairwise edges count distinct candidate proteins shared by the two input RNAs across the full result set",
                    "source_networks": "separate STRING, IntAct, ChIP-Atlas, KnockTF, RNAInter RP, ENCORI RP and NPInter RP input-only or one-hop partner networks; overlap before display limits; source-specific roles and direction",
                    "shared_tf_evidence": "source-wide ChIP-Atlas upstream TFs and downstream target genes shared by at least two distinct requested queries",
                    "query_target_survival": "independent median-split log-rank/Cox results; query-set BH-FDR; exact-context source-versioned precompute/cache shared with single-target survival",
                    "pathway_enrichment": "hypergeometric over-representation with Benjamini-Hochberg FDR",
                    "shared_drug_sensitivity": "per-gene CCLE Spearman expression-versus-AUC association",
                    "multi_target_drugs": "DGIdb plus PRISM annotated-target aggregation",
                    "omitted_networks": [
                        "general interaction-neighbor expansion (shared RBP evidence is available as an input-RNA pair projection)",
                        "full TF-network expansion beyond shared ChIP-Atlas evidence tables",
                    ],
                },
                "evidence_annotations": {
                    "prognosis": "dataset-specific exploratory median-split log-rank/Cox screen with request-scoped BH-FDR",
                    "drug_relevance": "DGIdb-derived interactions plus PRISM annotated targets",
                    "fda_verification": "exact normalized FDA Drugs@FDA name/ingredient lookup",
                },
                "cell_line_dependency": {
                    "source": "DepMap CRISPR Chronos",
                    "local_file": "Knockdown Dependency Score.csv",
                    "cell_line_count": int(cell_lines.dependency_scores.shape[0]),
                    "gene_count": int(cell_lines.dependency_scores.shape[1]),
                    "score_interpretation": "Lower and more negative Chronos scores indicate stronger dependency after CRISPR knockout.",
                    "supplemental_non_interchangeable_layers": {
                        "crispr_dependency_probability": source_bundle.get(
                            "crispr_dependency_probability", {}
                        ),
                        "demeter2_rnai_gene_effect": source_bundle.get(
                            "demeter2_rnai", {}
                        ),
                    },
                },
                "survival_endpoints": list(combined_survival.values()),
                "stage_features": list(combined_stage.values()),
                "mutation_filters": mutation_catalog,
            },
            "panel_readiness": {
                "trusted": [
                    {
                        "panel": "gene_gene",
                        "label": "Gene-Gene Correlation",
                        "reason": "Recovers canonical breast cancer marker structure across patient cohorts.",
                    },
                    {
                        "panel": "gene_pathway",
                        "label": "Gene-Pathway Correlation",
                        "reason": "Broad pathway programs are biologically informative, but narrow mechanistic interpretation should stay conservative.",
                    },
                    {
                        "panel": "gene_drug",
                        "label": "CCLE Drug Sensitivity",
                        "reason": "Useful as an exploratory in vitro association panel with explicit small-sample warnings.",
                    },
                ],
                "experimental": [
                    {
                        "panel": "survival",
                        "label": "Survival Analysis",
                        "reason": "Currently pooled, unadjusted, and median-split.",
                    },
                    {
                        "panel": "stage",
                        "label": "Stage Association",
                        "reason": "Still sensitive to coarse and cohort-specific stage encoding.",
                    },
                    {
                        "panel": "druggability",
                        "label": "DGIdb Interaction Coverage",
                        "reason": "Interaction support is not equivalent to breast cancer clinical actionability.",
                    },
                ],
            },
            "semantic_catalog_dir": str(settings.semantic_dir),
        }


data_loader = DataLoader()
