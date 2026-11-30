from __future__ import annotations

import json

from fastapi import APIRouter, HTTPException, Path, Query

from app.api.schemas import (
    DatasetMetadataResponse,
    GeneSearchResponse,
    ManifestResponse,
    MutationFeaturesResponse,
    StageFeaturesResponse,
    StageValuesResponse,
    SubtypeResponse,
    SurvivalEndpointsResponse,
)
from app.services.data_loader import (
    M_STAGE_ORDER,
    N_STAGE_ORDER,
    STAGE_ORDER,
    T_STAGE_ORDER,
    UNASSIGNED_SUBTYPE,
    data_loader,
    tp53_mutation_filter_mask,
    validate_tp53_mutation_filters,
)
from app.services.semantic import semantic_catalog


router = APIRouter(prefix="/api/v1/metadata", tags=["metadata"])


def _ordered_stage_labels(labels: list[str], stage_feature: str) -> list[str]:
    order_lookup = {
        "overall_stage": STAGE_ORDER,
        "t_stage": T_STAGE_ORDER + ["Tis"],
        "n_stage": N_STAGE_ORDER,
        "m_stage": M_STAGE_ORDER,
    }
    order = order_lookup.get(stage_feature, STAGE_ORDER)
    order_index = {label: index for index, label in enumerate(order)}
    return sorted(labels, key=lambda label: (order_index.get(label, len(order_index)), label))


def _parse_csv_items(value: str) -> list[str]:
    return [item.strip() for item in value.split(",") if item.strip()]


def _parse_mutation_filters(value: str) -> dict[str, str]:
    if not value.strip():
        return {}
    parsed = json.loads(value)
    if not isinstance(parsed, dict):
        raise ValueError("mutation_filters must be a JSON object")
    return {str(key): str(item) for key, item in parsed.items() if str(item).strip()}


@router.get(
    "/datasets",
    response_model=DatasetMetadataResponse,
    summary="List loaded datasets and mutation-filter capabilities",
    description="Returns runtime dataset metadata plus dataset-aware mutation filter options used by the UI.",
)
async def get_datasets() -> dict:
    catalog = data_loader.get_catalog()
    return {
        "datasets": catalog.dataset_manifest["datasets"],
        "mutation_filters": catalog.mutation_catalog,
    }


@router.get(
    "/manifest",
    response_model=ManifestResponse,
    summary="Return the runtime manifest",
    description=(
        "Returns the platform manifest with runtime profile, dataset counts, canonical subtypes, "
        "analysis capabilities, and panel readiness classification."
    ),
)
async def get_manifest() -> dict:
    return data_loader.get_catalog().dataset_manifest


@router.get(
    "/subtypes",
    response_model=SubtypeResponse,
    summary="List canonical patient subtype labels",
    description="Returns the current patient-facing canonical subtype vocabulary used by the platform.",
)
async def get_subtypes() -> dict:
    catalog = data_loader.get_catalog()
    return {"canonical_subtypes": catalog.dataset_manifest["canonical_subtypes"]["patient"]}


@router.get(
    "/genes",
    response_model=GeneSearchResponse,
    summary="Autocomplete gene symbols",
    description="Case-insensitive gene-symbol search used by the target input autocomplete.",
)
async def search_genes(
    q: str = Query(default="", max_length=50, description="Case-insensitive substring used to filter gene symbols."),
    limit: int = Query(default=20, ge=1, le=100, description="Maximum number of gene symbols to return."),
    target_modality: str = Query(
        default="gene_expression",
        description="Optional availability filter: `gene_expression` or `protein_expression`.",
    ),
) -> dict:
    catalog = data_loader.get_catalog()
    genes = catalog.gene_catalog["gene_symbol"]
    if target_modality == "protein_expression" and "has_protein_expression" in catalog.gene_catalog.columns:
        genes = genes.loc[catalog.gene_catalog["has_protein_expression"].fillna(False)]
    elif target_modality == "gene_expression" and "has_patient_expression" in catalog.gene_catalog.columns:
        genes = genes.loc[catalog.gene_catalog["has_patient_expression"].fillna(False)]
    if q.strip():
        needle = q.strip().upper()
        genes = genes[genes.str.upper().str.contains(needle, regex=False)]
    return {"items": genes.head(limit).tolist(), "total": int(genes.shape[0])}


@router.get(
    "/stage-features",
    response_model=StageFeaturesResponse,
    summary="List available stage features",
    description="Returns stage features that are actually available in the currently loaded runtime manifest.",
)
async def get_stage_features() -> dict:
    manifest = data_loader.get_catalog().dataset_manifest
    return {"items": manifest["analysis_capabilities"]["stage_features"]}


@router.get(
    "/stage-values",
    response_model=StageValuesResponse,
    summary="List stage group values and sample counts",
    description=(
        "Returns available values for one stage feature after dataset, subtype, mutation-filter, "
        "and target-modality availability filters. Used by the sidebar stage-group selector."
    ),
)
async def get_stage_values(
    stage_feature: str = Query(default="overall_stage", description="Stage feature key: overall_stage, t_stage, n_stage, or m_stage."),
    datasets: str = Query(default="TCGA,METABRIC", description="Comma-separated patient datasets to include."),
    subtype: str = Query(default="All", description="Canonical patient subtype filter."),
    target_modality: str = Query(default="gene_expression", description="gene_expression or protein_expression."),
    mutation_filters: str = Query(default="", description="Optional JSON object matching mutation filter payload syntax."),
) -> dict:
    if stage_feature not in {"overall_stage", "t_stage", "n_stage", "m_stage"}:
        raise HTTPException(status_code=400, detail=f"Unknown stage feature: {stage_feature}")
    try:
        parsed_mutation_filters = _parse_mutation_filters(mutation_filters)
        validate_tp53_mutation_filters(parsed_mutation_filters)
    except (json.JSONDecodeError, ValueError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc

    catalog = data_loader.get_catalog()
    requested_datasets = _parse_csv_items(datasets) or ["TCGA", "METABRIC"]
    counts: dict[str, int] = {}
    warnings: list[str] = []

    for dataset_name in requested_datasets:
        if dataset_name not in catalog.patients:
            warnings.append(f"{dataset_name} is not loaded and was skipped.")
            continue
        dataset = catalog.patients[dataset_name]
        clinical = dataset.clinical.copy()
        if target_modality == "protein_expression":
            if dataset.proteomics.empty:
                warnings.append(f"{dataset_name} has no protein expression matrix and was skipped.")
                continue
            sample_ids = clinical.index.intersection(dataset.proteomics.index)
            if not dataset.protein_pathways.empty:
                sample_ids = sample_ids.intersection(dataset.protein_pathways.index)
            clinical = clinical.loc[sample_ids]
        if subtype != "All":
            clinical = clinical.loc[clinical["canonical_subtype"].fillna(UNASSIGNED_SUBTYPE).eq(subtype)]
        for field, value in parsed_mutation_filters.items():
            clinical = clinical.loc[tp53_mutation_filter_mask(clinical, field, value)]
        if stage_feature not in clinical.columns:
            warnings.append(f"{stage_feature} is not available in {dataset_name}.")
            continue
        value_counts = clinical[stage_feature].dropna().astype(str).value_counts()
        for label, count in value_counts.items():
            counts[label] = counts.get(label, 0) + int(count)

    ordered_items = [
        {"value": label, "label": label, "sample_count": counts[label]}
        for label in _ordered_stage_labels(list(counts), stage_feature)
    ]
    return {
        "stage_feature": stage_feature,
        "items": ordered_items,
        "total_count": int(sum(counts.values())),
        "warnings": warnings,
    }


@router.get(
    "/survival-endpoints",
    response_model=SurvivalEndpointsResponse,
    summary="List available survival endpoints",
    description="Returns survival endpoints that are actually available in the currently loaded runtime manifest.",
)
async def get_survival_endpoints() -> dict:
    manifest = data_loader.get_catalog().dataset_manifest
    return {"items": manifest["analysis_capabilities"]["survival_endpoints"]}


@router.get(
    "/mutation-features",
    response_model=MutationFeaturesResponse,
    summary="List dataset-aware mutation filter options",
    description="Returns the TP53 alteration-status, variant-type, and predicted functional-effect filters with supported datasets and sample counts.",
)
async def get_mutation_features() -> dict:
    catalog = data_loader.get_catalog()
    return {"items": catalog.mutation_catalog}


@router.get(
    "/schema/{entity}",
    summary="Load one semantic schema file",
    description="Returns a machine-readable schema document from `semantic/schema/` by entity name.",
)
async def get_schema(
    entity: str = Path(description="Schema entity name, such as `correlation_response` or `drug_sensitivity_response`."),
) -> dict:
    try:
        return semantic_catalog.load_schema(entity)
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=f"Unknown schema entity: {entity}") from exc
