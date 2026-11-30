from __future__ import annotations

from fastapi import APIRouter, Body, HTTPException

from app.api.schemas import (
    CorrelationScatterRequest,
    CorrelationScatterResponse,
    CorrelationRequest,
    CorrelationResponse,
    DrugSensitivityRequest,
    DrugSensitivityResponse,
    DruggabilityRequest,
    DruggabilityResponse,
    EvidenceAnnotationRequest,
    GeneSetAnalysisRequest,
    SourceNetworkRequest,
    StageRequest,
    StageResponse,
    SurvivalRequest,
    SurvivalResponse,
    TargetExpressionOverviewRequest,
    TargetExpressionOverviewResponse,
)
from app.services.analysis import analysis_service
from app.services.evidence_annotations import evidence_annotation_service
from app.services.gene_set import gene_set_analysis_service
from app.services.source_network import source_network_service


router = APIRouter(prefix="/api/v1/analyze", tags=["analysis"])


@router.post('/source-network', response_model=dict[str, object], summary='Source-specific input and one-hop partner network')
def source_network(request: SourceNetworkRequest) -> dict:
    try:
        return source_network_service.lookup(request)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post(
    "/evidence-annotations",
    response_model=dict[str, object],
    summary="Annotate displayed genes and drugs with prognostic, drug-relevance, and FDA context",
    description=(
        "Runs dataset-specific exploratory median-split survival screening for submitted genes, adds local "
        "drug-gene relevance, and verifies submitted drug names by exact normalized match against an FDA "
        "Drugs@FDA snapshot. Not-verified FDA matches are unknown rather than confirmed unapproved."
    ),
)
async def analyze_evidence_annotations(request: EvidenceAnnotationRequest) -> dict:
    try:
        return evidence_annotation_service.annotate(request)
    except (RuntimeError, ValueError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post(
    "/gene-set",
    response_model=dict[str, object],
    summary="Analyze common properties of a user-supplied gene or protein set",
    description=(
        "Runs cohort-specific Spearman similarity, correlation-distance hierarchical clustering, "
        "pathway over-representation, shared CCLE expression-AUC screening, and DGIdb-derived and "
        "PRISM annotated-target multi-target drug aggregation. It also returns a source-backed "
        "interaction subnetwork restricted to pairs of resolved input targets, without neighbor expansion, "
        "plus source-wide ChIP-Atlas shared upstream TFs and downstream target genes supported by at "
        "least two distinct requested queries. Binding does not establish regulatory direction."
        " Each requested target also gets independent median-split survival statistics and query-set BH-FDR, "
        "sharing exact-context, source-versioned results with the single-target survival endpoint."
    ),
)
async def analyze_gene_set(request: GeneSetAnalysisRequest) -> dict:
    try:
        return gene_set_analysis_service.analyze(request)
    except (RuntimeError, ValueError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post(
    "/correlation",
    response_model=CorrelationResponse,
    summary="Run the primary patient plus CCLE exploratory dashboard query",
    description=(
        "Computes patient gene-gene and gene-pathway correlations, adds an independent CCLE breast cancer cell-line "
        "gene-gene comparison, then attaches the exploratory CCLE expression-versus-AUC drug association block. "
        "CCLE gene correlations are in-vitro associations, not patient-cohort replication tests. "
        "Use this as the main endpoint behind the single-page dashboard."
    ),
)
async def analyze_correlation(
    request: CorrelationRequest = Body(
        ...,
        openapi_examples={
            "single_gene": {
                "summary": "Single-gene pooled patient plus CCLE request",
                "value": {
                    "datasets": ["TCGA", "METABRIC"],
                    "subtype": "All",
                    "mutation_filters": {},
                    "target_type": "gene",
                    "target_items": ["ERBB2"],
                    "correlation_method": "pearson",
                    "apply_subtype_to_ccle": True,
                    "ccle_subtype": "All",
                    "include_full_results": False,
                    "top_n": 10,
                },
            },
            "signature": {
                "summary": "Luminal-like multi-gene signature request",
                "value": {
                    "datasets": ["TCGA", "METABRIC"],
                    "subtype": "LumA",
                    "mutation_filters": {},
                    "target_type": "signature",
                    "target_items": ["ESR1", "PGR", "FOXA1"],
                    "correlation_method": "pearson",
                    "apply_subtype_to_ccle": True,
                    "ccle_subtype": "LumA",
                    "include_full_results": False,
                    "top_n": 10,
                },
            },
        },
    )
) -> dict:
    try:
        return analysis_service.correlation(request)
    except (RuntimeError, ValueError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post(
    "/target-expression-overview",
    response_model=TargetExpressionOverviewResponse,
    summary="Return all-subtype patient and CCLE target-expression distributions",
    description=(
        "Returns one point per retained patient sample and CCLE breast cancer cell line for overview boxplots. "
        "The selected search subtype, stage filters, and alteration filters are intentionally not applied, so every available subtype remains visible."
    ),
)
async def analyze_target_expression_overview(
    request: TargetExpressionOverviewRequest,
) -> dict:
    try:
        return analysis_service.target_expression_overview(request)
    except (RuntimeError, ValueError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post(
    "/correlation-scatter",
    response_model=CorrelationScatterResponse,
    summary="Return patient scatterplot points for one correlation-list feature",
    description=(
        "Returns retained patient-level x/y pairs for the query target score and a selected gene/protein or pathway correlation feature. "
        "This endpoint is intentionally separate from the main correlation response so scatterplot payloads are fetched only on demand."
    ),
)
async def analyze_correlation_scatter(
    request: CorrelationScatterRequest = Body(
        ...,
        openapi_examples={
            "pik3ca_erbb2": {
                "summary": "PIK3CA versus ERBB2 patient scatterplot",
                "value": {
                    "datasets": ["TCGA", "METABRIC"],
                    "subtype": "All",
                    "mutation_filters": {},
                    "stage_filters": {},
                    "target_type": "gene",
                    "target_items": ["PIK3CA"],
                    "target_modality": "gene_expression",
                    "feature_name": "ERBB2",
                    "feature_type": "gene",
                    "correlation_method": "pearson",
                    "stage_feature": "overall_stage",
                },
            },
            "erbb2_pathway": {
                "summary": "ERBB2 versus an ERBB2 pathway score",
                "value": {
                    "datasets": ["TCGA"],
                    "subtype": "All",
                    "mutation_filters": {},
                    "stage_filters": {},
                    "target_type": "gene",
                    "target_items": ["ERBB2"],
                    "target_modality": "gene_expression",
                    "feature_name": "GRB7 events in ERBB2 signaling",
                    "feature_type": "pathway",
                    "correlation_method": "pearson",
                    "stage_feature": "overall_stage",
                },
            },
        },
    )
) -> dict:
    try:
        return analysis_service.correlation_scatter(request)
    except (RuntimeError, ValueError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post(
    "/drug-sensitivity",
    response_model=DrugSensitivityResponse,
    summary="Run the standalone CCLE drug-sensitivity association panel",
    description=(
        "Computes target-score versus drug AUC association across retained CCLE breast cancer cell lines. "
        "This is an exploratory in vitro expression-AUC panel, not direct target-actionability matching."
    ),
)
async def analyze_drug_sensitivity(
    request: DrugSensitivityRequest = Body(
        ...,
        openapi_examples={
            "her2_ccle": {
                "summary": "HER2-focused single-gene CCLE request",
                "value": {
                    "target_type": "gene",
                    "target_items": ["ERBB2"],
                    "subtype": "HER2",
                    "correlation_method": "spearman",
                    "apply_subtype_filter": True,
                    "include_full_results": False,
                    "top_n": 10,
                },
            }
        },
    )
) -> dict:
    try:
        return analysis_service.drug_sensitivity(request)
    except (RuntimeError, ValueError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post(
    "/survival",
    response_model=SurvivalResponse,
    summary="Run the experimental survival panel",
    description=(
        "Runs median-split patient survival analysis with log-rank testing and a guarded Cox-model hazard ratio when "
        "event counts are adequate. Treat this as exploratory rather than an adjusted prognostic model."
    ),
)
async def analyze_survival(
    request: SurvivalRequest = Body(
        ...,
        openapi_examples={
            "os_single_cohort": {
                "summary": "OS analysis in TCGA Basal-like patients",
                "value": {
                    "datasets": ["TCGA"],
                    "subtype": "Basal-like",
                    "mutation_filters": {},
                    "target_type": "gene",
                    "target_items": ["EGFR"],
                    "survival_endpoint": "OS",
                },
            }
        },
    )
) -> dict:
    try:
        return analysis_service.survival(request)
    except (RuntimeError, ValueError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post(
    "/stage",
    response_model=StageResponse,
    summary="Run the experimental patient stage-association panel",
    description=(
        "Compares target-score distributions across retained patient stage groups using a nonparametric group test. "
        "`overall_stage` is the cleanest harmonized option; other stage features remain more cohort-specific."
    ),
)
async def analyze_stage(
    request: StageRequest = Body(
        ...,
        openapi_examples={
            "overall_stage": {
                "summary": "Overall-stage comparison for a proliferation marker",
                "value": {
                    "datasets": ["TCGA", "METABRIC"],
                    "subtype": "All",
                    "mutation_filters": {},
                    "target_type": "gene",
                    "target_items": ["MKI67"],
                    "stage_feature": "overall_stage",
                },
            }
        },
    )
) -> dict:
    try:
        return analysis_service.stage(request)
    except (RuntimeError, ValueError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post(
    "/druggability",
    response_model=DruggabilityResponse,
    summary="Summarize DGIdb-derived interaction coverage for genes and pathways",
    description=(
        "Returns DGIdb-derived interaction coverage for submitted genes and pathways. This is an annotation layer "
        "and should not be interpreted as breast-cancer-specific clinical actionability."
    ),
)
async def analyze_druggability(
    request: DruggabilityRequest = Body(
        ...,
        openapi_examples={
            "gene_and_pathway": {
                "summary": "Inspect DGIdb-derived coverage for common breast-cancer targets",
                "value": {
                    "genes": ["ERBB2", "ESR1", "PIK3CA"],
                    "pathways": ["ERBB2 signaling", "Estrogen response late"],
                },
            }
        },
    )
) -> dict:
    try:
        return analysis_service.druggability(request)
    except (RuntimeError, ValueError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
