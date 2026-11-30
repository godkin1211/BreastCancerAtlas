from __future__ import annotations

from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field


DatasetName = Literal["TCGA", "METABRIC"]
CorrelationMethod = Literal["pearson", "spearman"]
TargetType = Literal["gene", "signature"]
TargetModality = Literal["gene_expression", "protein_expression"]
ScatterFeatureType = Literal["gene", "pathway"]
SubtypeName = Literal["All", "LumA", "LumB", "HER2", "Basal-like", "Normal", "Unassigned/Unknown"]
SurvivalEndpoint = Literal["OS", "DFS", "DSS", "PFS"]
StageFeature = Literal["overall_stage", "t_stage", "n_stage", "m_stage"]


class CohortRequest(BaseModel):
    """Shared patient-cohort filters used by patient-side analyses."""

    datasets: list[DatasetName] = Field(
        default_factory=lambda: ["TCGA"],
        description="Patient datasets to include in the request.",
    )
    subtype: SubtypeName = Field(
        default="All",
        description="Canonical patient subtype filter. `All` keeps every retained subtype.",
    )
    mutation_filters: dict[str, str] = Field(
        default_factory=dict,
        description=(
            "TP53-only cohort filter map returned by `/api/v1/metadata/mutation-features`. "
            "Variant-type and functional-effect values use sample-level membership matching because one sample may contain multiple TP53 events."
        ),
    )
    stage_filters: dict[StageFeature, list[str]] = Field(
        default_factory=dict,
        description="Optional exact-match stage group filters, for example `{ \"t_stage\": [\"T1\", \"T2\"] }`. Empty means no stage-group restriction.",
    )


class TargetRequest(BaseModel):
    """Shared target definition for single-gene or multi-gene signature analysis."""

    target_type: TargetType = Field(
        default="gene",
        description="`gene` for a single gene, `signature` for multi-gene ssGSEA-like scoring.",
    )
    target_items: list[str] = Field(
        min_length=1,
        description="Gene symbols entered by the caller. Multi-gene inputs are scored as a signature when `target_type=signature`.",
    )
    target_modality: TargetModality = Field(
        default="gene_expression",
        description="Target score source. `gene_expression` uses patient transcript matrices; `protein_expression` uses TCGA protein z-scores mapped by Gene_Symbol/Protein_Name.",
    )


class CorrelationRequest(CohortRequest, TargetRequest):
    """Primary dashboard request covering patient correlation plus CCLE drug association."""

    correlation_method: CorrelationMethod = Field(
        default="pearson",
        description="Correlation method used across the patient and CCLE association panels.",
    )
    apply_subtype_to_ccle: bool = Field(
        default=True,
        description=(
            "Legacy compatibility switch used only when `ccle_subtype` is omitted. "
            "When true, CCLE inherits the patient subtype; when false, CCLE uses `All`."
        ),
    )
    ccle_subtype: SubtypeName | None = Field(
        default=None,
        description=(
            "Independent canonical subtype filter for CCLE cell lines. `All` keeps every retained line. "
            "When omitted, the legacy `apply_subtype_to_ccle` behavior is preserved."
        ),
    )
    include_full_results: bool = Field(
        default=False,
        description="When true, include the full tested result lists instead of only top positive and top negative slices.",
    )
    top_n: int = Field(
        default=10,
        ge=3,
        le=50,
        description="Number of top positive and top negative rows to expose in the summary blocks.",
    )
    r_threshold: float = Field(
        default=0.3,
        ge=0.0,
        le=1.0,
        description="Absolute patient target-target correlation threshold used for thresholded target lists and stage heatmap target selection.",
    )
    stage_feature: StageFeature = Field(
        default="overall_stage",
        description="Clinical stage feature used for the stage-stratified target-target correlation heatmap payload.",
    )
    include_stage_heatmap: bool = Field(
        default=True,
        description="Whether to include stage-stratified target-target correlation cells for heatmap rendering.",
    )
    model_config = ConfigDict(
        json_schema_extra={
            "example": {
                "datasets": ["TCGA", "METABRIC"],
                "subtype": "LumA",
                "mutation_filters": {},
                "target_type": "signature",
                "target_items": ["ESR1", "PGR", "FOXA1"],
                "target_modality": "gene_expression",
                "correlation_method": "pearson",
                "apply_subtype_to_ccle": True,
                "ccle_subtype": "HER2",
                "include_full_results": False,
                "top_n": 10,
                "r_threshold": 0.3,
                "stage_feature": "overall_stage",
                "include_stage_heatmap": True,
            }
        }
    )


class DrugSensitivityRequest(TargetRequest):
    """Standalone CCLE expression-versus-AUC association request."""

    subtype: SubtypeName = Field(
        default="All",
        description="Canonical subtype filter applied to CCLE cell lines when `apply_subtype_filter=true`.",
    )
    correlation_method: CorrelationMethod = Field(
        default="pearson",
        description="Correlation method used for target-score versus drug AUC association.",
    )
    apply_subtype_filter: bool = Field(
        default=True,
        description="Whether the selected subtype filter should be applied to the CCLE lines before analysis.",
    )
    include_full_results: bool = Field(
        default=False,
        description="When true, include the full tested drug list in the response.",
    )
    top_n: int = Field(
        default=10,
        ge=3,
        le=50,
        description="Number of top positive and top negative drug rows to expose in the summary block.",
    )
    model_config = ConfigDict(
        json_schema_extra={
            "example": {
                "target_type": "gene",
                "target_items": ["ERBB2"],
                "subtype": "HER2",
                "correlation_method": "spearman",
                "apply_subtype_filter": True,
                "include_full_results": False,
                "top_n": 10,
            }
        }
    )


class SurvivalRequest(CohortRequest, TargetRequest):
    """Experimental patient survival request using median-split target groups."""

    survival_endpoint: SurvivalEndpoint = Field(
        default="OS",
        description="Survival endpoint to analyze. Availability is dataset-aware and should be checked through metadata endpoints.",
    )
    model_config = ConfigDict(
        json_schema_extra={
            "example": {
                "datasets": ["TCGA"],
                "subtype": "Basal-like",
                "mutation_filters": {},
                "target_type": "gene",
                "target_items": ["EGFR"],
                "survival_endpoint": "OS",
            }
        }
    )


class StageRequest(CohortRequest, TargetRequest):
    """Experimental patient stage-association request."""

    stage_feature: StageFeature = Field(
        default="overall_stage",
        description="Stage feature to compare against the target score. `overall_stage` is the cleanest harmonized option.",
    )
    model_config = ConfigDict(
        json_schema_extra={
            "example": {
                "datasets": ["TCGA", "METABRIC"],
                "subtype": "All",
                "mutation_filters": {},
                "target_type": "gene",
                "target_items": ["MKI67"],
                "stage_feature": "overall_stage",
            }
        }
    )


class CorrelationScatterRequest(CohortRequest, TargetRequest):
    """Patient-side scatterplot request for one gene/protein or pathway correlation feature."""

    feature_name: str = Field(
        min_length=1,
        description="Correlation-list feature to plot against the query target score.",
    )
    feature_type: ScatterFeatureType = Field(
        default="gene",
        description=(
            "`gene` reads the retained patient expression/protein matrix; "
            "`pathway` reads the corresponding retained patient pathway-score matrix."
        ),
    )
    correlation_method: CorrelationMethod = Field(
        default="pearson",
        description="Correlation method used for the reported target-versus-feature coefficient.",
    )
    stage_feature: StageFeature = Field(
        default="overall_stage",
        description="Stage feature copied into each point metadata when available.",
    )
    model_config = ConfigDict(
        json_schema_extra={
            "example": {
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
            }
        }
    )


class TargetExpressionOverviewRequest(TargetRequest):
    """Full-cohort target-expression distributions shown above filtered analyses."""

    datasets: list[DatasetName] = Field(
        default_factory=lambda: ["TCGA"],
        min_length=1,
        description=(
            "Patient datasets to include. The overview intentionally retains all canonical subtypes "
            "and does not apply the search subtype, stage, or alteration filters."
        ),
    )
    model_config = ConfigDict(
        json_schema_extra={
            "example": {
                "datasets": ["TCGA"],
                "target_type": "gene",
                "target_items": ["ERBB2"],
                "target_modality": "gene_expression",
            }
        }
    )


class DruggabilityRequest(BaseModel):
    """DGIdb-derived interaction coverage request for genes and pathways."""

    genes: list[str] = Field(
        default_factory=list,
        description="Gene symbols to annotate with DGIdb-derived interaction coverage.",
    )
    pathways: list[str] = Field(
        default_factory=list,
        description="Pathway names to annotate through their mapped member genes.",
    )
    model_config = ConfigDict(
        json_schema_extra={
            "example": {
                "genes": ["ERBB2", "ESR1"],
                "pathways": ["ERBB2 signaling", "Estrogen response late"],
            }
        }
    )


class EvidenceAnnotationRequest(CohortRequest):
    """Batch prognostic, drug-relevance, and FDA verification annotations."""

    genes: list[str] = Field(
        default_factory=list,
        max_length=200,
        description="Gene symbols to annotate with cohort-specific survival and drug-interaction evidence.",
    )
    drugs: list[str] = Field(
        default_factory=list,
        max_length=500,
        description="Drug labels to verify by exact normalized name against the local Drugs@FDA snapshot.",
    )
    target_modality: TargetModality = Field(
        default="gene_expression",
        description="Patient matrix used for the exploratory gene-level survival screen.",
    )
    survival_endpoint: SurvivalEndpoint = Field(
        default="OS",
        description="Endpoint used for cohort-specific exploratory prognostic annotations.",
    )
    prognostic_fdr_threshold: float = Field(
        default=0.10,
        ge=0.001,
        le=0.25,
        description="Within-dataset BH-FDR threshold used to label an exploratory prognostic signal.",
    )


class SourceNetworkRequest(BaseModel):
    target_items: list[str] = Field(min_length=2, max_length=200)
    source: Literal['STRING', 'IntAct', 'ChIP-Atlas', 'KnockTF', 'RNAInter', 'ENCORI', 'NPInter'] = 'STRING'
    view: Literal['among', 'partners'] = 'among'
    direction: Literal['both', 'upstream', 'downstream', 'input_rna', 'input_protein'] = 'both'
    shared_only: bool = False
    partner_limit: Literal[10, 20, 50] = 20
    include_full_results: bool = False


class GeneSetAnalysisRequest(CohortRequest):
    """Cohort-specific similarity, enrichment, and shared-drug analysis for a molecular set."""

    datasets: list[DatasetName] = Field(
        default_factory=lambda: ["TCGA"],
        min_length=1,
        max_length=1,
        description="Exactly one patient dataset; set distances are not pooled across unadjusted cohorts.",
    )
    target_items: list[str] = Field(
        min_length=2,
        max_length=200,
        description="Two to 200 distinct HGNC gene symbols entered by the caller.",
    )
    target_modality: TargetModality = Field(
        default="gene_expression",
        description=(
            "Molecular profile used for similarity. Gene expression is available in TCGA or METABRIC; "
            "protein expression is available in TCGA only."
        ),
    )
    ccle_subtype: SubtypeName = Field(
        default="All",
        description="Independent CCLE subtype context used for shared expression-AUC associations.",
    )
    survival_endpoint: SurvivalEndpoint = Field(default="OS", description="Endpoint for independent per-query survival results.")
    max_clusters: int = Field(
        default=6,
        ge=2,
        le=10,
        description="Upper bound considered when silhouette-supported hierarchical clusters are selected.",
    )
    similar_limit: int = Field(
        default=12,
        ge=3,
        le=30,
        description=(
            "Maximum number of similar measured features returned for the shared view and for each "
            "individual input-target view."
        ),
    )
    shared_tf_limit: int = Field(
        default=100,
        ge=1,
        le=500,
        description="Maximum shared ChIP-Atlas upstream TFs and downstream target genes per direction.",
    )
    pathway_limit: int = Field(
        default=20,
        ge=5,
        le=50,
        description="Maximum pathway over-representation rows returned for the full set and each cluster.",
    )
    drug_limit: int = Field(
        default=20,
        ge=5,
        le=50,
        description="Maximum shared drug-sensitivity and multi-target drug rows returned.",
    )
    min_shared_sensitive_genes: int = Field(
        default=2,
        ge=2,
        le=50,
        description="Minimum distinct input genes with negative CCLE expression-AUC association for a drug.",
    )
    min_target_genes: int = Field(
        default=2,
        ge=2,
        le=50,
        description=(
            "Minimum distinct input genes with DGIdb-derived or PRISM annotated-target support "
            "for a multi-target drug."
        ),
    )
    model_config = ConfigDict(
        json_schema_extra={
            "example": {
                "datasets": ["TCGA"],
                "subtype": "LumA",
                "mutation_filters": {},
                "stage_filters": {},
                "target_items": ["ESR1", "PGR", "FOXA1"],
                "target_modality": "gene_expression",
                "ccle_subtype": "All",
                "max_clusters": 6,
                "similar_limit": 12,
                "pathway_limit": 20,
                "drug_limit": 20,
                "min_shared_sensitive_genes": 2,
                "min_target_genes": 2,
            }
        }
    )


class ResultRow(BaseModel):
    """One tested association row inside a result block."""

    name: str = Field(description="Feature label, such as a gene symbol, pathway name, or drug name.")
    entity_type: str = Field(description="Feature family for the row, such as `gene`, `pathway`, or `drug`.")
    r: float | None = Field(default=None, description="Correlation coefficient for this target-versus-feature association.")
    p_value: float | None = Field(default=None, description="Nominal p-value for this row before multiple-testing adjustment.")
    fdr: float | None = Field(default=None, description="Benjamini-Hochberg adjusted significance for this row.")
    n: int | None = Field(default=None, description="Pairwise valid sample or cell-line count used for this specific row.")
    direction: Literal["positive", "negative", "neutral"] | None = Field(
        default=None,
        description="Direction implied by the correlation sign.",
    )
    is_self_correlation: bool = Field(
        default=False,
        description="Whether this is the single-gene target's diagonal self-correlation reference row (r=1), rather than an independently tested association.",
    )
    support_note: str | None = Field(
        default=None,
        description="Guardrail note, currently used mainly for sparse CCLE drug rows.",
    )
    outlier_diagnostic_evaluated: bool = Field(
        default=False,
        description="Whether leave-one-out Pearson robustness diagnostics were evaluated for this ranked row.",
    )
    outlier_driven: bool = Field(
        default=False,
        description="Whether one sample changes Pearson r by at least the configured leave-one-out warning threshold for a displayed patient-gene row.",
    )
    pearson_r: float | None = Field(default=None, description="Pearson correlation used by the displayed-row robustness check.")
    spearman_r: float | None = Field(default=None, description="Spearman correlation over the same paired samples for comparison.")
    max_leave_one_out_delta: float | None = Field(default=None, description="Largest absolute change in Pearson r after removing one paired sample.")
    most_influential_sample_id: str | None = Field(default=None, description="Sample whose removal changes Pearson r the most.")
    pearson_without_most_influential: float | None = Field(default=None, description="Pearson r after removing the most influential sample.")
    is_druggable: bool = Field(default=False, description="Whether DGIdb-derived interaction support exists for this row.")
    drugs: list[str] = Field(default_factory=list, description="Matched drugs from the DGIdb-derived annotation layer, when available.")
    breast_cancer_drug: bool = Field(default=False, description="Whether this drug row matches the local breast-cancer drug annotation list.")
    breast_cancer_drugs: list[str] = Field(default_factory=list, description="Matched local breast-cancer drug labels for this row.")
    interaction_tier: str | None = Field(
        default=None,
        description="Tiered DGIdb-derived interaction summary such as `approved_antineoplastic` or `interaction_only`.",
    )
    source: str | None = Field(default=None, description="Primary source database for pathway rows, when available.")
    pathway_id: str | None = Field(default=None, description="Source pathway identifier for pathway rows, when available.")
    member_count: int | None = Field(default=None, description="Number of member genes in the source pathway catalog row, when available.")
    replication_status: Literal[
        "replicated",
        "partial",
        "discordant",
        "not_replicated",
        "single_dataset",
    ] | None = Field(
        default=None,
        description="Cross-dataset support label for pooled patient rows.",
    )
    replicated_in_datasets: list[str] = Field(
        default_factory=list,
        description="Patient datasets that supported the pooled row with matching direction and FDR <= 0.05.",
    )
    tested_in_datasets: list[str] = Field(
        default_factory=list,
        description="Patient datasets in which the row was testable, regardless of replication outcome.",
    )
    consensus_tier: Literal["strong", "moderate", "weak", "discordant", "single_dataset"] | None = Field(
        default=None,
        description="Cross-cohort consensus tier used to rank pooled patient rows more conservatively.",
    )
    consensus_score: float | None = Field(
        default=None,
        description="Internal consensus ranking score used for pooled patient ordering. Higher means stronger cross-cohort agreement.",
    )
    consensus_support_fraction: float | None = Field(
        default=None,
        description="Fraction of tested patient datasets that supported the pooled row with matching direction and FDR <= 0.05.",
    )
    consensus_mean_abs_r: float | None = Field(
        default=None,
        description="Mean absolute within-dataset correlation magnitude across tested patient cohorts, when available.",
    )


class ConfidenceSummary(BaseModel):
    """Compact interpretability signal attached to an analysis block."""

    level: Literal["high", "medium", "low"] = Field(description="Current confidence tier for the block under the retained data and warnings.")
    reasons: list[str] = Field(default_factory=list, description="Machine-readable reasons that drove the assigned confidence tier.")
    sample_count: int | None = Field(default=None, description="Retained analyzable sample or cell-line count for the block.")
    top_fdr: float | None = Field(default=None, description="Best FDR observed in the block, when applicable.")


class ConsensusSummary(BaseModel):
    available: bool = Field(default=False, description="Whether the block includes cross-cohort consensus annotations.")
    strong: int = Field(default=0, description="Rows with replicated significance and direction across tested patient cohorts.")
    moderate: int = Field(default=0, description="Rows with at least one supportive cohort and no sign discordance.")
    weak: int = Field(default=0, description="Rows with limited or direction-only support across patient cohorts.")
    discordant: int = Field(default=0, description="Rows with sign disagreement across tested patient cohorts.")
    single_dataset: int = Field(default=0, description="Rows originating from a single retained patient dataset only.")


class ResultBlock(BaseModel):
    """Shared ranked-result container used by correlation and drug panels."""

    top_positive: list[ResultRow] = Field(default_factory=list, description="Top positive rows ranked by correlation strength.")
    top_negative: list[ResultRow] = Field(default_factory=list, description="Top negative rows ranked by correlation strength.")
    full_results: list[ResultRow] = Field(default_factory=list, description="Full tested result list when explicitly requested.")
    total_results: int = Field(description="Total number of tested rows in this block.")
    interpretation: str | None = Field(default=None, description="Human-readable sign convention or interpretive note for the block.")
    confidence: ConfidenceSummary = Field(description="Compact trust summary for the block.")
    consensus_summary: ConsensusSummary = Field(
        default_factory=ConsensusSummary,
        description="Cross-cohort consensus counts for pooled patient blocks. Empty/default for non-pooled or non-patient blocks.",
    )
    effect_distribution: dict[str, Any] = Field(
        default_factory=dict,
        description="Compact effect-rank distribution used by visualization panels, currently populated for CCLE drug rows.",
    )


class DatasetBreakdown(BaseModel):
    dataset: str
    sample_count: int
    subtype_counts: dict[str, int] = Field(default_factory=dict)
    event_count: int | None = None
    group_counts: dict[str, int] = Field(default_factory=dict)


class TargetResolution(BaseModel):
    requested_items: list[str] = Field(default_factory=list)
    resolved_items: list[str] = Field(default_factory=list)
    missing_items: list[str] = Field(default_factory=list)
    scoring_mode: str
    target_modality: TargetModality = "gene_expression"
    resolved_feature_details: list[dict[str, Any]] = Field(default_factory=list)


class TargetExpressionPoint(BaseModel):
    observation_id: str
    observation_label: str
    dataset: str
    subtype: str
    value: float


class TargetExpressionPanel(BaseModel):
    available: bool = True
    observation_type: Literal["patient_sample", "cell_line"]
    observation_count: int = 0
    value_label: str
    target_resolution: TargetResolution | None = None
    points: list[TargetExpressionPoint] = Field(default_factory=list)
    unavailable_reason: str | None = None


class GroupSummary(BaseModel):
    label: str
    n: int
    median: float | None = None
    q1: float | None = None
    q3: float | None = None
    minimum: float | None = None
    maximum: float | None = None
    values: list[float] = Field(default_factory=list)


class KMPoint(BaseModel):
    time: float
    survival_probability: float


class CurveSeries(BaseModel):
    label: str
    points: list[KMPoint] = Field(default_factory=list)


class ThresholdedCorrelationTargets(BaseModel):
    r_threshold: float
    positive: list[ResultRow] = Field(default_factory=list)
    negative: list[ResultRow] = Field(default_factory=list)
    positive_count: int = 0
    negative_count: int = 0


class StageCorrelationCell(BaseModel):
    stage: str
    r: float | None = None
    p_value: float | None = None
    fdr: float | None = None
    n: int
    support_note: str | None = None


class StageCorrelationHeatmapRow(BaseModel):
    target: str
    direction: Literal["positive", "negative", "neutral"] | None = None
    overall_r: float | None = None
    overall_fdr: float | None = None
    cells: list[StageCorrelationCell] = Field(default_factory=list)


class StageCorrelationHeatmap(BaseModel):
    stage_feature: StageFeature = "overall_stage"
    threshold: float = 0.3
    rows: list[StageCorrelationHeatmapRow] = Field(default_factory=list)
    stages: list[str] = Field(default_factory=list)
    warnings: list[str] = Field(default_factory=list)


class CorrelationResultPayload(BaseModel):
    gene_gene: ResultBlock
    ccle_gene_gene: ResultBlock | None = Field(
        default=None,
        description="CCLE breast cancer cell-line gene-to-gene correlation block using the independent CCLE subtype filter.",
    )
    gene_pathway: ResultBlock
    gene_drug: ResultBlock
    patient_dataset_support: dict[str, Any] = Field(default_factory=dict)
    thresholded_targets: ThresholdedCorrelationTargets = Field(default_factory=lambda: ThresholdedCorrelationTargets(r_threshold=0.3))
    ccle_thresholded_targets: ThresholdedCorrelationTargets = Field(
        default_factory=lambda: ThresholdedCorrelationTargets(r_threshold=0.3),
        description="Positive and negative CCLE gene-correlation lists at the requested absolute-r threshold.",
    )
    stage_correlation_heatmap: StageCorrelationHeatmap = Field(default_factory=StageCorrelationHeatmap)


class CorrelationResponse(BaseModel):
    request: CorrelationRequest
    cohort_definition: dict[str, Any]
    data_sources: list[str]
    method: dict[str, Any]
    result: CorrelationResultPayload
    statistics: dict[str, Any]
    warnings: list[str]


class TargetExpressionOverviewResponse(BaseModel):
    request: TargetExpressionOverviewRequest
    scope: Literal["all_subtypes_unfiltered"] = "all_subtypes_unfiltered"
    patient: TargetExpressionPanel
    ccle: TargetExpressionPanel
    method: dict[str, Any]
    warnings: list[str] = Field(default_factory=list)


class ScatterPoint(BaseModel):
    sample_id: str
    x: float
    y: float
    dataset: str
    subtype: str | None = None
    stage: str | None = None
    is_most_influential: bool = False


class ScatterTrendline(BaseModel):
    slope: float | None = None
    intercept: float | None = None
    x1: float | None = None
    y1: float | None = None
    x2: float | None = None
    y2: float | None = None


class ScatterCentralView(BaseModel):
    lower_quantile: float
    upper_quantile: float
    x_min: float
    x_max: float
    y_min: float
    y_max: float
    n: int
    excluded_count: int
    trendline: ScatterTrendline = Field(default_factory=ScatterTrendline)


class ScatterDiagnostics(BaseModel):
    pearson_r: float | None = None
    spearman_r: float | None = None
    pearson_spearman_delta: float | None = None
    max_leave_one_out_delta: float | None = None
    most_influential_sample_id: str | None = None
    pearson_without_most_influential: float | None = None
    outlier_driven: bool = False
    rank_disagreement: bool = False
    leave_one_out_warning_threshold: float
    rank_disagreement_warning_threshold: float
    central_view: ScatterCentralView


class CorrelationScatterResponse(BaseModel):
    request: CorrelationScatterRequest
    cohort_definition: dict[str, Any]
    method: dict[str, Any]
    target_resolution: TargetResolution
    feature_name: str
    feature_entity_type: str
    x_label: str
    y_label: str
    r: float | None = None
    n: int
    points: list[ScatterPoint] = Field(default_factory=list)
    trendline: ScatterTrendline = Field(default_factory=ScatterTrendline)
    diagnostics: ScatterDiagnostics
    warnings: list[str] = Field(default_factory=list)


class DrugSensitivityResponse(BaseModel):
    request: DrugSensitivityRequest
    cohort_definition: dict[str, Any]
    data_sources: list[str]
    method: dict[str, Any]
    result: ResultBlock
    statistics: dict[str, Any]
    warnings: list[str]


class SurvivalResult(BaseModel):
    threshold: float
    high_group_n: int
    low_group_n: int
    high_group_events: int
    low_group_events: int
    event_count: int
    log_rank_p_value: float
    hazard_ratio: float | None = None
    hazard_ratio_ci: list[float | None] = Field(default_factory=list)
    curves: list[CurveSeries] = Field(default_factory=list)
    confidence: ConfidenceSummary


class SurvivalResponse(BaseModel):
    request: SurvivalRequest
    cohort_definition: dict[str, Any]
    data_sources: list[str]
    method: dict[str, Any]
    result: SurvivalResult
    warnings: list[str]


class StageResult(BaseModel):
    groups: list[GroupSummary] = Field(default_factory=list)
    p_value: float
    confidence: ConfidenceSummary


class StageResponse(BaseModel):
    request: StageRequest
    cohort_definition: dict[str, Any]
    data_sources: list[str]
    method: dict[str, Any]
    result: StageResult
    warnings: list[str]


class InteractionGeneRow(BaseModel):
    gene_symbol: str
    target_view: str = "rna_gene"
    target_molecule: str = "RNA/gene"
    has_protein_product: bool = False
    protein_products: list[str] = Field(default_factory=list)
    has_interaction: bool
    interaction_tier: str
    matched_drug_count: int
    approved_antineoplastic_drug_count: int
    breast_cancer_drug_count: int = 0
    breast_cancer_drugs: list[str] = Field(default_factory=list)
    approved_drugs: list[str] = Field(default_factory=list)
    drugs: list[str] = Field(default_factory=list)
    interaction_types: list[str] = Field(default_factory=list)


class InteractionPathwayRow(BaseModel):
    pathway_name: str
    target_view: str = "rna_gene"
    target_molecule: str = "RNA/gene"
    matched_genes: list[str] = Field(default_factory=list)
    source_matched_gene_count: int = 0
    protein_target_genes: list[str] = Field(default_factory=list)
    protein_product_count: int = 0
    has_interaction: bool
    interaction_tier: str
    matched_drug_count: int
    approved_antineoplastic_drug_count: int
    breast_cancer_drug_count: int = 0
    breast_cancer_drugs: list[str] = Field(default_factory=list)
    drugs: list[str] = Field(default_factory=list)


class DruggabilitySummary(BaseModel):
    genes_with_any_interaction_count: int
    genes_with_approved_antineoplastic_count: int
    genes_with_breast_cancer_drug_count: int = 0
    pathways_with_any_interaction_count: int
    pathways_with_approved_antineoplastic_count: int
    pathways_with_breast_cancer_drug_count: int = 0


class DruggabilityView(BaseModel):
    genes: list[InteractionGeneRow] = Field(default_factory=list)
    pathways: list[InteractionPathwayRow] = Field(default_factory=list)
    summary: DruggabilitySummary


class DruggabilityResult(DruggabilityView):
    target_views: dict[str, DruggabilityView] = Field(default_factory=dict)


class DruggabilityResponse(BaseModel):
    request: DruggabilityRequest
    data_sources: list[str]
    result: DruggabilityResult
    warnings: list[str]


class RelationshipLookupResponse(BaseModel):
    query_gene: str
    dataset: str
    subtype: SubtypeName
    ccle_subtype: SubtypeName
    target_modality: TargetModality = "gene_expression"
    result: dict[str, Any]
    warnings: list[str] = Field(default_factory=list)


class BrowseSubtypeResponse(BaseModel):
    request: dict[str, Any]
    subtype_distributions: list[dict[str, Any]] = Field(default_factory=list)
    expression: dict[str, Any] | None
    dependency: dict[str, Any] | None
    warnings: list[str] = Field(default_factory=list)


class DatasetMetadataResponse(BaseModel):
    datasets: list[dict[str, Any]]
    mutation_filters: list[dict[str, Any]]


class ManifestResponse(BaseModel):
    platform_name: str
    runtime_mode: str | None = None
    runtime_profile: dict[str, Any] = Field(default_factory=dict)
    canonical_subtypes: dict[str, list[str]] = Field(default_factory=dict)
    clinical_guardrails: dict[str, Any] = Field(default_factory=dict)
    datasets: list[dict[str, Any]] = Field(default_factory=list)
    knowledge_layers: dict[str, Any] = Field(default_factory=dict)
    analysis_capabilities: dict[str, Any] = Field(default_factory=dict)
    panel_readiness: dict[str, Any] = Field(default_factory=dict)
    semantic_catalog_dir: str | None = None


class SubtypeResponse(BaseModel):
    canonical_subtypes: list[str] = Field(default_factory=list)


class GeneSearchResponse(BaseModel):
    items: list[str] = Field(default_factory=list)
    total: int


class StageFeaturesResponse(BaseModel):
    items: list[dict[str, Any]] = Field(default_factory=list)


class StageValuesResponse(BaseModel):
    stage_feature: StageFeature
    items: list[dict[str, Any]] = Field(default_factory=list)
    total_count: int = 0
    warnings: list[str] = Field(default_factory=list)


class SurvivalEndpointsResponse(BaseModel):
    items: list[dict[str, Any]] = Field(default_factory=list)


class MutationFeaturesResponse(BaseModel):
    items: list[dict[str, Any]] = Field(default_factory=list)
