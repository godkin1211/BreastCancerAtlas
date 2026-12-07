from __future__ import annotations

import hashlib
import json
import re
import warnings as python_warnings
from math import isnan
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import kruskal, mannwhitneyu, t as student_t

from app.api.schemas import (
    CorrelationRequest,
    CorrelationScatterRequest,
    DrugSensitivityRequest,
    DruggabilityRequest,
    StageRequest,
    SurvivalRequest,
    TargetExpressionOverviewRequest,
)
from app.core.config import settings
from app.services.analysis_cache import analysis_response_cache
from app.services.rank_correlation import pairwise_spearman
from app.services.cache import TTLCache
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
from app.services.ssgsea import single_signature_ssgsea


SCATTER_LEAVE_ONE_OUT_WARNING_DELTA = 0.2
SCATTER_RANK_DISAGREEMENT_WARNING_DELTA = 0.3
SCATTER_CENTRAL_LOWER_QUANTILE = 0.005
SCATTER_CENTRAL_UPPER_QUANTILE = 0.995


class AnalysisService:
    def __init__(self):
        self.cache = TTLCache(
            ttl_seconds=settings.cache_ttl_seconds,
            max_entries=settings.cache_max_entries,
        )

    def correlation(self, request: CorrelationRequest) -> dict[str, Any]:
        cache_key = self._build_cache_key("correlation", request.model_dump())
        cached = self.cache.get(cache_key)
        if cached is not None:
            cached = self._attach_ccle_gene_correlation(cached, request)
            cached = self._annotate_correlation_response_pathway_sources(cached)
            return self._annotate_correlation_response_breast_cancer_drugs(cached)
        disk_cached = analysis_response_cache.get("correlation", request.model_dump())
        if disk_cached is not None:
            disk_cached = self._attach_ccle_gene_correlation(disk_cached, request)
            disk_cached = self._annotate_correlation_response_pathway_sources(disk_cached)
            disk_cached = self._annotate_correlation_response_breast_cancer_drugs(disk_cached)
            self.cache.set(cache_key, disk_cached)
            return disk_cached

        ccle_subtype = (
            request.ccle_subtype
            if request.ccle_subtype is not None
            else request.subtype if request.apply_subtype_to_ccle else "All"
        )
        patient_context = self._build_patient_context(
            datasets=request.datasets,
            subtype=request.subtype,
            mutation_filters=request.mutation_filters,
            stage_filters=request.stage_filters,
            target_modality=request.target_modality,
        )
        target_result = self._build_target_vector(
            matrix=patient_context["expression"],
            target_items=request.target_items,
            target_type=request.target_type,
            target_modality=request.target_modality,
        )

        gene_frame = self._correlate_matrix(
            matrix=patient_context["expression"],
            target=target_result["series"],
            method=request.correlation_method,
            entity_type="protein" if request.target_modality == "protein_expression" else "gene",
            exclude=set(target_result["resolved_items"]),
        )
        gene_frame = self._annotate_frame(gene_frame, "gene")

        pathway_frame = self._correlate_matrix(
            matrix=patient_context["pathways"],
            target=target_result["series"],
            method=request.correlation_method,
            entity_type="pathway",
        )
        pathway_frame = self._annotate_frame(pathway_frame, "pathway")

        patient_dataset_support, patient_support_warnings, patient_support_frames = self._build_patient_dataset_support(
            dataset_contexts=patient_context["dataset_contexts"],
            request=request,
        )
        gene_frame = self._annotate_patient_replication(
            frame=gene_frame,
            dataset_frames=patient_support_frames["gene_gene"],
        )
        pathway_frame = self._annotate_patient_replication(
            frame=pathway_frame,
            dataset_frames=patient_support_frames["gene_pathway"],
        )
        if request.correlation_method == "pearson":
            gene_frame = self._annotate_ranked_scatter_sensitivity(
                frame=gene_frame,
                matrix=patient_context["expression"],
                target=target_result["series"],
            )
        thresholded_targets = self._thresholded_targets_payload(
            gene_frame,
            r_threshold=request.r_threshold,
        )
        thresholded_targets = self._add_self_correlation_reference(
            thresholded_targets,
            request=request,
            target_result=target_result,
            entity_type=(
                "protein"
                if request.target_modality == "protein_expression"
                else "gene"
            ),
        )
        stage_heatmap = (
            self._stage_correlation_heatmap_payload(
                patient_context=patient_context,
                target_result=target_result,
                candidate_frame=gene_frame,
                method=request.correlation_method,
                stage_feature=request.stage_feature,
                r_threshold=request.r_threshold,
            )
            if request.include_stage_heatmap
            else self._empty_stage_correlation_heatmap(
                stage_feature=request.stage_feature,
                r_threshold=request.r_threshold,
                warnings=["Stage correlation heatmap was not requested."],
            )
        )

        drug_warnings: list[str] = []
        ccle_target_resolution = None
        drug_target = None
        if request.target_modality == "protein_expression":
            cell_context = None
            drug_frame = self._empty_result_frame()
            drug_warnings.append(
                "CCLE drug association is unavailable for protein-expression target queries because no CCLE protein matrix is loaded."
            )
        else:
            try:
                cell_context = self._build_cellline_context(
                    subtype=ccle_subtype,
                    apply_subtype_filter=ccle_subtype != "All",
                )
                drug_target = self._build_target_vector(
                    matrix=cell_context["expression"],
                    target_items=request.target_items,
                    target_type=request.target_type,
                    target_modality="gene_expression",
                )
                drug_frame = self._correlate_matrix(
                    matrix=cell_context["drug_sensitivity"],
                    target=drug_target["series"],
                    method=request.correlation_method,
                    entity_type="drug",
                )
                drug_frame = self._annotate_breast_cancer_drug_frame(drug_frame)
                ccle_target_resolution = self._target_resolution_payload(
                    request.target_items,
                    drug_target,
                )
                if sorted(target_result["resolved_items"]) != sorted(drug_target["resolved_items"]):
                    drug_warnings.append(
                        "Target resolution differs between patient and CCLE matrices; inspect patient_target_resolution and ccle_target_resolution before cross-modal interpretation."
                    )
                drug_warnings.extend(cell_context["warnings"])
                drug_warnings.extend(drug_target["warnings"])
                drug_warnings.extend(
                    self._ccle_display_support_warnings(
                        frame=drug_frame,
                        top_n=request.top_n,
                    )
                )
            except ValueError as exc:
                cell_context = None
                drug_frame = self._empty_result_frame()
                drug_warnings.append(str(exc))

        patient_panel_warnings = target_result["warnings"] + patient_context["warnings"] + patient_support_warnings
        warnings = patient_panel_warnings + drug_warnings
        if len(patient_context["contributing_datasets"]) > 1:
            warnings.append(
                "Patient pooled correlations concatenate TCGA and METABRIC after feature intersection; this view is exploratory and not batch-adjusted. Review per-dataset support before treating a hit as replicated."
            )
            patient_panel_warnings.append(
                "Patient pooled correlations concatenate TCGA and METABRIC after feature intersection; this view is exploratory and not batch-adjusted. Review per-dataset support before treating a hit as replicated."
            )

        response = {
            "request": request.model_dump(),
            "cohort_definition": {
                "patient_sample_count": int(patient_context["clinical"].shape[0]),
                "ccle_sample_count": int(cell_context["metadata"].shape[0]) if cell_context is not None else 0,
                "requested_patient_datasets": request.datasets,
                "contributing_patient_datasets": patient_context["contributing_datasets"],
                "patient_dataset_breakdown": patient_context["dataset_breakdown"],
                "ccle_subtype_counts": cell_context["subtype_counts"] if cell_context is not None else {},
                "subtype": request.subtype,
                "patient_subtype": request.subtype,
                "ccle_subtype": ccle_subtype,
                "mutation_filters": request.mutation_filters,
                "stage_filters": request.stage_filters,
            },
            "data_sources": sorted(
                set(
                    patient_context["contributing_datasets"]
                    + (["CCLE"] if cell_context is not None else [])
                    + ["DGIdb", "PathwayCatalog"]
                    + (
                        ["TCGA protein_zscores", "TCGA protein pathway scores"]
                        if request.target_modality == "protein_expression"
                        else []
                    )
                )
            ),
            "method": {
                "correlation": request.correlation_method,
                "target_modality": request.target_modality,
                "target_scoring": target_result["scoring_mode"],
                "multiple_testing": "Benjamini-Hochberg",
                "pooled_patient_view": patient_context["pooled_patient_view"],
            },
            "result": {
                "gene_gene": self._result_block(
                    gene_frame,
                    top_n=request.top_n,
                    include_full=request.include_full_results,
                    sample_count=int(patient_context["clinical"].shape[0]),
                    warnings=patient_panel_warnings,
                    mode="patient_pooled" if len(patient_context["contributing_datasets"]) > 1 else "patient_single",
                ),
                "gene_pathway": self._result_block(
                    pathway_frame,
                    top_n=request.top_n,
                    include_full=request.include_full_results,
                    sample_count=int(patient_context["clinical"].shape[0]),
                    warnings=patient_panel_warnings,
                    mode="patient_pooled" if len(patient_context["contributing_datasets"]) > 1 else "patient_single",
                ),
                "gene_drug": self._result_block(
                    drug_frame,
                    top_n=request.top_n,
                    include_full=request.include_full_results,
                    interpretation=(
                        "Positive correlation means higher target score is associated with higher AUC, and negative correlation means higher target score "
                        "is associated with lower AUC. This is an exploratory expression-versus-AUC association and should not be read as direct drug targeting or predicted patient response."
                    ),
                    sample_count=int(cell_context["metadata"].shape[0]) if cell_context is not None else 0,
                    warnings=drug_warnings,
                    mode="ccle_drug",
                ),
                "patient_dataset_support": patient_dataset_support,
                "thresholded_targets": thresholded_targets,
                "stage_correlation_heatmap": stage_heatmap,
            },
            "statistics": {
                "patient_target_resolution": self._target_resolution_payload(
                    request.target_items,
                    target_result,
                ),
                "ccle_target_resolution": ccle_target_resolution,
                "patient_target_subtype_summary": self._patient_target_subtype_summary(
                    clinical=patient_context["clinical"],
                    target_series=target_result["series"],
                ),
                "stage_correlation_heatmap": stage_heatmap,
                "ccle_target_subtype_summary": self._cellline_target_subtype_summary(
                    metadata=cell_context["metadata"],
                    target_series=drug_target["series"],
                ) if cell_context is not None and drug_target is not None else {},
                "resolved_target_items": target_result["resolved_items"],
                "missing_target_items": target_result["missing_items"],
                "gene_tests": int(gene_frame.shape[0]),
                "pathway_tests": int(pathway_frame.shape[0]),
                "drug_tests": int(drug_frame.shape[0]),
            },
            "warnings": self._deduplicate_warnings(warnings),
        }
        response = self._attach_ccle_gene_correlation(response, request)
        response = self._annotate_correlation_response_pathway_sources(response)
        response = self._annotate_correlation_response_breast_cancer_drugs(response)
        self.cache.set(cache_key, response)
        return response

    def _attach_ccle_gene_correlation(
        self,
        response: dict[str, Any],
        request: CorrelationRequest,
    ) -> dict[str, Any]:
        """Add CCLE gene-to-gene results to live and legacy cached responses."""
        result = response.setdefault("result", {})
        if result.get("ccle_gene_gene") is not None:
            return response

        ccle_subtype = (
            request.ccle_subtype
            if request.ccle_subtype is not None
            else request.subtype if request.apply_subtype_to_ccle else "All"
        )
        warnings = [
            "CCLE gene-gene correlations are exploratory in-vitro cell-line associations; they are not evidence of patient-cohort replication or causal regulation."
        ]
        ccle_gene_frame = self._empty_result_frame()
        ccle_context = None
        ccle_target = None

        if request.target_modality == "protein_expression":
            warnings.append(
                "CCLE gene-gene correlation is unavailable for protein-expression targets because no CCLE protein matrix is loaded."
            )
        else:
            try:
                ccle_context = self._build_cellline_context(
                    subtype=ccle_subtype,
                    apply_subtype_filter=ccle_subtype != "All",
                )
                ccle_target = self._build_target_vector(
                    matrix=ccle_context["expression"],
                    target_items=request.target_items,
                    target_type=request.target_type,
                    target_modality="gene_expression",
                )
                ccle_gene_frame = self._correlate_matrix(
                    matrix=ccle_context["expression"],
                    target=ccle_target["series"],
                    method=request.correlation_method,
                    entity_type="gene",
                    exclude=set(ccle_target["resolved_items"]),
                )
                ccle_gene_frame = self._annotate_frame(ccle_gene_frame, "gene")
                patient_resolved = (
                    response.get("statistics", {})
                    .get("patient_target_resolution", {})
                    .get("resolved_items", [])
                )
                if patient_resolved and sorted(patient_resolved) != sorted(ccle_target["resolved_items"]):
                    warnings.append(
                        "Target resolution differs between patient and CCLE gene-correlation matrices; inspect patient_target_resolution and ccle_gene_target_resolution before comparing lists."
                    )
                warnings.extend(ccle_context["warnings"])
                warnings.extend(ccle_target["warnings"])
            except ValueError as exc:
                warnings.append(str(exc))

        sample_count = (
            int(ccle_context["metadata"].shape[0])
            if ccle_context is not None
            else 0
        )
        result["ccle_gene_gene"] = self._result_block(
            ccle_gene_frame,
            top_n=request.top_n,
            include_full=request.include_full_results,
            interpretation=(
                "Positive and negative signs describe expression correlation across the retained CCLE breast cancer cell lines. "
                "This in-vitro association is shown beside, but is not a replication test of, the patient cohort result."
            ),
            sample_count=sample_count,
            warnings=warnings,
            mode="ccle_gene",
        )
        ccle_thresholded_targets = self._thresholded_targets_payload(
            ccle_gene_frame,
            r_threshold=request.r_threshold,
        )
        result["ccle_thresholded_targets"] = self._add_self_correlation_reference(
            ccle_thresholded_targets,
            request=request,
            target_result=ccle_target,
            entity_type="gene",
        )

        statistics = response.setdefault("statistics", {})
        statistics["ccle_gene_tests"] = int(ccle_gene_frame.shape[0])
        statistics["ccle_gene_target_resolution"] = (
            self._target_resolution_payload(request.target_items, ccle_target)
            if ccle_target is not None
            else None
        )
        response.setdefault("cohort_definition", {})["ccle_gene_sample_count"] = sample_count
        response.setdefault("method", {})["ccle_gene_correlation"] = request.correlation_method
        response["warnings"] = self._deduplicate_warnings(
            list(response.get("warnings", [])) + warnings
        )
        return response

    def target_expression_overview(
        self,
        request: TargetExpressionOverviewRequest,
    ) -> dict[str, Any]:
        """Return full-cohort target values for the overview boxplots.

        This payload intentionally ignores the search subtype, stage, and
        alteration filters so every available molecular subtype remains visible.
        """
        cache_key = self._build_cache_key(
            "target_expression_overview",
            request.model_dump(),
        )
        cached = self.cache.get(cache_key)
        if cached is not None:
            return cached

        patient_context = self._build_patient_context(
            datasets=request.datasets,
            subtype="All",
            mutation_filters={},
            stage_filters={},
            target_modality=request.target_modality,
        )
        patient_target = self._build_target_vector(
            matrix=patient_context["expression"],
            target_items=request.target_items,
            target_type=request.target_type,
            target_modality=request.target_modality,
        )
        patient_values = pd.to_numeric(
            patient_target["series"].reindex(patient_context["clinical"].index),
            errors="coerce",
        ).replace([np.inf, -np.inf], np.nan)
        patient_frame = patient_context["clinical"].copy()
        patient_frame["target_value"] = patient_values
        patient_frame = patient_frame.loc[patient_frame["target_value"].notna()]
        patient_points = [
            {
                "observation_id": str(sample_id),
                "observation_label": str(sample_id),
                "dataset": str(row.get("dataset", "Unknown")),
                "subtype": str(row.get("canonical_subtype", UNASSIGNED_SUBTYPE)),
                "value": float(row["target_value"]),
            }
            for sample_id, row in patient_frame.iterrows()
        ]

        scoring_labels = {
            "gene_expression": "Gene expression score",
            "protein_expression": "Protein abundance score",
            "ssgsea_like_signature": "Signature score (ssGSEA-like)",
            "mean_protein_expression_signature": "Mean protein abundance score",
        }
        patient_scoring = str(patient_target["scoring_mode"])
        patient_panel = {
            "available": True,
            "observation_type": "patient_sample",
            "observation_count": len(patient_points),
            "value_label": scoring_labels.get(patient_scoring, "Target score"),
            "target_resolution": self._target_resolution_payload(
                request.target_items,
                patient_target,
            ),
            "points": patient_points,
            "unavailable_reason": None,
        }

        warnings = list(patient_context["warnings"]) + list(patient_target["warnings"])
        ccle_scoring: str | None = None
        if request.target_modality == "protein_expression":
            ccle_panel = {
                "available": False,
                "observation_type": "cell_line",
                "observation_count": 0,
                "value_label": "Gene expression score",
                "target_resolution": None,
                "points": [],
                "unavailable_reason": (
                    "CCLE is not shown for protein-expression targets because no CCLE protein matrix is loaded."
                ),
            }
        else:
            catalog = data_loader.get_catalog()
            cell_metadata = catalog.cell_lines.metadata.copy()
            cell_expression = catalog.cell_lines.expression.loc[cell_metadata.index]
            try:
                ccle_target = self._build_target_vector(
                    matrix=cell_expression,
                    target_items=request.target_items,
                    target_type=request.target_type,
                    target_modality="gene_expression",
                )
                ccle_values = pd.to_numeric(
                    ccle_target["series"].reindex(cell_metadata.index),
                    errors="coerce",
                ).replace([np.inf, -np.inf], np.nan)
                ccle_frame = cell_metadata.copy()
                ccle_frame["target_value"] = ccle_values
                ccle_frame = ccle_frame.loc[ccle_frame["target_value"].notna()]
                ccle_points = [
                    {
                        "observation_id": str(cell_line_id),
                        "observation_label": str(
                            row.get("cell_line_display_name", cell_line_id)
                        ),
                        "dataset": "CCLE",
                        "subtype": str(
                            row.get("canonical_subtype", UNASSIGNED_SUBTYPE)
                        ),
                        "value": float(row["target_value"]),
                    }
                    for cell_line_id, row in ccle_frame.iterrows()
                ]
                ccle_scoring = str(ccle_target["scoring_mode"])
                ccle_panel = {
                    "available": True,
                    "observation_type": "cell_line",
                    "observation_count": len(ccle_points),
                    "value_label": scoring_labels.get(
                        ccle_scoring,
                        "Gene expression score",
                    ),
                    "target_resolution": self._target_resolution_payload(
                        request.target_items,
                        ccle_target,
                    ),
                    "points": ccle_points,
                    "unavailable_reason": None,
                }
                warnings.extend(ccle_target["warnings"])
            except ValueError as exc:
                ccle_panel = {
                    "available": False,
                    "observation_type": "cell_line",
                    "observation_count": 0,
                    "value_label": "Gene expression score",
                    "target_resolution": None,
                    "points": [],
                    "unavailable_reason": str(exc),
                }

        response = {
            "request": request.model_dump(),
            "scope": "all_subtypes_unfiltered",
            "patient": patient_panel,
            "ccle": ccle_panel,
            "method": {
                "patient_target_scoring": patient_scoring,
                "ccle_target_scoring": ccle_scoring,
                "boxplot": "Tukey boxplot (Q1–Q3, median, whiskers to the most extreme values within 1.5×IQR) with every retained observation overlaid",
                "overview_filtering": (
                    "Full selected patient dataset(s) and all retained CCLE breast cancer cell lines; "
                    "search subtype, stage, and alteration filters are intentionally not applied."
                ),
            },
            "warnings": self._deduplicate_warnings(warnings),
        }
        self.cache.set(cache_key, response)
        return response

    def correlation_scatter(self, request: CorrelationScatterRequest) -> dict[str, Any]:
        cache_key = self._build_cache_key("correlation_scatter", request.model_dump())
        cached = self.cache.get(cache_key)
        if cached is not None:
            return cached

        patient_context = self._build_patient_context(
            datasets=request.datasets,
            subtype=request.subtype,
            mutation_filters=request.mutation_filters,
            stage_filters=request.stage_filters,
            target_modality=request.target_modality,
        )
        target_result = self._build_target_vector(
            matrix=patient_context["expression"],
            target_items=request.target_items,
            target_type=request.target_type,
            target_modality=request.target_modality,
        )
        if request.feature_type == "pathway":
            feature_matrix = patient_context["pathways"]
            entity_type = "pathway"
        else:
            feature_matrix = patient_context["expression"]
            entity_type = "protein" if request.target_modality == "protein_expression" else "gene"
        feature_column = self._resolve_matrix_column(feature_matrix, request.feature_name)
        feature_series = pd.to_numeric(feature_matrix[feature_column], errors="coerce")
        target_series = pd.to_numeric(target_result["series"], errors="coerce")
        aligned_index = (
            patient_context["clinical"].index
            .intersection(target_series.index)
            .intersection(feature_series.index)
        )
        scatter_frame = pd.DataFrame(
            {
                "x": target_series.loc[aligned_index],
                "y": feature_series.loc[aligned_index],
            },
            index=aligned_index,
        ).replace([np.inf, -np.inf], np.nan).dropna()
        if scatter_frame.shape[0] < 3:
            raise ValueError("Not enough paired patient values are available for this scatterplot")

        correlation_frame = self._correlate_matrix(
            matrix=feature_series.to_frame(feature_column),
            target=target_series,
            method=request.correlation_method,
            entity_type=entity_type,
        )
        r_value = None
        if not correlation_frame.empty:
            r_value = self._clean_number(correlation_frame.iloc[0].get("r"))

        diagnostics = self._scatter_diagnostics(scatter_frame)
        most_influential_sample_id = diagnostics["most_influential_sample_id"]
        clinical = patient_context["clinical"].loc[scatter_frame.index]
        points = []
        stage_feature = request.stage_feature
        has_stage = stage_feature in clinical.columns
        for sample_id, row in scatter_frame.iterrows():
            metadata = clinical.loc[sample_id]
            stage_value = metadata.get(stage_feature) if has_stage else None
            points.append(
                {
                    "sample_id": str(sample_id),
                    "x": float(row["x"]),
                    "y": float(row["y"]),
                    "dataset": str(metadata.get("dataset", "Unknown")),
                    "subtype": str(metadata.get("canonical_subtype", UNASSIGNED_SUBTYPE)),
                    "stage": None if pd.isna(stage_value) else str(stage_value),
                    "is_most_influential": str(sample_id) == most_influential_sample_id,
                }
            )

        warnings = target_result["warnings"] + patient_context["warnings"]
        if len(patient_context["contributing_datasets"]) > 1:
            warnings.append(
                "Scatterplot pools patient values across contributing datasets without batch adjustment; use dataset colors when interpreting the trend."
            )
        if diagnostics["outlier_driven"]:
            warnings.append(
                "Outlier-driven Pearson correlation: removing "
                f"{most_influential_sample_id} changes r from {diagnostics['pearson_r']:.3f} "
                f"to {diagnostics['pearson_without_most_influential']:.3f} "
                f"(delta={diagnostics['max_leave_one_out_delta']:.3f}). "
                "The sample remains included; compare Spearman and the Central 99% view before interpreting this association."
            )
        if diagnostics["rank_disagreement"]:
            warnings.append(
                f"Pearson (r={diagnostics['pearson_r']:.3f}) and Spearman "
                f"(rho={diagnostics['spearman_r']:.3f}) differ substantially "
                f"(delta={diagnostics['pearson_spearman_delta']:.3f}); the linear trend may not represent the cohort-wide rank association."
            )

        response = {
            "request": request.model_dump(),
            "cohort_definition": {
                "patient_sample_count": int(scatter_frame.shape[0]),
                "requested_patient_datasets": request.datasets,
                "contributing_patient_datasets": patient_context["contributing_datasets"],
                "patient_dataset_breakdown": self._dataset_breakdown(clinical),
                "subtype": request.subtype,
                "mutation_filters": request.mutation_filters,
                "stage_filters": request.stage_filters,
            },
            "method": {
                "correlation": request.correlation_method,
                "target_modality": request.target_modality,
                "target_scoring": target_result["scoring_mode"],
                "trendline": "ordinary least squares on displayed raw target and feature values",
                "pooled_patient_view": patient_context["pooled_patient_view"],
            },
            "target_resolution": self._target_resolution_payload(
                request.target_items,
                target_result,
            ),
            "feature_name": feature_column,
            "feature_entity_type": entity_type,
            "x_label": "Target score",
            "y_label": feature_column,
            "r": r_value,
            "n": int(scatter_frame.shape[0]),
            "points": points,
            "trendline": self._scatter_trendline(scatter_frame["x"], scatter_frame["y"]),
            "diagnostics": diagnostics,
            "warnings": self._deduplicate_warnings(warnings),
        }
        self.cache.set(cache_key, response)
        return response

    def drug_sensitivity(self, request: DrugSensitivityRequest) -> dict[str, Any]:
        if request.target_modality == "protein_expression":
            raise ValueError(
                "Standalone CCLE drug sensitivity currently supports gene_expression only; no CCLE protein matrix is loaded."
            )
        cache_key = self._build_cache_key("drug", request.model_dump())
        cached = self.cache.get(cache_key)
        if cached is not None:
            return cached

        cell_context = self._build_cellline_context(
            subtype=request.subtype,
            apply_subtype_filter=request.apply_subtype_filter,
        )
        target_result = self._build_target_vector(
            matrix=cell_context["expression"],
            target_items=request.target_items,
            target_type=request.target_type,
            target_modality="gene_expression",
        )
        drug_frame = self._correlate_matrix(
            matrix=cell_context["drug_sensitivity"],
            target=target_result["series"],
            method=request.correlation_method,
            entity_type="drug",
        )
        drug_frame = self._annotate_breast_cancer_drug_frame(drug_frame)
        result_warnings = target_result["warnings"] + cell_context["warnings"]
        result_warnings.extend(
            self._ccle_display_support_warnings(
                frame=drug_frame,
                top_n=request.top_n,
            )
        )
        response = {
            "request": request.model_dump(),
            "cohort_definition": {
                "ccle_sample_count": int(cell_context["metadata"].shape[0]),
                "subtype": request.subtype if request.apply_subtype_filter else "All",
                "subtype_counts": cell_context["subtype_counts"],
                "apply_subtype_filter": request.apply_subtype_filter,
            },
            "data_sources": ["CCLE"],
            "method": {
                "correlation": request.correlation_method,
                "target_scoring": target_result["scoring_mode"],
                "subtype_mapping": "heuristic cell-line subtype proxy aligned to transcriptomic patient-style labels",
            },
            "result": self._result_block(
                drug_frame,
                top_n=request.top_n,
                include_full=request.include_full_results,
                interpretation=(
                    "Positive correlation means higher target score is associated with higher AUC, and negative correlation means higher target score is associated with lower AUC. "
                    "This is an exploratory expression-versus-AUC association and should not be read as direct drug targeting or predicted patient response."
                ),
                sample_count=int(cell_context["metadata"].shape[0]),
                warnings=result_warnings,
                mode="ccle_drug",
            ),
            "statistics": {
                "ccle_target_resolution": self._target_resolution_payload(
                    request.target_items,
                    target_result,
                ),
                "ccle_target_subtype_summary": self._cellline_target_subtype_summary(
                    metadata=cell_context["metadata"],
                    target_series=target_result["series"],
                ),
                "resolved_target_items": target_result["resolved_items"],
                "missing_target_items": target_result["missing_items"],
                "drug_tests": int(drug_frame.shape[0]),
            },
            "warnings": self._deduplicate_warnings(result_warnings),
        }
        self.cache.set(cache_key, response)
        return response

    def survival(self, request: SurvivalRequest) -> dict[str, Any]:
        response, _ = self.survival_cached(request)
        return response

    def survival_cached(self, request: SurvivalRequest, patient_context: dict | None = None) -> tuple[dict, str]:
        from app.services.survival_cache import survival_result_cache, survival_key
        data_loader.get_catalog()
        fingerprint = data_loader.survival_source_fingerprint
        key = survival_key(request.model_dump(), fingerprint)
        cached = self.cache.get(key)
        if cached is None:
            cached = survival_result_cache.get(request.model_dump(), fingerprint)
        if cached is not None:
            self.cache.set(key, cached)
            if cached.get("error"):
                raise ValueError(cached["error"])
            return cached["response"], "precomputed" if cached.get("origin") == "precomputed" else "cached"
        try:
            response = self._compute_survival(request, patient_context)
        except ValueError as exc:
            survival_result_cache.put_many([(request.model_dump(), {"error": str(exc)})], fingerprint)
            raise
        value = {"response": response, "origin": "on_demand"}
        self.cache.set(key, value)
        survival_result_cache.put_many([(request.model_dump(), value)], fingerprint)
        return response, "computed"

    def _compute_survival(self, request: SurvivalRequest, patient_context: dict | None = None) -> dict[str, Any]:
        patient_context = patient_context if patient_context is not None else self._build_patient_context(
            datasets=request.datasets,
            subtype=request.subtype,
            mutation_filters=request.mutation_filters,
            stage_filters=request.stage_filters,
            target_modality=request.target_modality,
        )
        target_result = self._build_target_vector(
            matrix=patient_context["expression"],
            target_items=request.target_items,
            target_type=request.target_type,
            target_modality=request.target_modality,
        )
        clinical = patient_context["clinical"].copy()
        time_column = f"{request.survival_endpoint.lower()}_months"
        event_column = f"{request.survival_endpoint.lower()}_event"
        if time_column not in clinical.columns or event_column not in clinical.columns:
            raise ValueError(f"{request.survival_endpoint} is not available in the selected cohort")

        target_series = pd.to_numeric(target_result["series"], errors="coerce")
        valid_mask = (
            np.isfinite(target_series)
            & np.isfinite(pd.to_numeric(clinical[time_column], errors="coerce"))
            & (pd.to_numeric(clinical[time_column], errors="coerce") >= 0)
            & pd.to_numeric(clinical[event_column], errors="coerce").isin([0, 1])
        )
        clinical = clinical.loc[valid_mask]
        target_series = target_series.loc[valid_mask]
        if clinical.shape[0] < 20:
            raise ValueError("Not enough samples for survival analysis after filtering")

        threshold = float(target_series.median())
        high_group = target_series > threshold
        if high_group.nunique() < 2:
            raise ValueError("Median split produced only one survival group")

        survival_frame = pd.DataFrame(
            {
                "dataset": clinical["dataset"],
                "time": pd.to_numeric(clinical[time_column], errors="coerce"),
                "event": pd.to_numeric(clinical[event_column], errors="coerce"),
                "high_group": high_group.astype(int),
            },
            index=clinical.index,
        ).dropna()

        warnings: list[str] = target_result["warnings"] + patient_context["warnings"]
        analysis_breakdown = self._dataset_breakdown(
            clinical.loc[survival_frame.index],
            event_series=survival_frame["event"],
            group_series=survival_frame["high_group"].map({1: "High", 0: "Low"}),
        )
        contributing_datasets = [entry["dataset"] for entry in analysis_breakdown]
        if len(contributing_datasets) < len(request.datasets):
            warnings.append(
                f"Selected survival endpoint and filters yielded valid rows only for {', '.join(contributing_datasets) or 'no datasets'}."
            )
        if len(contributing_datasets) > 1:
            warnings.append(
                "Pooled survival combines contributing datasets without explicit dataset adjustment; treat it as exploratory and inspect dataset-level counts."
            )

        try:
            from lifelines import CoxPHFitter, KaplanMeierFitter
            from lifelines.statistics import logrank_test
        except ImportError as exc:
            raise RuntimeError(
                "lifelines is required for survival analysis. Install backend dependencies first."
            ) from exc

        high = survival_frame[survival_frame["high_group"] == 1]
        low = survival_frame[survival_frame["high_group"] == 0]
        if high.empty or low.empty:
            raise ValueError("High/Low survival groups are empty after filtering")

        high_event_count = int(high["event"].sum())
        low_event_count = int(low["event"].sum())
        total_event_count = int(survival_frame["event"].sum())
        warnings.append(
            "Survival output is an unadjusted median-split view without covariate adjustment; treat it as exploratory rather than a finalized prognostic model."
        )
        cox_guardrail = self._cox_guardrail_warning(
            total_event_count=total_event_count,
            high_event_count=high_event_count,
            low_event_count=low_event_count,
        )
        if cox_guardrail is not None:
            warnings.append(cox_guardrail)

        kmf_high = KaplanMeierFitter()
        kmf_low = KaplanMeierFitter()
        kmf_high.fit(high["time"], high["event"], label="High")
        kmf_low.fit(low["time"], low["event"], label="Low")

        log_rank = logrank_test(
            high["time"],
            low["time"],
            event_observed_A=high["event"],
            event_observed_B=low["event"],
        )

        hazard_ratio = None
        hazard_ci = [None, None]
        if cox_guardrail is None:
            try:
                from lifelines.exceptions import ConvergenceWarning
                with python_warnings.catch_warnings():
                    python_warnings.simplefilter("error", ConvergenceWarning)
                    cph = CoxPHFitter()
                    cph.fit(
                        survival_frame[["time", "event", "high_group"]],
                        duration_col="time",
                        event_col="event",
                    )
                summary = cph.summary.loc["high_group"]
                hazard_ratio = float(summary["exp(coef)"])
                hazard_ci = [
                    float(summary["exp(coef) lower 95%"]),
                    float(summary["exp(coef) upper 95%"]),
                ]
                if not np.isfinite([hazard_ratio, *hazard_ci]).all() or hazard_ratio <= 0:
                    hazard_ratio, hazard_ci = None, [None, None]
                    warnings.append("Hazard ratio omitted because the Cox estimate or interval is not finite.")
            except Exception as exc:  # pragma: no cover - best effort hazard ratio
                warnings.append(f"Unable to fit Cox model for hazard ratio: {exc}")

        response = {
            "request": request.model_dump(),
            "cohort_definition": {
                "patient_sample_count": int(survival_frame.shape[0]),
                "requested_patient_datasets": request.datasets,
                "filtered_patient_dataset_breakdown": patient_context["dataset_breakdown"],
                "analysis_dataset_breakdown": analysis_breakdown,
                "subtype": request.subtype,
                "mutation_filters": request.mutation_filters,
                "stage_filters": request.stage_filters,
            },
            "data_sources": contributing_datasets,
            "method": {
                "target_modality": request.target_modality,
                "target_scoring": target_result["scoring_mode"],
                "survival_endpoint": request.survival_endpoint,
                "grouping": "median split",
                "hypothesis_test": "log-rank",
            },
            "result": {
                "threshold": threshold,
                "high_group_n": int(high.shape[0]),
                "low_group_n": int(low.shape[0]),
                "high_group_events": high_event_count,
                "low_group_events": low_event_count,
                "event_count": total_event_count,
                "log_rank_p_value": float(log_rank.p_value),
                "hazard_ratio": hazard_ratio,
                "hazard_ratio_ci": hazard_ci,
                "curves": [
                    {
                        "label": "High",
                        "points": self._km_points(kmf_high.survival_function_),
                    },
                    {
                        "label": "Low",
                        "points": self._km_points(kmf_low.survival_function_),
                    },
                ],
                "confidence": self._survival_confidence(
                    sample_count=int(survival_frame.shape[0]),
                    p_value=float(log_rank.p_value),
                    warnings=warnings,
                    data_source_count=len(contributing_datasets),
                ),
            },
            "warnings": self._deduplicate_warnings(warnings),
        }
        return response

    def stage(self, request: StageRequest) -> dict[str, Any]:
        cache_key = self._build_cache_key("stage", request.model_dump())
        cached = self.cache.get(cache_key)
        if cached is not None:
            return cached
        disk_cached = analysis_response_cache.get("stage", request.model_dump())
        if disk_cached is not None:
            self.cache.set(cache_key, disk_cached)
            return disk_cached

        patient_context = self._build_patient_context(
            datasets=request.datasets,
            subtype=request.subtype,
            mutation_filters=request.mutation_filters,
            stage_filters=request.stage_filters,
            target_modality=request.target_modality,
        )
        target_result = self._build_target_vector(
            matrix=patient_context["expression"],
            target_items=request.target_items,
            target_type=request.target_type,
            target_modality=request.target_modality,
        )
        clinical = patient_context["clinical"].copy()
        if request.stage_feature not in clinical.columns:
            raise ValueError(f"{request.stage_feature} is not available for the selected cohort")

        target_series = pd.to_numeric(target_result["series"], errors="coerce")
        group_series = clinical[request.stage_feature]
        valid_mask = target_series.notna() & group_series.notna()
        target_series = target_series.loc[valid_mask]
        group_series = group_series.loc[valid_mask].astype(str)
        clinical = clinical.loc[valid_mask]

        grouped_values: list[tuple[str, np.ndarray]] = []
        for label in self._ordered_group_labels(
            group_series.dropna().unique().tolist(),
            stage_feature=request.stage_feature,
        ):
            values = target_series.loc[group_series.eq(label)].dropna().to_numpy(dtype=float)
            if values.size < 2:
                continue
            grouped_values.append((label, values))
        if len(grouped_values) < 2:
            raise ValueError("Not enough stage groups with valid values")

        if len(grouped_values) == 2:
            stat_test = "Mann-Whitney U"
            p_value = float(mannwhitneyu(grouped_values[0][1], grouped_values[1][1]).pvalue)
        else:
            stat_test = "Kruskal-Wallis"
            p_value = float(kruskal(*[values for _, values in grouped_values]).pvalue)

        kept_labels = {label for label, _ in grouped_values}
        kept_mask = group_series.isin(kept_labels)
        analysis_breakdown = self._dataset_breakdown(
            clinical.loc[kept_mask],
            group_series=group_series.loc[kept_mask],
        )
        contributing_datasets = [entry["dataset"] for entry in analysis_breakdown]
        warnings = target_result["warnings"] + patient_context["warnings"]
        if len(contributing_datasets) < len(request.datasets):
            warnings.append(
                f"Selected stage feature and filters yielded usable rows only for {', '.join(contributing_datasets) or 'no datasets'}."
            )
        if len(contributing_datasets) > 1:
            warnings.append(
                "Pooled stage association combines contributing datasets without explicit dataset adjustment; treat it as exploratory and inspect dataset-level group counts."
            )
        warnings.extend(
            self._stage_analysis_warnings(
                clinical=clinical.loc[kept_mask],
                group_series=group_series.loc[kept_mask],
                grouped_values=grouped_values,
                stage_feature=request.stage_feature,
                contributing_datasets=contributing_datasets,
            )
        )

        response = {
            "request": request.model_dump(),
            "cohort_definition": {
                "patient_sample_count": int(target_series.shape[0]),
                "requested_patient_datasets": request.datasets,
                "filtered_patient_dataset_breakdown": patient_context["dataset_breakdown"],
                "analysis_dataset_breakdown": analysis_breakdown,
                "subtype": request.subtype,
                "mutation_filters": request.mutation_filters,
                "stage_filters": request.stage_filters,
            },
            "data_sources": contributing_datasets,
            "method": {
                "target_modality": request.target_modality,
                "target_scoring": target_result["scoring_mode"],
                "stage_feature": request.stage_feature,
                "hypothesis_test": stat_test,
            },
            "result": {
                "groups": [self._summarize_group(label, values) for label, values in grouped_values],
                "p_value": p_value,
                "confidence": self._stage_confidence(
                    sample_count=int(target_series.shape[0]),
                    p_value=p_value,
                    warnings=warnings,
                    group_count=len(grouped_values),
                    data_source_count=len(contributing_datasets),
                ),
            },
            "warnings": self._deduplicate_warnings(warnings),
        }
        self.cache.set(cache_key, response)
        return response

    def druggability(self, request: DruggabilityRequest) -> dict[str, Any]:
        catalog = data_loader.get_catalog()
        pathway_lookup = {
            pathway.upper(): pathway for pathway in catalog.pathway_gene_map.keys()
        }
        requested_genes = sorted({item.strip().upper() for item in request.genes if item.strip()})
        requested_pathways = []
        for pathway_name in request.pathways:
            display_name = pathway_lookup.get(pathway_name.strip().upper())
            if display_name is not None:
                requested_pathways.append(display_name)
        protein_products = self._protein_product_lookup()
        rna_gene_view = self._druggability_view(
            genes=requested_genes,
            pathways=requested_pathways,
            protein_products=protein_products,
            target_view="rna_gene",
        )
        protein_view = self._druggability_view(
            genes=requested_genes,
            pathways=requested_pathways,
            protein_products=protein_products,
            target_view="protein",
        )

        return {
            "request": request.model_dump(),
            "data_sources": ["DGIdb", "PathwayCatalog", "TCGA protein map"],
            "result": {
                **rna_gene_view,
                "target_views": {
                    "rna_gene": rna_gene_view,
                    "protein": protein_view,
                },
            },
            "warnings": [
                "DGIdb interaction coverage is not equivalent to clinical actionability.",
                "Interaction tiers are conservative annotation summaries based on approved and anti-neoplastic flags, not treatment recommendations.",
                "DGIdb records are gene-centric in the local table; protein-product target view uses local gene-to-protein mapping and should not be read as direct mechanism proof.",
            ],
        }

    def _druggability_view(
        self,
        *,
        genes: list[str],
        pathways: list[str],
        protein_products: dict[str, list[str]],
        target_view: str,
    ) -> dict[str, Any]:
        catalog = data_loader.get_catalog()
        protein_only = target_view == "protein"
        target_molecule = "Protein product" if protein_only else "RNA/gene"

        gene_rows = []
        for gene in genes:
            product_names = protein_products.get(gene, [])
            if protein_only and not product_names:
                continue
            drug_records = catalog.gene_to_drugs.get(gene, [])
            summary = self._interaction_summary(
                drug_records,
                breast_cancer_drug_markers=catalog.breast_cancer_drug_markers,
            )
            gene_rows.append(
                {
                    "gene_symbol": gene,
                    "target_view": target_view,
                    "target_molecule": target_molecule,
                    "has_protein_product": bool(product_names),
                    "protein_products": product_names,
                    "has_interaction": summary["has_interaction"],
                    "interaction_tier": summary["interaction_tier"],
                    "matched_drug_count": summary["matched_drug_count"],
                    "approved_antineoplastic_drug_count": summary["approved_antineoplastic_drug_count"],
                    "breast_cancer_drug_count": summary["breast_cancer_drug_count"],
                    "breast_cancer_drugs": summary["breast_cancer_drugs"],
                    "approved_drugs": summary["approved_drugs"],
                    "drugs": summary["drugs"],
                    "interaction_types": summary["interaction_types"],
                }
            )

        pathway_rows = []
        for display_name in pathways:
            all_matched_genes = catalog.pathway_gene_map.get(display_name, [])
            protein_target_genes = [
                gene for gene in all_matched_genes
                if protein_products.get(str(gene).upper())
            ]
            matched_genes = protein_target_genes if protein_only else all_matched_genes
            if protein_only and not matched_genes:
                continue
            pathway_records = [
                record
                for gene in matched_genes
                for record in catalog.gene_to_drugs.get(gene, [])
            ]
            summary = self._interaction_summary(
                pathway_records,
                breast_cancer_drug_markers=catalog.breast_cancer_drug_markers,
            )
            pathway_rows.append(
                {
                    "pathway_name": display_name,
                    "matched_genes": matched_genes,
                    "source_matched_gene_count": len(all_matched_genes),
                    "protein_target_genes": protein_target_genes,
                    "protein_product_count": sum(
                        len(protein_products.get(str(gene).upper(), []))
                        for gene in protein_target_genes
                    ),
                    "target_view": target_view,
                    "target_molecule": target_molecule,
                    "has_interaction": summary["has_interaction"],
                    "interaction_tier": summary["interaction_tier"],
                    "matched_drug_count": summary["matched_drug_count"],
                    "approved_antineoplastic_drug_count": summary["approved_antineoplastic_drug_count"],
                    "breast_cancer_drug_count": summary["breast_cancer_drug_count"],
                    "breast_cancer_drugs": summary["breast_cancer_drugs"],
                    "drugs": summary["drugs"],
                }
            )

        return {
            "genes": gene_rows,
            "pathways": pathway_rows,
            "summary": {
                "genes_with_any_interaction_count": sum(row["has_interaction"] for row in gene_rows),
                "genes_with_approved_antineoplastic_count": sum(
                    row["approved_antineoplastic_drug_count"] > 0 for row in gene_rows
                ),
                "genes_with_breast_cancer_drug_count": sum(
                    row["breast_cancer_drug_count"] > 0 for row in gene_rows
                ),
                "pathways_with_any_interaction_count": sum(
                    row["has_interaction"] for row in pathway_rows
                ),
                "pathways_with_approved_antineoplastic_count": sum(
                    row["approved_antineoplastic_drug_count"] > 0 for row in pathway_rows
                ),
                "pathways_with_breast_cancer_drug_count": sum(
                    row["breast_cancer_drug_count"] > 0 for row in pathway_rows
                ),
            },
        }

    def _build_patient_context(
        self,
        *,
        datasets: list[str],
        subtype: str,
        mutation_filters: dict[str, str],
        stage_filters: dict[str, list[str]] | None = None,
        target_modality: str = "gene_expression",
    ) -> dict[str, Any]:
        catalog = data_loader.get_catalog()
        requested = datasets or catalog.dataset_names()
        clinical_frames = []
        expression_frames = []
        pathway_frames = []
        dataset_contexts: dict[str, dict[str, pd.DataFrame]] = {}
        dataset_breakdown = []
        warnings: list[str] = []
        common_genes: set[str] | None = None
        common_pathways: set[str] | None = None

        for dataset_name in requested:
            dataset = catalog.patients[dataset_name]
            if target_modality == "protein_expression" and dataset.proteomics.empty:
                warnings.append(
                    f"{dataset_name} has no protein expression matrix and was skipped for protein-expression target queries"
                )
                continue
            filtered_clinical = self._filter_clinical(
                dataset.clinical,
                subtype=subtype,
                mutation_filters=mutation_filters,
                stage_filters=stage_filters or {},
            )
            if filtered_clinical.empty:
                warnings.append(f"{dataset_name} has no samples after filtering")
                continue
            sample_ids = filtered_clinical.index
            if target_modality == "protein_expression":
                sample_ids = sample_ids.intersection(dataset.proteomics.index)
                if sample_ids.empty:
                    warnings.append(
                        f"{dataset_name} has no protein-profiled samples after filtering"
                    )
                    continue
                expression = dataset.proteomics.loc[sample_ids]
                if not dataset.protein_pathways.empty:
                    pathway_sample_ids = sample_ids.intersection(dataset.protein_pathways.index)
                    expression = expression.loc[pathway_sample_ids]
                    filtered_clinical = filtered_clinical.loc[pathway_sample_ids]
                    pathways = dataset.protein_pathways.loc[pathway_sample_ids]
                else:
                    warnings.append(
                        f"{dataset_name} has no protein pathway score matrix; pathway correlations use transcriptomic pathway scores for protein-profiled samples"
                    )
                    pathways = dataset.pathways.loc[sample_ids]
                    filtered_clinical = filtered_clinical.loc[sample_ids]
                if filtered_clinical.empty:
                    warnings.append(
                        f"{dataset_name} has no protein-profiled samples after pathway alignment"
                    )
                    continue
            else:
                expression = dataset.expression.loc[sample_ids]
                pathways = dataset.pathways.loc[sample_ids]
            clinical_frames.append(filtered_clinical)
            expression_frames.append(expression)
            pathway_frames.append(pathways)
            dataset_contexts[dataset_name] = {
                "clinical": filtered_clinical,
                "expression": expression,
                "pathways": pathways,
            }

            common_genes = (
                set(expression.columns)
                if common_genes is None
                else common_genes.intersection(expression.columns)
            )
            common_pathways = (
                set(pathways.columns)
                if common_pathways is None
                else common_pathways.intersection(pathways.columns)
            )
            dataset_breakdown.append(
                {
                    "dataset": dataset_name,
                    "sample_count": int(filtered_clinical.shape[0]),
                    "subtype_counts": self._subtype_counts(filtered_clinical),
                }
            )

        if not clinical_frames or common_genes is None or common_pathways is None:
            raise ValueError("No patient samples are available for the selected cohort")

        gene_columns = sorted(common_genes)
        pathway_columns = sorted(common_pathways)
        clinical = pd.concat(clinical_frames, axis=0).sort_index()
        expression = pd.concat(
            [frame.loc[:, gene_columns] for frame in expression_frames],
            axis=0,
        ).sort_index()
        pathways = pd.concat(
            [frame.loc[:, pathway_columns] for frame in pathway_frames],
            axis=0,
        ).sort_index()

        return {
            "clinical": clinical,
            "expression": expression,
            "pathways": pathways,
            "dataset_breakdown": dataset_breakdown,
            "dataset_contexts": dataset_contexts,
            "requested_datasets": requested,
            "contributing_datasets": [entry["dataset"] for entry in dataset_breakdown],
            "target_modality": target_modality,
            "pooled_patient_view": (
                "TCGA protein z-score samples only; METABRIC is unavailable for protein-expression targets"
                if target_modality == "protein_expression"
                else "simple concatenation across requested patient datasets using intersected features"
            ),
            "warnings": warnings,
        }

    def _build_cellline_context(
        self,
        *,
        subtype: str,
        apply_subtype_filter: bool,
    ) -> dict[str, Any]:
        catalog = data_loader.get_catalog()
        metadata = catalog.cell_lines.metadata.copy()
        warnings: list[str] = []
        if apply_subtype_filter and subtype != "All":
            warnings.append(
                "CCLE subtype labels are heuristic cell-line subtype proxies and are not directly equivalent to patient PAM50 groups or pathology receptor-status assay calls."
            )
        if apply_subtype_filter and subtype != "All":
            metadata = metadata.loc[metadata["canonical_subtype"].eq(subtype)]
        if metadata.empty:
            raise ValueError("No CCLE cell lines are available for the selected subtype")
        if metadata.shape[0] < 10:
            warnings.append(
                f"CCLE subtype-matched analysis is exploratory: only n={int(metadata.shape[0])} cell lines remain after filtering."
            )
        sample_ids = metadata.index
        return {
            "metadata": metadata,
            "expression": catalog.cell_lines.expression.loc[sample_ids],
            "drug_sensitivity": catalog.cell_lines.drug_sensitivity.loc[sample_ids],
            "subtype_counts": self._subtype_counts(metadata),
            "warnings": warnings,
        }

    def _filter_clinical(
        self,
        clinical: pd.DataFrame,
        *,
        subtype: str,
        mutation_filters: dict[str, str],
        stage_filters: dict[str, list[str]],
    ) -> pd.DataFrame:
        mask = pd.Series(True, index=clinical.index)
        if subtype != "All":
            mask &= clinical["canonical_subtype"].fillna(UNASSIGNED_SUBTYPE).eq(subtype)
        validate_tp53_mutation_filters(mutation_filters)
        for field, value in mutation_filters.items():
            mask &= tp53_mutation_filter_mask(clinical, field, value)
        for field, values in (stage_filters or {}).items():
            if not values:
                continue
            allowed = {str(value).strip().upper() for value in values if str(value).strip()}
            if not allowed:
                continue
            if field not in clinical.columns:
                mask &= False
                continue
            mask &= clinical[field].fillna("NA").astype(str).str.strip().str.upper().isin(allowed)
        return clinical.loc[mask]

    def _resolve_matrix_column(self, matrix: pd.DataFrame, feature_name: str) -> str:
        requested = str(feature_name).strip()
        lookup = {str(column).upper(): str(column) for column in matrix.columns}
        if requested.upper() in lookup:
            return lookup[requested.upper()]
        raise ValueError(f"{requested or 'Selected feature'} is not present in the selected patient matrix")

    def _build_target_vector(
        self,
        *,
        matrix: pd.DataFrame,
        target_items: list[str],
        target_type: str,
        target_modality: str = "gene_expression",
    ) -> dict[str, Any]:
        lookup = {str(column).upper(): str(column) for column in matrix.columns}
        requested = [item.strip().upper() for item in target_items if item.strip()]
        resolved = [lookup[item] for item in requested if item in lookup]
        missing = [item for item in requested if item not in lookup]
        if not resolved:
            if target_modality == "protein_expression":
                raise ValueError("None of the requested target genes are present in the selected protein matrix")
            raise ValueError("None of the requested target genes are present in the selected matrix")

        if target_modality == "protein_expression" and len(resolved) == 1:
            target_series = pd.to_numeric(matrix[resolved[0]], errors="coerce")
            scoring_mode = "protein_expression"
        elif target_modality == "protein_expression":
            target_series = matrix[resolved].apply(pd.to_numeric, errors="coerce").mean(axis=1)
            scoring_mode = "mean_protein_expression_signature"
        elif target_type == "gene" and len(resolved) == 1:
            target_series = pd.to_numeric(matrix[resolved[0]], errors="coerce")
            scoring_mode = "gene_expression"
        elif len(resolved) == 1:
            target_series = pd.to_numeric(matrix[resolved[0]], errors="coerce")
            scoring_mode = "gene_expression"
        else:
            target_series = single_signature_ssgsea(matrix, resolved)
            scoring_mode = "ssgsea_like_signature"

        warnings = []
        if missing:
            warnings.append(f"Missing target items: {', '.join(missing)}")

        return {
            "series": target_series,
            "requested_items": requested,
            "resolved_items": resolved,
            "missing_items": missing,
            "scoring_mode": scoring_mode,
            "target_modality": target_modality,
            "resolved_feature_details": self._target_feature_details(
                resolved,
                target_modality=target_modality,
            ),
            "warnings": warnings,
        }

    def _scatter_trendline(
        self,
        x_values: pd.Series,
        y_values: pd.Series,
    ) -> dict[str, float | None]:
        x = pd.to_numeric(x_values, errors="coerce").to_numpy(dtype=float)
        y = pd.to_numeric(y_values, errors="coerce").to_numpy(dtype=float)
        mask = np.isfinite(x) & np.isfinite(y)
        x = x[mask]
        y = y[mask]
        if x.size < 2 or float(np.ptp(x)) <= 1e-12:
            return {
                "slope": None,
                "intercept": None,
                "x1": None,
                "y1": None,
                "x2": None,
                "y2": None,
            }
        slope, intercept = np.polyfit(x, y, 1)
        if not np.isfinite(slope) or not np.isfinite(intercept):
            return {
                "slope": None,
                "intercept": None,
                "x1": None,
                "y1": None,
                "x2": None,
                "y2": None,
            }
        x1 = float(np.min(x))
        x2 = float(np.max(x))
        return {
            "slope": float(slope),
            "intercept": float(intercept),
            "x1": x1,
            "y1": float(slope * x1 + intercept),
            "x2": x2,
            "y2": float(slope * x2 + intercept),
        }

    def _pearson_coefficient(
        self,
        x_values: np.ndarray,
        y_values: np.ndarray,
    ) -> float | None:
        x = np.asarray(x_values, dtype=np.float64)
        y = np.asarray(y_values, dtype=np.float64)
        mask = np.isfinite(x) & np.isfinite(y)
        x = x[mask]
        y = y[mask]
        if x.size < 3:
            return None
        x_centered = x - x.mean()
        y_centered = y - y.mean()
        denominator = float(np.sqrt(np.dot(x_centered, x_centered) * np.dot(y_centered, y_centered)))
        if denominator <= 1e-12:
            return None
        return float(np.dot(x_centered, y_centered) / denominator)

    def _scatter_diagnostics(self, scatter_frame: pd.DataFrame) -> dict[str, Any]:
        x = pd.to_numeric(scatter_frame["x"], errors="coerce").to_numpy(dtype=np.float64)
        y = pd.to_numeric(scatter_frame["y"], errors="coerce").to_numpy(dtype=np.float64)
        sample_ids = scatter_frame.index.astype(str).to_numpy()
        pearson_r = self._pearson_coefficient(x, y)
        ranked_x = pd.Series(x).rank(method="average").to_numpy(dtype=np.float64)
        ranked_y = pd.Series(y).rank(method="average").to_numpy(dtype=np.float64)
        spearman_r = self._pearson_coefficient(ranked_x, ranked_y)
        pearson_spearman_delta = (
            abs(pearson_r - spearman_r)
            if pearson_r is not None and spearman_r is not None
            else None
        )

        max_leave_one_out_delta = None
        most_influential_sample_id = None
        pearson_without_most_influential = None
        if pearson_r is not None and x.size >= 4:
            retained_n = float(x.size - 1)
            x_sum = float(x.sum())
            y_sum = float(y.sum())
            xx_sum = float(np.dot(x, x))
            yy_sum = float(np.dot(y, y))
            xy_sum = float(np.dot(x, y))
            x_sum_without = x_sum - x
            y_sum_without = y_sum - y
            covariance_without = (xy_sum - (x * y)) - (
                x_sum_without * y_sum_without / retained_n
            )
            x_variance_without = (xx_sum - (x * x)) - (
                x_sum_without * x_sum_without / retained_n
            )
            y_variance_without = (yy_sum - (y * y)) - (
                y_sum_without * y_sum_without / retained_n
            )
            denominator_without = np.sqrt(
                np.maximum(x_variance_without, 0.0) * np.maximum(y_variance_without, 0.0)
            )
            leave_one_out = np.full(x.size, np.nan, dtype=np.float64)
            valid = denominator_without > 1e-12
            np.divide(
                covariance_without,
                denominator_without,
                out=leave_one_out,
                where=valid,
            )
            if np.isfinite(leave_one_out).any():
                deltas = np.abs(leave_one_out - pearson_r)
                influential_index = int(np.nanargmax(deltas))
                max_leave_one_out_delta = float(deltas[influential_index])
                most_influential_sample_id = str(sample_ids[influential_index])
                pearson_without_most_influential = float(leave_one_out[influential_index])

        lower_quantile = SCATTER_CENTRAL_LOWER_QUANTILE
        upper_quantile = SCATTER_CENTRAL_UPPER_QUANTILE
        x_min, x_max = np.quantile(x, [lower_quantile, upper_quantile])
        y_min, y_max = np.quantile(y, [lower_quantile, upper_quantile])
        central_mask = (
            (x >= x_min)
            & (x <= x_max)
            & (y >= y_min)
            & (y <= y_max)
        )
        central_frame = scatter_frame.loc[central_mask]
        if central_frame.shape[0] < 3:
            central_frame = scatter_frame
            x_min, x_max = float(np.min(x)), float(np.max(x))
            y_min, y_max = float(np.min(y)), float(np.max(y))

        outlier_driven = bool(
            max_leave_one_out_delta is not None
            and max_leave_one_out_delta >= SCATTER_LEAVE_ONE_OUT_WARNING_DELTA
        )
        rank_disagreement = bool(
            pearson_spearman_delta is not None
            and pearson_spearman_delta >= SCATTER_RANK_DISAGREEMENT_WARNING_DELTA
        )
        return {
            "pearson_r": self._clean_number(pearson_r),
            "spearman_r": self._clean_number(spearman_r),
            "pearson_spearman_delta": self._clean_number(pearson_spearman_delta),
            "max_leave_one_out_delta": self._clean_number(max_leave_one_out_delta),
            "most_influential_sample_id": most_influential_sample_id,
            "pearson_without_most_influential": self._clean_number(
                pearson_without_most_influential
            ),
            "outlier_driven": outlier_driven,
            "rank_disagreement": rank_disagreement,
            "leave_one_out_warning_threshold": SCATTER_LEAVE_ONE_OUT_WARNING_DELTA,
            "rank_disagreement_warning_threshold": SCATTER_RANK_DISAGREEMENT_WARNING_DELTA,
            "central_view": {
                "lower_quantile": lower_quantile,
                "upper_quantile": upper_quantile,
                "x_min": float(x_min),
                "x_max": float(x_max),
                "y_min": float(y_min),
                "y_max": float(y_max),
                "n": int(central_frame.shape[0]),
                "excluded_count": int(scatter_frame.shape[0] - central_frame.shape[0]),
                "trendline": self._scatter_trendline(
                    central_frame["x"],
                    central_frame["y"],
                ),
            },
        }

    def _annotate_ranked_scatter_sensitivity(
        self,
        *,
        frame: pd.DataFrame,
        matrix: pd.DataFrame,
        target: pd.Series,
        per_direction_limit: int = 60,
    ) -> pd.DataFrame:
        annotated = frame.copy()
        annotated["outlier_diagnostic_evaluated"] = False
        annotated["outlier_driven"] = False
        for column in (
            "pearson_r",
            "spearman_r",
            "max_leave_one_out_delta",
            "pearson_without_most_influential",
        ):
            annotated[column] = np.nan
        annotated["most_influential_sample_id"] = pd.Series(
            [None] * annotated.shape[0],
            index=annotated.index,
            dtype=object,
        )
        if annotated.empty:
            return annotated

        positive = self._rank_result_frame(annotated, positive=True).head(per_direction_limit)
        negative = self._rank_result_frame(annotated, positive=False).head(per_direction_limit)
        candidate_names = pd.concat([positive, negative], axis=0)["name"].drop_duplicates()
        numeric_target = pd.to_numeric(target, errors="coerce")
        for feature_name in candidate_names:
            if feature_name not in matrix.columns:
                continue
            feature = pd.to_numeric(matrix[feature_name], errors="coerce")
            aligned_index = numeric_target.index.intersection(feature.index)
            scatter_frame = pd.DataFrame(
                {
                    "x": numeric_target.loc[aligned_index],
                    "y": feature.loc[aligned_index],
                },
                index=aligned_index,
            ).replace([np.inf, -np.inf], np.nan).dropna()
            if scatter_frame.shape[0] < 3:
                continue
            diagnostics = self._scatter_diagnostics(scatter_frame)
            row_mask = annotated["name"].eq(feature_name)
            annotated.loc[row_mask, "outlier_diagnostic_evaluated"] = True
            annotated.loc[row_mask, "outlier_driven"] = diagnostics["outlier_driven"]
            annotated.loc[row_mask, "pearson_r"] = diagnostics["pearson_r"]
            annotated.loc[row_mask, "spearman_r"] = diagnostics["spearman_r"]
            annotated.loc[row_mask, "max_leave_one_out_delta"] = diagnostics[
                "max_leave_one_out_delta"
            ]
            annotated.loc[row_mask, "pearson_without_most_influential"] = diagnostics[
                "pearson_without_most_influential"
            ]
            annotated.loc[row_mask, "most_influential_sample_id"] = diagnostics[
                "most_influential_sample_id"
            ]
        return annotated

    def _target_feature_details(
        self,
        resolved_items: list[str],
        *,
        target_modality: str,
    ) -> list[dict[str, str]]:
        if target_modality != "protein_expression":
            return [{"gene_symbol": item, "feature": item} for item in resolved_items]
        catalog = data_loader.get_catalog()
        if catalog.protein_gene_map.empty:
            return [{"gene_symbol": item, "feature": item} for item in resolved_items]
        mapping = catalog.protein_gene_map.copy()
        mapping["_gene_upper"] = mapping["gene_symbol"].astype(str).str.upper()
        rows: list[dict[str, str]] = []
        for item in resolved_items:
            matches = mapping.loc[mapping["_gene_upper"].eq(str(item).upper())]
            if matches.empty:
                rows.append({"gene_symbol": item, "feature": item})
                continue
            for row in matches.head(5).to_dict(orient="records"):
                rows.append(
                    {
                        "gene_symbol": str(row["gene_symbol"]),
                        "protein_name": str(row["protein_name"]),
                        "feature": item,
                    }
                )
        return rows

    def _correlate_matrix(
        self,
        *,
        matrix: pd.DataFrame,
        target: pd.Series,
        method: str,
        entity_type: str,
        exclude: set[str] | None = None,
    ) -> pd.DataFrame:
        aligned_index = matrix.index.intersection(target.index)
        frame = matrix.loc[aligned_index]
        aligned_target = pd.to_numeric(target.loc[aligned_index], errors="coerce")
        if method == "spearman":
            rho, counts = pairwise_spearman(frame, aligned_target.to_frame(), min_pairs=3)
            correlations, n = rho[:, 0], counts[:, 0]
        else:
            x = frame.to_numpy(dtype=np.float32, copy=False)
            y = aligned_target.to_numpy(dtype=np.float32)
            mask = np.isfinite(x) & np.isfinite(y)[:, None]
            n = mask.sum(axis=0).astype(np.int32)
            x_zero = np.where(mask, x, 0.0)
            y_zero = np.where(mask, y[:, None], 0.0)

            x_mean = x_zero.sum(axis=0) / np.maximum(n, 1)
            y_mean = y_zero.sum(axis=0) / np.maximum(n, 1)
            x_centered = x_zero - (x_mean * mask)
            y_centered = y_zero - (y_mean * mask)
            covariance = (x_centered * y_centered).sum(axis=0)
            denominator = np.sqrt((x_centered**2).sum(axis=0) * (y_centered**2).sum(axis=0))
            correlations = np.full(frame.shape[1], np.nan, dtype=np.float64)
            valid_denominator = (denominator > 1e-12) & (n >= 3)
            np.divide(covariance, denominator, out=correlations, where=valid_denominator)

        p_values = np.full(frame.shape[1], np.nan, dtype=np.float64)
        valid = np.isfinite(correlations) & (n > 2)
        if valid.any():
            clipped = np.clip(correlations[valid], -0.999999, 0.999999)
            t_stat = clipped * np.sqrt((n[valid] - 2) / np.maximum(1 - clipped**2, 1e-12))
            p_values[valid] = 2 * student_t.sf(np.abs(t_stat), n[valid] - 2)
        fdr = self._benjamini_hochberg(p_values)

        result = pd.DataFrame(
            {
                "name": frame.columns.astype(str),
                "entity_type": entity_type,
                "r": correlations.astype(float),
                "p_value": p_values.astype(float),
                "fdr": fdr.astype(float),
                "n": n.astype(int),
            }
        )
        if exclude:
            exclude_upper = {item.upper() for item in exclude}
            result = result.loc[~result["name"].str.upper().isin(exclude_upper)]
        result = result.loc[result["r"].notna()].copy()
        result["direction"] = np.where(
            result["r"] > 0,
            "positive",
            np.where(result["r"] < 0, "negative", "neutral"),
        )
        return result.sort_values("r", ascending=False).reset_index(drop=True)

    def _annotate_frame(self, frame: pd.DataFrame, entity_type: str) -> pd.DataFrame:
        catalog = data_loader.get_catalog()
        annotated = frame.copy()
        drug_names: list[list[str]] = []
        druggable: list[bool] = []
        interaction_tiers: list[str] = []
        if entity_type == "pathway":
            pathway_metadata = self._pathway_metadata_lookup()
            annotated["source"] = [
                pathway_metadata.get(str(name), {}).get("source")
                for name in annotated["name"]
            ]
            annotated["pathway_id"] = [
                pathway_metadata.get(str(name), {}).get("pathway_id")
                for name in annotated["name"]
            ]
            annotated["member_count"] = [
                pathway_metadata.get(str(name), {}).get("member_count")
                for name in annotated["name"]
            ]

        for name in annotated["name"]:
            if entity_type == "gene":
                records = catalog.gene_to_drugs.get(str(name).upper(), [])
            elif entity_type == "pathway":
                member_genes = catalog.pathway_gene_map.get(str(name), [])
                records = [
                    record
                    for gene in member_genes
                    for record in catalog.gene_to_drugs.get(gene, [])
                ]
            else:
                records = []
            summary = self._interaction_summary(records)
            drug_names.append(summary["drugs"][:12])
            druggable.append(bool(summary["has_interaction"]))
            interaction_tiers.append(summary["interaction_tier"])

        annotated["is_druggable"] = druggable
        annotated["drugs"] = drug_names
        annotated["interaction_tier"] = interaction_tiers
        return annotated

    def _pathway_metadata_lookup(self) -> dict[str, dict[str, Any]]:
        catalog = data_loader.get_catalog()
        if catalog.pathway_catalog.empty:
            return {}
        return {
            str(row["pathway_name"]): {
                "source": self._clean_text(row.get("source")),
                "pathway_id": self._clean_text(row.get("pathway_id")),
                "member_count": int(row["member_count"]) if self._clean_number(row.get("member_count")) is not None else None,
            }
            for row in catalog.pathway_catalog.to_dict(orient="records")
        }

    def _protein_product_lookup(self) -> dict[str, list[str]]:
        catalog = data_loader.get_catalog()
        if catalog.protein_gene_map.empty:
            return {}
        lookup: dict[str, list[str]] = {}
        for row in catalog.protein_gene_map.to_dict(orient="records"):
            gene = str(row.get("gene_symbol", "")).strip().upper()
            protein = str(row.get("protein_name", "")).strip()
            if not gene or not protein:
                continue
            products = lookup.setdefault(gene, [])
            if protein not in products:
                products.append(protein)
        return lookup

    def _annotate_correlation_response_pathway_sources(self, response: dict[str, Any]) -> dict[str, Any]:
        pathway_metadata = self._pathway_metadata_lookup()
        if not pathway_metadata:
            return response

        def annotate_block(block: dict[str, Any] | None) -> None:
            if not isinstance(block, dict):
                return
            for row_group in ("top_positive", "top_negative", "full_results"):
                for row in block.get(row_group, []) or []:
                    if row.get("entity_type") != "pathway":
                        continue
                    metadata = pathway_metadata.get(str(row.get("name", "")), {})
                    row["source"] = row.get("source") or metadata.get("source")
                    row["pathway_id"] = row.get("pathway_id") or metadata.get("pathway_id")
                    row["member_count"] = row.get("member_count") or metadata.get("member_count")

        result = response.get("result", {})
        annotate_block(result.get("gene_pathway"))
        for support in (result.get("patient_dataset_support") or {}).values():
            if isinstance(support, dict):
                annotate_block(support.get("gene_pathway"))
        return response

    def _annotate_breast_cancer_drug_frame(self, frame: pd.DataFrame) -> pd.DataFrame:
        if frame.empty:
            return frame
        markers = data_loader.get_catalog().breast_cancer_drug_markers
        annotated = frame.copy()
        annotated["breast_cancer_drug"] = [
            self._matches_breast_cancer_drug(name, markers)
            for name in annotated["name"]
        ]
        annotated["breast_cancer_drugs"] = [
            [name] if is_match else []
            for name, is_match in zip(annotated["name"], annotated["breast_cancer_drug"], strict=False)
        ]
        return annotated

    def _annotate_correlation_response_breast_cancer_drugs(self, response: dict[str, Any]) -> dict[str, Any]:
        markers = data_loader.get_catalog().breast_cancer_drug_markers
        drug_block = response.get("result", {}).get("gene_drug", {})
        for row_group in ("top_positive", "top_negative", "full_results"):
            for row in drug_block.get(row_group, []) or []:
                drug_name = row.get("name", "")
                is_match = self._matches_breast_cancer_drug(drug_name, markers)
                row["breast_cancer_drug"] = is_match
                row["breast_cancer_drugs"] = [drug_name] if is_match else []
        return response

    def _annotate_patient_replication(
        self,
        *,
        frame: pd.DataFrame,
        dataset_frames: dict[str, pd.DataFrame],
    ) -> pd.DataFrame:
        annotated = frame.copy()
        dataset_names = list(dataset_frames.keys())
        if annotated.empty:
            annotated["replication_status"] = pd.Series(dtype=str)
            annotated["replicated_in_datasets"] = pd.Series(dtype=object)
            annotated["tested_in_datasets"] = pd.Series(dtype=object)
            annotated["consensus_tier"] = pd.Series(dtype=str)
            annotated["consensus_score"] = pd.Series(dtype=float)
            annotated["consensus_support_fraction"] = pd.Series(dtype=float)
            annotated["consensus_mean_abs_r"] = pd.Series(dtype=float)
            return annotated

        if len(dataset_names) <= 1:
            annotated["replication_status"] = "single_dataset"
            annotated["replicated_in_datasets"] = [[] for _ in range(annotated.shape[0])]
            annotated["tested_in_datasets"] = [dataset_names[:] for _ in range(annotated.shape[0])]
            annotated["consensus_tier"] = "single_dataset"
            annotated["consensus_support_fraction"] = 1.0
            annotated["consensus_mean_abs_r"] = annotated["r"].abs().astype(float)
            annotated["consensus_score"] = 1000.0 + annotated["consensus_mean_abs_r"]
            return annotated

        indexed_frames: dict[str, pd.DataFrame] = {}
        for dataset_name, dataset_frame in dataset_frames.items():
            lookup_frame = dataset_frame.copy()
            lookup_frame["_lookup_name"] = lookup_frame["name"].astype(str).str.upper()
            indexed_frames[dataset_name] = lookup_frame.drop_duplicates("_lookup_name").set_index("_lookup_name")

        statuses: list[str] = []
        replicated_in: list[list[str]] = []
        tested_in: list[list[str]] = []
        consensus_tiers: list[str] = []
        consensus_scores: list[float] = []
        support_fractions: list[float] = []
        consensus_mean_abs_rs: list[float] = []
        for row in annotated.itertuples(index=False):
            lookup_name = str(row.name).upper()
            pooled_direction = getattr(row, "direction", None)
            pooled_abs_r = abs(float(getattr(row, "r", 0.0) or 0.0))
            supportive_datasets: list[str] = []
            same_direction_datasets: list[str] = []
            discordant_datasets: list[str] = []
            tested_datasets: list[str] = []
            dataset_abs_rs: list[float] = []

            for dataset_name, indexed_frame in indexed_frames.items():
                if lookup_name not in indexed_frame.index:
                    continue
                tested_datasets.append(dataset_name)
                dataset_row = indexed_frame.loc[lookup_name]
                dataset_direction = dataset_row.get("direction")
                dataset_fdr = self._clean_number(dataset_row.get("fdr"))
                dataset_r = self._clean_number(dataset_row.get("r"))
                if dataset_r is not None:
                    dataset_abs_rs.append(abs(dataset_r))
                same_direction = (
                    pooled_direction in {"positive", "negative"}
                    and dataset_direction == pooled_direction
                )
                significant = dataset_fdr is not None and dataset_fdr <= 0.05
                if same_direction:
                    same_direction_datasets.append(dataset_name)
                if same_direction and significant:
                    supportive_datasets.append(dataset_name)
                elif (
                    pooled_direction in {"positive", "negative"}
                    and dataset_direction in {"positive", "negative"}
                    and dataset_direction != pooled_direction
                ):
                    discordant_datasets.append(dataset_name)

            if len(supportive_datasets) == len(dataset_names):
                status = "replicated"
            elif discordant_datasets:
                status = "discordant"
            elif supportive_datasets:
                status = "partial"
            else:
                status = "not_replicated"

            tested_count = max(len(tested_datasets), 1)
            support_fraction = len(supportive_datasets) / tested_count
            same_direction_fraction = len(same_direction_datasets) / tested_count
            consensus_mean_abs_r = float(np.mean(dataset_abs_rs)) if dataset_abs_rs else pooled_abs_r
            if status == "replicated":
                consensus_tier = "strong"
            elif status == "partial":
                consensus_tier = "moderate"
            elif status == "discordant":
                consensus_tier = "discordant"
            else:
                consensus_tier = "weak"

            tier_weight = {
                "strong": 4.0,
                "moderate": 3.0,
                "weak": 2.0,
                "discordant": 1.0,
                "single_dataset": 1.0,
            }[consensus_tier]
            consensus_score = (
                tier_weight * 1000.0
                + support_fraction * 100.0
                + same_direction_fraction * 10.0
                + consensus_mean_abs_r
                + pooled_abs_r / 10.0
            )

            statuses.append(status)
            replicated_in.append(supportive_datasets)
            tested_in.append(tested_datasets)
            consensus_tiers.append(consensus_tier)
            consensus_scores.append(float(consensus_score))
            support_fractions.append(float(support_fraction))
            consensus_mean_abs_rs.append(float(consensus_mean_abs_r))

        annotated["replication_status"] = statuses
        annotated["replicated_in_datasets"] = replicated_in
        annotated["tested_in_datasets"] = tested_in
        annotated["consensus_tier"] = consensus_tiers
        annotated["consensus_score"] = consensus_scores
        annotated["consensus_support_fraction"] = support_fractions
        annotated["consensus_mean_abs_r"] = consensus_mean_abs_rs
        return annotated

    def _thresholded_targets_payload(
        self,
        frame: pd.DataFrame,
        *,
        r_threshold: float,
    ) -> dict[str, Any]:
        if frame.empty:
            return {
                "r_threshold": float(r_threshold),
                "positive": [],
                "negative": [],
                "positive_count": 0,
                "negative_count": 0,
            }
        threshold = abs(float(r_threshold))
        positive = self._rank_result_frame(frame.loc[frame["r"] >= threshold], positive=True)
        negative = self._rank_result_frame(frame.loc[frame["r"] <= -threshold], positive=False)
        return {
            "r_threshold": threshold,
            "positive": self._rows_to_records(positive.head(60)),
            "negative": self._rows_to_records(negative.head(60)),
            "positive_count": int(positive.shape[0]),
            "negative_count": int(negative.shape[0]),
        }

    def _add_self_correlation_reference(
        self,
        payload: dict[str, Any],
        *,
        request: CorrelationRequest,
        target_result: dict[str, Any] | None,
        entity_type: str,
    ) -> dict[str, Any]:
        """Prepend the diagonal r=1 row only to single-gene threshold lists."""
        if request.target_type != "gene" or len(request.target_items) != 1:
            return payload
        if target_result is None:
            return payload
        target_series = pd.to_numeric(target_result.get("series"), errors="coerce")
        target_series = target_series.replace([np.inf, -np.inf], np.nan).dropna()
        if target_series.shape[0] < 3 or target_series.nunique(dropna=True) < 2:
            return payload

        target_name = str(request.target_items[0]).strip().upper()
        if not target_name:
            return payload
        self_row = {
            "name": target_name,
            "entity_type": entity_type,
            "r": 1.0,
            "p_value": None,
            "fdr": None,
            "n": int(target_series.shape[0]),
            "direction": "positive",
            "is_self_correlation": True,
            "support_note": (
                "Self-correlation reference row (matrix diagonal); p-value and FDR are not applicable."
            ),
        }
        positive = [
            row
            for row in payload.get("positive", [])
            if str(row.get("name", "")).upper() != target_name
        ]
        payload["positive"] = [self_row, *positive[:59]]
        payload["positive_count"] = int(payload.get("positive_count", 0)) + 1
        return payload

    def _stage_correlation_heatmap_payload(
        self,
        *,
        patient_context: dict[str, Any],
        target_result: dict[str, Any],
        candidate_frame: pd.DataFrame,
        method: str,
        stage_feature: str,
        r_threshold: float,
    ) -> dict[str, Any]:
        warnings: list[str] = []
        clinical = patient_context["clinical"].copy()
        matrix = patient_context["expression"]
        if stage_feature not in clinical.columns:
            return self._empty_stage_correlation_heatmap(
                stage_feature=stage_feature,
                r_threshold=r_threshold,
                warnings=[f"{stage_feature} is not available in the selected cohort."],
            )

        threshold = abs(float(r_threshold))
        candidates = candidate_frame.loc[candidate_frame["r"].abs() >= threshold].copy()
        if candidates.empty:
            return self._empty_stage_correlation_heatmap(
                stage_feature=stage_feature,
                r_threshold=r_threshold,
                warnings=[f"No targets met |r| >= {threshold:.2f} for stage heatmap selection."],
            )
        candidates["_abs_r"] = candidates["r"].abs()
        candidates = candidates.sort_values(["_abs_r", "fdr"], ascending=[False, True]).head(60)
        candidates = candidates.loc[candidates["name"].isin(matrix.columns)]
        if candidates.empty:
            return self._empty_stage_correlation_heatmap(
                stage_feature=stage_feature,
                r_threshold=r_threshold,
                warnings=["Thresholded targets were not available in the selected expression matrix."],
            )
        unique_targets = candidates["name"].astype(str).tolist()

        stage_series = clinical[stage_feature].dropna().astype(str)
        ordered_labels = self._ordered_group_labels(
            stage_series.unique().tolist(),
            stage_feature=stage_feature,
        )
        rows_by_target: dict[str, dict[str, Any]] = {}
        for row in candidates.to_dict(orient="records"):
            target = str(row["name"])
            rows_by_target[target] = {
                "target": target,
                "direction": row.get("direction"),
                "overall_r": self._clean_number(row.get("r")),
                "overall_fdr": self._clean_number(row.get("fdr")),
                "cells": [],
            }
        stages: list[str] = []
        min_group_n = 3
        for label in ordered_labels:
            sample_ids = stage_series.loc[stage_series.eq(label)].index
            sample_ids = sample_ids.intersection(matrix.index).intersection(target_result["series"].index)
            if len(sample_ids) < min_group_n:
                continue
            stages.append(label)
            stage_frame = self._correlate_matrix(
                matrix=matrix.loc[sample_ids, unique_targets],
                target=target_result["series"].loc[sample_ids],
                method=method,
                entity_type="gene",
            )
            stage_rows = stage_frame.set_index("name", drop=False)
            for name in unique_targets:
                support_note = self._stage_correlation_support_note(len(sample_ids))
                if name not in stage_rows.index:
                    rows_by_target[name]["cells"].append(
                        {
                            "stage": label,
                            "r": None,
                            "p_value": None,
                            "fdr": None,
                            "n": int(len(sample_ids)),
                            "support_note": support_note or "No finite correlation for this stage group.",
                        }
                    )
                    continue
                row = stage_rows.loc[name]
                rows_by_target[name]["cells"].append(
                    {
                        "stage": label,
                        "r": self._clean_number(row.get("r")),
                        "p_value": self._clean_number(row.get("p_value")),
                        "fdr": self._clean_number(row.get("fdr")),
                        "n": int(row.get("n", len(sample_ids))),
                        "support_note": support_note,
                    }
                )

        omitted = sorted(set(ordered_labels) - set(stages))
        if omitted:
            warnings.append(
                "Stage correlation heatmap omitted stage groups with fewer than three valid samples or no finite correlations: "
                + ", ".join(omitted)
                + "."
            )

        return {
            "stage_feature": stage_feature,
            "threshold": threshold,
            "rows": list(rows_by_target.values()) if stages else [],
            "stages": stages,
            "warnings": warnings,
        }

    def _empty_stage_correlation_heatmap(
        self,
        *,
        stage_feature: str,
        r_threshold: float,
        warnings: list[str],
    ) -> dict[str, Any]:
        return {
            "stage_feature": stage_feature,
            "threshold": abs(float(r_threshold)),
            "rows": [],
            "stages": [],
            "warnings": warnings,
        }

    def _stage_correlation_support_note(self, sample_count: int) -> str | None:
        if sample_count < 5:
            return "Very sparse stage group (n<5); correlation is highly unstable."
        if sample_count < 10:
            return "Sparse stage group (n<10); interpret this correlation cautiously."
        return None

    def _result_block(
        self,
        frame: pd.DataFrame,
        *,
        top_n: int,
        include_full: bool,
        interpretation: str | None = None,
        sample_count: int,
        warnings: list[str],
        mode: str,
    ) -> dict[str, Any]:
        positives = self._rank_result_frame(frame.loc[frame["r"] > 0], positive=True).head(top_n)
        negatives = self._rank_result_frame(frame.loc[frame["r"] < 0], positive=False).head(top_n)
        full_results = self._rank_result_frame(frame, positive=None) if include_full else frame.iloc[0:0]
        block = {
            "top_positive": self._rows_to_records(positives),
            "top_negative": self._rows_to_records(negatives),
            "full_results": self._rows_to_records(full_results) if include_full else [],
            "total_results": int(frame.shape[0]),
            "confidence": self._block_confidence(
                frame=frame,
                sample_count=sample_count,
                warnings=warnings,
                mode=mode,
            ),
            "consensus_summary": self._consensus_summary(frame),
        }
        if mode == "ccle_drug":
            block["effect_distribution"] = self._drug_effect_distribution(frame)
        if interpretation:
            block["interpretation"] = interpretation
        return block

    def _drug_effect_distribution(self, frame: pd.DataFrame) -> dict[str, Any]:
        if frame.empty or "r" not in frame.columns:
            return {
                "score_metric": "r",
                "direction": "left_to_right_negative_to_positive",
                "total_drug_count": 0,
                "breast_cancer_drug_count": 0,
                "scores": [],
                "breast_cancer_indices": [],
                "breast_cancer_drugs": [],
            }
        ranked = (
            frame.loc[frame["r"].notna()]
            .sort_values(["r", "name"], ascending=[True, True])
            .reset_index(drop=True)
        )
        scores = [
            self._clean_number(value)
            for value in ranked["r"].tolist()
        ]
        breast_cancer_drugs = []
        breast_cancer_indices = []
        for index, row in ranked.iterrows():
            if not bool(row.get("breast_cancer_drug", False)):
                continue
            breast_cancer_indices.append(int(index))
            breast_cancer_drugs.append(
                {
                    "index": int(index),
                    "name": row.get("name"),
                    "r": self._clean_number(row.get("r")),
                    "fdr": self._clean_number(row.get("fdr")),
                    "n": int(row["n"]) if row.get("n") is not None else None,
                    "auc_pattern": "lower AUC" if row.get("r", 0) < 0 else "higher AUC",
                }
            )
        return {
            "score_metric": "r",
            "score_interpretation": "Negative effect means higher target expression is associated with lower AUC; positive effect means higher target expression is associated with higher AUC.",
            "direction": "left_to_right_negative_to_positive",
            "total_drug_count": int(ranked.shape[0]),
            "breast_cancer_drug_count": len(breast_cancer_drugs),
            "scores": scores,
            "breast_cancer_indices": breast_cancer_indices,
            "breast_cancer_drugs": breast_cancer_drugs,
        }

    def _rows_to_records(self, frame: pd.DataFrame) -> list[dict[str, Any]]:
        records = []
        for row in frame.to_dict(orient="records"):
            record = {
                "name": row["name"],
                "entity_type": row["entity_type"],
                "r": self._clean_number(row.get("r")),
                "p_value": self._clean_number(row.get("p_value")),
                "fdr": self._clean_number(row.get("fdr")),
                "n": int(row["n"]) if row.get("n") is not None else None,
                "direction": row.get("direction"),
                "is_self_correlation": bool(row.get("is_self_correlation", False)),
                "support_note": self._row_support_note(row),
                "outlier_diagnostic_evaluated": bool(
                    row.get("outlier_diagnostic_evaluated", False)
                ),
                "outlier_driven": bool(row.get("outlier_driven", False)),
                "pearson_r": self._clean_number(row.get("pearson_r")),
                "spearman_r": self._clean_number(row.get("spearman_r")),
                "max_leave_one_out_delta": self._clean_number(row.get("max_leave_one_out_delta")),
                "most_influential_sample_id": self._clean_text(row.get("most_influential_sample_id")),
                "pearson_without_most_influential": self._clean_number(
                    row.get("pearson_without_most_influential")
                ),
                "is_druggable": bool(row.get("is_druggable", False)),
                "drugs": row.get("drugs", []),
                "breast_cancer_drug": bool(row.get("breast_cancer_drug", False)),
                "breast_cancer_drugs": row.get("breast_cancer_drugs", []),
                "interaction_tier": row.get("interaction_tier"),
                "source": self._clean_text(row.get("source")),
                "pathway_id": self._clean_text(row.get("pathway_id")),
                "member_count": int(row["member_count"]) if self._clean_number(row.get("member_count")) is not None else None,
                "replication_status": row.get("replication_status"),
                "replicated_in_datasets": row.get("replicated_in_datasets", []),
                "tested_in_datasets": row.get("tested_in_datasets", []),
                "consensus_tier": row.get("consensus_tier"),
                "consensus_score": self._clean_number(row.get("consensus_score")),
                "consensus_support_fraction": self._clean_number(row.get("consensus_support_fraction")),
                "consensus_mean_abs_r": self._clean_number(row.get("consensus_mean_abs_r")),
            }
            records.append(record)
        return records

    def _rank_result_frame(
        self,
        frame: pd.DataFrame,
        *,
        positive: bool | None,
    ) -> pd.DataFrame:
        ranked = frame.copy()
        if ranked.empty:
            return ranked
        if positive is True:
            ranked = ranked.loc[ranked["r"] > 0]
        elif positive is False:
            ranked = ranked.loc[ranked["r"] < 0]
        if ranked.empty:
            return ranked
        if "consensus_score" in ranked.columns:
            if positive is False:
                return ranked.sort_values(
                    ["consensus_score", "r", "fdr"],
                    ascending=[False, True, True],
                    na_position="last",
                ).reset_index(drop=True)
            return ranked.sort_values(
                ["consensus_score", "r", "fdr"],
                ascending=[False, False, True],
                na_position="last",
            ).reset_index(drop=True)
        if positive is False:
            return ranked.sort_values("r", ascending=True).reset_index(drop=True)
        return ranked.sort_values("r", ascending=False).reset_index(drop=True)

    def _consensus_summary(self, frame: pd.DataFrame) -> dict[str, Any]:
        if "consensus_tier" not in frame.columns or frame.empty:
            return {}
        counts = frame["consensus_tier"].fillna("unknown").value_counts()
        return {
            "available": True,
            "strong": int(counts.get("strong", 0)),
            "moderate": int(counts.get("moderate", 0)),
            "weak": int(counts.get("weak", 0)),
            "discordant": int(counts.get("discordant", 0)),
            "single_dataset": int(counts.get("single_dataset", 0)),
        }

    def _block_confidence(
        self,
        *,
        frame: pd.DataFrame,
        sample_count: int,
        warnings: list[str],
        mode: str,
    ) -> dict[str, Any]:
        top_fdr = self._top_fdr(frame)
        reasons = [f"sample_count={sample_count}"]
        if top_fdr is not None:
            reasons.append(f"top_fdr={top_fdr:.2e}")
        if frame.empty:
            reasons.append("no_result_rows")
            return {
                "level": "low",
                "reasons": reasons,
                "sample_count": sample_count,
                "top_fdr": top_fdr,
            }

        level = "low"
        if mode in {"ccle_drug", "ccle_gene"}:
            if sample_count >= 20 and top_fdr is not None and top_fdr <= 0.05:
                level = "medium"
            elif sample_count >= 10 and top_fdr is not None and top_fdr <= 0.1:
                level = "medium"
        else:
            if sample_count >= 500 and top_fdr is not None and top_fdr <= 1e-6:
                level = "high"
            elif sample_count >= 50 and top_fdr is not None and top_fdr <= 0.05:
                level = "medium"

        if mode == "patient_pooled" and level == "high":
            level = "medium"
            reasons.append("pooled_multi_cohort")

        if any(self._major_warning(warning) for warning in warnings):
            reasons.append("warning_limited_interpretation")
            if level == "high":
                level = "medium"
            elif mode in {"ccle_drug", "ccle_gene"} and sample_count < 10:
                level = "low"

        if mode in {"ccle_drug", "ccle_gene"}:
            reasons.append("ccle_in_vitro_association")

        return {
            "level": level,
            "reasons": reasons,
            "sample_count": sample_count,
            "top_fdr": top_fdr,
        }

    def _row_support_note(self, row: dict[str, Any]) -> str | None:
        entity_type = row.get("entity_type")
        n_value = row.get("n")
        if entity_type != "drug" or n_value is None:
            return None
        try:
            n_int = int(n_value)
        except (TypeError, ValueError):
            return None
        if n_int < 5:
            return "Very sparse pairwise support (n<5); treat this drug association as highly unstable."
        if n_int < 10:
            return "Sparse pairwise support (n<10); interpret this drug association cautiously."
        return None

    def _ccle_display_support_warnings(self, *, frame: pd.DataFrame, top_n: int) -> list[str]:
        if frame.empty:
            return []
        displayed = pd.concat(
            [
                frame.loc[frame["r"] > 0].head(top_n),
                frame.loc[frame["r"] < 0].sort_values("r", ascending=True).head(top_n),
            ],
            axis=0,
        ).drop_duplicates(subset=["name"])
        if displayed.empty:
            return []
        sparse_lt5 = displayed.loc[pd.to_numeric(displayed["n"], errors="coerce") < 5]
        sparse_lt10 = displayed.loc[
            (pd.to_numeric(displayed["n"], errors="coerce") >= 5)
            & (pd.to_numeric(displayed["n"], errors="coerce") < 10)
        ]
        warnings: list[str] = []
        if not sparse_lt5.empty:
            warnings.append(
                "Displayed CCLE drug hits include very sparse pairwise support (n<5) for "
                + ", ".join(sparse_lt5["name"].astype(str).head(5).tolist())
                + "."
            )
        elif not sparse_lt10.empty:
            warnings.append(
                "Displayed CCLE drug hits include sparse pairwise support (n<10) for "
                + ", ".join(sparse_lt10["name"].astype(str).head(5).tolist())
                + "."
            )
        return warnings

    def _survival_confidence(
        self,
        *,
        sample_count: int,
        p_value: float,
        warnings: list[str],
        data_source_count: int,
    ) -> dict[str, Any]:
        reasons = [f"sample_count={sample_count}", f"log_rank_p={p_value:.2e}"]
        level = "low"
        if sample_count >= 300 and p_value <= 0.01 and data_source_count == 1 and not warnings:
            level = "medium"
        if data_source_count > 1:
            reasons.append("pooled_multi_cohort")
        if warnings:
            reasons.append("warning_limited_interpretation")
        reasons.append("median_split_design")
        return {
            "level": level,
            "reasons": reasons,
            "sample_count": sample_count,
            "top_fdr": None,
        }

    def _cox_guardrail_warning(
        self,
        *,
        total_event_count: int,
        high_event_count: int,
        low_event_count: int,
    ) -> str | None:
        if total_event_count < 50 or high_event_count < 10 or low_event_count < 10:
            return (
                "Hazard ratio is omitted because the survival split is low-event "
                f"(total events={total_event_count}, high={high_event_count}, low={low_event_count}); "
                "KM curves and log-rank p-value remain available as exploratory summaries."
            )
        return None

    def _stage_analysis_warnings(
        self,
        *,
        clinical: pd.DataFrame,
        group_series: pd.Series,
        grouped_values: list[tuple[str, np.ndarray]],
        stage_feature: str,
        contributing_datasets: list[str],
    ) -> list[str]:
        warnings: list[str] = []
        kept_labels = [label for label, _ in grouped_values]
        sparse_labels = [label for label, values in grouped_values if values.size < 10]
        omitted_labels = sorted(set(group_series.astype(str)) - set(kept_labels))

        if stage_feature == "overall_stage" and len(contributing_datasets) > 1:
            canonical_labels = set(STAGE_ORDER)
            noncanonical = sorted(label for label in kept_labels if label not in canonical_labels)
            if noncanonical:
                warnings.append(
                    "Overall-stage labels are not harmonized across contributing datasets; "
                    f"non-canonical retained labels include {', '.join(noncanonical)}."
                )

        if sparse_labels:
            warnings.append(
                "Some retained stage groups are sparse (n<10): "
                + ", ".join(sorted(sparse_labels))
                + "."
            )

        if omitted_labels:
            warnings.append(
                "Some stage labels were omitted because they were sparse or could not be aligned: "
                + ", ".join(omitted_labels)
                + "."
            )

        if stage_feature == "n_stage":
            warnings.append(
                "N-stage output is a coarse nodal-status view and may not preserve full AJCC category detail."
            )

        return warnings

    def _stage_confidence(
        self,
        *,
        sample_count: int,
        p_value: float,
        warnings: list[str],
        group_count: int,
        data_source_count: int,
    ) -> dict[str, Any]:
        reasons = [f"sample_count={sample_count}", f"stage_groups={group_count}", f"p_value={p_value:.2e}"]
        level = "low"
        if sample_count >= 300 and group_count >= 3 and p_value <= 0.01 and data_source_count == 1 and not warnings:
            level = "medium"
        if data_source_count > 1:
            reasons.append("pooled_multi_cohort")
        if warnings:
            reasons.append("warning_limited_interpretation")
        reasons.append("cohort_specific_stage_encoding")
        return {
            "level": level,
            "reasons": reasons,
            "sample_count": sample_count,
            "top_fdr": None,
        }

    def _major_warning(self, warning: str) -> bool:
        lowered = warning.lower()
        markers = (
            "exploratory",
            "heuristic",
            "not batch-adjusted",
            "only n=",
            "no ccle",
            "no samples",
        )
        return any(marker in lowered for marker in markers)

    def _top_fdr(self, frame: pd.DataFrame) -> float | None:
        if "fdr" not in frame.columns or frame.empty:
            return None
        values = pd.to_numeric(frame["fdr"], errors="coerce")
        finite = values[np.isfinite(values)]
        if finite.empty:
            return None
        return float(finite.min())

    def _build_patient_dataset_support(
        self,
        *,
        dataset_contexts: dict[str, dict[str, pd.DataFrame]],
        request: CorrelationRequest,
    ) -> tuple[dict[str, Any], list[str], dict[str, dict[str, pd.DataFrame]]]:
        support: dict[str, Any] = {}
        warnings: list[str] = []
        support_frames: dict[str, dict[str, pd.DataFrame]] = {"gene_gene": {}, "gene_pathway": {}}
        for dataset_name, context in dataset_contexts.items():
            try:
                target_result = self._build_target_vector(
                    matrix=context["expression"],
                    target_items=request.target_items,
                    target_type=request.target_type,
                    target_modality=request.target_modality,
                )
                gene_frame = self._annotate_frame(
                    self._correlate_matrix(
                        matrix=context["expression"],
                        target=target_result["series"],
                        method=request.correlation_method,
                        entity_type="protein" if request.target_modality == "protein_expression" else "gene",
                        exclude=set(target_result["resolved_items"]),
                    ),
                    "gene",
                )
                pathway_frame = self._annotate_frame(
                    self._correlate_matrix(
                        matrix=context["pathways"],
                        target=target_result["series"],
                        method=request.correlation_method,
                        entity_type="pathway",
                    ),
                    "pathway",
                )
                support_frames["gene_gene"][dataset_name] = gene_frame
                support_frames["gene_pathway"][dataset_name] = pathway_frame
                support[dataset_name] = {
                    "sample_count": int(context["clinical"].shape[0]),
                    "target_resolution": self._target_resolution_payload(
                        request.target_items,
                        target_result,
                    ),
                    "gene_gene": self._result_block(
                        gene_frame,
                        top_n=request.top_n,
                        include_full=request.include_full_results,
                        sample_count=int(context["clinical"].shape[0]),
                        warnings=target_result["warnings"],
                        mode="patient_single",
                    ),
                    "gene_pathway": self._result_block(
                        pathway_frame,
                        top_n=request.top_n,
                        include_full=request.include_full_results,
                        sample_count=int(context["clinical"].shape[0]),
                        warnings=target_result["warnings"],
                        mode="patient_single",
                    ),
                }
                warnings.extend(f"{dataset_name}: {warning}" for warning in target_result["warnings"])
            except ValueError as exc:
                support[dataset_name] = {
                    "sample_count": int(context["clinical"].shape[0]),
                    "error": str(exc),
                }
        return support, warnings, support_frames

    def _target_resolution_payload(
        self,
        requested_items: list[str],
        target_result: dict[str, Any],
    ) -> dict[str, Any]:
        return {
            "requested_items": [item.strip().upper() for item in requested_items if item.strip()],
            "resolved_items": target_result["resolved_items"],
            "missing_items": target_result["missing_items"],
            "scoring_mode": target_result["scoring_mode"],
            "target_modality": target_result.get("target_modality", "gene_expression"),
            "resolved_feature_details": target_result.get("resolved_feature_details", []),
        }

    def _subtype_counts(self, frame: pd.DataFrame) -> dict[str, int]:
        if "canonical_subtype" not in frame.columns:
            return {}
        counts = frame["canonical_subtype"].fillna(UNASSIGNED_SUBTYPE).value_counts().sort_index()
        return {str(key): int(value) for key, value in counts.items()}

    def _dataset_breakdown(
        self,
        clinical: pd.DataFrame,
        *,
        event_series: pd.Series | None = None,
        group_series: pd.Series | None = None,
    ) -> list[dict[str, Any]]:
        if clinical.empty or "dataset" not in clinical.columns:
            return []
        rows: list[dict[str, Any]] = []
        for dataset_name, subset in clinical.groupby("dataset", sort=True):
            row: dict[str, Any] = {
                "dataset": dataset_name,
                "sample_count": int(subset.shape[0]),
                "subtype_counts": self._subtype_counts(subset),
            }
            if event_series is not None:
                row["event_count"] = int(
                    pd.to_numeric(event_series.loc[subset.index], errors="coerce").fillna(0).sum()
                )
            if group_series is not None:
                counts = (
                    group_series.loc[subset.index]
                    .dropna()
                    .astype(str)
                    .value_counts()
                    .sort_index()
                    .to_dict()
                )
                row["group_counts"] = {str(key): int(value) for key, value in counts.items()}
            rows.append(row)
        return rows

    def _patient_target_subtype_summary(
        self,
        *,
        clinical: pd.DataFrame,
        target_series: pd.Series,
    ) -> dict[str, dict[str, dict[str, float | int | str | None]]]:
        aligned = pd.to_numeric(target_series.reindex(clinical.index), errors="coerce")
        summary: dict[str, dict[str, dict[str, float | int | None]]] = {}
        frame = clinical.loc[aligned.notna()].copy()
        frame["target_score"] = aligned.loc[aligned.notna()]
        for dataset_name, dataset_frame in frame.groupby("dataset", sort=True):
            subtype_test = self._target_subtype_difference_test(dataset_frame)
            summary[dataset_name] = {}
            for subtype, subtype_frame in dataset_frame.groupby("canonical_subtype", sort=True):
                distribution = self._target_score_distribution(
                    subtype_frame["target_score"]
                )
                distribution.update(subtype_test)
                summary[dataset_name][str(subtype)] = distribution
        return summary

    def _cellline_target_subtype_summary(
        self,
        *,
        metadata: pd.DataFrame,
        target_series: pd.Series,
    ) -> dict[str, dict[str, float | int | str | None]]:
        aligned = pd.to_numeric(target_series.reindex(metadata.index), errors="coerce")
        frame = metadata.loc[aligned.notna()].copy()
        frame["target_score"] = aligned.loc[aligned.notna()]
        subtype_test = self._target_subtype_difference_test(frame)
        summary: dict[str, dict[str, float | int | None]] = {}
        for subtype, subtype_frame in frame.groupby("canonical_subtype", sort=True):
            distribution = self._target_score_distribution(
                subtype_frame["target_score"]
            )
            distribution.update(subtype_test)
            summary[str(subtype)] = distribution
        return summary

    def _target_subtype_difference_test(
        self,
        frame: pd.DataFrame,
    ) -> dict[str, float | int | str | None]:
        if frame.empty or "canonical_subtype" not in frame.columns or "target_score" not in frame.columns:
            return {
                "subtype_p_value": None,
                "subtype_test": None,
                "subtype_test_group_count": 0,
            }
        groups = []
        for _, subtype_frame in frame.groupby("canonical_subtype", sort=True):
            values = pd.to_numeric(subtype_frame["target_score"], errors="coerce").dropna().to_numpy(dtype=float)
            if values.size >= 2:
                groups.append(values)
        if len(groups) < 2:
            return {
                "subtype_p_value": None,
                "subtype_test": "Kruskal-Wallis",
                "subtype_test_group_count": len(groups),
            }
        return {
            "subtype_p_value": float(kruskal(*groups).pvalue),
            "subtype_test": "Kruskal-Wallis",
            "subtype_test_group_count": len(groups),
        }

    def _target_score_distribution(
        self,
        values: pd.Series,
    ) -> dict[str, float | int | None]:
        numeric = pd.to_numeric(values, errors="coerce").dropna().to_numpy(dtype=float)
        if numeric.size == 0:
            return {
                "n": 0,
                "mean_target_score": None,
                "median": None,
                "q1": None,
                "q3": None,
                "p05": None,
                "p95": None,
                "minimum": None,
                "maximum": None,
            }
        quantiles = np.quantile(numeric, [0.05, 0.25, 0.5, 0.75, 0.95])
        return {
            "n": int(numeric.size),
            "mean_target_score": float(np.mean(numeric)),
            "median": float(quantiles[2]),
            "q1": float(quantiles[1]),
            "q3": float(quantiles[3]),
            "p05": float(quantiles[0]),
            "p95": float(quantiles[4]),
            "minimum": float(np.min(numeric)),
            "maximum": float(np.max(numeric)),
        }

    def _interaction_summary(
        self,
        records: list[dict[str, str]],
        breast_cancer_drug_markers: set[str] | None = None,
    ) -> dict[str, Any]:
        unique_records = {
            (
                record.get("drug_name", ""),
                record.get("interaction_type", ""),
                record.get("approved", ""),
                record.get("anti_neoplastic", ""),
                record.get("immunotherapy", ""),
            )
            for record in records
        }
        normalized = [
            {
                "drug_name": item[0],
                "interaction_type": item[1],
                "approved": item[2],
                "anti_neoplastic": item[3],
                "immunotherapy": item[4],
            }
            for item in sorted(unique_records)
            if item[0]
        ]
        approved_drugs = sorted(
            {
                record["drug_name"]
                for record in normalized
                if self._truthy(record.get("approved"))
            }
        )
        approved_antineoplastic_drugs = sorted(
            {
                record["drug_name"]
                for record in normalized
                if self._truthy(record.get("approved"))
                and self._truthy(record.get("anti_neoplastic"))
            }
        )
        antineoplastic_drugs = sorted(
            {
                record["drug_name"]
                for record in normalized
                if self._truthy(record.get("anti_neoplastic"))
            }
        )
        immunotherapy_drugs = sorted(
            {
                record["drug_name"]
                for record in normalized
                if self._truthy(record.get("immunotherapy"))
            }
        )
        breast_cancer_drugs = sorted(
            {
                record["drug_name"]
                for record in normalized
                if self._matches_breast_cancer_drug(
                    record["drug_name"],
                    breast_cancer_drug_markers or set(),
                )
            }
        )
        if approved_antineoplastic_drugs:
            interaction_tier = "approved_antineoplastic"
        elif antineoplastic_drugs:
            interaction_tier = "antineoplastic_interaction"
        elif approved_drugs:
            interaction_tier = "approved_non_antineoplastic"
        elif immunotherapy_drugs:
            interaction_tier = "immunotherapy_interaction"
        elif normalized:
            interaction_tier = "interaction_only"
        else:
            interaction_tier = "none"
        return {
            "has_interaction": bool(normalized),
            "interaction_tier": interaction_tier,
            "matched_drug_count": len({record["drug_name"] for record in normalized}),
            "approved_antineoplastic_drug_count": len(approved_antineoplastic_drugs),
            "breast_cancer_drug_count": len(breast_cancer_drugs),
            "breast_cancer_drugs": breast_cancer_drugs[:20],
            "approved_drugs": approved_drugs[:20],
            "drugs": [
                *breast_cancer_drugs[:20],
                *[
                    drug
                    for drug in sorted({record["drug_name"] for record in normalized})
                    if drug not in set(breast_cancer_drugs[:20])
                ],
            ][:40],
            "interaction_types": sorted(
                {
                    record["interaction_type"]
                    for record in normalized
                    if record["interaction_type"]
                }
            ),
        }

    def _normalize_drug_name(self, value: Any) -> str:
        return re.sub(r"[^A-Z0-9]+", "", str(value).upper())

    def _matches_breast_cancer_drug(self, drug_name: str, markers: set[str]) -> bool:
        normalized = self._normalize_drug_name(drug_name)
        if len(normalized) < 4:
            return False
        return any(marker in normalized or normalized in marker for marker in markers)

    def _truthy(self, value: Any) -> bool:
        return str(value).strip().upper() in {"TRUE", "T", "1", "YES", "Y"}

    def _empty_result_frame(self) -> pd.DataFrame:
        return pd.DataFrame(
            columns=[
                "name",
                "entity_type",
                "r",
                "p_value",
                "fdr",
                "n",
                "direction",
                "is_druggable",
                "drugs",
                "interaction_tier",
            ]
        )

    def _deduplicate_warnings(self, warnings: list[str]) -> list[str]:
        return list(dict.fromkeys(warning for warning in warnings if warning))

    def _clean_number(self, value: Any) -> float | None:
        if value is None:
            return None
        try:
            numeric = float(value)
        except (TypeError, ValueError):
            return None
        if isnan(numeric):
            return None
        return numeric

    def _clean_text(self, value: Any) -> str | None:
        if value is None:
            return None
        if isinstance(value, float) and isnan(value):
            return None
        text = str(value).strip()
        if not text or text.upper() in {"NA", "NAN", "NONE"}:
            return None
        return text

    def _benjamini_hochberg(self, p_values: np.ndarray) -> np.ndarray:
        result = np.full_like(p_values, np.nan, dtype=np.float64)
        valid_mask = np.isfinite(p_values)
        if not valid_mask.any():
            return result
        valid_values = p_values[valid_mask]
        order = np.argsort(valid_values)
        ranked = valid_values[order]
        total = ranked.size
        adjusted = ranked * total / np.arange(1, total + 1)
        adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
        adjusted = np.clip(adjusted, 0.0, 1.0)
        result_indices = np.flatnonzero(valid_mask)[order]
        result[result_indices] = adjusted
        return result

    def _summarize_group(self, label: str, values: np.ndarray) -> dict[str, Any]:
        quantiles = np.quantile(values, [0.25, 0.5, 0.75])
        return {
            "label": label,
            "n": int(values.size),
            "median": float(quantiles[1]),
            "q1": float(quantiles[0]),
            "q3": float(quantiles[2]),
            "minimum": float(values.min()),
            "maximum": float(values.max()),
            "values": [float(value) for value in values.tolist()],
        }

    def _ordered_group_labels(self, labels: list[str], *, stage_feature: str) -> list[str]:
        unique = [str(label) for label in labels]
        order_lookup = {
            "overall_stage": STAGE_ORDER,
            "t_stage": T_STAGE_ORDER + ["Tis"],
            "n_stage": N_STAGE_ORDER,
            "m_stage": M_STAGE_ORDER,
        }
        ordered = order_lookup.get(stage_feature, STAGE_ORDER)
        known = [label for label in ordered if label in unique]
        remainder = sorted(label for label in unique if label not in ordered)
        return known + remainder

    def _km_points(self, survival_frame: pd.DataFrame) -> list[dict[str, float]]:
        records = survival_frame.reset_index().to_dict(orient="records")
        return [
            {
                "time": float(record["timeline"]),
                "survival_probability": float(
                    next(
                        value
                        for key, value in record.items()
                        if key != "timeline"
                    )
                ),
            }
            for record in records
        ]

    def _build_cache_key(self, prefix: str, payload: dict[str, Any]) -> str:
        serialized = json.dumps(payload, sort_keys=True, default=str)
        return f"{prefix}:{hashlib.sha1(serialized.encode('utf-8')).hexdigest()}"


analysis_service = AnalysisService()
