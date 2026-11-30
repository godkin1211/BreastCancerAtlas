from __future__ import annotations

import numpy as np

from app.api.schemas import GeneSetAnalysisRequest, SurvivalRequest
from app.services.analysis import analysis_service
from app.services.data_loader import data_loader
from app.services.survival_cache import SURVIVAL_METHOD_VERSION


def query_survival_table(request: GeneSetAnalysisRequest, targets: list[str], context: dict) -> dict:
    base = {key: request.model_dump()[key] for key in (
        "datasets", "subtype", "mutation_filters", "stage_filters", "target_modality", "survival_endpoint"
    )}
    rows = []
    for gene in targets:
        single_request = SurvivalRequest(**base, target_type="gene", target_items=[gene])
        row = {"gene": gene, "request": single_request.model_dump(), "status": "unavailable",
               "sample_count": None, "event_count": None, "high_group_n": None, "low_group_n": None,
               "high_group_events": None, "low_group_events": None, "threshold": None,
               "log_rank_p_value": None, "fdr": None, "hazard_ratio": None,
               "hazard_ratio_ci": [None, None], "direction": None, "signal": False,
               "cache_status": None, "warnings": [], "reason": None}
        try:
            response, cache_status = analysis_service.survival_cached(single_request, context)
            values = response["result"]
            row.update({key: values.get(key) for key in (
                "event_count", "high_group_n", "low_group_n", "high_group_events", "low_group_events",
                "threshold", "log_rank_p_value", "hazard_ratio", "hazard_ratio_ci"
            )})
            row.update(status="tested", sample_count=response["cohort_definition"]["patient_sample_count"],
                       cache_status=cache_status, warnings=response["warnings"])
        except (ValueError, RuntimeError) as exc:
            row["reason"] = str(exc)
        rows.append(row)
    tested = [row for row in rows if row["log_rank_p_value"] is not None and np.isfinite(row["log_rank_p_value"])]
    q_values = analysis_service._benjamini_hochberg(np.array([row["log_rank_p_value"] for row in tested], dtype=float))
    for row, q_value in zip(tested, q_values):
        row["fdr"] = float(q_value)
        hr = row["hazard_ratio"]
        row["signal"] = bool(q_value <= 0.05 and hr is not None and np.isfinite(hr) and hr != 1)
        row["direction"] = ("unfavorable_high_expression" if hr > 1 else "favorable_high_expression") if row["signal"] else None
    return {
        "request": base, "results": rows, "requested_count": len(rows), "tested_count": len(tested),
        "fdr_threshold": 0.05, "fdr_family_size": len(tested),
        "method_version": SURVIVAL_METHOD_VERSION,
        "data_fingerprint": data_loader.survival_source_fingerprint,
        "cache_counts": {status: sum(row["cache_status"] == status for row in rows) for status in ("precomputed", "cached", "computed")},
        "interpretation": (
            "Each requested target is tested independently using the same median-split log-rank and unadjusted "
            "Cox analysis as its single-target page. BH-FDR is recalculated across evaluable requested targets "
            "for this cohort and endpoint, not across all precomputed genes or similar-feature annotations. "
            "HR compares High (> median) against Low (<= median); low-event or unstable estimates are withheld. "
            "These are exploratory associations, not validated prognostic biomarkers. Cache entries match "
            "dataset, subtype, TP53/stage filters, molecular modality, endpoint and source/method version exactly."
        ),
    }
