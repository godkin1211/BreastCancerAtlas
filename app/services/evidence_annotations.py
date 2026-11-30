from __future__ import annotations

import re
from typing import Any

import numpy as np
import pandas as pd

from app.api.schemas import EvidenceAnnotationRequest
from app.services.analysis import analysis_service
from app.services.data_loader import data_loader


MIN_SURVIVAL_SAMPLES = 20


class EvidenceAnnotationService:
    """Attach conservative clinical-context annotations to displayed genes and drugs."""

    def annotate(self, request: EvidenceAnnotationRequest) -> dict[str, Any]:
        genes = self._unique(request.genes, upper=True)
        drugs = self._unique(request.drugs, upper=False)
        drug_annotations = self._drug_annotations(drugs)
        gene_drug_annotations = self._gene_drug_annotations(genes)
        prognosis, warnings = self._prognostic_annotations(request, genes)
        return {
            "request": request.model_dump(),
            "genes": [
                {
                    "gene_symbol": gene,
                    "prognosis": prognosis.get(gene, self._unavailable_prognosis("Feature not tested")),
                    "drug_relevance": gene_drug_annotations.get(gene, self._empty_gene_drug_annotation()),
                }
                for gene in genes
            ],
            "drugs": [drug_annotations[drug] for drug in drugs],
            "sources": {
                "prognosis": request.datasets,
                "drug_gene": ["DGIdb-derived local interactions", "PRISM Repurposing 20Q2 annotated targets"],
                "fda": {
                    "name": "FDA Drugs@FDA",
                    "source_url": "https://www.fda.gov/drugs/drug-approvals-and-databases/drugsfda-data-files",
                    "snapshot_date": self._fda_snapshot_date(),
                },
            },
            "interpretation": {
                "prognosis": (
                    "Exploratory, unadjusted median-split log-rank/Cox screening. FDR is recalculated within each "
                    "dataset across the genes in this annotation request; it is not a validated prognostic biomarker claim."
                ),
                "drug_relevance": (
                    "Drug relevance means a DGIdb-derived interaction or PRISM annotated target was found; it does "
                    "not establish breast-cancer actionability or treatment benefit."
                ),
                "fda": (
                    "Verified means an exact normalized brand-name or active-ingredient match in Drugs@FDA. "
                    "Not verified is unknown, not proof that a product is unapproved."
                ),
            },
            "warnings": list(dict.fromkeys(warnings)),
        }

    def _prognostic_annotations(
        self,
        request: EvidenceAnnotationRequest,
        genes: list[str],
    ) -> tuple[dict[str, dict[str, Any]], list[str]]:
        if not genes:
            return {}, []
        per_gene: dict[str, list[dict[str, Any]]] = {gene: [] for gene in genes}
        warnings: list[str] = []
        for dataset in request.datasets:
            try:
                context = analysis_service._build_patient_context(
                    datasets=[dataset],
                    subtype=request.subtype,
                    mutation_filters=request.mutation_filters,
                    stage_filters=request.stage_filters,
                    target_modality=request.target_modality,
                )
            except (RuntimeError, ValueError) as exc:
                warnings.append(f"{dataset} prognostic annotations unavailable: {exc}")
                continue
            matrix = context["expression"]
            clinical = context["clinical"]
            time_column = f"{request.survival_endpoint.lower()}_months"
            event_column = f"{request.survival_endpoint.lower()}_event"
            if time_column not in clinical.columns or event_column not in clinical.columns:
                warnings.append(f"{request.survival_endpoint} is unavailable in {dataset}.")
                continue
            lookup = {str(column).upper(): str(column) for column in matrix.columns}
            rows: list[dict[str, Any]] = []
            for gene in genes:
                column = lookup.get(gene)
                if column is None:
                    per_gene[gene].append(
                        self._dataset_prognosis_row(dataset, "unavailable", reason="Feature is not measured")
                    )
                    continue
                row = self._screen_gene_survival(
                    dataset=dataset,
                    values=matrix[column],
                    clinical=clinical,
                    time_column=time_column,
                    event_column=event_column,
                )
                rows.append({"gene": gene, **row})
            valid_p_values = [row["p_value"] for row in rows if row.get("p_value") is not None]
            adjusted = self._benjamini_hochberg(valid_p_values)
            adjusted_index = 0
            for row in rows:
                if row.get("p_value") is not None:
                    row["fdr"] = adjusted[adjusted_index]
                    adjusted_index += 1
                cox_frame = row.pop("_cox_frame", None)
                if (
                    row.get("fdr") is not None
                    and row["fdr"] <= request.prognostic_fdr_threshold
                    and cox_frame is not None
                    and row.get("limitation") is None
                ):
                    hazard_ratio, hazard_ci, limitation = self._fit_cox(cox_frame)
                    row["hazard_ratio"] = hazard_ratio
                    row["hazard_ratio_ci"] = hazard_ci
                    row["limitation"] = limitation
                    row["direction"] = (
                        "unfavorable_high_expression"
                        if hazard_ratio is not None and hazard_ratio > 1
                        else "favorable_high_expression"
                        if hazard_ratio is not None and hazard_ratio < 1
                        else None
                    )
                row["signal"] = bool(
                    row.get("fdr") is not None
                    and row["fdr"] <= request.prognostic_fdr_threshold
                    and row.get("hazard_ratio") is not None
                )
                per_gene[row.pop("gene")].append(row)

        result: dict[str, dict[str, Any]] = {}
        for gene, details in per_gene.items():
            tested = [row for row in details if row.get("status") == "tested"]
            signals = [row for row in tested if row.get("signal")]
            directions = {row.get("direction") for row in signals if row.get("direction")}
            if len(directions) > 1:
                status = "discordant"
            elif len(signals) >= 2:
                status = "replicated_signal"
            elif len(signals) == 1 and len(request.datasets) > 1:
                status = "single_cohort_signal"
            elif len(signals) == 1:
                status = "supported_signal"
            elif tested:
                status = "not_supported"
            else:
                status = "unavailable"
            result[gene] = {
                "status": status,
                "has_exploratory_signal": bool(signals),
                "direction": next(iter(directions)) if len(directions) == 1 else None,
                "endpoint": request.survival_endpoint,
                "fdr_threshold": request.prognostic_fdr_threshold,
                "tested_dataset_count": len(tested),
                "supporting_dataset_count": len(signals),
                "dataset_results": details,
            }
        return result, warnings

    def _screen_gene_survival(
        self,
        *,
        dataset: str,
        values: pd.Series,
        clinical: pd.DataFrame,
        time_column: str,
        event_column: str,
    ) -> dict[str, Any]:
        frame = pd.DataFrame(
            {
                "value": pd.to_numeric(values, errors="coerce"),
                "time": pd.to_numeric(clinical[time_column], errors="coerce"),
                "event": pd.to_numeric(clinical[event_column], errors="coerce"),
            }
        ).dropna()
        frame = frame.loc[frame["time"] >= 0]
        if frame.shape[0] < MIN_SURVIVAL_SAMPLES or frame["value"].nunique() < 2:
            return self._dataset_prognosis_row(
                dataset,
                "unavailable",
                sample_count=int(frame.shape[0]),
                reason="Insufficient variable survival observations",
            )
        threshold = float(frame["value"].median())
        frame["high_group"] = (frame["value"] > threshold).astype(int)
        if frame["high_group"].nunique() < 2:
            return self._dataset_prognosis_row(
                dataset,
                "unavailable",
                sample_count=int(frame.shape[0]),
                reason="Median split produced one group",
            )
        high = frame.loc[frame["high_group"] == 1]
        low = frame.loc[frame["high_group"] == 0]
        high_events = int(high["event"].sum())
        low_events = int(low["event"].sum())
        total_events = high_events + low_events
        try:
            from lifelines.statistics import logrank_test

            p_value = float(
                logrank_test(
                    high["time"],
                    low["time"],
                    event_observed_A=high["event"],
                    event_observed_B=low["event"],
                ).p_value
            )
        except Exception as exc:
            return self._dataset_prognosis_row(
                dataset,
                "unavailable",
                sample_count=int(frame.shape[0]),
                reason=f"Survival fit failed: {exc}",
            )
        hazard_ratio = None
        hazard_ci: list[float | None] = [None, None]
        guardrail = analysis_service._cox_guardrail_warning(
            total_event_count=total_events,
            high_event_count=high_events,
            low_event_count=low_events,
        )
        return {
            "dataset": dataset,
            "status": "tested",
            "sample_count": int(frame.shape[0]),
            "event_count": total_events,
            "high_group_events": high_events,
            "low_group_events": low_events,
            "threshold": threshold,
            "p_value": p_value,
            "fdr": None,
            "hazard_ratio": hazard_ratio,
            "hazard_ratio_ci": hazard_ci,
            "direction": (
                "unfavorable_high_expression"
                if hazard_ratio is not None and hazard_ratio > 1
                else "favorable_high_expression"
                if hazard_ratio is not None and hazard_ratio < 1
                else None
            ),
            "signal": False,
            "limitation": guardrail,
            "_cox_frame": frame[["time", "event", "high_group"]] if guardrail is None else None,
        }

    def _fit_cox(
        self,
        frame: pd.DataFrame,
    ) -> tuple[float | None, list[float | None], str | None]:
        try:
            from lifelines import CoxPHFitter

            cph = CoxPHFitter()
            cph.fit(frame, duration_col="time", event_col="event")
            summary = cph.summary.loc["high_group"]
            return (
                float(summary["exp(coef)"]),
                [
                    float(summary["exp(coef) lower 95%"]),
                    float(summary["exp(coef) upper 95%"]),
                ],
                None,
            )
        except Exception as exc:
            return None, [None, None], f"Unable to fit guarded Cox model: {exc}"

    def _gene_drug_annotations(self, genes: list[str]) -> dict[str, dict[str, Any]]:
        catalog = data_loader.get_catalog()
        output: dict[str, dict[str, Any]] = {}
        for gene in genes:
            summary = analysis_service._interaction_summary(
                catalog.gene_to_drugs.get(gene, []),
                breast_cancer_drug_markers=catalog.breast_cancer_drug_markers,
            )
            fda_rows = self._drug_annotations(summary["drugs"])
            verified = [row for row in fda_rows.values() if row["fda_status"] == "verified_approved"]
            output[gene] = {
                "has_interaction": bool(summary["has_interaction"]),
                "interaction_tier": summary["interaction_tier"],
                "matched_drug_count": summary["matched_drug_count"],
                "matched_drugs": summary["drugs"],
                "fda_verified_drug_count": len(verified),
                "fda_verified_drugs": [row["query_name"] for row in verified],
            }
        return output

    def _drug_annotations(self, drugs: list[str]) -> dict[str, dict[str, Any]]:
        catalog = data_loader.get_catalog()
        table = catalog.fda_drug_approvals
        output: dict[str, dict[str, Any]] = {}
        if table.empty:
            return {
                drug: self._unverified_drug(drug, reason="FDA Drugs@FDA lookup is not loaded")
                for drug in drugs
            }
        normalized_queries = {drug: self._normalize_drug(drug) for drug in drugs}
        selected = table.loc[table["normalized_name"].isin(set(normalized_queries.values()))]
        grouped = {name: frame for name, frame in selected.groupby("normalized_name", sort=False)}
        for drug, normalized in normalized_queries.items():
            matches = grouped.get(normalized)
            if matches is None or matches.empty:
                output[drug] = self._unverified_drug(drug, normalized_name=normalized)
                continue
            output[drug] = {
                "query_name": drug,
                "normalized_name": normalized,
                "fda_status": "verified_approved",
                "fda_approved": True,
                "match_basis": sorted(set(matches["match_basis"].astype(str))),
                "matched_terms": sorted(set(matches["matched_term"].astype(str)))[:20],
                "application_numbers": sorted(set(matches["application_number"].astype(str)))[:30],
                "marketing_statuses": sorted(set(matches["marketing_status"].astype(str)))[:10],
                "snapshot_date": str(matches["snapshot_date"].iloc[0]),
                "source": "FDA Drugs@FDA",
                "source_url": str(matches["source_url"].iloc[0]),
                "note": "Exact normalized brand-name or active-ingredient match in Drugs@FDA.",
            }
        return output

    def _fda_snapshot_date(self) -> str | None:
        table = data_loader.get_catalog().fda_drug_approvals
        return str(table["snapshot_date"].iloc[0]) if not table.empty else None

    def _unverified_drug(
        self,
        drug: str,
        *,
        normalized_name: str | None = None,
        reason: str | None = None,
    ) -> dict[str, Any]:
        return {
            "query_name": drug,
            "normalized_name": normalized_name or self._normalize_drug(drug),
            "fda_status": "not_verified",
            "fda_approved": None,
            "match_basis": [],
            "matched_terms": [],
            "application_numbers": [],
            "marketing_statuses": [],
            "snapshot_date": self._fda_snapshot_date(),
            "source": "FDA Drugs@FDA",
            "source_url": "https://www.fda.gov/drugs/drug-approvals-and-databases/drugsfda-data-files",
            "note": reason or "No exact normalized Drugs@FDA match; this is unknown, not evidence of non-approval.",
        }

    def _dataset_prognosis_row(
        self,
        dataset: str,
        status: str,
        *,
        sample_count: int = 0,
        reason: str,
    ) -> dict[str, Any]:
        return {
            "dataset": dataset,
            "status": status,
            "sample_count": sample_count,
            "event_count": None,
            "p_value": None,
            "fdr": None,
            "hazard_ratio": None,
            "hazard_ratio_ci": [None, None],
            "direction": None,
            "signal": False,
            "limitation": reason,
        }

    def _unavailable_prognosis(self, reason: str) -> dict[str, Any]:
        return {
            "status": "unavailable",
            "has_exploratory_signal": False,
            "direction": None,
            "endpoint": None,
            "fdr_threshold": None,
            "tested_dataset_count": 0,
            "supporting_dataset_count": 0,
            "dataset_results": [],
            "limitation": reason,
        }

    def _empty_gene_drug_annotation(self) -> dict[str, Any]:
        return {
            "has_interaction": False,
            "interaction_tier": "none",
            "matched_drug_count": 0,
            "matched_drugs": [],
            "fda_verified_drug_count": 0,
            "fda_verified_drugs": [],
        }

    def _normalize_drug(self, value: str) -> str:
        value = re.sub(r"\s*\(PRISM:[^)]+\)\s*$", "", str(value), flags=re.IGNORECASE)
        value = re.sub(r"\s*\(CTRP:[^)]+\)\s*$", "", value, flags=re.IGNORECASE)
        return re.sub(r"[^A-Z0-9]+", "", value.upper())

    def _unique(self, values: list[str], *, upper: bool) -> list[str]:
        cleaned = [str(value).strip() for value in values if str(value).strip()]
        if upper:
            cleaned = [value.upper() for value in cleaned]
        return list(dict.fromkeys(cleaned))

    def _benjamini_hochberg(self, p_values: list[float]) -> list[float]:
        if not p_values:
            return []
        values = np.asarray(p_values, dtype=float)
        order = np.argsort(values)
        ranked = values[order]
        adjusted = ranked * len(values) / np.arange(1, len(values) + 1)
        adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
        output = np.empty_like(adjusted)
        output[order] = np.clip(adjusted, 0.0, 1.0)
        return output.tolist()


evidence_annotation_service = EvidenceAnnotationService()
