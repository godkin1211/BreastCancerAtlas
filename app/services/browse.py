from __future__ import annotations

import hashlib
import json
from typing import Any

import pandas as pd

from app.core.config import settings
from app.services.cache import TTLCache
from app.services.data_loader import UNASSIGNED_SUBTYPE, data_loader


DEPENDENCY_THRESHOLD = -0.5
STRONG_DEPENDENCY_THRESHOLD = -1.0


def _clean_number(value: Any) -> float | None:
    if value is None or pd.isna(value):
        return None
    return float(value)


def _subtype_counts(frame: pd.DataFrame) -> list[dict[str, Any]]:
    if frame.empty or "canonical_subtype" not in frame.columns:
        return []
    counts = (
        frame["canonical_subtype"]
        .fillna(UNASSIGNED_SUBTYPE)
        .astype(str)
        .value_counts()
        .sort_index()
    )
    total = int(counts.sum())
    return [
        {
            "subtype": str(subtype),
            "count": int(count),
            "fraction": float(count / total) if total else None,
        }
        for subtype, count in counts.items()
    ]


def _coerce_dataset(value: str) -> str:
    dataset = value.strip().upper()
    if dataset not in {"TCGA", "METABRIC", "CCLE", "DEPMAP"}:
        raise ValueError(f"Unsupported Browse dataset: {value}")
    return dataset


def _coerce_modality(value: str) -> str:
    modality = value.strip().lower()
    if modality not in {"gene_expression", "protein_expression", "dependency"}:
        raise ValueError(f"Unsupported Browse data type: {value}")
    return modality


class BrowseService:
    def __init__(self) -> None:
        self.cache = TTLCache(
            ttl_seconds=settings.cache_ttl_seconds,
            max_entries=settings.cache_max_entries,
        )

    def subtype_summary(
        self,
        *,
        dataset: str,
        subtype: str,
        target_modality: str,
        limit: int,
    ) -> dict[str, Any]:
        safe_dataset = _coerce_dataset(dataset)
        safe_modality = _coerce_modality(target_modality)
        supported = {
            "TCGA": {"gene_expression", "protein_expression"},
            "METABRIC": {"gene_expression"},
            "CCLE": {"gene_expression"},
            "DEPMAP": {"dependency"},
        }
        if safe_modality not in supported[safe_dataset]:
            raise ValueError(f"{safe_dataset} does not provide {safe_modality} in Browse.")
        safe_subtype = subtype.strip() or "All"
        safe_limit = max(1, min(int(limit), 100))
        cache_key = self._cache_key(
            "browse_subtype",
            {
                "dataset": safe_dataset,
                "subtype": safe_subtype,
                "target_modality": safe_modality,
                "limit": safe_limit,
            },
        )
        cached = self.cache.get(cache_key)
        if cached is not None:
            return cached

        expression = self._expression_extremes(
            dataset=safe_dataset,
            subtype=safe_subtype,
            target_modality=safe_modality,
            limit=safe_limit,
        ) if safe_modality != "dependency" else None
        dependency = self._dependency_extremes(
            subtype=safe_subtype,
            limit=safe_limit,
        ) if safe_modality == "dependency" else None
        warnings = [
            *((expression or {}).get("warnings") or []),
            *((dependency or {}).get("warnings") or []),
        ]
        response = {
            "request": {
                "dataset": safe_dataset,
                "subtype": safe_subtype,
                "target_modality": safe_modality,
                "limit": safe_limit,
            },
            "subtype_distributions": self._subtype_distributions(dataset=safe_dataset, target_modality=safe_modality),
            "expression": expression,
            "dependency": dependency,
            "warnings": warnings,
        }
        self.cache.set(cache_key, response)
        return response

    def _expression_extremes(
        self,
        *,
        dataset: str,
        subtype: str,
        target_modality: str,
        limit: int,
    ) -> dict[str, Any]:
        catalog = data_loader.get_catalog()
        warnings: list[str] = []
        matrix_dataset = dataset
        patient_dataset = catalog.patients.get(dataset)
        if dataset == "CCLE":
            matrix = catalog.cell_lines.expression
            clinical = catalog.cell_lines.metadata.copy()
            metric_label = "median_expression"
            feature_entity = "gene"
        elif patient_dataset is None:
            return self._empty_expression(dataset=dataset, target_modality=target_modality, warnings=[f"{dataset} is not loaded."])
        elif target_modality == "protein_expression":
            matrix = patient_dataset.proteomics
            clinical = patient_dataset.clinical.copy()
            metric_label = "median_protein_expression"
            feature_entity = "protein"
        else:
            matrix = patient_dataset.expression
            clinical = patient_dataset.clinical.copy()
            metric_label = "median_expression"
            feature_entity = "gene"
        if matrix.empty:
            return self._empty_expression(
                dataset=matrix_dataset,
                target_modality=target_modality,
                warnings=[f"{matrix_dataset} has no {target_modality} matrix."],
            )

        sample_ids = clinical.index.intersection(matrix.index)
        if subtype != "All":
            clinical = clinical.loc[
                clinical["canonical_subtype"]
                .fillna(UNASSIGNED_SUBTYPE)
                .eq(subtype)
            ]
            sample_ids = sample_ids.intersection(clinical.index)
        retained = matrix.loc[sample_ids]
        if retained.empty:
            return self._empty_expression(
                dataset=matrix_dataset,
                target_modality=target_modality,
                warnings=[f"No {matrix_dataset} samples matched subtype {subtype} for {target_modality}."],
            )

        median_scores = retained.median(axis=0, skipna=True).dropna()
        mean_scores = retained.mean(axis=0, skipna=True)
        valid_counts = retained.notna().sum(axis=0)
        box_stats = self._box_stats(retained)
        highest = self._expression_rows(
            median_scores.sort_values(ascending=False).head(limit),
            mean_scores=mean_scores,
            valid_counts=valid_counts,
            box_stats=box_stats,
            metric_label=metric_label,
        )
        lowest = self._expression_rows(
            median_scores.sort_values(ascending=True).head(limit),
            mean_scores=mean_scores,
            valid_counts=valid_counts,
            box_stats=box_stats,
            metric_label=metric_label,
        )
        return {
            "dataset": matrix_dataset,
            "target_modality": target_modality,
            "feature_entity": feature_entity,
            "subtype": subtype,
            "sample_count": int(retained.shape[0]),
            "sample_kind": "cell lines" if dataset == "CCLE" else "patient samples",
            "feature_count": int(median_scores.shape[0]),
            "metric": metric_label,
            "highest": highest,
            "lowest": lowest,
            "warnings": warnings,
        }

    def _dependency_extremes(self, *, subtype: str, limit: int) -> dict[str, Any]:
        catalog = data_loader.get_catalog()
        scores = catalog.cell_lines.dependency_scores
        metadata = catalog.cell_lines.dependency_metadata
        if scores.empty or metadata.empty:
            return {
                "subtype": subtype,
                "cell_line_count": 0,
                "gene_count": 0,
                "metric": "median_chronos_score",
                "strongest_dependency": [],
                "weakest_dependency": [],
                "warnings": ["DepMap Chronos dependency scores are not loaded."],
            }

        cell_line_ids = metadata.index.intersection(scores.index)
        retained_metadata = metadata.loc[cell_line_ids]
        if subtype != "All":
            retained_metadata = retained_metadata.loc[
                retained_metadata["canonical_subtype"]
                .fillna(UNASSIGNED_SUBTYPE)
                .eq(subtype)
            ]
            cell_line_ids = retained_metadata.index.intersection(scores.index)
        retained = scores.loc[cell_line_ids]
        if retained.empty:
            return {
                "subtype": subtype,
                "cell_line_count": 0,
                "gene_count": 0,
                "metric": "median_chronos_score",
                "strongest_dependency": [],
                "weakest_dependency": [],
                "warnings": [f"No DepMap cell lines matched subtype {subtype}."],
            }

        median_scores = retained.median(axis=0, skipna=True).dropna()
        mean_scores = retained.mean(axis=0, skipna=True)
        valid_counts = retained.notna().sum(axis=0)
        dependent_counts = retained.le(DEPENDENCY_THRESHOLD).sum(axis=0)
        strong_counts = retained.le(STRONG_DEPENDENCY_THRESHOLD).sum(axis=0)
        box_stats = self._box_stats(retained)
        strongest = self._dependency_rows(
            median_scores.sort_values(ascending=True).head(limit),
            mean_scores=mean_scores,
            valid_counts=valid_counts,
            dependent_counts=dependent_counts,
            strong_counts=strong_counts,
            box_stats=box_stats,
        )
        weakest = self._dependency_rows(
            median_scores.sort_values(ascending=False).head(limit),
            mean_scores=mean_scores,
            valid_counts=valid_counts,
            dependent_counts=dependent_counts,
            strong_counts=strong_counts,
            box_stats=box_stats,
        )
        return {
            "subtype": subtype,
            "cell_line_count": int(retained.shape[0]),
            "gene_count": int(median_scores.shape[0]),
            "metric": "median_chronos_score",
            "score_interpretation": "Lower and more negative Chronos scores indicate stronger dependency after knockout.",
            "strongest_dependency": strongest,
            "weakest_dependency": weakest,
            "warnings": [],
        }

    def _expression_rows(
        self,
        ranked: pd.Series,
        *,
        mean_scores: pd.Series,
        valid_counts: pd.Series,
        box_stats: pd.DataFrame,
        metric_label: str,
    ) -> list[dict[str, Any]]:
        rows = []
        for gene_symbol, median_value in ranked.items():
            stats = box_stats[gene_symbol] if gene_symbol in box_stats.columns else pd.Series(dtype=float)
            rows.append(
                {
                    "gene_symbol": str(gene_symbol),
                    metric_label: _clean_number(median_value),
                    "mean_value": _clean_number(mean_scores.get(gene_symbol)),
                    "valid_sample_count": int(valid_counts.get(gene_symbol, 0)),
                    "minimum": _clean_number(stats.get("minimum")),
                    "q1": _clean_number(stats.get("q1")),
                    "median": _clean_number(stats.get("median")),
                    "q3": _clean_number(stats.get("q3")),
                    "maximum": _clean_number(stats.get("maximum")),
                }
            )
        return rows

    def _dependency_rows(
        self,
        ranked: pd.Series,
        *,
        mean_scores: pd.Series,
        valid_counts: pd.Series,
        dependent_counts: pd.Series,
        strong_counts: pd.Series,
        box_stats: pd.DataFrame,
    ) -> list[dict[str, Any]]:
        rows = []
        for gene_symbol, median_value in ranked.items():
            valid_count = int(valid_counts.get(gene_symbol, 0))
            dependent_count = int(dependent_counts.get(gene_symbol, 0))
            stats = box_stats[gene_symbol] if gene_symbol in box_stats.columns else pd.Series(dtype=float)
            rows.append(
                {
                    "gene_symbol": str(gene_symbol),
                    "median_chronos_score": _clean_number(median_value),
                    "mean_chronos_score": _clean_number(mean_scores.get(gene_symbol)),
                    "valid_cell_line_count": valid_count,
                    "dependent_cell_line_count": dependent_count,
                    "strong_dependency_count": int(strong_counts.get(gene_symbol, 0)),
                    "dependency_fraction": dependent_count / valid_count if valid_count else None,
                    "minimum": _clean_number(stats.get("minimum")),
                    "q1": _clean_number(stats.get("q1")),
                    "median": _clean_number(stats.get("median")),
                    "q3": _clean_number(stats.get("q3")),
                    "maximum": _clean_number(stats.get("maximum")),
                }
            )
        return rows

    def _box_stats(self, matrix: pd.DataFrame) -> pd.DataFrame:
        if matrix.empty:
            return pd.DataFrame()
        quantiles = matrix.quantile([0.25, 0.5, 0.75], axis=0, numeric_only=True)
        quantiles.index = ["q1", "median", "q3"]
        stats = pd.concat(
            [
                matrix.min(axis=0, skipna=True).to_frame("minimum").T,
                quantiles,
                matrix.max(axis=0, skipna=True).to_frame("maximum").T,
            ],
            axis=0,
        )
        return stats

    def _subtype_distributions(self, *, dataset: str, target_modality: str) -> list[dict[str, Any]]:
        catalog = data_loader.get_catalog()
        sample_kind = "patient samples"
        if dataset == "DEPMAP":
            metadata = catalog.cell_lines.dependency_metadata
            matrix = catalog.cell_lines.dependency_scores
            source, source_key, sample_kind = "DepMap Chronos", "depmap_chronos", "cell lines"
        elif dataset == "CCLE":
            metadata = catalog.cell_lines.metadata
            matrix = catalog.cell_lines.expression
            source, source_key, sample_kind = "CCLE expression", "ccle_expression", "cell lines"
        else:
            patient = catalog.patients.get(dataset)
            if patient is None:
                return []
            metadata = patient.clinical
            protein = target_modality == "protein_expression"
            matrix = patient.proteomics if protein else patient.expression
            suffix = "protein" if protein else "expression"
            source, source_key = f"{dataset} {suffix}", f"{dataset.lower()}_{suffix}"
        if metadata.empty or matrix.empty:
            return []
        ids = metadata.index.intersection(matrix.index)
        return [self._distribution_payload(
            source=source, source_key=source_key, sample_kind=sample_kind,
            items=_subtype_counts(metadata.loc[ids]),
        )]

    def _distribution_payload(
        self,
        *,
        source: str,
        source_key: str,
        sample_kind: str,
        items: list[dict[str, Any]],
    ) -> dict[str, Any]:
        return {
            "source": source,
            "source_key": source_key,
            "sample_kind": sample_kind,
            "total_count": int(sum(item["count"] for item in items)),
            "items": items,
        }

    def _empty_expression(self, *, dataset: str, target_modality: str, warnings: list[str]) -> dict[str, Any]:
        return {
            "dataset": dataset,
            "target_modality": target_modality,
            "feature_entity": "protein" if target_modality == "protein_expression" else "gene",
            "sample_count": 0,
            "feature_count": 0,
            "metric": "median_protein_expression" if target_modality == "protein_expression" else "median_expression",
            "highest": [],
            "lowest": [],
            "warnings": warnings,
        }

    def _cache_key(self, prefix: str, payload: dict[str, Any]) -> str:
        serialized = json.dumps(payload, sort_keys=True, default=str)
        return f"{prefix}:{hashlib.sha1(serialized.encode('utf-8')).hexdigest()}"


browse_service = BrowseService()
