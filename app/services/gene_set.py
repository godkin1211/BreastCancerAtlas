from __future__ import annotations

from collections import defaultdict
from typing import Any

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, leaves_list, linkage
from scipy.spatial.distance import squareform
from scipy.stats import hypergeom

from app.api.schemas import GeneSetAnalysisRequest
from app.services.analysis import analysis_service
from app.services.data_loader import data_loader
from app.services.relationships import relationship_service
from app.services.shared_tf import shared_tf_evidence_service
from app.services.shared_rbp import shared_rbp_evidence_service
from app.services.gene_set_survival import query_survival_table


MIN_PROFILE_SAMPLES = 5
SIMILARITY_SUPPORT_R = 0.30
SHARED_SENSITIVITY_R = -0.30


class GeneSetAnalysisService:
    """Analyze a molecular set with input-only interactions and shared-partner evidence."""

    def analyze(self, request: GeneSetAnalysisRequest) -> dict[str, Any]:
        requested = self._unique_symbols(request.target_items)
        if len(requested) < 2:
            raise ValueError("Enter at least two distinct gene symbols for molecular-set analysis")

        context = analysis_service._build_patient_context(
            datasets=request.datasets,
            subtype=request.subtype,
            mutation_filters=request.mutation_filters,
            stage_filters=request.stage_filters,
            target_modality=request.target_modality,
        )
        matrix = context["expression"].apply(pd.to_numeric, errors="coerce")
        lookup = {str(column).upper(): str(column) for column in matrix.columns}
        resolved = [lookup[symbol] for symbol in requested if symbol in lookup]
        missing = [symbol for symbol in requested if symbol not in lookup]
        unusable = [
            symbol
            for symbol in resolved
            if matrix[symbol].count() < MIN_PROFILE_SAMPLES or matrix[symbol].nunique(dropna=True) < 2
        ]
        resolved = [symbol for symbol in resolved if symbol not in unusable]
        if len(resolved) < 2:
            raise ValueError(
                "At least two requested genes must have variable profiles in the selected patient cohort"
            )

        similarity = self._similarity_payload(
            matrix=matrix,
            resolved=resolved,
            target_modality=request.target_modality,
            max_clusters=request.max_clusters,
            similar_limit=request.similar_limit,
        )
        cluster_members = {
            int(cluster["cluster_id"]): list(cluster["members"])
            for cluster in similarity["clusters"]
        }
        pathway_enrichment = self._pathway_enrichment_payload(
            resolved=resolved,
            cluster_members=cluster_members,
            measured_universe={str(column).upper() for column in matrix.columns},
            limit=request.pathway_limit,
        )
        shared_sensitivity = self._shared_drug_sensitivity_payload(
            resolved=resolved,
            target_modality=request.target_modality,
            ccle_subtype=request.ccle_subtype,
            minimum=request.min_shared_sensitive_genes,
            limit=request.drug_limit,
        )
        multi_target_drugs = self._multi_target_drug_payload(
            resolved=resolved,
            minimum=request.min_target_genes,
            limit=request.drug_limit,
        )

        interaction_warning = None
        try:
            input_interactions = relationship_service.input_target_subnetwork(
                targets=resolved,
                target_modality=request.target_modality,
            )
        except RuntimeError as exc:
            input_interactions = relationship_service.empty_input_target_subnetwork(
                resolved,
                request.target_modality,
            )
            interaction_warning = str(exc)

        shared_tf_evidence = shared_tf_evidence_service.lookup(requested, request.shared_tf_limit)
        shared_rbp_evidence = shared_rbp_evidence_service.lookup(requested)
        survival = query_survival_table(request, requested, context)
        warnings = list(context["warnings"])
        warnings.extend(shared_tf_evidence["warnings"])
        if missing:
            warnings.append(f"Missing requested features: {', '.join(missing)}")
        if unusable:
            warnings.append(
                "Features without enough variable observations were excluded: " + ", ".join(unusable)
            )
        warnings.extend(similarity.pop("warnings"))
        warnings.extend(shared_sensitivity.get("warnings", []))
        if interaction_warning:
            warnings.append(interaction_warning)

        return {
            "request": request.model_dump(),
            "cohort_definition": {
                "dataset": context["contributing_datasets"][0],
                "sample_count": int(matrix.shape[0]),
                "subtype": request.subtype,
                "target_modality": request.target_modality,
                "mutation_filters": request.mutation_filters,
                "stage_filters": request.stage_filters,
            },
            "target_resolution": {
                "requested_items": requested,
                "resolved_items": resolved,
                "missing_items": missing,
                "unusable_items": unusable,
            },
            "similarity": similarity,
            "input_interactions": input_interactions,
            "shared_tf_evidence": shared_tf_evidence,
            "shared_rbp_evidence": shared_rbp_evidence,
            "survival": survival,
            "pathway_enrichment": pathway_enrichment,
            "shared_drug_sensitivity": shared_sensitivity,
            "multi_target_drugs": multi_target_drugs,
            "omitted_analyses": [
                "General interaction-neighbor expansion beyond input targets (shared RNA-binding protein evidence is reported separately)",
                "Full TF-network expansion beyond shared ChIP-Atlas evidence tables",
            ],
            "warnings": list(dict.fromkeys(warnings)),
            "interpretation": {
                "similarity": (
                    "Spearman profile similarity within the selected cohort; correlation distance is "
                    "sqrt(2 * (1 - rho)). Clusters are exploratory co-variation groups, not molecular classes. "
                    "Similar measured features are searched directly against every input target: shared matches "
                    f"have rho >= {SIMILARITY_SUPPORT_R:.2f} with at least two inputs, while target-specific views "
                    "are ranked by rho to the selected input."
                ),
                "input_interactions": (
                    "Only source-level RNA-RNA, RNA-protein, and protein-protein records whose two endpoints "
                    "are both resolved input targets are retained. An absent edge means no matching local "
                    "relationship record was found; no edge is inferred from profile similarity."
                ),
                "pathways": (
                    "One-sided hypergeometric over-representation with Benjamini-Hochberg FDR, using "
                    "features measurable in the selected patient matrix as the background."
                ),
                "drug_sensitivity": (
                    "Shared sensitivity means higher expression is associated with lower CCLE AUC "
                    f"(Spearman rho <= {SHARED_SENSITIVITY_R:.2f}); it does not establish drug targeting or causality."
                ),
                "multi_target_drugs": (
                    "Distinct from sensitivity: these rows aggregate DGIdb-derived drug-gene interactions "
                    "and PRISM annotated drug targets."
                ),
            },
        }

    def _similarity_payload(
        self,
        *,
        matrix: pd.DataFrame,
        resolved: list[str],
        target_modality: str,
        max_clusters: int,
        similar_limit: int,
    ) -> dict[str, Any]:
        input_frame = matrix.loc[:, resolved]
        correlation = input_frame.corr(method="spearman", min_periods=MIN_PROFILE_SAMPLES)
        warnings: list[str] = []
        if correlation.isna().to_numpy().any():
            warnings.append(
                "Some pairwise correlations were unavailable after filtering and were assigned rho=0 for clustering."
            )
        correlation_values = correlation.fillna(0.0).clip(-1.0, 1.0).to_numpy(dtype=float, copy=True)
        np.fill_diagonal(correlation_values, 1.0)
        correlation = pd.DataFrame(correlation_values, index=resolved, columns=resolved)
        distance = np.sqrt(np.maximum(0.0, 2.0 * (1.0 - correlation_values)))
        np.fill_diagonal(distance, 0.0)

        labels, tree, silhouette_score, selection_note = self._choose_clusters(
            distance,
            max_clusters=max_clusters,
        )
        labels = self._ordered_cluster_labels(labels, tree)
        ranked_matrix = matrix.rank(axis=0, method="average", na_option="keep")
        ranked_inputs = ranked_matrix.loc[:, resolved]
        standardized_inputs = self._standardize_columns(ranked_inputs)
        similar_features = self._direct_similar_features(
            ranked_matrix=ranked_matrix,
            targets=resolved,
            excluded=set(resolved),
            limit=similar_limit,
            entity_type="protein" if target_modality == "protein_expression" else "gene",
        )

        pairwise = []
        for left_index, left in enumerate(resolved):
            for right_index in range(left_index + 1, len(resolved)):
                right = resolved[right_index]
                valid_n = int(input_frame[[left, right]].dropna().shape[0])
                pairwise.append(
                    {
                        "feature_a": left,
                        "feature_b": right,
                        "rho": self._number(correlation.loc[left, right]),
                        "distance": self._number(distance[left_index, right_index]),
                        "n": valid_n,
                    }
                )

        clusters: list[dict[str, Any]] = []
        points: list[dict[str, Any]] = []
        prototypes: dict[int, pd.Series] = {}
        for cluster_id in sorted(set(labels.tolist())):
            indices = np.flatnonzero(labels == cluster_id)
            members = [resolved[index] for index in indices]
            cluster_distance = distance[np.ix_(indices, indices)]
            medoid_local = int(np.argmin(cluster_distance.mean(axis=1)))
            medoid_index = int(indices[medoid_local])
            medoid = resolved[medoid_index]
            prototype = standardized_inputs.loc[:, members].mean(axis=1, skipna=True)
            prototypes[int(cluster_id)] = prototype
            distance_to_prototype = self._profile_distances_to_vector(
                standardized_inputs.loc[:, members],
                prototype,
            )
            within_distances = cluster_distance[np.triu_indices(len(indices), k=1)]
            mean_within_distance = float(np.mean(within_distances)) if within_distances.size else 0.0
            clusters.append(
                {
                    "cluster_id": int(cluster_id),
                    "members": members,
                    "member_count": len(members),
                    "medoid": medoid,
                    "mean_within_distance": self._number(mean_within_distance),
                }
            )
            for local_index, global_index in enumerate(indices):
                points.append(
                    {
                        "name": resolved[int(global_index)],
                        "cluster_id": int(cluster_id),
                        "is_medoid": int(global_index) == medoid_index,
                        "distance_to_medoid": self._number(distance[int(global_index), medoid_index]),
                        "distance_to_prototype": self._number(distance_to_prototype[local_index]),
                    }
                )

        cluster_center_distances = []
        cluster_ids = sorted(prototypes)
        for left_index, left_id in enumerate(cluster_ids):
            for right_id in cluster_ids[left_index + 1 :]:
                prototype_rho = self._series_correlation(prototypes[left_id], prototypes[right_id])
                prototype_rho = prototype_rho if prototype_rho is not None else 0.0
                cluster_center_distances.append(
                    {
                        "cluster_a": left_id,
                        "cluster_b": right_id,
                        "prototype_rho": self._number(prototype_rho),
                        "prototype_distance": self._number(
                            np.sqrt(max(0.0, 2.0 * (1.0 - prototype_rho)))
                        ),
                    }
                )

        ordered_names = [resolved[int(index)] for index in leaves_list(tree)] if tree is not None else resolved
        return {
            "method": "Spearman correlation profile similarity",
            "distance_metric": "sqrt(2 * (1 - Spearman rho))",
            "cluster_method": "average-linkage hierarchical clustering",
            "cluster_count": len(clusters),
            "cluster_selection": selection_note,
            "silhouette_score": self._number(silhouette_score),
            "sample_count": int(matrix.shape[0]),
            "pairwise": pairwise,
            "matrix_order": ordered_names,
            "points": sorted(points, key=lambda row: resolved.index(row["name"])),
            "clusters": clusters,
            "cluster_center_distances": cluster_center_distances,
            "similar_features": similar_features,
            "warnings": warnings,
        }

    def _choose_clusters(
        self,
        distance: np.ndarray,
        *,
        max_clusters: int,
    ) -> tuple[np.ndarray, np.ndarray | None, float | None, str]:
        item_count = distance.shape[0]
        if item_count == 2:
            return np.ones(item_count, dtype=int), None, None, "Two inputs: distance shown without forcing a split."
        condensed = squareform(distance, checks=False)
        tree = linkage(condensed, method="average", optimal_ordering=True)
        upper = distance[np.triu_indices(item_count, k=1)]
        correlations = 1.0 - (upper**2 / 2.0)
        if correlations.size and float(np.min(correlations)) >= 0.35:
            return (
                np.ones(item_count, dtype=int),
                tree,
                None,
                "All pairwise rho values are at least 0.35; retained as one cohesive group.",
            )

        best_labels = np.ones(item_count, dtype=int)
        best_score = -1.0
        best_k = 1
        for cluster_count in range(2, min(max_clusters, item_count - 1) + 1):
            labels = fcluster(tree, cluster_count, criterion="maxclust")
            if len(set(labels.tolist())) < 2:
                continue
            score = self._silhouette(distance, labels)
            if score > best_score:
                best_score = score
                best_labels = labels.astype(int)
                best_k = len(set(labels.tolist()))
        if best_score < 0.15:
            return (
                np.ones(item_count, dtype=int),
                tree,
                self._number(best_score),
                "No candidate partition reached silhouette >= 0.15; retained as one group.",
            )
        return (
            best_labels,
            tree,
            float(best_score),
            f"Selected {best_k} clusters by the highest average silhouette among candidate cuts.",
        )

    def _ordered_cluster_labels(self, labels: np.ndarray, tree: np.ndarray | None) -> np.ndarray:
        order = leaves_list(tree).tolist() if tree is not None else list(range(len(labels)))
        remap: dict[int, int] = {}
        next_label = 1
        for index in order:
            old = int(labels[index])
            if old not in remap:
                remap[old] = next_label
                next_label += 1
        return np.asarray([remap[int(label)] for label in labels], dtype=int)

    def _silhouette(self, distance: np.ndarray, labels: np.ndarray) -> float:
        values: list[float] = []
        unique = sorted(set(int(label) for label in labels))
        for index, label in enumerate(labels):
            same = np.flatnonzero(labels == label)
            same = same[same != index]
            if not same.size:
                values.append(0.0)
                continue
            a = float(distance[index, same].mean())
            b = min(
                float(distance[index, np.flatnonzero(labels == other)].mean())
                for other in unique
                if other != int(label)
            )
            denominator = max(a, b)
            values.append((b - a) / denominator if denominator > 0 else 0.0)
        return float(np.mean(values)) if values else 0.0

    def _direct_similar_features(
        self,
        *,
        ranked_matrix: pd.DataFrame,
        targets: list[str],
        excluded: set[str],
        limit: int,
        entity_type: str,
    ) -> dict[str, Any]:
        correlations, counts = self._feature_target_correlations(
            ranked_matrix,
            targets,
        )
        normalized_excluded = {str(name).upper() for name in excluded}
        candidate_metrics: list[dict[str, Any]] = []
        for name in correlations.index:
            if str(name).upper() in normalized_excluded:
                continue
            values = correlations.loc[name]
            finite_values = values.dropna()
            if finite_values.empty:
                continue
            best_target = str(finite_values.idxmax())
            best_rho = float(finite_values.loc[best_target])
            if best_rho < SIMILARITY_SUPPORT_R:
                continue
            support_mask = finite_values >= SIMILARITY_SUPPORT_R
            supporting_target_count = int(support_mask.sum())
            supported_values = finite_values.loc[support_mask]
            candidate_metrics.append(
                {
                    "name": str(name),
                    "entity_type": entity_type,
                    "best_matching_target": best_target,
                    "best_rho": self._number(best_rho),
                    "mean_rho_all_targets": self._number(float(finite_values.mean())),
                    "mean_rho_supported_targets": self._number(float(supported_values.mean())),
                    "supporting_target_count": supporting_target_count,
                    "target_count": len(targets),
                    "support_fraction": self._number(supporting_target_count / len(targets)),
                    "match_scope": (
                        "shared"
                        if supporting_target_count >= min(2, len(targets))
                        else "single_target"
                    ),
                }
            )

        shared_minimum = min(2, len(targets))
        shared_candidates = sorted(
            (
                row
                for row in candidate_metrics
                if row["supporting_target_count"] >= shared_minimum
            ),
            key=lambda row: (
                int(row["supporting_target_count"]),
                float(row["mean_rho_supported_targets"] or -1),
                float(row["best_rho"] or -1),
            ),
            reverse=True,
        )[:limit]
        shared_results = [
            self._serialize_similar_feature(
                row,
                correlations=correlations,
                counts=counts,
                targets=targets,
            )
            for row in shared_candidates
        ]
        by_target = []
        for target in targets:
            target_candidates = [
                row
                for row in candidate_metrics
                if pd.notna(correlations.loc[row["name"], target])
                and float(correlations.loc[row["name"], target]) >= SIMILARITY_SUPPORT_R
            ]
            target_candidates.sort(
                key=lambda row: (
                    float(correlations.loc[row["name"], target]),
                    int(row["supporting_target_count"]),
                    float(row["mean_rho_all_targets"] or -1),
                ),
                reverse=True,
            )
            by_target.append(
                {
                    "target": target,
                    "results": [
                        self._serialize_similar_feature(
                            row,
                            correlations=correlations,
                            counts=counts,
                            targets=targets,
                            selected_target=target,
                        )
                        for row in target_candidates[:limit]
                    ],
                }
            )

        return {
            "method": "Direct per-input Spearman correlation",
            "support_threshold_rho": SIMILARITY_SUPPORT_R,
            "minimum_shared_target_count": shared_minimum,
            "ranking": {
                "shared": "supporting target count, then mean rho among supported targets",
                "by_target": "Spearman rho to the selected input target",
            },
            "result_limit_per_view": limit,
            "shared_results": shared_results,
            "by_target": by_target,
        }

    def _serialize_similar_feature(
        self,
        metrics: dict[str, Any],
        *,
        correlations: pd.DataFrame,
        counts: pd.DataFrame,
        targets: list[str],
        selected_target: str | None = None,
    ) -> dict[str, Any]:
        name = str(metrics["name"])
        values = correlations.loc[name]
        supporting_targets = [
            target
            for target in targets
            if pd.notna(values.get(target)) and float(values[target]) >= SIMILARITY_SUPPORT_R
        ]
        result = {
            **metrics,
            "supporting_targets": supporting_targets,
            "target_correlations": [
                {
                    "target": target,
                    "rho": self._number(values.get(target)),
                    "n": int(counts.loc[name, target]),
                    "supported": target in supporting_targets,
                }
                for target in targets
            ],
        }
        if selected_target is not None:
            result["selected_target"] = selected_target
            result["selected_target_rho"] = self._number(values.get(selected_target))
        return result

    def _feature_target_correlations(
        self,
        ranked_matrix: pd.DataFrame,
        targets: list[str],
        *,
        chunk_size: int = 2048,
    ) -> tuple[pd.DataFrame, pd.DataFrame]:
        """Return exact pairwise Pearson correlations of ranks in memory-bounded batches."""

        target_values = ranked_matrix.loc[:, targets].to_numpy(dtype=np.float32, copy=True)
        target_mask = np.isfinite(target_values).astype(np.float32)
        target_zero = np.where(target_mask > 0, target_values, 0.0)
        target_squared = target_zero * target_zero
        complete_targets = bool(np.all(target_mask > 0))
        if complete_targets:
            target_centered = target_values - target_values.mean(axis=0, keepdims=True)
            target_sum_squares = (target_centered * target_centered).sum(axis=0)
        correlation_chunks: list[np.ndarray] = []
        count_chunks: list[np.ndarray] = []
        for start in range(0, ranked_matrix.shape[1], chunk_size):
            stop = min(start + chunk_size, ranked_matrix.shape[1])
            feature_values = ranked_matrix.iloc[:, start:stop].to_numpy(
                dtype=np.float32,
                copy=True,
            )
            if complete_targets and bool(np.isfinite(feature_values).all()):
                feature_centered = feature_values - feature_values.mean(axis=0, keepdims=True)
                numerator = feature_centered.T @ target_centered
                feature_sum_squares = (feature_centered * feature_centered).sum(axis=0)
                denominator = np.sqrt(feature_sum_squares[:, None] * target_sum_squares[None, :])
                chunk_correlations = np.full(numerator.shape, np.nan, dtype=np.float32)
                np.divide(
                    numerator,
                    denominator,
                    out=chunk_correlations,
                    where=denominator > 1e-12,
                )
                correlation_chunks.append(np.clip(chunk_correlations, -1.0, 1.0))
                count_chunks.append(
                    np.full(numerator.shape, ranked_matrix.shape[0], dtype=np.int32)
                )
                continue
            feature_mask = np.isfinite(feature_values).astype(np.float32)
            feature_zero = np.where(feature_mask > 0, feature_values, 0.0)
            pair_counts = feature_mask.T @ target_mask
            safe_counts = np.maximum(pair_counts, 1.0)
            feature_sums = feature_zero.T @ target_mask
            target_sums = feature_mask.T @ target_zero
            feature_square_sums = (feature_zero * feature_zero).T @ target_mask
            target_square_sums = feature_mask.T @ target_squared
            cross_sums = feature_zero.T @ target_zero
            numerator = cross_sums - (feature_sums * target_sums / safe_counts)
            feature_variance = feature_square_sums - (feature_sums * feature_sums / safe_counts)
            target_variance = target_square_sums - (target_sums * target_sums / safe_counts)
            denominator = np.sqrt(np.maximum(feature_variance * target_variance, 0.0))
            chunk_correlations = np.full(pair_counts.shape, np.nan, dtype=np.float32)
            valid = (pair_counts >= MIN_PROFILE_SAMPLES) & (denominator > 1e-12)
            np.divide(
                numerator,
                denominator,
                out=chunk_correlations,
                where=valid,
            )
            correlation_chunks.append(np.clip(chunk_correlations, -1.0, 1.0))
            count_chunks.append(pair_counts.astype(np.int32))

        return (
            pd.DataFrame(
                np.vstack(correlation_chunks),
                index=ranked_matrix.columns,
                columns=targets,
            ),
            pd.DataFrame(
                np.vstack(count_chunks),
                index=ranked_matrix.columns,
                columns=targets,
            ),
        )

    def _pathway_enrichment_payload(
        self,
        *,
        resolved: list[str],
        cluster_members: dict[int, list[str]],
        measured_universe: set[str],
        limit: int,
    ) -> dict[str, Any]:
        catalog = data_loader.get_catalog()
        metadata = {
            str(row["pathway_name"]): row
            for row in catalog.pathway_catalog.to_dict(orient="records")
        }
        analyses = [
            {
                "scope": "all_inputs",
                "cluster_id": None,
                "input_genes": resolved,
            },
            *[
                {
                    "scope": "cluster",
                    "cluster_id": cluster_id,
                    "input_genes": members,
                }
                for cluster_id, members in cluster_members.items()
                if len(cluster_members) > 1
            ],
        ]
        results = []
        for analysis in analyses:
            query = set(analysis["input_genes"]) & measured_universe
            tested_rows = []
            for pathway_name, pathway_genes in catalog.pathway_gene_map.items():
                members = set(pathway_genes) & measured_universe
                overlap = sorted(query & members)
                if len(members) < 2:
                    continue
                p_value = float(
                    hypergeom.sf(
                        len(overlap) - 1,
                        len(measured_universe),
                        len(members),
                        len(query),
                    )
                )
                pathway_meta = metadata.get(pathway_name, {})
                tested_rows.append(
                    {
                        "pathway_name": pathway_name,
                        "pathway_id": self._text(pathway_meta.get("pathway_id")),
                        "source": self._text(pathway_meta.get("source")),
                        "overlap_genes": overlap,
                        "overlap_count": len(overlap),
                        "query_gene_count": len(query),
                        "background_pathway_gene_count": len(members),
                        "p_value": p_value,
                    }
                )
            fdr_values = self._benjamini_hochberg([row["p_value"] for row in tested_rows])
            for row, fdr in zip(tested_rows, fdr_values, strict=True):
                row["fdr"] = self._number(fdr)
                row["significant"] = bool(fdr <= 0.05)
            rows = [row for row in tested_rows if row["overlap_count"] >= 2]
            rows.sort(key=lambda row: (float(row["fdr"]), float(row["p_value"]), -row["overlap_count"]))
            results.append(
                {
                    **analysis,
                    "tested_pathway_count": len(tested_rows),
                    "results": rows[:limit],
                }
            )
        return {
            "method": "one-sided hypergeometric over-representation with Benjamini-Hochberg FDR",
            "background_feature_count": len(measured_universe),
            "minimum_overlap": 2,
            "analyses": results,
        }

    def _shared_drug_sensitivity_payload(
        self,
        *,
        resolved: list[str],
        target_modality: str,
        ccle_subtype: str,
        minimum: int,
        limit: int,
    ) -> dict[str, Any]:
        if target_modality == "protein_expression":
            return {
                "available": False,
                "unavailable_reason": (
                    "CCLE protein abundance is not loaded; gene-expression/AUC associations are not "
                    "substituted for a protein-profile query."
                ),
                "minimum_gene_count": minimum,
                "results": [],
                "warnings": [],
            }
        try:
            context = analysis_service._build_cellline_context(
                subtype=ccle_subtype,
                apply_subtype_filter=ccle_subtype != "All",
            )
        except ValueError as exc:
            return {
                "available": False,
                "unavailable_reason": str(exc),
                "minimum_gene_count": minimum,
                "results": [],
                "warnings": [],
            }
        expression = context["expression"]
        lookup = {str(column).upper(): str(column) for column in expression.columns}
        ccle_resolved = [lookup[gene] for gene in resolved if gene in lookup]
        drug_rows: dict[str, list[dict[str, Any]]] = defaultdict(list)
        for gene in ccle_resolved:
            frame = analysis_service._correlate_matrix(
                matrix=context["drug_sensitivity"],
                target=expression[gene],
                method="spearman",
                entity_type="drug",
            )
            for row in frame.to_dict(orient="records"):
                if float(row["r"]) <= SHARED_SENSITIVITY_R:
                    drug_rows[str(row["name"])].append(
                        {
                            "gene": gene,
                            "rho": self._number(row.get("r")),
                            "fdr": self._number(row.get("fdr")),
                            "p_value": self._number(row.get("p_value")),
                            "n": int(row.get("n", 0)),
                        }
                    )
        catalog = data_loader.get_catalog()
        results = []
        for drug, associations in drug_rows.items():
            distinct = {row["gene"] for row in associations}
            if len(distinct) < minimum:
                continue
            correlations = [float(row["rho"]) for row in associations]
            results.append(
                {
                    "drug_name": drug,
                    "sensitive_gene_count": len(distinct),
                    "matched_genes": sorted(distinct),
                    "median_rho": self._number(float(np.median(correlations))),
                    "strongest_rho": self._number(float(np.min(correlations))),
                    "fdr_supported_gene_count": sum(
                        row["fdr"] is not None and float(row["fdr"]) <= 0.10
                        for row in associations
                    ),
                    "breast_cancer_drug": drug.upper() in catalog.breast_cancer_drug_markers,
                    "associations": sorted(associations, key=lambda row: float(row["rho"])),
                }
            )
        results.sort(
            key=lambda row: (
                row["sensitive_gene_count"],
                row["fdr_supported_gene_count"],
                -float(row["median_rho"]),
            ),
            reverse=True,
        )
        return {
            "available": True,
            "ccle_subtype": ccle_subtype,
            "cell_line_count": int(context["metadata"].shape[0]),
            "resolved_items": ccle_resolved,
            "missing_items": [gene for gene in resolved if gene not in lookup],
            "method": "per-gene Spearman expression-versus-AUC association",
            "sensitivity_threshold": SHARED_SENSITIVITY_R,
            "minimum_gene_count": minimum,
            "results": results[:limit],
            "warnings": context["warnings"],
        }

    def _multi_target_drug_payload(
        self,
        *,
        resolved: list[str],
        minimum: int,
        limit: int,
    ) -> dict[str, Any]:
        catalog = data_loader.get_catalog()
        by_drug: dict[str, dict[str, Any]] = {}
        for gene in resolved:
            for record in catalog.gene_to_drugs.get(gene, []):
                drug = str(record.get("drug_name", "")).strip()
                if not drug:
                    continue
                key = drug.upper()
                entry = by_drug.setdefault(
                    key,
                    {
                        "drug_name": drug,
                        "matched_genes": set(),
                        "interaction_types": set(),
                        "sources": set(),
                        "phases": set(),
                        "approved": False,
                        "anti_neoplastic": False,
                        "immunotherapy": False,
                    },
                )
                entry["matched_genes"].add(gene)
                interaction_type = str(record.get("interaction_type", "")).strip()
                if interaction_type and interaction_type.upper() not in {"NULL", "NAN"}:
                    entry["interaction_types"].add(interaction_type)
                source = str(record.get("source", "DGIdb")).strip()
                if source and source.upper() not in {"NULL", "NAN"}:
                    entry["sources"].add(source)
                phase = str(record.get("phase", "")).strip()
                if phase and phase.upper() not in {"NULL", "NAN"}:
                    entry["phases"].add(phase)
                entry["approved"] = entry["approved"] or self._truthy(record.get("approved"))
                entry["anti_neoplastic"] = entry["anti_neoplastic"] or self._truthy(
                    record.get("anti_neoplastic")
                )
                entry["immunotherapy"] = entry["immunotherapy"] or self._truthy(
                    record.get("immunotherapy")
                )
        results = []
        for key, entry in by_drug.items():
            if len(entry["matched_genes"]) < minimum:
                continue
            results.append(
                {
                    "drug_name": entry["drug_name"],
                    "target_gene_count": len(entry["matched_genes"]),
                    "matched_genes": sorted(entry["matched_genes"]),
                    "interaction_types": sorted(entry["interaction_types"]),
                    "sources": sorted(entry["sources"]),
                    "phases": sorted(entry["phases"]),
                    "approved": bool(entry["approved"]),
                    "anti_neoplastic": bool(entry["anti_neoplastic"]),
                    "immunotherapy": bool(entry["immunotherapy"]),
                    "breast_cancer_drug": key in catalog.breast_cancer_drug_markers,
                }
            )
        results.sort(
            key=lambda row: (
                row["target_gene_count"],
                row["approved"] and row["anti_neoplastic"],
                row["breast_cancer_drug"],
            ),
            reverse=True,
        )
        return {
            "source": "DGIdb-derived interactions plus PRISM annotated targets",
            "minimum_target_gene_count": minimum,
            "results": results[:limit],
        }

    def _profile_distances_to_vector(
        self,
        profiles: pd.DataFrame,
        prototype: pd.Series,
    ) -> list[float]:
        values = []
        for column in profiles.columns:
            correlation = self._series_correlation(profiles[column], prototype)
            correlation = correlation if correlation is not None else 0.0
            values.append(float(np.sqrt(max(0.0, 2.0 * (1.0 - correlation)))))
        return values

    def _column_correlations(
        self,
        frame: pd.DataFrame,
        target: pd.Series,
    ) -> tuple[pd.Series, pd.Series]:
        aligned = frame.index.intersection(target.index)
        x = frame.loc[aligned].to_numpy(dtype=np.float32, copy=False)
        y = pd.to_numeric(target.loc[aligned], errors="coerce").to_numpy(dtype=np.float32)
        mask = np.isfinite(x) & np.isfinite(y)[:, None]
        counts = mask.sum(axis=0).astype(np.int32)
        x_zero = np.where(mask, x, 0.0)
        y_zero = np.where(mask, y[:, None], 0.0)
        x_mean = x_zero.sum(axis=0) / np.maximum(counts, 1)
        y_mean = y_zero.sum(axis=0) / np.maximum(counts, 1)
        x_centered = x_zero - x_mean * mask
        y_centered = y_zero - y_mean * mask
        numerator = (x_centered * y_centered).sum(axis=0)
        denominator = np.sqrt((x_centered**2).sum(axis=0) * (y_centered**2).sum(axis=0))
        correlations = np.full(frame.shape[1], np.nan, dtype=float)
        valid = (counts >= MIN_PROFILE_SAMPLES) & (denominator > 1e-12)
        np.divide(numerator, denominator, out=correlations, where=valid)
        return (
            pd.Series(correlations, index=frame.columns),
            pd.Series(counts, index=frame.columns),
        )

    def _standardize_columns(self, frame: pd.DataFrame) -> pd.DataFrame:
        means = frame.mean(axis=0, skipna=True)
        standard_deviations = frame.std(axis=0, skipna=True, ddof=1).replace(0, np.nan)
        return (frame - means) / standard_deviations

    def _standardize_series(self, series: pd.Series) -> pd.Series:
        numeric = pd.to_numeric(series, errors="coerce")
        standard_deviation = numeric.std(skipna=True, ddof=1)
        if not np.isfinite(standard_deviation) or standard_deviation <= 0:
            return numeric * np.nan
        return (numeric - numeric.mean(skipna=True)) / standard_deviation

    def _series_correlation(self, left: pd.Series, right: pd.Series) -> float | None:
        paired = pd.concat(
            [pd.to_numeric(left, errors="coerce"), pd.to_numeric(right, errors="coerce")],
            axis=1,
        ).dropna()
        if paired.shape[0] < MIN_PROFILE_SAMPLES:
            return None
        value = paired.iloc[:, 0].corr(paired.iloc[:, 1], method="pearson")
        return float(value) if pd.notna(value) else None

    def _benjamini_hochberg(self, p_values: list[float]) -> list[float]:
        if not p_values:
            return []
        values = np.asarray(p_values, dtype=float)
        order = np.argsort(values)
        ranked = values[order]
        adjusted = ranked * len(values) / np.arange(1, len(values) + 1)
        adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
        result = np.empty_like(adjusted)
        result[order] = np.clip(adjusted, 0.0, 1.0)
        return result.tolist()

    def _unique_symbols(self, items: list[str]) -> list[str]:
        return list(
            dict.fromkeys(
                str(item).strip().upper() for item in items if str(item).strip()
            )
        )

    def _truthy(self, value: Any) -> bool:
        return str(value).strip().lower() in {"true", "1", "yes", "y"}

    def _number(self, value: Any) -> float | None:
        try:
            numeric = float(value)
        except (TypeError, ValueError):
            return None
        return numeric if np.isfinite(numeric) else None

    def _text(self, value: Any) -> str | None:
        if value is None or (isinstance(value, float) and np.isnan(value)):
            return None
        text = str(value).strip()
        return text or None


gene_set_analysis_service = GeneSetAnalysisService()
