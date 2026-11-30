from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import duckdb
import pandas as pd

from app.core.config import settings
from app.services.data_loader import CANONICAL_SUBTYPES, data_loader


PATIENT_DATASETS = {"TCGA", "METABRIC", "TCGA+METABRIC"}
TARGET_MODALITIES = {"gene_expression", "protein_expression"}


def _clean_gene(value: str) -> str:
    return value.strip().upper()


def _records(frame: pd.DataFrame) -> list[dict[str, Any]]:
    if frame.empty:
        return []
    clean = frame.where(pd.notna(frame), None)
    return clean.to_dict(orient="records")


def _coerce_patient_dataset(value: str) -> str:
    dataset = value.strip().upper()
    if dataset in {"POOLED", "TCGA+METABRIC", "TCGA_METABRIC"}:
        return "TCGA+METABRIC"
    if dataset in {"TCGA", "METABRIC"}:
        return dataset
    return "TCGA+METABRIC"


def _coerce_subtype(value: str) -> str:
    if value == "TNBC":
        return "Basal-like"
    allowed = {"All", *CANONICAL_SUBTYPES}
    return value if value in allowed else "All"


def _coerce_target_modality(value: str) -> str:
    normalized = value.strip().lower()
    return normalized if normalized in TARGET_MODALITIES else "gene_expression"


def _truthy(value: Any) -> bool:
    return str(value).strip().upper() in {"TRUE", "T", "1", "YES", "Y"}


def _normalize_drug_name(value: Any) -> str:
    return "".join(character for character in str(value).upper() if character.isalnum())


def _matches_breast_cancer_drug(drug_name: Any, markers: set[str]) -> bool:
    normalized = _normalize_drug_name(drug_name)
    if len(normalized) < 4:
        return False
    return any(marker in normalized or normalized in marker for marker in markers)


def _rna_node_type(gene: str, category: Any) -> str:
    normalized_category = str(category or "").strip().upper()
    normalized_gene = str(gene or "").strip().upper()
    if "MIRNA" in normalized_category or "MIR-" in normalized_gene or "LET-7" in normalized_gene:
        return "mirna"
    if "LNCRNA" in normalized_category or "LONG NON" in normalized_category:
        return "lncrna"
    if normalized_category == "MRNA" or "MESSENGER" in normalized_category:
        return "mrna"
    return "other-rna"


def _source_terms(value: Any) -> list[str]:
    if value is None or pd.isna(value):
        return []
    return [term.strip() for term in str(value).replace("|", ";").split(";") if term.strip()]


def _optional_number(value: Any) -> float | None:
    if value is None or pd.isna(value):
        return None
    return float(value)


class RelationshipService:
    def __init__(self, db_path: Path | None = None) -> None:
        self.db_path = db_path or settings.processed_dir / "relationships.duckdb"

    def lookup_gene(
        self,
        *,
        gene: str,
        dataset: str = "TCGA+METABRIC",
        subtype: str = "All",
        ccle_subtype: str = "All",
        target_modality: str = "gene_expression",
        limit: int = 20,
        evidence_only: bool = False,
    ) -> dict[str, Any]:
        if not self.db_path.exists():
            raise RuntimeError(f"Relationship database is not available at {self.db_path}")

        query_gene = _clean_gene(gene)
        if not query_gene:
            raise ValueError("Gene symbol is required")

        patient_dataset = _coerce_patient_dataset(dataset)
        patient_subtype = _coerce_subtype(subtype)
        ccle_context = _coerce_subtype(ccle_subtype)
        modality = _coerce_target_modality(target_modality)
        row_limit = max(1, min(int(limit), 100))

        with duckdb.connect(str(self.db_path), read_only=True) as connection:
            pathways = self._pathways(
                connection,
                gene=query_gene,
                dataset=patient_dataset,
                subtype=patient_subtype,
                target_modality=modality,
                limit=row_limit,
            )
            string_neighbors = self._string_neighbors(
                connection,
                gene=query_gene,
                dataset=patient_dataset,
                subtype=patient_subtype,
                limit=row_limit,
            )
            regulators = self._knocktf_regulators(
                connection,
                gene=query_gene,
                dataset=patient_dataset,
                subtype=patient_subtype,
                limit=row_limit,
            )
            targets = self._knocktf_targets(
                connection,
                gene=query_gene,
                dataset=patient_dataset,
                subtype=patient_subtype,
                limit=row_limit,
            )
            chip_atlas_regulators = self._chip_atlas_regulators(
                connection,
                gene=query_gene,
                dataset=patient_dataset,
                subtype=patient_subtype,
                limit=row_limit,
            )
            chip_atlas_targets = self._chip_atlas_targets(
                connection,
                gene=query_gene,
                dataset=patient_dataset,
                subtype=patient_subtype,
                limit=row_limit,
            )
            cytosig_cytokine_response = self._cytosig_cytokine_response(
                connection,
                gene=query_gene,
                limit=row_limit,
            )
            protein_products = self._protein_products(
                connection,
                gene=query_gene,
                limit=row_limit,
            )
            rna_rna_interactions = self._rna_rna_interactions(
                connection,
                gene=query_gene,
                dataset=patient_dataset,
                subtype=patient_subtype,
                limit=row_limit,
            )
            rna_protein_interactions = self._rna_protein_interactions(
                connection,
                gene=query_gene,
                dataset=patient_dataset,
                subtype=patient_subtype,
                limit=row_limit,
            )
            protein_protein_interactions = self._protein_protein_interactions(
                connection,
                gene=query_gene,
                subtype=patient_subtype,
                limit=row_limit,
            )
            protein_rna_interactions = self._protein_rna_interactions(
                connection,
                gene=query_gene,
                subtype=patient_subtype,
                limit=row_limit,
            )
            dgidb_interactions = self._dgidb_interactions(
                gene=query_gene,
                limit=row_limit,
            ) if not evidence_only else None
            ccle_drugs = (
                self._ccle_drugs(
                    connection,
                    gene=query_gene,
                    subtype=ccle_context,
                    limit=row_limit,
                )
                if not evidence_only
                else None
            )
            depmap_dependency = (
                self._depmap_dependency(
                    connection,
                    gene=query_gene,
                    subtype=ccle_context,
                    limit=row_limit,
                )
                if not evidence_only
                else None
            )

        warnings: list[str] = []
        if not evidence_only and ccle_context in {"HER2", "LumA", "LumB"}:
            warnings.append(
                f"CCLE {ccle_context} relationship rows have limited cell-line support; inspect n and support_tier before interpretation."
            )
        if not evidence_only and ccle_context == "Unassigned/Unknown":
            warnings.append("CCLE Unassigned/Unknown has too few retained cell lines for stable drug associations.")
        if modality == "protein_expression" and patient_dataset != "TCGA":
            warnings.append(
                "Protein-derived pathway membership scores are currently TCGA-only; pathway_membership rows use the TCGA protein pathway context."
            )
        unmeasured_protein_rna_count = sum(
            row.get("rna_gene_valid_value_count") is None
            for row in protein_rna_interactions
        )
        if unmeasured_protein_rna_count:
            warnings.append(
                f"{unmeasured_protein_rna_count} returned Protein-RNA row(s) are source-level interactions whose RNA is not measured in the selected patient gene-expression context; inspect RNA type, evidence detail, and RNA n before interpretation."
            )

        result = {
            "pathway_membership": pathways,
            "string_neighbors": string_neighbors,
            "knocktf_regulators": regulators,
            "knocktf_targets": targets,
            "chip_atlas_regulators": chip_atlas_regulators,
            "chip_atlas_targets": chip_atlas_targets,
            "cytosig_cytokine_response": cytosig_cytokine_response,
            "protein_products": protein_products,
            "rna_rna_interactions": rna_rna_interactions,
            "rna_protein_interactions": rna_protein_interactions,
            "protein_protein_interactions": protein_protein_interactions,
            "protein_rna_interactions": protein_rna_interactions,
        }
        if not evidence_only:
            result.update({
                "ccle_drugs": ccle_drugs,
                "depmap_dependency": depmap_dependency,
                "dgidb_interactions": dgidb_interactions,
                "therapeutic_strategy": self._therapeutic_strategy_summary(
                    dgidb_interactions=dgidb_interactions,
                    ccle_drugs=ccle_drugs,
                    depmap_dependency=depmap_dependency,
                ),
            })

        return {
            "query_gene": query_gene,
            "dataset": patient_dataset,
            "subtype": patient_subtype,
            "ccle_subtype": ccle_context,
            "target_modality": modality,
            "result": result,
            "warnings": warnings,
        }

    def input_target_subnetwork(
        self,
        *,
        targets: list[str],
        target_modality: str = "gene_expression",
    ) -> dict[str, Any]:
        """Return only source-backed interactions whose two endpoints are input targets."""
        if not self.db_path.exists():
            raise RuntimeError(f"Relationship database is not available at {self.db_path}")

        normalized_targets = list(
            dict.fromkeys(_clean_gene(target) for target in targets if _clean_gene(target))
        )
        target_set = set(normalized_targets)
        if len(normalized_targets) < 2:
            return self.empty_input_target_subnetwork(normalized_targets, target_modality)

        with duckdb.connect(str(self.db_path), read_only=True) as connection:
            rna_rna = connection.execute(
                """
                select
                    rna_a,
                    rna_b,
                    category_a,
                    category_b,
                    evidence_count,
                    max_score,
                    evidence_sources,
                    evidence_summary
                from rna_rna_interactions
                where rna_a in (select unnest(?))
                  and rna_b in (select unnest(?))
                  and rna_a <> rna_b
                """,
                [normalized_targets, normalized_targets],
            ).fetchdf()
            rna_protein = connection.execute(
                """
                select
                    rna_symbol,
                    protein_gene,
                    rna_category,
                    protein_category,
                    evidence_count,
                    max_score,
                    evidence_sources,
                    evidence_summary
                from rna_protein_interactions
                where rna_symbol in (select unnest(?))
                  and protein_gene in (select unnest(?))
                  and rna_symbol <> protein_gene
                """,
                [normalized_targets, normalized_targets],
            ).fetchdf()
            string_ppi = connection.execute(
                """
                select
                    gene_a,
                    gene_b,
                    combined_score,
                    protein_pair_count,
                    evidence_source,
                    source_version,
                    has_physical_support
                from string_gene_interactions
                where gene_a in (select unnest(?))
                  and gene_b in (select unnest(?))
                  and gene_a <> gene_b
                """,
                [normalized_targets, normalized_targets],
            ).fetchdf()
            intact_ppi = connection.execute(
                """
                select
                    protein_a_gene,
                    protein_b_gene,
                    evidence_count,
                    max_score,
                    detection_method,
                    interaction_type,
                    publication_identifier,
                    evidence_source
                from intact_protein_interactions
                where protein_a_gene in (select unnest(?))
                  and protein_b_gene in (select unnest(?))
                  and protein_a_gene <> protein_b_gene
                """,
                [normalized_targets, normalized_targets],
            ).fetchdf()

        merged: dict[tuple[str, str], dict[str, Any]] = {}
        node_type_candidates: dict[str, list[str]] = {
            target: [] for target in normalized_targets
        }

        def add_evidence(
            left: Any,
            right: Any,
            *,
            interaction_type: str,
            sources: list[str],
            evidence_count: Any,
            score: Any,
            detail: Any,
            left_node_type: str,
            right_node_type: str,
        ) -> None:
            left_id = _clean_gene(str(left))
            right_id = _clean_gene(str(right))
            if left_id not in target_set or right_id not in target_set or left_id == right_id:
                return
            if left_id <= right_id:
                source_id, target_id = left_id, right_id
                source_node_type, target_node_type = left_node_type, right_node_type
            else:
                source_id, target_id = right_id, left_id
                source_node_type, target_node_type = right_node_type, left_node_type
            node_type_candidates[source_id].append(source_node_type)
            node_type_candidates[target_id].append(target_node_type)
            pair = (source_id, target_id)
            entry = merged.setdefault(
                pair,
                {
                    "source": source_id,
                    "target": target_id,
                    "interaction_types": set(),
                    "evidence_sources": set(),
                    "evidence_count": 0,
                    "evidence": [],
                },
            )
            count = int(evidence_count) if evidence_count is not None and not pd.isna(evidence_count) else 1
            numeric_score = _optional_number(score)
            clean_detail = None if detail is None or pd.isna(detail) else str(detail).strip() or None
            clean_sources = sources or ["Unspecified source"]
            evidence_record = {
                "interaction_type": interaction_type,
                "sources": clean_sources,
                "evidence_count": count,
                "score": numeric_score,
                "detail": clean_detail,
            }
            evidence_signature = json.dumps(evidence_record, sort_keys=True)
            if evidence_signature in {item["signature"] for item in entry["evidence"]}:
                return
            entry["interaction_types"].add(interaction_type)
            entry["evidence_sources"].update(clean_sources)
            entry["evidence_count"] += count
            entry["evidence"].append(
                {"signature": evidence_signature, "record": evidence_record}
            )

        for row in rna_rna.to_dict(orient="records"):
            add_evidence(
                row["rna_a"],
                row["rna_b"],
                interaction_type="RNA-RNA",
                sources=_source_terms(row.get("evidence_sources")),
                evidence_count=row.get("evidence_count"),
                score=row.get("max_score"),
                detail=row.get("evidence_summary"),
                left_node_type=_rna_node_type(row["rna_a"], row.get("category_a")),
                right_node_type=_rna_node_type(row["rna_b"], row.get("category_b")),
            )
        for row in rna_protein.to_dict(orient="records"):
            add_evidence(
                row["rna_symbol"],
                row["protein_gene"],
                interaction_type="RNA-Protein",
                sources=_source_terms(row.get("evidence_sources")),
                evidence_count=row.get("evidence_count"),
                score=row.get("max_score"),
                detail=row.get("evidence_summary"),
                left_node_type=_rna_node_type(
                    row["rna_symbol"], row.get("rna_category")
                ),
                right_node_type="protein",
            )
        for row in string_ppi.to_dict(orient="records"):
            detail = "physical support" if row.get("has_physical_support") else "functional association"
            if row.get("source_version"):
                detail += f"; {row['source_version']}"
            add_evidence(
                row["gene_a"],
                row["gene_b"],
                interaction_type="Protein-Protein",
                sources=_source_terms(row.get("evidence_source")),
                evidence_count=row.get("protein_pair_count"),
                score=row.get("combined_score"),
                detail=detail,
                left_node_type="protein",
                right_node_type="protein",
            )
        for row in intact_ppi.to_dict(orient="records"):
            detail_parts = [
                row.get("detection_method"),
                row.get("interaction_type"),
                row.get("publication_identifier"),
            ]
            add_evidence(
                row["protein_a_gene"],
                row["protein_b_gene"],
                interaction_type="Protein-Protein",
                sources=_source_terms(row.get("evidence_source")),
                evidence_count=row.get("evidence_count"),
                score=row.get("max_score"),
                detail="; ".join(str(value) for value in detail_parts if value and not pd.isna(value)),
                left_node_type="protein",
                right_node_type="protein",
            )

        type_order = {"RNA-RNA": 0, "RNA-Protein": 1, "Protein-Protein": 2}
        edges: list[dict[str, Any]] = []
        for pair in sorted(merged):
            entry = merged[pair]
            edges.append(
                {
                    "source": entry["source"],
                    "target": entry["target"],
                    "interaction_types": sorted(
                        entry["interaction_types"],
                        key=lambda value: type_order.get(value, 99),
                    ),
                    "evidence_sources": sorted(entry["evidence_sources"]),
                    "evidence_count": int(entry["evidence_count"]),
                    "evidence": [item["record"] for item in entry["evidence"]],
                }
            )

        default_type = "protein" if target_modality == "protein_expression" else "mrna"
        node_priority = {"protein": 0, "mirna": 1, "lncrna": 2, "other-rna": 3, "mrna": 4}
        degree = {target: 0 for target in normalized_targets}
        for edge in edges:
            degree[edge["source"]] += 1
            degree[edge["target"]] += 1
        nodes = []
        for target in normalized_targets:
            candidates = node_type_candidates[target]
            if candidates:
                counts = {candidate: candidates.count(candidate) for candidate in set(candidates)}
                node_type = sorted(
                    counts,
                    key=lambda candidate: (-counts[candidate], node_priority.get(candidate, 99)),
                )[0]
            else:
                node_type = default_type
            nodes.append(
                {
                    "id": target,
                    "node_type": node_type,
                    "degree": degree[target],
                    "isolated": degree[target] == 0,
                }
            )

        return {
            "nodes": nodes,
            "edges": edges,
            "edge_count": len(edges),
            "isolated_targets": [node["id"] for node in nodes if node["isolated"]],
            "interaction_types": sorted(
                {kind for edge in edges for kind in edge["interaction_types"]},
                key=lambda value: type_order.get(value, 99),
            ),
            "evidence_sources": sorted(
                {source for edge in edges for source in edge["evidence_sources"]}
            ),
            "scope": "Source-level interactions with both endpoints in the resolved input-target set; no neighbor expansion.",
        }

    def empty_input_target_subnetwork(
        self,
        targets: list[str],
        target_modality: str,
    ) -> dict[str, Any]:
        node_type = "protein" if target_modality == "protein_expression" else "mrna"
        return {
            "nodes": [
                {"id": target, "node_type": node_type, "degree": 0, "isolated": True}
                for target in targets
            ],
            "edges": [],
            "edge_count": 0,
            "isolated_targets": targets,
            "interaction_types": [],
            "evidence_sources": [],
            "scope": "Source-level interactions with both endpoints in the resolved input-target set; no neighbor expansion.",
        }

    def _cytosig_cytokine_response(
        self,
        connection: duckdb.DuckDBPyConnection,
        *,
        gene: str,
        limit: int,
    ) -> dict[str, Any]:
        summary_row = connection.execute(
            """
            select
                count(*)::integer as matched_cytokine_count,
                count(*) filter (where direction = 'upregulated')::integer as upregulated_count,
                count(*) filter (where direction = 'downregulated')::integer as downregulated_count
            from cytosig_cytokine_response
            where target_gene = ?
            """,
            [gene],
        ).fetchone()
        summary = {
            "target_gene": gene,
            "matched_cytokine_count": int(summary_row[0] or 0),
            "upregulated_count": int(summary_row[1] or 0),
            "downregulated_count": int(summary_row[2] or 0),
            "evidence_class": "consensus_perturbation_signature",
            "context_scope": "generic_human",
            "source_database": "CytoSig",
            "source_via": "OmniPath/pypath annotation resource",
            "license_name": "CytoSig License / GPLv3 upstream",
            "interpretation": (
                "Positive and negative scores indicate the direction of the composite cytokine-response signature. "
                "They are not p-values, dose-response estimates, or breast-cancer-subtype-specific observations."
            ),
        }

        def response_rows(direction: str) -> list[dict[str, Any]]:
            frame = connection.execute(
                """
                select
                    cytokine,
                    signature_score,
                    direction,
                    absolute_score,
                    evidence_class,
                    context_scope,
                    source_database,
                    source_via,
                    source_version,
                    source_url,
                    license_name
                from cytosig_cytokine_response
                where target_gene = ?
                  and direction = ?
                order by absolute_score desc, cytokine asc
                limit ?
                """,
                [gene, direction, limit],
            ).fetchdf()
            return _records(frame)

        return {
            "summary": summary,
            "upregulated": response_rows("upregulated"),
            "downregulated": response_rows("downregulated"),
        }

    def _dgidb_interactions(
        self,
        *,
        gene: str,
        limit: int,
    ) -> dict[str, Any]:
        records = data_loader.get_catalog().gene_to_drugs.get(gene, [])
        normalized = []
        seen: set[tuple[str, str, str, str, str]] = set()
        for record in records:
            key = (
                str(record.get("drug_name", "")).strip(),
                str(record.get("interaction_type", "")).strip(),
                str(record.get("approved", "")).strip(),
                str(record.get("anti_neoplastic", "")).strip(),
                str(record.get("immunotherapy", "")).strip(),
            )
            if not key[0] or key in seen:
                continue
            seen.add(key)
            normalized.append(
                {
                    "drug_name": key[0],
                    "interaction_type": key[1],
                    "approved": key[2],
                    "anti_neoplastic": key[3],
                    "immunotherapy": key[4],
                    "evidence_source": "DGIdb",
                }
            )
        normalized = sorted(
            normalized,
            key=lambda row: (
                not _truthy(row["approved"]),
                not _truthy(row["anti_neoplastic"]),
                row["drug_name"],
            ),
        )
        approved_antineoplastic = [
            row["drug_name"]
            for row in normalized
            if _truthy(row["approved"]) and _truthy(row["anti_neoplastic"])
        ]
        return {
            "summary": {
                "has_interaction": bool(normalized),
                "matched_drug_count": len({row["drug_name"] for row in normalized}),
                "approved_antineoplastic_drug_count": len(set(approved_antineoplastic)),
                "approved_antineoplastic_drugs": sorted(set(approved_antineoplastic))[:limit],
            },
            "drugs": normalized[:limit],
        }

    def _therapeutic_strategy_summary(
        self,
        *,
        dgidb_interactions: dict[str, Any],
        ccle_drugs: dict[str, list[dict[str, Any]]],
        depmap_dependency: dict[str, list[dict[str, Any]]],
    ) -> dict[str, Any]:
        dependency_summary = depmap_dependency.get("summary", [])
        all_dependency = next(
            (row for row in dependency_summary if row.get("subtype") == "All"),
            dependency_summary[0] if dependency_summary else {},
        )
        return {
            "direct_drug_interactions": dgidb_interactions.get("summary", {}),
            "drug_sensitivity": {
                "sensitivity_hit_count": len(ccle_drugs.get("sensitivity", [])),
                "resistance_hit_count": len(ccle_drugs.get("resistance", [])),
                "sensitivity_direction": "negative expression-AUC correlation",
                "resistance_direction": "positive expression-AUC correlation",
                "evidence_source": "CCLE drug sensitivity",
            },
            "dependency": {
                "available": bool(dependency_summary),
                "cell_line_count": all_dependency.get("cell_line_count"),
                "dependent_cell_line_count": all_dependency.get("dependent_cell_line_count"),
                "strong_dependency_count": all_dependency.get("strong_dependency_count"),
                "dependency_fraction": all_dependency.get("dependency_fraction"),
                "score_interpretation": "Lower and more negative Chronos scores indicate stronger dependency after CRISPR knockout.",
                "evidence_source": "DepMap CRISPR Chronos",
            },
            "interpretation": (
                "Therapeutic strategy fields combine annotation, in vitro drug-response association, "
                "and dependency evidence; they are not treatment recommendations."
            ),
        }

    def _pathways(
        self,
        connection: duckdb.DuckDBPyConnection,
        *,
        gene: str,
        dataset: str,
        subtype: str,
        target_modality: str,
        limit: int,
    ) -> list[dict[str, Any]]:
        table_name = (
            "gene_protein_pathway_membership_by_subtype"
            if target_modality == "protein_expression"
            else "gene_pathway_membership_by_subtype"
        )
        query_dataset = "TCGA" if target_modality == "protein_expression" else dataset
        return _records(
            connection.execute(
                f"""
                select
                    pathway_name,
                    pathway_id,
                    source,
                    member_count,
                    mean_score,
                    median_score,
                    query_gene_valid_value_count,
                    pathway_valid_value_count,
                    evidence_source
                from {table_name}
                where query_gene = ?
                  and dataset = ?
                  and subtype = ?
                order by member_count asc, pathway_name asc
                limit ?
                """,
                [gene, query_dataset, subtype, limit],
            ).fetchdf()
        )

    def _string_neighbors(
        self,
        connection: duckdb.DuckDBPyConnection,
        *,
        gene: str,
        dataset: str,
        subtype: str,
        limit: int,
    ) -> list[dict[str, Any]]:
        return _records(
            connection.execute(
                """
                select
                    related_gene,
                    combined_score,
                    physical_combined_score,
                    protein_pair_count,
                    physical_protein_pair_count,
                    has_physical_support,
                    query_gene_valid_value_count,
                    related_gene_valid_value_count,
                    evidence_source,
                    source_version
                from string_gene_neighbors_by_subtype
                where query_gene = ?
                  and dataset = ?
                  and subtype = ?
                order by combined_score desc nulls last,
                         physical_combined_score desc nulls last,
                         related_gene asc
                limit ?
                """,
                [gene, dataset, subtype, limit],
            ).fetchdf()
        )

    def _knocktf_regulators(
        self,
        connection: duckdb.DuckDBPyConnection,
        *,
        gene: str,
        dataset: str,
        subtype: str,
        limit: int,
    ) -> list[dict[str, Any]]:
        return _records(
            connection.execute(
                """
                select
                    regulator_tf,
                    evidence_count,
                    experiment_count,
                    best_corrected_p,
                    best_p_value,
                    best_rank,
                    mean_log2fc,
                    max_abs_log2fc,
                    up_count,
                    down_count,
                    neutral_count,
                    target_gene_valid_value_count,
                    tf_valid_value_count,
                    evidence_source
                from knocktf_regulators_by_subtype
                where query_gene = ?
                  and dataset = ?
                  and subtype = ?
                order by best_corrected_p asc nulls last,
                         evidence_count desc,
                         regulator_tf asc
                limit ?
                """,
                [gene, dataset, subtype, limit],
            ).fetchdf()
        )

    def _knocktf_targets(
        self,
        connection: duckdb.DuckDBPyConnection,
        *,
        gene: str,
        dataset: str,
        subtype: str,
        limit: int,
    ) -> list[dict[str, Any]]:
        return _records(
            connection.execute(
                """
                select
                    regulated_gene,
                    evidence_count,
                    experiment_count,
                    best_corrected_p,
                    best_p_value,
                    best_rank,
                    mean_log2fc,
                    max_abs_log2fc,
                    up_count,
                    down_count,
                    neutral_count,
                    tf_valid_value_count,
                    target_gene_valid_value_count,
                    evidence_source
                from knocktf_targets_by_subtype
                where query_gene = ?
                  and dataset = ?
                  and subtype = ?
                order by best_corrected_p asc nulls last,
                         evidence_count desc,
                         regulated_gene asc
                limit ?
                """,
                [gene, dataset, subtype, limit],
            ).fetchdf()
        )

    def _chip_atlas_regulators(
        self,
        connection: duckdb.DuckDBPyConnection,
        *,
        gene: str,
        dataset: str,
        subtype: str,
        limit: int,
    ) -> list[dict[str, Any]]:
        return _records(
            connection.execute(
                """
                select
                    regulator_tf,
                    genome_build,
                    tss_window_kb,
                    source_average_score,
                    mean_positive_binding_score,
                    max_binding_score,
                    supporting_experiment_count,
                    total_experiment_count,
                    evidence_type,
                    context_scope,
                    evidence_source,
                    source_url,
                    license_name,
                    download_date,
                    target_gene_valid_value_count,
                    tf_valid_value_count
                from chip_atlas_regulators_by_subtype
                where query_gene = ?
                  and dataset = ?
                  and subtype = ?
                order by supporting_experiment_count desc,
                         max_binding_score desc nulls last,
                         mean_positive_binding_score desc nulls last,
                         regulator_tf asc
                limit ?
                """,
                [gene, dataset, subtype, limit],
            ).fetchdf()
        )

    def _chip_atlas_targets(
        self,
        connection: duckdb.DuckDBPyConnection,
        *,
        gene: str,
        dataset: str,
        subtype: str,
        limit: int,
    ) -> list[dict[str, Any]]:
        return _records(
            connection.execute(
                """
                select
                    regulated_gene,
                    genome_build,
                    tss_window_kb,
                    source_average_score,
                    mean_positive_binding_score,
                    max_binding_score,
                    supporting_experiment_count,
                    total_experiment_count,
                    evidence_type,
                    context_scope,
                    evidence_source,
                    source_url,
                    license_name,
                    download_date,
                    tf_valid_value_count,
                    target_gene_valid_value_count
                from chip_atlas_targets_by_subtype
                where query_gene = ?
                  and dataset = ?
                  and subtype = ?
                order by supporting_experiment_count desc,
                         max_binding_score desc nulls last,
                         mean_positive_binding_score desc nulls last,
                         regulated_gene asc
                limit ?
                """,
                [gene, dataset, subtype, limit],
            ).fetchdf()
        )

    def _ccle_drugs(
        self,
        connection: duckdb.DuckDBPyConnection,
        *,
        gene: str,
        subtype: str,
        limit: int,
    ) -> dict[str, list[dict[str, Any]]]:
        base_sql = """
            select
                drug_name,
                r,
                p_value,
                fdr,
                fdr_within_drug,
                fdr_global,
                n,
                direction,
                activity_interpretation,
                support_tier,
                evidence_source
            from ccle_gene_drug_activity_by_gene
            where query_gene = ?
              and dataset = 'CCLE'
              and subtype = ?
              and direction = ?
            order by r {direction_order}, fdr asc nulls last, drug_name asc
            limit ?
        """
        sensitivity = _records(
            connection.execute(
                base_sql.format(direction_order="asc"),
                [gene, subtype, "negative", limit],
            ).fetchdf()
        )
        resistance = _records(
            connection.execute(
                base_sql.format(direction_order="desc"),
                [gene, subtype, "positive", limit],
            ).fetchdf()
        )
        markers = data_loader.get_catalog().breast_cancer_drug_markers
        for row in sensitivity + resistance:
            is_match = _matches_breast_cancer_drug(row.get("drug_name", ""), markers)
            row["breast_cancer_drug"] = is_match
            row["breast_cancer_drugs"] = [row["drug_name"]] if is_match else []
        return {
            "sensitivity": sensitivity,
            "resistance": resistance,
        }

    def _depmap_dependency(
        self,
        connection: duckdb.DuckDBPyConnection,
        *,
        gene: str,
        subtype: str,
        limit: int,
    ) -> dict[str, list[dict[str, Any]]]:
        summary = connection.execute(
            """
            select
                subtype,
                cell_line_count,
                valid_value_count,
                mean_chronos_score,
                median_chronos_score,
                min_chronos_score,
                max_chronos_score,
                dependent_cell_line_count,
                strong_dependency_count,
                dependency_fraction,
                evidence_source
            from depmap_gene_dependency_summary
            where query_gene = ?
              and (subtype = 'All' or ? = 'All' or subtype = ?)
            order by
                case when subtype = 'All' then 0 else 1 end,
                dependency_fraction desc nulls last,
                median_chronos_score asc nulls last,
                subtype asc
            """,
            [gene, subtype, subtype],
        ).fetchdf()
        cell_lines = connection.execute(
            """
            select
                cell_line_id,
                cell_line_display_name,
                subtype,
                raw_subtype,
                dependency_raw_subtype,
                chronos_score,
                dependency_tier,
                evidence_source
            from depmap_dependency_by_gene
            where query_gene = ?
              and (? = 'All' or subtype = ?)
            order by chronos_score asc nulls last,
                     cell_line_display_name asc
            limit ?
            """,
            [gene, subtype, subtype, limit],
        ).fetchdf()
        rank_distribution = self._depmap_dependency_rank_distribution(
            connection,
            gene=gene,
            subtype=subtype,
        )
        return {
            "summary": _records(summary),
            "cell_lines": _records(cell_lines),
            "rank_distribution": rank_distribution,
        }

    def _depmap_dependency_rank_distribution(
        self,
        connection: duckdb.DuckDBPyConnection,
        *,
        gene: str,
        subtype: str,
    ) -> dict[str, Any]:
        distribution = connection.execute(
            """
            with ranked as (
                select
                    query_gene,
                    median_chronos_score,
                    mean_chronos_score,
                    cell_line_count,
                    valid_value_count,
                    dependency_fraction,
                    row_number() over (
                        order by median_chronos_score desc nulls last, query_gene asc
                    )::integer as rank_positive_to_negative,
                    count(*) over ()::integer as total_gene_count
                from depmap_gene_dependency_summary
                where subtype = ?
                  and median_chronos_score is not null
            )
            select
                query_gene,
                median_chronos_score,
                mean_chronos_score,
                cell_line_count,
                valid_value_count,
                dependency_fraction,
                rank_positive_to_negative,
                total_gene_count,
                (total_gene_count - rank_positive_to_negative + 1)::integer as rank_negative_to_positive,
                case
                    when total_gene_count > 1
                    then ((total_gene_count - rank_positive_to_negative)::double / (total_gene_count - 1))
                    else 0.5
                end as position_from_negative,
                query_gene = ? as is_query
            from ranked
            order by median_chronos_score asc nulls last, query_gene asc
            """,
            [subtype, gene],
        ).fetchdf()
        records = _records(distribution)
        query_index = next(
            (index for index, row in enumerate(records) if row.get("is_query")),
            None,
        )
        query_row = records[query_index] if query_index is not None else None
        total_gene_count = int(records[0]["total_gene_count"]) if records else 0
        scores = [row["median_chronos_score"] for row in records]
        return {
            "subtype": subtype,
            "score_metric": "median_chronos_score",
            "score_interpretation": "Lower and more negative median Chronos scores indicate stronger subtype-level dependency.",
            "direction": "left_to_right_negative_to_positive",
            "total_gene_count": total_gene_count,
            "query_gene": gene,
            "query_index": query_index,
            "query": query_row,
            "scores": scores,
        }

    def _protein_products(
        self,
        connection: duckdb.DuckDBPyConnection,
        *,
        gene: str,
        limit: int,
    ) -> list[dict[str, Any]]:
        return _records(
            connection.execute(
                """
                select
                    gene_symbol,
                    protein_name,
                    source
                from protein_gene_map
                where gene_symbol = ?
                order by protein_name asc
                limit ?
                """,
                [gene, limit],
            ).fetchdf()
        )

    def _rna_rna_interactions(
        self,
        connection: duckdb.DuckDBPyConnection,
        *,
        gene: str,
        dataset: str,
        subtype: str,
        limit: int,
    ) -> list[dict[str, Any]]:
        return _records(
            connection.execute(
                """
                select
                    related_gene,
                    query_category,
                    related_category,
                    evidence_count,
                    source_count,
                    max_score,
                    mean_score,
                    evidence_sources,
                    evidence_summary,
                    query_gene_valid_value_count,
                    related_gene_valid_value_count
                from rna_rna_interactions_by_subtype
                where query_gene = ?
                  and dataset = ?
                  and subtype = ?
                order by
                    source_count desc,
                    evidence_count desc,
                    max_score desc nulls last,
                    related_gene asc
                limit ?
                """,
                [gene, dataset, subtype, limit],
            ).fetchdf()
        )

    def _rna_protein_interactions(
        self,
        connection: duckdb.DuckDBPyConnection,
        *,
        gene: str,
        dataset: str,
        subtype: str,
        limit: int,
    ) -> list[dict[str, Any]]:
        return _records(
            connection.execute(
                """
                select
                    protein_gene,
                    rna_category,
                    protein_category,
                    evidence_count,
                    source_count,
                    max_score,
                    mean_score,
                    evidence_sources,
                    evidence_summary,
                    query_gene_valid_value_count,
                    protein_gene_valid_value_count
                from rna_protein_interactions_by_subtype
                where query_gene = ?
                  and dataset = ?
                  and subtype = ?
                order by
                    source_count desc,
                    evidence_count desc,
                    max_score desc nulls last,
                    protein_gene asc
                limit ?
                """,
                [gene, dataset, subtype, limit],
            ).fetchdf()
        )

    def _protein_protein_interactions(
        self,
        connection: duckdb.DuckDBPyConnection,
        *,
        gene: str,
        subtype: str,
        limit: int,
    ) -> list[dict[str, Any]]:
        return _records(
            connection.execute(
                """
                select
                    related_gene,
                    interaction_score,
                    physical_score,
                    evidence_count,
                    support_type,
                    evidence_source,
                    source_version,
                    evidence_summary,
                    query_protein_valid_value_count,
                    related_protein_valid_value_count
                from protein_protein_interactions_by_subtype
                where query_gene = ?
                  and dataset = 'TCGA'
                  and subtype = ?
                order by
                    case when evidence_source = 'STRING' then 0 else 1 end,
                    interaction_score desc nulls last,
                    evidence_count desc,
                    related_gene asc
                limit ?
                """,
                [gene, subtype, limit],
            ).fetchdf()
        )

    def _protein_rna_interactions(
        self,
        connection: duckdb.DuckDBPyConnection,
        *,
        gene: str,
        subtype: str,
        limit: int,
    ) -> list[dict[str, Any]]:
        return _records(
            connection.execute(
                """
                select
                    rna_symbol,
                    protein_category,
                    rna_category,
                    evidence_count,
                    source_count,
                    max_score,
                    mean_score,
                    evidence_sources,
                    evidence_summary,
                    protein_gene_valid_value_count,
                    rna_gene_valid_value_count
                from protein_rna_interactions_by_subtype
                where query_gene = ?
                  and dataset = 'TCGA'
                  and subtype = ?
                order by
                    source_count desc,
                    evidence_count desc,
                    max_score desc nulls last,
                    rna_symbol asc
                limit ?
                """,
                [gene, subtype, limit],
            ).fetchdf()
        )


relationship_service = RelationshipService()
