from __future__ import annotations

from pathlib import Path
from typing import Any

import duckdb

from app.core.config import settings


class SharedTFEvidenceService:
    """Intersect directed ChIP-Atlas binding pairs, never expression correlations."""

    def __init__(self, db_path: Path | None = None) -> None:
        self.db_path = db_path or settings.processed_dir / "relationships.duckdb"

    def lookup(self, targets: list[str], limit: int = 100) -> dict[str, Any]:
        queries = list(dict.fromkeys(item.strip().upper() for item in targets if item.strip()))
        limit = max(1, min(int(limit), 500))
        empty = {"results": [], "total_count": 0, "returned_count": 0, "limit": limit}
        payload = {
            "available": False,
            "evidence_source": "ChIP-Atlas",
            "evidence_type": "chip_binding_near_tss",
            "query_scope": "all_requested_gene_symbols",
            "query_genes": queries,
            "minimum_query_count": 2,
            "query_tfs": [],
            "queries_without_tf_evidence": queries.copy(),
            "available_tf_count": 0,
            "available_tfs": [],
            "source_metadata": [],
            "upstream": {**empty, "status": "unavailable"},
            "downstream": {**empty, "status": "unavailable"},
            "warnings": [],
            "interpretation": (
                "Source-wide ChIP-Atlas TF binding near target-gene TSSs, looked up by all requested "
                "gene symbols, including inputs without usable expression profiles. This is independent "
                "of cohort, subtype, TP53/stage filters and expression-similarity thresholds. At least "
                "two distinct queries must have positive binding support; experiments are not queries. "
                "Binding does not establish activation, repression, functional regulation or causality. "
                "The imported ChIP-Atlas Target Genes antigens include TFs and other binding proteins; missing evidence is not evidence "
                "that an input is not a TF. No KnockTF perturbation or correlation edges are mixed in."
            ),
            "ranking": (
                "Distinct matched queries descending, minimum supporting experiments across matched "
                "pairs descending, sum of pair-level supporting experiments descending, gene symbol. "
                "Experiment sums are not counts of unique experiments across pairs."
            ),
        }
        if not self.db_path.exists():
            payload["warnings"] = ["Shared TF evidence unavailable: relationship database is missing."]
            return payload
        try:
            with duckdb.connect(str(self.db_path), read_only=True) as connection:
                panel = [row[0] for row in connection.execute(
                    "select distinct tf_gene from chip_atlas_tf_target_summary "
                    "where supporting_experiment_count > 0 order by tf_gene"
                ).fetchall()]
                query_tfs = [gene for gene in queries if gene in set(panel)]
                metadata = connection.execute(
                    "select distinct genome_build, tss_window_kb, context_scope, download_date "
                    "from chip_atlas_tf_target_summary order by 1, 2, 3, 4"
                ).fetchall()
                # Aggregate the complete pair set before limiting: per-query top-N lists lose overlaps.
                upstream = self._shared_pairs(connection, queries, limit, upstream=True)
                downstream = self._shared_pairs(connection, queries, limit, upstream=False)
                if len(query_tfs) < 2:
                    downstream["status"] = "insufficient_query_tfs"
                payload.update({
                    "available": True,
                    "query_tfs": query_tfs,
                    "queries_without_tf_evidence": [gene for gene in queries if gene not in query_tfs],
                    "available_tfs": panel,
                    "available_tf_count": len(panel),
                    "source_antigen_class": "TFs and others",
                    "source_metadata": [dict(zip(
                        ["genome_build", "tss_window_kb", "context_scope", "download_date"], row
                    )) for row in metadata],
                    "upstream": upstream,
                    "downstream": downstream,
                })
        except duckdb.Error:
            payload["warnings"] = ["Shared TF evidence unavailable: the local ChIP-Atlas table could not be read."]
        return payload

    @staticmethod
    def _shared_pairs(
        connection: duckdb.DuckDBPyConnection, queries: list[str], limit: int, *, upstream: bool
    ) -> dict[str, Any]:
        # Column names are internal constants; input symbols are always bound parameters.
        candidate, matched = ("tf_gene", "target_gene") if upstream else ("target_gene", "tf_gene")
        cursor = connection.execute(f"""
            with pairs as (
                select tf_gene, target_gene,
                       max(supporting_experiment_count)::integer as supporting_experiment_count,
                       max(total_experiment_count)::integer as total_experiment_count,
                       max(max_binding_score)::double as max_binding_score,
                       min(source_url) as source_url
                from chip_atlas_tf_target_summary
                where {matched} in (select unnest(?)) and supporting_experiment_count > 0
                group by tf_gene, target_gene
            ), shared as (
                select {candidate} as gene,
                       count(*)::integer as matched_query_count,
                       list({matched} order by {matched}) as matched_queries,
                       min(supporting_experiment_count)::integer as min_pair_experiments,
                       sum(supporting_experiment_count)::bigint as pair_experiment_sum,
                       list(struct_pack(
                           tf_gene := tf_gene, target_gene := target_gene,
                           supporting_experiment_count := supporting_experiment_count,
                           total_experiment_count := total_experiment_count,
                           max_binding_score := max_binding_score,
                           source_url := source_url
                       ) order by {matched}) as evidence
                from pairs
                group by {candidate}
                having count(*) >= 2
            )
            select *, count(*) over ()::integer as total_count from shared
            order by matched_query_count desc, min_pair_experiments desc,
                     pair_experiment_sum desc, gene asc
            limit ?
        """, [queries, limit])
        columns = [item[0] for item in cursor.description]
        rows = [dict(zip(columns, row)) for row in cursor.fetchall()]
        total = rows[0]["total_count"] if rows else 0
        for row in rows:
            row.pop("total_count")
        return {
            "status": "ok" if total else "no_shared_matches",
            "results": rows,
            "total_count": total,
            "returned_count": len(rows),
            "limit": limit,
        }


shared_tf_evidence_service = SharedTFEvidenceService()
