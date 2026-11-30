from __future__ import annotations

from pathlib import Path
from itertools import combinations
from typing import Any

import duckdb

from app.core.config import settings


class SharedRBPEvidenceService:
    """Find shared protein partners with query symbols strictly on the RNA side."""

    def __init__(self, db_path: Path | None = None) -> None:
        self.db_path = db_path or settings.processed_dir / "relationships.duckdb"

    def lookup(self, targets: list[str], limit: int = 100) -> dict[str, Any]:
        queries = list(dict.fromkeys(item.strip().upper() for item in targets if item.strip()))
        limit = max(1, min(int(limit), 500))
        payload = {
            "available": False, "status": "unavailable",
            "query_scope": "all_requested_symbols_as_rna", "query_genes": queries,
            "minimum_query_count": 2, "results": [], "total_count": 0,
            "returned_count": 0, "limit": limit, "warnings": [],
            "pairwise_edges": [],
            "interpretation": (
                "All requested symbols are queried as RNA, including inputs without usable measured profiles. "
                "Shared candidates have source-recorded RNA–protein interactions with at least two distinct inputs. "
                "Records are source-wide, not breast-cancer- or subtype-specific, and are not filtered by cohort, "
                "TP53, stage or expression similarity. RNAInter, ENCORI/starBase and NPInter records can differ "
                "in evidence strength; a candidate is not necessarily a validated direct-binding RBP. "
                "Evidence counts are imported records, not unique experiments or independent sources. "
                "No additional score/FDR cutoff is applied. Missing evidence does not establish absence of binding. "
                "The local import excludes same-symbol RNA–protein pairs."
            ),
            "ranking": "Distinct matched input RNAs descending, distinct sources descending, protein symbol ascending.",
        }
        if not self.db_path.exists():
            payload["warnings"] = ["Shared RBP evidence unavailable: relationship database is missing."]
            return payload
        try:
            with duckdb.connect(str(self.db_path), read_only=True) as connection:
                cursor = connection.execute("""
                    select rna_symbol, protein_gene, evidence_count, evidence_sources, evidence_summary
                    from rna_protein_interactions
                    where rna_symbol in (select unnest(?))
                      and protein_gene is not null and trim(protein_gene) <> ''
                      and evidence_count > 0
                    order by protein_gene, rna_symbol
                """, [queries])
                pairs = cursor.fetchall()
        except duckdb.Error:
            payload["warnings"] = ["Shared RBP evidence unavailable: the local RNA–protein table could not be read."]
            return payload

        # Collect all matching pairs before applying a candidate display limit.
        candidates: dict[str, dict[str, dict[str, Any]]] = {}
        for rna, protein, count, sources, summary in pairs:
            by_rna = candidates.setdefault(protein, {})
            pair = by_rna.setdefault(rna, {
                "rna_symbol": rna, "protein_gene": protein, "evidence_count": 0,
                "sources": set(), "summaries": set(),
            })
            # The imported table is unique per RNA/protein; protect distinct-input support if duplicated.
            pair["evidence_count"] = max(pair["evidence_count"], int(count))
            pair["sources"].update(s.strip() for s in (sources or "").split(";") if s.strip())
            if summary:
                pair["summaries"].add(str(summary))
        rows = []
        for protein, by_rna in candidates.items():
            if len(by_rna) < 2:
                continue
            evidence = [{**pair, "sources": sorted(pair["sources"]),
                         "summaries": sorted(pair["summaries"])} for _, pair in sorted(by_rna.items())]
            sources = sorted({source for pair in evidence for source in pair["sources"]})
            rows.append({
                "protein_gene": protein, "matched_query_count": len(by_rna),
                "matched_queries": sorted(by_rna), "source_count": len(sources), "sources": sources,
                "evidence_count": sum(pair["evidence_count"] for pair in evidence), "evidence": evidence,
            })
        rows.sort(key=lambda row: (-row["matched_query_count"], -row["source_count"], row["protein_gene"]))
        # Compute the RNA-pair projection from ALL shared candidates, not the top-N table.
        pair_proteins: dict[tuple[str, str], set[str]] = {}
        for row in rows:
            for pair in combinations(row["matched_queries"], 2):
                pair_proteins.setdefault(pair, set()).add(row["protein_gene"])
        pairwise_edges = [
            {"source": left, "target": right, "shared_rbp_count": len(proteins),
             "shared_rbps": sorted(proteins)}
            for (left, right), proteins in sorted(pair_proteins.items())
        ]
        payload.update(available=True, status="ok" if rows else "no_shared_matches",
                       results=rows[:limit], total_count=len(rows), returned_count=min(limit, len(rows)),
                       pairwise_edges=pairwise_edges)
        return payload


shared_rbp_evidence_service = SharedRBPEvidenceService()
