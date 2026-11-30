from __future__ import annotations

from fastapi import APIRouter, HTTPException, Path, Query

from app.api.schemas import RelationshipLookupResponse, SubtypeName, TargetModality
from app.services.relationships import relationship_service


router = APIRouter(prefix="/api/v1/relationships", tags=["relationships"])


@router.get(
    "/gene/{gene}",
    response_model=RelationshipLookupResponse,
    summary="Look up relationship-database evidence for one gene",
    description=(
        "Returns precomputed relationship evidence from `artifacts/relationships.duckdb`: pathway membership, "
        "STRING neighbors, KnockTF perturbation summaries, ChIP-Atlas TF binding near target TSSs, "
        "OmniPath/CytoSig consensus cytokine-response signatures, "
        "CCLE expression-AUC drug associations, "
        "and DepMap CRISPR Chronos dependency summaries."
    ),
)
async def lookup_gene_relationships(
    gene: str = Path(description="Gene symbol to look up."),
    dataset: str = Query(
        default="TCGA+METABRIC",
        description="Patient relationship context: `TCGA`, `METABRIC`, or `TCGA+METABRIC`.",
    ),
    subtype: SubtypeName = Query(default="All", description="Patient subtype context."),
    ccle_subtype: SubtypeName = Query(default="All", description="CCLE subtype context for drug associations."),
    target_modality: TargetModality = Query(
        default="gene_expression",
        description="Target basis used by the caller. `protein_expression` uses TCGA protein-derived pathway activity for pathway membership scores.",
    ),
    limit: int = Query(default=20, ge=1, le=100, description="Maximum rows per relationship block."),
    evidence_only: bool = Query(
        default=False,
        description="When true, omit CCLE drug, DepMap dependency, DGIdb, and therapeutic payloads for lightweight pathway/interaction/TF lookups.",
    ),
) -> dict:
    try:
        return relationship_service.lookup_gene(
            gene=gene,
            dataset=dataset,
            subtype=subtype,
            ccle_subtype=ccle_subtype,
            target_modality=target_modality,
            limit=limit,
            evidence_only=evidence_only,
        )
    except (RuntimeError, ValueError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
