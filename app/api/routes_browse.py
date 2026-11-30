from __future__ import annotations
from typing import Literal

from fastapi import APIRouter, HTTPException, Query

from app.api.schemas import BrowseSubtypeResponse, SubtypeName
from app.services.browse import browse_service


router = APIRouter(prefix="/api/v1/browse", tags=["browse"])


@router.get(
    "/subtype",
    response_model=BrowseSubtypeResponse,
    summary="Browse subtype-level expression and dependency extremes",
    description=(
        "Returns only the selected source and data type: TCGA gene/protein, METABRIC gene, "
        "CCLE gene expression, or DepMap Chronos dependency. Composition covers all subtypes "
        "with measurements in that matrix; rankings use the requested subtype."
    ),
)
async def browse_subtype(
    dataset: str = Query(default="TCGA", description="TCGA, METABRIC, CCLE, or DEPMAP."),
    subtype: SubtypeName = Query(default="All", description="Subtype context for expression and dependency ranking."),
    target_modality: Literal["gene_expression", "protein_expression", "dependency"] = Query(default="gene_expression", description="Data type supported by the selected source."),
    limit: int = Query(default=25, ge=1, le=100, description="Rows returned for each high/low block."),
) -> dict:
    try:
        return browse_service.subtype_summary(
            dataset=dataset,
            subtype=subtype,
            target_modality=target_modality,
            limit=limit,
        )
    except (RuntimeError, ValueError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
