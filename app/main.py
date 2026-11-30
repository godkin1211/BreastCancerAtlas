from __future__ import annotations

import logging
from contextlib import asynccontextmanager

from fastapi import FastAPI
from fastapi.middleware.cors import CORSMiddleware

from app.api.routes_browse import router as browse_router
from app.api.routes_analysis import router as analysis_router
from app.api.routes_metadata import router as metadata_router
from app.api.routes_relationships import router as relationships_router
from app.core.config import settings
from app.services.data_loader import data_loader


logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(levelname)s [%(name)s] %(message)s",
)
logger = logging.getLogger(__name__)

API_DESCRIPTION = """
Integrated breast cancer exploratory analysis API for:

- patient gene-gene correlation
- patient gene-pathway correlation
- CCLE expression-versus-AUC drug association
- experimental survival and stage panels
- DGIdb-derived interaction coverage
- OmniPath/CytoSig consensus cytokine perturbation signatures

Interactive documentation:

- Swagger UI: `/docs`
- ReDoc: `/redoc`
- OpenAPI JSON: `/openapi.json`

Usage notes:

- research use only; not for diagnosis, pathology reporting, prognosis, or treatment selection
- pooled `TCGA + METABRIC` patient views are exploratory and not batch-adjusted
- the Explorer multi-gene workflow uses cohort-specific set similarity, pathway enrichment, and shared-drug evidence; the correlation API separately retains explicit `signature` scoring
- patient subtype labels are transcriptomic analysis labels rather than pathology biomarker calls
- CCLE drug output is expression-AUC association, not direct target-actionability matching
- CytoSig rows are generic human consensus perturbation signatures, not breast-cancer-subtype-specific treatment observations
- field-level output meaning is documented in `docs/platform-output-reference.md`
"""

OPENAPI_TAGS = [
    {
        "name": "metadata",
        "description": (
            "Runtime manifest, gene autocomplete, subtype vocabulary, dataset capabilities, "
            "mutation filters, and semantic schema discovery."
        ),
    },
    {
        "name": "analysis",
        "description": (
            "Exploratory analysis endpoints for pooled patient correlation, CCLE drug sensitivity, "
            "experimental survival and stage panels, and DGIdb-derived interaction coverage."
        ),
    },
    {
        "name": "relationships",
        "description": (
            "Precomputed relationship-database lookup for pathway membership, STRING, KnockTF, OmniPath/CytoSig, and CCLE gene-drug evidence."
        ),
    },
    {
        "name": "browse",
        "description": "Subtype-level browse summaries for expression and dependency extremes.",
    },
]


@asynccontextmanager
async def lifespan(_: FastAPI):
    logger.info("Loading runtime data catalog from %s", settings.data_dir)
    data_loader.load()
    logger.info("Runtime data catalog is ready")
    yield


app = FastAPI(
    title=settings.app_name,
    version="1.0.0",
    summary="Breast cancer multi-omics exploratory analysis API",
    description=API_DESCRIPTION,
    docs_url="/docs",
    redoc_url="/redoc",
    openapi_url="/openapi.json",
    openapi_tags=OPENAPI_TAGS,
    lifespan=lifespan,
)

app.add_middleware(
    CORSMiddleware,
    allow_origins=settings.cors_origins,
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

app.include_router(metadata_router)
app.include_router(browse_router)
app.include_router(analysis_router)
app.include_router(relationships_router)


@app.get("/", summary="Service root", description="Quick service banner plus links to the interactive API documentation.")
async def root() -> dict:
    return {
        "service": settings.app_name,
        "version": "1.0.0",
        "api_base": "/api/v1",
        "docs": "/docs",
        "redoc": "/redoc",
        "openapi": "/openapi.json",
    }


@app.get("/health", summary="Health check", description="Returns service health plus the currently loaded runtime dataset manifest summary.")
async def health() -> dict:
    manifest = data_loader.get_catalog().dataset_manifest
    return {
        "status": "ok",
        "datasets": manifest["datasets"],
    }


if __name__ == "__main__":
    import uvicorn

    uvicorn.run("app.main:app", host="0.0.0.0", port=8000, reload=False)
