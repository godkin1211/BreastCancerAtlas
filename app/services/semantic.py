from __future__ import annotations

import json
from pathlib import Path

from app.core.config import settings


class SemanticCatalog:
    def __init__(self, base_dir: Path | None = None):
        self.base_dir = base_dir or settings.semantic_dir

    def load_schema(self, entity: str) -> dict:
        path = self.base_dir / "schema" / f"{entity}.json"
        if not path.exists():
            raise FileNotFoundError(path)
        return json.loads(path.read_text(encoding="utf-8"))

    def load_manifest(self) -> dict:
        path = self.base_dir / "dataset_manifest.json"
        if not path.exists():
            raise FileNotFoundError(path)
        return json.loads(path.read_text(encoding="utf-8"))


semantic_catalog = SemanticCatalog()
