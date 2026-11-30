from __future__ import annotations

from pathlib import Path
import json

from app.core.config import settings
from app.services.data_loader import data_loader


def main() -> None:
    catalog = data_loader.load(force_reload=True)
    output = settings.semantic_dir / "dataset_manifest.runtime.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(
        json.dumps(catalog.dataset_manifest, indent=2),
        encoding="utf-8",
    )
    print(f"Wrote {output}")


if __name__ == "__main__":
    main()
