from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
import os


def _split_csv(value: str | None) -> list[str]:
    if not value:
        return ["http://localhost:5173", "http://127.0.0.1:5173"]
    return [item.strip() for item in value.split(",") if item.strip()]


@dataclass(slots=True)
class Settings:
    project_root: Path = field(
        default_factory=lambda: Path(__file__).resolve().parents[2]
    )
    app_name: str = field(
        default_factory=lambda: os.getenv(
            "BCDB_APP_NAME", "Breast Cancer Atlas"
        )
    )
    deployment_mode: str = field(
        default_factory=lambda: os.getenv("BCDB_DEPLOYMENT_MODE", "vm-resident-service")
    )
    data_dir: Path = field(
        default_factory=lambda: Path(
            os.getenv(
                "BCDB_DATA_DIR",
                str(Path(__file__).resolve().parents[2] / "data"),
            )
        )
    )
    semantic_dir: Path = field(
        default_factory=lambda: Path(
            os.getenv(
                "BCDB_SEMANTIC_DIR",
                str(Path(__file__).resolve().parents[2] / "semantic"),
            )
        )
    )
    processed_dir: Path = field(
        default_factory=lambda: Path(
            os.getenv(
                "BCDB_PROCESSED_DIR",
                str(Path(__file__).resolve().parents[2] / "artifacts"),
            )
        )
    )
    cache_ttl_seconds: int = field(
        default_factory=lambda: int(os.getenv("BCDB_CACHE_TTL_SECONDS", "900"))
    )
    cache_max_entries: int = field(
        default_factory=lambda: int(os.getenv("BCDB_CACHE_MAX_ENTRIES", "256"))
    )
    cors_origins: list[str] = field(
        default_factory=lambda: _split_csv(os.getenv("BCDB_CORS_ORIGINS"))
    )

    @property
    def analysis_cache_path(self) -> Path:
        return Path(
            os.getenv(
                "BCDB_ANALYSIS_CACHE_PATH",
                str(self.processed_dir / "analysis_cache.duckdb"),
            )
        )

    @property
    def analysis_cache_enabled(self) -> bool:
        return os.getenv("BCDB_DISABLE_ANALYSIS_CACHE", "").strip().lower() not in {
            "1",
            "true",
            "yes",
        }

    @property
    def raw_data_paths(self) -> dict[str, Path]:
        return {
            "interaction_path": self.data_dir / "interactions.csv",
            "breast_cancer_drugs_path": self.data_dir / "Breast Cancer Drugs.csv",
            "pathway_list_path": self.data_dir / "Full_Gene_List.csv",
            "tcga_expr_path": self.data_dir / "Gene_expression_TCGA_20260820.csv",
            "tcga_clinical_path": self.data_dir / "Clinical_data_TCGA.csv",
            "tcga_pathway_path": self.data_dir / "Signaling_pathway_TCGA.csv",
            "tcga_protein_path": self.data_dir / "protein_zscores_TCGA.csv",
            "tcga_protein_pathway_path": self.data_dir / "Signaling_pathway_Protein.csv",
            "metabric_expr_path": self.data_dir / "Gene_expression_METABRIC_20260820.csv",
            "metabric_clinical_path": self.data_dir / "Clinical_data_METABRIC.csv",
            "metabric_pathway_path": self.data_dir / "Signaling_pathway_METABRIC.csv",
            "ccle_expr_path": self.data_dir / "Gene_expression_CCLE_20260820.csv",
            "ccle_drug_path": self.data_dir / "Drug_Sensitivity_AUC_PRISM_20260820.csv",
            "ccle_cell_line_path": self.data_dir / "Cell_line_20260820.csv",
            "ccle_dependency_path": self.data_dir / "Knockdown Dependency Score.csv",
            "cytosig_signature_path": self.data_dir / "omnipath_cytosig_signature.tsv",
        }


settings = Settings()
