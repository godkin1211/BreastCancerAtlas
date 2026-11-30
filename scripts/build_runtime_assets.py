from __future__ import annotations

from pathlib import Path
import json

import pandas as pd

from app.core.config import settings
from app.services.data_loader import data_loader


def _write_parquet(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_parquet(path, index=True)


def main() -> None:
    artifacts_dir = settings.processed_dir
    artifacts_dir.mkdir(parents=True, exist_ok=True)

    catalog = data_loader.load(force_reload=True)
    for dataset_name, dataset in catalog.patients.items():
        prefix = artifacts_dir / "parquet" / dataset_name.lower()
        _write_parquet(dataset.expression, prefix.with_name(f"{dataset_name.lower()}_expression.parquet"))
        _write_parquet(dataset.pathways, prefix.with_name(f"{dataset_name.lower()}_pathways.parquet"))
        _write_parquet(dataset.clinical, prefix.with_name(f"{dataset_name.lower()}_clinical.parquet"))
        if not dataset.proteomics.empty:
            _write_parquet(dataset.proteomics, prefix.with_name(f"{dataset_name.lower()}_proteomics.parquet"))
        if not dataset.protein_pathways.empty:
            _write_parquet(dataset.protein_pathways, prefix.with_name(f"{dataset_name.lower()}_protein_pathways.parquet"))

    _write_parquet(catalog.cell_lines.expression, artifacts_dir / "parquet" / "ccle_expression.parquet")
    _write_parquet(catalog.cell_lines.drug_sensitivity, artifacts_dir / "parquet" / "ccle_drug_sensitivity.parquet")
    _write_parquet(catalog.cell_lines.metadata, artifacts_dir / "parquet" / "ccle_metadata.parquet")
    _write_parquet(catalog.cell_lines.dependency_scores, artifacts_dir / "parquet" / "ccle_dependency_scores.parquet")
    _write_parquet(catalog.cell_lines.dependency_metadata, artifacts_dir / "parquet" / "ccle_dependency_metadata.parquet")
    if not catalog.drug_metadata.empty:
        _write_parquet(catalog.drug_metadata, artifacts_dir / "parquet" / "prism_drug_metadata.parquet")
    if not catalog.fda_drug_approvals.empty:
        catalog.fda_drug_approvals.to_parquet(
            artifacts_dir / "parquet" / "fda_drug_approvals.parquet",
            index=False,
        )
    _write_parquet(catalog.gene_catalog, artifacts_dir / "parquet" / "gene_catalog.parquet")
    _write_parquet(catalog.pathway_catalog, artifacts_dir / "parquet" / "pathway_catalog.parquet")
    _write_parquet(catalog.protein_gene_map, artifacts_dir / "parquet" / "protein_gene_map.parquet")
    _write_parquet(catalog.interactions, artifacts_dir / "parquet" / "interactions.parquet")

    manifest_path = artifacts_dir / "dataset_manifest.runtime.json"
    manifest_path.write_text(
        json.dumps(catalog.dataset_manifest, indent=2),
        encoding="utf-8",
    )

    source_bundle_path = artifacts_dir / "source_bundle_20260820_manifest.json"
    source_bundle = (
        json.loads(source_bundle_path.read_text(encoding="utf-8"))
        if source_bundle_path.exists()
        else {}
    )
    source_bundle_members = pd.DataFrame(source_bundle.get("source_member_inventory", []))
    source_bundle_outputs = pd.DataFrame(
        [
            {"layer": layer, "summary_json": json.dumps(summary, ensure_ascii=False)}
            for layer, summary in source_bundle.get("outputs", {}).items()
        ]
    )
    emt_practical_path = artifacts_dir / "parquet" / "breast_cancer_emt_practical_markers.parquet"
    emt_core_path = artifacts_dir / "parquet" / "breast_cancer_emt_groger_emt_core_130.parquet"
    emt_practical = pd.read_parquet(emt_practical_path) if emt_practical_path.exists() else pd.DataFrame()
    emt_core = pd.read_parquet(emt_core_path) if emt_core_path.exists() else pd.DataFrame()
    tp53_events_path = artifacts_dir / "parquet" / "tp53_variant_events.parquet"
    tp53_events = pd.read_parquet(tp53_events_path) if tp53_events_path.exists() else pd.DataFrame()

    try:
        import duckdb
    except ImportError:
        print("duckdb is not installed; skipped metadata.duckdb build")
        return

    db_path = artifacts_dir / "metadata.duckdb"
    with duckdb.connect(str(db_path)) as connection:
        connection.register("gene_catalog_df", catalog.gene_catalog)
        connection.register("pathway_catalog_df", catalog.pathway_catalog)
        connection.register("protein_gene_map_df", catalog.protein_gene_map)
        connection.register("interactions_df", catalog.interactions)
        connection.register("tcga_clinical_df", catalog.patients["TCGA"].clinical.reset_index())
        connection.register("tcga_protein_gene_df", catalog.patients["TCGA"].proteomics.columns.to_frame(index=False, name="gene_symbol"))
        connection.register("tcga_protein_pathway_df", catalog.patients["TCGA"].protein_pathways.reset_index())
        connection.register("metabric_clinical_df", catalog.patients["METABRIC"].clinical.reset_index())
        connection.register("ccle_metadata_df", catalog.cell_lines.metadata.reset_index())
        connection.register("ccle_dependency_metadata_df", catalog.cell_lines.dependency_metadata.reset_index())
        connection.register("ccle_dependency_gene_df", catalog.cell_lines.dependency_scores.columns.to_frame(index=False, name="gene_symbol"))
        connection.execute("create or replace table gene_catalog as select * from gene_catalog_df")
        connection.execute("create or replace table pathway_catalog as select * from pathway_catalog_df")
        connection.execute("create or replace table protein_gene_map as select * from protein_gene_map_df")
        connection.execute("create or replace table interactions as select * from interactions_df")
        connection.execute("create or replace table tcga_clinical as select * from tcga_clinical_df")
        connection.execute("create or replace table tcga_protein_genes as select * from tcga_protein_gene_df")
        connection.execute("create or replace table tcga_protein_pathway_scores as select * from tcga_protein_pathway_df")
        connection.execute("create or replace table metabric_clinical as select * from metabric_clinical_df")
        connection.execute("create or replace table ccle_metadata as select * from ccle_metadata_df")
        connection.execute("create or replace table ccle_dependency_metadata as select * from ccle_dependency_metadata_df")
        connection.execute("create or replace table ccle_dependency_genes as select * from ccle_dependency_gene_df")
        if not catalog.drug_metadata.empty:
            connection.register("prism_drug_metadata_df", catalog.drug_metadata.reset_index())
            connection.execute("create or replace table prism_drug_metadata as select * from prism_drug_metadata_df")
        if not catalog.fda_drug_approvals.empty:
            connection.register("fda_drug_approvals_df", catalog.fda_drug_approvals)
            connection.execute("create or replace table fda_drug_approvals as select * from fda_drug_approvals_df")
        if not source_bundle_members.empty:
            connection.register("source_bundle_members_df", source_bundle_members)
            connection.execute("create or replace table source_bundle_members as select * from source_bundle_members_df")
        if not source_bundle_outputs.empty:
            connection.register("source_bundle_outputs_df", source_bundle_outputs)
            connection.execute("create or replace table source_bundle_outputs as select * from source_bundle_outputs_df")
        if not emt_practical.empty:
            connection.register("breast_cancer_emt_practical_df", emt_practical)
            connection.execute("create or replace table breast_cancer_emt_practical_markers as select * from breast_cancer_emt_practical_df")
        if not emt_core.empty:
            connection.register("breast_cancer_emt_core_df", emt_core)
            connection.execute("create or replace table breast_cancer_emt_groger_core as select * from breast_cancer_emt_core_df")
        if not tp53_events.empty:
            connection.register("tp53_variant_events_df", tp53_events)
            connection.execute("create or replace table tp53_variant_events as select * from tp53_variant_events_df")
    print(f"Wrote runtime assets to {artifacts_dir}")


if __name__ == "__main__":
    main()
