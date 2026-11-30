from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any

import duckdb
import numpy as np
import pandas as pd
from scipy.stats import t as student_t

from app.core.config import settings
from app.services.data_loader import CANONICAL_SUBTYPES, UNASSIGNED_SUBTYPE, data_loader


STRING_VERSION = "12.0"
STRING_SPECIES = "9606"
POOLED_DATASET_NAME = "TCGA+METABRIC"
CCLE_DATASET_NAME = "CCLE"
CCLE_DRUG_SOURCE = "PRISM Repurposing 20Q2"
DEPMAP_DATASET_NAME = "DepMap"
CCLE_MIN_PAIRWISE_N = 3
CCLE_CORRELATION_METHOD = "pearson"
DEPMAP_DEPENDENCY_THRESHOLD = -0.5
DEPMAP_STRONG_DEPENDENCY_THRESHOLD = -1.0
INTERACTION_SUMMARY_LIMIT = 240
CYTOSIG_SOURCE_VERSION = "CytoSig signature.centroid (downloaded 2026-08-03)"
CYTOSIG_SOURCE_URL = (
    "https://github.com/data2intelligence/CytoSig/blob/master/CytoSig/signature.centroid"
)
CYTOSIG_SHA256 = "60a3152afe429a7dbb41fa0597ab9730141ce858af16a35f7063e64bfc239bde"


def _sql_path(path: Path) -> str:
    return str(path.resolve()).replace("'", "''")


def _ensure_files(paths: list[Path]) -> None:
    missing = [str(path) for path in paths if not path.exists()]
    if missing:
        raise FileNotFoundError("Missing required relationship source files: " + ", ".join(missing))


def _subtype_frames(clinical: pd.DataFrame) -> dict[str, pd.DataFrame]:
    frames = {"All": clinical}
    subtype_series = clinical["canonical_subtype"].fillna(UNASSIGNED_SUBTYPE)
    for subtype in CANONICAL_SUBTYPES:
        frames[subtype] = clinical.loc[subtype_series.eq(subtype)]
    return {name: frame for name, frame in frames.items() if not frame.empty}


def _gene_presence_frame(
    *,
    dataset_name: str,
    subtype: str,
    expression: pd.DataFrame,
) -> pd.DataFrame:
    valid_counts = expression.notna().sum(axis=0)
    return pd.DataFrame(
        {
            "dataset": dataset_name,
            "subtype": subtype,
            "gene_symbol": expression.columns.astype(str).str.upper(),
            "sample_count": int(expression.shape[0]),
            "valid_value_count": valid_counts.to_numpy(dtype=np.int32),
            "mean_expression": expression.mean(axis=0, skipna=True).to_numpy(dtype=np.float32),
            "sd_expression": expression.std(axis=0, skipna=True).fillna(0).to_numpy(dtype=np.float32),
        }
    )


def _pathway_activity_frame(
    *,
    dataset_name: str,
    subtype: str,
    pathways: pd.DataFrame,
) -> pd.DataFrame:
    valid_counts = pathways.notna().sum(axis=0)
    return pd.DataFrame(
        {
            "dataset": dataset_name,
            "subtype": subtype,
            "pathway_name": pathways.columns.astype(str),
            "sample_count": int(pathways.shape[0]),
            "valid_value_count": valid_counts.to_numpy(dtype=np.int32),
            "mean_score": pathways.mean(axis=0, skipna=True).to_numpy(dtype=np.float32),
            "sd_score": pathways.std(axis=0, skipna=True).fillna(0).to_numpy(dtype=np.float32),
            "median_score": pathways.median(axis=0, skipna=True).to_numpy(dtype=np.float32),
        }
    )


def _ccle_subtype_frames(metadata: pd.DataFrame) -> dict[str, pd.DataFrame]:
    frames = {"All": metadata}
    subtype_series = metadata["canonical_subtype"].fillna(UNASSIGNED_SUBTYPE)
    for subtype in CANONICAL_SUBTYPES:
        frames[subtype] = metadata.loc[subtype_series.eq(subtype)]
    return {name: frame for name, frame in frames.items() if not frame.empty}


def _ccle_drug_response_frame(*, subtype: str, drug_sensitivity: pd.DataFrame) -> pd.DataFrame:
    valid_counts = drug_sensitivity.notna().sum(axis=0)
    return pd.DataFrame(
        {
            "dataset": CCLE_DATASET_NAME,
            "subtype": subtype,
            "drug_name": drug_sensitivity.columns.astype(str),
            "cell_line_count": int(drug_sensitivity.shape[0]),
            "valid_value_count": valid_counts.to_numpy(dtype=np.int32),
            "mean_auc": drug_sensitivity.mean(axis=0, skipna=True).to_numpy(dtype=np.float32),
            "sd_auc": drug_sensitivity.std(axis=0, skipna=True).fillna(0).to_numpy(dtype=np.float32),
            "median_auc": drug_sensitivity.median(axis=0, skipna=True).to_numpy(dtype=np.float32),
        }
    )


def _ccle_gene_presence_frame(*, subtype: str, expression: pd.DataFrame) -> pd.DataFrame:
    valid_counts = expression.notna().sum(axis=0)
    return pd.DataFrame(
        {
            "dataset": CCLE_DATASET_NAME,
            "subtype": subtype,
            "gene_symbol": expression.columns.astype(str).str.upper(),
            "cell_line_count": int(expression.shape[0]),
            "valid_value_count": valid_counts.to_numpy(dtype=np.int32),
            "mean_expression": expression.mean(axis=0, skipna=True).to_numpy(dtype=np.float32),
            "sd_expression": expression.std(axis=0, skipna=True).fillna(0).to_numpy(dtype=np.float32),
        }
    )


def _correlate_ccle_drug_to_genes(
    *,
    subtype: str,
    gene_names: np.ndarray,
    expression_values: np.ndarray,
    drug_name: str,
    drug_values: np.ndarray,
) -> pd.DataFrame | None:
    y = drug_values.astype(np.float32, copy=False)
    finite_y = np.isfinite(y)
    if int(finite_y.sum()) < CCLE_MIN_PAIRWISE_N:
        return None

    mask = np.isfinite(expression_values) & finite_y[:, None]
    n = mask.sum(axis=0).astype(np.int16)
    valid_n = n >= CCLE_MIN_PAIRWISE_N
    if not valid_n.any():
        return None

    x_zero = np.where(mask, expression_values, 0.0)
    y_zero = np.where(mask, y[:, None], 0.0)
    x_mean = x_zero.sum(axis=0) / np.maximum(n, 1)
    y_mean = y_zero.sum(axis=0) / np.maximum(n, 1)
    x_centered = x_zero - (x_mean * mask)
    y_centered = y_zero - (y_mean * mask)
    covariance = (x_centered * y_centered).sum(axis=0)
    denominator = np.sqrt((x_centered**2).sum(axis=0) * (y_centered**2).sum(axis=0))

    correlations = np.full(gene_names.shape[0], np.nan, dtype=np.float64)
    valid = valid_n & (denominator > 1e-12)
    np.divide(covariance, denominator, out=correlations, where=valid)
    valid = valid & np.isfinite(correlations)
    if not valid.any():
        return None

    p_values = np.full(gene_names.shape[0], np.nan, dtype=np.float64)
    clipped = np.clip(correlations[valid], -0.999999, 0.999999)
    t_stat = clipped * np.sqrt((n[valid] - 2) / np.maximum(1 - clipped**2, 1e-12))
    p_values[valid] = 2 * student_t.sf(np.abs(t_stat), n[valid] - 2)

    valid_indices = np.flatnonzero(valid)
    result = pd.DataFrame(
        {
            "dataset": CCLE_DATASET_NAME,
            "subtype": subtype,
            "correlation_method": CCLE_CORRELATION_METHOD,
            "gene_symbol": gene_names[valid_indices],
            "drug_name": drug_name,
            "r": correlations[valid_indices].astype(np.float32),
            "p_value": p_values[valid_indices].astype(np.float64),
            "n": n[valid_indices].astype(np.int16),
        }
    )
    result["direction"] = np.where(
        result["r"] > 0,
        "positive",
        np.where(result["r"] < 0, "negative", "neutral"),
    )
    result["activity_interpretation"] = np.where(
        result["r"] < 0,
        "higher_expression_lower_auc_sensitivity_association",
        np.where(
            result["r"] > 0,
            "higher_expression_higher_auc_resistance_association",
            "no_linear_auc_association",
        ),
    )
    result["support_tier"] = np.select(
        [result["n"] >= 10, result["n"] >= 5],
        ["supported", "sparse"],
        default="very_sparse",
    )
    result["evidence_source"] = CCLE_DRUG_SOURCE
    return result


def _build_patient_subtype_tables(connection: duckdb.DuckDBPyConnection) -> None:
    catalog = data_loader.load(force_reload=True)
    context_rows: list[dict[str, Any]] = []
    presence_frames: list[pd.DataFrame] = []
    protein_context_rows: list[dict[str, Any]] = []
    protein_presence_frames: list[pd.DataFrame] = []

    for dataset_name, dataset in catalog.patients.items():
        for subtype, clinical in _subtype_frames(dataset.clinical).items():
            expression = dataset.expression.loc[clinical.index]
            pathways = dataset.pathways.loc[clinical.index]
            context_rows.append(
                {
                    "dataset": dataset_name,
                    "subtype": subtype,
                    "sample_count": int(clinical.shape[0]),
                    "gene_count": int(expression.shape[1]),
                    "pathway_count": int(pathways.shape[1]),
                }
            )
            presence_frames.append(
                _gene_presence_frame(
                    dataset_name=dataset_name,
                    subtype=subtype,
                    expression=expression,
                )
            )
            if not dataset.proteomics.empty:
                protein_sample_ids = clinical.index.intersection(dataset.proteomics.index)
                if protein_sample_ids.empty:
                    continue
                proteomics = dataset.proteomics.loc[protein_sample_ids]
                protein_pathway_count = (
                    int(dataset.protein_pathways.shape[1])
                    if not dataset.protein_pathways.empty
                    else 0
                )
                protein_context_rows.append(
                    {
                        "dataset": dataset_name,
                        "subtype": subtype,
                        "sample_count": int(proteomics.shape[0]),
                        "gene_count": int(proteomics.shape[1]),
                        "pathway_count": protein_pathway_count,
                    }
                )
                protein_presence_frames.append(
                    _gene_presence_frame(
                        dataset_name=dataset_name,
                        subtype=subtype,
                        expression=proteomics,
                    )
                )

    patient_datasets = catalog.patients
    common_genes = sorted(
        set(patient_datasets["TCGA"].expression.columns).intersection(
            patient_datasets["METABRIC"].expression.columns
        )
    )
    common_pathways = sorted(
        set(patient_datasets["TCGA"].pathways.columns).intersection(
            patient_datasets["METABRIC"].pathways.columns
        )
    )
    pooled_subtypes = ["All"] + CANONICAL_SUBTYPES
    for subtype in pooled_subtypes:
        expression_parts = []
        sample_count = 0
        for dataset in patient_datasets.values():
            subtype_frame = _subtype_frames(dataset.clinical).get(subtype)
            if subtype_frame is None or subtype_frame.empty:
                continue
            sample_count += int(subtype_frame.shape[0])
            expression_parts.append(dataset.expression.loc[subtype_frame.index, common_genes])
        if not expression_parts:
            continue
        expression = pd.concat(expression_parts, axis=0)
        context_rows.append(
            {
                "dataset": POOLED_DATASET_NAME,
                "subtype": subtype,
                "sample_count": sample_count,
                "gene_count": int(expression.shape[1]),
                "pathway_count": len(common_pathways),
            }
        )
        presence_frames.append(
            _gene_presence_frame(
                dataset_name=POOLED_DATASET_NAME,
                subtype=subtype,
                expression=expression,
            )
        )

    context = pd.DataFrame(context_rows)
    presence = pd.concat(presence_frames, axis=0, ignore_index=True)
    protein_context = pd.DataFrame(protein_context_rows)
    protein_presence = (
        pd.concat(protein_presence_frames, axis=0, ignore_index=True)
        if protein_presence_frames
        else pd.DataFrame(
            columns=[
                "dataset",
                "subtype",
                "gene_symbol",
                "sample_count",
                "valid_value_count",
                "mean_expression",
                "sd_expression",
            ]
        )
    )

    connection.register("patient_subtype_context_df", context)
    connection.register("patient_subtype_gene_presence_df", presence)
    connection.register("patient_subtype_protein_context_df", protein_context)
    connection.register("patient_subtype_protein_gene_presence_df", protein_presence)
    connection.execute(
        "create or replace table patient_subtype_context as "
        "select * from patient_subtype_context_df"
    )
    connection.execute(
        "create or replace table patient_subtype_gene_presence as "
        "select * from patient_subtype_gene_presence_df"
    )
    connection.execute(
        "create or replace table patient_subtype_protein_context as "
        "select * from patient_subtype_protein_context_df"
    )
    connection.execute(
        "create or replace table patient_subtype_protein_gene_presence as "
        "select * from patient_subtype_protein_gene_presence_df"
    )
    connection.unregister("patient_subtype_context_df")
    connection.unregister("patient_subtype_gene_presence_df")
    connection.unregister("patient_subtype_protein_context_df")
    connection.unregister("patient_subtype_protein_gene_presence_df")


def _build_pathway_tables(connection: duckdb.DuckDBPyConnection) -> None:
    catalog = data_loader.get_catalog()
    pathway_catalog = catalog.pathway_catalog.copy()
    pathway_catalog["pathway_name"] = pathway_catalog["pathway_name"].astype(str)
    pathway_catalog["pathway_id"] = pathway_catalog["pathway_id"].astype("string")
    pathway_catalog["source"] = pathway_catalog["source"].astype("string")
    pathway_catalog["raw_key"] = pathway_catalog["raw_key"].astype(str)

    membership_rows: list[dict[str, Any]] = []
    for row in pathway_catalog.itertuples(index=False):
        member_genes = catalog.pathway_gene_map.get(row.pathway_name, [])
        for gene in member_genes:
            membership_rows.append(
                {
                    "pathway_name": row.pathway_name,
                    "pathway_id": row.pathway_id,
                    "source": row.source,
                    "member_gene": str(gene).upper(),
                    "member_count": int(row.member_count),
                }
            )
    pathway_membership = pd.DataFrame(membership_rows)

    activity_frames: list[pd.DataFrame] = []
    protein_activity_frames: list[pd.DataFrame] = []
    for dataset_name, dataset in catalog.patients.items():
        for subtype, clinical in _subtype_frames(dataset.clinical).items():
            pathways = dataset.pathways.loc[clinical.index]
            activity_frames.append(
                _pathway_activity_frame(
                    dataset_name=dataset_name,
                    subtype=subtype,
                    pathways=pathways,
                )
            )
            if not dataset.protein_pathways.empty:
                protein_sample_ids = clinical.index.intersection(dataset.protein_pathways.index)
                if protein_sample_ids.empty:
                    continue
                protein_activity_frames.append(
                    _pathway_activity_frame(
                        dataset_name=dataset_name,
                        subtype=subtype,
                        pathways=dataset.protein_pathways.loc[protein_sample_ids],
                    )
                )

    patient_datasets = catalog.patients
    common_pathways = sorted(
        set(patient_datasets["TCGA"].pathways.columns).intersection(
            patient_datasets["METABRIC"].pathways.columns
        )
    )
    for subtype in ["All"] + CANONICAL_SUBTYPES:
        pathway_parts = []
        for dataset in patient_datasets.values():
            subtype_frame = _subtype_frames(dataset.clinical).get(subtype)
            if subtype_frame is None or subtype_frame.empty:
                continue
            pathway_parts.append(dataset.pathways.loc[subtype_frame.index, common_pathways])
        if not pathway_parts:
            continue
        pathways = pd.concat(pathway_parts, axis=0)
        activity_frames.append(
            _pathway_activity_frame(
                dataset_name=POOLED_DATASET_NAME,
                subtype=subtype,
                pathways=pathways,
            )
        )

    pathway_activity = pd.concat(activity_frames, axis=0, ignore_index=True)
    protein_pathway_activity = (
        pd.concat(protein_activity_frames, axis=0, ignore_index=True)
        if protein_activity_frames
        else pd.DataFrame(
            columns=[
                "dataset",
                "subtype",
                "pathway_name",
                "sample_count",
                "valid_value_count",
                "mean_score",
                "sd_score",
                "median_score",
            ]
        )
    )

    connection.register("pathway_catalog_df", pathway_catalog)
    connection.register("pathway_gene_membership_df", pathway_membership)
    connection.register("patient_subtype_pathway_activity_df", pathway_activity)
    connection.register("patient_subtype_protein_pathway_activity_df", protein_pathway_activity)
    connection.execute("create or replace table pathway_catalog as select * from pathway_catalog_df")
    connection.execute(
        "create or replace table pathway_gene_membership as "
        "select * from pathway_gene_membership_df"
    )
    connection.execute(
        "create or replace table patient_subtype_pathway_activity as "
        "select * from patient_subtype_pathway_activity_df"
    )
    connection.execute(
        "create or replace table patient_subtype_protein_pathway_activity as "
        "select * from patient_subtype_protein_pathway_activity_df"
    )
    connection.unregister("pathway_catalog_df")
    connection.unregister("pathway_gene_membership_df")
    connection.unregister("patient_subtype_pathway_activity_df")
    connection.unregister("patient_subtype_protein_pathway_activity_df")

    connection.execute(
        """
        create or replace view gene_pathway_membership as
        select
            member_gene as query_gene,
            pathway_name,
            pathway_id,
            source,
            member_count,
            'PathwayCatalog'::varchar as evidence_source
        from pathway_gene_membership
        """
    )
    connection.execute(
        """
        create or replace view gene_pathway_membership_by_subtype as
        select
            gene_presence.dataset,
            gene_presence.subtype,
            membership.query_gene,
            membership.pathway_name,
            membership.pathway_id,
            membership.source,
            membership.member_count,
            membership.evidence_source,
            gene_presence.valid_value_count as query_gene_valid_value_count,
            pathway_activity.valid_value_count as pathway_valid_value_count,
            pathway_activity.mean_score,
            pathway_activity.sd_score,
            pathway_activity.median_score
        from gene_pathway_membership membership
        join patient_subtype_gene_presence gene_presence
          on gene_presence.gene_symbol = membership.query_gene
        join patient_subtype_pathway_activity pathway_activity
          on pathway_activity.dataset = gene_presence.dataset
         and pathway_activity.subtype = gene_presence.subtype
         and pathway_activity.pathway_name = membership.pathway_name
        """
    )
    connection.execute(
        """
        create or replace view pathway_member_genes_by_subtype as
        select
            gene_presence.dataset,
            gene_presence.subtype,
            membership.pathway_name,
            membership.pathway_id,
            membership.source,
            membership.member_gene,
            membership.member_count,
            gene_presence.valid_value_count as member_gene_valid_value_count,
            pathway_activity.valid_value_count as pathway_valid_value_count,
            pathway_activity.mean_score,
            pathway_activity.sd_score,
            pathway_activity.median_score
        from pathway_gene_membership membership
        join patient_subtype_gene_presence gene_presence
          on gene_presence.gene_symbol = membership.member_gene
        join patient_subtype_pathway_activity pathway_activity
          on pathway_activity.dataset = gene_presence.dataset
         and pathway_activity.subtype = gene_presence.subtype
         and pathway_activity.pathway_name = membership.pathway_name
        """
    )
    connection.execute(
        """
        create or replace view gene_protein_pathway_membership_by_subtype as
        select
            protein_presence.dataset,
            protein_presence.subtype,
            membership.query_gene,
            membership.pathway_name,
            membership.pathway_id,
            membership.source,
            membership.member_count,
            'PathwayCatalog+TCGAProteinPathway'::varchar as evidence_source,
            protein_presence.valid_value_count as query_gene_valid_value_count,
            pathway_activity.valid_value_count as pathway_valid_value_count,
            pathway_activity.mean_score,
            pathway_activity.sd_score,
            pathway_activity.median_score
        from gene_pathway_membership membership
        join patient_subtype_protein_gene_presence protein_presence
          on protein_presence.gene_symbol = membership.query_gene
        join patient_subtype_protein_pathway_activity pathway_activity
          on pathway_activity.dataset = protein_presence.dataset
         and pathway_activity.subtype = protein_presence.subtype
         and pathway_activity.pathway_name = membership.pathway_name
        """
    )


def _append_frame(
    connection: duckdb.DuckDBPyConnection,
    *,
    table_name: str,
    register_name: str,
    frame: pd.DataFrame,
) -> None:
    if frame.empty:
        return
    connection.register(register_name, frame)
    connection.execute(f"insert into {table_name} select * from {register_name}")
    connection.unregister(register_name)


def _build_ccle_tables(connection: duckdb.DuckDBPyConnection) -> None:
    catalog = data_loader.get_catalog()
    cell_lines = catalog.cell_lines
    metadata = cell_lines.metadata.copy()
    metadata.insert(0, "dataset", CCLE_DATASET_NAME)
    cell_line_context = metadata.reset_index()

    subtype_frames = _ccle_subtype_frames(cell_lines.metadata)
    context_rows: list[dict[str, Any]] = []
    gene_presence_frames: list[pd.DataFrame] = []
    drug_response_frames: list[pd.DataFrame] = []

    for subtype, subtype_metadata in subtype_frames.items():
        sample_ids = subtype_metadata.index
        expression = cell_lines.expression.loc[sample_ids]
        drug_sensitivity = cell_lines.drug_sensitivity.loc[sample_ids]
        drug_valid_counts = drug_sensitivity.notna().sum(axis=0)
        context_rows.append(
            {
                "dataset": CCLE_DATASET_NAME,
                "subtype": subtype,
                "cell_line_count": int(subtype_metadata.shape[0]),
                "gene_count": int(expression.shape[1]),
                "drug_count": int(drug_sensitivity.shape[1]),
                "drugs_with_any_auc_count": int((drug_valid_counts > 0).sum()),
                "drugs_with_pairwise_support_count": int(
                    (drug_valid_counts >= CCLE_MIN_PAIRWISE_N).sum()
                ),
                "min_pairwise_n": CCLE_MIN_PAIRWISE_N,
                "subtype_mapping": (
                    "heuristic cell-line subtype proxy aligned to transcriptomic "
                    "patient-style labels"
                ),
            }
        )
        gene_presence_frames.append(
            _ccle_gene_presence_frame(subtype=subtype, expression=expression)
        )
        drug_response_frames.append(
            _ccle_drug_response_frame(subtype=subtype, drug_sensitivity=drug_sensitivity)
        )

    ccle_subtype_context = pd.DataFrame(context_rows)
    ccle_gene_presence = pd.concat(gene_presence_frames, axis=0, ignore_index=True)
    ccle_drug_response = pd.concat(drug_response_frames, axis=0, ignore_index=True)

    connection.register("ccle_cell_line_context_df", cell_line_context)
    connection.register("ccle_subtype_context_df", ccle_subtype_context)
    connection.register("ccle_gene_presence_df", ccle_gene_presence)
    connection.register("ccle_drug_response_df", ccle_drug_response)
    connection.execute(
        "create or replace table ccle_cell_line_context as "
        "select * from ccle_cell_line_context_df"
    )
    connection.execute(
        "create or replace table ccle_subtype_context as "
        "select * from ccle_subtype_context_df"
    )
    connection.execute(
        "create or replace table ccle_gene_presence as select * from ccle_gene_presence_df"
    )
    connection.execute(
        "create or replace table ccle_drug_response_summary as "
        "select * from ccle_drug_response_df"
    )
    connection.unregister("ccle_cell_line_context_df")
    connection.unregister("ccle_subtype_context_df")
    connection.unregister("ccle_gene_presence_df")
    connection.unregister("ccle_drug_response_df")

    connection.execute(
        """
        create or replace table ccle_gene_drug_activity_raw (
            dataset varchar,
            subtype varchar,
            correlation_method varchar,
            gene_symbol varchar,
            drug_name varchar,
            r real,
            p_value double,
            n smallint,
            direction varchar,
            activity_interpretation varchar,
            support_tier varchar,
            evidence_source varchar
        )
        """
    )

    gene_names = cell_lines.expression.columns.astype(str).str.upper().to_numpy()
    for subtype, subtype_metadata in subtype_frames.items():
        sample_ids = subtype_metadata.index
        expression = cell_lines.expression.loc[sample_ids]
        drug_sensitivity = cell_lines.drug_sensitivity.loc[sample_ids]
        expression_values = expression.to_numpy(dtype=np.float32, copy=False)
        chunk_frames: list[pd.DataFrame] = []

        for drug_name in drug_sensitivity.columns.astype(str):
            result = _correlate_ccle_drug_to_genes(
                subtype=subtype,
                gene_names=gene_names,
                expression_values=expression_values,
                drug_name=drug_name,
                drug_values=drug_sensitivity[drug_name].to_numpy(dtype=np.float32, copy=False),
            )
            if result is not None:
                chunk_frames.append(result)
            if len(chunk_frames) >= 32:
                _append_frame(
                    connection,
                    table_name="ccle_gene_drug_activity_raw",
                    register_name="ccle_gene_drug_activity_chunk_df",
                    frame=pd.concat(chunk_frames, axis=0, ignore_index=True),
                )
                chunk_frames.clear()

        if chunk_frames:
            _append_frame(
                connection,
                table_name="ccle_gene_drug_activity_raw",
                register_name="ccle_gene_drug_activity_chunk_df",
                frame=pd.concat(chunk_frames, axis=0, ignore_index=True),
            )

    connection.execute(
        """
        create or replace table ccle_gene_drug_activity as
        with ranked as (
            select
                *,
                row_number() over (
                    partition by dataset, subtype, correlation_method, gene_symbol
                    order by p_value asc, drug_name asc
                ) as gene_rank,
                count(*) over (
                    partition by dataset, subtype, correlation_method, gene_symbol
                ) as gene_test_count,
                row_number() over (
                    partition by dataset, subtype, correlation_method, drug_name
                    order by p_value asc, gene_symbol asc
                ) as drug_rank,
                count(*) over (
                    partition by dataset, subtype, correlation_method, drug_name
                ) as drug_test_count,
                row_number() over (
                    partition by dataset, subtype, correlation_method
                    order by p_value asc, gene_symbol asc, drug_name asc
                ) as global_rank,
                count(*) over (
                    partition by dataset, subtype, correlation_method
                ) as global_test_count
            from ccle_gene_drug_activity_raw
        ),
        bh_steps as (
            select
                *,
                least(1.0::double, p_value * gene_test_count / gene_rank) as gene_bh_step,
                least(1.0::double, p_value * drug_test_count / drug_rank) as drug_bh_step,
                least(1.0::double, p_value * global_test_count / global_rank) as global_bh_step
            from ranked
        ),
        adjusted as (
            select
                *,
                min(gene_bh_step) over (
                    partition by dataset, subtype, correlation_method, gene_symbol
                    order by p_value desc, drug_name desc
                    rows between unbounded preceding and current row
                ) as fdr_within_gene,
                min(drug_bh_step) over (
                    partition by dataset, subtype, correlation_method, drug_name
                    order by p_value desc, gene_symbol desc
                    rows between unbounded preceding and current row
                ) as fdr_within_drug,
                min(global_bh_step) over (
                    partition by dataset, subtype, correlation_method
                    order by p_value desc, gene_symbol desc, drug_name desc
                    rows between unbounded preceding and current row
                ) as fdr_global
            from bh_steps
        )
        select
            dataset,
            subtype,
            correlation_method,
            gene_symbol,
            drug_name,
            r,
            p_value,
            fdr_within_gene as fdr,
            fdr_within_gene,
            fdr_within_drug,
            fdr_global,
            n,
            direction,
            activity_interpretation,
            support_tier,
            evidence_source
        from adjusted
        """
    )
    connection.execute("drop table ccle_gene_drug_activity_raw")

    connection.execute(
        """
        create or replace view ccle_gene_drug_activity_by_gene as
        select
            dataset,
            subtype,
            correlation_method,
            gene_symbol as query_gene,
            drug_name,
            r,
            p_value,
            fdr,
            fdr_within_gene,
            fdr_within_drug,
            fdr_global,
            n,
            direction,
            activity_interpretation,
            support_tier,
            evidence_source
        from ccle_gene_drug_activity
        """
    )
    connection.execute(
        """
        create or replace view ccle_gene_drug_activity_by_drug as
        select
            dataset,
            subtype,
            correlation_method,
            drug_name as query_drug,
            gene_symbol,
            r,
            p_value,
            fdr,
            fdr_within_gene,
            fdr_within_drug,
            fdr_global,
            n,
            direction,
            activity_interpretation,
            support_tier,
            evidence_source
        from ccle_gene_drug_activity
        """
    )


def _build_dependency_tables(connection: duckdb.DuckDBPyConnection) -> None:
    catalog = data_loader.get_catalog()
    dependency_scores = catalog.cell_lines.dependency_scores.copy()
    dependency_metadata = catalog.cell_lines.dependency_metadata.copy()
    if dependency_scores.empty or dependency_metadata.empty:
        connection.execute(
            """
            create or replace table depmap_dependency_cell_line_context (
                cell_line_id varchar,
                dataset varchar,
                cell_line_display_name varchar,
                raw_subtype varchar,
                dependency_raw_subtype varchar,
                canonical_subtype varchar,
                dependency_source varchar
            )
            """
        )
        connection.execute(
            """
            create or replace table depmap_gene_dependency_score (
                dataset varchar,
                query_gene varchar,
                cell_line_id varchar,
                cell_line_display_name varchar,
                subtype varchar,
                raw_subtype varchar,
                dependency_raw_subtype varchar,
                chronos_score real,
                dependency_tier varchar,
                evidence_source varchar
            )
            """
        )
        connection.execute(
            """
            create or replace table depmap_gene_dependency_summary (
                dataset varchar,
                query_gene varchar,
                subtype varchar,
                cell_line_count integer,
                valid_value_count integer,
                mean_chronos_score real,
                median_chronos_score real,
                min_chronos_score real,
                max_chronos_score real,
                dependent_cell_line_count integer,
                strong_dependency_count integer,
                dependency_fraction real,
                evidence_source varchar
            )
            """
        )
        return

    dependency_scores.index.name = "cell_line_id"
    dependency_long = dependency_scores.reset_index().melt(
        id_vars="cell_line_id",
        var_name="query_gene",
        value_name="chronos_score",
    )
    dependency_long["query_gene"] = dependency_long["query_gene"].astype(str).str.upper()
    dependency_long["chronos_score"] = pd.to_numeric(
        dependency_long["chronos_score"],
        errors="coerce",
    ).astype(np.float32)
    dependency_long = dependency_long.loc[dependency_long["chronos_score"].notna()].copy()

    dependency_metadata = dependency_metadata.reset_index()
    dependency_metadata.insert(0, "dataset", DEPMAP_DATASET_NAME)

    connection.register("depmap_dependency_cell_line_context_df", dependency_metadata)
    connection.register("depmap_dependency_long_df", dependency_long)
    connection.execute(
        "create or replace table depmap_dependency_cell_line_context as "
        "select * from depmap_dependency_cell_line_context_df"
    )
    connection.execute(
        f"""
        create or replace table depmap_gene_dependency_score as
        select
            '{DEPMAP_DATASET_NAME}'::varchar as dataset,
            scores.query_gene,
            scores.cell_line_id,
            metadata.cell_line_display_name,
            metadata.canonical_subtype as subtype,
            metadata.raw_subtype,
            metadata.dependency_raw_subtype,
            scores.chronos_score::real as chronos_score,
            case
                when scores.chronos_score <= {DEPMAP_STRONG_DEPENDENCY_THRESHOLD} then 'strong_dependency'
                when scores.chronos_score <= {DEPMAP_DEPENDENCY_THRESHOLD} then 'dependency'
                when scores.chronos_score < 0 then 'weak_or_contextual'
                else 'not_dependent'
            end::varchar as dependency_tier,
            'DepMap CRISPR Chronos'::varchar as evidence_source
        from depmap_dependency_long_df scores
        join depmap_dependency_cell_line_context metadata
          on metadata.cell_line_id = scores.cell_line_id
        """
    )
    connection.execute(
        f"""
        create or replace table depmap_gene_dependency_summary as
        with scored as (
            select * from depmap_gene_dependency_score
            union all
            select
                dataset,
                query_gene,
                cell_line_id,
                cell_line_display_name,
                'All'::varchar as subtype,
                raw_subtype,
                dependency_raw_subtype,
                chronos_score,
                dependency_tier,
                evidence_source
            from depmap_gene_dependency_score
        )
        select
            dataset,
            query_gene,
            subtype,
            count(distinct cell_line_id)::integer as cell_line_count,
            count(chronos_score)::integer as valid_value_count,
            avg(chronos_score)::real as mean_chronos_score,
            median(chronos_score)::real as median_chronos_score,
            min(chronos_score)::real as min_chronos_score,
            max(chronos_score)::real as max_chronos_score,
            sum(case when chronos_score <= {DEPMAP_DEPENDENCY_THRESHOLD} then 1 else 0 end)::integer as dependent_cell_line_count,
            sum(case when chronos_score <= {DEPMAP_STRONG_DEPENDENCY_THRESHOLD} then 1 else 0 end)::integer as strong_dependency_count,
            (
                sum(case when chronos_score <= {DEPMAP_DEPENDENCY_THRESHOLD} then 1 else 0 end)
                / nullif(count(chronos_score), 0)
            )::real as dependency_fraction,
            'DepMap CRISPR Chronos'::varchar as evidence_source
        from scored
        group by dataset, query_gene, subtype
        """
    )
    connection.execute(
        """
        create or replace view depmap_dependency_by_gene as
        select * from depmap_gene_dependency_score
        """
    )
    connection.unregister("depmap_dependency_cell_line_context_df")
    connection.unregister("depmap_dependency_long_df")


def _build_string_tables(connection: duckdb.DuckDBPyConnection, data_dir: Path) -> None:
    string_dir = data_dir / "string"
    protein_info = string_dir / f"{STRING_SPECIES}.protein.info.v{STRING_VERSION}.txt.gz"
    protein_links = string_dir / f"{STRING_SPECIES}.protein.links.v{STRING_VERSION}.txt.gz"
    physical_links = string_dir / f"{STRING_SPECIES}.protein.physical.links.v{STRING_VERSION}.txt.gz"
    _ensure_files([protein_info, protein_links, physical_links])

    connection.execute(
        f"""
        create or replace table string_protein_info as
        select
            "#string_protein_id"::varchar as string_protein_id,
            upper(trim(preferred_name))::varchar as gene_symbol,
            try_cast(protein_size as integer) as protein_size,
            annotation::varchar as annotation
        from read_csv('{_sql_path(protein_info)}', delim='\\t', header=true, all_varchar=true)
        where nullif(trim(preferred_name), '') is not null
        """
    )

    connection.execute(
        f"""
        create or replace table string_gene_interactions as
        with functional as (
            select
                least(p1.gene_symbol, p2.gene_symbol) as gene_a,
                greatest(p1.gene_symbol, p2.gene_symbol) as gene_b,
                max(try_cast(l.combined_score as integer)) as combined_score,
                count(*)::integer as protein_pair_count
            from read_csv('{_sql_path(protein_links)}', delim=' ', header=true, all_varchar=true) as l
            join string_protein_info p1 on p1.string_protein_id = l.protein1
            join string_protein_info p2 on p2.string_protein_id = l.protein2
            where p1.gene_symbol <> p2.gene_symbol
            group by 1, 2
        ),
        physical as (
            select
                least(p1.gene_symbol, p2.gene_symbol) as gene_a,
                greatest(p1.gene_symbol, p2.gene_symbol) as gene_b,
                max(try_cast(l.combined_score as integer)) as physical_combined_score,
                count(*)::integer as physical_protein_pair_count
            from read_csv('{_sql_path(physical_links)}', delim=' ', header=true, all_varchar=true) as l
            join string_protein_info p1 on p1.string_protein_id = l.protein1
            join string_protein_info p2 on p2.string_protein_id = l.protein2
            where p1.gene_symbol <> p2.gene_symbol
            group by 1, 2
        )
        select
            coalesce(functional.gene_a, physical.gene_a)::varchar as gene_a,
            coalesce(functional.gene_b, physical.gene_b)::varchar as gene_b,
            functional.combined_score::integer as combined_score,
            physical.physical_combined_score::integer as physical_combined_score,
            coalesce(functional.protein_pair_count, 0)::integer as protein_pair_count,
            coalesce(physical.physical_protein_pair_count, 0)::integer as physical_protein_pair_count,
            (physical.physical_combined_score is not null)::boolean as has_physical_support,
            'STRING'::varchar as evidence_source,
            'v{STRING_VERSION}'::varchar as source_version
        from functional
        full outer join physical using (gene_a, gene_b)
        """
    )

    connection.execute(
        """
        create or replace view string_gene_neighbors as
        select
            gene_a as query_gene,
            gene_b as related_gene,
            combined_score,
            physical_combined_score,
            protein_pair_count,
            physical_protein_pair_count,
            has_physical_support,
            evidence_source,
            source_version
        from string_gene_interactions
        union all
        select
            gene_b as query_gene,
            gene_a as related_gene,
            combined_score,
            physical_combined_score,
            protein_pair_count,
            physical_protein_pair_count,
            has_physical_support,
            evidence_source,
            source_version
        from string_gene_interactions
        """
    )


def _build_multiomics_interaction_tables(connection: duckdb.DuckDBPyConnection, data_dir: Path) -> None:
    """Build RNA/protein interaction lookup tables from local source exports."""
    catalog = data_loader.get_catalog()
    protein_gene_map = catalog.protein_gene_map.copy()
    if protein_gene_map.empty:
        protein_gene_map = pd.DataFrame(columns=["gene_symbol", "protein_name", "source"])
    connection.register("protein_gene_map_df", protein_gene_map)
    connection.execute(
        "create or replace table protein_gene_map as select * from protein_gene_map_df"
    )
    connection.unregister("protein_gene_map_df")

    rnainter_rr = data_dir / "RNAInter_RR.txt"
    rnainter_rp = data_dir / "RNAInter_RP.txt"
    encori_rr = data_dir / "ENCORI_RR.txt"
    encori_rp = data_dir / "ENCORI_RP.txt"
    npinter = data_dir / "NPInter.txt"
    intact = data_dir / "IntAct.txt"
    _ensure_files([rnainter_rr, rnainter_rp, encori_rr, encori_rp, npinter, intact])

    connection.execute(
        f"""
        create or replace table rna_rna_interaction_edges as
        with rnainter as (
            select
                'RNAInter_RR'::varchar as evidence_source,
                RNAInterID::varchar as interaction_id,
                upper(trim("Interactor1.Symbol"))::varchar as rna_a,
                upper(trim("Interactor2.Symbol"))::varchar as rna_b,
                Category1::varchar as category_a,
                Category2::varchar as category_b,
                try_cast(score as double) as score,
                substring(
                    coalesce(
                        nullif(strong, 'N/A'),
                        nullif(weak, 'N/A'),
                        nullif(predict, 'N/A'),
                        'unspecified'
                    ),
                    1,
                    {INTERACTION_SUMMARY_LIMIT}
                )::varchar as evidence_summary,
                'RNAInter'::varchar as source_database
            from read_csv('{_sql_path(rnainter_rr)}', delim='\\t', header=true, all_varchar=true)
            where Species1 = 'Homo sapiens'
              and Species2 = 'Homo sapiens'
        ),
        encori as (
            select
                'ENCORI_RR'::varchar as evidence_source,
                null::varchar as interaction_id,
                upper(trim(geneName))::varchar as rna_a,
                upper(trim(pairGeneName))::varchar as rna_b,
                geneType::varchar as category_a,
                pairGeneType::varchar as category_b,
                try_cast(interactionNum as double) as score,
                substring(
                    'interactionNum=' || coalesce(interactionNum, 'NA')
                    || '; totalExpNum=' || coalesce(totalExpNum, 'NA')
                    || '; cell=' || coalesce("CellLine/Tissue", 'NA'),
                    1,
                    {INTERACTION_SUMMARY_LIMIT}
                )::varchar as evidence_summary,
                'ENCORI/starBase'::varchar as source_database
            from read_csv(
                '{_sql_path(encori_rr)}',
                delim='\\t',
                header=true,
                all_varchar=true,
                skip=3,
                strict_mode=false,
                null_padding=true,
                ignore_errors=true
            )
        ),
        npinter_edges as (
            select
                'NPInter'::varchar as evidence_source,
                interID::varchar as interaction_id,
                upper(trim(ncName))::varchar as rna_a,
                upper(trim(tarName))::varchar as rna_b,
                ncType::varchar as category_a,
                tarType::varchar as category_b,
                null::double as score,
                substring(
                    coalesce(nullif(experiment, '-'), class, datasource, 'unspecified'),
                    1,
                    {INTERACTION_SUMMARY_LIMIT}
                )::varchar as evidence_summary,
                'NPInter'::varchar as source_database
            from read_csv('{_sql_path(npinter)}', delim='\\t', header=true, all_varchar=true)
            where organism = 'Homo sapiens'
              and level = 'RNA-RNA'
        ),
        normalized as (
            select * from rnainter
            union all
            select * from encori
            union all
            select * from npinter_edges
        )
        select
            evidence_source,
            interaction_id,
            least(rna_a, rna_b)::varchar as rna_a,
            greatest(rna_a, rna_b)::varchar as rna_b,
            case when rna_a <= rna_b then category_a else category_b end::varchar as category_a,
            case when rna_a <= rna_b then category_b else category_a end::varchar as category_b,
            score,
            evidence_summary,
            source_database
        from normalized
        where nullif(rna_a, '') is not null
          and nullif(rna_b, '') is not null
          and rna_a <> rna_b
        """
    )
    connection.execute(
        """
        create or replace table rna_rna_interactions as
        select
            rna_a,
            rna_b,
            any_value(category_a) as category_a,
            any_value(category_b) as category_b,
            count(*)::integer as evidence_count,
            count(distinct evidence_source)::integer as source_count,
            max(score)::real as max_score,
            avg(score)::real as mean_score,
            string_agg(distinct evidence_source, '; ' order by evidence_source)::varchar as evidence_sources,
            any_value(evidence_summary)::varchar as evidence_summary
        from rna_rna_interaction_edges
        group by rna_a, rna_b
        """
    )
    connection.execute(
        """
        create or replace view rna_rna_neighbors as
        select
            rna_a as query_gene,
            rna_b as related_gene,
            category_a as query_category,
            category_b as related_category,
            evidence_count,
            source_count,
            max_score,
            mean_score,
            evidence_sources,
            evidence_summary
        from rna_rna_interactions
        union all
        select
            rna_b as query_gene,
            rna_a as related_gene,
            category_b as query_category,
            category_a as related_category,
            evidence_count,
            source_count,
            max_score,
            mean_score,
            evidence_sources,
            evidence_summary
        from rna_rna_interactions
        """
    )

    connection.execute(
        f"""
        create or replace table rna_protein_interaction_edges as
        with rnainter as (
            select
                'RNAInter_RP'::varchar as evidence_source,
                RNAInterID::varchar as interaction_id,
                upper(trim("Interactor1.Symbol"))::varchar as rna_symbol,
                upper(trim("Interactor2.Symbol"))::varchar as protein_gene,
                Category1::varchar as rna_category,
                Category2::varchar as protein_category,
                try_cast(score as double) as score,
                substring(
                    coalesce(
                        nullif(strong, 'N/A'),
                        nullif(weak, 'N/A'),
                        nullif(predict, 'N/A'),
                        'unspecified'
                    ),
                    1,
                    {INTERACTION_SUMMARY_LIMIT}
                )::varchar as evidence_summary,
                'RNAInter'::varchar as source_database
            from read_csv('{_sql_path(rnainter_rp)}', delim='\\t', header=true, all_varchar=true)
            where Species1 = 'Homo sapiens'
              and Species2 = 'Homo sapiens'
        ),
        encori as (
            select
                'ENCORI_RP'::varchar as evidence_source,
                clusterID::varchar as interaction_id,
                upper(trim(geneName))::varchar as rna_symbol,
                upper(trim(RBP))::varchar as protein_gene,
                geneType::varchar as rna_category,
                'RBP'::varchar as protein_category,
                try_cast(clipExpNum as double) as score,
                substring(
                    'clusterNum=' || coalesce(clusterNum, 'NA')
                    || '; totalClipExpNum=' || coalesce(totalClipExpNum, 'NA')
                    || '; cell=' || coalesce("cellline/tissue", 'NA'),
                    1,
                    {INTERACTION_SUMMARY_LIMIT}
                )::varchar as evidence_summary,
                'ENCORI/starBase'::varchar as source_database
            from read_csv(
                '{_sql_path(encori_rp)}',
                delim='\\t',
                header=true,
                all_varchar=true,
                skip=3,
                strict_mode=false,
                null_padding=true,
                ignore_errors=true
            )
        ),
        npinter_edges as (
            select
                'NPInter'::varchar as evidence_source,
                interID::varchar as interaction_id,
                upper(trim(ncName))::varchar as rna_symbol,
                upper(trim(tarName))::varchar as protein_gene,
                ncType::varchar as rna_category,
                tarType::varchar as protein_category,
                null::double as score,
                substring(
                    coalesce(nullif(experiment, '-'), class, datasource, 'unspecified'),
                    1,
                    {INTERACTION_SUMMARY_LIMIT}
                )::varchar as evidence_summary,
                'NPInter'::varchar as source_database
            from read_csv('{_sql_path(npinter)}', delim='\\t', header=true, all_varchar=true)
            where organism = 'Homo sapiens'
              and level = 'RNA-Protein'
        ),
        normalized as (
            select * from rnainter
            union all
            select * from encori
            union all
            select * from npinter_edges
        )
        select *
        from normalized
        where nullif(rna_symbol, '') is not null
          and nullif(protein_gene, '') is not null
          and rna_symbol <> protein_gene
        """
    )
    connection.execute(
        """
        create or replace table rna_protein_interactions as
        select
            rna_symbol,
            protein_gene,
            any_value(rna_category) as rna_category,
            any_value(protein_category) as protein_category,
            count(*)::integer as evidence_count,
            count(distinct evidence_source)::integer as source_count,
            max(score)::real as max_score,
            avg(score)::real as mean_score,
            string_agg(distinct evidence_source, '; ' order by evidence_source)::varchar as evidence_sources,
            any_value(evidence_summary)::varchar as evidence_summary
        from rna_protein_interaction_edges
        group by rna_symbol, protein_gene
        """
    )

    connection.execute(
        f"""
        create or replace table intact_protein_interactions as
        with raw as (
            select
                regexp_extract("Alias(es) interactor A", 'uniprotkb:([^|()]+)\\(gene name\\)', 1) as protein_a_gene,
                regexp_extract("Alias(es) interactor B", 'uniprotkb:([^|()]+)\\(gene name\\)', 1) as protein_b_gene,
                regexp_extract("Confidence value(s)", 'intact-miscore:([0-9.]+)', 1) as intact_miscore,
                "Interaction detection method(s)" as detection_method,
                "Interaction type(s)" as interaction_type,
                "Source database(s)" as source_database,
                "Publication Identifier(s)" as publication_identifier
            from read_csv(
                '{_sql_path(intact)}',
                delim='\\t',
                header=true,
                all_varchar=true,
                sample_size=1000,
                strict_mode=false,
                null_padding=true,
                ignore_errors=true
            )
            where "Taxid interactor A" like '%9606%'
              and "Taxid interactor B" like '%9606%'
              and "Type(s) interactor A" like '%protein%'
              and "Type(s) interactor B" like '%protein%'
        ),
        cleaned as (
            select
                upper(trim(protein_a_gene)) as protein_a_gene,
                upper(trim(protein_b_gene)) as protein_b_gene,
                try_cast(intact_miscore as double) as intact_miscore,
                substring(coalesce(detection_method, 'unspecified'), 1, {INTERACTION_SUMMARY_LIMIT}) as detection_method,
                substring(coalesce(interaction_type, 'unspecified'), 1, {INTERACTION_SUMMARY_LIMIT}) as interaction_type,
                substring(coalesce(source_database, 'IntAct'), 1, {INTERACTION_SUMMARY_LIMIT}) as source_database,
                substring(coalesce(publication_identifier, 'NA'), 1, {INTERACTION_SUMMARY_LIMIT}) as publication_identifier
            from raw
        )
        select
            least(protein_a_gene, protein_b_gene)::varchar as protein_a_gene,
            greatest(protein_a_gene, protein_b_gene)::varchar as protein_b_gene,
            count(*)::integer as evidence_count,
            max(intact_miscore)::real as max_score,
            avg(intact_miscore)::real as mean_score,
            any_value(detection_method)::varchar as detection_method,
            any_value(interaction_type)::varchar as interaction_type,
            any_value(source_database)::varchar as source_database,
            any_value(publication_identifier)::varchar as publication_identifier,
            'IntAct'::varchar as evidence_source
        from cleaned
        where nullif(protein_a_gene, '') is not null
          and nullif(protein_b_gene, '') is not null
          and protein_a_gene <> protein_b_gene
        group by 1, 2
        """
    )
    connection.execute(
        """
        create or replace view protein_protein_neighbors as
        select
            gene_a as query_gene,
            gene_b as related_gene,
            combined_score::real as interaction_score,
            physical_combined_score::real as physical_score,
            protein_pair_count::integer as evidence_count,
            case when has_physical_support then 'physical' else 'functional' end::varchar as support_type,
            evidence_source,
            source_version,
            null::varchar as evidence_summary
        from string_gene_interactions
        union all
        select
            gene_b as query_gene,
            gene_a as related_gene,
            combined_score::real as interaction_score,
            physical_combined_score::real as physical_score,
            protein_pair_count::integer as evidence_count,
            case when has_physical_support then 'physical' else 'functional' end::varchar as support_type,
            evidence_source,
            source_version,
            null::varchar as evidence_summary
        from string_gene_interactions
        union all
        select
            protein_a_gene as query_gene,
            protein_b_gene as related_gene,
            max_score as interaction_score,
            null::real as physical_score,
            evidence_count,
            'experimental'::varchar as support_type,
            evidence_source,
            null::varchar as source_version,
            detection_method as evidence_summary
        from intact_protein_interactions
        union all
        select
            protein_b_gene as query_gene,
            protein_a_gene as related_gene,
            max_score as interaction_score,
            null::real as physical_score,
            evidence_count,
            'experimental'::varchar as support_type,
            evidence_source,
            null::varchar as source_version,
            detection_method as evidence_summary
        from intact_protein_interactions
        """
    )


def _build_cytosig_tables(connection: duckdb.DuckDBPyConnection, signature_path: Path) -> None:
    """Build gene-to-cytokine consensus perturbation signatures from CytoSig.

    OmniPath exposes CytoSig as an annotation resource. The bundled upstream
    core matrix is the same gene-by-cytokine representation consumed by the
    OmniPath/pypath CytoSig importer. Rows are generic human consensus
    signatures, not breast-cancer-subtype-specific treatment observations.
    """
    matrix = pd.read_csv(signature_path, sep="\t", index_col=0)
    matrix.index = matrix.index.astype(str).str.strip().str.upper()
    matrix.columns = matrix.columns.astype(str).str.strip()
    matrix = matrix.loc[~matrix.index.duplicated(keep="first")]

    response = (
        matrix.rename_axis("target_gene")
        .reset_index()
        .melt(
            id_vars="target_gene",
            var_name="cytokine",
            value_name="signature_score",
        )
    )
    response["signature_score"] = pd.to_numeric(
        response["signature_score"], errors="coerce"
    )
    response = response.loc[
        response["target_gene"].ne("")
        & response["cytokine"].ne("")
        & response["signature_score"].notna()
        & response["signature_score"].ne(0)
    ].copy()
    response["direction"] = np.where(
        response["signature_score"] > 0,
        "upregulated",
        "downregulated",
    )
    response["absolute_score"] = response["signature_score"].abs()
    response["evidence_class"] = "consensus_perturbation_signature"
    response["context_scope"] = "generic_human"
    response["source_database"] = "CytoSig"
    response["source_via"] = "OmniPath/pypath annotation resource"
    response["source_version"] = CYTOSIG_SOURCE_VERSION
    response["source_url"] = CYTOSIG_SOURCE_URL
    response["source_sha256"] = CYTOSIG_SHA256
    response["license_name"] = "CytoSig License / GPLv3 upstream"
    response["license_scope"] = (
        "Research use; OmniPath metadata classifies CytoSig as non-profit, attribution, share-alike"
    )

    connection.register("cytosig_response_df", response)
    connection.execute(
        """
        create or replace table cytosig_cytokine_response as
        select
            target_gene::varchar as target_gene,
            cytokine::varchar as cytokine,
            signature_score::double as signature_score,
            direction::varchar as direction,
            absolute_score::double as absolute_score,
            evidence_class::varchar as evidence_class,
            context_scope::varchar as context_scope,
            source_database::varchar as source_database,
            source_via::varchar as source_via,
            source_version::varchar as source_version,
            source_url::varchar as source_url,
            source_sha256::varchar as source_sha256,
            license_name::varchar as license_name,
            license_scope::varchar as license_scope
        from cytosig_response_df
        """
    )
    connection.unregister("cytosig_response_df")
    connection.execute(
        "create index cytosig_target_gene_idx on cytosig_cytokine_response(target_gene)"
    )


def _build_knocktf_tables(connection: duckdb.DuckDBPyConnection, data_dir: Path) -> None:
    knocktf_path = data_dir / "knockTF_data.csv"
    _ensure_files([knocktf_path])

    connection.execute(
        f"""
        create or replace table knocktf_tf_target_summary as
        with cleaned as (
            select
                upper(trim(TF))::varchar as tf_gene,
                upper(trim(coalesce(nullif(NCBI_Official_Symbol, ''), Gene)))::varchar as target_gene,
                nullif(trim(Sample_ID), '')::varchar as sample_id,
                try_cast(Log2FC as double) as log2fc,
                try_cast(P_value as double) as p_value,
                try_cast(Corrected_P as double) as corrected_p,
                try_cast(Rank as integer) as rank_value,
                try_cast(up_down as integer) as direction_code,
                try_cast(Entrez_ID as integer) as entrez_id,
                nullif(trim(Ensembl_ID), '')::varchar as ensembl_id
            from read_csv('{_sql_path(knocktf_path)}', header=true, all_varchar=true)
            where nullif(trim(TF), '') is not null
              and nullif(trim(coalesce(nullif(NCBI_Official_Symbol, ''), Gene)), '') is not null
        )
        select
            tf_gene,
            target_gene,
            count(*)::integer as evidence_count,
            count(distinct sample_id)::integer as experiment_count,
            min(corrected_p) as best_corrected_p,
            min(p_value) as best_p_value,
            min(rank_value)::integer as best_rank,
            avg(log2fc) as mean_log2fc,
            max(abs(log2fc)) as max_abs_log2fc,
            sum(case when direction_code = 1 then 1 else 0 end)::integer as up_count,
            sum(case when direction_code = 2 then 1 else 0 end)::integer as down_count,
            sum(case when direction_code = 0 then 1 else 0 end)::integer as neutral_count,
            any_value(entrez_id) as entrez_id,
            any_value(ensembl_id) as ensembl_id,
            'KnockTF'::varchar as evidence_source
        from cleaned
        group by tf_gene, target_gene
        """
    )

    connection.execute(
        """
        create or replace view knocktf_regulators as
        select
            target_gene as query_gene,
            tf_gene as regulator_tf,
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
            evidence_source
        from knocktf_tf_target_summary
        """
    )
    connection.execute(
        """
        create or replace view knocktf_targets as
        select
            tf_gene as query_gene,
            target_gene as regulated_gene,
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
            evidence_source
        from knocktf_tf_target_summary
        """
    )


def _build_chip_atlas_tables(connection: duckdb.DuckDBPyConnection, data_dir: Path, *,
                            summary_path: Path | None = None, manifest_path: Path | None = None) -> None:
    chip_atlas_dir = data_dir / "chip_atlas"
    summary_path = summary_path or chip_atlas_dir / "tf_target_summary.tsv.gz"
    manifest_path = manifest_path or chip_atlas_dir / "manifest.json"
    _ensure_files([summary_path, manifest_path])

    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    with summary_path.open("rb") as source_handle:
        observed_sha256 = hashlib.file_digest(source_handle, "sha256").hexdigest()
    expected_sha256 = str(manifest.get("output_sha256", "")).strip()
    if not expected_sha256 or observed_sha256 != expected_sha256:
        raise ValueError(
            "ChIP-Atlas summary checksum does not match data/chip_atlas/manifest.json"
        )

    connection.execute(
        f"""
        create or replace table chip_atlas_tf_target_summary as
        select
            upper(trim(tf_gene))::varchar as tf_gene,
            upper(trim(target_gene))::varchar as target_gene,
            genome_build::varchar as genome_build,
            try_cast(tss_window_kb as integer)::integer as tss_window_kb,
            try_cast(source_average_score as double)::real as source_average_score,
            try_cast(mean_positive_binding_score as double)::real as mean_positive_binding_score,
            try_cast(max_binding_score as double)::real as max_binding_score,
            try_cast(supporting_experiment_count as integer)::integer as supporting_experiment_count,
            try_cast(total_experiment_count as integer)::integer as total_experiment_count,
            evidence_type::varchar as evidence_type,
            context_scope::varchar as context_scope,
            evidence_source::varchar as evidence_source,
            source_url::varchar as source_url,
            license_name::varchar as license_name,
            download_date::varchar as download_date
        from read_csv(
            '{_sql_path(summary_path)}',
            delim='\t',
            header=true,
            all_varchar=true,
            compression='gzip'
        )
        where nullif(trim(tf_gene), '') is not null
          and nullif(trim(target_gene), '') is not null
          and try_cast(supporting_experiment_count as integer) > 0
        """
    )
    connection.execute(
        "create index chip_atlas_tf_idx on chip_atlas_tf_target_summary(tf_gene)"
    )
    connection.execute(
        "create index chip_atlas_target_idx on chip_atlas_tf_target_summary(target_gene)"
    )
    connection.execute(
        """
        create or replace view chip_atlas_regulators as
        select
            target_gene as query_gene,
            tf_gene as regulator_tf,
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
            download_date
        from chip_atlas_tf_target_summary
        """
    )
    connection.execute(
        """
        create or replace view chip_atlas_targets as
        select
            tf_gene as query_gene,
            target_gene as regulated_gene,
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
            download_date
        from chip_atlas_tf_target_summary
        """
    )


def _build_subtype_views(connection: duckdb.DuckDBPyConnection) -> None:
    connection.execute(
        """
        create or replace view string_gene_neighbors_by_subtype as
        select
            query_presence.dataset,
            query_presence.subtype,
            neighbors.query_gene,
            neighbors.related_gene,
            neighbors.combined_score,
            neighbors.physical_combined_score,
            neighbors.protein_pair_count,
            neighbors.physical_protein_pair_count,
            neighbors.has_physical_support,
            neighbors.evidence_source,
            neighbors.source_version,
            query_presence.valid_value_count as query_gene_valid_value_count,
            related_presence.valid_value_count as related_gene_valid_value_count
        from string_gene_neighbors neighbors
        join patient_subtype_gene_presence query_presence
          on query_presence.gene_symbol = neighbors.query_gene
        join patient_subtype_gene_presence related_presence
          on related_presence.dataset = query_presence.dataset
         and related_presence.subtype = query_presence.subtype
         and related_presence.gene_symbol = neighbors.related_gene
        """
    )
    connection.execute(
        """
        create or replace view knocktf_regulators_by_subtype as
        select
            target_presence.dataset,
            target_presence.subtype,
            regulators.query_gene,
            regulators.regulator_tf,
            regulators.evidence_count,
            regulators.experiment_count,
            regulators.best_corrected_p,
            regulators.best_p_value,
            regulators.best_rank,
            regulators.mean_log2fc,
            regulators.max_abs_log2fc,
            regulators.up_count,
            regulators.down_count,
            regulators.neutral_count,
            regulators.evidence_source,
            target_presence.valid_value_count as target_gene_valid_value_count,
            tf_presence.valid_value_count as tf_valid_value_count
        from knocktf_regulators regulators
        join patient_subtype_gene_presence target_presence
          on target_presence.gene_symbol = regulators.query_gene
        join patient_subtype_gene_presence tf_presence
          on tf_presence.dataset = target_presence.dataset
         and tf_presence.subtype = target_presence.subtype
         and tf_presence.gene_symbol = regulators.regulator_tf
        """
    )
    connection.execute(
        """
        create or replace view knocktf_targets_by_subtype as
        select
            tf_presence.dataset,
            tf_presence.subtype,
            targets.query_gene,
            targets.regulated_gene,
            targets.evidence_count,
            targets.experiment_count,
            targets.best_corrected_p,
            targets.best_p_value,
            targets.best_rank,
            targets.mean_log2fc,
            targets.max_abs_log2fc,
            targets.up_count,
            targets.down_count,
            targets.neutral_count,
            targets.evidence_source,
            tf_presence.valid_value_count as tf_valid_value_count,
            target_presence.valid_value_count as target_gene_valid_value_count
        from knocktf_targets targets
        join patient_subtype_gene_presence tf_presence
          on tf_presence.gene_symbol = targets.query_gene
        join patient_subtype_gene_presence target_presence
          on target_presence.dataset = tf_presence.dataset
         and target_presence.subtype = tf_presence.subtype
         and target_presence.gene_symbol = targets.regulated_gene
        """
    )
    connection.execute(
        """
        create or replace view chip_atlas_regulators_by_subtype as
        select
            target_presence.dataset,
            target_presence.subtype,
            regulators.query_gene,
            regulators.regulator_tf,
            regulators.genome_build,
            regulators.tss_window_kb,
            regulators.source_average_score,
            regulators.mean_positive_binding_score,
            regulators.max_binding_score,
            regulators.supporting_experiment_count,
            regulators.total_experiment_count,
            regulators.evidence_type,
            regulators.context_scope,
            regulators.evidence_source,
            regulators.source_url,
            regulators.license_name,
            regulators.download_date,
            target_presence.valid_value_count as target_gene_valid_value_count,
            tf_presence.valid_value_count as tf_valid_value_count
        from chip_atlas_regulators regulators
        join patient_subtype_gene_presence target_presence
          on target_presence.gene_symbol = regulators.query_gene
        join patient_subtype_gene_presence tf_presence
          on tf_presence.dataset = target_presence.dataset
         and tf_presence.subtype = target_presence.subtype
         and tf_presence.gene_symbol = regulators.regulator_tf
        """
    )
    connection.execute(
        """
        create or replace view chip_atlas_targets_by_subtype as
        select
            tf_presence.dataset,
            tf_presence.subtype,
            targets.query_gene,
            targets.regulated_gene,
            targets.genome_build,
            targets.tss_window_kb,
            targets.source_average_score,
            targets.mean_positive_binding_score,
            targets.max_binding_score,
            targets.supporting_experiment_count,
            targets.total_experiment_count,
            targets.evidence_type,
            targets.context_scope,
            targets.evidence_source,
            targets.source_url,
            targets.license_name,
            targets.download_date,
            tf_presence.valid_value_count as tf_valid_value_count,
            target_presence.valid_value_count as target_gene_valid_value_count
        from chip_atlas_targets targets
        join patient_subtype_gene_presence tf_presence
          on tf_presence.gene_symbol = targets.query_gene
        join patient_subtype_gene_presence target_presence
          on target_presence.dataset = tf_presence.dataset
         and target_presence.subtype = tf_presence.subtype
         and target_presence.gene_symbol = targets.regulated_gene
        """
    )
    connection.execute(
        """
        create or replace view rna_rna_interactions_by_subtype as
        select
            query_presence.dataset,
            query_presence.subtype,
            neighbors.query_gene,
            neighbors.related_gene,
            neighbors.query_category,
            neighbors.related_category,
            neighbors.evidence_count,
            neighbors.source_count,
            neighbors.max_score,
            neighbors.mean_score,
            neighbors.evidence_sources,
            neighbors.evidence_summary,
            query_presence.valid_value_count as query_gene_valid_value_count,
            related_presence.valid_value_count as related_gene_valid_value_count
        from rna_rna_neighbors neighbors
        join patient_subtype_gene_presence query_presence
          on query_presence.gene_symbol = neighbors.query_gene
        left join patient_subtype_gene_presence related_presence
          on related_presence.dataset = query_presence.dataset
         and related_presence.subtype = query_presence.subtype
         and related_presence.gene_symbol = neighbors.related_gene
        """
    )
    connection.execute(
        """
        create or replace view rna_protein_interactions_by_subtype as
        select
            query_presence.dataset,
            query_presence.subtype,
            interactions.rna_symbol as query_gene,
            interactions.protein_gene,
            interactions.rna_category,
            interactions.protein_category,
            interactions.evidence_count,
            interactions.source_count,
            interactions.max_score,
            interactions.mean_score,
            interactions.evidence_sources,
            interactions.evidence_summary,
            query_presence.valid_value_count as query_gene_valid_value_count,
            protein_presence.valid_value_count as protein_gene_valid_value_count
        from rna_protein_interactions interactions
        join patient_subtype_gene_presence query_presence
          on query_presence.gene_symbol = interactions.rna_symbol
        left join patient_subtype_gene_presence protein_presence
          on protein_presence.dataset = query_presence.dataset
         and protein_presence.subtype = query_presence.subtype
         and protein_presence.gene_symbol = interactions.protein_gene
        """
    )
    connection.execute(
        """
        create or replace view protein_rna_interactions_by_subtype as
        select
            protein_presence.dataset,
            protein_presence.subtype,
            interactions.protein_gene as query_gene,
            interactions.rna_symbol,
            interactions.protein_category,
            interactions.rna_category,
            interactions.evidence_count,
            interactions.source_count,
            interactions.max_score,
            interactions.mean_score,
            interactions.evidence_sources,
            interactions.evidence_summary,
            protein_presence.valid_value_count as protein_gene_valid_value_count,
            rna_presence.valid_value_count as rna_gene_valid_value_count
        from rna_protein_interactions interactions
        join patient_subtype_protein_gene_presence protein_presence
          on protein_presence.gene_symbol = interactions.protein_gene
        left join patient_subtype_gene_presence rna_presence
          on rna_presence.dataset = protein_presence.dataset
         and rna_presence.subtype = protein_presence.subtype
         and rna_presence.gene_symbol = interactions.rna_symbol
        """
    )
    connection.execute(
        """
        create or replace view protein_protein_interactions_by_subtype as
        select
            query_presence.dataset,
            query_presence.subtype,
            neighbors.query_gene,
            neighbors.related_gene,
            neighbors.interaction_score,
            neighbors.physical_score,
            neighbors.evidence_count,
            neighbors.support_type,
            neighbors.evidence_source,
            neighbors.source_version,
            neighbors.evidence_summary,
            query_presence.valid_value_count as query_protein_valid_value_count,
            related_presence.valid_value_count as related_protein_valid_value_count
        from protein_protein_neighbors neighbors
        join patient_subtype_protein_gene_presence query_presence
          on query_presence.gene_symbol = neighbors.query_gene
        join patient_subtype_protein_gene_presence related_presence
          on related_presence.dataset = query_presence.dataset
         and related_presence.subtype = query_presence.subtype
         and related_presence.gene_symbol = neighbors.related_gene
        """
    )


def _write_metadata(connection: duckdb.DuckDBPyConnection, db_path: Path) -> None:
    summary = {
        "database": str(db_path),
        "notes": [
            "Pathway membership, STRING, KnockTF, and ChIP-Atlas are source-level biological evidence tables, not subtype-specific observations.",
            "Subtype views only restrict rows to genes measured in the selected breast-cancer dataset/subtype context.",
            "ChIP-Atlas rows summarize positive ChIP binding scores within hg38 TSS +/-5 kb for source-indexed Target Genes antigens (TFs and others); binding does not establish regulatory direction or subtype specificity.",
            "Pathway activity summaries are cohort/subtype summaries of precomputed pathway score matrices.",
            "Protein pathway activity summaries are TCGA-only cohort/subtype summaries from Signaling_pathway_Protein.csv.",
            "CCLE gene-drug activity rows are precomputed Pearson correlations between gene expression and PRISM 20Q2 secondary-screen drug AUC within All or heuristic cell-line subtype contexts.",
            "For CCLE gene-drug activity, negative r means higher gene expression is associated with lower AUC and is interpreted as a sensitivity association; positive r is interpreted as a resistance association.",
            f"CCLE gene-drug activity rows require pairwise n >= {CCLE_MIN_PAIRWISE_N}; support_tier marks n < 10 as sparse or very_sparse.",
            f"DepMap dependency rows use CRISPR Chronos scores; lower scores indicate stronger dependency, with <= {DEPMAP_DEPENDENCY_THRESHOLD} marked as dependency and <= {DEPMAP_STRONG_DEPENDENCY_THRESHOLD} marked as strong_dependency.",
            "RNA-RNA and RNA-protein interaction tables integrate RNAInter, ENCORI/starBase, and NPInter human interaction exports.",
            "Protein-protein interaction lookup combines STRING functional/physical scores with human IntAct experimental protein-protein interactions.",
            "CytoSig rows are generic human consensus cytokine perturbation signatures exposed as an OmniPath/pypath annotation resource; they are not breast-cancer-subtype-specific observations, experiment-level dose/time records, or p-values.",
            "Patient expression and pathway correlations should still be computed per input gene and subtype at query time unless a capped top-k correlation cache is built separately.",
        ],
        "tables": {
            "patient_subtype_context": connection.execute(
                "select count(*) from patient_subtype_context"
            ).fetchone()[0],
            "patient_subtype_gene_presence": connection.execute(
                "select count(*) from patient_subtype_gene_presence"
            ).fetchone()[0],
            "patient_subtype_protein_context": connection.execute(
                "select count(*) from patient_subtype_protein_context"
            ).fetchone()[0],
            "patient_subtype_protein_gene_presence": connection.execute(
                "select count(*) from patient_subtype_protein_gene_presence"
            ).fetchone()[0],
            "string_protein_info": connection.execute(
                "select count(*) from string_protein_info"
            ).fetchone()[0],
            "string_gene_interactions": connection.execute(
                "select count(*) from string_gene_interactions"
            ).fetchone()[0],
            "knocktf_tf_target_summary": connection.execute(
                "select count(*) from knocktf_tf_target_summary"
            ).fetchone()[0],
            "chip_atlas_tf_target_summary": connection.execute(
                "select count(*) from chip_atlas_tf_target_summary"
            ).fetchone()[0],
            "pathway_catalog": connection.execute(
                "select count(*) from pathway_catalog"
            ).fetchone()[0],
            "pathway_gene_membership": connection.execute(
                "select count(*) from pathway_gene_membership"
            ).fetchone()[0],
            "patient_subtype_pathway_activity": connection.execute(
                "select count(*) from patient_subtype_pathway_activity"
            ).fetchone()[0],
            "patient_subtype_protein_pathway_activity": connection.execute(
                "select count(*) from patient_subtype_protein_pathway_activity"
            ).fetchone()[0],
            "ccle_cell_line_context": connection.execute(
                "select count(*) from ccle_cell_line_context"
            ).fetchone()[0],
            "ccle_subtype_context": connection.execute(
                "select count(*) from ccle_subtype_context"
            ).fetchone()[0],
            "ccle_gene_presence": connection.execute(
                "select count(*) from ccle_gene_presence"
            ).fetchone()[0],
            "ccle_drug_response_summary": connection.execute(
                "select count(*) from ccle_drug_response_summary"
            ).fetchone()[0],
            "ccle_gene_drug_activity": connection.execute(
                "select count(*) from ccle_gene_drug_activity"
            ).fetchone()[0],
            "depmap_dependency_cell_line_context": connection.execute(
                "select count(*) from depmap_dependency_cell_line_context"
            ).fetchone()[0],
            "depmap_gene_dependency_score": connection.execute(
                "select count(*) from depmap_gene_dependency_score"
            ).fetchone()[0],
            "depmap_gene_dependency_summary": connection.execute(
                "select count(*) from depmap_gene_dependency_summary"
            ).fetchone()[0],
            "protein_gene_map": connection.execute(
                "select count(*) from protein_gene_map"
            ).fetchone()[0],
            "rna_rna_interactions": connection.execute(
                "select count(*) from rna_rna_interactions"
            ).fetchone()[0],
            "rna_protein_interactions": connection.execute(
                "select count(*) from rna_protein_interactions"
            ).fetchone()[0],
            "intact_protein_interactions": connection.execute(
                "select count(*) from intact_protein_interactions"
            ).fetchone()[0],
            "cytosig_cytokine_response": connection.execute(
                "select count(*) from cytosig_cytokine_response"
            ).fetchone()[0],
        },
        "views": [
            "gene_pathway_membership",
            "gene_pathway_membership_by_subtype",
            "gene_protein_pathway_membership_by_subtype",
            "pathway_member_genes_by_subtype",
            "ccle_gene_drug_activity_by_gene",
            "ccle_gene_drug_activity_by_drug",
            "depmap_dependency_by_gene",
            "string_gene_neighbors",
            "string_gene_neighbors_by_subtype",
            "knocktf_regulators",
            "knocktf_targets",
            "knocktf_regulators_by_subtype",
            "knocktf_targets_by_subtype",
            "chip_atlas_regulators",
            "chip_atlas_targets",
            "chip_atlas_regulators_by_subtype",
            "chip_atlas_targets_by_subtype",
            "rna_rna_neighbors",
            "rna_rna_interactions_by_subtype",
            "rna_protein_interactions_by_subtype",
            "protein_rna_interactions_by_subtype",
            "protein_protein_neighbors",
            "protein_protein_interactions_by_subtype",
        ],
    }
    metadata = pd.DataFrame(
        [
            {
                "key": "relationship_database_manifest",
                "value": json.dumps(summary, ensure_ascii=False, indent=2),
            }
        ]
    )
    connection.register("relationship_metadata_df", metadata)
    connection.execute(
        "create or replace table relationship_metadata as select * from relationship_metadata_df"
    )
    connection.unregister("relationship_metadata_df")


def build_relationship_database(output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    source_files = [
        settings.raw_data_paths["pathway_list_path"],
        settings.raw_data_paths["tcga_pathway_path"],
        settings.raw_data_paths["tcga_protein_pathway_path"],
        settings.raw_data_paths["metabric_pathway_path"],
        settings.raw_data_paths["ccle_expr_path"],
        settings.raw_data_paths["ccle_drug_path"],
        settings.raw_data_paths["ccle_cell_line_path"],
        settings.raw_data_paths["ccle_dependency_path"],
        settings.raw_data_paths["cytosig_signature_path"],
        settings.data_dir / "knockTF_data.csv",
        settings.data_dir / "chip_atlas" / "tf_target_summary.tsv.gz",
        settings.data_dir / "chip_atlas" / "manifest.json",
        settings.data_dir / "string" / f"{STRING_SPECIES}.protein.info.v{STRING_VERSION}.txt.gz",
        settings.data_dir / "string" / f"{STRING_SPECIES}.protein.links.v{STRING_VERSION}.txt.gz",
        settings.data_dir / "string" / f"{STRING_SPECIES}.protein.physical.links.v{STRING_VERSION}.txt.gz",
        settings.data_dir / "RNAInter_RR.txt",
        settings.data_dir / "RNAInter_RP.txt",
        settings.data_dir / "ENCORI_RR.txt",
        settings.data_dir / "ENCORI_RP.txt",
        settings.data_dir / "NPInter.txt",
        settings.data_dir / "IntAct.txt",
    ]
    _ensure_files(source_files)

    if output_path.exists():
        output_path.unlink()

    with duckdb.connect(str(output_path)) as connection:
        connection.execute("set threads to 4")
        _build_patient_subtype_tables(connection)
        _build_pathway_tables(connection)
        _build_ccle_tables(connection)
        _build_dependency_tables(connection)
        _build_string_tables(connection, settings.data_dir)
        _build_knocktf_tables(connection, settings.data_dir)
        _build_chip_atlas_tables(connection, settings.data_dir)
        _build_multiomics_interaction_tables(connection, settings.data_dir)
        _build_cytosig_tables(
            connection,
            settings.raw_data_paths["cytosig_signature_path"],
        )
        _build_subtype_views(connection)
        _write_metadata(connection, output_path)
        connection.execute("checkpoint")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Build a DuckDB relationship database for subtype-aware gene relationship search."
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=settings.processed_dir / "relationships.duckdb",
        help="Output DuckDB path. Defaults to artifacts/relationships.duckdb.",
    )
    args = parser.parse_args()
    build_relationship_database(args.output)
    print(f"Wrote relationship database to {args.output}")


if __name__ == "__main__":
    main()
