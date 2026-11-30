from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import pandas as pd


DATASET_MEMBERS = {
    "TCGA": "data_mutations_TCGA.txt",
    "METABRIC": "data_mutations_METABRIC.txt",
}

SOURCE_COLUMNS = [
    "Hugo_Symbol",
    "Tumor_Sample_Barcode",
    "Consequence",
    "Variant_Classification",
    "Variant_Type",
    "HGVSc",
    "HGVSp",
    "HGVSp_Short",
]

VARIANT_CATEGORY_MAP = {
    "MISSENSE_MUTATION": "Missense mutation",
    "NONSENSE_MUTATION": "Nonsense mutation",
    "FRAME_SHIFT_DEL": "Frameshift mutation",
    "FRAME_SHIFT_INS": "Frameshift mutation",
    "SPLICE_SITE": "Splice-site mutation",
    "SPLICE_REGION": "Splice-region variant",
    "IN_FRAME_DEL": "In-frame indel",
    "IN_FRAME_INS": "In-frame indel",
    "SILENT": "Silent mutation",
    "3'UTR": "UTR / non-coding variant",
    "5'UTR": "UTR / non-coding variant",
    "INTRON": "UTR / non-coding variant",
    "RNA": "UTR / non-coding variant",
}

LOSS_OF_FUNCTION_CATEGORIES = {
    "Nonsense mutation",
    "Frameshift mutation",
    "Splice-site mutation",
}

OTHER_PROTEIN_ALTERING_CATEGORIES = {
    "Missense mutation",
    "In-frame indel",
}

NON_PROTEIN_ALTERING_CATEGORIES = {
    "Silent mutation",
    "UTR / non-coding variant",
}


def _member_for_dataset(archive: ZipFile, dataset: str) -> str:
    suffix = DATASET_MEMBERS[dataset]
    matches = [name for name in archive.namelist() if name.endswith(suffix)]
    if len(matches) != 1:
        raise ValueError(
            f"Expected exactly one {suffix} member in the archive; found {len(matches)}."
        )
    return matches[0]


def _normalize_sample_id(dataset: str, value: object) -> str:
    sample_id = str(value).strip().upper().replace(".", "-")
    return sample_id[:12] if dataset == "TCGA" else sample_id


def _variant_category(value: object) -> str:
    key = str(value).strip().upper()
    return VARIANT_CATEGORY_MAP.get(key, "Other / unclassified variant")


def _functional_effect(category: str) -> str:
    if category in LOSS_OF_FUNCTION_CATEGORIES:
        return "Predicted loss-of-function"
    if category in OTHER_PROTEIN_ALTERING_CATEGORIES:
        return "Other predicted protein-altering"
    if category in NON_PROTEIN_ALTERING_CATEGORIES:
        return "Non-protein-altering"
    return "Uncertain functional effect"


def _read_tp53_events(archive: ZipFile, dataset: str) -> pd.DataFrame:
    chunks: list[pd.DataFrame] = []
    with archive.open(_member_for_dataset(archive, dataset)) as handle:
        for chunk in pd.read_csv(
            handle,
            sep="\t",
            comment="#",
            dtype=str,
            usecols=SOURCE_COLUMNS,
            chunksize=50_000,
            low_memory=False,
        ):
            chunks.append(chunk.loc[chunk["Hugo_Symbol"].eq("TP53")].copy())
    if not chunks:
        return pd.DataFrame(columns=SOURCE_COLUMNS)
    return pd.concat(chunks, ignore_index=True)


def build_tp53_event_table(zip_path: Path) -> pd.DataFrame:
    dataset_frames: list[pd.DataFrame] = []
    with ZipFile(zip_path) as archive:
        for dataset in DATASET_MEMBERS:
            frame = _read_tp53_events(archive, dataset)
            frame.insert(0, "dataset", dataset)
            frame.insert(
                1,
                "sample_id",
                frame["Tumor_Sample_Barcode"].map(
                    lambda value: _normalize_sample_id(dataset, value)
                ),
            )
            frame["variant_category"] = frame["Variant_Classification"].map(
                _variant_category
            )
            frame["functional_effect"] = frame["variant_category"].map(
                _functional_effect
            )
            frame["predicted_protein_altering"] = frame["variant_category"].isin(
                LOSS_OF_FUNCTION_CATEGORIES | OTHER_PROTEIN_ALTERING_CATEGORIES
            )
            dataset_frames.append(frame)

    events = pd.concat(dataset_frames, ignore_index=True)
    events = events.rename(
        columns={
            "Hugo_Symbol": "gene_symbol",
            "Tumor_Sample_Barcode": "tumor_sample_barcode",
            "Variant_Classification": "variant_classification",
            "Variant_Type": "source_variant_type",
            "Consequence": "consequence",
            "HGVSc": "hgvsc",
            "HGVSp": "hgvsp",
            "HGVSp_Short": "hgvsp_short",
        }
    )
    return events.sort_values(
        ["dataset", "sample_id", "variant_category", "hgvsp_short"],
        na_position="last",
    ).reset_index(drop=True)


def _manifest(
    events: pd.DataFrame,
    *,
    zip_path: Path,
    clinical_root: Path,
) -> dict:
    datasets: dict[str, dict[str, object]] = {}
    for dataset in DATASET_MEMBERS:
        subset = events.loc[events["dataset"].eq(dataset)]
        clinical_path = clinical_root / f"{dataset.lower()}_clinical.parquet"
        clinical = pd.read_parquet(clinical_path) if clinical_path.exists() else pd.DataFrame()
        clinical_ids = set(clinical.index.astype(str))
        matched = subset.loc[subset["sample_id"].isin(clinical_ids)]
        detailed_mutant_ids: set[str] = set()
        expected_mutant_ids: set[str] = set()
        if not clinical.empty and "TP53" in clinical.columns:
            expected_mutant_ids = set(
                clinical.index[clinical["TP53"].astype(str).str.upper().eq("MUT")].astype(str)
            )
            detailed_mutant_ids = set(matched["sample_id"]) & expected_mutant_ids
        datasets[dataset] = {
            "event_count": int(subset.shape[0]),
            "sample_count": int(subset["sample_id"].nunique()),
            "matched_runtime_sample_count": int(matched["sample_id"].nunique()),
            "runtime_mutated_sample_count": len(expected_mutant_ids),
            "runtime_mutated_samples_with_variant_detail": len(detailed_mutant_ids),
            "variant_category_counts": {
                str(key): int(value)
                for key, value in subset["variant_category"].value_counts().items()
            },
        }

    return {
        "source": "20260820 TCGA/METABRIC cBioPortal mutation exports",
        "source_archive": str(zip_path),
        "source_archive_sha256": hashlib.sha256(zip_path.read_bytes()).hexdigest(),
        "gene": "TP53",
        "genome_build": "GRCh37",
        "event_count": int(events.shape[0]),
        "sample_count": int(events[["dataset", "sample_id"]].drop_duplicates().shape[0]),
        "datasets": datasets,
        "classification_policy": {
            "variant_category_source": "Variant_Classification, grouped into patient-facing consequence classes",
            "predicted_loss_of_function": sorted(LOSS_OF_FUNCTION_CATEGORIES),
            "other_predicted_protein_altering": sorted(
                OTHER_PROTEIN_ALTERING_CATEGORIES
            ),
            "non_protein_altering": sorted(NON_PROTEIN_ALTERING_CATEGORIES),
            "guardrail": (
                "Functional-effect labels are consequence-based predictions for filtering. "
                "They are not experimental functional assays, pathogenicity classifications, "
                "or clinical actionability calls."
            ),
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Extract and normalize TP53 mutation events from the 20260820 source bundle."
    )
    parser.add_argument(
        "--input-zip",
        type=Path,
        default=Path(
            "data/20260820_TCGA_METABRIC_CCLE-20260831T151946Z-1-001.zip"
        ),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("artifacts/parquet/tp53_variant_events.parquet"),
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("artifacts/tp53_mutation_manifest.json"),
    )
    parser.add_argument(
        "--clinical-root",
        type=Path,
        default=Path("artifacts/parquet"),
    )
    args = parser.parse_args()

    events = build_tp53_event_table(args.input_zip)
    manifest = _manifest(
        events,
        zip_path=args.input_zip,
        clinical_root=args.clinical_root,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.manifest.parent.mkdir(parents=True, exist_ok=True)
    events.to_parquet(args.output, index=False)
    args.manifest.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
