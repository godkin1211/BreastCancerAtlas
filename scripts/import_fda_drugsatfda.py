from __future__ import annotations

import argparse
import hashlib
import io
import json
import re
from datetime import date
from pathlib import Path
from zipfile import ZipFile

import pandas as pd


SOURCE_URL = "https://www.fda.gov/media/89850/download?attachment="
SOURCE_PAGE = "https://www.fda.gov/drugs/drug-approvals-and-databases/drugsfda-data-files"
SALT_SUFFIXES = {
    "ACETATE",
    "BESYLATE",
    "BROMIDE",
    "CALCIUM",
    "CHLORIDE",
    "CITRATE",
    "FUMARATE",
    "HYDROBROMIDE",
    "HYDROCHLORIDE",
    "LACTATE",
    "MALEATE",
    "MESYLATE",
    "POTASSIUM",
    "PHOSPHATE",
    "SODIUM",
    "SUCCINATE",
    "SULFATE",
    "TARTRATE",
}


def _read_table(archive: ZipFile, member: str) -> pd.DataFrame:
    payload = archive.read(member)
    return pd.read_csv(io.BytesIO(payload), sep="\t", dtype=str, encoding="cp1252").fillna("")


def _normalize(value: str) -> str:
    value = re.sub(r"\s*\(PRISM:[^)]+\)\s*$", "", str(value), flags=re.IGNORECASE)
    value = re.sub(r"\s*\(CTRP:[^)]+\)\s*$", "", value, flags=re.IGNORECASE)
    return re.sub(r"[^A-Z0-9]+", "", value.upper())


def _base_ingredient(value: str) -> str | None:
    tokens = str(value).strip().upper().split()
    if len(tokens) < 2 or tokens[-1] not in SALT_SUFFIXES:
        return None
    return " ".join(tokens[:-1]).strip() or None


def build_approval_table(zip_path: Path) -> tuple[pd.DataFrame, dict]:
    with ZipFile(zip_path) as archive:
        products = _read_table(archive, "Products.txt")
        statuses = _read_table(archive, "MarketingStatus.txt")
        status_lookup = _read_table(archive, "MarketingStatus_Lookup.txt")
        applications = _read_table(archive, "Applications.txt")
        snapshot_date = max(
            date(*info.date_time[:3]).isoformat()
            for info in archive.infolist()
            if not info.is_dir()
        )

    statuses = statuses.merge(status_lookup, on="MarketingStatusID", how="left")
    products = products.merge(statuses, on=["ApplNo", "ProductNo"], how="left")
    products = products.merge(applications[["ApplNo", "ApplType", "SponsorName"]], on="ApplNo", how="left")
    products["MarketingStatusDescription"] = products["MarketingStatusDescription"].fillna("")
    # A tentative approval is not a final FDA approval. Other Drugs@FDA product
    # rows include currently marketed or historically approved products.
    products = products.loc[
        ~products["MarketingStatusDescription"].str.contains("Tentative Approval", case=False, na=False)
    ].copy()

    rows: list[dict[str, str]] = []
    for record in products.to_dict(orient="records"):
        terms: list[tuple[str, str]] = [(record.get("DrugName", ""), "brand_name")]
        ingredients = [term.strip() for term in re.split(r"[;]", record.get("ActiveIngredient", "")) if term.strip()]
        terms.extend((term, "active_ingredient") for term in ingredients)
        if len(ingredients) == 1:
            base_ingredient = _base_ingredient(ingredients[0])
            if base_ingredient:
                terms.append((base_ingredient, "active_ingredient_base"))
        for term, match_basis in terms:
            display = str(term).strip()
            normalized = _normalize(display)
            if not normalized:
                continue
            rows.append(
                {
                    "normalized_name": normalized,
                    "matched_term": display,
                    "match_basis": match_basis,
                    "drug_name": str(record.get("DrugName", "")).strip(),
                    "active_ingredient": str(record.get("ActiveIngredient", "")).strip(),
                    "application_number": str(record.get("ApplNo", "")).strip(),
                    "application_type": str(record.get("ApplType", "")).strip(),
                    "sponsor_name": str(record.get("SponsorName", "")).strip(),
                    "marketing_status": str(record.get("MarketingStatusDescription", "")).strip(),
                    "source": "FDA Drugs@FDA",
                    "source_url": SOURCE_PAGE,
                    "snapshot_date": snapshot_date,
                }
            )

    frame = pd.DataFrame(rows).drop_duplicates().sort_values(
        ["normalized_name", "match_basis", "application_number", "drug_name"]
    )
    manifest = {
        "source": "FDA Drugs@FDA",
        "source_page": SOURCE_PAGE,
        "download_url": SOURCE_URL,
        "snapshot_date": snapshot_date,
        "source_zip": str(zip_path),
        "source_zip_sha256": hashlib.sha256(zip_path.read_bytes()).hexdigest(),
        "matched_term_rows": int(frame.shape[0]),
        "normalized_term_count": int(frame["normalized_name"].nunique()),
        "application_count": int(frame["application_number"].nunique()),
        "interpretation": (
            "An exact normalized brand-name, active-ingredient, or explicitly derived salt-free base-ingredient "
            "match verifies that the term occurs in Drugs@FDA. Absence is reported as not verified, not as "
            "proof that a product is unapproved."
        ),
    }
    return frame, manifest


def main() -> None:
    parser = argparse.ArgumentParser(description="Build an FDA Drugs@FDA exact-name approval lookup.")
    parser.add_argument("--input-zip", type=Path, required=True)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("artifacts/parquet/fda_drug_approvals.parquet"),
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("artifacts/fda_drugsatfda_manifest.json"),
    )
    args = parser.parse_args()
    frame, manifest = build_approval_table(args.input_zip)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.manifest.parent.mkdir(parents=True, exist_ok=True)
    frame.to_parquet(args.output, index=False)
    args.manifest.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
