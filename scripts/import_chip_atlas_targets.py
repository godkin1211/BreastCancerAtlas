from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
from dataclasses import dataclass
from datetime import date
from pathlib import Path
import tempfile
import time
from typing import BinaryIO, Iterable, Iterator
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

from app.core.config import settings


CHIP_ATLAS_INDEX_URL = "https://chip-atlas.org/data/target_genes_analysis.json"
CHIP_ATLAS_DATA_BASE_URL = "https://chip-atlas.dbcls.jp/data"
CHIP_ATLAS_SOURCE_URL = "https://chip-atlas.org/target_genes"
CHIP_ATLAS_LICENSE = "CC-BY-4.0"
DEFAULT_GENOME_BUILD = "hg38"
DEFAULT_TSS_WINDOW_KB = 5
DEFAULT_TIMEOUT_SECONDS = 120
DEFAULT_DOWNLOAD_ATTEMPTS = 3
OUTPUT_COLUMNS = [
    "tf_gene",
    "target_gene",
    "genome_build",
    "tss_window_kb",
    "source_average_score",
    "mean_positive_binding_score",
    "max_binding_score",
    "supporting_experiment_count",
    "total_experiment_count",
    "evidence_type",
    "context_scope",
    "evidence_source",
    "source_url",
    "license_name",
    "download_date",
]


@dataclass(frozen=True, slots=True)
class ParsedTargetFile:
    rows: list[dict[str, object]]
    source_sha256: str
    source_byte_count: int
    total_experiment_count: int


def _positive_number(value: str) -> float | None:
    try:
        numeric = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(numeric) or numeric <= 0:
        return None
    return numeric


def _read_hashed_lines(stream: BinaryIO) -> Iterator[tuple[bytes, hashlib._Hash]]:
    digest = hashlib.sha256()
    for line in stream:
        digest.update(line)
        yield line, digest


def parse_target_tsv(
    stream: BinaryIO,
    *,
    antigen: str,
    genome_build: str,
    tss_window_kb: int,
    source_url: str,
    download_date: str,
) -> ParsedTargetFile:
    """Normalize one ChIP-Atlas wide target TSV without retaining SRX columns.

    ChIP-Atlas appends a STRING column to these files. The parser intentionally
    excludes that column so existing STRING evidence is not counted twice.
    """

    line_iterator = _read_hashed_lines(stream)
    try:
        header_bytes, digest = next(line_iterator)
    except StopIteration as exc:
        raise ValueError(f"ChIP-Atlas target file is empty for {antigen}") from exc

    source_byte_count = len(header_bytes)
    header = header_bytes.decode("utf-8-sig").rstrip("\r\n").split("\t")
    if len(header) < 3 or header[0] != "Target_genes":
        raise ValueError(f"Unexpected ChIP-Atlas header for {antigen}: {header[:3]}")

    average_index = next(
        (index for index, value in enumerate(header) if value.endswith("|Average")),
        None,
    )
    if average_index is None:
        raise ValueError(f"Missing Average column in ChIP-Atlas target file for {antigen}")

    experiment_indexes = [
        index
        for index, value in enumerate(header)
        if index not in {0, average_index}
        and value.upper() != "STRING"
        and (value.upper().startswith("SRX") or value.upper().startswith("ERX") or value.upper().startswith("DRX"))
    ]
    if not experiment_indexes:
        raise ValueError(f"No experiment columns in ChIP-Atlas target file for {antigen}")

    normalized_antigen = antigen.strip().upper()
    rows: list[dict[str, object]] = []
    for line_bytes, digest in line_iterator:
        source_byte_count += len(line_bytes)
        if not line_bytes.strip():
            continue
        fields = line_bytes.decode("utf-8").rstrip("\r\n").split("\t")
        if len(fields) < len(header):
            fields.extend([""] * (len(header) - len(fields)))
        target_gene = fields[0].strip().upper()
        if not target_gene:
            continue

        positive_scores = [
            score
            for index in experiment_indexes
            if index < len(fields)
            for score in [_positive_number(fields[index])]
            if score is not None
        ]
        if not positive_scores:
            continue

        source_average_score = _positive_number(fields[average_index])
        rows.append(
            {
                "tf_gene": normalized_antigen,
                "target_gene": target_gene,
                "genome_build": genome_build,
                "tss_window_kb": tss_window_kb,
                "source_average_score": source_average_score,
                "mean_positive_binding_score": sum(positive_scores) / len(positive_scores),
                "max_binding_score": max(positive_scores),
                "supporting_experiment_count": len(positive_scores),
                "total_experiment_count": len(experiment_indexes),
                "evidence_type": "chip_binding_near_tss",
                "context_scope": "generic_human",
                "evidence_source": "ChIP-Atlas",
                "source_url": source_url,
                "license_name": CHIP_ATLAS_LICENSE,
                "download_date": download_date,
            }
        )

    return ParsedTargetFile(
        rows=rows,
        source_sha256=digest.hexdigest(),
        source_byte_count=source_byte_count,
        total_experiment_count=len(experiment_indexes),
    )


def _request(
    url: str,
    *,
    timeout: int,
    attempts: int = DEFAULT_DOWNLOAD_ATTEMPTS,
) -> BinaryIO:
    request = Request(url, headers={"User-Agent": "BreastCancerAtlas/1.0"})
    last_error: Exception | None = None
    for attempt in range(1, max(attempts, 1) + 1):
        try:
            return urlopen(request, timeout=timeout)
        except (HTTPError, URLError, TimeoutError) as exc:
            last_error = exc
            if attempt < attempts:
                time.sleep(min(2 ** (attempt - 1), 4))
    raise RuntimeError(f"Unable to download ChIP-Atlas source {url}: {last_error}") from last_error


def fetch_available_antigens(*, index_url: str, genome_build: str, timeout: int) -> set[str]:
    with _request(index_url, timeout=timeout) as response:
        payload = json.load(response)
    antigens = payload.get(genome_build)
    if not isinstance(antigens, list):
        raise RuntimeError(f"ChIP-Atlas index does not contain genome build {genome_build}")
    return {str(antigen).strip().upper() for antigen in antigens if str(antigen).strip()}


def load_antigens(path: Path) -> list[str]:
    antigens: list[str] = []
    seen: set[str] = set()
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        antigen = raw_line.partition("#")[0].strip().upper()
        if not antigen or antigen in seen:
            continue
        seen.add(antigen)
        antigens.append(antigen)
    if not antigens:
        raise ValueError(f"No antigens were found in {path}")
    return antigens


def _format_value(value: object) -> object:
    if value is None:
        return ""
    if isinstance(value, float):
        return f"{value:.6f}"
    return value


def import_chip_atlas_targets(
    *,
    antigens: Iterable[str],
    output_path: Path,
    manifest_path: Path,
    genome_build: str,
    tss_window_kb: int,
    index_url: str = CHIP_ATLAS_INDEX_URL,
    data_base_url: str = CHIP_ATLAS_DATA_BASE_URL,
    timeout: int = DEFAULT_TIMEOUT_SECONDS,
    download_date: str | None = None,
) -> dict[str, object]:
    requested_antigens = list(dict.fromkeys(str(item).strip().upper() for item in antigens if str(item).strip()))
    if not requested_antigens:
        raise ValueError("At least one ChIP-Atlas antigen is required")
    if tss_window_kb not in {1, 5, 10}:
        raise ValueError("ChIP-Atlas TSS window must be 1, 5, or 10 kb")

    available_antigens = fetch_available_antigens(
        index_url=index_url,
        genome_build=genome_build,
        timeout=timeout,
    )
    unavailable = [antigen for antigen in requested_antigens if antigen not in available_antigens]
    if unavailable:
        raise ValueError(
            f"ChIP-Atlas has no {genome_build} target file for: {', '.join(unavailable)}"
        )

    effective_download_date = download_date or date.today().isoformat()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    temporary_fd, temporary_name = tempfile.mkstemp(
        prefix=f".{output_path.name}.",
        suffix=".tmp",
        dir=output_path.parent,
    )
    os.close(temporary_fd)
    temporary_path = Path(temporary_name)

    antigen_manifest: list[dict[str, object]] = []
    total_rows = 0
    try:
        with gzip.open(temporary_path, "wt", encoding="utf-8", newline="") as output_handle:
            writer = csv.DictWriter(output_handle, fieldnames=OUTPUT_COLUMNS, delimiter="\t")
            writer.writeheader()
            for antigen in requested_antigens:
                source_url = (
                    f"{data_base_url.rstrip('/')}/{genome_build}/target/"
                    f"{antigen}.{tss_window_kb}.tsv"
                )
                print(f"Downloading ChIP-Atlas {antigen} ({genome_build}, TSS ±{tss_window_kb} kb)...", flush=True)
                with _request(source_url, timeout=timeout) as response:
                    parsed = parse_target_tsv(
                        response,
                        antigen=antigen,
                        genome_build=genome_build,
                        tss_window_kb=tss_window_kb,
                        source_url=source_url,
                        download_date=effective_download_date,
                    )
                for row in parsed.rows:
                    writer.writerow({key: _format_value(row[key]) for key in OUTPUT_COLUMNS})
                total_rows += len(parsed.rows)
                antigen_manifest.append(
                    {
                        "antigen": antigen,
                        "source_url": source_url,
                        "source_sha256": parsed.source_sha256,
                        "source_byte_count": parsed.source_byte_count,
                        "target_row_count": len(parsed.rows),
                        "total_experiment_count": parsed.total_experiment_count,
                    }
                )
                print(f"  retained {len(parsed.rows):,} ChIP-supported targets", flush=True)
        temporary_path.replace(output_path)
    except Exception:
        temporary_path.unlink(missing_ok=True)
        raise

    manifest = {
        "source_name": "ChIP-Atlas Target Genes",
        "source_url": CHIP_ATLAS_SOURCE_URL,
        "source_index_url": index_url,
        "license": CHIP_ATLAS_LICENSE,
        "download_date": effective_download_date,
        "genome_build": genome_build,
        "tss_window_kb": tss_window_kb,
        "antigen_count": len(requested_antigens),
        "target_row_count": total_rows,
        "processing_summary": (
            "Retained ChIP-supported TF-target rows and summarized positive SRX/ERX/DRX binding scores. "
            "The ChIP-Atlas STRING column was excluded to avoid duplicate STRING evidence."
        ),
        "output_file": output_path.name,
        "output_sha256": hashlib.sha256(output_path.read_bytes()).hexdigest(),
        "antigens": antigen_manifest,
    }
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Download and normalize ChIP-Atlas TF target-gene summaries."
    )
    parser.add_argument("--antigens-file", type=Path, help="Explicit subset only; default imports all available hg38 antigens.")
    parser.add_argument("--antigen", action="append", default=[], help="Additional antigen; may be repeated.")
    parser.add_argument("--genome-build", default=DEFAULT_GENOME_BUILD)
    parser.add_argument("--tss-window-kb", type=int, default=DEFAULT_TSS_WINDOW_KB, choices=[1, 5, 10])
    parser.add_argument(
        "--output",
        type=Path,
        default=settings.data_dir / "chip_atlas" / "tf_target_summary.tsv.gz",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=settings.data_dir / "chip_atlas" / "manifest.json",
    )
    parser.add_argument("--index-url", default=CHIP_ATLAS_INDEX_URL)
    parser.add_argument("--data-base-url", default=CHIP_ATLAS_DATA_BASE_URL)
    parser.add_argument("--timeout", type=int, default=DEFAULT_TIMEOUT_SECONDS)
    args = parser.parse_args()

    if args.antigens_file is None and not args.antigen:
        from scripts.expand_chip_atlas_targets import import_all
        if args.genome_build != "hg38" or args.tss_window_kb != 5:
            parser.error("Full-source import currently uses hg38 TSS +/-5 kb")
        import_all(args.output.parent)
        return
    antigens = load_antigens(args.antigens_file) if args.antigens_file else []
    antigens.extend(args.antigen)
    manifest = import_chip_atlas_targets(
        antigens=antigens,
        output_path=args.output,
        manifest_path=args.manifest,
        genome_build=args.genome_build,
        tss_window_kb=args.tss_window_kb,
        index_url=args.index_url,
        data_base_url=args.data_base_url,
        timeout=args.timeout,
    )
    print(
        f"Wrote {manifest['target_row_count']:,} ChIP-Atlas TF-target rows "
        f"for {manifest['antigen_count']} antigens to {args.output}",
        flush=True,
    )


if __name__ == "__main__":
    main()
