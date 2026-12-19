"""Download and inspect processed GEO Series Matrix files without guessing phenotypes."""
from __future__ import annotations

import csv
import gzip
import io
import re
from pathlib import Path
from typing import Any

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

GSE_RE = re.compile(r"^GSE(\d+)$", re.IGNORECASE)


def matrix_url(accession: str) -> str:
    match = GSE_RE.fullmatch(accession.strip())
    if not match:
        raise ValueError(
            f"Expected a GEO Series accession such as GSE12345, got {accession!r}"
        )
    digits = match.group(1)
    bucket = f"GSE{digits[:-3]}nnn" if len(digits) > 3 else "GSEnnn"
    canonical = f"GSE{digits}"
    return (
        f"https://ftp.ncbi.nlm.nih.gov/geo/series/{bucket}/{canonical}/"
        f"matrix/{canonical}_series_matrix.txt.gz"
    )


class GEOSeriesMatrixClient:
    def __init__(self, timeout: int = 180):
        self.timeout = timeout
        self.session = requests.Session()
        retry = Retry(
            total=3,
            backoff_factor=1,
            status_forcelist=[429, 500, 502, 503, 504],
            allowed_methods=["GET"],
        )
        self.session.mount("https://", HTTPAdapter(max_retries=retry))

    def download(self, accession: str, out_dir: str | Path) -> Path:
        url = matrix_url(accession)
        response = self.session.get(url, timeout=self.timeout)
        response.raise_for_status()
        payload = response.content
        try:
            with gzip.GzipFile(fileobj=io.BytesIO(payload)) as stream:
                stream.read(1)
        except (OSError, EOFError) as exc:
            raise ValueError(
                f"GEO response for {accession} is not a valid gzip matrix"
            ) from exc
        target = Path(out_dir) / f"{accession.upper()}_series_matrix.txt.gz"
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(payload)
        return target


def inspect_series_matrix(
    path: str | Path, accession: str | None = None
) -> dict[str, Any]:
    """Extract sample metadata and matrix dimensions; never infer biological groups."""
    source = Path(path)
    opener = gzip.open if source.suffix == ".gz" else open
    sample_fields: dict[str, list[str]] = {}
    table_started = False
    table_ended = False
    probe_count = 0
    expression_columns: int | None = None

    with opener(source, "rt", encoding="utf-8", errors="replace", newline="") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if line == "!series_matrix_table_begin":
                table_started = True
                reader = csv.reader(handle, delimiter="\t", quotechar='"')
                header = next(reader, [])
                expression_columns = max(0, len(header) - 1)
                for row in reader:
                    if row and row[0] == "!series_matrix_table_end":
                        table_ended = True
                        break
                    if row:
                        probe_count += 1
                break

            if line.startswith("!Sample_"):
                fields = next(
                    csv.reader([line], delimiter="\t", quotechar='"'), []
                )
                if fields:
                    key = fields[0].removeprefix("!Sample_")
                    field_key = key
                    suffix = 2
                    while field_key in sample_fields:
                        field_key = f"{key}_{suffix}"
                        suffix += 1
                    sample_fields[field_key] = fields[1:]

    sample_ids = sample_fields.get("geo_accession", [])
    samples = []
    for index, sample_id in enumerate(sample_ids):
        sample = {"geo_accession": sample_id}
        for key, values in sample_fields.items():
            if key != "geo_accession":
                sample[key] = values[index] if index < len(values) else ""
        samples.append(sample)

    return {
        "accession": (
            accession or source.name.split("_series_matrix", 1)[0]
        ).upper(),
        "source_file": source.name,
        "source_format": "GEO Series Matrix",
        "sample_count": len(sample_ids),
        "sample_metadata_fields": sorted(sample_fields),
        "samples": samples,
        "matrix_table_present": table_started,
        "matrix_table_end_found": table_ended,
        "probe_or_feature_rows": probe_count,
        "expression_sample_columns": expression_columns,
        "phenotype_labels_inferred": False,
        "interpretation_note": (
            "Sample titles, source names and characteristics are raw submitter metadata. "
            "No gray/pigmented/control/intervention group is assigned automatically. "
            "Confirm organism, tissue, phenotype and biological replicate structure manually."
        ),
    }
