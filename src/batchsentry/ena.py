"""Thin ENA client: run metadata and FASTQ head byte ranges. The only module that touches the network."""

from __future__ import annotations

import csv
import io
import time
import urllib.parse
import urllib.request

PORTAL = "https://www.ebi.ac.uk/ena/portal/api/filereport"
USER_AGENT = "batchsentry/0.1 (+https://github.com/omicsedgebio)"
RUN_FIELDS = [
    "run_accession",
    "study_accession",
    "sample_accession",
    "sample_alias",
    "sample_title",
    "experiment_title",
    "instrument_platform",
    "instrument_model",
    "library_layout",
    "library_strategy",
    "library_source",
    "read_count",
    "first_public",
    "fastq_ftp",
]
DEFAULT_HEAD_BYTES = 65536
POLITE_DELAY_S = 0.2  # spacing between requests to the archive


def _get(
    url: str, headers: dict | None = None, retries: int = 5, timeout: int = 60, max_bytes: int | None = None
) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, **(headers or {})})
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                # Hard cap: if a server ignores Range we still never read a whole FASTQ.
                return r.read(max_bytes) if max_bytes is not None else r.read()
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(min(30, 2 ** (attempt + 1)))
    raise RuntimeError("unreachable")


def run_metadata(accession: str, limit: int = 0) -> list[dict[str, str]]:
    """Run-level metadata for a study, sample or run accession (ENA portal filereport)."""
    q = urllib.parse.urlencode(
        {"accession": accession, "result": "read_run", "fields": ",".join(RUN_FIELDS), "format": "tsv", "limit": limit}
    )
    text = _get(f"{PORTAL}?{q}").decode("utf-8")
    rows = list(csv.DictReader(io.StringIO(text), delimiter="\t"))
    return sorted(rows, key=lambda r: r["run_accession"])


BIOSAMPLES = "https://www.ebi.ac.uk/biosamples/samples/"


def biosample(accession: str) -> dict:
    """One BioSamples record (JSON). Raises on network failure after retries."""
    import json

    return json.loads(_get(BIOSAMPLES + urllib.parse.quote(accession), headers={"Accept": "application/json"}))


def first_fastq_url(row: dict[str, str]) -> str | None:
    """First FASTQ file of a run (read 1 for paired-end), as an HTTPS URL."""
    files = [f for f in (row.get("fastq_ftp") or "").split(";") if f]
    if not files:
        return None
    # Paired runs list _1 and _2 (sometimes also an unpaired file); prefer _1.
    chosen = next((f for f in files if f.endswith("_1.fastq.gz")), files[0])
    return "https://" + chosen


def fetch_head(url: str, n_bytes: int = DEFAULT_HEAD_BYTES) -> bytes:
    """First ``n_bytes`` of a file via an HTTP Range request (no full download)."""
    return _get(url, headers={"Range": f"bytes=0-{n_bytes - 1}"}, max_bytes=n_bytes)
