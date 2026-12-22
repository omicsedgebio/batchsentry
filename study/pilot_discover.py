"""Pilot step 1: sample public RNA-seq studies from ENA and check whether read names keep a flowcell ID.

Small by design: one 4 KB range request per study. Output: study/out/pilot_candidates.tsv
Run: python study/pilot_discover.py
"""

import csv
import random
import sys
import time
import urllib.parse
from collections import defaultdict
from pathlib import Path

from batchsentry import ena
from batchsentry.fastq import records_from_gzip_prefix
from batchsentry.readnames import parse_read_name

SEED = 20261222
OUT = Path(__file__).parent / "out" / "pilot_candidates.tsv"
QUERY_BASE = 'library_strategy="RNA-Seq" AND instrument_platform="ILLUMINA" AND library_source="TRANSCRIPTOMIC"'


def _random_days(n: int, rng: random.Random) -> list[str]:
    import datetime as dt

    start, end = dt.date(2014, 1, 1), dt.date(2022, 12, 31)
    span = (end - start).days
    return sorted({(start + dt.timedelta(days=rng.randrange(span))).isoformat() for _ in range(n)})


def main(n_studies: int = 60, n_days: int = 40) -> None:
    # ENA returns results in accession order up to the limit, so one big query is
    # all DDBJ (DRR sorts first). Seven-day windows come back whole, which mixes
    # ENA, SRA and DDBJ submissions in proportion to what was released that day.
    rng = random.Random(SEED)
    by_study = defaultdict(list)
    for day in _random_days(n_days, rng):
        import datetime as dt

        nxt = (dt.date.fromisoformat(day) + dt.timedelta(days=7)).isoformat()
        query = QUERY_BASE + f" AND first_public>={day} AND first_public<{nxt}"  # '=' on dates matches nothing
        q = urllib.parse.urlencode(
            {
                "result": "read_run",
                "query": query,
                "fields": "run_accession,study_accession,fastq_ftp",
                "format": "tsv",
                "limit": 0,
            }
        )
        text = ena._get("https://www.ebi.ac.uk/ena/portal/api/search?" + q).decode()
        for row in csv.DictReader(text.splitlines(), delimiter="\t"):
            by_study[row["study_accession"]].append(row)
        time.sleep(ena.POLITE_DELAY_S)
    eligible = sorted(s for s, rows in by_study.items() if 8 <= len(rows) <= 24)
    rng.shuffle(eligible)
    OUT.parent.mkdir(exist_ok=True)
    with OUT.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["study_accession", "n_runs", "probe_run", "scheme", "has_flowcell", "probe_header"])
        for study in eligible[:n_studies]:
            row = min(by_study[study], key=lambda r: r["run_accession"])
            url = ena.first_fastq_url(row)
            scheme, has_fc, header = "no_fastq", False, ""
            if url:
                try:
                    recs = records_from_gzip_prefix(ena.fetch_head(url, 4096))
                    header = recs[0].header[:80] if recs else ""
                    o = parse_read_name(header) if recs else None
                    scheme = o.scheme if o else "empty"
                    has_fc = bool(o and o.flowcell)
                except Exception as exc:  # noqa: BLE001
                    scheme = f"error:{type(exc).__name__}"
            w.writerow([study, len(by_study[study]), row["run_accession"], scheme, has_fc, header])
            print(study, scheme, file=sys.stderr)
            time.sleep(ena.POLITE_DELAY_S)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
