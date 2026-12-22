"""Main study step 1: build the sampling frame of public studies from random 7-day release windows.

Output: <out>/frame.tsv (stratum, study_accession, order_key, shard). The analysis set is
the first `target` *eligible* studies per stratum in order_key order (see PROTOCOL.md).
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import random
import sys
import time
import urllib.parse
from pathlib import Path

from batchsentry import ena

sys.path.insert(0, str(Path(__file__).parent))
import config

SEARCH = "https://www.ebi.ac.uk/ena/portal/api/search?"


def order_key(study: str) -> str:
    return hashlib.sha256(f"{config.SEED}:{study}".encode()).hexdigest()


def pilot_studies() -> set[str]:
    p = Path(__file__).parents[1] / "pilot_candidates.tsv"
    return {r["study_accession"] for r in csv.DictReader(p.open(), delimiter="\t")}


def window_starts(rng: random.Random) -> list[dt.date]:
    start = dt.date.fromisoformat(config.DATE_START)
    last = dt.date.fromisoformat(config.DATE_END) - dt.timedelta(days=config.WINDOW_DAYS)
    days = [start + dt.timedelta(days=i) for i in range((last - start).days + 1)]
    rng.shuffle(days)
    return days


def studies_in_window(query: str, day: dt.date) -> set[str]:
    nxt = day + dt.timedelta(days=config.WINDOW_DAYS)
    q = urllib.parse.urlencode(
        {
            "result": "read_run",
            "query": f"{query} AND first_public>={day.isoformat()} AND first_public<{nxt.isoformat()}",
            "fields": "study_accession",
            "format": "tsv",
            "limit": 0,
        }
    )
    text = ena._get(SEARCH + q).decode()
    return {r["study_accession"] for r in csv.DictReader(text.splitlines(), delimiter="\t") if r["study_accession"]}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    exclude = pilot_studies()
    rows = []
    for stratum, cfg in config.STRATA.items():
        want = config.DRY_RUN[stratum] * 3 if a.dry_run else cfg["frame"]
        rng = random.Random(f"{config.SEED}:{stratum}")
        found: set[str] = set()
        n_windows = 0
        for day in window_starts(rng):
            if len(found) >= want or n_windows >= config.MAX_WINDOWS:
                break
            found |= studies_in_window(cfg["query"], day) - exclude
            n_windows += 1
            time.sleep(ena.POLITE_DELAY_S)
        print(f"{stratum}: {len(found)} studies from {n_windows} windows", file=sys.stderr)
        ordered = sorted(found, key=order_key)
        rows += [(stratum, s, order_key(s)) for s in ordered]
    n_shards = 2 if a.dry_run else config.N_SHARDS
    with (a.out / "frame.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["stratum", "study_accession", "order_key", "shard"])
        for i, (stratum, s, k) in enumerate(rows):
            w.writerow([stratum, s, k, i % n_shards])
    print(f"wrote {len(rows)} studies, {n_shards} shards", file=sys.stderr)


if __name__ == "__main__":
    main()
