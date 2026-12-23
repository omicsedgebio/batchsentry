"""Main study step 1: build the sampling frame from every 7-day release window (PROTOCOL.md v1.1).

Each study belongs to the first window, in date order, in which any of its matching runs became
public. From each window at most `window_cap` studies are drawn (lowest draw_key first); each
drawn study carries the design weight n_window / n_drawn so archive-wide estimates can be made.

Output: <out>/frame.tsv (stratum, study_accession, order_key, window_start, n_window, n_drawn,
weight, shard). The analysis set is the first `target` *eligible* studies per stratum in
order_key order.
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


def window_starts() -> list[dt.date]:
    """Every non-overlapping window [start, start + WINDOW_DAYS) that ends by DATE_END."""
    start = dt.date.fromisoformat(config.DATE_START)
    end = dt.date.fromisoformat(config.DATE_END) + dt.timedelta(days=1)
    out = []
    while start + dt.timedelta(days=config.WINDOW_DAYS) <= end:
        out.append(start)
        start += dt.timedelta(days=config.WINDOW_DAYS)
    return out


def draw_key(study: str) -> str:
    """Within-window draw order. Independent of order_key, so the later analysis-set cut
    (lowest order_key) does not favour studies from crowded windows."""
    return hashlib.sha256(f"{config.SEED}:draw:{study}".encode()).hexdigest()


def draw(new_studies: set[str], cap: int) -> list[str]:
    """The window's draw: `cap` studies chosen by a seeded hash (a simple random sample)."""
    return sorted(new_studies, key=draw_key)[:cap]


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
        windows = window_starts()
        if a.dry_run:
            windows = sorted(random.Random(f"{config.SEED}:{stratum}").sample(windows, config.DRY_RUN_WINDOWS))
        seen: set[str] = set(exclude)
        drawn_rows = []
        n_nonempty = 0
        for day in windows:
            new = studies_in_window(cfg["query"], day) - seen
            seen |= new
            time.sleep(ena.POLITE_DELAY_S)
            if not new:
                continue
            n_nonempty += 1
            picked = draw(new, cfg["window_cap"])
            w = len(new) / len(picked)
            drawn_rows += [
                (stratum, s, order_key(s), day.isoformat(), len(new), len(picked), round(w, 6)) for s in picked
            ]
        print(
            f"{stratum}: {len(drawn_rows)} studies drawn from {n_nonempty} non-empty of {len(windows)} windows; "
            f"{len(seen) - len(exclude)} studies in the population",
            file=sys.stderr,
        )
        rows += sorted(drawn_rows, key=lambda r: r[2])
    n_shards = 2 if a.dry_run else config.N_SHARDS
    with (a.out / "frame.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(
            ["stratum", "study_accession", "order_key", "window_start", "n_window", "n_drawn", "weight", "shard"]
        )
        for i, row in enumerate(rows):
            w.writerow([*row, i % n_shards])
    print(f"wrote {len(rows)} studies, {n_shards} shards", file=sys.stderr)


if __name__ == "__main__":
    main()
