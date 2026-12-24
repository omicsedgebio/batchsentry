"""Q3 step 1: extract the Q3 dataset from the v1.1 main-study shard outputs.

Keeps, for every bulk analysis-set study that retains flowcells, each run that has both a
fingerprint and a run-level batch (the flowcell parsed from intact read names, the truth),
plus its instrument model and condition label. No reads; only the summary statistics the
main study already stored. Output: gzipped JSONL, one study per line.

    python study/q3/prepare.py --shards <dir of shard-*.jsonl> --index study/results/v1.1/studies.tsv \
        --out study/results/v1.1/q3_runs.jsonl.gz
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
from pathlib import Path


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--shards", type=Path, required=True)
    ap.add_argument("--index", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    keep = {
        r["study"]
        for r in csv.DictReader(a.index.open(), delimiter="\t")
        if r["stratum"] == "bulk" and r["retains_flowcell"] == "True"
    }
    recs = {}
    for p in sorted(a.shards.glob("shard-*.jsonl")):
        for line in p.open():
            r = json.loads(line)
            # key on stratum too: a study can be drawn into both strata (erratum, PROTOCOL.md Amendment 4)
            if r.get("stratum") == "bulk" and r.get("study") in keep:
                recs[r["study"]] = r
    n_runs = 0
    with gzip.open(a.out, "wt") as out:
        for study in sorted(recs):
            r = recs[study]
            runs = [
                {
                    "run": x["run"],
                    "batch": x["batch_run"],
                    "instrument_model": x.get("instrument_model"),
                    "condition": x.get("condition"),
                    "fingerprint": x["fingerprint"],
                }
                for x in r["runs"]
                if x.get("fingerprint") and x.get("batch_run")
            ]
            n_runs += len(runs)
            out.write(json.dumps({"study": study, "year": r.get("year"), "runs": runs}, sort_keys=True) + "\n")
    print(f"{len(recs)} studies, {n_runs} runs -> {a.out}")


if __name__ == "__main__":
    main()
