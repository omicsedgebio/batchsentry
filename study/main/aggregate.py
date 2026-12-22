"""Main study step 3: merge shard outputs, fix the analysis set, and compute the pre-registered Q1/Q2 outcomes.

Outputs in <out>: summary.json (outcomes with Wilson 95% CIs and the study flow) and
studies.tsv (one line per audited study: the public per-study index).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import config

YEAR_BINS = [(2014, 2016), (2017, 2019), (2020, 2022), (2023, 2024)]
VERDICTS = ["CONFOUNDED", "UNBALANCED", "BALANCED", "SINGLE_BATCH"]


def wilson(k: int, n: int, z: float = 1.959964) -> dict:
    if n == 0:
        return {"k": k, "n": n, "p": None, "lo": None, "hi": None}
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return {"k": k, "n": n, "p": round(p, 4), "lo": round(max(0.0, c - h), 4), "hi": round(min(1.0, c + h), 4)}


def year_bin(y: int | None) -> str:
    for lo, hi in YEAR_BINS:
        if y is not None and lo <= y <= hi:
            return f"{lo}-{hi}"
    return "other"


def verdict_table(studies: list[dict], level: str) -> dict:
    counts = Counter(s[f"assessment_{level}"]["verdict"] for s in studies)
    n = sum(counts[v] for v in VERDICTS)
    out = {v: wilson(counts[v], n) for v in VERDICTS}
    out["CONFOUNDED_or_UNBALANCED"] = wilson(counts["CONFOUNDED"] + counts["UNBALANCED"], n)
    multi = counts["CONFOUNDED"] + counts["UNBALANCED"] + counts["BALANCED"]
    out["CONFOUNDED_among_multi_batch"] = wilson(counts["CONFOUNDED"], multi)
    return out


def stratum_summary(recs: list[dict], target: int) -> tuple[dict, list[dict]]:
    audited = sorted((r for r in recs if "error" not in r), key=lambda r: r["order_key"])
    eligible = [r for r in audited if r.get("eligible")]
    analysis = eligible[:target]
    probed = [r for r in analysis if r.get("n_fetched", 0) > 0]
    retained = [r for r in probed if r["retains_flowcell"]]
    with_cond = [r for r in retained if r.get("condition_attribute")]
    evaluable = [r for r in with_cond if r["assessment_run"]["verdict"] != "UNRESOLVED"]

    by_archive, by_year = defaultdict(list), defaultdict(list)
    for r in probed:
        by_archive[r["archive"]].append(r)
        by_year[year_bin(r.get("year"))].append(r)
    q2 = {
        "overall": wilson(len(retained), len(probed)),
        "by_archive": {k: wilson(sum(x["retains_flowcell"] for x in v), len(v)) for k, v in sorted(by_archive.items())},
        "by_year": {k: wilson(sum(x["retains_flowcell"] for x in v), len(v)) for k, v in sorted(by_year.items())},
    }
    ev_year = defaultdict(list)
    for r in evaluable:
        ev_year[year_bin(r.get("year"))].append(r)
    q1 = {
        "run_level": verdict_table(evaluable, "run"),
        "lane_level": verdict_table([r for r in evaluable if r["assessment_lane"]["verdict"] != "UNRESOLVED"], "lane"),
        "by_year_run_level": {k: verdict_table(v, "run")["CONFOUNDED"] for k, v in sorted(ev_year.items())},
        "condition_attribute": dict(Counter(r["condition_attribute"] for r in evaluable)),
    }
    flow = {
        "frame_studies_audited": len(audited),
        "study_errors": sum("error" in r for r in recs),
        "eligible": len(eligible),
        "analysis_set": len(analysis),
        "analysis_set_target": target,
        "probed": len(probed),
        "retain_flowcell": len(retained),
        "with_condition": len(with_cond),
        "q1_evaluable": len(evaluable),
        "unresolved_after_condition": len(with_cond) - len(evaluable),
    }
    return {"flow": flow, "q2_retention": q2, "q1_confounding": q1}, analysis


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--shards", type=Path, required=True, help="directory with shard-*.jsonl")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    recs = [json.loads(line) for p in sorted(a.shards.glob("shard-*.jsonl")) for line in p.open() if line.strip()]
    a.out.mkdir(parents=True, exist_ok=True)
    summary = {"protocol": "study/PROTOCOL.md v1.0", "dry_run": a.dry_run, "n_records": len(recs), "strata": {}}
    index = []
    for stratum, cfg in config.STRATA.items():
        target = config.DRY_RUN[stratum] if a.dry_run else cfg["target"]
        s, analysis = stratum_summary([r for r in recs if r.get("stratum") == stratum], target)
        summary["strata"][stratum] = s
        index += analysis
    (a.out / "summary.json").open("w").write(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    cols = [
        "stratum",
        "study",
        "archive",
        "year",
        "n_runs",
        "n_fetched",
        "n_runs_with_flowcell",
        "retains_flowcell",
        "condition_attribute",
        "verdict_run",
        "verdict_lane",
        "n_batches",
        "cramers_v",
    ]
    with (a.out / "studies.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for r in index:
            ar = r.get("assessment_run") or {}
            w.writerow(
                [
                    r["stratum"],
                    r["study"],
                    r.get("archive"),
                    r.get("year"),
                    r.get("n_runs"),
                    r.get("n_fetched"),
                    r.get("n_runs_with_flowcell"),
                    r.get("retains_flowcell"),
                    r.get("condition_attribute"),
                    ar.get("verdict"),
                    (r.get("assessment_lane") or {}).get("verdict"),
                    len(ar.get("batches", [])),
                    ar.get("cramers_v"),
                ]
            )
    print(json.dumps({k: v["flow"] for k, v in summary["strata"].items()}, indent=1))


if __name__ == "__main__":
    main()
