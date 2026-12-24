"""Main study step 3: merge shard outputs, fix the analysis set, and compute the pre-registered Q1/Q2 outcomes.

Every proportion is reported two ways (PROTOCOL.md v1.1):
- k, n, p, lo, hi: unweighted, with a Wilson 95% CI (the sample as drawn);
- p_w, lo_w, hi_w: weighted by the frame's design weight, with a 95% percentile CI from a
  cluster bootstrap over release windows (the archive-wide estimate; primary in v1.1).

Outputs in <out>: summary.json (outcomes and the study flow) and studies.tsv (one line per
analysed study: the public per-study index).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import random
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


def weighted(items: list[tuple[str, float, bool]], reps: int, seed: str) -> dict:
    """Weighted proportion of True among (window, weight, flag) items, with a cluster bootstrap CI.

    Windows, not studies, are resampled, because studies drawn from the same release window
    are not independent draws."""
    if not items:
        return {"p_w": None, "lo_w": None, "hi_w": None, "n_windows": 0}
    by_window: dict[str, list[tuple[float, bool]]] = defaultdict(list)
    for win, w, f in items:
        by_window[win].append((w, f))
    sums = [(sum(w * f for w, f in v), sum(w for w, _ in v)) for v in by_window.values()]

    def est(cl: list[tuple[float, float]]) -> float:
        den = sum(d for _, d in cl)
        return sum(n for n, _ in cl) / den if den else 0.0

    rng = random.Random(seed)
    boots = sorted(est(rng.choices(sums, k=len(sums))) for _ in range(reps))
    return {
        "p_w": round(est(sums), 4),
        "lo_w": round(boots[int(0.025 * reps)], 4),
        "hi_w": round(boots[min(reps - 1, int(0.975 * reps))], 4),
        "n_windows": len(sums),
    }


def proportion(recs: list[dict], pred, label: str) -> dict:
    """Unweighted Wilson and weighted bootstrap estimates of pred over recs."""
    flags = [bool(pred(r)) for r in recs]
    items = [
        (r.get("window_start") or r["study"], float(r.get("weight", 1.0)), f) for r, f in zip(recs, flags, strict=True)
    ]
    return wilson(sum(flags), len(flags)) | weighted(items, config.BOOTSTRAP_REPS, f"{config.SEED}:{label}")


def year_bin(y: int | None) -> str:
    for lo, hi in YEAR_BINS:
        if y is not None and lo <= y <= hi:
            return f"{lo}-{hi}"
    return "other"


def verdict_table(studies: list[dict], level: str, label: str) -> dict:
    def v(s: dict) -> str:
        return s[f"assessment_{level}"]["verdict"]

    pool = [s for s in studies if v(s) in VERDICTS]
    out = {k: proportion(pool, lambda s, k=k: v(s) == k, f"{label}:{level}:{k}") for k in VERDICTS}
    out["CONFOUNDED_or_UNBALANCED"] = proportion(
        pool, lambda s: v(s) in ("CONFOUNDED", "UNBALANCED"), f"{label}:{level}:CU"
    )
    multi = [s for s in pool if v(s) != "SINGLE_BATCH"]
    out["CONFOUNDED_among_multi_batch"] = proportion(multi, lambda s: v(s) == "CONFOUNDED", f"{label}:{level}:CM")
    return out


def stratum_summary(recs: list[dict], target: int, stratum: str) -> tuple[dict, list[dict]]:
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

    def keeps(r: dict) -> bool:
        return r["retains_flowcell"]

    q2 = {
        "overall": proportion(probed, keeps, f"{stratum}:q2"),
        "by_archive": {k: proportion(v, keeps, f"{stratum}:q2:{k}") for k, v in sorted(by_archive.items())},
        "by_year": {k: proportion(v, keeps, f"{stratum}:q2:{k}") for k, v in sorted(by_year.items())},
    }
    ev_year = defaultdict(list)
    for r in evaluable:
        ev_year[year_bin(r.get("year"))].append(r)
    q1 = {
        "run_level": verdict_table(evaluable, "run", stratum),
        "lane_level": verdict_table(
            [r for r in evaluable if r["assessment_lane"]["verdict"] != "UNRESOLVED"], "lane", stratum
        ),
        "by_year_run_level": {
            k: verdict_table(v, "run", f"{stratum}:{k}")["CONFOUNDED"] for k, v in sorted(ev_year.items())
        },
        "condition_attribute": dict(Counter(r["condition_attribute"] for r in evaluable)),
    }
    flow = {
        "frame_studies_audited": len(audited),
        "frame_windows": len({r.get("window_start") for r in audited}),
        "analysis_windows": len({r.get("window_start") for r in analysis}),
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


def index_verdict(r: dict, level: str) -> str:
    """Verdict shown in the public per-study index (Amendment 2).

    A verdict is shown only for studies that pass the same filters as the Q1 counts; other
    studies show why they could not be assessed, so the index never reports a verdict that
    the outcomes do not use."""
    if not r.get("n_fetched"):
        return "NOT_EVALUABLE:no_reads"
    if not r.get("retains_flowcell"):
        return "NOT_EVALUABLE:no_flowcell"
    if not r.get("condition_attribute"):
        return "NOT_EVALUABLE:no_condition"
    return (r.get(f"assessment_{level}") or {}).get("verdict") or "UNRESOLVED"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--shards", type=Path, required=True, help="directory with shard-*.jsonl")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    recs = [json.loads(line) for p in sorted(a.shards.glob("shard-*.jsonl")) for line in p.open() if line.strip()]
    a.out.mkdir(parents=True, exist_ok=True)
    summary = {
        "protocol": f"study/PROTOCOL.md v{config.PROTOCOL_VERSION}",
        "dry_run": a.dry_run,
        "n_records": len(recs),
        "strata": {},
    }
    index = []
    for stratum, cfg in config.STRATA.items():
        target = config.DRY_RUN[stratum] if a.dry_run else cfg["target"]
        s, analysis = stratum_summary([r for r in recs if r.get("stratum") == stratum], target, stratum)
        summary["strata"][stratum] = s
        index += analysis
    (a.out / "summary.json").open("w").write(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    cols = [
        "stratum",
        "study",
        "archive",
        "year",
        "window_start",
        "weight",
        "n_runs",
        "n_fetched",
        "n_runs_with_flowcell",
        "retains_flowcell",
        "condition_attribute",
        "q1_evaluable",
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
                    r.get("window_start"),
                    r.get("weight"),
                    r.get("n_runs"),
                    r.get("n_fetched"),
                    r.get("n_runs_with_flowcell"),
                    r.get("retains_flowcell"),
                    r.get("condition_attribute"),
                    index_verdict(r, "run") in VERDICTS,
                    index_verdict(r, "run"),
                    index_verdict(r, "lane"),
                    len(ar.get("batches", [])),
                    ar.get("cramers_v"),
                ]
            )
    print(json.dumps({k: v["flow"] for k, v in summary["strata"].items()}, indent=1))


if __name__ == "__main__":
    main()
