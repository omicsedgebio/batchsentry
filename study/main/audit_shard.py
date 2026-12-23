"""Main study step 2: audit every study of one shard. Stores parsed batches, conditions,
verdicts and (bulk) fingerprints; never reads. Resumable: studies already in the output are skipped.

Output: <out>/shard-<i>.jsonl, one JSON object per study.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
import urllib.parse
from collections import Counter
from pathlib import Path

from batchsentry import __version__, ena
from batchsentry.audit import observed_batch
from batchsentry.conditions import ATTRIBUTE_PRIORITY, choose_condition, sample_attributes
from batchsentry.confounding import assess
from batchsentry.fastq import records_from_gzip_prefix
from batchsentry.fingerprint import compute_fingerprint

sys.path.insert(0, str(Path(__file__).parent))
import config

KEEP_KEYS = {k for _, keys in ATTRIBUTE_PRIORITY for k in keys}
ARCHIVE = {"E": "ENA", "S": "SRA", "D": "DDBJ"}


def study_rows(study: str, cfg: dict) -> list[dict[str, str]]:
    q = urllib.parse.urlencode(
        {"accession": study, "result": "read_run", "fields": ",".join(ena.RUN_FIELDS), "format": "tsv", "limit": 0}
    )
    text = ena._get(f"{ena.PORTAL}?{q}").decode()
    rows = [
        r
        for r in csv.DictReader(text.splitlines(), delimiter="\t")
        if r.get("instrument_platform") == "ILLUMINA"
        and r.get("library_source") == cfg["library_source"]
        and (cfg["library_strategy"] is None or r.get("library_strategy") == cfg["library_strategy"])
    ]
    return sorted(rows, key=lambda r: r["run_accession"])


def audit(study: str, stratum: str) -> dict:
    cfg = config.STRATA[stratum]
    rows = study_rows(study, cfg)
    rec: dict = {"study": study, "stratum": stratum, "tool_version": __version__, "n_runs": len(rows)}
    rec["eligible"] = cfg["min_runs"] <= len(rows) <= cfg["max_runs"]
    if not rec["eligible"]:
        return rec
    rec["archive"] = ARCHIVE.get(rows[0]["run_accession"][:1], "other")
    years = [r["first_public"][:4] for r in rows if r.get("first_public")]
    rec["year"] = int(min(years)) if years else None
    rec["instrument_models"] = dict(Counter(r.get("instrument_model") or "unknown" for r in rows))

    runs = []
    for r in rows:
        acc = r["run_accession"]
        run = {
            "run": acc,
            "sample": r.get("sample_accession") or None,
            "instrument_model": r.get("instrument_model"),
            "library_layout": r.get("library_layout"),
            "first_public": r.get("first_public"),
        }
        url = ena.first_fastq_url(r)
        if url is None:
            run["fetch_error"] = "no FASTQ listed"
        else:
            try:
                recs = records_from_gzip_prefix(ena.fetch_head(url, config.HEAD_BYTES))
                headers = [x.header for x in recs]
                run["batch_run"], run["scheme"], _ = observed_batch(headers, "run")
                run["batch_lane"], _, _ = observed_batch(headers, "lane")
                run["n_reads"] = len(recs)
                if cfg["store_fingerprints"]:
                    fp = compute_fingerprint(recs)
                    run["fingerprint"] = fp.to_dict() if fp else None
            except Exception as exc:  # noqa: BLE001 - recorded per run, fail closed
                run["fetch_error"] = f"{type(exc).__name__}: {str(exc)[:200]}"
            time.sleep(ena.POLITE_DELAY_S)
        runs.append(run)

    attrs_by_sample: dict[str, dict[str, str]] = {}
    n_bs_errors = 0
    for s in sorted({r["sample"] for r in runs if r["sample"]}):
        try:
            flat = sample_attributes(ena.biosample(s).get("characteristics", {}))
            attrs_by_sample[s] = {k: v for k, v in flat.items() if k in KEEP_KEYS}
        except Exception:  # noqa: BLE001 - an unreachable sample becomes unlabelled, never guessed
            n_bs_errors += 1
        time.sleep(ena.POLITE_DELAY_S)
    group, labels = choose_condition({r["run"]: attrs_by_sample.get(r["sample"] or "", {}) for r in runs})
    for r in runs:
        r["condition"] = labels.get(r["run"])
        r["attributes"] = attrs_by_sample.get(r["sample"] or "")

    fetched = [r for r in runs if "fetch_error" not in r]
    with_fc = [r for r in fetched if r.get("batch_run")]
    rec.update(
        {
            "n_fetched": len(fetched),
            "n_fetch_errors": len(runs) - len(fetched),
            "n_biosample_errors": n_bs_errors,
            "n_runs_with_flowcell": len(with_fc),
            "retains_flowcell": bool(fetched) and len(with_fc) * 2 > len(fetched),
            "schemes": dict(Counter(r.get("scheme", "fetch_error") for r in runs)),
            "condition_attribute": group,
        }
    )
    for level in ("run", "lane"):
        rep = assess([(r["condition"], r.get(f"batch_{level}")) for r in runs]).to_dict()
        rep.pop("components", None)
        rec[f"assessment_{level}"] = rep
    rec["runs"] = runs
    return rec


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--frame", type=Path, required=True)
    ap.add_argument("--shard", type=int, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--deadline-min", type=float, default=320.0, help="stop cleanly before the job time limit")
    a = ap.parse_args()
    t0 = time.monotonic()
    frame = [r for r in csv.DictReader(a.frame.open(), delimiter="\t") if int(r["shard"]) == a.shard]
    if a.dry_run:
        keep = []
        for stratum, n in config.DRY_RUN.items():
            keep += [r for r in frame if r["stratum"] == stratum][: max(1, n // 2)]
        frame = keep
    a.out.mkdir(parents=True, exist_ok=True)
    path = a.out / f"shard-{a.shard}.jsonl"
    done = set()
    if path.exists():
        done = {json.loads(line)["study"] for line in path.open() if line.strip()}
    with path.open("a") as out:
        for i, row in enumerate(frame):
            if row["study_accession"] in done:
                continue
            if (time.monotonic() - t0) / 60 > a.deadline_min:
                print(f"deadline reached after {i} studies; stopping cleanly", file=sys.stderr)
                break
            try:
                rec = audit(row["study_accession"], row["stratum"])
            except Exception as exc:  # noqa: BLE001 - study-level failure is recorded, not hidden
                rec = {
                    "study": row["study_accession"],
                    "stratum": row["stratum"],
                    "error": f"{type(exc).__name__}: {str(exc)[:200]}",
                }
            rec["order_key"] = row["order_key"]
            rec["window_start"] = row.get("window_start")
            rec["weight"] = float(row["weight"]) if row.get("weight") else 1.0
            out.write(json.dumps(rec, sort_keys=True) + "\n")
            out.flush()
            v = rec.get("assessment_run", {}).get("verdict", "-")
            print(f"[{i + 1}/{len(frame)}] {rec['study']} eligible={rec.get('eligible')} verdict={v}", file=sys.stderr)


if __name__ == "__main__":
    main()
