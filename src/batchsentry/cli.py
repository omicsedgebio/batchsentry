"""Command line: ``batchsentry audit <accession>`` and ``batchsentry fields <accession>``."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from importlib import resources
from pathlib import Path

from .audit import ConditionRule, audit_study, suggest_condition_fields
from .model import PairModel


def _bundled_model() -> PairModel | None:
    ref = resources.files("batchsentry") / "data" / "pair_model.json"
    return PairModel.from_json(json.loads(ref.read_text())) if ref.is_file() else None


def _read_conditions(path: str) -> dict[str, str]:
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows or not {"run_accession", "condition"} <= set(rows[0]):
        raise SystemExit("conditions file must be a TSV with columns run_accession and condition")
    return {r["run_accession"]: r["condition"] for r in rows if r["condition"].strip()}


def _summary(report: dict) -> str:
    obs, inf = report["observed"], report["inferred"]
    lines = [
        f"{report['accession']}: {report['n_runs']} runs, batch level = {report['batch_level']}",
        f"  observed (read names): {obs['verdict']} - {obs['reason']}",
        (
            f"    runs with a known batch: {obs['n_runs_with_batch']}/{obs['n_runs']}; batches: {len(obs['batches'])}; "
            f"Cramer's V: {obs['cramers_v']}"
        ),
    ]
    if report.get("n_fetch_errors"):
        lines.append(f"  runs that could not be fetched (treated as unknown): {report['n_fetch_errors']}")
    if inf:
        lines.append(f"  inferred (fingerprints, {report['inferred_status']}): {inf['verdict']} - {inf['reason']}")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(prog="batchsentry", description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)

    f = sub.add_parser("fields", help="suggest metadata fields that could hold the condition")
    f.add_argument("accession")

    a = sub.add_parser("audit", help="audit a study for condition-vs-sequencing-batch confounding")
    a.add_argument("accession", help="ENA/SRA study, e.g. PRJEB2445")
    g = a.add_mutually_exclusive_group(required=True)
    g.add_argument("--condition-field", help="metadata field holding the condition (see 'fields')")
    g.add_argument("--conditions", help="TSV with run_accession and condition columns")
    a.add_argument("--condition-regex", help="regex applied to the field; group 1 is the label")
    a.add_argument("--level", choices=["run", "lane", "basecaller"], default="run")
    a.add_argument("--head-bytes", type=int, default=65536)
    a.add_argument("--max-runs", type=int, default=200)
    a.add_argument("--model", help="pair-model JSON (default: bundled model)")
    a.add_argument("--no-inference", action="store_true", help="skip fingerprint batch inference")
    a.add_argument("-o", "--output", help="write the full JSON report here")

    args = p.parse_args(argv)
    from . import ena

    if args.cmd == "fields":
        print(json.dumps(suggest_condition_fields(ena.run_metadata(args.accession)), indent=2))
        return 0

    model = None
    if not args.no_inference:
        model = PairModel.load(args.model) if args.model else _bundled_model()
    rule = ConditionRule(args.condition_field, args.condition_regex) if args.condition_field else None
    conditions = _read_conditions(args.conditions) if args.conditions else None
    report = audit_study(
        args.accession,
        rule,
        model,
        args.level,
        args.head_bytes,
        args.max_runs,
        conditions,
        progress=lambda m: print(m, file=sys.stderr),
    )
    if args.output:
        Path(args.output).write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(_summary(report))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
