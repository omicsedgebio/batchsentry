"""Audit one study: observed batches from read names, inferred batches from fingerprints, and the design verdict.

``audit_runs`` is pure (no network) so it can be tested with fixtures; ``audit_study``
adds the ENA fetches around it.
"""

from __future__ import annotations

import re
import time
from collections import Counter
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np

from . import __version__
from .confounding import assess
from .fastq import records_from_gzip_prefix
from .fingerprint import compute_fingerprint
from .model import PairModel, cluster_runs, out_of_domain_fraction, pairwise_probability, within_domain
from .readnames import parse_read_name

CONDITION_FIELDS = ["sample_title", "sample_alias", "experiment_title"]


@dataclass
class ConditionRule:
    """How to turn a metadata field into a condition label.

    ``pattern``: optional regex; if it has a group, group 1 is the label, else the
    whole match. Non-matching values become unknown (None), never a default label.
    """

    field: str
    pattern: str | None = None

    def label(self, row: dict[str, str]) -> str | None:
        value = (row.get(self.field) or "").strip()
        if not value:
            return None
        if self.pattern is None:
            return value
        m = re.search(self.pattern, value)
        if not m:
            return None
        return (m.group(1) if m.groups() else m.group(0)).strip() or None


def suggest_condition_fields(rows: list[dict[str, str]]) -> list[dict]:
    """Metadata fields that look like a grouping (2+ values, fewer values than runs)."""
    out = []
    for f in CONDITION_FIELDS:
        values = [r.get(f, "").strip() for r in rows if r.get(f, "").strip()]
        distinct = sorted(set(values))
        if 2 <= len(distinct) < len(values):
            out.append({"field": f, "n_distinct": len(distinct), "examples": distinct[:5]})
    return out


def observed_batch(headers: list[str], level: str) -> tuple[str | None, str, dict[str, int]]:
    """Majority batch key among sampled read names, the dominant name scheme, and all keys seen."""
    origins = [parse_read_name(h) for h in headers]
    schemes = Counter(o.scheme for o in origins)
    keys = Counter(k for o in origins if (k := o.batch_key(level)) is not None)
    scheme = schemes.most_common(1)[0][0] if schemes else "unresolved"
    return (keys.most_common(1)[0][0] if keys else None), scheme, dict(keys)


def audit_runs(
    rows: list[dict[str, str]],
    heads: dict[str, bytes],
    rule: ConditionRule | None,
    model: PairModel | None = None,
    level: str = "run",
    conditions: dict[str, str] | None = None,
) -> dict:
    """Audit runs given metadata rows and FASTQ head bytes keyed by run accession.

    ``conditions`` (run -> label) overrides ``rule`` when the user supplies their own table.
    """
    runs = []
    fps, models_, idx_fp = [], [], []
    for row in rows:
        acc = row["run_accession"]
        recs = records_from_gzip_prefix(heads[acc]) if acc in heads else []
        batch, scheme, seen = observed_batch([r.header for r in recs], level)
        fp = compute_fingerprint(recs)
        if conditions is not None:
            cond = conditions.get(acc)
        else:
            cond = rule.label(row) if rule else None
        runs.append(
            {
                "run_accession": acc,
                "condition": cond,
                "instrument_model": row.get("instrument_model") or None,
                "n_reads_sampled": len(recs),
                "read_name_scheme": scheme,
                "observed_batch": batch,
                "observed_batch_keys": seen,
                "fingerprint": fp.to_dict() if fp else None,
                "inferred_batch": None,
            }
        )
        if fp is not None:
            idx_fp.append(len(runs) - 1)
            fps.append(fp)
            models_.append(row.get("instrument_model") or None)

    inferred_report = None
    withheld = None
    if model is not None and len(fps) >= 2 and not within_domain(model, fps, models_):
        frac = out_of_domain_fraction(model, fps, models_)
        withheld = (
            f"{frac:.0%} of run pairs lie outside the range of the studies the model was trained on; "
            "inferred batches are withheld rather than guessed"
        )
    elif model is not None and len(fps) >= 2:
        P = pairwise_probability(model, fps, models_)
        labels = cluster_runs(P, model.threshold)
        for i, lab in zip(idx_fp, labels):
            runs[i]["inferred_batch"] = f"inferred:{lab + 1}"
        inferred_report = assess([(r["condition"], r["inferred_batch"]) for r in runs]).to_dict()
        inferred_report["pairwise_probability"] = np.round(P, 4).tolist()
        inferred_report["run_order"] = [runs[i]["run_accession"] for i in idx_fp]

    observed_report = assess([(r["condition"], r["observed_batch"]) for r in runs]).to_dict()
    return {
        "tool": "batchsentry",
        "version": __version__,
        "batch_level": level,
        "condition_rule": None if conditions is not None or rule is None else rule.__dict__,
        "n_runs": len(runs),
        "observed": observed_report,
        "inferred": inferred_report,
        "inferred_status": None if model is None else model.meta.get("status", "unknown"),
        "inferred_withheld": withheld,
        "runs": runs,
    }


def audit_study(
    accession: str,
    rule: ConditionRule | None,
    model: PairModel | None = None,
    level: str = "run",
    n_bytes: int = 65536,
    max_runs: int = 200,
    conditions: dict[str, str] | None = None,
    progress: Callable[[str], None] | None = None,
) -> dict:
    from . import ena

    rows = ena.run_metadata(accession)
    if len(rows) > max_runs:
        raise ValueError(f"{accession} has {len(rows)} runs; raise --max-runs to audit more than {max_runs}")
    heads: dict[str, bytes] = {}
    fetch_errors: dict[str, str] = {}
    for row in rows:
        acc = row["run_accession"]
        url = ena.first_fastq_url(row)
        if url is None:
            fetch_errors[acc] = "no FASTQ file listed in ENA"
            continue
        if progress:
            progress(f"{acc}: fetching first {n_bytes} bytes")
        try:
            heads[acc] = ena.fetch_head(url, n_bytes)
        except Exception as exc:  # noqa: BLE001 - one unreachable run must not sink the audit; it becomes unknown
            fetch_errors[acc] = f"{type(exc).__name__}: {exc}"
        time.sleep(ena.POLITE_DELAY_S)
    report = audit_runs(rows, heads, rule, model, level, conditions)
    for r in report["runs"]:
        r["fetch_error"] = fetch_errors.get(r["run_accession"])
    report["accession"] = accession
    report["head_bytes"] = n_bytes
    report["n_fetch_errors"] = len(fetch_errors)
    return report
