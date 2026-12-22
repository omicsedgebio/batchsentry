"""Is the biological condition separable from sequencing batch?

Two separate questions, answered differently:

1. *Identifiability* (exact). In a model ``expression ~ batch + condition``,
   condition contrasts are estimable only if the bipartite graph linking each
   condition to each batch it occurs in is connected. If some conditions only
   share batches among themselves, no method can tell their difference from a
   batch difference. This is a property of the design, not a statistic.
2. *Imbalance* (degree). Bias-corrected Cramer's V (Bergsma 2013) between
   condition and batch: 0 = balanced, 1 = each batch holds one condition.
   Estimable-but-unbalanced designs rest on few bridging runs.

Verdict thresholds for imbalance are judgement and are reported with the numbers.
"""

from __future__ import annotations

import math
from collections import defaultdict
from dataclasses import asdict, dataclass, field

IMBALANCE_THRESHOLD = 0.5  # judgement; documented in README

VERDICTS = ("CONFOUNDED", "UNBALANCED", "BALANCED", "SINGLE_BATCH", "UNRESOLVED")


@dataclass
class ConfoundingReport:
    verdict: str
    reason: str
    n_runs: int
    n_runs_with_batch: int
    conditions: list[str]
    batches: list[str]
    table: dict[str, dict[str, int]] = field(default_factory=dict)  # condition -> batch -> runs
    cramers_v: float | None = None
    components: list[dict] = field(default_factory=list)  # connected condition/batch groups
    bridging_batches: list[str] = field(default_factory=list)  # batches holding >= 2 conditions

    def to_dict(self) -> dict:
        return asdict(self)


def cramers_v_corrected(table: list[list[int]]) -> float | None:
    """Bias-corrected Cramer's V. ``None`` when undefined (a single row or column)."""
    r, k = len(table), len(table[0]) if table else 0
    n = sum(map(sum, table))
    if r < 2 or k < 2 or n < 2:
        return None
    rows = [sum(row) for row in table]
    cols = [sum(table[i][j] for i in range(r)) for j in range(k)]
    chi2 = 0.0
    for i in range(r):
        for j in range(k):
            e = rows[i] * cols[j] / n
            if e > 0:
                chi2 += (table[i][j] - e) ** 2 / e
    phi2 = chi2 / n
    phi2c = max(0.0, phi2 - (k - 1) * (r - 1) / (n - 1))
    rc = r - (r - 1) ** 2 / (n - 1)
    kc = k - (k - 1) ** 2 / (n - 1)
    denom = min(kc - 1, rc - 1)
    if denom <= 0:
        return None
    return round(min(1.0, math.sqrt(phi2c / denom)), 4)


def _components(pairs: list[tuple[str, str]]) -> list[dict]:
    """Connected components of the condition-batch graph (union-find)."""
    parent: dict[str, str] = {}

    def find(x: str) -> str:
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for c, b in pairs:
        parent[find("c:" + c)] = find("b:" + b)
    groups: dict[str, dict[str, set]] = defaultdict(lambda: {"conditions": set(), "batches": set()})
    for c, b in pairs:
        g = groups[find("c:" + c)]
        g["conditions"].add(c)
        g["batches"].add(b)
    return sorted(
        ({"conditions": sorted(g["conditions"]), "batches": sorted(g["batches"])} for g in groups.values()),
        key=lambda g: g["conditions"],
    )


def assess(runs: list[tuple[str | None, str | None]]) -> ConfoundingReport:
    """Assess a design from (condition, batch) per run. ``None`` means unknown.

    Fails closed: if any condition has no run with a known batch, or there are
    fewer than two conditions, the verdict is UNRESOLVED.
    """
    n = len(runs)
    known = [(c, b) for c, b in runs if c is not None and b is not None]
    all_conditions = sorted({c for c, _ in runs if c is not None})
    conditions = sorted({c for c, _ in known})
    batches = sorted({b for _, b in known})

    table: dict[str, dict[str, int]] = {c: {} for c in conditions}
    for c, b in known:
        table[c][b] = table[c].get(b, 0) + 1

    base = {
        "n_runs": n,
        "n_runs_with_batch": len(known),
        "conditions": all_conditions,
        "batches": batches,
        "table": table,
    }

    if len(all_conditions) < 2:
        return ConfoundingReport("UNRESOLVED", "fewer than two conditions", **base)
    missing = sorted(set(all_conditions) - set(conditions))
    if missing:
        return ConfoundingReport("UNRESOLVED", f"no run with a known batch for: {', '.join(missing)}", **base)

    bridging = sorted(b for b in batches if sum(b in table[c] for c in conditions) >= 2)
    if len(batches) == 1:
        return ConfoundingReport(
            "SINGLE_BATCH", "all runs with a known batch share one sequencing batch", bridging_batches=bridging, **base
        )

    matrix = [[table[c].get(b, 0) for b in batches] for c in conditions]
    v = cramers_v_corrected(matrix)
    comps = _components(known)
    extra = {"cramers_v": v, "components": comps, "bridging_batches": bridging}

    if len(comps) > 1:
        return ConfoundingReport(
            "CONFOUNDED",
            f"conditions fall into {len(comps)} groups that share no sequencing batch; "
            "differences between groups cannot be separated from batch",
            **base,
            **extra,
        )
    if v is not None and v >= IMBALANCE_THRESHOLD:
        return ConfoundingReport(
            "UNBALANCED",
            f"condition effects are estimable but rest on {len(bridging)} bridging batch(es); Cramer's V = {v}",
            **base,
            **extra,
        )
    return ConfoundingReport("BALANCED", "conditions are spread across shared sequencing batches", **base, **extra)
