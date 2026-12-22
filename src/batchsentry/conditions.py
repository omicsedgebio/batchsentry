"""Pick a study's condition from sample attributes with a fixed, pre-registered rule.

Used by the main study (study/PROTOCOL.md v1.0). Pure: no network. The rule is
deliberately mechanical so that nobody, including us, chooses the condition after
seeing the batches.
"""

from __future__ import annotations

# Attribute groups in priority order. Keys are matched after normalisation
# (lower case, "_" and "-" read as spaces, extra spaces collapsed).
ATTRIBUTE_PRIORITY: list[tuple[str, tuple[str, ...]]] = [
    ("disease", ("disease", "disease state", "disease status")),
    ("treatment", ("treatment", "agent", "compound", "stimulus")),
    ("genotype", ("genotype", "genotype/variation", "genetic modification")),
    ("phenotype", ("phenotype",)),
    ("cell type", ("cell type",)),
    ("cell line", ("cell line",)),
    ("tissue", ("tissue", "organism part", "tissue type")),
    ("developmental stage", ("developmental stage", "dev stage")),
]

MISSING_VALUES = frozenset(
    {
        "",
        "na",
        "n/a",
        "nan",
        "null",
        "not applicable",
        "not available",
        "missing",
        "not collected",
        "not provided",
        "not specified",
        "unknown",
        "unspecified",
        "-",
        "--",
        ".",
    }
)
MAX_LEVELS = 12  # more distinct values than this reads as an identifier, not a design factor
MIN_LABELLED_FRACTION = 0.5


def normalise_key(key: str) -> str:
    return " ".join(key.lower().replace("_", " ").replace("-", " ").split())


def normalise_value(value: str | None) -> str | None:
    if value is None:
        return None
    v = " ".join(str(value).split())
    return None if v.casefold() in MISSING_VALUES else v


def sample_attributes(characteristics: dict) -> dict[str, str]:
    """Flatten a BioSamples ``characteristics`` block to {normalised key: first text value}."""
    out: dict[str, str] = {}
    for key, entries in (characteristics or {}).items():
        if isinstance(entries, list) and entries and isinstance(entries[0], dict):
            text = entries[0].get("text")
            if text is not None:
                out.setdefault(normalise_key(key), str(text))
    return out


def choose_condition(run_attributes: dict[str, dict[str, str]]) -> tuple[str | None, dict[str, str | None]]:
    """Choose the condition attribute for a study.

    ``run_attributes``: run accession -> that run's sample attributes (normalised keys).
    Returns (attribute group name or None, run -> label or None).

    The first group, in ``ATTRIBUTE_PRIORITY`` order, that labels at least half the
    runs with 2..MAX_LEVELS distinct values, and fewer distinct values than labelled
    runs, is used. Otherwise no condition (the study is condition-UNRESOLVED).
    """
    runs = sorted(run_attributes)
    for group, keys in ATTRIBUTE_PRIORITY:
        labels: dict[str, str | None] = {}
        for run in runs:
            attrs = run_attributes[run]
            value = next((attrs[k] for k in keys if k in attrs), None)
            labels[run] = normalise_value(value)
        known = [v for v in labels.values() if v is not None]
        distinct = {v.casefold() for v in known}
        if (
            len(known) >= MIN_LABELLED_FRACTION * len(runs)
            and 2 <= len(distinct) <= MAX_LEVELS
            and len(distinct) < len(known)
        ):
            canon: dict[str, str] = {}
            for v in sorted(known):
                canon.setdefault(v.casefold(), v)
            return group, {r: (canon[v.casefold()] if v is not None else None) for r, v in labels.items()}
    return None, dict.fromkeys(runs)
