"""Exploratory: how far do unread name formats lower the bulk retention estimate?

Reads study/results/v1.1/header_check.tsv: the first header of one run from each bulk study
counted as not keeping flowcell identifiers (fetched from ENA on 24 December 2026).
The published estimate and the parser are unchanged; this only bounds the error.
"""
import collections
import csv
import json
import pathlib
import re

import aggregate

RES = pathlib.Path(__file__).resolve().parents[1] / "results/v1.1"
FLOWCELL = re.compile(r"(?<![A-Z0-9])(?:FC)?[A-Z0-9]{5,8}(?:XX|XY|X[0-9]|BGX[A-Z0-9])(?![A-Z])")
YEARS = ((2014, 2016), (2017, 2019), (2020, 2022), (2023, 2024))


def kind(header: str) -> str:
    if header == "not retrieved":
        return "not retrieved"
    name = (header.split() + [""])[1]
    if re.fullmatch(r"(\d+(/\d)?|length=\d+)?", name) or name.startswith("No/"):
        return "counter only"
    return "flowcell in another format" if FLOWCELL.search(name) else "name without flowcell"


def main() -> None:
    with open(RES / "header_check.tsv") as fh:
        kinds = {r["study"]: kind(r["first_header"]) for r in csv.DictReader(fh, delimiter="\t")}
    with open(RES / "studies.tsv") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["stratum"] == "bulk" and int(r["n_fetched"] or 0)]

    def est(pool: list[dict], extra: set[str], label: str) -> dict:
        flags = [r["retains_flowcell"] == "True" or kinds.get(r["study"]) in extra for r in pool]
        items = [(r["window_start"], float(r["weight"]), f) for r, f in zip(pool, flags, strict=True)]
        return {"k": sum(flags), "n": len(pool)} | aggregate.weighted(items, 2000, f"header:{label}")

    wide = {"flowcell in another format"}
    out = {
        "non_retaining_studies": dict(collections.Counter(kinds.values())),
        "published_rule": est(rows, set(), "published"),
        "with_other_formats": est(rows, wide, "wide"),
        "with_other_formats_and_not_retrieved": est(rows, wide | {"not retrieved"}, "upper"),
        "with_any_surviving_name": est(rows, wide | {"name without flowcell"}, "any"),
        "with_other_formats_by_year": {
            f"{a}-{b}": est([r for r in rows if a <= int(r["year"]) <= b], wide, f"{a}") for a, b in YEARS
        },
    }
    (RES / "header_check.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
