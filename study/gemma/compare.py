"""Compare v1.1 bulk verdicts with Gemma's public flags. See PLAN.md.

usage: python study/gemma/compare.py <gemma.json> <map.json> [private_pairs.json]
gemma.json: Gemma /datasets records. map.json: study accession -> GEO series.
The optional last file holds per-study pairs; keep it out of the repository (CC BY-NC).
"""
import collections
import csv
import json
import math
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
USABLE = {"SINGLE_BATCH_SUCCESS", "NO_BATCH_EFFECT_SUCCESS", "BATCH_CORRECTED_SUCCESS",
          "BATCH_EFFECT_FAILURE", "BATCH_EFFECT_UNDETERMINED_FAILURE"}
INFORMATIVE = USABLE | {"SINGLETON_BATCHES_FAILURE"}


def agreement(pairs: list[tuple[bool, bool]]) -> dict:
    """2x2 counts, percent agreement (Wilson 95%) and Cohen's kappa for (ours, gemma)."""
    c = collections.Counter(pairs)
    n = len(pairs)
    a, b, d, e = c[(True, True)], c[(True, False)], c[(False, True)], c[(False, False)]
    p = (a + e) / n
    chance = ((a + b) * (a + d) + (d + e) * (b + e)) / n**2
    z = 1.959964
    mid, half = (p + z * z / (2 * n)), z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    k = 1 + z * z / n
    return {"n": n, "both": a, "ours_only": b, "gemma_only": d, "neither": e, "agreement": round(p, 4),
            "lo": round((mid - half) / k, 4), "hi": round((mid + half) / k, 4),
            "kappa": round((p - chance) / (1 - chance), 3) if chance < 1 else None}


def main() -> None:
    gemma, mapping = (json.loads(pathlib.Path(f).read_text()) for f in sys.argv[1:3])
    with open(ROOT / "study/results/v1.1/studies.tsv") as fh:
        ours = [r for r in csv.DictReader(fh, delimiter="\t") if r["stratum"] == "bulk"]
    by = collections.defaultdict(list)
    for g in gemma:
        if g["technologyType"] in ("GENELIST", "SEQUENCING"):
            by[re.sub(r"\..*", "", g["accession"] or g["shortName"])].append(g)
    pairs, split = [], 0
    for r in ours:
        hits = [g for s in mapping[r["study"]]["gse"] for g in by.get(s, [])]
        split += len(hits) > 1
        if len(hits) == 1:
            pairs.append((r, hits[0]))
    status = collections.Counter(g["batchEffect"] for _, g in pairs)
    head = [(r["retains_flowcell"] == "True", g["batchEffect"] in INFORMATIVE) for r, g in pairs
            if g["batchEffect"] in INFORMATIVE | {"UNINFORMATIVE_HEADERS_FAILURE"}]
    both = [(r, g) for r, g in pairs if r["q1_evaluable"] == "True" and g["batchEffect"] in USABLE]
    out = {
        "matched_one_to_one": len(pairs), "excluded_split_series": split, "gemma_status": dict(status),
        "headers_informative": agreement(head),
        "several_batches": agreement([(int(r["n_batches"]) > 1, g["batchEffect"] != "SINGLE_BATCH_SUCCESS") for r, g in both]),
        "confounded_strict": agreement([(r["verdict_run"] == "CONFOUNDED", bool(g["batchConfound"])) for r, g in both]),
        "confounded_or_unbalanced": agreement(
            [(r["verdict_run"] in ("CONFOUNDED", "UNBALANCED"), bool(g["batchConfound"])) for r, g in both]),
    }
    print(json.dumps(out, indent=1))
    if len(sys.argv) > 3:
        pathlib.Path(sys.argv[3]).write_text(json.dumps([{"ours": r, "gemma": g} for r, g in pairs], indent=1))


if __name__ == "__main__":
    main()
