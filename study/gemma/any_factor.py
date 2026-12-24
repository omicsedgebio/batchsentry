"""Exploratory: test every eligible BioSamples factor, not only the first one by priority.

usage: python study/gemma/any_factor.py <folder with the shard-*.jsonl files of the v1.1 run>
Same eligibility rule, verdict rule, weights and bootstrap as the main study. Added after the
comparison with Gemma showed that confounding often sat on a factor we had not tested.
"""
import csv
import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "study/main")]
import aggregate

from batchsentry import conditions
from batchsentry.confounding import assess

GROUPS = list(conditions.ATTRIBUTE_PRIORITY)


def verdicts(rec: dict) -> dict[str, str]:
    """Factor -> verdict for every factor that passes the study's own eligibility rule."""
    attrs = {r["run"]: r["attributes"] or {} for r in rec["runs"]}
    out = {}
    for group in GROUPS:
        conditions.ATTRIBUTE_PRIORITY = [group]
        name, label = conditions.choose_condition(attrs)
        if name:
            out[name] = assess([(label[r["run"]], r.get("batch_run")) for r in rec["runs"]]).verdict
    conditions.ATTRIBUTE_PRIORITY = GROUPS
    return out


def main() -> None:
    recs = {}
    for f in pathlib.Path(sys.argv[1]).rglob("shard-*.jsonl"):
        for line in f.read_text().splitlines():
            d = json.loads(line)
            recs[(d["stratum"], d["study"])] = d
    with open(ROOT / "study/results/v1.1/studies.tsv") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["q1_evaluable"] == "True"]
    out = {}
    for stratum in ("bulk", "single_cell"):
        items = []
        for r in (r for r in rows if r["stratum"] == stratum):
            v = verdicts(recs[(stratum, r["study"])])
            if v[r["condition_attribute"]] != r["verdict_run"]:
                raise SystemExit(f"{r['study']}: published verdict not reproduced")
            items.append((r, r["verdict_run"] == "CONFOUNDED", "CONFOUNDED" in v.values(), len(v)))
        res = {"n_studies_with_one_factor": sum(i[3] == 1 for i in items)}
        for name, pool in (("assessable", items), ("multi_flowcell", [i for i in items if i[0]["verdict_run"] != "SINGLE_BATCH"])):
            for label, j in (("chosen_factor", 1), ("any_factor", 2)):
                w = [(i[0]["window_start"], float(i[0]["weight"]), i[j]) for i in pool]
                res[f"{name}:{label}"] = {"k": sum(i[j] for i in pool), "n": len(pool)} | aggregate.weighted(w, 2000, f"any:{stratum}:{name}:{label}")
        out[stratum] = res
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
