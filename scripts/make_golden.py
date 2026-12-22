"""Golden fixture for ports of this package (the website's TypeScript edition).

Synthetic reads only. Run: python scripts/make_golden.py > golden.json
"""

import json
import random

import numpy as np

from batchsentry.audit import observed_batch
from batchsentry.confounding import assess
from batchsentry.fastq import parse_fastq_text
from batchsentry.fingerprint import compute_fingerprint
from batchsentry.model import PAIR_FEATURES, PairModel, cluster_runs, pair_features, pairwise_probability


def fastq_text(n, header, length, qlo, qhi, seed, n_rate=0.0, poly_g=0.0):
    rng = random.Random(seed)
    out = []
    for i in range(n):
        seq = [rng.choice("ACGT") if rng.random() > n_rate else "N" for _ in range(length)]
        if rng.random() < poly_g:
            seq[-12:] = "G" * 12
        q = "".join(chr(33 + rng.randint(qlo, qhi)) for _ in range(length))
        out.append(f"@{header(i)}\n{''.join(seq)}\n+\n{q}\n")
    return "".join(out)[:-7]  # truncate mid-record, as a byte-range prefix would


runs = [
    (
        "R1",
        "treated",
        "Illumina NovaSeq 6000",
        fastq_text(120, lambda i: f"ERR1.{i} A001:3:HFCAAAA:1:1101:{i}:5 1:N:0:1", 60, 30, 40, 1),
    ),
    (
        "R2",
        "treated",
        "Illumina NovaSeq 6000",
        fastq_text(120, lambda i: f"ERR2.{i} A001:3:HFCAAAA:2:1101:{i}:5 1:N:0:1", 60, 30, 40, 2),
    ),
    (
        "R3",
        "control",
        "Illumina NovaSeq 6000",
        fastq_text(120, lambda i: f"ERR3.{i}", 60, 5, 25, 3, n_rate=0.02, poly_g=0.2),
    ),
    (
        "R4",
        "control",
        "Illumina HiSeq 2500",
        fastq_text(120, lambda i: f"ERR4.{i} HWI-ST1:7:C1BBBXX:3:1101:{i}:9/1", 75, 5, 25, 4, n_rate=0.02),
    ),
    ("R5", "control", None, fastq_text(30, lambda i: f"SRR5.{i} {i}/1", 60, 30, 40, 5)),
]
model = PairModel(
    mean=np.linspace(0.1, 0.9, len(PAIR_FEATURES)),
    scale=np.linspace(1.0, 2.0, len(PAIR_FEATURES)),
    coef=np.array([-2.0, -1.0, -0.5, -0.8, -3.0, -0.3, -0.4, -2.0, -1.5]),
    intercept=1.2,
    meta={"status": "golden-fixture"},
)
out = {"model": model.to_json(), "runs": []}
fps, inst, idx = [], [], []
for k, (acc, cond, im, text) in enumerate(runs):
    recs = list(parse_fastq_text(text))
    batch, scheme, _ = observed_batch([r.header for r in recs], "run")
    fp = compute_fingerprint(recs)
    out["runs"].append(
        {
            "run": acc,
            "condition": cond,
            "instrument_model": im,
            "fastq": text,
            "n_records": len(recs),
            "observed_batch": batch,
            "scheme": scheme,
            "fingerprint": fp.to_dict() if fp else None,
        }
    )
    if fp:
        fps.append(fp)
        inst.append(im)
        idx.append(k)
out["pair_features_0_3"] = pair_features(fps[0], fps[2], inst[0], inst[2])
P = pairwise_probability(model, fps, inst)
out["pairwise_probability"] = P.round(10).tolist()
out["clusters"] = cluster_runs(P)
out["observed_report"] = assess([(r["condition"], r["observed_batch"]) for r in out["runs"]]).to_dict()
lab = {i: f"inferred:{c + 1}" for i, c in zip(idx, out["clusters"])}
out["inferred_report"] = assess([(r["condition"], lab.get(k)) for k, r in enumerate(out["runs"])]).to_dict()
out["confounding_cases"] = []
for case in (
    [("a", "B1"), ("a", "B1"), ("b", "B2")],
    [("a", "B1"), ("b", "B1"), ("a", "B2"), ("b", "B2")],
    [("a", "B1")] * 6 + [("b", "B2")] * 6 + [("a", "B3"), ("b", "B3")],
    [("a", "B1"), ("b", None)],
    [("a", "B1"), ("b", "B1"), ("c", "B2"), ("c", "B2"), ("a", "B3")],
):
    out["confounding_cases"].append({"runs": case, "report": assess(case).to_dict()})
print(json.dumps(out, indent=1, allow_nan=False))
