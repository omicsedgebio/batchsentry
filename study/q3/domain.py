"""Training-range ("domain") block for the bundled pair model.

The frozen Q3 model (models/pair_model_q3.json) is not changed. This script copies it and
adds `meta.domain`: the 99.5th percentile of each continuous pair feature over TRAIN-split
pairs only, and the rule that inference is withheld when more than half of a study's run
pairs exceed any of them. The copy is the model the CLI and browser tool ship:

    python study/q3/domain.py   # writes src/batchsentry/data/pair_model.json and docs/pair_model.json

Why: a 2011 study (PRJEB2445, old-style quality strings) lies far outside the training range
and the model split its 48 runs into 47 batches. Outside the range it was trained on, the
model should say so instead of guessing.
"""

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import q3

from batchsentry.model import DOMAIN_FEATURES, PAIR_FEATURES

PERCENTILE = 99.5
MAX_OUT_FRACTION = 0.5


def main() -> None:
    train = q3.load({"train"})
    X = np.array([x for runs in train.values() for x in q3.study_pairs(runs)[0]])
    cols = [PAIR_FEATURES.index(f) for f in DOMAIN_FEATURES]
    limits = np.percentile(X[:, cols], PERCENTILE, axis=0)
    model = json.loads(q3.MODEL.read_text())
    model["meta"]["domain"] = {
        "features": DOMAIN_FEATURES,
        "upper": [round(float(v), 6) for v in limits],
        "percentile": PERCENTILE,
        "max_out_fraction": MAX_OUT_FRACTION,
        "source": "TRAIN-split pairs of the Q3 dataset; frozen model weights unchanged",
    }
    text = json.dumps(model, indent=2) + "\n"
    for p in (q3.ROOT / "src" / "batchsentry" / "data" / "pair_model.json", q3.ROOT / "docs" / "pair_model.json"):
        p.write_text(text)
    print(json.dumps(model["meta"]["domain"], indent=1))


if __name__ == "__main__":
    main()
