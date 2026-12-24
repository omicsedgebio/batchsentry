"""Re-score a saved audit report with another pair model, without fetching anything.

Reports store each run's fingerprint, so the inferred batches can be recomputed exactly as
`batchsentry.audit.audit_runs` would. Used to keep the README example in step with the
bundled model:

    python scripts/rescore_example.py study/examples/PRJEB2445_layout_report.json
"""

import json
import sys
from pathlib import Path

import numpy as np

from batchsentry.cli import _bundled_model
from batchsentry.confounding import assess
from batchsentry.fingerprint import Fingerprint
from batchsentry.model import cluster_runs, out_of_domain_fraction, pairwise_probability, within_domain


def main(path: Path) -> None:
    rep = json.loads(path.read_text())
    model = _bundled_model()
    runs = rep["runs"]
    idx = [i for i, r in enumerate(runs) if r.get("fingerprint")]
    fps = [Fingerprint(**runs[i]["fingerprint"]) for i in idx]
    inst = [runs[i].get("instrument_model") for i in idx]
    P = pairwise_probability(model, fps, inst)
    for r in runs:
        r["inferred_batch"] = None
    rep["out_of_domain_fraction"] = out_of_domain_fraction(model, fps, inst)
    rep["inferred_status"] = model.meta.get("status")
    if within_domain(model, fps, inst):
        for i, lab in zip(idx, cluster_runs(P, model.threshold), strict=True):
            runs[i]["inferred_batch"] = f"inferred:{lab + 1}"
        rep["inferred"] = assess([(r["condition"], r["inferred_batch"]) for r in runs]).to_dict()
        rep["inferred_withheld"] = None
    else:
        rep["inferred"] = assess([(r["condition"], None) for r in runs]).to_dict()
        rep["inferred_withheld"] = f"{rep['out_of_domain_fraction']:.0%} of run pairs outside the training range"
    # the heatmap is kept for the README figure even when inference is withheld
    rep["inferred"]["pairwise_probability"] = np.round(P, 4).tolist()
    rep["inferred"]["run_order"] = [runs[i]["run_accession"] for i in idx]
    path.write_text(json.dumps(rep, indent=1) + "\n")
    print(rep["inferred_status"], rep["inferred"]["verdict"], "withheld:", rep["inferred_withheld"])


if __name__ == "__main__":
    main(Path(sys.argv[1]))
