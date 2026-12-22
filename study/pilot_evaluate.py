"""Pilot step 3: leave-one-study-out evaluation of the same-flowcell pair model.

Truth: the flowcell parsed from intact read names. The model never sees names;
it sees only fingerprints (and instrument model, as the archive reports it).

Metrics, fixed before looking at results:
- pooled within-study pair ROC AUC and average precision (held-out study pairs only);
- per-study adjusted Rand index (ARI) of clustered batches vs true flowcells, reported
  as median and mean over held-out studies that have >= 2 flowcells;
- the same ARI for four baselines that need no model.

This is a pilot (small, convenience sample of studies). It sizes the effect; it
does not establish it. Output: study/out/pilot_results.json, models/pair_model_pilot.json
"""

import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from sklearn.metrics import adjusted_rand_score, average_precision_score, roc_auc_score

from seqprovenance.fingerprint import Fingerprint
from seqprovenance.model import cluster_runs, fit_pair_model, pair_features, pairwise_probability

HERE = Path(__file__).parent
SEED = 20261222


def load():
    by = defaultdict(list)
    for line in (HERE / "out" / "pilot_fingerprints.jsonl").open():
        r = json.loads(line)
        if r.get("fingerprint") and r.get("flowcell"):
            r["fp"] = Fingerprint(**r["fingerprint"])
            by[r["study"]].append(r)
    return {s: rs for s, rs in sorted(by.items()) if len(rs) >= 3}


def study_pairs(runs):
    X, y = [], []
    for i in range(len(runs)):
        for j in range(i + 1, len(runs)):
            a, b = runs[i], runs[j]
            X.append(pair_features(a["fp"], b["fp"], a["instrument_model"], b["instrument_model"]))
            y.append(int(a["flowcell"] == b["flowcell"]))
    return X, y


def baselines(runs):
    truth = [r["flowcell"] for r in runs]
    groups = {
        "all_one_batch": [0] * len(runs),
        "each_run_own_batch": list(range(len(runs))),
        "instrument_model": [r["instrument_model"] for r in runs],
        "read_length": [r["fp"].read_length_mode for r in runs],
    }
    return {k: adjusted_rand_score(truth, v) for k, v in groups.items()}


def main() -> None:
    data = load()
    pairs = {s: study_pairs(rs) for s, rs in data.items()}
    all_scores, all_labels, per_study = [], [], []
    for held in data:
        Xtr = [x for s, (X, _) in pairs.items() if s != held for x in X]
        ytr = [v for s, (_, y) in pairs.items() if s != held for v in y]
        model = fit_pair_model(np.array(Xtr), np.array(ytr), {"status": "pilot-loso"}, seed=SEED)
        Xte, yte = pairs[held]
        all_scores += model.predict_proba(np.array(Xte)).tolist()
        all_labels += yte
        runs = data[held]
        truth = [r["flowcell"] for r in runs]
        P = pairwise_probability(model, [r["fp"] for r in runs], [r["instrument_model"] for r in runs])
        pred = cluster_runs(P)
        per_study.append(
            {
                "study": held,
                "n_runs": len(runs),
                "n_flowcells": len(set(truth)),
                "ari_model": adjusted_rand_score(truth, pred),
                "n_inferred_batches": len(set(pred)),
                **{f"ari_{k}": v for k, v in baselines(runs).items()},
            }
        )

    multi = [p for p in per_study if p["n_flowcells"] >= 2]
    keys = ["ari_model", "ari_all_one_batch", "ari_each_run_own_batch", "ari_instrument_model", "ari_read_length"]
    summary = {
        "n_studies": len(per_study),
        "n_runs": sum(p["n_runs"] for p in per_study),
        "n_studies_multi_flowcell": len(multi),
        "pair_roc_auc": roc_auc_score(all_labels, all_scores) if len(set(all_labels)) == 2 else None,
        "pair_average_precision": average_precision_score(all_labels, all_scores),
        "pair_positive_rate": float(np.mean(all_labels)),
        "ari_multi_flowcell": {
            k: {"median": float(np.median([p[k] for p in multi])), "mean": float(np.mean([p[k] for p in multi]))}
            for k in keys
        }
        if multi
        else None,
    }
    final_X = np.array([x for X, _ in pairs.values() for x in X])
    final_y = np.array([v for _, y in pairs.values() for v in y])
    final = fit_pair_model(
        final_X,
        final_y,
        {
            "status": "pilot",
            "note": "Pilot model; trained on a small convenience sample. Not validated. See study/pilot_results.json.",
            "trained_on_studies": sorted(data),
            "n_pairs": int(len(final_y)),
            "seed": SEED,
        },
        seed=SEED,
    )
    (HERE.parent / "models").mkdir(exist_ok=True)
    (HERE.parent / "models" / "pair_model_pilot.json").write_text(json.dumps(final.to_json(), indent=2) + "\n")
    out = {"summary": summary, "per_study": per_study, "coefficients": dict(zip(final.to_json()["features"],
                                                                              final.to_json()["coef"]))}
    (HERE / "out" / "pilot_results.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out["summary"], indent=2))
    print(json.dumps(out["coefficients"], indent=2))


if __name__ == "__main__":
    main()
