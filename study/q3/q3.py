"""Q3: can technical fingerprints recover same-flowcell membership when read names are hidden?

Pre-specified in study/PROTOCOL.md (Q3, H3) and Amendment 3. Two separate steps, so the
test set is scored exactly once, after the model and the threshold are frozen:

    python study/q3/q3.py develop   # train on TRAIN, pick the threshold on VAL; writes the frozen model
    python study/q3/q3.py test      # score the frozen model once on TEST

`develop` never reads test-set labels: test studies are dropped right after loading.
Truth is the flowcell parsed from intact read names. The model sees only fingerprints and
the instrument model reported by the archive.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import wilcoxon
from sklearn.metrics import adjusted_rand_score, average_precision_score, roc_auc_score

from batchsentry.confounding import assess
from batchsentry.fingerprint import Fingerprint
from batchsentry.model import PairModel, cluster_runs, fit_pair_model, pair_features, pairwise_probability

ROOT = Path(__file__).parents[2]
DATA = ROOT / "study" / "results" / "v1.1" / "q3_runs.jsonl.gz"
OUT = ROOT / "study" / "results" / "v1.1"
MODEL = ROOT / "models" / "pair_model_q3.json"
SEED = 20261224
MIN_RUNS = 3
THRESHOLDS = [round(0.30 + 0.05 * i, 2) for i in range(13)]  # 0.30 .. 0.90
BASELINES = ["all_one_batch", "each_run_own_batch", "instrument_model", "read_length"]


def split_of(study: str) -> str:
    """60/20/20 by SHA-256 of the study accession (PROTOCOL.md, Q3)."""
    h = int(hashlib.sha256(study.encode()).hexdigest(), 16) % 100
    return "train" if h < 60 else "val" if h < 80 else "test"


def load(keep: set[str]) -> dict[str, list[dict]]:
    out = {}
    with gzip.open(DATA, "rt") as fh:
        lines = fh.readlines()
    for line in lines:
        s = json.loads(line)
        if split_of(s["study"]) not in keep or len(s["runs"]) < MIN_RUNS:
            continue
        for r in s["runs"]:
            r["fp"] = Fingerprint(**r["fingerprint"])
        out[s["study"]] = s["runs"]
    return out


def study_pairs(runs: list[dict]) -> tuple[list[list[float]], list[int]]:
    X, y = [], []
    for i in range(len(runs)):
        for j in range(i + 1, len(runs)):
            a, b = runs[i], runs[j]
            X.append(pair_features(a["fp"], b["fp"], a["instrument_model"], b["instrument_model"]))
            y.append(int(a["batch"] == b["batch"]))
    return X, y


def prob_matrix(model: PairModel, runs: list[dict]) -> np.ndarray:
    return pairwise_probability(model, [r["fp"] for r in runs], [r["instrument_model"] for r in runs])


def baseline_labels(runs: list[dict]) -> dict[str, list]:
    return {
        "all_one_batch": [0] * len(runs),
        "each_run_own_batch": list(range(len(runs))),
        "instrument_model": [r["instrument_model"] for r in runs],
        "read_length": [r["fp"].read_length_mode for r in runs],
    }


def iqr(v: list[float]) -> list[float]:
    return [round(float(np.percentile(v, 25)), 4), round(float(np.percentile(v, 75)), 4)]


def develop() -> None:
    train, val = load({"train"}), load({"val"})
    X = np.array([x for runs in train.values() for x in study_pairs(runs)[0]])
    y = np.array([v for runs in train.values() for v in study_pairs(runs)[1]])
    meta = {
        "status": "q3-frozen",
        "note": "Trained on the Q3 TRAIN split of the v1.1 main study; threshold chosen on VAL. See study/PROTOCOL.md.",
        "seed": SEED,
        "n_train_studies": len(train),
        "n_train_pairs": len(y),
        "train_positive_rate": round(float(y.mean()), 4),
        "train_studies_sha256": hashlib.sha256("\n".join(sorted(train)).encode()).hexdigest(),
    }
    model = fit_pair_model(X, y, meta, seed=SEED)
    multi = {s: r for s, r in val.items() if len({x["batch"] for x in r}) >= 2}
    P = {s: prob_matrix(model, r) for s, r in val.items()}
    grid = []
    for t in THRESHOLDS:
        ari = [adjusted_rand_score([x["batch"] for x in multi[s]], cluster_runs(P[s], t)) for s in multi]
        single = [s for s in val if s not in multi]
        split = sum(len(set(cluster_runs(P[s], t))) >= 2 for s in single)
        grid.append(
            {
                "threshold": t,
                "median_ari_multi": round(float(np.median(ari)), 4),
                "false_split": f"{split}/{len(single)}",
            }
        )
    best = max(grid, key=lambda g: (g["median_ari_multi"], g["threshold"]))  # ties -> higher threshold
    meta["threshold"] = best["threshold"]
    meta["n_val_studies"] = len(val)
    model.meta = meta
    MODEL.write_text(json.dumps(model.to_json(), indent=2) + "\n")
    report = {
        "step": "develop",
        "model": str(MODEL.relative_to(ROOT)),
        "model_sha256": hashlib.sha256(MODEL.read_bytes()).hexdigest(),
        "chosen_threshold": best["threshold"],
        "val_grid": grid,
        "n_train_studies": len(train),
        "n_val_studies": len(val),
        "n_val_multi_flowcell": len(multi),
        "coefficients": dict(zip(model.to_json()["features"], model.to_json()["coef"], strict=True)),
    }
    (OUT / "q3_develop.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({k: v for k, v in report.items() if k != "val_grid"}, indent=1))
    for g in grid:
        print(g)


def calibration(scores: list[float], labels: list[int], bins: int = 10) -> dict:
    s, lab = np.asarray(scores), np.asarray(labels)
    idx = np.minimum((s * bins).astype(int), bins - 1)
    rows, ece = [], 0.0
    for b in range(bins):
        m = idx == b
        if m.any():
            rows.append(
                {
                    "bin": b,
                    "n": int(m.sum()),
                    "mean_p": round(float(s[m].mean()), 4),
                    "obs": round(float(lab[m].mean()), 4),
                }
            )
            ece += m.mean() * abs(s[m].mean() - lab[m].mean())
    return {"ece": round(float(ece), 4), "bins": rows}


def test() -> None:
    if not MODEL.exists():
        sys.exit("no frozen model: run `develop` first")
    path = OUT / "q3_test.json"
    if path.exists():
        sys.exit(f"{path} exists: the test set is scored once. Remove it only with a dated amendment.")
    model = PairModel.load(MODEL)
    t = model.meta["threshold"]
    data = load({"test"})
    scores, labels, per_study = [], [], []
    for s, runs in data.items():
        Xs, ys = study_pairs(runs)
        scores += model.predict_proba(np.array(Xs)).tolist()
        labels += ys
        truth = [r["batch"] for r in runs]
        pred = cluster_runs(prob_matrix(model, runs), t)
        inferred = [f"inferred:{k}" for k in pred]
        cond = [r["condition"] for r in runs]
        v_true = assess(list(zip(cond, truth, strict=True))).verdict
        v_inf = assess(list(zip(cond, inferred, strict=True))).verdict
        per_study.append(
            {
                "study": s,
                "n_runs": len(runs),
                "n_flowcells": len(set(truth)),
                "n_inferred_batches": len(set(pred)),
                "ari_model": adjusted_rand_score(truth, pred),
                **{f"ari_{k}": adjusted_rand_score(truth, v) for k, v in baseline_labels(runs).items()},
                "verdict_true_batches": v_true,
                "verdict_inferred_batches": v_inf,
            }
        )
    multi = [p for p in per_study if p["n_flowcells"] >= 2]
    single = [p for p in per_study if p["n_flowcells"] == 1]
    med = {k: float(np.median([p[f"ari_{k}"] for p in multi])) for k in ["model", *BASELINES]}
    best_base = max(BASELINES, key=lambda k: med[k])
    diff = [p["ari_model"] - p[f"ari_{best_base}"] for p in multi]
    w = wilcoxon(diff, alternative="greater") if any(diff) else None
    oracle = [p["ari_model"] - max(p[f"ari_{k}"] for k in BASELINES) for p in multi]
    single_with_cond = [p for p in single if p["verdict_true_batches"] != "UNRESOLVED"]
    agree = {}
    for p in per_study:
        key = f"{p['verdict_true_batches']} -> {p['verdict_inferred_batches']}"
        agree[key] = agree.get(key, 0) + 1
    result = {
        "step": "test",
        "model_sha256": hashlib.sha256(MODEL.read_bytes()).hexdigest(),
        "threshold": t,
        "n_test_studies": len(per_study),
        "n_test_runs": sum(p["n_runs"] for p in per_study),
        "n_multi_flowcell": len(multi),
        "n_single_flowcell": len(single),
        "pair_roc_auc": round(float(roc_auc_score(labels, scores)), 4) if len(set(labels)) == 2 else None,
        "pair_average_precision": round(float(average_precision_score(labels, scores)), 4),
        "pair_positive_rate": round(float(np.mean(labels)), 4),
        "calibration": calibration(scores, labels),
        "ari_multi_flowcell": {
            k: {"median": round(med[k], 4), "iqr": iqr([p[f"ari_{k}"] for p in multi])} for k in ["model", *BASELINES]
        },
        "h3": {
            "best_baseline": best_base,
            "median_paired_difference": round(float(np.median(diff)), 4),
            "wilcoxon_one_sided_p": None if w is None else float(w.pvalue),
            "supported": bool(w is not None and w.pvalue < 0.05),
            "vs_per_study_best_baseline_median_difference": round(float(np.median(oracle)), 4),
        },
        "safety": {
            "false_split": f"{sum(p['n_inferred_batches'] >= 2 for p in single)}/{len(single)}",
            "false_confounded_single_flowcell": f"{sum(p['verdict_inferred_batches'] == 'CONFOUNDED' for p in single_with_cond)}/{len(single_with_cond)}",
            "false_confounded_all": f"{sum(p['verdict_inferred_batches'] == 'CONFOUNDED' and p['verdict_true_batches'] != 'CONFOUNDED' for p in per_study)}/{len(per_study)}",
            "verdict_true_to_inferred": dict(sorted(agree.items())),
        },
        "per_study": per_study,
    }
    path.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k != "per_study"}, indent=1))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["develop", "test"])
    {"develop": develop, "test": test}[ap.parse_args().step]()
