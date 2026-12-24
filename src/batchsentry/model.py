"""Pairwise same-run model and clustering of runs into inferred sequencing batches.

Design choice: instead of classifying runs into named batches (impossible, as
batch names differ per study), we learn whether *two runs from one study* came
off the same sequencing run. That turns every study whose runs keep their
original read names into labelled training pairs for free.

The model is deliberately small: logistic regression on a handful of
interpretable distances between fingerprints. Its weights are plain numbers in
JSON, so the website can run exactly the same model in the browser.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .fingerprint import Fingerprint

PAIR_FEATURES = [
    "quality_profile_dist",
    "low_quality_profile_dist",
    "n_profile_dist",
    "composition_dist",
    "read_length_differs",
    "distinct_quality_diff",
    "poly_g_diff",
    "phred_offset_differs",
    "instrument_model_differs",
]


# Continuous pair features used by the training-range check (binary ones have no range).
DOMAIN_FEATURES = [
    "quality_profile_dist",
    "low_quality_profile_dist",
    "n_profile_dist",
    "composition_dist",
    "distinct_quality_diff",
    "poly_g_diff",
]


def _mean_abs_diff(a: list[float], b: list[float]) -> float:
    x, y = np.asarray(a, float), np.asarray(b, float)
    ok = ~(np.isnan(x) | np.isnan(y))
    return float(np.mean(np.abs(x[ok] - y[ok]))) if ok.any() else 0.0


def pair_features(
    a: Fingerprint, b: Fingerprint, model_a: str | None = None, model_b: str | None = None
) -> list[float]:
    """Distances between two fingerprints. Order matches ``PAIR_FEATURES``.

    ``log1p`` compresses the long tail of distances so a single odd run can't
    dominate the linear model. An unknown instrument model gives 0.5 (unknown),
    not 0 (same) or 1 (different).
    """
    if model_a is None or model_b is None:
        inst = 0.5
    else:
        inst = float(model_a != model_b)
    return [
        math.log1p(_mean_abs_diff(a.quality_profile, b.quality_profile)),
        math.log1p(100 * _mean_abs_diff(a.low_quality_profile, b.low_quality_profile)),
        math.log1p(1000 * _mean_abs_diff(a.n_profile, b.n_profile)),
        math.log1p(100 * _mean_abs_diff(a.composition, b.composition)),
        float(a.read_length_mode != b.read_length_mode),
        math.log1p(abs(a.n_distinct_quality - b.n_distinct_quality)),
        math.log1p(100 * abs(a.poly_g_tail_fraction - b.poly_g_tail_fraction)),
        float(a.phred_offset != b.phred_offset),
        inst,
    ]


@dataclass
class PairModel:
    mean: np.ndarray
    scale: np.ndarray
    coef: np.ndarray
    intercept: float
    meta: dict

    @property
    def threshold(self) -> float:
        """Merge threshold for clustering, frozen with the model (Q3: chosen on validation studies)."""
        return float(self.meta.get("threshold", 0.5))

    def predict_proba(self, features: np.ndarray) -> np.ndarray:
        z = ((np.atleast_2d(features) - self.mean) / self.scale) @ self.coef + self.intercept
        return 1.0 / (1.0 + np.exp(-z))

    def to_json(self) -> dict:
        return {
            "format": "batchsentry-pair-model/1",
            "features": PAIR_FEATURES,
            "mean": self.mean.round(8).tolist(),
            "scale": self.scale.round(8).tolist(),
            "coef": self.coef.round(8).tolist(),
            "intercept": round(float(self.intercept), 8),
            "meta": self.meta,
        }

    @classmethod
    def from_json(cls, d: dict) -> PairModel:
        if d.get("format") != "batchsentry-pair-model/1" or d.get("features") != PAIR_FEATURES:
            raise ValueError("model file does not match this version's feature set")
        return cls(np.array(d["mean"]), np.array(d["scale"]), np.array(d["coef"]), float(d["intercept"]), d["meta"])

    @classmethod
    def load(cls, path: str | Path) -> PairModel:
        return cls.from_json(json.loads(Path(path).read_text()))


def fit_pair_model(X: np.ndarray, y: np.ndarray, meta: dict, seed: int = 20261222) -> PairModel:
    """Fit an L2 logistic regression on standardised pair features.

    Classes are not re-weighted on purpose: we want probabilities that mean what
    they say (calibrated to the within-study pair mix), so that 0.5 is a sensible
    merge threshold for clustering.
    """
    from sklearn.linear_model import LogisticRegression  # training-only dependency

    mean = X.mean(axis=0)
    scale = X.std(axis=0)
    scale[scale == 0] = 1.0
    clf = LogisticRegression(C=1.0, max_iter=1000, random_state=seed)
    clf.fit((X - mean) / scale, y)
    return PairModel(mean, scale, clf.coef_[0], float(clf.intercept_[0]), meta)


def cluster_runs(prob: np.ndarray, threshold: float = 0.5) -> list[int]:
    """Average-linkage agglomerative clustering on a pairwise P(same run) matrix.

    Merge the two clusters with the highest mean pairwise probability until no
    pair of clusters reaches ``threshold``. Returns a label per run (0..k-1, in
    order of first appearance, so output is deterministic).
    """
    n = prob.shape[0]
    clusters: list[list[int]] = [[i] for i in range(n)]
    while len(clusters) > 1:
        best, bi, bj = -1.0, -1, -1
        for i in range(len(clusters)):
            for j in range(i + 1, len(clusters)):
                p = float(prob[np.ix_(clusters[i], clusters[j])].mean())
                if p > best:
                    best, bi, bj = p, i, j
        if best < threshold:
            break
        clusters[bi] = sorted(clusters[bi] + clusters[bj])
        del clusters[bj]
    labels = [0] * n
    for k, members in enumerate(sorted(clusters, key=min)):
        for m in members:
            labels[m] = k
    return labels


UNTRIMMED_FRACTION = 0.95


def cannot_link(a: Fingerprint, b: Fingerprint) -> bool:
    """Physical constraint: one Illumina run has one cycle count.

    If both runs look untrimmed (almost all reads at the modal length) and their
    modal lengths differ, they cannot come from the same sequencing run. The pilot
    model alone under-weighted this (PRJEB2445: 2x50 and 1x100 runs merged).
    Trimmed runs are exempt because trimming breaks the rule.
    """
    return (
        a.read_length_mode != b.read_length_mode
        and a.read_length_mode_fraction >= UNTRIMMED_FRACTION
        and b.read_length_mode_fraction >= UNTRIMMED_FRACTION
    )


def out_of_domain_fraction(
    model: PairModel, fps: list[Fingerprint], instrument_models: list[str | None]
) -> float | None:
    """Fraction of run pairs with any continuous feature above the model's training range.

    None if the model carries no training-range block (then no check is made)."""
    dom = model.meta.get("domain")
    if not dom or len(fps) < 2:
        return None
    cols = [PAIR_FEATURES.index(f) for f in dom["features"]]
    upper = np.asarray(dom["upper"], float)
    n = out = 0
    for i in range(len(fps)):
        for j in range(i + 1, len(fps)):
            f = np.asarray(pair_features(fps[i], fps[j], instrument_models[i], instrument_models[j]))[cols]
            n += 1
            out += bool((f > upper).any())
    return out / n


def within_domain(model: PairModel, fps: list[Fingerprint], instrument_models: list[str | None]) -> bool:
    frac = out_of_domain_fraction(model, fps, instrument_models)
    return frac is None or frac <= float(model.meta["domain"]["max_out_fraction"])


def pairwise_probability(model: PairModel, fps: list[Fingerprint], instrument_models: list[str | None]) -> np.ndarray:
    n = len(fps)
    P = np.eye(n)
    for i in range(n):
        for j in range(i + 1, n):
            if cannot_link(fps[i], fps[j]):
                P[i, j] = P[j, i] = 0.0
                continue
            f = pair_features(fps[i], fps[j], instrument_models[i], instrument_models[j])
            P[i, j] = P[j, i] = float(model.predict_proba(np.array(f))[0])
    return P
