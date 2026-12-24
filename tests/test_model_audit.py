import numpy as np
from helpers import make_fastq

from batchsentry.audit import ConditionRule, audit_runs, suggest_condition_fields
from batchsentry.model import PAIR_FEATURES, PairModel, cluster_runs, fit_pair_model


def test_cluster_runs_threshold():
    P = np.array([[1, 0.9, 0.1, 0.1], [0.9, 1, 0.1, 0.1], [0.1, 0.1, 1, 0.8], [0.1, 0.1, 0.8, 1]])
    assert cluster_runs(P) == [0, 0, 1, 1]
    assert cluster_runs(P, threshold=0.95) == [0, 1, 2, 3]


def test_model_roundtrip_and_fit():
    rng = np.random.default_rng(0)
    X = rng.normal(size=(200, len(PAIR_FEATURES)))
    y = (X[:, 0] < 0).astype(int)
    m = fit_pair_model(X, y, {"status": "test"})
    m2 = PairModel.from_json(m.to_json())
    assert np.allclose(m.predict_proba(X), m2.predict_proba(X), atol=1e-6)
    assert ((m.predict_proba(X) > 0.5) == y).mean() > 0.9


def test_model_rejects_wrong_feature_set():
    import pytest

    bad = {
        "format": "batchsentry-pair-model/1",
        "features": ["x"],
        "mean": [],
        "scale": [],
        "coef": [],
        "intercept": 0,
        "meta": {},
    }
    with pytest.raises(ValueError):
        PairModel.from_json(bad)


def _two_flowcell_study():
    rows, heads = [], {}
    good = lambda rng, n: "".join(chr(33 + rng.randint(35, 40)) for _ in range(n))
    poor = lambda rng, n: "".join(chr(33 + rng.randint(2, 20)) for _ in range(n))
    for k in range(6):
        acc = f"ERR{k}"
        fc, qual = ("FCAAA", good) if k < 3 else ("FCBBB", poor)
        cond = "treated" if k < 3 else "control"
        rows.append({"run_accession": acc, "sample_title": f"{cond} rep{k}", "instrument_model": "X"})
        heads[acc] = make_fastq(120, lambda i, fc=fc, k=k: f"ERR{k}.{i} A1:7:{fc}:1:1101:{i}:1", seed=k, qual_fn=qual)
    return rows, heads


def test_audit_observed_confounded_and_condition_regex():
    rows, heads = _two_flowcell_study()
    rep = audit_runs(rows, heads, ConditionRule("sample_title", r"^(\w+) rep"))
    assert rep["observed"]["verdict"] == "CONFOUNDED"
    assert {r["observed_batch"] for r in rep["runs"]} == {"fc:FCAAA", "fc:FCBBB"}
    assert rep["inferred"] is None


def test_audit_inference_recovers_batches_with_a_simple_model():
    rows, heads = _two_flowcell_study()
    # hand-set model: different quality profile -> different run
    coef = np.zeros(len(PAIR_FEATURES))
    coef[0] = -5.0
    m = PairModel(np.zeros(len(PAIR_FEATURES)), np.ones(len(PAIR_FEATURES)), coef, 3.0, {"status": "test"})
    rep = audit_runs(rows, heads, ConditionRule("sample_title", r"^(\w+) rep"), model=m)
    inferred = [r["inferred_batch"] for r in rep["runs"]]
    assert inferred[:3] == [inferred[0]] * 3 and inferred[3:] == [inferred[3]] * 3 and inferred[0] != inferred[3]
    assert rep["inferred"]["verdict"] == "CONFOUNDED"


def test_missing_head_gives_unresolved_not_a_guess():
    rows, heads = _two_flowcell_study()
    del heads["ERR4"], heads["ERR5"], heads["ERR3"]
    rep = audit_runs(rows, heads, ConditionRule("sample_title", r"^(\w+) rep"))
    assert rep["observed"]["verdict"] == "UNRESOLVED"


def test_regex_nonmatch_is_unknown():
    assert ConditionRule("sample_title", r"^(tumou?r)").label({"sample_title": "normal 1"}) is None


def test_suggest_condition_fields():
    rows = [{"sample_title": t, "sample_alias": f"s{i}"} for i, t in enumerate(["a", "a", "b", "b"])]
    s = suggest_condition_fields(rows)
    assert [x["field"] for x in s] == ["sample_title"]


def test_cannot_link_only_for_untrimmed_runs():
    from batchsentry.fastq import records_from_gzip_prefix
    from batchsentry.fingerprint import compute_fingerprint
    from batchsentry.model import cannot_link

    a = compute_fingerprint(records_from_gzip_prefix(make_fastq(100, lambda i: f"a{i}", length=50)))
    b = compute_fingerprint(records_from_gzip_prefix(make_fastq(100, lambda i: f"b{i}", length=75)))
    assert cannot_link(a, b)
    from dataclasses import replace

    assert not cannot_link(a, replace(b, read_length_mode_fraction=0.6))  # trimmed: exempt
    assert not cannot_link(a, a)


def test_bundled_model_is_the_frozen_q3_model_with_its_threshold():
    import json
    from importlib import resources
    from pathlib import Path

    bundled = json.loads((resources.files("batchsentry") / "data" / "pair_model.json").read_text())
    frozen = json.loads((Path(__file__).parents[1] / "models" / "pair_model_q3.json").read_text())
    domain = bundled["meta"].pop("domain")
    assert bundled == frozen  # same weights and meta; only the training-range block is added
    assert domain["max_out_fraction"] == 0.5 and len(domain["upper"]) == len(domain["features"])
    m = PairModel.from_json(frozen)
    assert m.meta["status"] == "q3-frozen" and m.threshold == 0.6


def test_inference_is_withheld_outside_the_training_range():
    from dataclasses import replace

    from batchsentry.fastq import records_from_gzip_prefix
    from batchsentry.fingerprint import compute_fingerprint
    from batchsentry.model import DOMAIN_FEATURES, out_of_domain_fraction, within_domain

    fp = compute_fingerprint(records_from_gzip_prefix(make_fastq(100, lambda i: f"a{i}", length=50)))
    far = replace(fp, quality_profile=[q - 25 for q in fp.quality_profile])
    m = PairModel(np.zeros(9), np.ones(9), np.zeros(9), 0.0, {"status": "t"})
    assert out_of_domain_fraction(m, [fp, far], [None, None]) is None and within_domain(m, [fp, far], [None, None])
    m.meta["domain"] = {"features": DOMAIN_FEATURES, "upper": [0.5] * 6, "max_out_fraction": 0.5}
    assert within_domain(m, [fp, fp], [None, None])
    assert out_of_domain_fraction(m, [fp, far], [None, None]) == 1.0
    assert not within_domain(m, [fp, far], [None, None])
