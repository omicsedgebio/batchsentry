"""Tests for the main-study sampling and estimation code (study/main, PROTOCOL.md v1.1)."""

import itertools
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parents[1] / "study" / "main"))

import aggregate
import frame


def test_windows_cover_the_period_without_overlap():
    w = frame.window_starts()
    assert len(w) == 574
    assert w[0].isoformat() == "2014-01-01"
    assert all((b - a).days == 7 for a, b in itertools.pairwise(w))
    assert w[-1].isoformat() == "2024-12-25"


def test_draw_is_capped_seeded_and_independent_of_order_key():
    studies = {f"PRJNA{i}" for i in range(50)}
    picked = frame.draw(studies, 3)
    assert len(picked) == 3 and picked == frame.draw(set(studies), 3)
    assert frame.draw({"PRJNA1"}, 3) == ["PRJNA1"]
    by_order = sorted(studies, key=frame.order_key)[:3]
    assert picked != by_order


def test_weighted_estimate_uses_design_weights():
    items = [("w1", 10.0, True), ("w2", 1.0, False), ("w2", 1.0, False)]
    r = aggregate.weighted(items, reps=200, seed="t")
    assert r["p_w"] == round(10 / 12, 4)
    assert r["n_windows"] == 2
    assert 0.0 <= r["lo_w"] <= r["p_w"] <= r["hi_w"] <= 1.0


def test_weighted_equals_unweighted_with_equal_weights():
    recs = [{"study": f"S{i}", "window_start": f"w{i}", "weight": 1.0, "x": i < 3} for i in range(10)]
    r = aggregate.proportion(recs, lambda s: s["x"], "t")
    assert r["p"] == r["p_w"] == 0.3
    assert r["k"] == 3 and r["n"] == 10


def test_empty_pool_is_reported_not_crashed():
    r = aggregate.proportion([], lambda s: True, "t")
    assert r["n"] == 0 and r["p"] is None and r["p_w"] is None


def test_index_shows_no_verdict_for_studies_outside_q1():
    base = {"n_fetched": 8, "retains_flowcell": True, "condition_attribute": "tissue"}
    conf = {"assessment_run": {"verdict": "CONFOUNDED"}, "assessment_lane": {"verdict": "BALANCED"}}
    assert aggregate.index_verdict(base | conf, "run") == "CONFOUNDED"
    assert aggregate.index_verdict(base | conf, "lane") == "BALANCED"
    assert aggregate.index_verdict(base | conf | {"retains_flowcell": False}, "run") == "NOT_EVALUABLE:no_flowcell"
    assert aggregate.index_verdict(base | conf | {"n_fetched": 0}, "run") == "NOT_EVALUABLE:no_reads"
    assert aggregate.index_verdict(base | conf | {"condition_attribute": None}, "run") == "NOT_EVALUABLE:no_condition"
