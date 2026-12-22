from seqprovenance.confounding import assess, cramers_v_corrected


def test_fully_confounded():
    r = assess([("tumour", "B1"), ("tumour", "B1"), ("normal", "B2"), ("normal", "B2")])
    assert r.verdict == "CONFOUNDED"
    assert len(r.components) == 2 and r.bridging_batches == []


def test_balanced():
    runs = [(c, b) for b in ("B1", "B2") for c in ("a", "b") for _ in range(3)]
    r = assess(runs)
    assert r.verdict == "BALANCED" and r.cramers_v == 0.0


def test_unbalanced_but_estimable():
    # one bridging batch connects otherwise separate groups
    runs = [("a", "B1")] * 6 + [("b", "B2")] * 6 + [("a", "B3"), ("b", "B3")]
    r = assess(runs)
    assert r.verdict == "UNBALANCED" and r.bridging_batches == ["B3"]


def test_three_conditions_partially_confounded():
    # a and b share B1; c is alone on B2 -> c vs (a,b) not estimable
    r = assess([("a", "B1"), ("b", "B1"), ("a", "B1"), ("c", "B2"), ("c", "B2")])
    assert r.verdict == "CONFOUNDED"
    assert r.components[0]["conditions"] == ["a", "b"] and r.components[1]["conditions"] == ["c"]


def test_single_batch():
    assert assess([("a", "B1"), ("b", "B1")]).verdict == "SINGLE_BATCH"


def test_unresolved_when_a_condition_has_no_known_batch():
    r = assess([("a", "B1"), ("a", "B2"), ("b", None)])
    assert r.verdict == "UNRESOLVED" and "b" in r.reason


def test_unresolved_with_one_condition():
    assert assess([("a", "B1"), ("a", "B2")]).verdict == "UNRESOLVED"


def test_unknown_conditions_ignored_not_merged():
    r = assess([("a", "B1"), ("b", "B1"), (None, "B2")])
    assert r.conditions == ["a", "b"] and r.verdict == "SINGLE_BATCH"


def test_cramers_v_edges():
    assert cramers_v_corrected([[5, 0], [0, 5]]) == 1.0
    assert cramers_v_corrected([[5, 5]]) is None
