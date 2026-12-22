from batchsentry.conditions import choose_condition, normalise_key, sample_attributes


def _runs(values, key="disease"):
    return {f"R{i}": ({key: v} if v is not None else {}) for i, v in enumerate(values)}


def test_first_priority_group_wins():
    ra = {
        f"R{i}": {"disease": d, "tissue": t}
        for i, (d, t) in enumerate([("a", "x"), ("a", "y"), ("b", "x"), ("b", "y")])
    }
    group, labels = choose_condition(ra)
    assert group == "disease" and labels["R0"] == "a" and labels["R2"] == "b"


def test_single_value_falls_through_to_next_group():
    ra = {f"R{i}": {"disease": "healthy", "organism part": t} for i, t in enumerate(["liver", "liver", "lung", "lung"])}
    assert choose_condition(ra)[0] == "tissue"


def test_identifier_like_attribute_is_rejected():
    assert choose_condition(_runs(["a", "b", "c", "d"]))[0] is None


def test_too_few_labelled_runs_is_rejected():
    assert choose_condition(_runs(["a", "b", None, None, None]))[0] is None


def test_missing_markers_and_case_are_normalised():
    group, labels = choose_condition(_runs(["Tumor", "tumor", "normal", "not applicable", "Normal"]))
    assert group == "disease"
    assert labels["R0"] == labels["R1"] and labels["R3"] is None and labels["R2"] == labels["R4"]


def test_biosamples_flattening_and_key_normalisation():
    attrs = sample_attributes({"Organism_Part": [{"text": "liver"}], "cell-type": [{"text": "B cell"}], "bad": "x"})
    assert attrs == {"organism part": "liver", "cell type": "B cell"}
    assert normalise_key("Disease_State") == "disease state"
