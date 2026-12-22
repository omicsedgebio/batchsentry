import pytest

from seqprovenance.readnames import parse_read_name


def test_casava18_with_ena_prefix():
    o = parse_read_name("@ERR1.1 A00123:45:HABCDEFXY:2:1101:1000:2000 1:N:0:ACGT")
    assert (o.scheme, o.instrument, o.run, o.flowcell, o.lane) == ("casava18", "A00123", "45", "HABCDEFXY", "2")
    assert o.batch_key("run") == "fc:HABCDEFXY"
    assert o.batch_key("lane") == "fc:HABCDEFXY:L2"


def test_casava18_bare():
    o = parse_read_name("@NB501234:12:HXYZ123:1:11101:5000:1000 2:N:0:1")
    assert o.flowcell == "HXYZ123" and o.lane == "1"


def test_old_illumina_with_run_number():
    o = parse_read_name("@ERR030861.1 HWI-BRUNOP16X_0001:6:1:1059:1127#0/1")
    assert (o.scheme, o.instrument, o.run, o.flowcell, o.lane) == ("illumina_old", "HWI-BRUNOP16X", "0001", None, "6")
    # the _0001 suffix is not a trustworthy run counter (see readnames.batch_key)
    assert o.batch_key("run") is None and o.batch_key("lane") is None


def test_old_illumina_without_run_number_cannot_separate_runs():
    o = parse_read_name("@HWUSI-EAS100R:6:73:941:1973#0/1")
    assert o.resolved and o.run is None
    assert o.batch_key("run") is None  # fail closed: one instrument can host many runs


def test_mgi():
    o = parse_read_name("@V300012345L1C001R0010000001/1")
    assert (o.scheme, o.flowcell, o.lane) == ("mgi", "V300012345", "1")


@pytest.mark.parametrize(
    "header",
    ["@SRR24223652.1 1/1", "@SRR1.1 length=100", "@SRR1.1", "@read_42", "@", "", "@ZK1:00001:00010"],
)
def test_stripped_or_unknown_names_are_unresolved(header):
    o = parse_read_name(header)
    assert not o.resolved and o.batch_key("run") is None


def test_bad_level_raises():
    with pytest.raises(ValueError):
        parse_read_name("@A:1:FC:1:1:1:1").batch_key("tile")
