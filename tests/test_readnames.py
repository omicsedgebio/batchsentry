import pytest

from batchsentry.readnames import parse_read_name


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


def test_ont_minknow_header():
    h = (
        "@ERR9.1 3f2c1b2a-1111-2222-3333-444455556666 runid=a1b2c3d4e5f6 read=12 ch=301 "
        "start_time=2021-05-01T10:00:00Z flow_cell_id=FAP12345 protocol_group_id=x sample_id=y "
        "basecall_model_version_id=dna_r9.4.1_450bps_hac"
    )
    o = parse_read_name(h)
    assert (o.scheme, o.run, o.flowcell, o.basecall_model) == (
        "ont",
        "a1b2c3d4e5f6",
        "FAP12345",
        "dna_r9.4.1_450bps_hac",
    )
    assert o.batch_key("run") == "fc:FAP12345"
    assert o.batch_key("lane") is None
    assert o.batch_key("basecaller") == "model:dna_r9.4.1_450bps_hac"


def test_ont_runid_only_is_a_run_batch():
    o = parse_read_name("@3f2c1b2a-1111-2222-3333-444455556666 runid=deadbeef01 read=1 ch=5")
    assert o.batch_key("run") == "run:deadbeef01" and o.batch_key("basecaller") is None


def test_dorado_read_group_tag():
    h = "@3f2c1b2a-1111-2222-3333-444455556666 st:Z:2024-01-01T00:00:00Z RG:Z:0123456789abcdef0123_dna_r10.4.1_e8.2_400bps_sup@v4.3.0"
    o = parse_read_name(h)
    assert o.run == "0123456789abcdef0123" and o.basecall_model == "dna_r10.4.1_e8.2_400bps_sup@v4.3.0"


def test_bare_ont_uuid_is_unresolved():
    assert not parse_read_name("@ERR9.1 3f2c1b2a-1111-2222-3333-444455556666").resolved


def test_basecaller_level_none_for_illumina():
    assert parse_read_name("@A1:1:FC1:1:1101:1:1").batch_key("basecaller") is None
