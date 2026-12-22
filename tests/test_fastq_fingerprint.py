from helpers import make_fastq

from seqprovenance.fastq import decompress_prefix, records_from_gzip_prefix
from seqprovenance.fingerprint import MIN_READS, compute_fingerprint


def test_truncated_gzip_keeps_only_complete_records():
    data = make_fastq(500, lambda i: f"A1:1:FC1:1:1101:{i}:1")
    full = records_from_gzip_prefix(data)
    assert len(full) == 500
    cut = records_from_gzip_prefix(data[: len(data) // 3])
    assert 0 < len(cut) < 500
    assert all(len(r.sequence) == len(r.quality) for r in cut)


def test_multi_member_gzip():
    a = make_fastq(10, lambda i: f"a{i}")
    b = make_fastq(10, lambda i: f"b{i}", seed=1)
    assert len(records_from_gzip_prefix(a + b)) == 20


def test_garbage_is_not_parsed():
    assert records_from_gzip_prefix(b"not gzip at all") == []
    assert decompress_prefix(b"") == ""


def test_fingerprint_needs_min_reads():
    few = records_from_gzip_prefix(make_fastq(MIN_READS - 1, lambda i: f"r{i}"))
    assert compute_fingerprint(few) is None


def test_fingerprint_values():
    recs = records_from_gzip_prefix(make_fastq(200, lambda i: f"r{i}", length=60))
    fp = compute_fingerprint(recs)
    assert fp.phred_offset == 33 and fp.read_length_mode == 60 and fp.read_length_mode_fraction == 1.0
    assert len(fp.quality_profile) == 10 and all(30 <= q <= 40 for q in fp.quality_profile)
    assert len(fp.composition) == 40
    assert abs(sum(fp.composition[:4]) - 1) < 1e-6


def test_short_reads_give_none_bins_not_nan():
    import json

    recs = records_from_gzip_prefix(make_fastq(80, lambda i: f"r{i}", length=5))
    fp = compute_fingerprint(recs)
    assert None in fp.quality_profile
    json.dumps(fp.to_dict(), allow_nan=False)  # must be strict JSON
