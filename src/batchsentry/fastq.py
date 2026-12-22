"""Read the first records of a (possibly truncated) gzipped FASTQ.

We deliberately fetch only the first few tens of KB of each run (an HTTP byte
range), so the gzip stream is cut mid-way. ``zlib`` can decompress a prefix of a
gzip stream; we keep whatever complete 4-line records come out and drop the
partial last one.
"""

from __future__ import annotations

import zlib
from collections.abc import Iterator
from dataclasses import dataclass


@dataclass(frozen=True)
class FastqRecord:
    header: str
    sequence: str
    quality: str


def decompress_prefix(data: bytes) -> str:
    """Decompress as much of a truncated gzip (or multi-member gzip) prefix as possible."""
    out = bytearray()
    remaining = data
    while remaining:
        d = zlib.decompressobj(16 + zlib.MAX_WBITS)
        try:
            out += d.decompress(remaining)
        except zlib.error:
            break  # corrupt or cut inside a block header: keep what we have
        if not d.eof:
            break  # truncated member: normal for a byte-range prefix
        remaining = d.unused_data  # next gzip member (bgzip / concatenated files)
    return out.decode("ascii", errors="replace")


def parse_fastq_text(text: str, max_records: int | None = None) -> Iterator[FastqRecord]:
    """Yield complete, well-formed records; stop at the first malformed or partial one."""
    lines = text.split("\n")
    n_complete = (len(lines) - 1) // 4 if not text.endswith("\n") else len(lines) // 4
    for count, i in enumerate(range(n_complete), start=1):
        h, s, plus, q = (line.rstrip("\r") for line in lines[4 * i : 4 * i + 4])
        if not h.startswith("@") or not plus.startswith("+") or len(s) != len(q) or not s:
            return  # lost frame: refuse to guess where the next record starts
        yield FastqRecord(h, s, q)
        if max_records is not None and count >= max_records:
            return


def records_from_gzip_prefix(data: bytes, max_records: int | None = None) -> list[FastqRecord]:
    return list(parse_fastq_text(decompress_prefix(data), max_records))
