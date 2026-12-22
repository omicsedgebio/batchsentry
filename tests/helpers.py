"""Synthetic FASTQ builders for offline tests (no real data in the repo)."""

import gzip
import random


def make_fastq(n: int, header_fn, length: int = 50, seed: int = 0, qual_fn=None) -> bytes:
    rng = random.Random(seed)
    out = []
    for i in range(n):
        seq = "".join(rng.choice("ACGT") for _ in range(length))
        q = qual_fn(rng, length) if qual_fn else "".join(chr(33 + rng.randint(30, 40)) for _ in range(length))
        out.append(f"@{header_fn(i)}\n{seq}\n+\n{q}\n")
    return gzip.compress("".join(out).encode())
