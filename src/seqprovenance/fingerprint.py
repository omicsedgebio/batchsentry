"""Technical fingerprint of a sequencing run, computed from its first reads.

The idea: reads from one sequencing run share instrument- and run-specific
technical traits, such as the quality-by-cycle curve, the quality alphabet
(binned instruments emit only a few values), where Ns appear, poly-G tails on
two-colour chemistry, and the library-prep base-composition bias in the first
cycles. None of these depends on the read name, so they remain when the archive
has stripped it.

Caveat (recorded in the README): the head of an archived FASTQ usually comes
from the first tile(s) of the first lane, so the fingerprint describes that
slice of the run, not the whole run. It is the same slice for every run, which
keeps fingerprints comparable.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import asdict, dataclass

import numpy as np

from .fastq import FastqRecord

N_POSITION_BINS = 10  # quality / N profiles in relative read position
N_COMPOSITION_CYCLES = 10  # library-prep bias lives in the first cycles
MIN_READS = 50  # below this the fingerprint is too noisy to use


@dataclass(frozen=True)
class Fingerprint:
    n_reads: int
    phred_offset: int  # 33 or 64; 0 if undetermined
    read_length_mode: int
    read_length_mode_fraction: float
    n_distinct_quality: int
    quality_profile: list[float | None]  # mean Phred per relative-position bin
    low_quality_profile: list[float | None]  # fraction of Phred <= 2 per bin
    n_profile: list[float | None]  # fraction of N per bin
    composition: list[float]  # A,C,G,T fractions for cycles 1..N_COMPOSITION_CYCLES (flattened)
    poly_g_tail_fraction: float  # reads ending in >= 10 G (two-colour no-signal artefact)

    def to_dict(self) -> dict:
        return asdict(self)


def _phred_offset(qualities: list[str]) -> int:
    lo = min(min(q) for q in qualities)
    hi = max(max(q) for q in qualities)
    if ord(lo) < 59:
        return 33  # characters below ';' only exist in Phred+33
    if ord(hi) <= 75:
        return 33  # Phred+33 tops out at 'J'/'K' (Q41/42); Phred+64 that low would mean Q<=11 everywhere
    if ord(lo) >= 64:
        return 64
    return 0  # ambiguous; treated as 33 for profiles but flagged


def _bin_means(values_per_read: list[np.ndarray]) -> np.ndarray:
    """Average a per-cycle quantity into N_POSITION_BINS relative-position bins."""
    sums = np.zeros(N_POSITION_BINS)
    counts = np.zeros(N_POSITION_BINS)
    for v in values_per_read:
        if len(v) == 0:
            continue
        bins = np.minimum((np.arange(len(v)) * N_POSITION_BINS) // len(v), N_POSITION_BINS - 1)
        sums += np.bincount(bins, weights=v, minlength=N_POSITION_BINS)
        counts += np.bincount(bins, minlength=N_POSITION_BINS)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = np.where(counts > 0, sums / counts, np.nan)
    return out


def _r(values, ndigits: int) -> list[float | None]:
    """Round for storage; empty bins (NaN) become None so the JSON stays valid."""
    return [None if np.isnan(x) else round(float(x), ndigits) for x in values]


def compute_fingerprint(records: list[FastqRecord]) -> Fingerprint | None:
    """Return a fingerprint, or ``None`` if there are too few reads to be meaningful."""
    if len(records) < MIN_READS:
        return None
    quals = [r.quality for r in records]
    offset = _phred_offset(quals)
    base = offset or 33
    phred = [np.frombuffer(q.encode("ascii"), dtype=np.uint8).astype(float) - base for q in quals]
    is_n = [np.frombuffer(r.sequence.upper().encode("ascii"), dtype=np.uint8) == ord("N") for r in records]

    lengths = Counter(len(r.sequence) for r in records)
    mode_len, mode_count = max(lengths.items(), key=lambda kv: (kv[1], kv[0]))

    distinct_q = len(set("".join(quals)))

    comp = np.zeros((N_COMPOSITION_CYCLES, 4))
    for r in records:
        for i, b in enumerate(r.sequence[:N_COMPOSITION_CYCLES].upper()):
            j = "ACGT".find(b)
            if j >= 0:
                comp[i, j] += 1
    row_sums = comp.sum(axis=1, keepdims=True)
    comp = np.divide(comp, row_sums, out=np.zeros_like(comp), where=row_sums > 0)

    poly_g = sum(r.sequence.upper().endswith("G" * 10) for r in records) / len(records)

    return Fingerprint(
        n_reads=len(records),
        phred_offset=offset,
        read_length_mode=int(mode_len),
        read_length_mode_fraction=round(mode_count / len(records), 6),
        n_distinct_quality=distinct_q,
        quality_profile=_r(_bin_means(phred), 4),
        low_quality_profile=_r(_bin_means([(p <= 2).astype(float) for p in phred]), 6),
        n_profile=_r(_bin_means([n.astype(float) for n in is_n]), 6),
        composition=[round(float(x), 6) for x in comp.flatten()],
        poly_g_tail_fraction=round(poly_g, 6),
    )
