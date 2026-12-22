"""Parse sequencing read names into their physical origin (instrument, run, flowcell, lane, basecaller).

Why this module exists: the original read name is the only place most public
runs record which flowcell and lane a read came from. Archives keep it
inconsistently (ENA often keeps it after the archive accession; NCBI usually
replaces it). We parse only formats we recognise and return ``None`` fields
otherwise, so a downstream audit can say UNRESOLVED instead of guessing.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

# Casava 1.8+ (also NovaSeq, NextSeq, MiSeq, HiSeq X/4000, Element AVITI in
# Illumina-compatible mode): INSTRUMENT:RUN:FLOWCELL:LANE:TILE:X:Y
_CASAVA18 = re.compile(
    r"^(?P<instrument>[A-Za-z0-9_\-]+):(?P<run>\d+):(?P<flowcell>[A-Za-z0-9\-]+):"
    r"(?P<lane>\d+):(?P<tile>\d+):\d+:\d+(?:[#/ ].*)?$"
)

# Pre-1.8 Illumina: INSTRUMENT[_RUN]:LANE:TILE:X:Y[#INDEX][/READ]
# e.g. HWI-BRUNOP16X_0001:6:1:1059:1127#0/1 or HWUSI-EAS100R:6:73:941:1973#0/1
_ILLUMINA_OLD = re.compile(
    r"^(?P<instrument>[A-Za-z0-9\-]+?)(?:_(?P<run>\d+))?:(?P<lane>\d+):(?P<tile>\d+):"
    r"-?\d+:-?\d+(?:#[^/\s]*)?(?:/[12])?$"
)

# MGI / BGI DNBSEQ: FLOWCELL L LANE C COL R ROW ... e.g. V300012345L1C001R0010000001/1
_MGI = re.compile(r"^(?P<flowcell>[A-Z]{1,2}\d{6,12})L(?P<lane>\d)C\d{3}R\d{3}\d+(?:/[12])?$")

# Oxford Nanopore. MinKNOW/Guppy headers carry key=value pairs
# ("runid=... flow_cell_id=FAP12345 basecall_model_version_id=dna_r9.4.1_450bps_hac");
# Dorado FASTQ carries SAM-style tags, where the read group is "<runid>_<model>[_<barcode>]".
_ONT_KV = re.compile(r"\b(runid|flow_cell_id|basecall_model_version_id|model_version_id)=(\S+)")
_DORADO_RG = re.compile(r"\bRG:Z:(?P<runid>[0-9a-f]{16,64})_(?P<model>\S+)")

# Archive-assigned prefixes that come before the original name.
_ARCHIVE_PREFIX = re.compile(r"^[SED]RR\d+(?:\.\d+)+$")


@dataclass(frozen=True)
class ReadOrigin:
    """Where a read was physically sequenced. ``None`` means unknown, never 'absent'."""

    scheme: str  # casava18 | illumina_old | mgi | ont | unresolved
    instrument: str | None = None
    run: str | None = None
    flowcell: str | None = None
    lane: str | None = None
    tile: str | None = None
    basecall_model: str | None = None

    @property
    def resolved(self) -> bool:
        return self.scheme != "unresolved"

    def batch_key(self, level: str = "run") -> str | None:
        """Batch identifier at a chosen level.

        ``run``: one sequencing run. Illumina/MGI: the flowcell ID. Nanopore: the
        flowcell ID, or else the MinKNOW run ID (unique per run).
        ``lane``: run plus lane (Illumina/MGI only).
        ``basecaller``: the basecalling model (nanopore only), for version-drift checks.
        Returns ``None`` if the name lacks what that level needs.
        """
        if level not in {"run", "lane", "basecaller"}:
            raise ValueError(f"unknown batch level: {level!r}")
        if level == "basecaller":
            return f"model:{self.basecall_model}" if self.basecall_model else None
        if self.scheme == "ont":
            if level == "lane":
                return None
            if self.flowcell:
                return f"fc:{self.flowcell}"
            return f"run:{self.run}" if self.run else None
        if not self.flowcell:
            # Pre-Casava-1.8 names carry INSTRUMENT_NNNN, but NNNN is not a reliable run
            # counter: in PRJEB2445 (Illumina Body Map) 1x75, 1x100 and 2x50 runs, which
            # cannot share a flowcell, all read "HWI-BRUNOP16X_0001". Without a flowcell
            # ID we refuse to name a batch.
            return None
        run_key = f"fc:{self.flowcell}"
        if level == "run":
            return run_key
        return f"{run_key}:L{self.lane}" if self.lane else None


UNRESOLVED = ReadOrigin(scheme="unresolved")


def _candidate_names(header: str) -> list[str]:
    """Return the parts of a FASTQ header that could be the original read name."""
    text = header.removeprefix("@")
    tokens = text.strip().split()
    if not tokens:
        return []
    if _ARCHIVE_PREFIX.match(tokens[0]):
        # ENA: "@ERR030861.1 HWI-...:6:1:1059:1127#0/1"; NCBI-stripped: "@SRR1.1 1/1".
        return tokens[1:2]
    return tokens[:1]


def _parse_ont(header: str) -> ReadOrigin | None:
    kv = dict(_ONT_KV.findall(header))
    run = kv.get("runid")
    flowcell = kv.get("flow_cell_id")
    model = kv.get("basecall_model_version_id") or kv.get("model_version_id")
    m = _DORADO_RG.search(header)
    if m:
        run = run or m["runid"]
        model = model or m["model"]
    if not (run or flowcell or model):
        return None
    return ReadOrigin("ont", None, run, flowcell, None, None, model)


def parse_read_name(header: str) -> ReadOrigin:
    """Parse one FASTQ header line. Unknown formats return ``UNRESOLVED``."""
    ont = _parse_ont(header)
    if ont is not None:
        return ont
    for name in _candidate_names(header):
        m = _CASAVA18.match(name)
        if m:
            return ReadOrigin("casava18", m["instrument"], m["run"], m["flowcell"], m["lane"], m["tile"])
        m = _ILLUMINA_OLD.match(name)
        if m:
            return ReadOrigin("illumina_old", m["instrument"], m["run"], None, m["lane"], m["tile"])
        m = _MGI.match(name)
        if m:
            return ReadOrigin("mgi", None, None, m["flowcell"], m["lane"], None)
    return UNRESOLVED
