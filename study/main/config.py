"""Fixed settings of the main study (study/PROTOCOL.md, v1.0 frozen 2026-12-22; Amendment 1 = v1.1, 2026-12-23).
Changing any value needs a dated amendment."""

PROTOCOL_VERSION = "1.1"

SEED = "20261223"
DATE_START = "2014-01-01"
DATE_END = "2024-12-31"
WINDOW_DAYS = 7  # v1.1: every non-overlapping 7-day window from DATE_START (574 windows), not a random subset
BOOTSTRAP_REPS = 2000  # v1.1: cluster bootstrap over release windows for weighted estimates
HEAD_BYTES = 65536

STRATA = {
    "bulk": {
        "query": 'library_strategy="RNA-Seq" AND library_source="TRANSCRIPTOMIC" AND instrument_platform="ILLUMINA"',
        "library_source": "TRANSCRIPTOMIC",
        "library_strategy": "RNA-Seq",
        "min_runs": 6,
        "max_runs": 96,
        "target": 1000,
        "window_cap": 3,  # v1.1: at most this many studies drawn per window
        "store_fingerprints": True,
    },
    "single_cell": {
        "query": 'library_source="TRANSCRIPTOMIC SINGLE CELL" AND instrument_platform="ILLUMINA"',
        "library_source": "TRANSCRIPTOMIC SINGLE CELL",
        "library_strategy": None,
        "min_runs": 4,
        "max_runs": 96,
        "target": 300,
        "window_cap": 3,
        "store_fingerprints": False,
    },
}

DRY_RUN = {"bulk": 4, "single_cell": 2}  # studies per stratum in a dry run
DRY_RUN_WINDOWS = 3  # windows per stratum in a dry run (random, seeded)
N_SHARDS = 30
