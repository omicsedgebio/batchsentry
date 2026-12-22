"""Fixed settings of the main study (study/PROTOCOL.md v1.0). Changing any value after the freeze needs a dated amendment."""

SEED = "20261223"
DATE_START = "2014-01-01"
DATE_END = "2024-12-31"  # windows start no later than DATE_END minus 7 days
WINDOW_DAYS = 7
MAX_WINDOWS = 900
HEAD_BYTES = 65536

STRATA = {
    "bulk": {
        "query": 'library_strategy="RNA-Seq" AND library_source="TRANSCRIPTOMIC" AND instrument_platform="ILLUMINA"',
        "library_source": "TRANSCRIPTOMIC",
        "library_strategy": "RNA-Seq",
        "min_runs": 6,
        "max_runs": 96,
        "target": 1000,
        "frame": 1600,
        "store_fingerprints": True,
    },
    "single_cell": {
        "query": 'library_source="TRANSCRIPTOMIC SINGLE CELL" AND instrument_platform="ILLUMINA"',
        "library_source": "TRANSCRIPTOMIC SINGLE CELL",
        "library_strategy": None,
        "min_runs": 4,
        "max_runs": 96,
        "target": 300,
        "frame": 500,
        "store_fingerprints": False,
    },
}

DRY_RUN = {"bulk": 4, "single_cell": 2}  # studies per stratum in a dry run
N_SHARDS = 30
