"""Pilot step 2: fingerprint every run of the studies whose read names keep a flowcell ID.

Stores fingerprints and observed flowcells only (no reads). Output: study/out/pilot_fingerprints.jsonl
"""

import csv
import json
import sys
import time
from pathlib import Path

from batchsentry import ena
from batchsentry.audit import observed_batch
from batchsentry.fastq import records_from_gzip_prefix
from batchsentry.fingerprint import compute_fingerprint

HEAD_BYTES = 32768
OUT_DIR = Path(__file__).parent / "out"


def main() -> None:
    cands = list(csv.DictReader((OUT_DIR / "pilot_candidates.tsv").open(), delimiter="\t"))
    studies = [c["study_accession"] for c in cands if c["has_flowcell"] == "True"]
    with (OUT_DIR / "pilot_fingerprints.jsonl").open("w") as out:
        for study in studies:
            for row in ena.run_metadata(study):
                url = ena.first_fastq_url(row)
                rec = {
                    "study": study,
                    "run": row["run_accession"],
                    "instrument_model": row["instrument_model"],
                    "library_layout": row["library_layout"],
                    "fingerprint": None,
                    "flowcell": None,
                }
                if url:
                    try:
                        recs = records_from_gzip_prefix(ena.fetch_head(url, HEAD_BYTES))
                        fp = compute_fingerprint(recs)
                        rec["fingerprint"] = fp.to_dict() if fp else None
                        rec["flowcell"], rec["scheme"], rec["keys"] = observed_batch([r.header for r in recs], "run")
                    except Exception as exc:  # noqa: BLE001
                        rec["error"] = f"{type(exc).__name__}: {exc}"
                out.write(json.dumps(rec, sort_keys=True) + "\n")
                time.sleep(ena.POLITE_DELAY_S)
            print(study, file=sys.stderr)


if __name__ == "__main__":
    main()
