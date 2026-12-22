# BatchSentry

**Checks whether public sequencing studies confound biology with sequencing batch.**

Was the condition sequenced on its own flowcell? BatchSentry audits a public sequencing study (ENA/SRA) for confounding between the biological condition and sequencing batch.

Status: **v0.1, in development.** Not released. The fingerprint model is an unvalidated pilot.

## Why
When every sample of one condition was sequenced on one flowcell and every sample of the other condition on another, condition and batch are confounded. No batch correction can separate them (see the mouse ENCODE reanalysis, [Gilad & Mizrahi-Man 2015](https://f1000research.com/articles/4-121)). The information needed to check this usually exists: Illumina and MGI read names carry the flowcell ID. But it is rarely looked at, and archives keep it inconsistently.

## What it does
1. Fetches run metadata from the ENA portal API, plus **only the first 64 KB** of each run's FASTQ (an HTTP byte range, a few hundred reads).
2. **Observed batch**: parses read names. Casava 1.8+ and MGI names give a flowcell ID. Anything else is `UNRESOLVED`, never guessed.
3. **Inferred batch (experimental)**: for runs whose names were stripped, a small logistic model compares technical fingerprints between runs and clusters runs that look like the same sequencing run. Fingerprints are quality-by-cycle profiles, the quality alphabet, N positions, early-cycle base composition and poly-G tails.
4. **Design verdict**:
   - `CONFOUNDED`: the condition–batch graph is disconnected, so some condition contrasts are not estimable alongside batch. This is an exact check.
   - `UNBALANCED`: the contrasts are estimable, but bias-corrected Cramér's V ≥ 0.5. The threshold is a judgement call.
   - `BALANCED`, `SINGLE_BATCH`, or `UNRESOLVED` (missing batch or condition information).

## What it is not
- Not batch correction, and not a quality score for a study.
- It covers sequencing batch only. Library-prep, extraction or processing batches can still confound a design that passes.
- Not validated. See `study/PROTOCOL.md` for the planned evaluation.

## Install and run
```bash
python3.11 -m venv .venv
.venv/bin/pip install -e '.[dev]'
.venv/bin/batchsentry fields PRJEB2445
.venv/bin/batchsentry audit PRJEB2445 --condition-field experiment_title --condition-regex '(paired end|sequencing:)' -o report.json
```
To supply your own condition labels instead, pass `--conditions labels.tsv`, a TSV with `run_accession` and `condition` columns.

Tests (offline; live ENA tests are opt-in with `-m network`):
```bash
.venv/bin/pytest -q
```

## Browser edition
The same logic runs in the browser on omicsedge.bio (BatchSentry page under Tools, in development). It is a TypeScript port, parity-tested against `scripts/make_golden.py`.

## Layout
| Path | What |
|---|---|
| `src/batchsentry/readnames.py` | Read-name formats → instrument / flowcell / lane |
| `src/batchsentry/fastq.py` | Records from a truncated gzip prefix |
| `src/batchsentry/fingerprint.py` | Per-run technical fingerprint |
| `src/batchsentry/model.py` | Pairwise same-run model, clustering, JSON export |
| `src/batchsentry/confounding.py` | Identifiability and imbalance verdict |
| `src/batchsentry/audit.py`, `ena.py`, `cli.py` | Orchestration, archive client, command line |
| `study/` | Pilot scripts, the draft protocol for the main study |
| `models/` | Model files (pilot only, for now) |
| `paper/` | Manuscript outline |

## Pilot (small; sizes the effect, does not establish it)
22 public RNA-seq studies (352 runs) whose ENA read names keep flowcell IDs, sampled at random (seed 20261222) from 60 probed studies. Names were hidden from the model; evaluation was leave-one-study-out. Files: `study/pilot_results.json`, `study/pilot_candidates.tsv`.

| Measure | Fingerprint model | Best model-free baseline |
|---|---|---|
| Studies keeping flowcell IDs in read names | 22 / 60 probed (37%) | |
| Same-flowcell pair ROC AUC | 0.84 (positive rate 0.59) | n/a |
| Per-study ARI, 11 multi-flowcell studies (median / mean) | 0.46 / 0.51 | 0.00 / 0.21 (read length) |
| Perfect recovery (ARI = 1) | 4 / 11 | 1 / 11 |
| All runs wrongly merged into one batch | 3 / 11 | n/a |
| Single-flowcell studies wrongly split | 3 / 11 | n/a |

Takeaways: there is real signal, but the model also over-splits. Inferred batches can raise false CONFOUNDED alarms, so they are labelled experimental everywhere. The main study (`study/PROTOCOL.md`) pre-specifies the false-split rate as an outcome.

## Limitations
- FASTQ heads usually come from the first tile(s) of the first lane. A run spanning several flowcells is summarised by the majority flowcell in its head.
- Pre-Casava-1.8 Illumina names (`INSTRUMENT_NNNN:lane:…`) are not used for batches: the `_NNNN` suffix is not a reliable run counter. In PRJEB2445, 1×75, 1×100 and 2×50 runs all read `_0001`.
- Conditions come from one metadata field (plus an optional pattern) or a user table. BioSamples attributes are planned.

## Licence and citation
MIT. Citation metadata is in `CITATION.cff`. A DOI will be added at the first release.
