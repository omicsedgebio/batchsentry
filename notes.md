# OmicsSeqProvenance — running log
Status: in progress (v0.1 dev; pilot running)
Started: 2026-12-22 · Last updated: 2026-12-22

## Goal
Tool + study: is condition confounded with sequencing batch in public studies, and can stripped batch info be recovered from technical fingerprints? Publish: GitHub → Zenodo DOI → bioRxiv preprint → website → LinkedIn.

## Done so far
- 2026-12-22: Package scaffold (readnames, fastq, fingerprint, model, confounding, audit, ena, cli); 36 offline tests pass (`pytest -q`); ruff clean.
- 2026-12-22: Bug found by live smoke test on PRJEB2445: pre-1.8 `INSTR_0001` suffix shared by 1x75, 1x100, 2x50 runs -> not a run counter. Fixed: old names give no batch key (fail closed).
- 2026-12-22: Pilot discovery (study/pilot_discover.py, seed 20261222, 40 random 7-day windows 2014–2022): 22/60 studies (37%) keep flowcell IDs in read names (PRJNA 18/55, PRJEB 3/3, PRJDB 1/2). One probe run per study.
- 2026-12-22: Hard byte cap on range reads (CLI and browser).

## Next step
Finish pilot (study/pilot_fingerprints.py -> study/pilot_evaluate.py); record numbers here and in README.

## Decisions
- MIT licence, matching Atlas/OmicsLens (Claude, routine; open core leaves room for hosted paid audits later).
- Name SeqProvenance (no PyPI/GitHub collision found 2026-12-22).
- Logistic pair model on interpretable distances, not a deep model: free labels are within-study pairs, model must run identically in the browser (JSON weights).
- Pilot ≤ ~10 MB FASTQ heads locally; main study only in GitHub Actions (CLAUDE.md compute rules).

## Files touched
All files in this repo.

## Blockers / open questions
- GitHub repo creation, push, Actions, Zenodo: need owner approval.
- PHSA outside-activity disclosure before the preprint.
