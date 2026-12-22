# OmicsSeqProvenance — running log
Status: waiting for approval (GitHub repo/push)
Started: 2026-12-22 · Last updated: 2026-12-22

## Goal
Tool + study: is condition confounded with sequencing batch in public studies, and can stripped batch info be recovered from technical fingerprints? Publish: GitHub → Zenodo DOI → bioRxiv preprint → website → LinkedIn.

## Done so far
- 2026-12-22: Package scaffold (readnames, fastq, fingerprint, model, confounding, audit, ena, cli); 36 offline tests pass (`pytest -q`); ruff clean.
- 2026-12-22: Bug found by live smoke test on PRJEB2445: pre-1.8 `INSTR_0001` suffix shared by 1x75, 1x100, 2x50 runs -> not a run counter. Fixed: old names give no batch key (fail closed).
- 2026-12-22: Pilot discovery (study/pilot_discover.py, seed 20261222, 40 random 7-day windows 2014–2022): 22/60 studies (37%) keep flowcell IDs in read names (PRJNA 18/55, PRJEB 3/3, PRJDB 1/2). One probe run per study.
- 2026-12-22: Hard byte cap on range reads (CLI and browser).

- 2026-12-22: Pilot done: LOSO 22 studies/352 runs, pair AUC 0.84, median ARI 0.46 vs 0.00 baseline; 3/11 single-flowcell over-split. Cannot-link read-length constraint added. Commit 115a89e.

## Next step
Owner approves creating omicsedgebio/seqprovenance and pushing main; then freeze study/PROTOCOL.md (approval) and run the main study in Actions.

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
