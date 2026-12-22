# Study protocol: sequencing-batch confounding in public RNA-seq, and recovery of stripped batch information

Status: **FROZEN v1.0, 22 December 2026.** Changes after this date go in the *Amendments* section below, dated, with a reason, and never overwrite the text above it. The frozen settings are in `study/main/config.py` and the condition rule in `src/batchsentry/conditions.py`; their SHA-256 hashes are listed at the end.

The pilot (`study/pilot_results.json`, 22 studies; see README) informed only the sample size, the feature choices and the single-cell stratum. Pilot studies are excluded from the main study.

## Questions
- **Q1 (prevalence).** Among public Illumina RNA-seq studies whose read names keep flowcell IDs and whose samples carry a usable condition attribute, what fraction have a design in which condition cannot be separated from sequencing run (CONFOUNDED), and what fraction are UNBALANCED? Reported separately for bulk and single-cell studies.
- **Q2 (retention).** What fraction of public studies keep original read names (with flowcell IDs) in ENA, by submitting archive (ENA, SRA, DDBJ) and release year?
- **Q3 (recovery, ML).** In bulk studies with intact names, can technical fingerprints recover same-run membership when the names are hidden?

## Hypotheses (falsifiable)
- **H1 (descriptive, no threshold set in advance).** Q1 is an estimate, not a test. We report it whatever it is, including if it is near zero.
- **H3.** On held-out studies, the fingerprint pair model has a higher median per-study ARI against the true flowcell partition than the best of four model-free baselines (all one batch, each run its own batch, instrument model, read length). Test: paired Wilcoxon signed-rank over held-out studies with ≥ 2 flowcells, one-sided, α = 0.05. If H3 fails, the paper reports Q1 and Q2 with observed batches only and states the negative ML result.

## Sampling (fixed before data collection)
- Source: ENA portal API, `read_run`, Illumina only. Two strata:
  - **bulk**: `library_strategy="RNA-Seq"`, `library_source="TRANSCRIPTOMIC"`; studies with 6–96 matching runs; target 1,000 studies; frame 1,600.
  - **single_cell**: `library_source="TRANSCRIPTOMIC SINGLE CELL"`; studies with 4–96 matching runs; target 300 studies; frame 500.
- Frame: random 7-day release windows (`first_public`) between 2014-01-01 and 2024-12-31, drawn without replacement with seed `20261223:<stratum>`, until the frame size is reached (at most 900 windows). Pilot studies are removed.
- Order: studies are ordered by SHA-256 of `20261223:<study accession>`. **The analysis set is the first `target` eligible studies in that order.** Eligibility (run count, platform, source) is checked against the study's full run list at audit time.
- Data read: the first 64 KB of read 1 (`_1.fastq.gz`, or the only file) of every matching run, by HTTP range. No full downloads; reads are never stored. Stored per run: parsed flowcell and lane, name scheme, read count in the head, and (bulk only) the technical fingerprint.
- Runs in GitHub Actions (workflow `main-study`), never on a personal machine. Cost: $0 (standard runners, public repository).

## Batch (Q1, Q2)
- Run-level batch = the majority flowcell ID among the head's read names (Casava 1.8+ and MGI formats only; pre-1.8 names give no batch). Lane level is a secondary analysis.
- A study **retains flowcells** if more than half of its fetched runs have a run-level batch.

## Conditions (Q1)
- Source: BioSamples characteristics of each run's sample. Keys are normalised (lower case; `_`/`-` read as spaces).
- Priority (first group that qualifies is used): disease (disease, disease state, disease status); treatment (treatment, agent, compound, stimulus); genotype (genotype, genotype/variation, genetic modification); phenotype; cell type; cell line; tissue (tissue, organism part, tissue type); developmental stage (developmental stage, dev stage).
- A group qualifies if it labels at least half the runs, with 2–12 distinct values (case-insensitive), and fewer distinct values than labelled runs. Placeholder values (not applicable, missing, unknown, NA, …) count as unlabelled.
- Studies with no qualifying group are condition-UNRESOLVED and excluded from Q1, never guessed. A BioSamples fetch failure leaves that sample unlabelled.
- Only one attribute is used per study. A study can be BALANCED on its first attribute and confounded on another; this is a stated limitation, and a secondary analysis over all qualifying attributes may be added by amendment.

## Verdicts
As implemented in `batchsentry.confounding.assess` at the freeze commit: CONFOUNDED (the condition–batch graph is disconnected), UNBALANCED (connected, bias-corrected Cramér's V ≥ 0.5), BALANCED, SINGLE_BATCH, UNRESOLVED (fewer than two conditions, or a condition with no run of known batch).

## Outcomes
- Q1, per stratum: proportions of CONFOUNDED, UNBALANCED, BALANCED and SINGLE_BATCH among Q1-evaluable studies (retain flowcells, condition chosen, verdict not UNRESOLVED), with Wilson 95% CIs. The **primary outcome** is the bulk CONFOUNDED proportion at run level. Also: CONFOUNDED among multi-batch studies, by release-year bin (2014–16, 2017–19, 2020–22, 2023–24), and at lane level.
- Q2: retention proportions with Wilson 95% CIs, overall, by archive and by year bin.
- Study flow: counts audited, eligible, analysis set, probed, retained, with condition, evaluable.
- Per-study index (`studies.tsv`), released with the paper so anyone can look up a study's verdict.
- Q3 (bulk fingerprints from this run): splits by study, 60/20/20 by SHA-256 of the study accession; test set evaluated once, after the model and threshold are frozen. Per-study ARI (median, IQR), pooled pair ROC AUC and average precision, calibration, and the safety outcomes: **false-split rate** (single-flowcell test studies split into ≥ 2 inferred batches) and the resulting **false-CONFOUNDED rate**. Pilot: 3/11 single-flowcell studies split.

## Known limitations (stated in the paper)
- Read heads cover the first tile(s) of the first lane only; a run spanning several flowcells is summarised by the majority flowcell in its head.
- Sequencing batch is one batch type among many. A BALANCED verdict says nothing about library-prep or extraction batches.
- Conditions come from submitter-supplied attributes, which can be incomplete or wrong; the rule picks one attribute mechanically.
- Window sampling gives each study roughly equal chance per release date, not per run; studies released over several dates are slightly more likely to be drawn.
- Original read names may have been rewritten by submitters. Only formats with a flowcell field are trusted.
- Single-cell read 1 is often the barcode read; it is used for read names only, not fingerprints.

## Freeze record
- Frozen: 22 December 2026, before any main-study data were collected.
- SHA-256 of frozen files (computed at the freeze commit):
  - `study/main/config.py`: `7430944cc41d730eb61d5a3d187d91ae994d335056002d4af415af52022955f0`
  - `src/batchsentry/conditions.py`: `50411791077997c8369108b3b06e253f229bc0f482c4e604976a1aa2a7505c81`
  - `src/batchsentry/confounding.py`: `2cc8dac2a573615d2e35332d4b9a1f7892a6e5451c59c213bc809b867db64e57`
  - `src/batchsentry/readnames.py`: `45802408e24fe2a67d22db379f9214ac4d3b0f6ad3eb0d77304ef49039ca3d59`

## Amendments
None.
