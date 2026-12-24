# Study protocol: sequencing-batch confounding in public RNA-seq, and recovery of stripped batch information

Status: **FROZEN v1.0, 22 December 2026; Amendment 1 (v1.1), 23 December 2026; Amendment 2 (reporting), 24 December 2026; Amendment 3 (Q3 analysis details), 24 December 2026; Amendment 4 (erratum), 24 December 2026.** Changes after this date go in the *Amendments* section below, dated, with a reason, and never overwrite the text above it. The frozen settings are in `study/main/config.py` and the condition rule in `src/batchsentry/conditions.py`; their SHA-256 hashes are listed at the end.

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

### Amendment 1 (v1.1), 23 December 2026: sampling frame spread over every release week

**What happened.** The v1.0 main study ran to completion (GitHub Actions run 51196399399, 22–23 December 2026, 0 study errors). Its frame step stops once the frame size is reached. Bulk RNA-seq is so common that the bulk frame (1,857 studies) filled from **7** random release weeks, and the single-cell frame (539) from **19**. The v1.0 sample is therefore a cluster sample of a few weeks: the bulk analysis set has no studies from 2023–2024 and 844 of 991 probed studies from 2020–2022. Wilson intervals assume independent studies and are too narrow for such a sample, and the year-bin outcomes cannot be estimated. The v1.0 results are kept as recorded and are reported in the paper as the v1.0 run, but they describe only studies first public in those weeks.

**Disclosure.** This amendment was written after the v1.0 results were seen. It changes only how studies are sampled and how proportions are estimated. The condition rule, the verdicts, the batch parsing and the eligibility rules are unchanged (hashes below match the v1.0 freeze record).

**Changes.**
- **Frame.** Every non-overlapping 7-day `first_public` window from 2014-01-01 (574 windows; the last starts 2024-12-25) is queried, in date order. Each study belongs to the first window in which any of its matching runs became public; pilot studies are removed. From each window at most **3** studies are drawn per stratum, by SHA-256 of `20261223:draw:<study accession>` (independent of the analysis-set order key). Each drawn study carries the design weight *n_window / n_drawn*, where *n_window* is the number of the window's new studies. The frame-size stopping rule and `MAX_WINDOWS` are removed.
- **Analysis set.** Unchanged rule: the first `target` eligible studies by SHA-256 of `20261223:<study accession>` (1,000 bulk, 300 single-cell). If fewer are eligible, all eligible studies are used and the shortfall is reported.
- **Estimation.** Every proportion is reported (a) unweighted with a Wilson 95% CI and (b) weighted by the design weight, with a 95% percentile CI from a cluster bootstrap over release windows (2,000 replicates, seeded). The **primary outcome** becomes the weighted bulk CONFOUNDED proportion at run level; the unweighted estimate is reported beside it. Year-bin outcomes are as in v1.0.
- **Dry run.** 3 seeded random windows per stratum.
- Run in GitHub Actions as before; cost $0.

**Added limitation.** A study whose earliest matching run became public before 2014 but which has runs released later is included through its first window inside the period.

**SHA-256 at Amendment 1:**
  - `study/main/config.py`: `5709a3c8c84ac694d4039c4a6a46bbcf2dbd57a3e6e63f35e973a6bb27c5cf23`
  - `study/main/frame.py`: `2169d0cf673218f54895692ca7575dcef44362fe453dc8c4aa037cc5fb47f281`
  - `study/main/aggregate.py`: `a6d4d30a1b662fafe2074bceb94caab43ce1214e23d412b8e1a8e14086b41fa8`
  - `src/batchsentry/conditions.py`, `confounding.py`, `readnames.py`: unchanged from v1.0 (hashes above).

### Amendment 2 (reporting only), 24 December 2026: per-study index shows only verdicts the outcomes use

**What happened.** In the v1.1 run (GitHub Actions run 51420678803), `studies.tsv` listed a verdict for 5 studies that do not retain flowcells (for example PRJNA532462: 2 of 8 runs with a flowcell, shown as CONFOUNDED). These studies were correctly excluded from every Q1 outcome; only the index was misleading.

**Change.** The index now shows a verdict only for studies that pass the Q1 filters, and otherwise the reason: `NOT_EVALUABLE:no_reads` (ENA lists no FASTQ), `NOT_EVALUABLE:no_flowcell`, or `NOT_EVALUABLE:no_condition`. A `q1_evaluable` column is added. No outcome changes: `summary.json` rebuilt from the run's shard outputs with the amended script is identical to the one the run produced.

**Released results.** `study/results/v1.1/summary.json` and `study/results/v1.1/studies.tsv`, rebuilt from the shard artifacts of run 51420678803.

**SHA-256 at Amendment 2:** `study/main/aggregate.py`: `16c51f63fe0a7eafc53ce59396a1233c2cfd02cfde33bc90f802696e51bb6189`. Other files as at Amendment 1.

### Amendment 3 (Q3 analysis details), 24 December 2026, written before any Q3 model was fitted

The Q3 section above leaves some details open. They are fixed here, before training, validation or test results exist. Code: `study/q3/prepare.py`, `study/q3/q3.py`.

- **Data.** Bulk analysis-set studies of the v1.1 run that retain flowcells (481 studies). Within each, runs with both a fingerprint and a run-level flowcell (truth). Studies with at least 3 such runs are used (as in the pilot): 291 train, 101 validation, 86 test. Dataset: `study/results/v1.1/q3_runs.jsonl.gz` (summary statistics only, no reads).
- **Split.** SHA-256 of the study accession modulo 100: < 60 train, < 80 validation, else test.
- **Model.** The pilot's design, unchanged: L2 logistic regression on the 9 pair features of `batchsentry.model`, unweighted pairs, seed 20261224, plus the cycle-count cannot-link rule; average-linkage clustering of the pairwise probability matrix.
- **Threshold.** Chosen on validation only: from 0.30 to 0.90 in steps of 0.05, the threshold with the highest median ARI over validation studies with ≥ 2 flowcells; ties go to the higher threshold (fewer splits). The false-split rate on validation is reported for every threshold.
- **Order.** `q3.py develop` (train + validation; test studies are dropped on load) writes the frozen model `models/pair_model_q3.json` and `study/results/v1.1/q3_develop.json`; these are committed before `q3.py test` runs. `test` refuses to run twice.
- **H3 comparator.** The baseline with the highest median ARI on the test multi-flowcell studies (the strongest of the four). Paired one-sided Wilcoxon signed-rank (SciPy default zero handling), α = 0.05. Also reported: median difference against the per-study best baseline (an oracle comparator, sensitivity only).
- **Safety.** False-split rate on single-flowcell test studies; false-CONFOUNDED rate among single-flowcell test studies with a resolved condition; and the full table of verdicts with true versus inferred batches.
- **Calibration.** Ten equal-width probability bins; expected calibration error.
- If H3 fails, the inferred-batch feature stays labelled experimental, and the paper reports the negative result.

### Amendment 4 (erratum), 24 December 2026: two training studies omitted from the Q3 dataset

**What happened.** Eight studies were drawn into both the bulk and the single-cell strata (the strata are sampled independently, so this is allowed). `study/q3/prepare.py` kept one record per study accession, so for two bulk training studies (PRJNA762170, PRJNA1165770) the single-cell record, which has no fingerprints, replaced the bulk one. Both studies therefore had no runs in `q3_runs.jsonl.gz` and were left out of training: the model was trained on 291 studies instead of 293.

**Effect.** Neither study is in the validation or test split, so the threshold choice and every reported Q3 test result are unaffected. Q1 and Q2 are unaffected (`aggregate.py` separates records by stratum).

**Action.** `prepare.py` now keys records by stratum. The frozen model is **not** retrained, because it has already been tested; `q3_runs.jsonl.gz` is kept as the file the model was trained on, so `q3.py develop` still reproduces it.
