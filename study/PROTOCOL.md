# Study protocol: sequencing-batch confounding in public RNA-seq, and recovery of stripped batch information

Status: **DRAFT v0.1**, not frozen. Freezing needs owner approval; after freezing, changes go in a dated amendment section and never overwrite.
Pilot results (study/pilot_results.json, 22 studies; see README) informed only the sample-size and feature choices below. Pilot studies are excluded from the test set.

## Questions
- **Q1 (prevalence).** In public bulk RNA-seq studies whose read names keep flowcell IDs, what fraction have conditions that cannot be separated from sequencing run (CONFOUNDED), and what fraction are UNBALANCED?
- **Q2 (retention).** What fraction of public studies keep original read names in ENA, by submitting archive (ENA, SRA, DDBJ) and release year?
- **Q3 (recovery, ML).** In studies whose names were stripped, can technical fingerprints recover same-run membership? We estimate this on studies with intact names, with the names hidden.

## Hypotheses (falsifiable)
- **H3.** On held-out studies, the fingerprint pair model has a higher median per-study ARI against the true flowcell partition than the best of four model-free baselines (all one batch, each run its own batch, instrument model, read length). Test: paired Wilcoxon signed-rank over held-out studies with ≥ 2 flowcells, one-sided, α = 0.05.
- If H3 fails, the paper reports Q1 and Q2 with observed batches only, and states the negative ML result.

## Sampling (fixed before data collection)
- Source: ENA portal API, `read_run`, `library_strategy="RNA-Seq"`, `library_source="TRANSCRIPTOMIC"`, `instrument_platform="ILLUMINA"`.
- Sampling frame: release dates 2014-01-01 to 2024-12-31, sampled in random 7-day windows (seed 20261223). Studies with 6–96 runs.
- Target: 1,000 studies probed for name retention (Q2). All with flowcell IDs are fingerprinted (Q1, Q3).
- Data read: the first 64 KB of read 1 of each run, by HTTP range. No full downloads. Fingerprints and parsed flowcells are stored; reads are not.
- Runs in GitHub Actions, never on a personal machine. Estimated cost: $0 on public-repo Actions minutes.

## Splits (Q3)
- Split by study, never by run. 60% train, 20% validation (threshold and regularisation), 20% test, assigned by SHA-256 of the study accession (seed-free, reproducible).
- The test set is evaluated once, after the model and threshold are frozen.

## Conditions (Q1)
- The condition comes from BioSamples attributes, in this fixed priority: `disease`, `treatment`, `genotype`, `cell type`, `tissue`/`organism part`. The first attribute that takes 2–12 distinct values across the study's samples is used. This is pre-specified because no attribute is universally present.
- Studies with no such attribute are reported as condition-UNRESOLVED and excluded from Q1, never guessed.
- Sensitivity analysis: sample-title parsing with a fixed rule set, reported separately.

## Outcomes
- Q1: proportions with Wilson 95% CIs, overall and by release year and instrument family.
- Q2: retention proportions with Wilson 95% CIs by archive and year.
- Q3: per-study ARI (median, IQR), pooled pair ROC AUC and average precision, and calibration (reliability curve) on the test set.
- Q3 safety outcome (added after the pilot, before freezing): the **false-split rate**, the share of single-flowcell test studies split into ≥ 2 inferred batches, and the resulting **false-CONFOUNDED rate** when inferred batches are combined with the study's real conditions. Pilot: 3/11 single-flowcell studies split.

## Known limitations (stated in the paper)
- Read heads cover the first tile(s) of the first lane only.
- A run spanning several flowcells is summarised by the majority flowcell in its head.
- Sequencing batch is one batch type among many. A BALANCED verdict says nothing about library-prep or extraction batches.
- Original read names may have been rewritten by submitters. Only formats with a flowcell field are trusted.
