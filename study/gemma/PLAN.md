# Comparing BatchSentry with Gemma: plan

Written 24 December 2026, after the main results and Gemma's overall rates were known, but before any paired verdict was looked at. Only the number of shared studies had been counted: 82 bulk (39 assessable by us) and 1 single-cell. Not part of the main protocol.

**What this can show.** Gemma (https://gemma.msl.ubc.ca) also reads batches from FASTQ headers, so this checks our implementation against an independent one. It does not check either against the laboratory truth.

**Studies.** Bulk studies in the v1.1 analysis set whose GEO series is in Gemma as exactly one RNA-seq dataset. Series that Gemma splits into several datasets are excluded and counted.

**Gemma status groups**
- Informative headers: SINGLE_BATCH_SUCCESS, NO_BATCH_EFFECT_SUCCESS, BATCH_CORRECTED_SUCCESS, BATCH_EFFECT_FAILURE, BATCH_EFFECT_UNDETERMINED_FAILURE, SINGLETON_BATCHES_FAILURE.
- Uninformative: UNINFORMATIVE_HEADERS_FAILURE.
- Left out of the header comparison, counted: NO_BATCH_INFO, PROBLEMATIC_BATCH_INFO_FAILURE.
- Usable for confounding: the informative group without SINGLETON_BATCHES_FAILURE.

**Comparisons**
1. Headers: our `retains_flowcell` against informative or uninformative.
2. Number of batches: single or several, in studies assessable by us and usable in Gemma.
3. Confounding (main comparison): our CONFOUNDED against Gemma's confound flag, in the same studies. Repeated with our CONFOUNDED or UNBALANCED.

For each: the 2 x 2 table, percent agreement with a Wilson interval, and Cohen's kappa. No significance tests.

**Disagreements.** Every disagreement in comparisons 2 and 3 is inspected and given one cause: different factor, different batch definition, different samples, different rule for confounding, error in ours, error in Gemma's, or unclear. No verdict of ours is changed because of this comparison. If an error in ours is found, it is reported and its effect on the main estimates stated.

**Licence.** Gemma's per-dataset annotations are CC BY-NC. Only aggregate counts are stored here.
