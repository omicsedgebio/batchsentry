# Changelog

All notable changes to BatchSentry are listed here. Versions follow [Semantic Versioning](https://semver.org).

## 0.1.0 (2026-12-24)

First versioned release.

**The tool**
- Command-line tool and browser tool that check whether a study's conditions can be separated from its sequencing flowcells. Verdicts: CONFOUNDED, UNBALANCED, BALANCED, SINGLE_BATCH, UNRESOLVED.
- Reads flowcell and lane from Illumina (Casava 1.8 or later) and MGI read names, and run, flowcell and basecaller model from nanopore read names where they survive.
- Experimental: infers batches from technical fingerprints when names are missing. Reported separately, and withheld when a study falls outside the model's training range.

**The study**
- Protocol with four dated amendments, pipeline and results for 1,000 bulk and 300 single-cell public RNA-seq studies (v1.1).
- Run-level records archived at [doi:10.5281/zenodo.25610646](https://doi.org/10.5281/zenodo.25610646).
- Test of the fingerprint model on 86 held-out studies.
- Comparison with the Gemma database, and a check of read headers in studies counted as lacking flowcell identifiers.

**Known limits**
- One condition attribute is tested at a time.
- Flowcell identifiers in older or customised Illumina name formats are not read (26 of 511 studies checked).
- On held-out studies, the fingerprint model wrongly split 28% of single-flowcell studies, and three of its six CONFOUNDED calls were wrong.
