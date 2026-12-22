# Paper outline (working)

**Working title:** How often is sequencing batch confounded with biological condition in public RNA-seq, and can stripped batch information be recovered?

**Target:** bioRxiv preprint first. Then a methods/resources venue: *NAR Genomics and Bioinformatics*, *GigaScience*, or *Bioinformatics* (Application Note for the tool alone). Decide after the main study.

**Order:** freeze protocol → run the study in Actions → preprint (with the GitHub release and Zenodo DOI cited) → website update → LinkedIn.

## Structure
1. **Introduction.** Public data reuse; batch effects (Leek 2010); confounded designs can't be corrected (Gilad & Mizrahi-Man 2015). The batch information exists in read names but is lost, unevenly, across archives. Nanopore analogue: LongBow (2025).
2. **Results**
   - R1. Retention of original read names in ENA by archive and year (Q2).
   - R2. Prevalence of CONFOUNDED / UNBALANCED designs among studies with flowcell IDs (Q1).
   - R3. Recovering same-run membership from fingerprints: held-out ARI vs baselines (Q3, H3). Report it as negative if it fails.
   - R4. The pre-Casava-1.8 trap: the `_NNNN` suffix isn't a run counter (PRJEB2445 example).
   - R5. Tool: CLI plus a browser edition. Same model, parity-tested.
3. **Discussion.** What a BALANCED verdict does not mean; recommendations for archives (keep read names, or record flowcell/lane as run attributes) and for submitters.
4. **Methods.** Protocol (study/PROTOCOL.md), statistics, code and data availability.

## Disclosure
- Check the venue's AI-assistance disclosure policy before submission and tell the owner what it requires.
- PHSA outside-activity disclosure must happen before the preprint is posted (decided 2026-12-22 for S1; the same rule applies here).
