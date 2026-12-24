<p align="center">
  <img src="docs/assets/logo-mark.svg" width="56" alt="" />
</p>

<h1 align="center">BatchSentry</h1>

<p align="center"><strong>Checks whether public sequencing studies confound biology with sequencing batch.</strong></p>

<p align="center">
  <a href="https://omicsedgebio.github.io/batchsentry/"><img alt="Live tool" src="https://img.shields.io/badge/live%20tool-open%20in%20browser-0a6b67"></a>
  <img alt="Status: research preview" src="https://img.shields.io/badge/status-research%20preview%20v0.1-b0501c">
  <img alt="Python 3.11+" src="https://img.shields.io/badge/python-3.11%2B-33568f">
  <a href="LICENSE"><img alt="MIT licence" src="https://img.shields.io/badge/licence-MIT-56607a"></a>
</p>

<p align="center">
  <a href="https://omicsedgebio.github.io/batchsentry/"><strong>▶ Try it in your browser</strong></a> ·
  <a href="#quick-start-command-line">Command line</a> ·
  <a href="#how-it-works">How it works</a> ·
  <a href="#results">Results</a>
</p>

<p align="center">
  <img src="docs/assets/confounding-explainer.svg" alt="Animation: on the left, all treated samples land on flowcell A and all controls on flowcell B, so treatment and flowcell cannot be separated. On the right, both conditions are spread over both flowcells, so they can." width="780" />
</p>

---

## In one minute

**The problem.** A sequencing study compares groups, such as treated vs control or disease vs healthy. If every sample of one group was sequenced on one flowcell and every sample of the other group on another, the biological difference and the flowcell difference are the same thing. No batch-correction method can pull them apart. The study looks fine, and its conclusions may not be.

**Why it goes unnoticed.** The information needed to check this usually exists: Illumina and MGI read names carry the flowcell ID. But few public records report it, and public copies often lose those names. The curated [Gemma](https://gemma.msl.ubc.ca) database does check, and [found](https://doi.org/10.1093/database/baab006) that about a third of its datasets with batch information were confounded. In a pre-registered audit of 1,000 public bulk RNA-seq studies (2014–2024), only about half (46%) still had them.

**What BatchSentry does.** Give it a public study accession. It finds which flowcell each run came from, using the read names when they survive and a technical-fingerprint model when they don't. It then tells you whether the study's conditions can be separated from sequencing batch.

**Who it is for.** Anyone who reuses public sequencing data: meta-analyses, ML training sets, re-analyses, reviewers and data curators.

## Try it

<p align="center"><img src="docs/assets/example-heldout-heatmap.svg" alt="Heatmap of 14 runs from PRJNA292033, a study the model never saw in training. Two dark blocks match the two true flowcells; the model still splits them into 4 batches." width="760" /></p>

PRJNA292033 compares eye and retina samples sequenced on two flowcells. It was held out from model training, and it is shown because, among held-out studies with a usable condition label, its score (0.53) is the closest to the overall median (0.44), not because it looks good.

- **From read names: Balanced.** Both tissues appear on both flowcells, so tissue and flowcell can be separated.
- **From fingerprints: Unbalanced.** With the names hidden, the model finds the two flowcells (the two dark blocks) but splits them into 4 batches, which makes the design look worse than it is. This is the model's main weakness, and why inferred results are labelled experimental.
- **Outside its range, it says so.** For runs unlike anything it was trained on (for example a 2011 study with old-style quality strings, [`study/examples/PRJEB2445_layout_report.json`](study/examples/PRJEB2445_layout_report.json)), the tool withholds inferred batches instead of guessing.

## How it works

```mermaid
flowchart LR
  A["Study accession<br/>PRJEB… / SRP…"] --> B["ENA run metadata"]
  A --> C["First 64 KB of each FASTQ<br/>(HTTP byte range)"]
  C --> D{"Read names keep<br/>a flowcell ID?"}
  D -- yes --> E["Observed batch<br/>flowcell / lane"]
  D -- no --> F["Technical fingerprint<br/>quality by cycle · N rate ·<br/>base composition · poly-G"]
  F --> G["Pair model<br/>P(same sequencing run)"]
  G --> H["Clustering<br/>inferred batch (experimental)"]
  B --> I["Condition labels<br/>metadata field + pattern,<br/>or your own table"]
  E --> J["Design check"]
  H --> J
  I --> J
  J --> K["Verdict + condition × batch table"]
```

1. **Read a small sample.** For each run, only the first 64 KB of the FASTQ is fetched with an HTTP range request: a few hundred reads, never the whole file.
2. **Observed batch.** Modern Illumina (`INSTRUMENT:RUN:FLOWCELL:LANE:…`) and MGI read names are parsed for the flowcell ID. Anything else is marked unknown, never guessed.
3. **Inferred batch (the machine-learning part).** Reads from one sequencing run share technical traits: the quality curve across cycles, the set of quality values the instrument emits, where Ns appear, poly-G tails on two-colour chemistry, and base-composition bias in the first cycles. A small logistic-regression model scores every pair of runs for "same sequencing run", and runs are clustered on those scores. A hard rule never joins untrimmed runs with different read lengths.
4. **Design check.** Condition effects can be estimated alongside batch effects only if the conditions share batches, that is, if the condition–batch graph is connected. This is an exact check, not a threshold. How unbalanced the design is gets reported as bias-corrected Cramér's V.

The model is intentionally small and interpretable. Its weights are plain numbers in a JSON file, so the browser runs exactly the same model as the command line. The two are tested against each other.

## Reading the verdict

| Verdict | Meaning | What to do |
|---|---|---|
| **CONFOUNDED** | Some conditions share no sequencing batch with others. Their differences cannot be separated from batch. | Treat between-group results with caution. Look for a design that bridges batches, or another study. |
| **UNBALANCED** | Separable, but only through a few bridging batches (Cramér's V ≥ 0.5). | Batch must be in the model, and results depend on few runs. |
| **BALANCED** | Conditions are spread across shared batches. | Sequencing batch is not the issue. Other batches still might be. |
| **SINGLE_BATCH** | All runs with a known batch share one flowcell. | No sequencing-batch confounding. |
| **UNRESOLVED** | Not enough information: missing batches or conditions. | Supply condition labels, or rely on the experimental inferred batches. |

Every report shows two verdicts side by side: **observed** (from read names, factual) and **inferred** (from fingerprints, experimental).

## Results

A pre-registered study ([`study/PROTOCOL.md`](study/PROTOCOL.md), v1.1) audited a random sample of public Illumina RNA-seq studies released 2014–2024: 1,000 bulk and 300 single-cell, drawn from every release week. It ran in GitHub Actions; results are in [`study/results/v1.1/`](study/results/v1.1/), with a verdict for every study in [`studies.tsv`](study/results/v1.1/studies.tsv).

<p align="center"><img src="docs/assets/results-q1.svg" alt="Dot and interval chart. Among studies sequenced on more than one flowcell, 26% of bulk and 38% of single-cell studies are confounded." width="760" /></p>

**About 1 in 4 bulk studies sequenced on more than one flowcell put their experimental groups on separate flowcells** (26%, 95% interval 15–38%). For single-cell studies it is about 1 in 3 (38%, 23–54%). In those studies, a difference between groups cannot be told apart from a flowcell effect.

<p align="center"><img src="docs/assets/results-q2-year.svg" alt="Line chart by release year: the share of bulk studies whose public read names keep the flowcell ID falls from 59% (2014–2016) to 26% (2020–2022), then rises to 74% (2023–2024)." width="760" /></p>

**These rates are on the low side, because the audit tests one factor per study.** When every recorded factor is tested, at least one is confounded in 35% (23–48%) of bulk and 44% (29–61%) of single-cell studies with more than one flowcell. This is an exploratory result.

**Checked against [Gemma](https://gemma.msl.ubc.ca) on shared studies.** All 164 flowcell labels compared were identical, and the two agreed on whether read headers were usable in 64 of 69 studies. They did not agree on confounding: Gemma flagged 8 of 34 studies that BatchSentry had not, mostly because of a factor BatchSentry had not tested. If your study has several factors, audit each one. Details: [comparison](study/results/v1.1/gemma_comparison.json), [plan](study/gemma/PLAN.md).

**Whether a study can be checked at all depends on when it was released.** Only 46% of bulk studies keep flowcell IDs in their public read names, with a low of 26% for 2020–2022. Another 2% have a flowcell ID in an unusual format that BatchSentry does not read yet ([check](study/results/v1.1/header_check.json)).

| | Bulk RNA-seq | Single-cell |
|---|---|---|
| Studies audited | 1,000 | 300 |
| Keep flowcell IDs in public read names | 46% | 81% (of studies with downloadable reads) |
| Could be assessed (flowcell IDs and a usable condition) | 238 | 86 |
| Confounded, among assessable studies | 12% | 24% |
| Confounded, among studies with more than one flowcell | 26% | 38% |

Percentages are weighted to the whole public archive; the counts in [`summary.json`](study/results/v1.1/summary.json) are unweighted.

### Can stripped batches be recovered from the reads?

<p align="center"><img src="docs/assets/results-q3.svg" alt="Dot plot for 28 held-out studies: agreement with true flowcells for the fingerprint model versus the best simple baseline. Median 0.44 for the model, 0 for each fixed baseline." width="760" /></p>

Partly. The model was trained on 291 studies, tuned on 101, then scored once on 86 it had never seen ([`q3_test.json`](study/results/v1.1/q3_test.json)).

| Measure (86 held-out studies) | Result |
|---|---|
| Telling same-flowcell from different-flowcell run pairs (ROC AUC) | 0.84 |
| Agreement with true flowcells, 28 multi-flowcell studies (median adjusted Rand index; 1 = perfect, 0 = chance) | 0.44, vs 0.00 for every simple baseline (pre-registered test p < 0.001) |
| Single-flowcell studies wrongly split | 16 of 58 (28%) |
| Inferred CONFOUNDED verdicts that were correct | 3 of 6 |

**In plain terms:** the technical fingerprint carries real batch information, but the model splits too readily, and half its CONFOUNDED calls were false alarms. Inferred batches are leads to check, not findings. An earlier pilot (22 studies, [`study/pilot_results.json`](study/pilot_results.json)) gave a similar picture.

## What it is not

- **Not batch correction** and **not a study quality score.**
- **Sequencing batch only.** Library-prep, extraction or processing batches can still confound a design that passes.
- **A sample of each run.** The FASTQ head usually covers the first tile of the first lane. A run spread over several flowcells is summarised by one of them.
- **Inferred batches are not reliable on their own.** On held-out studies the model wrongly split 28% of single-flowcell studies. Use inferred results as leads to check, not findings. Runs outside the model's training range get no inferred result.
- Not for clinical use.

## Nanopore data

Nanopore studies can be confounded in the same way: one condition run on one flowcell, or basecalled with a different model version than the other. MinKNOW and Dorado write the run ID, flowcell ID and basecaller model into each read name, and BatchSentry reads these when they are present (`--level run` or `--level basecaller`).

In practice the archive usually removes them. In a check of 36 public nanopore studies on ENA (one run each, 2018–2025, 22 December 2026), 35 had read names reduced to a bare read UUID, and the remaining one kept the run ID only. So for most public nanopore data the batch cannot be read from the archive copy, and this edition does not claim to recover it. Nanopore support in the browser tool and a nanopore fingerprint model are not planned until a source of run metadata is found.

## Repository layout

| Path | What |
|---|---|
| `src/batchsentry/` | Python package: read names, FASTQ heads, fingerprints, pair model, design check, ENA client, CLI |
| `web/` | Browser edition (TypeScript), parity-tested against the Python package |
| `docs/` | The live tool served by GitHub Pages, plus README figures |
| `study/` | Protocol, main-study pipeline, Q3 analysis, results and examples |
| `models/` | Model files: the frozen Q3 model (shipped with the tool) and the earlier pilot |
| `scripts/` | Parity fixture, figure generators, example re-scoring |

## Development

```bash
.venv/bin/pytest -q
```
```bash
.venv/bin/ruff check src tests study scripts
```

Browser edition (Node ≥ 22.18):

```bash
cd web && npm ci && npm test && npm run build
```

If you change the Python logic, regenerate the parity fixture (`npm run golden` in `web/`) so both editions keep producing identical results.

## Roadmap

- [x] v0.1: CLI, browser tool, pilot model, pilot evaluation
- [x] Freeze the study protocol ([`study/PROTOCOL.md`](study/PROTOCOL.md) v1.0, 22 Dec 2026)
- [x] Main study v1.0 run (23 Dec 2026). It drew its sample from too few release weeks, so the protocol was amended (v1.1: studies drawn from every week, 2014–2024)
- [x] Main study v1.1: 1,000 bulk and 300 single-cell public studies, run in GitHub Actions ([`main-study`](.github/workflows/main-study.yml)); results in [`study/results/v1.1/`](study/results/v1.1/)
- [x] Q3: can technical fingerprints recover sequencing batch when read names are stripped? Partly: on 86 held-out studies the model beats every simple baseline (median ARI 0.44 vs 0; pre-registered test p < 0.001), but it wrongly splits 28% of single-flowcell studies and half its CONFOUNDED calls were false, so inferred batches stay experimental. [`study/results/v1.1/q3_test.json`](study/results/v1.1/q3_test.json)
- [x] Tool ships the frozen Q3 model, and withholds inferred batches for runs outside its training range
- [x] Versioned release: 0.1.0 ([`CHANGELOG.md`](CHANGELOG.md))
- [ ] Condition labels from BioSamples attributes
- [ ] Batch-aware recommendations for archives and submitters

## Citation

- **Software, version 0.1.0:** Pathak P. BatchSentry. Zenodo, 2026. [doi:10.5281/zenodo.25610844](https://doi.org/10.5281/zenodo.25610844)
- **Audit data, including run-level records (CC0):** Pathak P. BatchSentry RNA-seq audit v1.1. Zenodo, 2026. [doi:10.5281/zenodo.25610646](https://doi.org/10.5281/zenodo.25610646)

Machine-readable metadata is in [`CITATION.cff`](CITATION.cff).

## About

BatchSentry is research software from **[OmicsEdge](https://www.omicsedge.bio)**, an independent computational genomics company working on sequencing measurement, reliability and reproducible analysis. Questions and collaborations: [connect@omicsedge.bio](mailto:connect@omicsedge.bio). MIT licence.
