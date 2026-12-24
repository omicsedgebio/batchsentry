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
  <a href="#how-well-does-it-work">Pilot results</a>
</p>

<p align="center">
  <img src="docs/assets/confounding-explainer.svg" alt="Animation: on the left, all treated samples land on flowcell A and all controls on flowcell B, so treatment and flowcell cannot be separated. On the right, both conditions are spread over both flowcells, so they can." width="780" />
</p>

---

## In one minute

**The problem.** A sequencing study compares groups, such as treated vs control or disease vs healthy. If every sample of one group was sequenced on one flowcell and every sample of the other group on another, the biological difference and the flowcell difference are the same thing. No batch-correction method can pull them apart. The study looks fine, and its conclusions may not be.

**Why it goes unnoticed.** The information needed to check this usually exists: Illumina and MGI read names carry the flowcell ID. But almost nobody looks at it, and public archives often strip those names. In a pilot sample of public RNA-seq studies, only about a third still had them.

**What BatchSentry does.** Give it a public study accession. It finds which flowcell each run came from, using the read names when they survive and a technical-fingerprint model when they don't. It then tells you whether the study's conditions can be separated from sequencing batch.

**Who it is for.** Anyone who reuses public sequencing data: meta-analyses, ML training sets, re-analyses, reviewers and data curators.

## Try it

### In your browser (no install)

Open **[omicsedgebio.github.io/batchsentry](https://omicsedgebio.github.io/batchsentry/)**:

1. Enter an ENA or SRA study accession (for example `PRJEB2445`), or click the example.
2. Choose the metadata field that holds the condition. Optionally add a pattern, such as `^(\w+)_rep`, to strip replicate numbers.
3. Click **Run the audit**.

Everything runs in your browser. Run metadata and the first 64 KB of each FASTQ are read directly from the European Nucleotide Archive, and nothing is sent anywhere else.

### Quick start (command line)

```bash
git clone https://github.com/omicsedgebio/batchsentry.git
cd batchsentry
python3.11 -m venv .venv
.venv/bin/pip install -e '.[dev]'
```

See which metadata fields could hold the condition:

```bash
.venv/bin/batchsentry fields PRJEB2445
```

Run the audit and save the full JSON report:

```bash
.venv/bin/batchsentry audit PRJEB2445 --condition-field experiment_title --condition-regex '(paired end|sequencing:)' -o report.json
```

You can also bring your own labels: `--conditions labels.tsv`, a TSV with `run_accession` and `condition` columns.

## Example: Illumina Body Map (PRJEB2445)

<p align="center"><img src="docs/assets/example-prjeb2445-heatmap.svg" alt="Heatmap of 48 runs from PRJEB2445: three dark blocks that match the three run types (50 bp paired-end, 75 bp and 100 bp single-end), from technical fingerprints alone." width="760" /></p>

This 2011 study mixes paired-end (2×50) and single-end (1×75, 1×100) runs. The audit uses library layout as the "condition" because the answer is known in advance: runs with different cycle counts cannot share a sequencing run.

- **From read names: Unresolved.** The names use a pre-2011 Illumina format with no flowcell ID. All 48 runs read `HWI-BRUNOP16X_0001`, which looks like one run but cannot be. BatchSentry does not trust that suffix.
- **From fingerprints: Confounded.** Paired-end and single-end runs never share an inferred batch, which is correct. In the heatmap, the three run types form three blocks, found from technical fingerprints alone.
- **Honest caveat.** The model splits the runs into 15 batches, which is probably too many. Over-splitting is the main known weakness of the pilot model (see below).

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

## How well does it work?

A pilot, kept small on purpose. 22 public RNA-seq studies (352 runs) whose read names keep flowcell IDs were used as the known answer: names were hidden from the model and it was tested one held-out study at a time.

| Measure | Fingerprint model | Best simple baseline |
|---|---|---|
| Studies that keep flowcell IDs in read names | 22 of 60 sampled (37%) | |
| Telling same-run from different-run pairs (ROC AUC) | **0.84** | n/a |
| Agreement with true flowcells, 11 multi-flowcell studies (median adjusted Rand index; 1 = perfect, 0 = chance) | **0.46** | 0.00 |
| Studies recovered perfectly | 4 of 11 | 1 of 11 |
| Single-flowcell studies wrongly split | 3 of 11 | n/a |

<p align="center"><img src="docs/assets/pilot-recovery.svg" alt="Dot plot: for 11 studies, agreement with true flowcells for the fingerprint model versus the best simple baseline. The model is at least as good in 10 of 11 studies." width="760" /></p>

**In plain terms:** there is a real signal, but the model also splits some runs that belong together, which can raise false alarms. That's why inferred results are labelled experimental. A larger pre-registered study (about 1,000 studies, held-out test set, false-alarm rate as a headline metric) is planned in [`study/PROTOCOL.md`](study/PROTOCOL.md). Details are in [`study/pilot_results.json`](study/pilot_results.json).

## What it is not

- **Not batch correction** and **not a study quality score.**
- **Sequencing batch only.** Library-prep, extraction or processing batches can still confound a design that passes.
- **A sample of each run.** The FASTQ head usually covers the first tile of the first lane. A run spread over several flowcells is summarised by one of them.
- **Not validated.** The fingerprint model is a pilot. Use inferred results as leads to check, not findings.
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
| `study/` | Pilot scripts and results; the main-study protocol (v1.1) and pipeline |
| `models/` | Model files (pilot) |
| `scripts/` | Parity fixture and figure generators |
| `paper/` | Manuscript outline |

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
- [ ] Preprint, with a versioned release and Zenodo DOI
- [ ] Condition labels from BioSamples attributes
- [ ] Batch-aware recommendations for archives and submitters

## Citation

A DOI will be added with the first release. Until then, cite the repository; metadata is in [`CITATION.cff`](CITATION.cff).

## About

BatchSentry is research software from **[OmicsEdge](https://www.omicsedge.bio)**, an independent computational genomics company working on sequencing measurement, reliability and reproducible analysis. Questions and collaborations: [connect@omicsedge.bio](mailto:connect@omicsedge.bio). MIT licence.
