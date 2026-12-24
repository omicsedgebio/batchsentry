// BatchSentry core, browser edition. A line-for-line port of the Python package
// `batchsentry` (readnames, fingerprint, model, confounding). Pure functions only:
// no DOM, no network, so it is unit-tested in Node against a golden fixture that the
// Python package generates (tests/unit/fixtures/batchsentry-golden.json).

// ---------- read names ----------

export interface ReadOrigin {
  scheme: 'casava18' | 'illumina_old' | 'mgi' | 'unresolved';
  instrument: string | null;
  run: string | null;
  flowcell: string | null;
  lane: string | null;
}

const CASAVA18 = /^(?<instrument>[A-Za-z0-9_\-]+):(?<run>\d+):(?<flowcell>[A-Za-z0-9\-]+):(?<lane>\d+):(?<tile>\d+):\d+:\d+(?:[#/ ].*)?$/;
const ILLUMINA_OLD = /^(?<instrument>[A-Za-z0-9\-]+?)(?:_(?<run>\d+))?:(?<lane>\d+):(?<tile>\d+):-?\d+:-?\d+(?:#[^/\s]*)?(?:\/[12])?$/;
const MGI = /^(?<flowcell>[A-Z]{1,2}\d{6,12})L(?<lane>\d)C\d{3}R\d{3}\d+(?:\/[12])?$/;
const ARCHIVE_PREFIX = /^[SED]RR\d+(?:\.\d+)+$/;
const UNRESOLVED: ReadOrigin = { scheme: 'unresolved', instrument: null, run: null, flowcell: null, lane: null };

function candidateNames(header: string): string[] {
  const tokens = header.replace(/^@/, '').trim().split(/\s+/).filter(Boolean);
  if (!tokens.length) return [];
  return ARCHIVE_PREFIX.test(tokens[0]) ? tokens.slice(1, 2) : tokens.slice(0, 1);
}

export function parseReadName(header: string): ReadOrigin {
  for (const name of candidateNames(header)) {
    let m = CASAVA18.exec(name);
    if (m?.groups) return { scheme: 'casava18', instrument: m.groups.instrument, run: m.groups.run, flowcell: m.groups.flowcell, lane: m.groups.lane };
    m = ILLUMINA_OLD.exec(name);
    if (m?.groups) return { scheme: 'illumina_old', instrument: m.groups.instrument, run: m.groups.run ?? null, flowcell: null, lane: m.groups.lane };
    m = MGI.exec(name);
    if (m?.groups) return { scheme: 'mgi', instrument: null, run: null, flowcell: m.groups.flowcell, lane: m.groups.lane };
  }
  return UNRESOLVED;
}

/** Batch key; null unless the name carries a flowcell ID (old INSTRUMENT_NNNN suffixes are not trustworthy run counters). */
export function batchKey(o: ReadOrigin, level: 'run' | 'lane' = 'run'): string | null {
  if (!o.flowcell) return null;
  const runKey = `fc:${o.flowcell}`;
  if (level === 'run') return runKey;
  return o.lane ? `${runKey}:L${o.lane}` : null;
}

// ---------- FASTQ ----------

export interface FastqRecord { header: string; sequence: string; quality: string }

/** Complete, well-formed 4-line records from a (possibly truncated) FASTQ text. */
export function parseFastqText(text: string, maxRecords = Infinity): FastqRecord[] {
  const lines = text.split('\n');
  const nComplete = Math.floor((lines.length - 1) / 4);
  const out: FastqRecord[] = [];
  for (let i = 0; i < nComplete && out.length < maxRecords; i++) {
    const [h, s, plus, q] = lines.slice(4 * i, 4 * i + 4).map((l) => l.replace(/\r$/, ''));
    if (!h.startsWith('@') || !plus.startsWith('+') || s.length !== q.length || !s) break;
    out.push({ header: h, sequence: s, quality: q });
  }
  return out;
}

// ---------- fingerprint ----------

export const N_POSITION_BINS = 10;
export const N_COMPOSITION_CYCLES = 10;
export const MIN_READS = 50;

export interface Fingerprint {
  n_reads: number;
  phred_offset: number;
  read_length_mode: number;
  read_length_mode_fraction: number;
  n_distinct_quality: number;
  quality_profile: (number | null)[];
  low_quality_profile: (number | null)[];
  n_profile: (number | null)[];
  composition: number[];
  poly_g_tail_fraction: number;
}

const round = (x: number, d: number) => { const f = 10 ** d; return Math.round(x * f) / f; };

function phredOffset(quals: string[]): number {
  let lo = 255, hi = 0;
  for (const q of quals) for (let i = 0; i < q.length; i++) { const c = q.charCodeAt(i); if (c < lo) lo = c; if (c > hi) hi = c; }
  if (lo < 59) return 33;
  if (hi <= 75) return 33;
  if (lo >= 64) return 64;
  return 0;
}

function binMeans(perRead: number[][]): (number | null)[] {
  const sums = new Array(N_POSITION_BINS).fill(0), counts = new Array(N_POSITION_BINS).fill(0);
  for (const v of perRead) {
    const n = v.length;
    for (let i = 0; i < n; i++) { const b = Math.min(Math.floor((i * N_POSITION_BINS) / n), N_POSITION_BINS - 1); sums[b] += v[i]; counts[b] += 1; }
  }
  return sums.map((s, i) => (counts[i] > 0 ? s / counts[i] : null));
}

export function computeFingerprint(records: FastqRecord[]): Fingerprint | null {
  if (records.length < MIN_READS) return null;
  const quals = records.map((r) => r.quality);
  const offset = phredOffset(quals);
  const base = offset || 33;
  const phred = quals.map((q) => Array.from(q, (c) => c.charCodeAt(0) - base));
  const isN = records.map((r) => Array.from(r.sequence.toUpperCase(), (c) => (c === 'N' ? 1 : 0)));

  const lengths = new Map<number, number>();
  for (const r of records) lengths.set(r.sequence.length, (lengths.get(r.sequence.length) ?? 0) + 1);
  let modeLen = 0, modeCount = -1;
  for (const [len, c] of lengths) if (c > modeCount || (c === modeCount && len > modeLen)) { modeLen = len; modeCount = c; }

  const distinct = new Set(quals.join('')).size;
  const comp = Array.from({ length: N_COMPOSITION_CYCLES }, () => [0, 0, 0, 0]);
  for (const r of records) {
    const s = r.sequence.slice(0, N_COMPOSITION_CYCLES).toUpperCase();
    for (let i = 0; i < s.length; i++) { const j = 'ACGT'.indexOf(s[i]); if (j >= 0) comp[i][j] += 1; }
  }
  const compFlat = comp.flatMap((row) => { const t = row.reduce((a, b) => a + b, 0); return row.map((x) => (t > 0 ? round(x / t, 6) : 0)); });
  const polyG = records.filter((r) => r.sequence.toUpperCase().endsWith('G'.repeat(10))).length / records.length;
  const r = (v: (number | null)[], d: number) => v.map((x) => (x === null ? null : round(x, d)));

  return {
    n_reads: records.length,
    phred_offset: offset,
    read_length_mode: modeLen,
    read_length_mode_fraction: round(modeCount / records.length, 6),
    n_distinct_quality: distinct,
    quality_profile: r(binMeans(phred), 4),
    low_quality_profile: r(binMeans(phred.map((p) => p.map((x) => (x <= 2 ? 1 : 0)))), 6),
    n_profile: r(binMeans(isN), 6),
    composition: compFlat,
    poly_g_tail_fraction: round(polyG, 6),
  };
}

// ---------- pair model ----------

export const PAIR_FEATURES = [
  'quality_profile_dist', 'low_quality_profile_dist', 'n_profile_dist', 'composition_dist', 'read_length_differs',
  'distinct_quality_diff', 'poly_g_diff', 'phred_offset_differs', 'instrument_model_differs',
];

export interface PairModel { format: string; features: string[]; mean: number[]; scale: number[]; coef: number[]; intercept: number; meta: Record<string, unknown> }

function meanAbsDiff(a: (number | null)[], b: (number | null)[]): number {
  let s = 0, n = 0;
  for (let i = 0; i < Math.min(a.length, b.length); i++) { const x = a[i], y = b[i]; if (x === null || y === null) continue; s += Math.abs(x - y); n++; }
  return n ? s / n : 0;
}

export function pairFeatures(a: Fingerprint, b: Fingerprint, modelA: string | null, modelB: string | null): number[] {
  const inst = modelA === null || modelB === null ? 0.5 : Number(modelA !== modelB);
  return [
    Math.log1p(meanAbsDiff(a.quality_profile, b.quality_profile)),
    Math.log1p(100 * meanAbsDiff(a.low_quality_profile, b.low_quality_profile)),
    Math.log1p(1000 * meanAbsDiff(a.n_profile, b.n_profile)),
    Math.log1p(100 * meanAbsDiff(a.composition, b.composition)),
    Number(a.read_length_mode !== b.read_length_mode),
    Math.log1p(Math.abs(a.n_distinct_quality - b.n_distinct_quality)),
    Math.log1p(100 * Math.abs(a.poly_g_tail_fraction - b.poly_g_tail_fraction)),
    Number(a.phred_offset !== b.phred_offset),
    inst,
  ];
}

export function validateModel(m: PairModel): PairModel {
  if (m.format !== 'batchsentry-pair-model/1' || JSON.stringify(m.features) !== JSON.stringify(PAIR_FEATURES)) {
    throw new Error('model file does not match this version of the feature set');
  }
  return m;
}

export function predictProba(m: PairModel, f: number[]): number {
  let z = m.intercept;
  for (let i = 0; i < f.length; i++) z += ((f[i] - m.mean[i]) / m.scale[i]) * m.coef[i];
  return 1 / (1 + Math.exp(-z));
}

export const UNTRIMMED_FRACTION = 0.95;

/** One Illumina run has one cycle count: untrimmed runs with different modal lengths cannot share a run. */
export function cannotLink(a: Fingerprint, b: Fingerprint): boolean {
  return a.read_length_mode !== b.read_length_mode && a.read_length_mode_fraction >= UNTRIMMED_FRACTION && b.read_length_mode_fraction >= UNTRIMMED_FRACTION;
}

interface Domain { features: string[]; upper: number[]; max_out_fraction: number }

/** Fraction of run pairs with any continuous feature above the model's training range (null: no check). */
export function outOfDomainFraction(m: PairModel, fps: Fingerprint[], models: (string | null)[]): number | null {
  const dom = m.meta?.domain as Domain | undefined;
  if (!dom || fps.length < 2) return null;
  const cols = dom.features.map((f) => PAIR_FEATURES.indexOf(f));
  let n = 0, out = 0;
  for (let i = 0; i < fps.length; i++) for (let j = i + 1; j < fps.length; j++) {
    const f = pairFeatures(fps[i], fps[j], models[i], models[j]);
    n++;
    if (cols.some((c, k) => f[c] > dom.upper[k])) out++;
  }
  return out / n;
}

export function withinDomain(m: PairModel, fps: Fingerprint[], models: (string | null)[]): boolean {
  const frac = outOfDomainFraction(m, fps, models);
  return frac === null || frac <= (m.meta.domain as Domain).max_out_fraction;
}

export function pairwiseProbability(m: PairModel, fps: Fingerprint[], models: (string | null)[]): number[][] {
  const n = fps.length;
  const P: number[][] = Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) => (i === j ? 1 : 0)));
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) P[i][j] = P[j][i] = cannotLink(fps[i], fps[j]) ? 0 : predictProba(m, pairFeatures(fps[i], fps[j], models[i], models[j]));
  return P;
}

/** Average-linkage clustering on P(same run); same tie-breaking as the Python version. */
export function clusterRuns(P: number[][], threshold = 0.5): number[] {
  let clusters = P.map((_, i) => [i]);
  while (clusters.length > 1) {
    let best = -1, bi = -1, bj = -1;
    for (let i = 0; i < clusters.length; i++) for (let j = i + 1; j < clusters.length; j++) {
      let s = 0;
      for (const a of clusters[i]) for (const b of clusters[j]) s += P[a][b];
      const p = s / (clusters[i].length * clusters[j].length);
      if (p > best) { best = p; bi = i; bj = j; }
    }
    if (best < threshold) break;
    clusters[bi] = [...clusters[bi], ...clusters[bj]].sort((x, y) => x - y);
    clusters = clusters.filter((_, k) => k !== bj);
  }
  const labels = new Array(P.length).fill(0);
  clusters.sort((a, b) => Math.min(...a) - Math.min(...b)).forEach((members, k) => members.forEach((m) => (labels[m] = k)));
  return labels;
}

// ---------- confounding ----------

export const IMBALANCE_THRESHOLD = 0.5;
export type Verdict = 'CONFOUNDED' | 'UNBALANCED' | 'BALANCED' | 'SINGLE_BATCH' | 'UNRESOLVED';

export interface ConfoundingReport {
  verdict: Verdict; reason: string; n_runs: number; n_runs_with_batch: number;
  conditions: string[]; batches: string[]; table: Record<string, Record<string, number>>;
  cramers_v: number | null; components: { conditions: string[]; batches: string[] }[]; bridging_batches: string[];
}

export function cramersVCorrected(table: number[][]): number | null {
  const r = table.length, k = r ? table[0].length : 0;
  const n = table.flat().reduce((a, b) => a + b, 0);
  if (r < 2 || k < 2 || n < 2) return null;
  const rows = table.map((row) => row.reduce((a, b) => a + b, 0));
  const cols = Array.from({ length: k }, (_, j) => table.reduce((a, row) => a + row[j], 0));
  let chi2 = 0;
  for (let i = 0; i < r; i++) for (let j = 0; j < k; j++) { const e = (rows[i] * cols[j]) / n; if (e > 0) chi2 += (table[i][j] - e) ** 2 / e; }
  const phi2c = Math.max(0, chi2 / n - ((k - 1) * (r - 1)) / (n - 1));
  const rc = r - (r - 1) ** 2 / (n - 1), kc = k - (k - 1) ** 2 / (n - 1);
  const denom = Math.min(kc - 1, rc - 1);
  if (denom <= 0) return null;
  return round(Math.min(1, Math.sqrt(phi2c / denom)), 4);
}

const sorted = (xs: Iterable<string>) => [...new Set(xs)].sort();

function components(pairs: [string, string][]) {
  const parent = new Map<string, string>();
  const find = (x: string): string => { if (!parent.has(x)) parent.set(x, x); while (parent.get(x) !== x) { parent.set(x, parent.get(parent.get(x)!)!); x = parent.get(x)!; } return x; };
  for (const [c, b] of pairs) parent.set(find('c:' + c), find('b:' + b));
  const groups = new Map<string, { conditions: Set<string>; batches: Set<string> }>();
  for (const [c, b] of pairs) {
    const root = find('c:' + c);
    if (!groups.has(root)) groups.set(root, { conditions: new Set(), batches: new Set() });
    groups.get(root)!.conditions.add(c); groups.get(root)!.batches.add(b);
  }
  return [...groups.values()].map((g) => ({ conditions: sorted(g.conditions), batches: sorted(g.batches) }))
    .sort((a, b) => (a.conditions.join('\u0000') < b.conditions.join('\u0000') ? -1 : 1));
}

export function assess(runs: [string | null, string | null][]): ConfoundingReport {
  const known = runs.filter((r): r is [string, string] => r[0] !== null && r[1] !== null);
  const allConditions = sorted(runs.map((r) => r[0]).filter((c): c is string => c !== null));
  const conditions = sorted(known.map((r) => r[0]));
  const batches = sorted(known.map((r) => r[1]));
  const table: Record<string, Record<string, number>> = Object.fromEntries(conditions.map((c) => [c, {}]));
  for (const [c, b] of known) table[c][b] = (table[c][b] ?? 0) + 1;
  const base = { n_runs: runs.length, n_runs_with_batch: known.length, conditions: allConditions, batches, table, cramers_v: null, components: [], bridging_batches: [] as string[] };

  if (allConditions.length < 2) return { verdict: 'UNRESOLVED', reason: 'fewer than two conditions', ...base };
  const missing = allConditions.filter((c) => !conditions.includes(c));
  if (missing.length) return { verdict: 'UNRESOLVED', reason: `no run with a known batch for: ${missing.join(', ')}`, ...base };

  const bridging = batches.filter((b) => conditions.filter((c) => b in table[c]).length >= 2);
  if (batches.length === 1) return { verdict: 'SINGLE_BATCH', reason: 'all runs with a known batch share one sequencing batch', ...base, bridging_batches: bridging };

  const v = cramersVCorrected(conditions.map((c) => batches.map((b) => table[c][b] ?? 0)));
  const comps = components(known);
  const extra = { cramers_v: v, components: comps, bridging_batches: bridging };
  if (comps.length > 1) {
    return { verdict: 'CONFOUNDED', reason: `conditions fall into ${comps.length} groups that share no sequencing batch; differences between groups cannot be separated from batch`, ...base, ...extra };
  }
  if (v !== null && v >= IMBALANCE_THRESHOLD) {
    return { verdict: 'UNBALANCED', reason: `condition effects are estimable but rest on ${bridging.length} bridging batch(es); Cramer's V = ${v}`, ...base, ...extra };
  }
  return { verdict: 'BALANCED', reason: 'conditions are spread across shared sequencing batches', ...base, ...extra };
}

// ---------- condition labels ----------

/** Regex group 1 (or the whole match) of a metadata value; non-matches are unknown (null). */
export function conditionLabel(value: string | undefined, pattern: string | null): string | null {
  const v = (value ?? '').trim();
  if (!v) return null;
  if (!pattern) return v;
  const m = new RegExp(pattern).exec(v);
  if (!m) return null;
  return ((m.length > 1 ? m[1] : m[0]) ?? '').trim() || null;
}
