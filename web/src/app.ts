// BatchSentry: browser app. Everything runs in the visitor's browser:
// run metadata and the first bytes of each FASTQ come straight from ENA (which allows
// cross-origin requests); nothing is sent to OmicsEdge. All archive text is inserted
// with textContent, never innerHTML, because it is external data.
import {
  assess, batchKey, clusterRuns, computeFingerprint, outOfDomainFraction, withinDomain, conditionLabel, pairwiseProbability, parseFastqText,
  parseReadName, validateModel, type ConfoundingReport, type Fingerprint, type PairModel,
} from './batchsentry';

const PORTAL = 'https://www.ebi.ac.uk/ena/portal/api/filereport';
const FIELDS = ['run_accession', 'study_accession', 'sample_accession', 'sample_alias', 'sample_title', 'experiment_title',
  'instrument_platform', 'instrument_model', 'library_layout', 'library_strategy', 'read_count', 'first_public', 'fastq_ftp'];
const CONDITION_FIELDS = ['sample_title', 'sample_alias', 'experiment_title', 'library_layout', 'instrument_model'];
const HEAD_BYTES = 65536;
const MAX_RUNS = 96;
const CONCURRENCY = 4;
const ACCESSION = /^(PRJ[EDN][A-Z]\d+|[EDS]RP\d+|[EDS]RX\d+|[EDS]RS\d+|SAM[EDN][A-Z]?\d+|GSE\d+)$/;

type Row = Record<string, string>;
interface RunResult {
  run: string; condition: string | null; instrumentModel: string | null; nReads: number; scheme: string;
  observed: string | null; fingerprint: Fingerprint | null; inferred: string | null; error: string | null;
}

const $ = <T extends HTMLElement>(sel: string, root: ParentNode = document) => root.querySelector(sel) as T;
function el<K extends keyof HTMLElementTagNameMap>(tag: K, attrs: Record<string, string> = {}, ...kids: (Node | string | null)[]) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
  for (const k of kids) if (k !== null) e.append(k);
  return e;
}
const SVG = 'http://www.w3.org/2000/svg';
function svg(tag: string, attrs: Record<string, string | number> = {}) {
  const e = document.createElementNS(SVG, tag);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, String(v));
  return e;
}

async function gunzipPrefix(buf: ArrayBuffer): Promise<string> {
  // A byte-range prefix ends mid-stream, so the decompressor errors at the end.
  // Keep everything it produced before that; the FASTQ parser drops the partial record.
  const ds = new DecompressionStream('gzip');
  const writer = ds.writable.getWriter();
  writer.write(new Uint8Array(buf)).catch(() => {});
  writer.close().catch(() => {});
  const reader = ds.readable.getReader();
  const chunks: Uint8Array[] = [];
  try {
    for (;;) { const { done, value } = await reader.read(); if (done) break; chunks.push(value); }
  } catch { /* truncated stream: expected */ }
  const total = chunks.reduce((n, c) => n + c.length, 0);
  const all = new Uint8Array(total);
  let o = 0;
  for (const c of chunks) { all.set(c, o); o += c.length; }
  return new TextDecoder('ascii').decode(all);
}

async function runMetadata(accession: string): Promise<Row[]> {
  const q = new URLSearchParams({ accession, result: 'read_run', fields: FIELDS.join(','), format: 'tsv', limit: '0' });
  const res = await fetch(`${PORTAL}?${q}`);
  if (!res.ok) throw new Error(res.status === 204 || res.status === 400 ? 'ENA has no runs for this accession.' : `ENA returned HTTP ${res.status}.`);
  const text = (await res.text()).trim();
  if (!text) throw new Error('ENA has no runs for this accession.');
  const [head, ...lines] = text.split('\n');
  const cols = head.split('\t');
  return lines.map((l) => Object.fromEntries(l.split('\t').map((v, i) => [cols[i], v]))).sort((a, b) => (a.run_accession < b.run_accession ? -1 : 1));
}

function firstFastqUrl(row: Row): string | null {
  const files = (row.fastq_ftp ?? '').split(';').filter(Boolean);
  if (!files.length) return null;
  return 'https://' + (files.find((f) => f.endsWith('_1.fastq.gz')) ?? files[0]);
}

async function fetchHead(url: string): Promise<ArrayBuffer> {
  for (let attempt = 0; ; attempt++) {
    try {
      const res = await fetch(url, { headers: { Range: `bytes=0-${HEAD_BYTES - 1}` } });
      if (!res.ok || !res.body) throw new Error(`HTTP ${res.status}`);
      // Read at most HEAD_BYTES even if a server ignores Range and sends the whole file.
      const reader = res.body.getReader();
      const buf = new Uint8Array(HEAD_BYTES);
      let n = 0;
      while (n < HEAD_BYTES) {
        const { done, value } = await reader.read();
        if (done) break;
        const take = Math.min(value.length, HEAD_BYTES - n);
        buf.set(value.subarray(0, take), n);
        n += take;
      }
      await reader.cancel().catch(() => {});
      return buf.slice(0, n).buffer;
    } catch (e) {
      if (attempt >= 2) throw e;
      await new Promise((r) => setTimeout(r, 1500 * (attempt + 1)));
    }
  }
}

function majority(keys: (string | null)[]): string | null {
  const counts = new Map<string, number>();
  for (const k of keys) if (k) counts.set(k, (counts.get(k) ?? 0) + 1);
  return [...counts.entries()].sort((a, b) => b[1] - a[1] || (a[0] < b[0] ? -1 : 1))[0]?.[0] ?? null;
}

const batchName = (b: string | null) => (b === null ? 'unknown' : b.startsWith('fc:') ? `Flowcell ${b.slice(3)}` : b.replace('inferred:', 'Inferred batch '));

/** Column label: '#7' for inferred batches, the flowcell ID (max 12 characters) for observed ones. */
const shortBatch = (b: string) => (b.startsWith('inferred:') ? `#${b.slice(9)}` : b.replace(/^fc:/, '').slice(0, 12));

const VERDICT_TEXT: Record<string, string> = {
  CONFOUNDED: 'Confounded',
  UNBALANCED: 'Estimable but unbalanced',
  BALANCED: 'Balanced',
  SINGLE_BATCH: 'Single sequencing batch',
  UNRESOLVED: 'Unresolved',
};

function verdictCard(title: string, sub: string, r: ConfoundingReport | null, note?: string) {
  const card = el('article', { class: 'sp-verdict', 'data-verdict': r?.verdict ?? 'NONE' });
  card.append(el('p', { class: 'label' }, title), el('p', { class: 'sp-verdict__sub small muted' }, sub));
  if (!r) { card.append(el('p', { class: 'sp-verdict__v' }, 'Not available'), el('p', { class: 'small' }, note ?? '')); return card; }
  card.append(
    el('p', { class: 'sp-verdict__v' }, VERDICT_TEXT[r.verdict]),
    el('p', { class: 'small' }, r.reason.charAt(0).toUpperCase() + r.reason.slice(1) + '.'),
    el('dl', { class: 'kv sp-verdict__kv' },
      el('dt', {}, 'Runs with a batch'), el('dd', { class: 'num' }, `${r.n_runs_with_batch} of ${r.n_runs}`),
      el('dt', {}, 'Batches'), el('dd', { class: 'num' }, String(r.batches.length)),
      el('dt', {}, "Cramér's V"), el('dd', { class: 'num' }, r.cramers_v === null ? 'n/a' : r.cramers_v.toFixed(2)),
      el('dt', {}, 'Bridging batches'), el('dd', { class: 'num' }, String(r.bridging_batches.length))),
  );
  if (note) card.append(el('p', { class: 'small muted' }, note));
  return card;
}

function matrixFigure(r: ConfoundingReport, caption: string) {
  const conds = r.conditions.filter((c) => c in r.table);
  // Display order is numeric-aware (inferred:2 before inferred:10); the report itself keeps the sorted order shared with Python.
  const batches = [...r.batches].sort((a, b) => a.localeCompare(b, 'en', { numeric: true }));
  const cell = 34, left = 170, top = 92;
  const w = left + batches.length * cell + 10, h = top + conds.length * cell + 10;
  const s = svg('svg', { viewBox: `0 0 ${w} ${h}`, width: w, height: h, role: 'img', 'aria-label': caption, class: 'sp-matrix' });
  const max = Math.max(1, ...conds.flatMap((c) => Object.values(r.table[c])));
  const comp = new Map<string, number>();
  r.components.forEach((g, i) => g.batches.forEach((b) => comp.set(b, i)));
  batches.forEach((b, j) => {
    const t = svg('text', { x: left + j * cell + cell / 2, y: top - 8, class: 'fig-mono', transform: `rotate(-50 ${left + j * cell + cell / 2} ${top - 8})` });
    t.textContent = shortBatch(b);
    const tt = svg('title'); tt.textContent = batchName(b); t.append(tt);
    s.append(t);
    if (r.components.length > 1) s.append(svg('rect', { x: left + j * cell + 2, y: top - 4, width: cell - 4, height: 3, class: `sp-comp sp-comp--${(comp.get(b) ?? 0) % 4}` }));
  });
  conds.forEach((c, i) => {
    const t = svg('text', { x: left - 10, y: top + i * cell + cell / 2 + 4, 'text-anchor': 'end', class: 'fig-text' });
    t.textContent = c.length > 24 ? c.slice(0, 23) + '…' : c;
    s.append(t);
    batches.forEach((b, j) => {
      s.append(svg('rect', { x: left + j * cell, y: top + i * cell, width: cell, height: cell, class: 'sp-cell' }));
      const n = r.table[c][b] ?? 0;
      if (n) {
        const circle = svg('circle', { cx: left + j * cell + cell / 2, cy: top + i * cell + cell / 2, r: 4 + 11 * Math.sqrt(n / max), class: 'sp-dot' });
        const tt = svg('title'); tt.textContent = `${c} × ${batchName(b)}: ${n} run${n > 1 ? 's' : ''}`;
        circle.append(tt);
        s.append(circle);
      }
    });
  });
  return el('figure', { class: 'figure sp-fig' }, el('div', { class: 'table-scroll' }, s), el('figcaption', { class: 'figcap' }, caption));
}

function heatmapFigure(P: number[][], runs: RunResult[]) {
  const n = runs.length, cell = Math.max(6, Math.min(18, Math.floor(520 / n))), left = 110, top = 10;
  const order = runs.map((_, i) => i).sort((a, b) => (runs[a].inferred ?? '').localeCompare(runs[b].inferred ?? '', 'en', { numeric: true }) || a - b);
  const w = left + n * cell + 10, h = top + n * cell + 10;
  const s = svg('svg', { viewBox: `0 0 ${w} ${h}`, width: w, height: h, role: 'img', 'aria-label': 'Pairwise probability that two runs share a sequencing run', class: 'sp-heat' });
  order.forEach((i, a) => {
    const t = svg('text', { x: left - 6, y: top + a * cell + cell * 0.75, 'text-anchor': 'end', class: 'fig-mono' });
    t.textContent = runs[i].run;
    if (cell >= 9) s.append(t);
    order.forEach((j, b) => {
      const rect = svg('rect', { x: left + b * cell, y: top + a * cell, width: cell, height: cell, class: 'sp-hcell', 'fill-opacity': P[i][j].toFixed(3) });
      const tt = svg('title'); tt.textContent = `${runs[i].run} · ${runs[j].run}: P(same run) = ${P[i][j].toFixed(2)}`;
      rect.append(tt);
      s.append(rect);
    });
  });
  return el('figure', { class: 'figure sp-fig' }, el('div', { class: 'table-scroll' }, s),
    el('figcaption', { class: 'figcap' }, 'Pairwise probability, from technical fingerprints only, that two runs came off the same sequencing run. Darker means more likely. Runs are ordered by inferred batch.'));
}

function runsTable(runs: RunResult[]) {
  const t = el('table', { class: 'sp-table' });
  t.append(el('thead', {}, el('tr', {}, ...['Run', 'Condition', 'Instrument', 'Read names', 'Observed batch', 'Inferred batch', 'Reads sampled'].map((h) => el('th', { scope: 'col' }, h)))));
  const body = el('tbody');
  for (const r of runs) {
    body.append(el('tr', {},
      el('td', { class: 'fig-mono' }, r.run), el('td', {}, r.condition ?? '—'), el('td', {}, r.instrumentModel ?? '—'),
      el('td', {}, r.error ? `fetch failed (${r.error})` : r.scheme === 'unresolved' ? 'no flowcell in name' : r.scheme === 'illumina_old' ? 'pre-1.8 (no flowcell)' : 'flowcell present'),
      el('td', { class: 'fig-mono' }, r.observed ? batchName(r.observed) : '—'), el('td', {}, r.inferred ? batchName(r.inferred) : '—'),
      el('td', { class: 'num' }, String(r.nReads))));
  }
  t.append(body);
  return el('div', { class: 'table-scroll' }, t);
}

export function initBatchSentry(root: HTMLElement, opts: { modelUrl?: string } = {}) {
  const modelUrl = opts.modelUrl ?? '/data/batchsentry/pair_model.json';
  const form = $<HTMLFormElement>('[data-sp-load]', root);
  const input = $<HTMLInputElement>('#sp-accession', root);
  const msg = $<HTMLElement>('[data-sp-msg]', root);
  const step2 = $<HTMLElement>('[data-sp-step2]', root);
  const fieldSel = $<HTMLSelectElement>('#sp-field', root);
  const regex = $<HTMLInputElement>('#sp-regex', root);
  const preview = $<HTMLElement>('[data-sp-preview]', root);
  const runBtn = $<HTMLButtonElement>('[data-sp-run]', root);
  const progress = $<HTMLProgressElement>('[data-sp-progress]', root);
  const out = $<HTMLElement>('[data-sp-results]', root);
  let rows: Row[] = [];
  let model: PairModel | null = null;
  let lastReport: unknown = null;

  fetch(modelUrl).then((r) => (r.ok ? r.json() : null)).then((m) => { model = m ? validateModel(m) : null; }).catch(() => { model = null; });

  const say = (text: string, kind: 'info' | 'error' = 'info') => { msg.textContent = text; msg.dataset.kind = kind; };

  function labels(): (string | null)[] {
    let pattern: string | null = regex.value.trim() || null;
    if (pattern) { try { new RegExp(pattern); regex.removeAttribute('aria-invalid'); } catch { regex.setAttribute('aria-invalid', 'true'); pattern = null; } }
    return rows.map((r) => conditionLabel(r[fieldSel.value], pattern));
  }

  function renderPreview() {
    const counts = new Map<string, number>();
    let unknown = 0;
    for (const l of labels()) l === null ? unknown++ : counts.set(l, (counts.get(l) ?? 0) + 1);
    preview.replaceChildren(
      el('p', { class: 'small' }, `${counts.size} condition label${counts.size === 1 ? '' : 's'} from ${rows.length} runs${unknown ? `; ${unknown} run${unknown === 1 ? '' : 's'} without a label (treated as unknown)` : ''}.`),
      el('ul', { class: 'sp-chips' }, ...[...counts.entries()].sort().slice(0, 30).map(([k, v]) => el('li', {}, `${k} `, el('span', { class: 'num muted' }, `×${v}`)))),
    );
    runBtn.disabled = counts.size < 2;
    if (counts.size > 12) preview.append(el('p', { class: 'small note--warn' }, 'Many distinct labels: this field may hold sample IDs rather than conditions. Use a pattern to extract the condition, for example ^(\\w+)_rep.'));
  }

  async function load(acc: string) {
    out.replaceChildren(); step2.hidden = true; lastReport = null;
    if (!ACCESSION.test(acc)) { say('Enter an ENA or SRA study accession such as PRJEB2445 or SRP012345.', 'error'); return; }
    say(`Loading run metadata for ${acc} from ENA…`);
    try { rows = await runMetadata(acc); } catch (e) { say((e as Error).message, 'error'); return; }
    if (rows.length > MAX_RUNS) { say(`${acc} has ${rows.length} runs. The browser tool audits up to ${MAX_RUNS}; use the command-line tool for larger studies.`, 'error'); return; }
    const distinct = (f: string) => new Set(rows.map((r) => (r[f] ?? '').trim()).filter(Boolean)).size;
    const options = CONDITION_FIELDS.filter((f) => distinct(f) >= 1);
    fieldSel.replaceChildren(...options.map((f) => el('option', { value: f }, `${f} (${distinct(f)} distinct)`)));
    const best = options.find((f) => distinct(f) >= 2 && distinct(f) < rows.length) ?? options[0];
    if (best) fieldSel.value = best;
    say(`${rows.length} runs found. Choose where the biological condition is recorded, then run the audit. About ${Math.round((rows.length * HEAD_BYTES) / 1e6)} MB will be read from ENA.`);
    step2.hidden = false;
    renderPreview();
  }

  async function run() {
    runBtn.disabled = true; out.replaceChildren(); progress.hidden = false; progress.max = rows.length; progress.value = 0;
    const conds = labels();
    const results: RunResult[] = rows.map((r, i) => ({ run: r.run_accession, condition: conds[i], instrumentModel: r.instrument_model || null, nReads: 0, scheme: 'unresolved', observed: null, fingerprint: null, inferred: null, error: null }));
    let next = 0;
    async function worker() {
      while (next < rows.length) {
        const i = next++;
        const url = firstFastqUrl(rows[i]);
        try {
          if (!url) throw new Error('no FASTQ listed');
          const recs = parseFastqText(await gunzipPrefix(await fetchHead(url)));
          const origins = recs.map((x) => parseReadName(x.header));
          const schemes = new Map<string, number>();
          origins.forEach((o) => schemes.set(o.scheme, (schemes.get(o.scheme) ?? 0) + 1));
          Object.assign(results[i], { nReads: recs.length, scheme: [...schemes.entries()].sort((a, b) => b[1] - a[1])[0]?.[0] ?? 'unresolved', observed: majority(origins.map((o) => batchKey(o))), fingerprint: computeFingerprint(recs) });
        } catch (e) { results[i].error = (e as Error).message; }
        progress.value += 1;
        say(`Reading the first ${HEAD_BYTES / 1024} KB of each run from ENA: ${progress.value} of ${rows.length}.`);
      }
    }
    await Promise.all(Array.from({ length: CONCURRENCY }, worker));
    progress.hidden = true;

    const observed = assess(results.map((r) => [r.condition, r.observed]));
    const withFp = results.filter((r) => r.fingerprint);
    let inferred: ConfoundingReport | null = null;
    let P: number[][] | null = null;
    let withheld: string | null = null;
    const fpsAll = withFp.map((r) => r.fingerprint!), instAll = withFp.map((r) => r.instrumentModel);
    if (model && withFp.length >= 2 && !withinDomain(model, fpsAll, instAll)) {
      const frac = outOfDomainFraction(model, fpsAll, instAll) ?? 0;
      withheld = `${Math.round(frac * 100)}% of run pairs lie outside the range of the studies the model was trained on, so inferred batches are withheld rather than guessed.`;
    } else if (model && withFp.length >= 2) {
      P = pairwiseProbability(model, withFp.map((r) => r.fingerprint!), withFp.map((r) => r.instrumentModel));
      clusterRuns(P, typeof model.meta?.threshold === 'number' ? model.meta.threshold : 0.5).forEach((c, k) => (withFp[k].inferred = `inferred:${c + 1}`));
      inferred = assess(results.map((r) => [r.condition, r.inferred]));
    }
    lastReport = { tool: 'batchsentry-web', accession: input.value.trim(), head_bytes: HEAD_BYTES, condition_field: fieldSel.value, condition_regex: regex.value || null, model_status: model?.meta?.status ?? null, inferred_withheld: withheld, observed, inferred, runs: results };

    const nNames = results.filter((r) => r.observed).length;
    const dl = el('button', { type: 'button', class: 'btn btn--ghost' }, 'Download report (JSON)');
    dl.addEventListener('click', () => {
      const a = el('a', { href: URL.createObjectURL(new Blob([JSON.stringify(lastReport, null, 2)], { type: 'application/json' })), download: `batchsentry-${input.value.trim()}.json` });
      a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 1000);
    });
    out.append(
      el('h2', { tabindex: '-1', id: 'sp-results-h' }, `Audit of ${input.value.trim()}`),
      el('div', { class: 'sp-verdicts' },
        verdictCard('From read names', `Flowcell IDs found in ${nNames} of ${results.length} runs. Observed, not modelled.`, observed),
        verdictCard('From technical fingerprints', 'Batches inferred from technical fingerprints. Experimental.', inferred,
          withheld ? withheld : model ? 'On held-out public studies the model beat simple baselines, but it wrongly split 28% of single-flowcell studies and half its CONFOUNDED calls were false. Treat this as a lead to check, not a finding.' : 'The fingerprint model could not be loaded.')),
    );
    if (observed.batches.length >= 1 && Object.keys(observed.table).length) out.append(matrixFigure(observed, 'Runs per condition and flowcell, from read names. Each row is a condition and each column a flowcell; circle area is the number of runs. Coloured bars mark groups that share no flowcell.'));
    if (inferred && inferred.batches.length >= 1) out.append(matrixFigure(inferred, 'Runs per condition and inferred batch, from technical fingerprints (experimental).'));
    if (P) out.append(heatmapFigure(P, withFp));
    out.append(runsTable(results), el('div', { class: 'btn-row' }, dl));
    say('Audit complete.');
    $<HTMLElement>('#sp-results-h', out).focus();
    runBtn.disabled = false;
  }

  form.addEventListener('submit', (e) => { e.preventDefault(); void load(input.value.trim().toUpperCase()); });
  fieldSel.addEventListener('change', renderPreview);
  regex.addEventListener('input', renderPreview);
  runBtn.addEventListener('click', () => void run());
  root.querySelectorAll<HTMLButtonElement>('[data-sp-example]').forEach((b) => b.addEventListener('click', async () => {
    input.value = b.dataset.spExample!;
    await load(b.dataset.spExample!);
    if (b.dataset.spField && rows.length) { fieldSel.value = b.dataset.spField; regex.value = b.dataset.spRegex ?? ''; renderPreview(); }
  }));
}
