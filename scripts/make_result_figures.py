"""README / preprint figures from the v1.1 main-study results (static SVG, no screenshots).

Inputs are committed files only:
  study/results/v1.1/summary.json, study/results/v1.1/q3_test.json,
  study/examples/PRJNA292033_heldout_report.json
Outputs: docs/assets/results-q1.svg, results-q2-year.svg, results-q3.svg, example-heldout-heatmap.svg

Palette (validated with the dataviz validator, light surface #f7f6f1): bulk #33568f,
single-cell #b0501c, context grey #a9a496; heatmap is a single-hue ramp. Text uses ink tokens.
Run: python scripts/make_result_figures.py
"""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "study" / "results" / "v1.1"
ASSETS = ROOT / "docs" / "assets"
INK, INK2, INK3, RULE, PAPER = "#0f1b2d", "#33415a", "#56607a", "#d9d5c8", "#f7f6f1"
BULK, SC, CONTEXT = "#33568f", "#b0501c", "#a9a496"
FONT = "-apple-system,'Segoe UI',Roboto,Helvetica,Arial,sans-serif"
MONO = "ui-monospace,SFMono-Regular,Menlo,monospace"


def text(x, y, s, size=12, fill=INK2, anchor="start", weight="400", family=FONT):
    return (
        f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" font-family="{family}" font-size="{size}" '
        f'font-weight="{weight}" fill="{fill}">{s}</text>'
    )


def head(w, h, title, desc):
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" role="img" aria-labelledby="t d">',
        f'<title id="t">{title}</title>',
        f'<desc id="d">{desc}</desc>',
        f'<rect width="{w}" height="{h}" fill="{PAPER}" rx="10"/>',
    ]


def pct(v):
    return f"{100 * v:.0f}%"


def dot_ci(o, x, cy, est, lo, hi, colour):
    o.append(
        f'<line x1="{x(lo):.1f}" y1="{cy}" x2="{x(hi):.1f}" y2="{cy}" stroke="{colour}" stroke-width="2" stroke-linecap="round"/>'
    )
    o.append(f'<circle cx="{x(est):.1f}" cy="{cy}" r="6" fill="{colour}" stroke="{PAPER}" stroke-width="2"/>')


def q1_figure(s):
    rows = [
        ("Confounded, among studies", "with more than one batch", "CONFOUNDED_among_multi_batch"),
        ("Confounded, among all", "assessable studies", "CONFOUNDED"),
        ("Unbalanced (connected, but", "condition tracks batch)", "UNBALANCED"),
    ]
    w, left, right, top, gh = 780, 230, 120, 84, 64
    pw = w - left - right
    h = top + gh * len(rows) + 64
    x = lambda v: left + pw * v / 0.6
    o = head(
        w,
        h,
        "How often is condition confounded with sequencing batch?",
        "Weighted estimates with 95% cluster-bootstrap intervals, bulk and single-cell RNA-seq, v1.1 main study.",
    )
    o.append(text(24, 32, "How often is the condition confounded with sequencing batch?", 16, INK, weight="600"))
    o.append(f'<circle cx="{left}" cy="56" r="6" fill="{BULK}"/>' + text(left + 12, 60, "bulk RNA-seq"))
    o.append(f'<circle cx="{left + 130}" cy="56" r="6" fill="{SC}"/>' + text(left + 142, 60, "single-cell RNA-seq"))
    for t in (0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6):
        o.append(f'<line x1="{x(t):.1f}" y1="{top - 6}" x2="{x(t):.1f}" y2="{top + gh * len(rows)}" stroke="{RULE}"/>')
        o.append(text(x(t), top + gh * len(rows) + 18, pct(t), 11, INK3, "middle"))
    for i, (l1, l2, key) in enumerate(rows):
        y0 = top + gh * i
        o.append(text(left - 14, y0 + 24, l1, 12, INK2, "end"))
        o.append(text(left - 14, y0 + 39, l2, 12, INK2, "end"))
        for k, (stratum, colour) in enumerate((("bulk", BULK), ("single_cell", SC))):
            e = s["strata"][stratum]["q1_confounding"]["run_level"][key]
            cy = y0 + 20 + 18 * k
            dot_ci(o, x, cy, e["p_w"], e["lo_w"], e["hi_w"], colour)
            o.append(text(x(e["hi_w"]) + 8, cy + 4, f"{pct(e['p_w'])}  ({e['k']}/{e['n']})", 11, INK2))
    nb = s["strata"]["bulk"]["flow"]["q1_evaluable"]
    ns = s["strata"]["single_cell"]["flow"]["q1_evaluable"]
    o.append(
        text(
            24,
            h - 30,
            f"Run-level batch (flowcell). Assessable: {nb} bulk and {ns} single-cell studies that keep flowcell IDs and have a usable condition.",
            11,
            INK3,
        )
    )
    o.append(
        text(
            24,
            h - 14,
            "Dots: weighted estimate for the public archive, 2014-2024; lines: 95% interval (bootstrap over release weeks). Counts are unweighted.",
            11,
            INK3,
        )
    )
    o.append("</svg>")
    (ASSETS / "results-q1.svg").write_text("\n".join(o) + "\n")


def q2_figure(s):
    bins = ["2014-2016", "2017-2019", "2020-2022", "2023-2024"]
    w, left, right, top, plot_h = 780, 70, 140, 80, 220
    pw = w - left - right
    h = top + plot_h + 80
    xs = {b: left + pw * (i + 0.5) / len(bins) for i, b in enumerate(bins)}
    y = lambda v: top + plot_h * (1 - v)
    o = head(
        w,
        h,
        "Share of public studies whose read names keep flowcell IDs, by release year",
        "Weighted estimates with 95% intervals for bulk and single-cell RNA-seq studies, v1.1 main study.",
    )
    o.append(
        text(
            24,
            32,
            "Do public copies keep the flowcell ID? Share of studies, by first release year",
            16,
            INK,
            weight="600",
        )
    )
    o.append(f'<circle cx="{left}" cy="56" r="6" fill="{BULK}"/>' + text(left + 12, 60, "bulk RNA-seq"))
    o.append(f'<circle cx="{left + 130}" cy="56" r="6" fill="{SC}"/>' + text(left + 142, 60, "single-cell RNA-seq"))
    for t in (0, 0.25, 0.5, 0.75, 1.0):
        o.append(f'<line x1="{left}" y1="{y(t):.1f}" x2="{left + pw}" y2="{y(t):.1f}" stroke="{RULE}"/>')
        o.append(text(left - 10, y(t) + 4, pct(t), 11, INK3, "end"))
    for b in bins:
        o.append(text(xs[b], top + plot_h + 20, b.replace("-", "–"), 12, INK2, "middle"))
    for k, (stratum, colour, dx) in enumerate((("bulk", BULK, -10), ("single_cell", SC, 10))):
        by = s["strata"][stratum]["q2_retention"]["by_year"]
        pts = [(b, by[b]) for b in bins if b in by and by[b]["n"] >= 10]
        path = " ".join(f"{'M' if i == 0 else 'L'}{xs[b] + dx:.1f},{y(e['p_w']):.1f}" for i, (b, e) in enumerate(pts))
        o.append(f'<path d="{path}" fill="none" stroke="{colour}" stroke-width="2" stroke-opacity="0.5"/>')
        for b, e in pts:
            cx = xs[b] + dx
            o.append(
                f'<line x1="{cx:.1f}" y1="{y(e["lo_w"]):.1f}" x2="{cx:.1f}" y2="{y(e["hi_w"]):.1f}" stroke="{colour}" stroke-width="2" stroke-linecap="round"/>'
            )
            o.append(
                f'<circle cx="{cx:.1f}" cy="{y(e["p_w"]):.1f}" r="6" fill="{colour}" stroke="{PAPER}" stroke-width="2"/>'
            )
        _, last = pts[-1]
        o.append(
            text(
                left + pw + 14,
                y(last["p_w"]) + 4 + (10 if k else -6),
                f"{'bulk' if k == 0 else 'single-cell'} {pct(last['p_w'])}",
                12,
                INK2,
            )
        )
    ov = s["strata"]["bulk"]["q2_retention"]["overall"]
    o.append(
        text(
            24,
            h - 30,
            f"Bulk overall: {pct(ov['p_w'])} (95% interval {pct(ov['lo_w'])}–{pct(ov['hi_w'])}), {ov['n']} studies. Year bins with fewer than 10 studies are not drawn.",
            11,
            INK3,
        )
    )
    o.append(
        text(
            24,
            h - 14,
            "Weighted to the public archive (ENA); lines: 95% bootstrap interval over release weeks. Single-cell: studies with downloadable FASTQ only.",
            11,
            INK3,
        )
    )
    o.append("</svg>")
    (ASSETS / "results-q2-year.svg").write_text("\n".join(o) + "\n")


def q3_figure(t):
    multi = sorted((p for p in t["per_study"] if p["n_flowcells"] >= 2), key=lambda p: (-p["ari_model"], p["study"]))
    for p in multi:
        p["best_base"] = max(v for k, v in p.items() if k.startswith("ari_") and k != "ari_model")
    w, left, right, top, row_h = 780, 150, 40, 78, 18
    pw = w - left - right
    h = top + row_h * len(multi) + 84
    x = lambda v: left + pw * max(0.0, v)
    o = head(
        w,
        h,
        "Held-out test: batch recovery from fingerprints, per study",
        f"Adjusted Rand index between inferred and true flowcells for {len(multi)} held-out studies with more than one flowcell.",
    )
    o.append(
        text(
            24, 32, f"Recovering hidden flowcells on {len(multi)} held-out studies (scored once)", 16, INK, weight="600"
        )
    )
    o.append(f'<circle cx="{left}" cy="54" r="6" fill="{BULK}"/>' + text(left + 12, 58, "fingerprint model"))
    o.append(
        f'<circle cx="{left + 150}" cy="54" r="6" fill="{CONTEXT}"/>'
        + text(left + 162, 58, "best of 4 simple baselines, chosen per study")
    )
    for v in (0, 0.25, 0.5, 0.75, 1.0):
        o.append(
            f'<line x1="{x(v):.1f}" y1="{top - 6}" x2="{x(v):.1f}" y2="{top + row_h * len(multi)}" stroke="{RULE}"/>'
        )
        o.append(text(x(v), top + row_h * len(multi) + 16, f"{v:g}", 11, INK3, "middle"))
    for i, p in enumerate(multi):
        cy = top + row_h * i + row_h / 2
        o.append(text(left - 12, cy + 4, p["study"], 10.5, INK2, "end", family=MONO))
        a, b = sorted((p["best_base"], p["ari_model"]))
        if b - a > 0.01:
            o.append(f'<line x1="{x(a):.1f}" y1="{cy}" x2="{x(b):.1f}" y2="{cy}" stroke="{RULE}" stroke-width="2"/>')
        o.append(
            f'<circle cx="{x(p["best_base"]):.1f}" cy="{cy}" r="5" fill="{CONTEXT}" stroke="{PAPER}" stroke-width="2"/>'
        )
        o.append(
            f'<circle cx="{x(p["ari_model"]):.1f}" cy="{cy}" r="5" fill="{BULK}" stroke="{PAPER}" stroke-width="2"/>'
        )
    m = t["ari_multi_flowcell"]["model"]["median"]
    o.append(
        text(
            left + pw / 2,
            top + row_h * len(multi) + 36,
            "Adjusted Rand index vs true flowcells (1 = perfect, 0 = chance)",
            12,
            INK2,
            "middle",
        )
    )
    o.append(
        text(
            24,
            h - 28,
            f"Median: model {m:.2f}; every fixed baseline 0.00 (one-sided Wilcoxon p = {t['h3']['wilcoxon_one_sided_p']:.1e}). Against the per-study best baseline the gain is small.",
            11,
            INK3,
        )
    )
    o.append(
        text(
            24,
            h - 12,
            f"Safety: {t['safety']['false_split']} single-flowcell studies were wrongly split. Inferred batches are leads to check, not findings.",
            11,
            INK3,
        )
    )
    o.append("</svg>")
    (ASSETS / "results-q3.svg").write_text("\n".join(o) + "\n")


def _ramp(p: float) -> str:
    a, b = (0xF7, 0xF6, 0xF1), (0x07, 0x54, 0x50)
    return "#" + "".join(f"{round(a[i] + (b[i] - a[i]) * p):02x}" for i in range(3))


def heldout_heatmap(rep):
    inf = rep["inferred"]
    runs = {r["run_accession"]: r for r in rep["runs"]}
    order0, P0 = inf["run_order"], inf["pairwise_probability"]
    idx = sorted(
        range(len(order0)),
        key=lambda i: (runs[order0[i]]["observed_batch"], runs[order0[i]]["condition"] or "", order0[i]),
    )
    n, cell, left, top = len(idx), 22, 190, 76
    size = n * cell
    w, h = max(780, left + size + 170), top + size + 76
    o = head(
        w,
        h,
        f"{rep['accession']}: probability that two runs share a flowcell, from fingerprints only",
        f"{n} by {n} matrix for a held-out study; outlined blocks are the true flowcells from read names.",
    )
    o.append(
        text(
            24,
            30,
            f"A typical held-out study ({rep['accession']}): which runs look like the same flowcell?",
            16,
            INK,
            weight="600",
        )
    )
    o.append(
        text(
            24,
            50,
            "Colour: the model's probability from technical fingerprints only. Outlines: true flowcells, read from the read names.",
            12,
            INK2,
        )
    )
    for a, i in enumerate(idx):
        for b, j in enumerate(idx):
            o.append(
                f'<rect x="{left + b * cell}" y="{top + a * cell}" width="{cell}" height="{cell}" fill="{_ramp(P0[i][j])}"/>'
            )
    groups = []
    for a, i in enumerate(idx):
        fc = runs[order0[i]]["observed_batch"]
        if groups and groups[-1][0] == fc:
            groups[-1] = (fc, groups[-1][1], a)
        else:
            groups.append((fc, a, a))
    for fc, s0, e0 in groups:
        y0, y1 = top + s0 * cell, top + (e0 + 1) * cell
        o.append(
            f'<rect x="{left + s0 * cell}" y="{y0}" width="{(e0 - s0 + 1) * cell}" height="{y1 - y0}" fill="none" stroke="{INK}" stroke-width="1.5"/>'
        )
        o.append(text(left - 14, (y0 + y1) / 2, f"flowcell {fc.split(':')[1]}", 12, INK2, "end", family=MONO))
        conds = sorted({runs[order0[i]]["condition"] for i in idx[s0 : e0 + 1]} - {None})
        o.append(text(left - 14, (y0 + y1) / 2 + 15, f"{e0 - s0 + 1} runs: {', '.join(conds)}", 11, INK3, "end"))
    lx, ly = left + size + 30, top
    for k in range(50):
        o.append(f'<rect x="{lx}" y="{ly + (49 - k) * 4}" width="14" height="4" fill="{_ramp(k / 49)}"/>')
    o.append(text(lx + 20, ly + 8, "1.0 same flowcell", 11))
    o.append(text(lx + 20, ly + 200, "0.0 different", 11))
    ari = next(p for p in json.loads((RES / "q3_test.json").read_text())["per_study"] if p["study"] == rep["accession"])
    o.append(
        text(
            24,
            h - 30,
            f"True verdict (read names): {rep['observed']['verdict']}. From fingerprints: {rep['inferred']['verdict']}, {ari['n_inferred_batches']} inferred batches for {ari['n_flowcells']} flowcells (ARI {ari['ari_model']:.2f}; the test-set median is {json.loads((RES / 'q3_test.json').read_text())['ari_multi_flowcell']['model']['median']:.2f}).",
            11,
            INK3,
        )
    )
    o.append(
        text(
            24,
            h - 14,
            f"Chosen because its score is the closest to the test-set median, not because it looks good. Source: study/examples/{rep['accession']}_heldout_report.json",
            11,
            INK3,
        )
    )
    o.append("</svg>")
    (ASSETS / "example-heldout-heatmap.svg").write_text("\n".join(o) + "\n")


if __name__ == "__main__":
    s = json.loads((RES / "summary.json").read_text())
    q1_figure(s)
    q2_figure(s)
    q3_figure(json.loads((RES / "q3_test.json").read_text()))
    heldout_heatmap(json.loads((ROOT / "study" / "examples" / "PRJNA292033_heldout_report.json").read_text()))
    print("wrote results-q1.svg, results-q2-year.svg, results-q3.svg, example-heldout-heatmap.svg")
