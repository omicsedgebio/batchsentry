"""Generate docs/assets/confounding-explainer.svg (animated README figure).

The resting state of every element is its *final* state; the animation runs
from the start state to it. So with reduced motion (animation: none) readers
see the finished picture, not a half-drawn one.
Run: python scripts/make_readme_figures.py
"""

from pathlib import Path

W, H = 780, 340
TREATED, CONTROL = "#33568f", "#b0501c"
OUT = Path(__file__).resolve().parent.parent / "docs" / "assets" / "confounding-explainer.svg"


def panel(x0: int, title: str, assignment: list[tuple[str, int, int]], verdict: str, verdict_color: str, pid: str):
    samples = [("T", 0), ("T", 1), ("T", 2), ("C", 0), ("C", 1), ("C", 2)]
    start = {s: (x0 + 46, 88 + 34 * i) for i, s in enumerate(samples)}
    slot = lambda fc, k: (x0 + 232 + 40 * k, 112 if fc == 0 else 222)
    out, css = [], []
    out.append(f'<text x="{x0 + 180}" y="34" class="t">{title}</text>')
    out.append(f'<text x="{x0 + 46}" y="66" class="s" text-anchor="middle">samples</text>')
    for fc, (name, y) in enumerate((("Flowcell A", 78), ("Flowcell B", 188))):
        out.append(f'<rect x="{x0 + 200}" y="{y}" width="146" height="68" rx="8" class="fc"/>')
        out.append(f'<text x="{x0 + 273}" y="{y - 7}" class="s" text-anchor="middle">{name}</text>')
    for i, (kind, n) in enumerate(samples):
        sx, sy = start[(kind, n)]
        out.append(f'<circle cx="{sx}" cy="{sy}" r="10" class="ghost"/>')
    for i, (kind, n, fc_k) in enumerate(assignment):
        fc, k = divmod(fc_k, 3)
        tx, ty = slot(fc, k)
        sx, sy = start[(kind, n)]
        name = f"{pid}d{i}"
        a, b = 8 + 5 * i, 26 + 5 * i
        css.append(
            f"@keyframes {name}{{0%,{a}%{{transform:translate({sx - tx}px,{sy - ty}px)}}"
            f"{b}%,100%{{transform:translate(0,0)}}}}"
            f".{name}{{animation:{name} 9s ease-in-out infinite}}"
        )
        color = TREATED if kind == "T" else CONTROL
        out.append(f'<circle cx="{tx}" cy="{ty}" r="10" fill="{color}" class="{name}"/>')
    css.append(f"@keyframes {pid}v{{0%,62%{{opacity:0}}70%,100%{{opacity:1}}}}.{pid}v{{animation:{pid}v 9s infinite}}")
    out.append(f'<text x="{x0 + 180}" y="300" class="v {pid}v" fill="{verdict_color}">{verdict}</text>')
    return "\n".join(out), "".join(css)


left, css_l = panel(
    0,
    "Confounded design",
    [("T", 0, 0), ("T", 1, 1), ("T", 2, 2), ("C", 0, 3), ("C", 1, 4), ("C", 2, 5)],
    "Treatment = flowcell. Not separable.",
    "#b0501c",
    "a",
)
right, css_r = panel(
    400,
    "Balanced design",
    [("T", 0, 0), ("C", 0, 1), ("T", 1, 2), ("C", 1, 3), ("T", 2, 4), ("C", 2, 5)],
    "Both conditions on both flowcells. Separable.",
    "#0a6b67",
    "b",
)
svg = f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" role="img" aria-labelledby="t d">
<title id="t">Confounded versus balanced sequencing designs</title>
<desc id="d">Left: all treated samples go to flowcell A and all controls to flowcell B, so treatment and flowcell cannot be separated. Right: treated and control samples are spread across both flowcells, so they can.</desc>
<style>
.t{{font:600 17px Georgia,'Source Serif 4',serif;fill:#0f1b2d;text-anchor:middle}}
.s{{font:500 11px ui-monospace,Menlo,monospace;fill:#56607a;letter-spacing:.06em;text-transform:uppercase}}
.v{{font:600 14px -apple-system,'Segoe UI',Roboto,sans-serif;text-anchor:middle}}
.fc{{fill:#efede5;stroke:#a9a496}}
.ghost{{fill:none;stroke:#d9d5c8;stroke-dasharray:3 3}}
{css_l}{css_r}
@media (prefers-reduced-motion:reduce){{*{{animation:none!important}}}}
</style>
<rect width="{W}" height="{H}" fill="#f7f6f1" rx="10"/>
<line x1="390" y1="20" x2="390" y2="{H - 20}" stroke="#d9d5c8"/>
{left}
{right}
<g font-family="-apple-system,'Segoe UI',Roboto,sans-serif" font-size="12" fill="#33415a">
<circle cx="300" cy="326" r="6" fill="{TREATED}"/><text x="311" y="330">treated</text>
<circle cx="400" cy="326" r="6" fill="{CONTROL}"/><text x="411" y="330">control</text>
</g>
</svg>
"""
OUT.write_text(svg)
print(f"wrote {OUT}")


# ---------------------------------------------------------------- data figures
# Static README images generated from committed data (no screenshots).
# Palette validated with the dataviz validator: model #33568f vs context gray;
# the heatmap is a single-hue ramp (paper -> accent ink).
import json

ROOT = Path(__file__).resolve().parent.parent
INK, INK2, INK3, RULE, PAPER = "#0f1b2d", "#33415a", "#56607a", "#d9d5c8", "#f7f6f1"
MODEL, CONTEXT = "#33568f", "#a9a496"
FONT = "-apple-system,'Segoe UI',Roboto,Helvetica,Arial,sans-serif"
MONO = "ui-monospace,SFMono-Regular,Menlo,monospace"


def pilot_ari_figure() -> None:
    res = json.loads((ROOT / "study" / "pilot_results.json").read_text())
    rows = [p for p in res["per_study"] if p["n_flowcells"] >= 2]
    for p in rows:
        p["best_base"] = max(v for k, v in p.items() if k.startswith("ari_") and k != "ari_model")
    rows.sort(key=lambda p: (-p["ari_model"], p["study"]))
    left, _right, top, row_h = 190, 40, 78, 30
    w, plot_w = 760, 760 - 190 - 40
    h = top + row_h * len(rows) + 70
    x = lambda v: left + plot_w * max(0.0, v)
    o = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" role="img" aria-labelledby="t d">',
        '<title id="t">Pilot: batch recovery per study, model versus best baseline</title>',
        (
            '<desc id="d">For 11 public RNA-seq studies with more than one flowcell, adjusted Rand index between inferred and true flowcells. '
            "The fingerprint model is at least as good as the best baseline in 10 of 11 studies (worse in PRJNA563855).</desc>"
        ),
        f'<rect width="{w}" height="{h}" fill="{PAPER}" rx="10"/>',
        f'<text x="24" y="32" font-family="{FONT}" font-size="16" font-weight="600" fill="{INK}">How well are hidden flowcells recovered? (pilot, 11 studies)</text>',
        f'<circle cx="{left}" cy="54" r="6" fill="{MODEL}"/><text x="{left + 12}" y="58" font-family="{FONT}" font-size="12" fill="{INK2}">fingerprint model</text>',
        f'<circle cx="{left + 150}" cy="54" r="6" fill="{CONTEXT}"/><text x="{left + 162}" y="58" font-family="{FONT}" font-size="12" fill="{INK2}">best of 4 simple baselines</text>',
    ]
    for t in (0, 0.25, 0.5, 0.75, 1.0):
        o.append(
            f'<line x1="{x(t)}" y1="{top - 8}" x2="{x(t)}" y2="{top + row_h * len(rows)}" stroke="{RULE}" stroke-width="1"/>'
        )
        o.append(
            f'<text x="{x(t)}" y="{top + row_h * len(rows) + 18}" text-anchor="middle" font-family="{FONT}" font-size="11" fill="{INK3}">{t:g}</text>'
        )
    for i, p in enumerate(rows):
        cy = top + row_h * i + row_h / 2
        o.append(
            f'<text x="{left - 14}" y="{cy + 4}" text-anchor="end" font-family="{MONO}" font-size="11.5" fill="{INK2}">{p["study"]}</text>'
        )
        a, b = sorted((p["best_base"], p["ari_model"]))
        if b - a > 0.01:
            o.append(f'<line x1="{x(a)}" y1="{cy}" x2="{x(b)}" y2="{cy}" stroke="{RULE}" stroke-width="2"/>')
        o.append(
            f'<circle cx="{x(p["best_base"])}" cy="{cy}" r="6" fill="{CONTEXT}" stroke="{PAPER}" stroke-width="2"/>'
        )
        o.append(f'<circle cx="{x(p["ari_model"])}" cy="{cy}" r="6" fill="{MODEL}" stroke="{PAPER}" stroke-width="2"/>')
    o.append(
        f'<text x="{left + plot_w / 2}" y="{top + row_h * len(rows) + 38}" text-anchor="middle" font-family="{FONT}" font-size="12" fill="{INK2}">Adjusted Rand index vs true flowcells (1 = perfect, 0 = chance)</text>'
    )
    o.append(
        f'<text x="24" y="{h - 12}" font-family="{FONT}" font-size="11" fill="{INK3}">Leave-one-study-out. Best baseline chosen per study after the fact (favours the baselines). A lone blue dot = baseline scored the same.</text>'
    )
    o.append("</svg>")
    (ROOT / "docs" / "assets" / "pilot-recovery.svg").write_text("\n".join(o) + "\n")


def _ramp(p: float) -> str:
    """Single-hue sequential ramp: paper (#f7f6f1) -> accent ink (#075450)."""
    a, b = (0xF7, 0xF6, 0xF1), (0x07, 0x54, 0x50)
    return "#" + "".join(f"{round(a[i] + (b[i] - a[i]) * p):02x}" for i in range(3))


def example_heatmap_figure() -> None:
    rep = json.loads((ROOT / "study" / "examples" / "PRJEB2445_layout_report.json").read_text())
    inf = rep["inferred"]
    runs = {r["run_accession"]: r for r in rep["runs"]}
    order0 = inf["run_order"]
    P0 = inf["pairwise_probability"]
    # order by read length then inferred batch, so the physical run types read as blocks
    idx = sorted(
        range(len(order0)),
        key=lambda i: (
            runs[order0[i]]["fingerprint"]["read_length_mode"] != 50,
            runs[order0[i]]["fingerprint"]["read_length_mode"],
            int(runs[order0[i]]["inferred_batch"].split(":")[1]),
            order0[i],
        ),
    )
    n, cell, left, top = len(idx), 9, 150, 70
    size = n * cell
    w, h = left + size + 150, top + size + 70
    o = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" role="img" aria-labelledby="t d">',
        '<title id="t">PRJEB2445: probability that two runs share a sequencing run</title>',
        '<desc id="d">48 by 48 matrix from technical fingerprints only. Three dark blocks match the three run types: 2x50 paired-end, 1x75 and 1x100 single-end.</desc>',
        f'<rect width="{w}" height="{h}" fill="{PAPER}" rx="10"/>',
        f'<text x="24" y="30" font-family="{FONT}" font-size="16" font-weight="600" fill="{INK}">Illumina Body Map (PRJEB2445): which runs look like the same sequencing run?</text>',
        f'<text x="24" y="50" font-family="{FONT}" font-size="12" fill="{INK2}">48 runs; read names carry no flowcell, so this comes from technical fingerprints alone.</text>',
    ]
    for a, i in enumerate(idx):
        for b, j in enumerate(idx):
            o.append(
                f'<rect x="{left + b * cell}" y="{top + a * cell}" width="{cell}" height="{cell}" fill="{_ramp(P0[i][j])}"/>'
            )
    # block labels by read length (direct labels, not colour)
    groups: list[tuple[str, int, int]] = []
    for a, i in enumerate(idx):
        r = runs[order0[i]]
        lab = f"{r['fingerprint']['read_length_mode']} bp {'paired-end' if r['condition'] == 'paired end' else 'single-end'}"
        if groups and groups[-1][0] == lab:
            groups[-1] = (lab, groups[-1][1], a)
        else:
            groups.append((lab, a, a))
    for lab, s, e in groups:
        y0, y1 = top + s * cell, top + (e + 1) * cell
        o.append(
            f'<rect x="{left + s * cell}" y="{y0}" width="{(e - s + 1) * cell}" height="{y1 - y0}" fill="none" stroke="{INK}" stroke-width="1"/>'
        )
        o.append(
            f'<line x1="{left - 10}" y1="{y0 + 2}" x2="{left - 10}" y2="{y1 - 2}" stroke="{INK3}" stroke-width="2"/>'
        )
        o.append(
            f'<text x="{left - 16}" y="{(y0 + y1) / 2 + 4}" text-anchor="end" font-family="{FONT}" font-size="12" fill="{INK2}">{lab}</text>'
        )
        o.append(
            f'<text x="{left - 16}" y="{(y0 + y1) / 2 + 19}" text-anchor="end" font-family="{FONT}" font-size="11" fill="{INK3}">{e - s + 1} runs</text>'
        )
    # colour scale
    lx, ly = left + size + 30, top
    for k in range(50):
        o.append(f'<rect x="{lx}" y="{ly + (49 - k) * 4}" width="14" height="4" fill="{_ramp(k / 49)}"/>')
    o.append(f'<text x="{lx + 20}" y="{ly + 8}" font-family="{FONT}" font-size="11" fill="{INK2}">1.0 same run</text>')
    o.append(
        f'<text x="{lx + 20}" y="{ly + 200}" font-family="{FONT}" font-size="11" fill="{INK2}">0.0 different</text>'
    )
    o.append(
        f'<text x="24" y="{h - 34}" font-family="{FONT}" font-size="11" fill="{INK3}">Outlined blocks: runs with the same read layout (different layouts cannot share a run). Dark inside a block = model groups them;</text>'
    )
    o.append(
        f'<text x="24" y="{h - 18}" font-family="{FONT}" font-size="11" fill="{INK3}">pale cells inside a block = the over-splitting noted in the README. Source: study/examples/PRJEB2445_layout_report.json</text>'
    )
    o.append("</svg>")
    (ROOT / "docs" / "assets" / "example-prjeb2445-heatmap.svg").write_text("\n".join(o) + "\n")


pilot_ari_figure()
# example_heatmap_figure(): retired from the README (v1.1); PRJEB2445 is outside the Q3 model's range.
print("wrote data figures")
