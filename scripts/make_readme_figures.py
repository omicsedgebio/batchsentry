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
