"""Regenerate the README figure from lattice_windows.json. Standard library only."""

from html import escape
import json
from math import log2
from pathlib import Path

BASE = Path(__file__).resolve().parent


def main():
    data = json.loads((BASE / "lattice_windows.json").read_text())["four_cycle"]
    rows = data["rows"]
    assert data["drive"] == dict(omega=0.5, E0=0.5, eps=0.5, n_cyc=4)
    assert all(r["Nt"] == 600 for r in rows)
    q = [r["q"] for r in rows]
    v = [r["bins"]["2"] for r in rows]
    linear = v[0]["linear_norm"]
    assert all(abs(b["linear_norm"] - linear) < 1e-12 for b in v)
    raw = [b["raw_norm"] for b in v]
    err = [b["residual_norm"] for b in v]

    ink = "#172f43"
    muted = "#4a6073"
    blue = "#006b7a"
    orange = "#b74418"
    def x(k):
        return 74 + 602*log2(k/q[0])/log2(q[-1]/q[0])
    def y(a):
        return 422 - a*25000

    elements = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 962 516" width="962" height="516" role="img" aria-labelledby="title desc">',
                '<title id="title">Second harmonic for fillings +2 and +1 under the four-cycle pulse</title>',
                '<desc id="desc">The raw distance approaches the nonzero windowed Landau distance. The error of the complex vector decreases as the band count increases.</desc>',
                '<rect width="962" height="516" fill="#ffffff"/>',
                '<g font-family="DejaVu Sans, Arial, sans-serif">']

    def text(x0, y0, label, size=15, color=ink, weight=400, anchor="start"):
        elements.append(f'<text x="{x0:.2f}" y="{y0:.2f}" font-size="{size}" fill="{color}" font-weight="{weight}" text-anchor="{anchor}">{escape(str(label))}</text>')

    def line(x1, y1, x2, y2, color, width=1, dashed=False):
        extra = ' stroke-dasharray="7 5"' if dashed else ''
        elements.append(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" stroke="{color}" stroke-width="{width}"{extra}/>')

    text(35, 37, "Second harmonic for fillings +2 and +1", 24, ink, 700)
    text(35, 66, "Four cycles at half the cyclotron frequency, symmetric Hann, 600 samples", 16, muted)
    text(74, 100, "Current norm in units of 0.001", 15, muted, 600)
    for level in range(0, 13, 2):
        yy = y(level/1000)
        line(74, yy, 676, yy, "#dbe2e7" if level else muted)
        text(57, yy+5, level, 15, muted, anchor="end")
    for k in q:
        xx = x(k)
        text(xx, 449, k, 15, muted, anchor="middle")
        line(xx, 422, xx, 428, muted)
    text(375, 488, "Magnetic band count q  (log scale)", 16, ink, 600, "middle")
    line(x(q[0]), y(linear), x(q[-1]), y(linear), muted, 2, True)
    for arr, color in ((raw, blue), (err, orange)):
        points = " ".join(f"{x(k):.2f},{y(z):.2f}" for k, z in zip(q, arr))
        elements.append(f'<polyline points="{points}" fill="none" stroke="{color}" stroke-width="3" stroke-linejoin="round"/>')
        for k, z in zip(q, arr):
            xx, yy = x(k), y(z)
            if color == blue:
                elements.append(f'<circle cx="{xx:.2f}" cy="{yy:.2f}" r="5" fill="{color}" stroke="white" stroke-width="1.5"/>')
            else:
                elements.append(f'<rect x="{xx-4.75:.2f}" y="{yy-4.75:.2f}" width="9.5" height="9.5" fill="{color}" stroke="white" stroke-width="1.3"/>')
    line(682, y(raw[-1])-1, 705, 250, blue, 1.5)
    text(716, 243, "Raw distance", 16, blue, 700)
    text(716, 265, f"{1000*raw[-1]:.3f} at q = {q[-1]}", 15, ink)
    line(682, y(linear)+1, 705, 323, muted, 1.5, True)
    text(716, 320, "Landau distance", 16, muted, 700)
    text(716, 342, f"{1000*linear:.3f} in this window", 15, ink)
    line(682, y(err[-1]), 705, 395, orange, 1.5)
    text(716, 392, "Complex-vector error", 16, orange, 700)
    text(716, 414, f"{1000*err[-1]:.3f} at q = {q[-1]}", 15, ink)
    elements.extend(["</g>", "</svg>"])
    (BASE / "window_convergence.svg").write_text("\n".join(elements) + "\n")
    print("Wrote window_convergence.svg")


if __name__ == "__main__":
    main()
