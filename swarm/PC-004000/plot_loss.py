#!/usr/bin/env python3
"""Draw a static SVG from the submitted mixed-state results (standard library)."""
import json
from math import log10
from pathlib import Path
from xml.sax.saxutils import escape

BASE = Path(__file__).resolve().parent / "data"
INK, SUB, TEAL, RUST = '#142f42', '#475d70', '#006e70', '#b64720'
GRID, PALE = '#dce6eb', '#f0f6f8'
SUP = str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹')


def draw(data):
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="490" '
           'viewBox="0 0 1200 490" role="img" aria-labelledby="title description">',
           '<title id="title">Optical loss in the two-branch Gaussian model</title>',
           '<desc id="description">Left, residual log-negativity at r=10.4 and '
           'fixed squeezed-frame amplitude 0.6. Right, abstract two-branch Gaussian '
           'working lab half-displacement b for the two targets, allowing r >= 0. '
           'Both horizontal axes are logarithmic. Values are in Sections 3.3 and 3.5.1.</desc>',
           '<rect width="1200" height="490" fill="white"/>',
           '<g font-family="DejaVu Sans, sans-serif" fill="' + INK + '">']

    def label(x, y, s, size=18, anchor='start', color=INK, weight=400):
        svg.append(f'<text x="{x:.3f}" y="{y}" text-anchor="{anchor}" '
                   f'fill="{color}" font-size="{size}" font-weight="{weight}">{escape(s)}</text>')

    def line(x1, y1, x2, y2, color=GRID, width=1):
        svg.append(f'<line x1="{x1:.3f}" y1="{y1}" x2="{x2:.3f}" y2="{y2}" '
                   f'stroke="{color}" stroke-width="{width}"/>')

    def mark(x, y, diamond=False):
        if diamond:
            svg.append(f'<path d="M{x:.3f} {y-9}l9 9 -9 9 -9 -9Z" fill="{RUST}"/>')
        else:
            svg.append(f'<circle cx="{x:.3f}" cy="{y}" r="7.2" fill="{TEAL}"/>')

    def power(n):
        return '10' + str(n).translate(SUP) if n else '1'

    def format_en(v):
        if v >= 0.001:
            return f'{v:.4g}'
        m, n = f'{v:.3e}'.split('e')
        return m + ' × ' + power(int(n))

    def axis(left, right, ymin, ymax, exps, title):
        def x(val):
            return left + (right - left) * (log10(val) - ymin) / (ymax - ymin)
        for n in exps:
            xx = x(10**n)
            line(xx, 107, xx, 401)
            label(xx, 429, power(n), 18, 'middle', SUB)
        line(left, 401, right, 401, SUB, 1.4)
        label((left + right) / 2, 468, title, 19, 'middle', INK, 600)
        return x

    line(601, 20, 601, 466)
    label(18, 35, 'A   Residual entanglement', 24, weight=700)
    label(18, 71, 'r = 10.4, squeezed-frame amplitudes ±0.6', 18, color=SUB)
    label(625, 35, 'B   Abstract state threshold b (r ≥ 0)', 24, weight=700)
    mark(636, 64)
    label(653, 71, 'Log-negativity ≥ 0.10', 18, color=TEAL, weight=600)
    mark(925, 64, True)
    label(942, 71, 'CHSH ≥ 2.05', 18, color=RUST, weight=600)
    label(93, 102, 'Loss', 17, 'end', SUB, 600)
    label(708, 102, 'Loss', 17, 'end', SUB, 600)
    for x, w in [(5, 576), (617, 575)]:
        for j in [1, 3, 5]:
            svg.append(f'<rect x="{x}" y="{107+42*j}" width="{w}" height="42" fill="{PALE}"/>')
    x_en = axis(115, 568, -8.25, 0.2, [-8, -6, -4, -2, 0], 'Log-negativity (bits)')
    x_b = axis(733, 1171, -3.2, -0.3, [-3, -2, -1], 'Working lab half-displacement b')
    rows = {r['loss']: r for r in data['loss_sweep'] if r['r'] == 10.4}
    for j, ell in enumerate([0.0, 1e-8, 1e-6, 1e-4, 0.01, 0.05, 0.1]):
        y = 128 + 42 * j
        caption = ('0' if ell == 0 else power(round(log10(ell))) if ell < 0.001
                   else f'{ell*100:g}%')
        label(93, y + 6, caption, 18, 'end')
        v = rows[ell]['E_N']
        x = x_en(v)
        line(115, y, x - 92 if x > 430 else x, y, '#a6cfcc', 2)
        mark(x, y)
        if x > 430:
            label(x - 16, y + 6, format_en(v), 17, 'end', TEAL, 600)
        else:
            label(x + 16, y + 6, format_en(v), 17, color=TEAL, weight=600)
    for j, r in enumerate(data['feasibility_phase_map']):
        y = 128 + 42 * j
        label(708, y + 6, f'{100*r["loss"]:g}%', 18, 'end')
        x1 = x_b(r['EN']['b_upper'])
        bc = r['CHSH']['b_upper']
        if bc is not None:
            x2 = x_b(bc)
            line(x1, y, x2, y, '#9daeb7', 2)
            mark(x2, y, True)
        else:
            label(1173, y + 6, 'CHSH ≤ 2', 16, 'end', RUST, 600)
        mark(x1, y)
    return '\n'.join(svg + ['</g></svg>', ''])


if __name__ == '__main__':
    data = json.loads((BASE / 'dati_squeezed_loss.json').read_text())
    (BASE / 'loss_summary.svg').write_text(draw(data))
    print("Saved data/loss_summary.svg")
