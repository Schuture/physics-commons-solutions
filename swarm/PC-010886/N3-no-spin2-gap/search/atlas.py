#!/usr/bin/env python3
"""Build an offline map of the submitted dimension certificates."""

import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from geometry import root, constants, rows, holes, number, UNIT, ensure


def build():
    bounds, ope = constants()
    a, b, x0, x1, y0, y1 = bounds
    main = rows("certificates")
    extra = rows("ope")
    strips = list(holes((a, b, UNIT // 2, 3 * UNIT), [r[3] for r in main]))
    # Include the exact closures only for area and support calculations.
    area = sum((v - u) * (z - y) for u, v, y, z in strips)
    for x, t, y, z in strips:
        ensure(x0 <= x < t <= x1 and y0 <= y < z <= y1)
    print("Box area", number((x1 - x0) * (y1 - y0), UNIT**2))
    print("Area outside dimension certificates in initial domain", number(area, UNIT**2))
    # Entries are [type, order, threshold, box, light-data goals].
    short = []
    for kind, n, h, box, coeffs, *aux in main:
        need = {}
        if kind in ("c", "v"):
            need.update(rl=aux[0], rh=aux[1])
            if kind == "v":
                need.update(xl=aux[3], xh=aux[4])
        short.append([kind, n, h, box, need])
    p = [[kind, n, h, box, bound] for kind, n, h, box, coeffs, bound, multiplier in extra]
    data = dict(bounds=bounds, main=short, ope=p, goals=ope)
    template = Path(__file__).with_suffix(".html.in").read_text(encoding="utf-8")
    text = template.replace("@@DATA@@", json.dumps(data, separators=(",", ":")))
    text = text.replace("@@AREA@@", number(area, UNIT**2))
    ensure("@@" not in text)
    (root / "atlas.html").write_text(text, encoding="utf-8")
    print("atlas.html generated", len(text.encode()), "bytes")
    print("Dimension and OPE records", len(main), len(p))


if __name__ == "__main__":
    build()
