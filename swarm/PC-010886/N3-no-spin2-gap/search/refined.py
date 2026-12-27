"""Numerical separation. Move a grid row to the fitted stationary point.

All reported successes still require the exact all-dimension check.
The fitted quadratic is not an interval bound.
"""

import os
import sys
import json
from pathlib import Path
from types import MethodType
import numpy as np
import balance


def vertices(d):
    i = np.flatnonzero((d[1:-1] < 1.0e-5) & (d[1:-1] <= d[2:]) & (d[1:-1] <= d[:-2])) + 1
    lo = d[i - 1] - d[i]
    hi = d[i + 1] - d[i]
    keep = lo + hi > 1.0e-18
    i = i[keep]
    lo = lo[keep]
    hi = hi[keep]
    t = (lo - hi) / (2 * (lo + hi))
    loss = (lo - hi) * t / 4
    return i, t, loss


def experiment():
    a = np.arange(23, dtype=float)
    for x in (4.001, 5.9, 7.4, 9.0, 16.44):
        d = (a - x) ** 2 * 1.0e-7 - 4.0e-13
        i, t, e = vertices(d)
        assert len(i) == 1 and abs(float((i + t)[0]) - x) < 1.0e-12
        assert abs(float((d[i] - e)[0]) + 4.0e-13) < 1.0e-20
    print("parabolic center and loss test OK")


def adjusted(sector, ids):
    interp = sector._centers
    rows = sector._coarse(ids)
    if not interp:
        return rows
    for k, line, off, z in interp:
        index, source, target = np.intersect1d(ids, off, return_indices=True)
        if not len(index):
            continue
        T = line.at(z[target])
        for result, data in zip(rows, sector.rows):
            result[source] = T @ data[sector.cslices[k]]
    return rows


def relocate(sector, y):
    sector._centers = []
    for k, (sl, line) in enumerate(zip(sector.dslices, sector.lines)):
        d = y[sl]
        i, t, loss = vertices(d)
        if not len(i):
            continue
        use = loss > np.maximum(1.0e-17, 1.0e-5 * np.abs(d[i]))
        i = i[use]
        if not len(i):
            continue
        d[i] -= loss[use]
        step2 = line.x[-1] / (len(d) - 1) ** 2
        z = (i + t[use]) ** 2 * step2
        sector._centers.append((k, line, sl.start + i, z))


def install(ob):
    for sector in ob.E + ob.O:
        sector._centers = []
        sector._coarse = sector.sub
        sector.sub = MethodType(adjusted, sector)
    grid = ob.eval

    def new_eval(y):
        e, o = grid(y)
        for sectors, val in ((ob.E, e), (ob.O, o)):
            for sec, z in zip(sectors, val):
                relocate(sec, z)
        return e, o

    ob.eval = new_eval


def adaptive(ob, *args, **kwargs):
    install(ob)
    return original(ob, *args, **kwargs)


original = balance.prune


def enable():
    os.environ["N3_GEOMETRY"] = "1"
    balance.prune = adaptive


if __name__ == "__main__":
    experiment()
    if len(sys.argv) > 1:
        enable()
        folder, n, mode, support, step, workers, cut, *bb = sys.argv[1:]
        cfg = dict(
            zone="tip",
            degree=10,
            mode=mode,
            support=tuple(round(float(x) * 10**6) for x in support.split(",")),
            step=float(step),
            thin=1,
            budget=0.0,
            sparse=True,
            cycles=21,
            verbose=True,
        )
        warm = balance.find

        def save_nominal(*a, **kw):
            result = warm(*a, **kw)
            if result[1] and result[0] != "OK":
                with open(Path(folder) / "nominal.jsonl", "a") as f:
                    print(json.dumps(result[1]), file=f)
            return result

        balance.find = save_nominal
        boxes = [balance.ints(*map(float, v.split(","))) for v in bb]
        balance.run(folder, int(workers), int(n), boxes, float(cut), radius=0.0, **cfg)
