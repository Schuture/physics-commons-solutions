#!/usr/bin/env python3
"""Fit GD jamming threshold c_J^GD and critical exponents from gd_prod fss output."""
import re, sys
import numpy as np

log = sys.argv[1]
rows = []
for line in open(log):
    if line.startswith("FSS ") and "r=1" in line and "N= 32000" in line:
        m = re.search(r"c=([\d.]+).*E/\(Nth\^2\)=([\de.+-]+)\+/-([\de.+-]+)\s+Na/N=([\d.]+)\+/-([\d.]+).*dz=([\d.]+)\+/-([\d.]+)\s+mf/th=([\d.]+)\+/-([\d.]+)", line)
        if m:
            rows.append([float(x) for x in m.groups()])
rows = np.array(rows)
# Filter strictly above c_J (c >= 1.75)
sub = rows[rows[:, 0] >= 1.75]
c, E, eE, Na, eNa, dz, edz, mf, emf = [sub[:, i] for i in range(9)]

def fit_power(y, ey, c_arr, cj_grid):
    best = (1e99, 0, 0, 0)
    for cj in cj_grid:
        dc = c_arr - cj
        if np.any(dc <= 0):
            continue
        x = np.log(dc)
        ly = np.log(y)
        w = (y / ey) ** 2
        sw = np.sum(w); sx = np.sum(w * x); sy = np.sum(w * ly)
        sxx = np.sum(w * x * x); sxy = np.sum(w * x * ly)
        det = sw * sxx - sx * sx
        b = (sw * sxy - sx * sy) / det
        a = (sy - b * sx) / sw
        chi2 = float(np.sum(w * (ly - (a + b * x)) ** 2))
        if chi2 < best[0]:
            best = (chi2, cj, b, np.exp(a))
    return best

grid = np.linspace(1.50, 1.72, 221)
for name, y, ey in [("dz", dz, edz), ("Na/N", Na, eNa), ("mf/th", mf, emf), ("E/(Nth^2)", E, eE)]:
    chi2, cj, b, A = fit_power(y, ey, c, grid)
    print(f"{name:10s} (c>=1.75, dof={len(c)-3}): c_J={cj:.4f}, exp={b:.4f}, A={A:.4e}, chi2={chi2:.2f}")
    # Also fixed c_J = 1.60, 1.62, 1.65
    for cjf in [1.58, 1.62, 1.66]:
        chi2f, _, bf, Af = fit_power(y, ey, c, [cjf])
        print(f"   fixed c_J={cjf:.2f}: exp={bf:.4f}, A={Af:.4e}, chi2={chi2f:.2f}")
print("\nRaw N=32000 Model R rows:")
for r in rows:
    print(f"  c={r[0]:.2f}: E={r[1]:.4e}+/-{r[2]:.1e}, Na/N={r[3]:.5f}+/-{r[4]:.5f}, dz={r[5]:.5f}+/-{r[6]:.5f}, mf/th={r[7]:.5f}+/-{r[8]:.5f}")
