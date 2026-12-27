"""Finite path screen and descriptive rank statistics for PC-011566.

No spectral estimate or observed count is used to set the path criteria.
The broad 3 and 10 thresholds reproduce old path labels only.
"""
from __future__ import annotations

import csv
import io
import math

import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.linalg import eigh_tridiagonal
from scipy.stats import chi2


def read_paths(label, text):
    """Keep the original CSV row number as a key even for rejected paths."""
    rows = []
    for row_id, raw in enumerate(csv.DictReader(io.StringIO(text))):
        ints = ("cfg", "rep", "m1", "m2", "n_min", "is_rev", "ok")
        data = {key: int(x) if key in ints else float(x) for key, x in raw.items()}
        data.update(label=label, path=row_id)
        data["accepted"] = data["ok"] == 1 and data["fperp_max"] < 0.05 and data["Vb"] < 50
        if data["accepted"]:
            if not 0 <= data["dE"] < data["Vb"]:
                raise ValueError("Check the reported barrier and asymmetry")
            data["action"] = data["s_max"]*math.sqrt(2*data["Vb"])
        rows.append(data)
    return rows


def solve_path(row, lam, size, detilt=False, pad=0.30):
    """Hermite interpolation and the two lowest finite-difference levels.

    Detilting equalizes the classical endpoint energies. The remaining
    profile need not be symmetric and its gap is only a cutoff proxy.
    """
    s, V, dV = [np.array([row[f"{key}{i}"] for i in range(13)]) for key in ("s", "V", "dV")]
    if s[0] != 0 or np.any(np.diff(s) <= 1e-8) or s[-1] <= 1e-6:
        raise ValueError("Ill-defined path")
    L = s[-1]
    if detilt:
        slope = (V[-1] - V[0])/L
        V = V - V[0] - slope*s
        dV -= slope
    dV[0] = dV[-1] = 0
    spline = CubicHermiteSpline(s, V, dV)
    grid = np.linspace(-pad*L, (1+pad)*L, size)
    h = grid[1] - grid[0]
    inside = (grid >= 0) & (grid <= L)
    v = np.empty_like(grid)
    v[inside] = spline(grid[inside])
    for side, mask in ((0, grid < 0), (-1, grid > L)):
        u = grid[mask] - s[side]
        k = float(spline(s[side], 2))
        v[mask] = V[side] + 0.5*max(1., k)*u**2
    v -= np.min(v)
    t = lam**2 / h**2
    energies, vec = eigh_tridiagonal(v + t, np.full(size-1, -0.5*t),
                                     select="i", select_range=(0, 2))
    peak = np.flatnonzero(inside)[int(np.argmax(v[inside]))]
    pleft = np.sum(vec[:peak, :2]**2, axis=0)
    weight = min(float(pleft.sum()), float((1-pleft).sum()))
    return float(energies[1] - energies[0]), weight


def passes(gap, weight, asymmetry, edge):
    return gap < edge and weight > 0.05 and asymmetry <= edge


def levels(row, s):
    """One record per accepted path and Lambda, retaining convergence checks."""
    lam, eth = s["Lambda"], s["E_thr"]
    rec = dict(label=row["label"], path=row["path"], cfg=row["cfg"], Lambda=lam,
               dE=row["dE"], Vb=row["Vb"], s_max=row["s_max"], delta=row["delta"],
               pr_hop=row["pr_hop"], n_min=row["n_min"], is_rev=row["is_rev"],
               action_over_lambda=row["action"]/lam)
    for m in (250, 500, 1000):
        gap, weight = solve_path(row, lam, m)
        rec[f"gap{m}"], rec[f"weight{m}"] = gap, weight
    rec["gap_detilt500"] = solve_path(row, lam, 500, detilt=True)[0]
    for k in (3, 10):
        rec[f"screen{k}"] = passes(rec["gap250"], rec["weight250"], row["dE"], k*eth)
    rec["raw3"] = rec["gap250"] < 3*eth
    rec["raw10"] = rec["gap250"] < 10*eth
    return rec


def boundary_audit(accepted, sweep):
    """Check numerical sensitivity wherever asymmetry alone permits E < W.

    Membership here is only a necessary domain check. No predicted density
    is evaluated at these gaps. Grid spacing is nearly fixed in the last
    three calculations while the quadratic continuation grows.
    """
    rows = []
    for s in sweep.values():
        for raw in accepted:
            if raw["dE"] >= s["W"]:
                continue
            for m, pad in ((250, 0.3), (500, 0.3), (1000, 0.3),
                           (1750, 0.9), (2125, 1.2)):
                gap, weight = solve_path(raw, s["Lambda"], m, pad=pad)
                rows.append(dict(label=raw["label"], cfg=raw["cfg"], path=raw["path"],
                                 Lambda=s["Lambda"], W=s["W"], dE=raw["dE"],
                                 grid=m, pad=pad, gap=gap, weight=weight,
                                 both_below_W=gap < s["W"]))
    return rows


def count_bin(recs, lo, hi, delta_min, size=500):
    """Use the same energy interval and Delta_min as in the integral."""
    gap_only, screened, timed = 0, 0, 0
    for r in recs:
        if lo <= r[f"gap{size}"] < hi:
            gap_only += 1
            if r[f"weight{size}"] > 0.05 and r["dE"] <= hi:
                screened += 1
                timed += int(r["gap_detilt500"] >= delta_min)
    return dict(gap_only=gap_only, screened=screened, after_cutoff=timed)


def count_interval(n):
    """Central Garwood bounds, descriptive Poisson counting scale only."""
    return [float(chi2.ppf(0.025, 2*n)/2) if n else 0.0, float(chi2.ppf(0.975, 2*n+2)/2)]


def match_counts(spec, s, b, recs):
    lo, hi = b["E_lo"], b["E_hi"]
    counts = count_bin(recs, lo, hi, s["Delta_min"])
    volume = spec["n_cfg"]*spec["N"]/spec["rho"]
    exposure = volume*(hi-lo)
    n = counts["after_cutoff"]
    return dict(**counts, n0_direct=n/exposure,
                asymmetry_only=sum(r["dE"] <= hi for r in recs),
                min_asymmetry=min((r["dE"] for r in recs), default=None),
                min_gap=min((r["gap500"] for r in recs), default=None),
                one_count_density=1/exposure, count_95=count_interval(n),
                density_95=[x/exposure for x in count_interval(n)])


def broad_counts(recs):
    return {key: sum(r[key] for r in recs) for key in ("raw3", "screen3", "raw10", "screen10")}


def convergence(recs):
    out = {}
    for a, b in [(250, 500), (500, 1000)]:
        gaps = np.array([abs(r[f"gap{a}"]/r[f"gap{b}"]-1) for r in recs])
        row = dict(median=float(np.median(gaps)), max=float(gaps.max()))
        for k in (3, 10):
            def label(r, size):
                return passes(r[f"gap{size}"], r[f"weight{size}"], r["dE"],
                              k*2*math.pi*r["Lambda"]**2)
            row[f"changes{k}"] = sum(label(r, a) != label(r, b) for r in recs)
        out[f"{a}_vs_{b}"] = row
    return out


# Larger score means more likely to pass. Minus log(x) and minus x have
# identical ranks for strictly positive x, so we use the latter throughout.
SCORES = {
    "action": lambda r: -r["action_over_lambda"],
    "barrier": lambda r: -r["Vb"],
    "asymmetry": lambda r: -r["dE"],
    "separation": lambda r: -r["delta"],
    "length": lambda r: -r["s_max"],
    "participation": lambda r: -r["pr_hop"],
}


def rank_summary(rows, key, within=False):
    pos = [r for r in rows if r[key]]
    neg = [r for r in rows if not r[key]]
    pairs = [(p, q) for p in pos for q in neg if not within or p["label"] == q["label"]]
    auc = {}
    for feature, fn in SCORES.items():
        wins = sum((fn(p) > fn(q)) + 0.5*(fn(p) == fn(q)) for p, q in pairs)
        auc[feature] = wins/len(pairs) if pairs else None
    return dict(positive=len(pos), negative=len(neg), pairs=len(pairs), auc=auc)


def microscopic(rows):
    """Candidate-level diagnostics, with no density prediction or ratios."""
    if len({r["Lambda"] for r in rows}) != 1:
        raise ValueError("Compare path labels at a single Lambda")
    lam = rows[0]["Lambda"]
    out = dict(Lambda=lam, n_paths=len(rows), raw3=rank_summary(rows, "raw3"))
    for k in (3, 10):
        key = f"screen{k}"
        edge = k*2*math.pi*lam**2
        eligible = [r for r in rows if r["dE"] <= edge]
        removed_cut = [dict(r, alt=r["gap250"] < edge and r["weight250"] > 0.05) for r in rows]
        out[key] = dict(
            pooled=rank_summary(rows, key),
            within_ensemble=rank_summary(rows, key, within=True),
            after_asymmetry_cut=rank_summary(eligible, key),
            omit_asymmetry_cut=rank_summary(removed_cut, "alt"),
            one_barrier=rank_summary([r for r in rows if r["n_min"] == 0], key),
            configurations_with_hit=len({(r["label"], r["cfg"]) for r in rows if r[key]}),
        )
    return out
