#!/usr/bin/env python3
"""Independent numerical checks for the PC-011566 pilot.

No production modules are imported. Check the deposited vectors against the
raw configurations, recompute the path levels using explicit Hermite basis
functions, then audit the domain, bins, screens and rank calculations.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import math
import os
from pathlib import Path
import statistics
import struct
import zipfile

# Set before importing numerical libraries so a replay uses one CPU thread.
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                  MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1")

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.stats import chi2, rankdata

LOW, HIGH = math.sqrt(8/3), math.sqrt(3)
LAMBDAS = (0.0156, 0.025, 0.040, 0.060)


def require(test, message):
    if not test:
        raise AssertionError(message)


def close(a, b, desc, tol=1e-8, atol=1e-10):
    if not math.isclose(float(a), float(b), rel_tol=tol, abs_tol=atol):
        raise AssertionError(f"{desc} differs: {a} vs {b}")


def table(file):
    with file.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def fields(source, name, cfg, model):
    """Rebuild contacts and derivatives in squared-distance coordinates."""
    raw = source.read(f"{name}/cfg_{cfg:03d}.bin")
    d, n, nb, length, energy, _, _, _, _ = struct.unpack_from("<iiidddddd", raw)
    require((d, n) == (3, 500), name)
    close(n/length**3, 0.58, name)
    r = np.frombuffer(raw, "<f8", count=n*d, offset=60).reshape(n, d)
    diam = np.frombuffer(raw, "<f8", count=n, offset=60+n*d*8)
    i, j = np.triu_indices(n, k=1)
    sigma = (diam[i]+diam[j])*0.5*(1 - 0.2*np.abs(diam[i]-diam[j]))
    dr = r[j]-r[i]
    dr -= length*np.rint(dr/length)
    q = (dr**2).sum(axis=1)/sigma**2
    qc = (1.75 if model == 2 else 1.25)**2
    inside = q < qc
    require(np.count_nonzero(inside) == nb, f"{name}/{cfg} contact count")
    pairs = np.frombuffer(raw, "<i4", count=nb*2, offset=60+8*n*(d+1)).reshape(2, nb)
    require(np.array_equal(np.sort(pairs[0]*n+pairs[1]), (i*n+j)[inside]), "contact list")
    i, j, dr, q, sigma = (a[inside] for a in (i, j, dr, q, sigma))
    # g(q) = sum c q^p plus a degree-two cutoff polynomial in q.
    terms = ({-6: 1}, {-3: 1}, {-6: 4, -3: -4})[model]

    def deriv(x, k):
        return sum(c*math.prod(range(p-k+1, p+1))*x**(p-k) for p, c in terms.items())

    g1 = deriv(q, 1) - deriv(qc, 1) - (q-qc)*deriv(qc, 2)
    g2 = deriv(q, 2) - deriv(qc, 2)
    g3, g4 = deriv(q, 3), deriv(q, 4)
    close(float(np.sum(deriv(q, 0)-deriv(qc, 0)-(q-qc)*deriv(qc, 1)
                       - 0.5*(q-qc)**2*deriv(qc, 2))), energy, "reference energy")

    def coeffs(vec, stationarity=False):
        v = vec.reshape(n, 3)
        close(np.linalg.norm(v), 1, "unit direction")
        require(np.linalg.norm(v.mean(axis=0)) < 1e-9, "translation component")
        dz = v[j] - v[i]
        a = 2*np.sum(dz*dr, axis=1)/sigma**2
        b = (dz**2).sum(axis=1)/sigma**2
        # Expand g(q + a s + b s^2) through fourth order.
        w = math.sqrt(np.sum(g2*a**2 + 2*g1*b))
        signed_k = float(np.sum(g3*a**3 + 6*g2*a*b))
        c = float(np.sum(g4*a**4 + 12*g3*a**2*b + 12*g2*b**2))
        if not stationarity:
            return w, abs(signed_k), c
        # Differentiate the quadratic and cubic coefficients with respect
        # to each relative displacement, then sum the incident pair terms.
        grad2 = 4*((g2*a)[:, None]*dr + g1[:, None]*dz)/sigma[:, None]**2
        grad3 = ((6*g3*a**2+12*g2*b)[:, None]*dr
                 + (12*g2*a)[:, None]*dz)/sigma[:, None]**2
        pair = 3*grad2/w**2 - 2*grad3/signed_k
        grad = np.zeros_like(v)
        np.add.at(grad, j, pair)
        np.add.at(grad, i, -pair)
        return w, abs(signed_k), c, np.max(np.abs(grad))

    def fd(vec):
        """Re-evaluate the five-point audit using powers of r^2/sigma^2.

        Work directly with the displaced contact vectors. As in the posted
        approximation, discard contacts that exit and ignore entering pairs.
        """
        v = vec.reshape(n, 3)
        dv = v[j] - v[i]
        step = 0.01

        def potential(t):
            q1 = ((dr + t*dv)**2).sum(axis=1)/sigma**2
            q1 = q1[q1 < qc]
            return np.sum(deriv(q1, 0)-deriv(qc, 0)-(q1-qc)*deriv(qc, 1)
                          - 0.5*(q1-qc)**2*deriv(qc, 2))

        p = np.array([potential(k*step) for k in range(-2, 3)])
        return abs(np.diff(p, 3).mean())/step**3, np.diff(p, 4)[0]/step**4

    return energy/n, coeffs, fd


def check_modes(source, ens, ref, rows, vec, replay, cfgs):
    name = ens["label"]
    checks = [fields(source, name, c, ens["model"]) for c in range(ens["n_cfg"])]
    close(statistics.mean(e[0] for e in checks), ens["e_IS"], "mean energy")
    require(len(cfgs) == len(checks), "configurations")
    for c, cfg in enumerate(cfgs):
        require(cfg["cfg"] == c and sum(int(r["cfg"]) == c for r in rows) == cfg["n_loc"],
                "seed counts per configuration")
        close(cfg["e_IS"], checks[c][0], "configuration energy")
        close(cfg["w_T1"], math.tau*cfg["cs"]/cfg["L"], "transverse scale")
        cs, cl = cfg["cs"], math.sqrt(cfg["M_over_rho"])
        close(cfg["w_D"]**3, 18*math.pi**2*cfg["rho"]/(2/cs**3+1/cl**3), "Debye frequency")
    close(ens["w_D"], statistics.mean(c["w_D"] for c in cfgs), "ensemble Debye frequency")
    hi = min(0.2*ens["w_D"], max(1.15*statistics.mean(c["w_T1"] for c in cfgs), 2.2))
    close(hi, ens["w_fit_hi"], "harmonic cutoff")
    seeds = sorted((int(r["cfg"]), int(r["seed"])) for r in rows)
    require(seeds == [(int(r["cfg"]), int(r["seed"])) for r in rows]
            and len(seeds) == len(set(seeds)), "mode order or duplicate harmonic seed")
    kept = []
    for i, r in enumerate(rows):
        cfg, seed = seeds[i]
        require(0 < float(r["omega_h"]) < 0.35*cfgs[cfg]["w_D"] and 0 < float(r["pr_h"]) < 0.12,
                "harmonic selection")
        require((float(r["omega_h"]) < cfgs[cfg]["w_T1"]) == (r["below_T1"] == "True"),
                "first transverse wave restriction")
        w, k, c, grad = checks[cfg][1](vec[i], stationarity=True)
        close(grad, r["grad_inf"], "gradient at normalized direction", atol=2e-9)
        for val, key in zip((w, k, c, k/(w*math.sqrt(c)), w/ens["w_D"]),
                            ("omega", "kappa", "chi", "x", "u")):
            close(val, r[key], f"{name}/{cfg}/{seed} {key}")
        require(r["success"] == "True", "optimization")
        old_w = checks[cfg][1](replay[i])[0]
        close(old_w, r["old_omega"], "old curvature")
        for z, freq, prefix in ((vec[i], w, ""), (replay[i], old_w, "old_")):
            kfd, cfd = checks[cfg][2](z)
            xfd = kfd/(freq*math.sqrt(cfd))
            xfile = float(r["old_x" if prefix else "x_fd"])
            # Fourth differences amplify rounding in total energies by h^-4.
            close(cfd, r["old_chi" if prefix else "chi_fd"], "FD quartic", atol=0.005)
            close(xfd, xfile, "FD ratio", tol=2e-4)
            require((LOW <= xfd <= HIGH) == (LOW <= xfile <= HIGH), "FD membership")
        group = [j for j in kept if seeds[j][0] == cfg and abs(vec[j] @ vec[i]) >= 0.99]
        j = group[0] if group else i
        require(int(r["rep_seed"]) == seeds[j][1] and (i == j) == (r["keep"] == "True"),
                "representative")
        close(abs(vec[i] @ vec[j]), r["abs_dot_rep"], "absolute overlap")
        require((LOW <= float(r["x"]) <= HIGH) == (r["in_band"] == "True"), "x band")
        require((0.04 <= float(r["u"]) <= 0.16) == (r["in_I"] == "True"), "u interval")
        if i == j:
            kept.append(i)
    keys = {(int(p["cfg"]), int(p["seed1"]), int(p["seed2"])): p for p in ens["overlaps"]}
    for i, (cfg, seed) in enumerate(seeds):
        for j in range(i):
            if seeds[j][0] != cfg:
                continue
            p = keys.pop((cfg, seeds[j][1], seed))
            close(abs(vec[i] @ vec[j]), p["abs_dot"], "dot")
            close(abs(replay[i] @ replay[j]), p["abs_dot_old"], "old dot")
            require(p["same_group"] == (rows[i]["rep_seed"] == rows[j]["rep_seed"]), "group")
    require(not keys, "extra overlaps")
    for tol in (0.98, 0.99, 0.999):
        selected = []
        for i, (cfg, _) in enumerate(seeds):
            if all(seeds[j][0] != cfg or abs(vec[i] @ vec[j]) < tol for j in selected):
                selected.append(i)
        require(len(selected) == ens["distinct_at_overlap"][str(tol)], "overlap sensitivity")
    keep = [rows[i] for i in kept]
    within = [r for r in keep if 0.04 <= float(r["u"]) <= 0.16]
    require((len(rows), len(keep), len(within)) ==
            (ens["n_loc"], ens["n_unique"], ens["n_in_I"]), "mode counts")
    def count(rs, k):
        return sum(LOW <= float(r[k]) <= HIGH for r in rs)

    subset = [r for r in within if r["below_T1"] == "True"]
    require(len(subset) == ens["n_in_I_below_T1"] and
            count(subset, "x") == ens["n_band_in_I_below_T1"], "first-wave sensitivity")
    require(count(keep, "x") == ens["n_band"] and count(within, "x") == ens["n_band_in_I"],
            "band size")
    require(count(keep, "x_fd") == ens["n_band_fd"], "finite-difference band")
    require(ens["f_c_band_per_u0"] == (0.0 if within else None), "band slope")
    require(count(rows, "old_x") == ens["submitted_replay"]["corrected_band_hits"] == 0,
            "submitted x values")
    require(count(keep, "x") == 0, "revised x values")
    close(statistics.median(float(r["chi"]) for r in keep), ens["chi_c_med"], "median chi")
    old = [float(r["old_x"]) for r in rows]
    wide = sum(LOW <= x <= 1.25*HIGH for x in old)
    require(wide == int(ref["old_wide_hits"]) == ens["submitted_replay"]["old_wide_hits"],
            "old band")
    bw = max(0.3, 0.9*statistics.pstdev(old)/len(old)**0.2)
    kde = HIGH*statistics.mean(math.exp(-0.5*((x-HIGH)/bw)**2) for x in old)/(bw*math.sqrt(2*math.pi))
    close(bw, ens["submitted_replay"]["original_bandwidth"], "bandwidth")
    close(kde, ens["submitted_replay"]["original_kde"], "kernel diagnostic")
    close(kde, ref["f_c_kde"], "submitted kernel diagnostic", tol=0.002)
    med = statistics.median(float(r["old_chi"]) for r in rows)
    close(med, ens["submitted_replay"]["chi_med"], "old median")
    close(med, ref["chi_c_med"], "submitted median", tol=0.002)
    n_fit = sum(float(r["omega_h"]) <= ens["w_fit_hi"] for r in rows)
    require(n_fit == ens["cnt_fit"], "fit count")
    close(3*ens["N"]*ens["n_cfg"]*ens["A4_dof"]*ens["w_fit_hi"]**5/5, n_fit,
          "harmonic normalization")
    return len(keep), len(within)


def gap_and_weight(raw, lam, size, detilt=False, pad=0.30):
    """Explicit cubic Hermite interpolation, as a second solver for the audit."""
    s, v, slope = [np.array([float(raw[f"{k}{j}"]) for j in range(13)])
                   for k in ("s", "V", "dV")]
    L = s[-1]
    if detilt:
        tilt = (v[-1]-v[0])/L
        v = v - v[0] - tilt*s
        slope -= tilt
    slope[[0, -1]] = 0
    x = np.linspace(-pad*L, (1+pad)*L, size)
    t = np.clip(np.searchsorted(s, x)-1, 0, len(s)-2)
    h = s[t+1] - s[t]
    u = (x-s[t])/h
    a = v[t]
    b = h*slope[t]
    c = 3*(v[t+1]-v[t])-2*b-h*slope[t+1]
    d = -2*(v[t+1]-v[t])+b+h*slope[t+1]
    y = a + u*(b+u*(c+u*d))
    left, right = x < 0, x > L
    y[left] = v[0]+max(0.5, c[0]/h[0]**2)*x[left]**2
    y[right] = v[-1]+max(0.5, (c[-1]+3*d[-1])/h[-1]**2)*(x[right]-L)**2
    rate = (lam*(size-1)/((1+2*pad)*L))**2
    ev, psi = eigh_tridiagonal(y + rate, np.full(size-1, -rate/2), select="i",
                               select_range=(0, 1), lapack_driver="stebz")
    peak = np.argmax(np.where(left | right, -np.inf, y))
    mass = (psi[:peak]**2).sum()
    return ev[1]-ev[0], min(mass, 2-mass)


def check_levels(raw, rec, lam):
    for key in ("cfg", "dE", "Vb", "delta", "s_max", "pr_hop", "n_min", "is_rev"):
        close(raw[key], rec[key], key)
    close(float(raw["s_max"])*math.sqrt(2*float(raw["Vb"]))/lam, rec["action_over_lambda"],
          "action")
    for m in (250, 500, 1000):
        gap, p = gap_and_weight(raw, lam, m)
        close(gap, rec[f"gap{m}"], "1D gap", tol=2e-7, atol=5e-10)
        close(p, rec[f"weight{m}"], "side weight", tol=1e-6, atol=5e-9)
    close(gap_and_weight(raw, lam, 500, True)[0], rec["gap_detilt500"], "detilted gap",
          tol=2e-7, atol=5e-10)
    for k in (3, 10):
        edge = k*math.tau*lam**2
        gap_ok = float(rec["gap250"]) < edge
        screen = gap_ok and float(rec["dE"]) <= edge and float(rec["weight250"]) > 0.05
        require(gap_ok == (rec[f"raw{k}"] == "True"), "gap label")
        require(screen == (rec[f"screen{k}"] == "True"), "path screen")


def check_boundary(ens, original, accepted, rows):
    expected = {}
    for lam in LAMBDAS:
        w = (lam**4*ens["chi_c_med"]/96)**(1/3)
        for i in accepted:
            if float(original[i]["dE"]) < w:
                for m, pad in [(250, 0.3), (500, 0.3), (1000, 0.3), (1750, 0.9), (2125, 1.2)]:
                    expected[i, lam, m, pad] = w
    for r in rows:
        i, lam, m, pad = int(r["path"]), float(r["Lambda"]), int(r["grid"]), float(r["pad"])
        w = expected.pop((i, lam, m, pad))
        close(w, r["W"], "boundary scale")
        close(original[i]["dE"], r["dE"], "boundary asymmetry")
        gap, weight = gap_and_weight(original[i], lam, m, pad=pad)
        close(gap, r["gap"], "boundary gap", tol=2e-7, atol=5e-10)
        close(weight, r["weight"], "boundary side weight", tol=1e-6, atol=5e-9)
        require((gap < w) == (r["both_below_W"] == "True"), "boundary flag")
    require(not expected, "missing boundary cases")


def check_energy(ens, ref, win, recs):
    for lam in LAMBDAS:
        eth = math.tau*lam**2
        dmin = eth/1000
        s = ens["lambda_sweep"][f"{lam:.4f}"]
        csv_row = win[lam]
        chi = ens["chi_c_med"]
        W = (lam**4*chi/96)**(1/3)
        old_W = (lam**4*ens["submitted_replay"]["chi_med"]/96)**(1/3)
        for key, x in [("E_thr", eth), ("W", W), ("Delta_min", dmin), ("W_over_E_thr", W/eth),
                       ("submitted_W_over_E_thr", old_W/eth)]:
            close(x, s[key], key)
            close(x, csv_row[key], key)
        for k in (1, 3, 10):
            require((k*eth < W) == s[f"below_W_{k}"] == (csv_row[f"below_W_{k}"] == "True"),
                    "domain flag")
        subset = [r for r in recs if float(r["Lambda"]) == lam]
        minimum = min(max(float(r["gap500"]), float(r["dE"])) for r in subset)
        close(minimum/W, s["min_required_over_W"], "necessary energy")
        inside = sum(float(r["dE"]) < W and float(r["gap500"]) < W for r in subset)
        require(inside == s["both_below_W"] == int(csv_row["both_below_W"]), "inside W")
        for field, orig in [("raw3", "raw_h"), ("screen3", "bi_h"), ("screen10", "bi_k10"),
                            ("raw10", None)]:
            n = sum(r[field] == "True" for r in subset)
            require(n == s["path_labels"][field] == int(csv_row[field]), "label count")
            if orig:
                require(n == int(ref[f"{orig}_{lam:.4f}"]), f"posted count {field}")
        if lam != LAMBDAS[0]:
            require("matched_bin" not in s, "unexpected bin")
            continue
        b = s["matched_bin"]
        lo, hi = eth/2, eth
        require(dmin < lo < hi < W, "bin domain")
        close(b["E_lo"], lo, "low edge")
        close(b["E_hi"], hi, "high edge")
        require(ens["n_band_in_I"] == 0, "band numerator")
        for key, E in [("at_lo", lo), ("at_hi", hi)]:
            term = b[key]
            log = math.log(W/E)
            w0 = (lam*chi*log/2)**(1/3)
            close(term["log_WE"], log, "logarithm")
            close(term["omega_0"], w0, "characteristic frequency")
            close(term["u0"], w0/ens["w_D"], "reduced frequency")
            require(0.04 <= term["u0"] <= 0.16 and w0 <= ens["w_fit_hi"], "spectral support")
            close(term["C0"], 0.58*math.log(2*E/dmin)/(6*lam*log**2), "volume prefactor")
            close(term["D_L"], ens["A4_dof"]*w0**4, "DOS")
            expected = 0.0 if ens["n_in_I"] else None
            require(expected == term["f_c_band"] == term["n0_band"] == b["n0_band"], "band bin")
        gap = [r for r in subset if lo <= float(r["gap500"]) < hi]
        close(b["min_gap"], min(float(r["gap500"]) for r in subset), "lowest gap")
        close(b["min_asymmetry"], min(float(r["dE"]) for r in subset), "least asymmetry")
        require(b["asymmetry_only"] == sum(float(r["dE"]) <= hi for r in subset),
                "asymmetry-only count")
        eligible = [r for r in gap if float(r["dE"]) <= hi and float(r["weight500"]) > 0.05]
        count = sum(float(r["gap_detilt500"]) >= dmin for r in eligible)
        require((len(gap), len(eligible), count) ==
                (b["gap_only"], b["screened"], b["after_cutoff"]), "matched count")
        scale = 0.58 / ((hi-lo)*ens["N"]*ens["n_cfg"])
        close(b["n0_direct"], count*scale, "observed density")
        close(b["one_count_density"], scale, "density per count")
        if count == 0:
            close(b["density_95"][1], -math.log(0.025)*scale, "count-only upper scale")


def check_historical_intervals(ens):
    """Only reproduce whether the two quoted counting intervals included 1.

    These obsolete comparisons have no role in the revised prediction.
    Compare the old implied count to the Garwood upper count, without
    forming a density ratio or evaluating a logarithm outside its domain.
    """
    if ens["label"] not in ("ipl12_Tp0.70", "ipl12_Tp0.35"):
        return
    lam = 0.060
    eth = math.tau*lam**2
    c = ens["submitted_replay"]["chi_med"]
    f = ens["submitted_replay"]["original_kde"]
    log_we = math.log((lam**4*c/96)**(1/3)/eth)
    require(log_we > 0, "old reference point")
    # Historical error: E_thr in the first log, 3 E_thr in the second and
    # 10 E_thr in the count normalization.
    mu = (10*eth*ens["N"]*ens["n_cfg"] * math.log(6000)/(6*lam)
          * ens["A4_dof"] * (lam*c/2)**(4/3) * log_we**(-2/3) * f)
    observed = ens["lambda_sweep"]["0.0600"]["path_labels"]["screen10"]
    upper = chi2.ppf(0.975, 2*observed+2)/2
    require(upper < mu, "historical interval did not exclude 1")
    print(f"  Withdrawn comparison only: {observed} hits, upper count {upper:.3f}, "
          f"old implied count {mu:.3f}")


def check_ranks(rows, summary):
    micro = summary["micro"]
    feats = dict(action="action_over_lambda", barrier="Vb", asymmetry="dE",
                 separation="delta", length="s_max", participation="pr_hop")

    def check_group(data, label, target, group=False):
        positives = sum(label(r) for r in data)
        require(positives == target["positive"] and len(data)-positives == target["negative"],
                "rank sample")
        groups = {r["label"] for r in data} if group else {None}
        for key, col in feats.items():
            numerator, denom = 0.0, 0
            for g in groups:
                sub = [r for r in data if not g or r["label"] == g]
                indicator = np.array([label(r) for r in sub], dtype=bool)
                ranks = rankdata([-float(r[col]) for r in sub])
                n = int(indicator.sum())
                numerator += float(ranks[indicator].sum()) - n*(n+1)/2
                denom += n*(len(sub)-n)
            require(denom == target["pairs"], "pair count")
            if denom:
                close(numerator/denom, target["auc"][key], f"AUC {key}")
            else:
                require(target["auc"][key] is None, "undefined ranking")

    sample = [r for r in rows if float(r["Lambda"]) == micro["Lambda"]]
    check_group(sample, lambda r: r["raw3"] == "True", micro["raw3"])
    for k in (3, 10):
        key = f"screen{k}"
        edge = k*math.tau*micro["Lambda"]**2
        def label(r):
            return r[key] == "True"
        check_group(sample, label, micro[key]["pooled"])
        check_group(sample, label, micro[key]["within_ensemble"], group=True)
        check_group([r for r in sample if float(r["dE"]) <= edge], label,
                    micro[key]["after_asymmetry_cut"])
        check_group([r for r in sample if int(r["n_min"]) == 0], label,
                    micro[key]["one_barrier"])
        check_group(sample, lambda r: float(r["gap250"]) < edge and float(r["weight250"]) > 0.05,
                    micro[key]["omit_asymmetry_cut"])


def check_summary(summary, modes, paths, windows):
    """Recount the bins and energy-domain table across all ensembles."""
    require(summary["n_old_success"] == sum(r["old_success"] == "True" for r in modes)
            and summary["n_new_success"] == len(modes), "optimizer flags")
    close(summary["max_grad_inf"], max(float(r["grad_inf"]) for r in modes), "gradient summary")
    require(summary["n_below_T1"] == sum(r["below_T1"] == "True" for r in modes), "seed restriction")
    for key in ("n_band", "n_band_in_I", "n_band_fd"):
        require(summary[key] == 0, key)
    require(summary["both_below_W"] == sum(int(w["both_below_W"]) for w in windows), "inside W")
    for lam in LAMBDAS:
        for tag in ("submitted_W_over_E_thr", "W_over_E_thr"):
            stats = summary["energy"][tag][f"{lam:.4f}"]
            vals = [float(r[tag]) for r in windows if float(r["Lambda"]) == lam]
            require(stats["span"] == [min(vals), max(vals)], "range of W")
            for k in (1, 3, 10):
                require(stats["valid_edges"][str(k)] == sum(x > k for x in vals), "valid edges")
    b = summary["match"]
    eth = math.tau*LAMBDAS[0]**2
    close(b["Lambda"], LAMBDAS[0], "common Lambda")
    close(b["E_lo"], eth/2, "common lower edge")
    close(b["E_hi"], eth, "common upper edge")
    sample = [r for r in paths if float(r["Lambda"]) == b["Lambda"]]
    for size in (250, 500, 1000):
        gaps = [r for r in sample if eth/2 <= float(r[f"gap{size}"]) < eth]
        screen = [r for r in gaps if float(r["dE"]) <= eth and float(r[f"weight{size}"]) > 0.05]
        if size == 500:
            require(b["gap_only"] == len(gaps) and b["screened"] == len(screen) and
                    b["after_cutoff"] == sum(float(r["gap_detilt500"]) >= eth/1000 for r in screen),
                    "matched totals")
        print(f"  Common bin, {size} points: {len(gaps)} gaps, {len(screen)} pass side and asymmetry cuts")
    for a, b in [(250, 500), (500, 1000)]:
        diags = summary["grid"][f"{a}_vs_{b}"]
        changes = [abs(float(r[f"gap{a}"])-float(r[f"gap{b}"]))/float(r[f"gap{b}"]) for r in paths]
        close(statistics.median(changes), diags["median"], "median grid change")
        close(max(changes), diags["max"], "max grid change")
        for k in (3, 10):
            def screen_at(r, m):
                upper = k*math.tau*float(r["Lambda"])**2
                return (float(r[f"gap{m}"]) < upper and float(r[f"weight{m}"]) > 0.05
                        and float(r["dE"]) <= upper)
            require(sum(screen_at(r, a) != screen_at(r, b) for r in paths) == diags[f"changes{k}"],
                    "screen changes with grid size")


def check_steps(data, modes):
    """Check the keys, classification and summary of the step-size audit."""
    def key(r):
        return r["label"], r["cfg"], r["seed"]

    kept = {key(r): r for r in modes if r["keep"] == "True"}
    steps = table(data/"steps.csv")
    require(len(steps) == 4*len(kept), "step audit size")
    for h in (0.01, 0.005, 0.0025, 0.00125):
        sub = [r for r in steps if float(r["h"]) == h]
        require(len(sub) == len(kept) and {key(r) for r in sub} == set(kept),
                "one audit per retained direction")
        differences = []
        for r in sub:
            m = kept[key(r)]
            x = abs(float(r["kappa"]))/(float(m["omega"])*math.sqrt(float(r["chi"])))
            close(x, r["x"], "step x")
            require(r["in_band"] == "False" and (x < LOW or x > HIGH), "step band")
            differences.append(abs(x - float(m["x"])))
            if h == 0.01 and int(r["entries"]) == 0:
                close(x, m["x_fd"], "no new pairs", tol=2e-4)
        crossing = sum(int(r["exits"])+int(r["entries"]) > 0 for r in sub)
        print(f"  h={h:g}: {crossing} directions with crossings, "
              f"median absolute change {statistics.median(differences):.3g}, band 0/{len(sub)}")


def verify(root):
    data = root / "data"
    modes = table(data/"modes.csv")
    paths = table(data/"splittings.csv")
    boundary = table(data/"boundary.csv")
    window_rows = table(data/"windows.csv")
    posted = table(data/"posted_reference.csv")
    require(len({r["label"] for r in posted}) == len(posted) == 7, "seven ensembles")
    summary = json.loads((data/"summary_v2.json").read_text())
    totals = np.zeros(7, dtype=int)
    with np.load(data/"directions.npz", allow_pickle=False) as zz:
        refined, replay = zz["refined"], zz["replay"]
    require(refined.shape == replay.shape == (len(modes), 1500), "directions")
    with zipfile.ZipFile(data/"raw.zip") as source:
        for ref in posted:
            name = ref["label"]
            e = json.loads((data/f"ens_v2_{name}.json").read_text())
            for key in ("n_cfg", "n_loc", "cnt_fit", "w_D", "e_IS",
                        "n_dw_raw", "n_dw_ok", "n_dw_multi"):
                close(e[key], ref[key], f"{name} {key}")
            idx = [i for i, row in enumerate(modes) if row["label"] == name]
            selected = [modes[i] for i in idx]
            cfgs = json.loads((data/f"ens_{name}.json").read_text())["configurations"]
            n, m = check_modes(source, e, ref, selected, refined[idx], replay[idx], cfgs)
            original = list(csv.DictReader(io.StringIO(
                source.read(f"{name}/double_wells.csv").decode("ascii"))))
            accepted = {i for i, x in enumerate(original) if int(x["ok"]) and
                        float(x["fperp_max"]) < 0.05 and float(x["Vb"]) < 50}
            dips = sum(int(original[i]["n_min"]) > 0 for i in accepted)
            require((len(original), len(accepted), dips) ==
                    (e["n_dw_raw"], e["n_dw_ok"], e["n_dw_multi"]), "path filter")
            recs = [r for r in paths if r["label"] == name]
            require(len(recs) == len(accepted)*4 and
                    {(int(r["path"]), float(r["Lambda"])) for r in recs} ==
                    {(i, lam) for i in accepted for lam in LAMBDAS}, "path keys")
            for r in recs:
                check_levels(original[int(r["path"])], r, float(r["Lambda"]))
            win = {float(r["Lambda"]): r for r in window_rows if r["label"] == name}
            check_energy(e, ref, win, recs)
            check_boundary(e, original, accepted, [r for r in boundary if r["label"] == name])
            print(f"{name}: {len(idx)} seeds, {n} distinct, band 0/{m}, "
                  f"paths {len(accepted)}/{len(original)}")
            check_historical_intervals(e)
            totals += [e["n_cfg"], len(selected), n, m, len(original), len(accepted), dips]
    for key, n in zip(("n_cfg", "n_loc", "n_unique", "n_in_I", "n_paths_raw", "n_paths", "n_multi"),
                      totals):
        require(summary[key] == n, f"summary {key}")
    require(len(window_rows) == 4*len(posted) and len(paths) == 4*totals[5]
            and len(modes) == totals[1], "table dimensions")
    check_ranks(paths, summary)
    check_summary(summary, modes, paths, window_rows)
    check_steps(data, modes)
    print(f"Verified {len(modes)} seeds, {len(window_rows)} domain checks, "
          f"{len(paths)} path/Lambda records and candidate ranks.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parent)
    verify(parser.parse_args().root)
