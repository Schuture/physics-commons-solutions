"""Distinct nonlinear modes, band support and energy checks for PC-011566.

Only the spectral records enter the functions that evaluate the prediction.
The old finite-iteration / finite-difference values are replayed solely to
audit the reported band, smoothing and energy scales.
"""
from __future__ import annotations

import math
from itertools import combinations

import numpy as np
from scipy.integrate import quad

from analyze_tls import CubicModes, harmonic_seeds, load_cfg

LAMS = (0.0156, 0.025, 0.040, 0.060)
X_LO, X_HI = math.sqrt(8/3), math.sqrt(3)
U_LO, U_HI = 0.04, 0.16
OVERLAP = 0.99
# A single common bin for the seven preparations at the lowest Lambda.
MATCH_LAM, BIN_LO, BIN_HI = LAMS[0], 0.5, 1.0


def refine_ensemble(label, model, raw_configs):
    """Return all seeds, including repeats with an explicit representative."""
    cfgs, modes, vecs, old_vecs = [], [], [], []
    for index, raw in enumerate(raw_configs):
        cfg = load_cfg(raw)
        stats, seeds = harmonic_seeds(cfg)
        cfgs.append(dict(cfg=index, n_loc=len(seeds), **stats))
        cm = CubicModes(cfg, model)
        for m, w, pr, v in seeds:
            old, zo = cm.refine(v, replay=True)
            current, z = cm.refine(v)
            if not current["success"]:
                raise RuntimeError(f"Refinement failed for {label} cfg {index}, seed {m}")
            modes.append(dict(label=label, cfg=index, seed=m, omega_h=w, pr_h=pr,
                              below_T1=w < stats["w_T1"], **current,
                              old_omega=old["omega"], old_x=old["x_fd"],
                              old_chi=old["chi_fd"], old_nit=old["nit"],
                              old_success=old["success"]))
            vecs.append(z)
            old_vecs.append(zo)
    if not modes:
        raise ValueError(f"No seeds for {label}")
    wD = float(np.mean([s["w_D"] for s in cfgs]))
    for row in modes:
        u = row["omega"] / wD
        row.update(u=u, in_I=U_LO <= u <= U_HI, in_band=X_LO <= row["x"] <= X_HI)
    return cfgs, modes, np.array(vecs), np.array(old_vecs)


def dedup(modes, vecs, threshold=OVERLAP):
    """First matching representative in ascending harmonic frequency per cfg.

    Inputs are ordered by configuration and then increasing harmonic seed.
    Never compare eigenvectors in different particle configurations.
    """
    keep, representatives, overlaps = [], [], []
    for i, row in enumerate(modes):
        same = [j for j in keep if modes[j]["cfg"] == row["cfg"]]
        sims = [(abs(float(vecs[i] @ vecs[j])), j) for j in same]
        matches = [(s, j) for s, j in sims if s >= threshold]
        if matches:
            s, j = matches[0]
        else:
            s, j = 1.0, i
            keep.append(i)
        representatives.append(j)
        overlaps.append(s)
    return keep, representatives, overlaps


def spectral_summary(label, model, cfgs, modes, vecs, old_vecs):
    """Compute the spectral quantities without reading any path data."""
    kept, rep, sim = dedup(modes, vecs)
    pairs = []
    for i, row in enumerate(modes):
        row.update(keep=i == rep[i], rep_seed=modes[rep[i]]["seed"], abs_dot_rep=sim[i])
    for i, j in combinations(range(len(modes)), 2):
        if modes[i]["cfg"] == modes[j]["cfg"]:
            pairs.append(dict(cfg=modes[i]["cfg"], seed1=modes[i]["seed"],
                              seed2=modes[j]["seed"], same_group=rep[i] == rep[j],
                              abs_dot=abs(float(vecs[i] @ vecs[j])),
                              abs_dot_old=abs(float(old_vecs[i] @ old_vecs[j]))))
    n_cfg = len(cfgs)
    def mean(key):
        return float(np.mean([s[key] for s in cfgs]))

    N = cfgs[0]["N"]
    wD = mean("w_D")
    w_fit = min(0.20*wD, max(1.15*mean("w_T1"), 2.2))
    # All distinct harmonic eigenvectors contribute here, even if two seeds
    # reach the same nonlinear mode. The latter is counted only once in f, chi.
    n_fit = sum(t["omega_h"] <= w_fit for t in modes)
    a4 = 5*n_fit / (3*N*n_cfg*w_fit**5)
    unique = [modes[i] for i in kept]
    within = [r for r in unique if r["in_I"]]
    n_in = len(within)
    k_in = sum(t["in_band"] for t in within)
    below_T1 = [r for r in within if r["below_T1"]]
    k = sum(t["in_band"] for t in unique)
    old_x = np.array([m["old_x"] for m in modes])
    # Reproduce the old diagnostic in isolation. It has no role in prediction.
    bw = max(0.30, 0.9*float(np.std(old_x))*len(old_x)**(-0.2))
    old_f = X_HI * float(np.mean(np.exp(-0.5*((old_x-X_HI)/bw)**2))) / (math.sqrt(2*math.pi)*bw)
    audit = dict(chi_med=float(np.median([m["old_chi"] for m in modes])),
                 old_wide_hits=int(np.sum((old_x >= X_LO) & (old_x <= 1.25*X_HI))),
                 corrected_band_hits=int(np.sum((old_x >= X_LO) & (old_x <= X_HI))),
                 n_converged=sum(r["old_success"] for r in modes),
                 original_kde=old_f, original_bandwidth=bw)
    return dict(
        label=label, model=model, n_cfg=n_cfg, N=N, rho=mean("rho"),
        e_IS=mean("e_IS"), w_D=wD, M_over_rho=mean("M_over_rho"),
        neg_total=sum(s["n_neg"] for s in cfgs), n_loc=len(modes),
        w_fit_hi=w_fit, cnt_fit=n_fit, A4_dof=a4, A4_dof_wD5=a4*wD**5,
        submitted_replay=audit, overlaps=pairs,
        distinct_at_overlap={str(t): len(dedup(modes, vecs, t)[0]) for t in (0.98, 0.99, 0.999)},
        n_unique=len(unique), chi_c_med=float(np.median([r["chi"] for r in unique])),
        x_min=min(r["x"] for r in unique), x_max=max(r["x"] for r in unique),
        n_band=k, n_in_I=n_in, n_band_in_I=k_in, n_below_T1=sum(t["below_T1"] for t in modes),
        n_in_I_below_T1=len(below_T1), n_band_in_I_below_T1=sum(r["in_band"] for r in below_T1),
        n_band_fd=sum(X_LO <= t["x_fd"] <= X_HI for t in unique),
        # x-density times x_c, for a support check without frequency restriction.
        f_c_band_all=X_HI*k / ((X_HI-X_LO)*len(unique)),
        # Wedge-density estimator in (u, ux) is this slope times u0.
        f_c_band_per_u0=(X_HI*k_in / ((X_HI-X_LO)*0.5*(U_LO+U_HI)*n_in)
                         if n_in else None),
    )


def scales(lam, chi):
    eth = 2*math.pi*lam**2
    return dict(Lambda=lam, E_thr=eth, Delta_min=1e-3*eth,
                W=lam*(lam*chi/96)**(1/3), omega_bar=(lam*chi/2)**(1/3))


def energy_record(spec, lam):
    s = scales(lam, spec["chi_c_med"])
    old = scales(lam, spec["submitted_replay"]["chi_med"])
    r, old_r = s["W"]/s["E_thr"], old["W"]/old["E_thr"]
    return dict(**s, W_over_E_thr=r, submitted_W_over_E_thr=old_r,
                below_W_1=1 < r, below_W_3=3 < r, below_W_10=10 < r)


def density_factors(spec, s, E):
    """Ji Eqs. (6)-(10) with per-DOF D_L and per-volume n0. No clamping."""
    if not s["Delta_min"] < E < s["W"]:
        raise ValueError("Need Delta_min < E < W")
    log_we = math.log(s["W"]/E)
    w0 = s["omega_bar"] * log_we**(1/3)
    u0 = w0 / spec["w_D"]
    c0 = spec["rho"] * math.log(2*E/s["Delta_min"])/(6*s["Lambda"]*log_we**2)
    dl = spec["A4_dof"] * w0**4
    slope = spec["f_c_band_per_u0"]
    f = slope*u0 if slope is not None else None
    return dict(omega_0=w0, u0=u0, log_WE=log_we, C0=c0, D_L=dl, f_c_band=f,
                n0_band=(c0*dl*f if f is not None else None))


def prediction_bin(spec, s, lo, hi):
    """Mean differential density over the same finite bin as the direct count."""
    if not s["Delta_min"] < lo < hi < s["W"]:
        raise ValueError("Bin edges must satisfy Delta_min < lo < hi < W")
    left, right = (density_factors(spec, s, E) for E in (lo, hi))
    # u0 decreases across the bin. Do not extrapolate either frequency fit.
    if not (U_LO <= right["u0"] <= left["u0"] <= U_HI
            and left["omega_0"] <= spec["w_fit_hi"]):
        raise ValueError("Bin outside spectral support")
    def mean(field):
        return quad(lambda E: density_factors(spec, s, E)[field],
                    lo, hi, epsabs=1e-14, epsrel=1e-10)[0] / (hi-lo)
    return dict(E_lo=lo, E_hi=hi, at_lo=left, at_hi=right,
                n0_band=mean("n0_band") if left["f_c_band"] is not None else None)
