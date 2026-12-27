#!/usr/bin/env python3
"""
Target B (Fresh Sep 2026 Public ALEPH EEC Data — PhysicsEEJetEEC/data/points_Sept15th.txt):
Quantify alpha_s(m_Z) vs non-perturbative power-correction degeneracy in back-to-back EEC
at sqrt(s) = 91.2 GeV (single energy!), cross-checked against EPA's published
5theory_bands_with_evo_omega1g_zstar004.txt (NNLL_col + NNLO_FO + N^4LL_b2b).

Important methodological note (bin averaging):
  In points_Sept15th.txt each data point is a normalized bin average over [z_low, z_high]
  (as documented in PhysicsEEJetEEC_data_README.md, z_low is the lower bin edge, NOT the
  bin center). Accordingly, ALL fits to data and theory systematics compare the data against
  theory bin-averaged over each bin [z_low, z_high] (exact analytical J_1 integral for the
  b-space resummed term plus split-interval Gauss-Legendre quadrature for the finite
  remainder). By contrast, 5theory_bands_with_evo_omega1g_zstar004.txt is tabulated as a
  continuous curve pointwise at z_low, so the theory-vs-theory cross-check in Section 1 is
  evaluated pointwise at z_low (while also listing bin-averaged theory alongside data in the
  sample table).

Compares across multiple back-to-back z-windows approaching z -> 1:
  - dmw_cs (arXiv:2603.19162): f_1 b + f_2 b^2 + g_K(b; g_0) ln(Q^2/Q_0^2)
    (BOTH g_0 free — explicitly demonstrating single-energy Hessian degeneracy! —
     AND g_0 = 0.9 fixed from 2603.19162 Table 2)
  - dmw (2-param dispersive): f_1 b + f_2 b^2 (g_0 = 0)
  - linear (1-param b-space linear 1/Q PC): f_1 b
  - z_shift (1-param additive 1/Q shift in z): EEC_p(z + Omega_1^EEC / Q)
  - anom_q (arXiv:2507.18696 Eq. 11): f_1(Q) = f_{1,0} (alpha_s(Q)/alpha_s(mu_np))^gamma
  - anom_b (b-scale anomalous scaling): f_{1,0} (alpha_s(Q)/alpha_s(max(mu_np, b0/b_*)))^gamma b
  - anom_b_f2: anom_b + f_2 b^2

Runs BOTH fixed charged-track normalization N_ch (matched to 5theory_bands) AND profiled
free N_ch (removing track-function T_1^2/2 normalization bias), plus 7-point (mu_R, mu_Q)
scale variation, b_max sensitivity, fin_cap sensitivity, bin-evaluation sensitivity
(bin_avg vs z_mid vs z_low), rho=0 vs rho=0.5 adjacent-bin correlation, and full
Bessel/Hankel + bin-averaging quadrature convergence tables.

All fits use dense multi-start global optimization (Nelder-Mead + L-BFGS-B from multiple
starting points spanning the full parameter box) to avoid secondary local minima.

Note on scope: Single-energy (91.2 GeV) ALEPH data alone CANNOT break the Collins-Soper
Q-evolution degeneracy between f_1, f_2, and g_0; multi-energy data are required for that
(as in arXiv:2603.19162). The small-opening-angle (z -> 0) correlator is not studied here.
"""
import json
import math
import os
import re
import sys
import time
import numpy as np
from scipy import optimize

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)
import eec_engine as ee

Q_MZ = 91.1876


def load_aleph_eec(path=None):
    if path is None:
        path = os.path.join(BASE_DIR, "data", "points_Sept15th.txt")
    pat = re.compile(r"index:\s*(\d+)\s*\{\s*([0-9.eE+-]+)\s*,\s*([0-9.eE+-]+)\s*,\s*sys:\s*([0-9.eE+-]+)\s*stat:\s*([0-9.eE+-]+)\s*\}")
    rows = []
    with open(path) as f:
        for line in f:
            m = pat.search(line)
            if m:
                rows.append((int(m.group(1)), float(m.group(2)), float(m.group(3)), float(m.group(4)), float(m.group(5))))
    arr = np.array(rows)
    # Build exact 200-bin mirrored log grid from PhysicsEEJetEEC README
    edges_lo = np.geomspace(1e-6, 0.5, 101)
    grid = np.concatenate([edges_lo[:-1], 1.0 - edges_lo[::-1]])
    idx = arr[:, 0].astype(int)
    z_low = grid[idx]
    z_high = grid[idx + 1]
    rel_check = float(np.max(np.abs(arr[:, 1] - z_low) / z_low))
    assert rel_check < 1e-5, f"Grid mismatch: {rel_check}"
    err = np.sqrt(arr[:, 3] ** 2 + arr[:, 4] ** 2)
    return dict(index=idx, z_low=z_low, z_high=z_high, z_mid=0.5 * (z_low + z_high),
                val=arr[:, 2], syst=arr[:, 3], stat=arr[:, 4], err=err, dz=z_high - z_low,
                grid_rel_check=rel_check)


def load_5theory_bands(path=None):
    if path is None:
        path = os.path.join(BASE_DIR, "data", "5theory_bands_with_evo_omega1g_zstar004.txt")
    txt = open(path).read().replace("*^", "e")
    out = {}
    for key, pat in [
        ("central", r'expfulltable\[456/5, z, "exp norm"\] =\s*(\{\{.*?\}\})\s*(?:\n\s*\n|\Z)'),
        ("lower", r'expfulltable\[456/5, z, "exp norm", "lower"\] =\s*(\{\{.*?\}\})\s*(?:\n\s*\n|\Z)'),
        ("upper", r'expfulltable\[456/5, z, "exp norm", "upper"\] =\s*(\{\{.*?\}\})\s*(?:\n\s*\n|\Z)'),
    ]:
        m = re.search(pat, txt, re.S)
        pairs = re.findall(r"\{([0-9.eE+-]+),\s*([0-9.eE+-]+)\}", m.group(1))
        arr = np.array([[float(a), float(b)] for a, b in pairs])
        out[key] = arr[:, 1]
        if key == "central":
            out["z"] = arr[:, 0]
    return out


def build_cov(err, rho=0.0):
    n = len(err)
    if rho == 0.0:
        return np.diag(err**2)
    C = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i == j:
                C[i, j] = err[i] ** 2
            elif abs(i - j) == 1:
                C[i, j] = rho * err[i] * err[j]
    return C


def fit_eec(model_obj, z, y, err, np_model, init, bounds, free_norm=True, fixed_norm=None,
            fixed_g0=None, rho=0.0, use_z_shift=False, extra_inits=None, z_hi=None):
    """Fit EEC model to data y with uncertainties err.
    If z_hi is provided, theory is bin-averaged over [z, z_hi] for each bin;
    otherwise theory is evaluated pointwise at z.
    """
    cov = build_cov(err, rho=rho)
    cinv = np.linalg.inv(cov)
    n = len(y)
    bin_avg = z_hi is not None

    def predict(p):
        al = p[0]
        if free_norm:
            norm = p[1]
            np_p = p[2:]
        else:
            norm = fixed_norm
            np_p = p[1:]
        if use_z_shift:
            if bin_avg:
                return norm * model_obj.eval_eec_z_shift_bin_avg(z, z_hi, al, np_p[0])
            return norm * model_obj.eval_eec_z_shift(z, al, np_p[0])
        if fixed_g0 is not None:
            if bin_avg:
                return norm * model_obj.eval_eec_bin_avg(z, z_hi, al, "dmw_cs", (np_p[0], np_p[1], fixed_g0))
            return norm * model_obj.eval_eec(z, al, "dmw_cs", (np_p[0], np_p[1], fixed_g0))
        if bin_avg:
            return norm * model_obj.eval_eec_bin_avg(z, z_hi, al, np_model, tuple(np_p))
        return norm * model_obj.eval_eec(z, al, np_model, tuple(np_p))

    def chi2(p):
        for i in range(len(p)):
            if p[i] < bounds[i][0] or p[i] > bounds[i][1]:
                return 1e12
        pred = predict(p)
        if not np.all(np.isfinite(pred)):
            return 1e12
        r = pred - y
        return float(r @ cinv @ r)

    # Multi-start optimization for robustness against flat directions / double minima:
    # Stage 1: L-BFGS-B from every starting point (with Nelder-Mead pre-pass for z_shift);
    # Stage 2: Nelder-Mead + L-BFGS-B refinement from the top 3 distinct basins.
    starts = [init] + (list(extra_inits) if extra_inits else [])
    cands = []
    for st in starts:
        st_c = tuple(min(max(st[i], bounds[i][0] + 1e-6), bounds[i][1] - 1e-6) for i in range(len(st)))
        if use_z_shift:
            res_nm = optimize.minimize(chi2, st_c, method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-5, "maxiter": 400})
            res_lb = optimize.minimize(chi2, res_nm.x, method="L-BFGS-B", bounds=bounds, options={"ftol": 1e-13, "gtol": 1e-9, "eps": 1e-5})
            p_cand, c_cand = (res_lb.x, res_lb.fun) if res_lb.fun <= res_nm.fun else (res_nm.x, res_nm.fun)
        else:
            res_lb = optimize.minimize(chi2, st_c, method="L-BFGS-B", bounds=bounds, options={"ftol": 1e-13, "gtol": 1e-9, "eps": 1e-5})
            p_cand, c_cand = res_lb.x, res_lb.fun
        cands.append((float(c_cand), p_cand))
    if use_z_shift:
        # z_shift has narrow valleys near omega1 ~ 0 across the Sudakov peak; add deterministic DE candidate
        de = optimize.differential_evolution(chi2, bounds, seed=42, maxiter=60, popsize=10, tol=1e-4, polish=True)
        cands.append((float(de.fun), de.x))
    cands.sort(key=lambda x: x[0])
    # Select up to 3 distinct lowest-chi2 basins for full Nelder-Mead + L-BFGS-B polish
    basins = []
    for c_cand, p_cand in cands:
        if not any(abs(p_cand[0] - b[1][0]) < 2e-3 and np.max(np.abs(p_cand - b[1])) < 5e-2 for b in basins):
            basins.append((c_cand, p_cand))
        if len(basins) >= 3:
            break
    best_p, best_c = basins[0][1], basins[0][0]
    for _, p_b in basins:
        res1 = optimize.minimize(chi2, p_b, method="Nelder-Mead", options={"xatol": 1e-7, "fatol": 1e-8, "maxiter": 900})
        res2 = optimize.minimize(chi2, res1.x, method="L-BFGS-B", bounds=bounds, options={"ftol": 1e-14, "gtol": 1e-10, "eps": 1e-5})
        p_cand = res2.x if res2.fun <= res1.fun else res1.x
        c_cand = min(res1.fun, res2.fun)
        if c_cand < best_c:
            best_p, best_c = p_cand, c_cand

    p_opt, c_opt = best_p, best_c
    hit_bound = any(abs(p_opt[i] - bounds[i][0]) < 2e-4 or abs(p_opt[i] - bounds[i][1]) < 2e-4 for i in range(len(p_opt)))

    # Gauss-Newton Fisher information F = J^T C^-1 J and condition number (diagnoses degeneracy!)
    k = len(p_opt)
    J = np.zeros((n, k))
    for j in range(k):
        dp = 2e-4 if j == 0 else max(1e-4, 2e-3 * abs(p_opt[j]))
        # Keep inside bounds
        pp, pm = p_opt.copy(), p_opt.copy()
        pp[j] = min(bounds[j][1], pp[j] + dp)
        pm[j] = max(bounds[j][0], pm[j] - dp)
        h = pp[j] - pm[j]
        if h > 0:
            J[:, j] = (predict(pp) - predict(pm)) / h
    F = J.T @ cinv @ J
    eigvals = np.linalg.eigvalsh(F)
    cond = float(eigvals[-1] / max(1e-18, eigvals[0]))
    try:
        pcov = np.linalg.inv(F)
        singular = False
    except np.linalg.LinAlgError:
        pcov = np.linalg.pinv(F)
        singular = True
    perr = np.sqrt(np.maximum(0.0, np.diag(pcov)))
    corr = pcov / np.outer(np.maximum(1e-15, perr), np.maximum(1e-15, perr))
    # Also compute normalized correlation-matrix eigenvalues (scale-invariant degeneracy diagnostic!)
    corr_eigs = np.linalg.eigvalsh(corr)
    dof = n - k
    return dict(
        params=p_opt.tolist(), errors=perr.tolist(), cov=pcov.tolist(), corr=corr.tolist(),
        fisher_cond=cond, fisher_min_eig=float(eigvals[0]),
        corr_min_eig=float(corr_eigs[0]), corr_cond=float(corr_eigs[-1] / max(1e-18, corr_eigs[0])),
        singular=singular, hit_bound=bool(hit_bound), chi2=float(c_opt), dof=int(dof), chi2_dof=float(c_opt / max(1, dof)),
        n_bins=int(n),
    )


def make_extra_inits(init_p, mkey):
    """Dense multi-start seeds spanning low/mid/high alpha_s and boundary vs interior NP regions."""
    n0 = init_p[1]
    if mkey in ("linear_b", "anom_q", "anom_b"):
        scale = 1.0 if mkey == "linear_b" else 2.2
        return [
            (0.085, n0, 3.8 * scale),
            (0.095, n0, 2.8 * scale),
            (0.105, n0, 1.8 * scale),
            (0.115, n0, 0.9 * scale),
            (0.125, n0, 0.3 * scale),
            (0.135, n0, 0.05 * scale),
        ]
    if mkey == "z_shift_1overQ":
        return [
            (0.115, n0, -0.04),
            (0.125, n0, -0.02),
            (0.128, n0, -0.01),
            (0.130, n0, -0.004),
            (0.126, n0, 0.003),
            (0.130, n0, 0.03),
            (0.145, n0, 0.30),
        ]
    if mkey in ("dmw_2p", "dmw_cs_g0_0.9", "anom_b_f2"):
        f1_hi = 3.5 if mkey != "anom_b_f2" else 6.0
        f1_mid = 2.0 if mkey != "anom_b_f2" else 3.5
        return [
            (0.085, n0, f1_hi, 0.2),
            (0.095, n0, 0.8 * f1_hi, 0.6),
            (0.102, n0, f1_mid, 1.0),
            (0.110, n0, 0.6 * f1_mid, 1.2),
            (0.120, n0, 0.25 * f1_mid, 1.8),
            (0.126, n0, 0.01, 2.2),
            (0.130, n0, 0.01, 1.5),
            (0.138, n0, 0.01, 3.0),
        ]
    if mkey == "dmw_cs_free":
        return [
            (0.085, n0, 3.5, 0.1, 0.02),
            (0.095, n0, 2.6, 0.4, 0.05),
            (0.105, n0, 1.9, 0.8, 0.02),
            (0.112, n0, 1.2, 1.0, 0.20),
            (0.118, n0, 0.7, 1.5, 0.80),
            (0.125, n0, 0.2, 1.8, 0.02),
            (0.127, n0, 0.01, 1.6, 0.02),
            (0.127, n0, 0.01, 2.5, 0.005),
            (0.130, n0, 0.01, 1.2, 0.50),
        ]
    return []


def main():
    t0 = time.time()
    dat = load_aleph_eec()
    th = load_5theory_bands()
    print(f"Loaded points_Sept15th.txt: {len(dat['val'])} bins [{dat['index'][0]}-{dat['index'][-1]}], grid rel check={dat['grid_rel_check']:.2e}")
    print(f"Integrated EEC over bins 17-183: data={float(np.sum(dat['val']*dat['dz'])):.5f}, 5theory={float(np.sum(th['central']*dat['dz'])):.5f}")

    z_lo_all = dat["z_low"]
    z_hi_all = dat["z_high"]
    z_mid_all = dat["z_mid"]
    mo = ee.EECModel(Q=Q_MZ, order=3, fin_cap=0.98)

    # 1. Cross-check N^3LL+NNLO EECModel against 5theory_bands_with_evo_omega1g_zstar004.txt (alpha_s = 0.118 fixed!)
    # Note: 5theory_bands is tabulated pointwise at z_low as a continuous curve (per PhysicsEEJetEEC README),
    # so the theory-vs-theory cross-check is pointwise at z_low.
    print("\n=== 1. Cross-check EECModel (N^3LL+NNLO, a_s=0.118, pointwise at z_low) vs 5theory_bands ===")
    m_xchk = (z_lo_all >= 0.6136) & (z_lo_all <= 0.9995)  # chi in [1.8, ~3.10]
    xc_dmw = fit_eec(mo, z_lo_all[m_xchk], th["central"][m_xchk], 0.02 * th["central"][m_xchk],
                     "dmw", (0.118, 0.19, 0.45, 0.9), ((0.11799, 0.11801), (0.10, 0.30), (0.0, 3.0), (-0.5, 4.0)),
                     extra_inits=[(0.118, 0.195, 0.1, 1.5), (0.118, 0.195, 1.2, 0.5)])
    norm_ref = xc_dmw["params"][1]
    pred_xc = norm_ref * mo.eval_eec(z_lo_all[m_xchk], 0.118, "dmw", tuple(xc_dmw["params"][2:]))
    in_band = (pred_xc >= th["lower"][m_xchk]) & (pred_xc <= th["upper"][m_xchk])
    rel_xc = (pred_xc - th["central"][m_xchk]) / th["central"][m_xchk]
    print(f"  a_s=0.118 fixed, z in [0.614, 0.9995] ({m_xchk.sum()} bins): N_ch={norm_ref:.5f}, f1={xc_dmw['params'][2]:.4f}, f2={xc_dmw['params'][3]:.4f}")
    print(f"  rms rel diff vs central = {math.sqrt(np.mean(rel_xc**2))*100:.2f}%, max |rel| = {np.max(np.abs(rel_xc))*100:.2f}%, frac inside [lower,upper] = {in_band.mean()*100:.1f}%")
    # Also check with 2603.19162 published params (a_s=0.1192, f1=1.0, f2=0.5, g0=0.9), fitting only N_ch:
    pred_pub_raw = mo.eval_eec(z_lo_all[m_xchk], 0.1192, "dmw_cs", (1.0, 0.5, 0.9))
    norm_pub = float(np.sum(pred_pub_raw * th["central"][m_xchk] / th["central"][m_xchk]**2) / np.sum((pred_pub_raw / th["central"][m_xchk])**2))
    pred_pub = norm_pub * pred_pub_raw
    in_band_pub = (pred_pub >= th["lower"][m_xchk]) & (pred_pub <= th["upper"][m_xchk])
    print(f"  2603.19162 params (0.1192, f1=1.0, f2=0.5, g0=0.9), N_ch={norm_pub:.5f}: rms rel={math.sqrt(np.mean(((pred_pub-th['central'][m_xchk])/th['central'][m_xchk])**2))*100:.2f}%, inside band={in_band_pub.mean()*100:.1f}%")

    # Record sample points of cross-check (both pointwise at z_low vs 5theory and bin-averaged vs data)
    sample_idx = [np.argmin(np.abs(z_lo_all - zt)) for zt in [0.614, 0.75, 0.85, 0.92, 0.96, 0.985, 0.995, 0.998, 0.999, 0.9995, 0.9998]]
    xchk_table = []
    pred_all_xc = norm_ref * mo.eval_eec(z_lo_all, 0.118, "dmw", tuple(xc_dmw["params"][2:]))
    pred_all_xc_avg = norm_ref * mo.eval_eec_bin_avg(z_lo_all, z_hi_all, 0.118, "dmw", tuple(xc_dmw["params"][2:]))
    for i in sample_idx:
        xchk_table.append(dict(z=float(z_lo_all[i]), z_high=float(z_hi_all[i]), data=float(dat["val"][i]),
                               th5_c=float(th["central"][i]), th5_lo=float(th["lower"][i]), th5_hi=float(th["upper"][i]),
                               our_n3ll=float(pred_all_xc[i]), our_n3ll_bin_avg=float(pred_all_xc_avg[i]),
                               inside=bool(th["lower"][i] <= pred_all_xc[i] <= th["upper"][i])))

    # Quantify direct data-vs-theory improvement from z_low to bin_avg at fixed alpha_s=0.118 (5theory-matched params)
    m_chi_diag = (z_lo_all >= 0.6136) & (z_lo_all <= 0.9950)
    r_zlow_chi = (pred_all_xc[m_chi_diag] - dat["val"][m_chi_diag]) / dat["val"][m_chi_diag]
    r_avg_chi = (pred_all_xc_avg[m_chi_diag] - dat["val"][m_chi_diag]) / dat["val"][m_chi_diag]
    data_vs_fixed0118_chi = dict(
        n_bins=int(m_chi_diag.sum()),
        z_low_mean_rel_pct=float(r_zlow_chi.mean() * 100.0),
        z_low_rms_rel_pct=float(math.sqrt(np.mean(r_zlow_chi**2)) * 100.0),
        z_low_chi2_per_bin=float(np.sum(((pred_all_xc[m_chi_diag] - dat["val"][m_chi_diag]) / dat["err"][m_chi_diag])**2) / m_chi_diag.sum()),
        bin_avg_mean_rel_pct=float(r_avg_chi.mean() * 100.0),
        bin_avg_rms_rel_pct=float(math.sqrt(np.mean(r_avg_chi**2)) * 100.0),
        bin_avg_chi2_per_bin=float(np.sum(((pred_all_xc_avg[m_chi_diag] - dat["val"][m_chi_diag]) / dat["err"][m_chi_diag])**2) / m_chi_diag.sum()),
    )
    print(f"  Data vs fixed-0.118 theory on chi in [1.8,3.0]: z_low rms={data_vs_fixed0118_chi['z_low_rms_rel_pct']:.2f}% (χ²/N={data_vs_fixed0118_chi['z_low_chi2_per_bin']:.3f}) -> bin_avg rms={data_vs_fixed0118_chi['bin_avg_rms_rel_pct']:.2f}% (χ²/N={data_vs_fixed0118_chi['bin_avg_chi2_per_bin']:.3f})")

    # 2. Fit windows approaching z -> 1 using BIN-AVERAGED theory!
    windows = [
        ("chi_1.8_3.0", 0.6136, 0.9950),   # Exact 2603.19162 angular range!
        ("z_0.65_0.999", 0.65, 0.9990),
        ("z_0.80_0.999", 0.80, 0.9990),
        ("z_0.80_0.9999", 0.80, 0.9999),
        ("z_0.90_0.9999", 0.90, 0.9999),
        ("z_0.95_0.99999", 0.95, 0.99999),
    ]

    model_specs = [
        # (key, np_model, init_free_norm, bnds_free_norm, fixed_g0, use_z_shift)
        ("dmw_cs_free", "dmw_cs", (0.119, norm_ref, 0.5, 0.3, 0.5),
         ((0.080, 0.155), (0.12, 0.28), (0.0, 4.0), (-0.5, 4.0), (0.0, 3.0)), None, False),
        ("dmw_cs_g0_0.9", "dmw_cs", (0.119, norm_ref, 0.5, 0.3),
         ((0.080, 0.155), (0.12, 0.28), (0.0, 4.0), (-0.5, 4.0)), 0.9, False),
        ("dmw_2p", "dmw", (0.119, norm_ref, 0.6, 0.5),
         ((0.080, 0.155), (0.12, 0.28), (0.0, 4.0), (-0.5, 4.0)), None, False),
        ("linear_b", "linear", (0.119, norm_ref, 0.8),
         ((0.080, 0.155), (0.12, 0.28), (0.0, 5.0)), None, False),
        ("z_shift_1overQ", "z_shift", (0.119, norm_ref, 0.05),
         ((0.080, 0.155), (0.12, 0.28), (-0.5, 0.5)), None, True),
        ("anom_q", "anom_q", (0.119, norm_ref, 1.0),
         ((0.080, 0.155), (0.12, 0.28), (0.0, 10.0)), None, False),
        ("anom_b", "anom_b", (0.119, norm_ref, 1.0),
         ((0.080, 0.155), (0.12, 0.28), (0.0, 10.0)), None, False),
        ("anom_b_f2", "anom_b_f2", (0.119, norm_ref, 0.8, 0.5),
         ((0.080, 0.155), (0.12, 0.28), (0.0, 10.0), (-0.5, 4.0)), None, False),
    ]

    print("\n=== 2. Bin-averaged fits to ALEPH Sep 2026 EEC (points_Sept15th.txt) across windows (free N_ch, rho=0) ===")
    fits_free = {}
    for wname, zlo, zhi in windows:
        mask = (z_lo_all >= zlo) & (z_lo_all <= zhi)
        print(f"\n  --- Window {wname}: z_low in [{zlo}, {zhi}] ({mask.sum()} bins, [{z_lo_all[mask][0]:.6f}, {z_hi_all[mask][-1]:.6f}]) ---")
        fits_free[wname] = {}
        for mkey, np_m, init_p, bnds, fg0, uzs in model_specs:
            r = fit_eec(mo, z_lo_all[mask], dat["val"][mask], dat["err"][mask], np_m,
                        init_p, bnds, free_norm=True, fixed_g0=fg0, rho=0.0, use_z_shift=uzs,
                        extra_inits=make_extra_inits(init_p, mkey), z_hi=z_hi_all[mask])
            fits_free[wname][mkey] = r
            p0, e0 = r["params"][0], r["errors"][0]
            pn, en = r["params"][1], r["errors"][1]
            rest = ", ".join(f"{v:.3f}±{e:.3f}" for v, e in zip(r["params"][2:], r["errors"][2:]))
            corr_a_np = r["corr"][0][2] if len(r["params"]) > 2 else 0.0
            bf = " [BND]" if r["hit_bound"] else ""
            print(f"    {mkey:15s}: a_s={p0:.4f}±{e0:.4f}, N={pn:.4f}±{en:.4f}, NP=[{rest}] | ρ(a_s,p1)={corr_a_np:+.3f}, c_eig_min={r['corr_min_eig']:.2e}, χ²/dof={r['chi2_dof']:.3f}{bf}")

    # 3. Fixed N_ch = norm_ref comparison on key windows (bin-averaged!)
    print(f"\n=== 3. Bin-averaged fixed N_ch = {norm_ref:.5f} comparison on chi in [1.8, 3.0] and [0.80, 0.9999] ===")
    fits_fixed = {}
    for wname, zlo, zhi in [("chi_1.8_3.0", 0.6136, 0.9950), ("z_0.80_0.9999", 0.80, 0.9999)]:
        mask = (z_lo_all >= zlo) & (z_lo_all <= zhi)
        fits_fixed[wname] = {}
        for mkey, np_m, init_p, bnds, fg0, uzs in model_specs:
            init_f = (init_p[0],) + init_p[2:]
            bnds_f = (bnds[0],) + bnds[2:]
            ex_f = [(e[0],) + e[2:] for e in make_extra_inits(init_p, mkey)]
            r = fit_eec(mo, z_lo_all[mask], dat["val"][mask], dat["err"][mask], np_m,
                        init_f, bnds_f, free_norm=False, fixed_norm=norm_ref, fixed_g0=fg0, rho=0.0,
                        use_z_shift=uzs, extra_inits=ex_f, z_hi=z_hi_all[mask])
            fits_fixed[wname][mkey] = r
            r5 = fit_eec(mo, z_lo_all[mask], dat["val"][mask], dat["err"][mask], np_m,
                         tuple(r["params"]), bnds_f, free_norm=False, fixed_norm=norm_ref, fixed_g0=fg0, rho=0.5,
                         use_z_shift=uzs, extra_inits=ex_f, z_hi=z_hi_all[mask])
            fits_fixed[wname][mkey + "_rho05"] = r5
            p0, e0 = r["params"][0], r["errors"][0]
            corr_a_np = r["corr"][0][1] if len(r["params"]) > 1 else 0.0
            bf = " [BND]" if r["hit_bound"] else ""
            print(f"  {wname:14s} {mkey:15s}: a_s={p0:.4f}±{e0:.4f} (ρ=0.5: {r5['params'][0]:.4f}, χ²/d={r5['chi2_dof']:.3f}), ρ(a_s,p1)={corr_a_np:+.3f}, c_eig_min={r['corr_min_eig']:.2e}, χ²/d={r['chi2_dof']:.3f}{bf}")

    # 4. Systematics scan on z in [0.80, 0.9999] with dmw_2p (free N_ch, BIN-AVERAGED + multi-start global optimization)
    print("\n=== 4. Theory systematics (bin-averaged, multi-start): 7-pt (mu_R, mu_Q), b_max, fin_cap, order, bin_avg vs z_mid vs z_low ===")
    mask_s = (z_lo_all >= 0.80) & (z_lo_all <= 0.9999)
    dmw_init = (0.119, norm_ref, 0.6, 0.5)
    dmw_bnds = ((0.080, 0.155), (0.12, 0.28), (0.0, 4.0), (-0.5, 4.0))
    dmw_starts = make_extra_inits(dmw_init, "dmw_2p")

    syst = {"scales_7pt": [], "b_max": [], "fin_cap": [], "orders": [], "z_pos": {}, "pointwise_zlow_multistart_check": {}}
    for mr, mq in [(1, 1), (0.5, 1), (2, 1), (1, 0.5), (1, 2), (0.5, 0.5), (2, 2)]:
        ms = ee.EECModel(Q=Q_MZ, order=3, mu_R_fac=mr, mu_Q_fac=mq, fin_cap=0.98)
        r = fit_eec(ms, z_lo_all[mask_s], dat["val"][mask_s], dat["err"][mask_s], "dmw",
                    dmw_init, dmw_bnds, free_norm=True, extra_inits=dmw_starts, z_hi=z_hi_all[mask_s])
        syst["scales_7pt"].append(dict(mu_R=mr, mu_Q=mq, alpha_s=r["params"][0], N_ch=r["params"][1],
                                       f1=r["params"][2], f2=r["params"][3], chi2_dof=r["chi2_dof"], hit_bound=r["hit_bound"]))
        print(f"  scale ({mr},{mq}): a_s={r['params'][0]:.4f}, N={r['params'][1]:.4f}, f1={r['params'][2]:.3f}, f2={r['params'][3]:.3f}, χ²/dof={r['chi2_dof']:.4f}{' [BND]' if r['hit_bound'] else ''}")
    as_vals = [x["alpha_s"] for x in syst["scales_7pt"]]
    print(f"  7-pt envelope: [{min(as_vals):.4f}, {max(as_vals):.4f}] (half-width={0.5*(max(as_vals)-min(as_vals)):.4f})")

    for bm_fac in [0.5, 1.0, 2.0]:
        ms = ee.EECModel(Q=Q_MZ, order=3, b_max=bm_fac * ee.B0_CONST, fin_cap=0.98)
        r = fit_eec(ms, z_lo_all[mask_s], dat["val"][mask_s], dat["err"][mask_s], "dmw",
                    dmw_init, dmw_bnds, free_norm=True, extra_inits=dmw_starts, z_hi=z_hi_all[mask_s])
        syst["b_max"].append(dict(b_max_fac=bm_fac, alpha_s=r["params"][0], N_ch=r["params"][1],
                                  f1=r["params"][2], f2=r["params"][3], chi2_dof=r["chi2_dof"], hit_bound=r["hit_bound"]))

    for fc in [None, 0.97, 0.98, 0.99]:
        ms = ee.EECModel(Q=Q_MZ, order=3, include_fin=(fc is not None), fin_cap=(0.98 if fc is None else fc))
        r = fit_eec(ms, z_lo_all[mask_s], dat["val"][mask_s], dat["err"][mask_s], "dmw",
                    dmw_init, dmw_bnds, free_norm=True, extra_inits=dmw_starts, z_hi=z_hi_all[mask_s])
        syst["fin_cap"].append(dict(fin_cap=str(fc), alpha_s=r["params"][0], N_ch=r["params"][1],
                                    f1=r["params"][2], f2=r["params"][3], chi2_dof=r["chi2_dof"], hit_bound=r["hit_bound"]))

    for ord_k in [1, 2, 3]:
        ms = ee.EECModel(Q=Q_MZ, order=ord_k, fin_cap=0.98)
        r = fit_eec(ms, z_lo_all[mask_s], dat["val"][mask_s], dat["err"][mask_s], "dmw",
                    dmw_init, dmw_bnds, free_norm=True, extra_inits=dmw_starts, z_hi=z_hi_all[mask_s])
        syst["orders"].append(dict(order=ord_k, alpha_s=r["params"][0], N_ch=r["params"][1],
                                   f1=r["params"][2], f2=r["params"][3], chi2_dof=r["chi2_dof"], hit_bound=r["hit_bound"]))

    # Bin-evaluation comparison (bin_avg vs z_mid vs z_low) with full multi-start!
    r_avg = fits_free["z_0.80_0.9999"]["dmw_2p"]
    r_mid = fit_eec(mo, z_mid_all[mask_s], dat["val"][mask_s], dat["err"][mask_s], "dmw",
                    dmw_init, dmw_bnds, free_norm=True, extra_inits=dmw_starts)
    r_low = fit_eec(mo, z_lo_all[mask_s], dat["val"][mask_s], dat["err"][mask_s], "dmw",
                    dmw_init, dmw_bnds, free_norm=True, extra_inits=dmw_starts)
    syst["z_pos"] = dict(
        bin_avg_alpha_s=r_avg["params"][0], bin_avg_N_ch=r_avg["params"][1], bin_avg_f1=r_avg["params"][2], bin_avg_f2=r_avg["params"][3], bin_avg_chi2_dof=r_avg["chi2_dof"],
        z_mid_alpha_s=r_mid["params"][0], z_mid_N_ch=r_mid["params"][1], z_mid_f1=r_mid["params"][2], z_mid_f2=r_mid["params"][3], z_mid_chi2_dof=r_mid["chi2_dof"],
        z_low_alpha_s=r_low["params"][0], z_low_N_ch=r_low["params"][1], z_low_f1=r_low["params"][2], z_low_f2=r_low["params"][3], z_low_chi2_dof=r_low["chi2_dof"],
    )

    # Also record corrected pointwise (z_low) multi-start fin_cap checks for direct comparison with earlier single-start values
    pw_fc = []
    for fc in [None, 0.97, 0.98, 0.99]:
        ms = ee.EECModel(Q=Q_MZ, order=3, include_fin=(fc is not None), fin_cap=(0.98 if fc is None else fc))
        r = fit_eec(ms, z_lo_all[mask_s], dat["val"][mask_s], dat["err"][mask_s], "dmw",
                    dmw_init, dmw_bnds, free_norm=True, extra_inits=dmw_starts)
        pw_fc.append(dict(fin_cap=str(fc), alpha_s=r["params"][0], N_ch=r["params"][1],
                          f1=r["params"][2], f2=r["params"][3], chi2_dof=r["chi2_dof"], hit_bound=r["hit_bound"]))
    syst["pointwise_zlow_multistart_check"] = dict(
        fin_cap=pw_fc,
        z_mid=dict(alpha_s=r_mid["params"][0], N_ch=r_mid["params"][1], f1=r_mid["params"][2], f2=r_mid["params"][3], chi2_dof=r_mid["chi2_dof"]),
    )

    print(f"  bin_avg vs z_mid vs z_low (dmw_2p, [0.80,0.9999]): bin_avg={r_avg['params'][0]:.4f} (N={r_avg['params'][1]:.4f}, χ²/d={r_avg['chi2_dof']:.4f}), z_mid={r_mid['params'][0]:.4f} (N={r_mid['params'][1]:.4f}, χ²/d={r_mid['chi2_dof']:.4f}), z_low={r_low['params'][0]:.4f} (N={r_low['params'][1]:.4f}, χ²/d={r_low['chi2_dof']:.4f})")
    print(f"  b_max sensitivity (bin_avg): {[(x['b_max_fac'], round(x['alpha_s'],4), round(x['chi2_dof'],4)) for x in syst['b_max']]}")
    print(f"  fin_cap sensitivity (bin_avg): {[(x['fin_cap'], round(x['alpha_s'],4), round(x['chi2_dof'],4)) for x in syst['fin_cap']]}")
    print(f"  fin_cap sensitivity (pointwise z_low, multi-start): {[(x['fin_cap'], round(x['alpha_s'],4), round(x['chi2_dof'],4)) for x in pw_fc]}")
    print(f"  order progression (NLL,NNLL,N3LL, bin_avg): {[(x['order'], round(x['alpha_s'],4), round(x['chi2_dof'],4)) for x in syst['orders']]}")

    # 4B. Exact 1D profile-likelihood Delta chi^2 = 1 intervals (captures boundary f1=0 and double-well asymmetry!)
    print("\n=== 4B. Exact 1D profile-likelihood Delta chi^2 = 1 intervals (bin-averaged) ===")
    profile_ci = {}
    for wname, zlo, zhi in [("chi_1.8_3.0", 0.6136, 0.9950), ("z_0.80_0.9999", 0.80, 0.9999)]:
        mask_p = (z_lo_all >= zlo) & (z_lo_all <= zhi)
        zl_p, zh_p, y_p, e_p = z_lo_all[mask_p], z_hi_all[mask_p], dat["val"][mask_p], dat["err"][mask_p]
        profile_ci[wname] = {}
        for mkey, np_m, bnds_rest, fg0 in [
            ("dmw_2p", "dmw", ((0.12, 0.28), (0.0, 4.0), (-0.5, 4.0)), None),
            ("dmw_cs_g0_0.9", "dmw_cs", ((0.12, 0.28), (0.0, 4.0), (-0.5, 4.0)), 0.9),
            ("linear_b", "linear", ((0.12, 0.28), (0.0, 5.0)), None),
        ]:
            best_f = fits_free[wname][mkey]
            c_min, al_opt = best_f["chi2"], best_f["params"][0]
            def min_chi2_at(al, _np_m=np_m, _br=bnds_rest, _fg0=fg0):
                def fn(q):
                    norm_q = q[0]
                    np_p = (q[1], q[2], _fg0) if _fg0 is not None else tuple(q[1:])
                    pred = norm_q * mo.eval_eec_bin_avg(zl_p, zh_p, al, "dmw_cs" if _fg0 is not None else _np_m, np_p)
                    if not np.all(np.isfinite(pred)):
                        return 1e12
                    r = (pred - y_p) / e_p
                    return float(np.sum(r * r))
                starts_p = [(0.195, 0.5), (0.195, 2.0), (0.195, 3.5)] if len(_br) == 2 else [(0.19, 0.01, 2.5), (0.193, 1.5, 1.2), (0.196, 3.0, 0.5)]
                bc = 1e18
                for st in starts_p:
                    res_p = optimize.minimize(fn, st, method="L-BFGS-B", bounds=_br, options={"ftol": 1e-13, "eps": 1e-5})
                    if res_p.fun < bc:
                        bc = res_p.fun
                return float(bc)
            grid_a = np.linspace(0.080, 0.145, 66)
            dvals = np.array([min_chi2_at(a) - c_min for a in grid_a])
            if dvals[0] <= 1.0:
                lo_ex, lo_b = 0.080, True
            else:
                il = int(np.where(dvals <= 1.0)[0][0])
                lo_ex, lo_b = float(optimize.brentq(lambda a: min_chi2_at(a) - c_min - 1.0, grid_a[il - 1], grid_a[il], xtol=1e-4)), False
            if dvals[-1] <= 1.0:
                hi_ex, hi_b = 0.145, True
            else:
                ih = int(np.where(dvals <= 1.0)[0][-1])
                hi_ex, hi_b = float(optimize.brentq(lambda a: min_chi2_at(a) - c_min - 1.0, grid_a[ih], grid_a[ih + 1], xtol=1e-4)), False
            profile_ci[wname][mkey] = dict(
                alpha_s=al_opt, gn_err=best_f["errors"][0], chi2_min=c_min,
                ci_lo=lo_ex, ci_hi=hi_ex, err_minus=al_opt - lo_ex, err_plus=hi_ex - al_opt,
                lo_bound=lo_b, hi_bound=hi_b,
            )
            print(f"  {wname:14s} {mkey:14s}: a_s={al_opt:.4f} (GN ±{best_f['errors'][0]:.4f}) | Δχ²=1: [{lo_ex:.4f}, {hi_ex:.4f}] (-{al_opt-lo_ex:.4f} / +{hi_ex-al_opt:.4f})")

    # 4C. Bin-selection sensitivity (z_mid mask vs z_low mask) & chi in [1.8, 3.0] systematics cross-check
    print("\n=== 4C. Bin-selection sensitivity (z_mid vs z_low mask) & chi in [1.8, 3.0] systematics ===")
    bin_mask_chk = {}
    for wname, zlo, zhi in windows:
        m_mid = (z_mid_all >= zlo) & (z_mid_all <= zhi)
        r_dmw_m = fit_eec(mo, z_lo_all[m_mid], dat["val"][m_mid], dat["err"][m_mid], "dmw",
                          dmw_init, dmw_bnds, free_norm=True, extra_inits=dmw_starts, z_hi=z_hi_all[m_mid])
        r_lin_m = fit_eec(mo, z_lo_all[m_mid], dat["val"][m_mid], dat["err"][m_mid], "linear",
                          (0.119, norm_ref, 0.8), ((0.080, 0.155), (0.12, 0.28), (0.0, 5.0)),
                          free_norm=True, extra_inits=make_extra_inits((0.119, norm_ref, 0.8), "linear_b"), z_hi=z_hi_all[m_mid])
        bin_mask_chk[wname] = dict(n_bins_zmid=int(m_mid.sum()), dmw_2p_alpha_s=r_dmw_m["params"][0], linear_b_alpha_s=r_lin_m["params"][0])
        print(f"  z_mid mask {wname:14s} (n={m_mid.sum():2d}): dmw_2p={r_dmw_m['params'][0]:.4f}, linear_b={r_lin_m['params'][0]:.4f}")

    mask_c = (z_lo_all >= 0.6136) & (z_lo_all <= 0.9950)
    chi_scales = []
    for mr, mq in [(1, 1), (0.5, 1), (2, 1), (1, 0.5), (1, 2), (0.5, 0.5), (2, 2)]:
        ms = ee.EECModel(Q=Q_MZ, order=3, mu_R_fac=mr, mu_Q_fac=mq, fin_cap=0.98)
        r = fit_eec(ms, z_lo_all[mask_c], dat["val"][mask_c], dat["err"][mask_c], "dmw",
                    dmw_init, dmw_bnds, free_norm=True, extra_inits=dmw_starts, z_hi=z_hi_all[mask_c])
        chi_scales.append(dict(mu_R=mr, mu_Q=mq, alpha_s=r["params"][0], f1=r["params"][2], chi2_dof=r["chi2_dof"], hit_bound=r["hit_bound"]))
    chi_fc = []
    for fc in [0.97, 0.98, 0.99]:
        ms = ee.EECModel(Q=Q_MZ, order=3, fin_cap=fc)
        r = fit_eec(ms, z_lo_all[mask_c], dat["val"][mask_c], dat["err"][mask_c], "dmw",
                    dmw_init, dmw_bnds, free_norm=True, extra_inits=dmw_starts, z_hi=z_hi_all[mask_c])
        chi_fc.append(dict(fin_cap=str(fc), alpha_s=r["params"][0], f1=r["params"][2], chi2_dof=r["chi2_dof"]))
    r_cmid = fit_eec(mo, z_mid_all[mask_c], dat["val"][mask_c], dat["err"][mask_c], "dmw", dmw_init, dmw_bnds, free_norm=True, extra_inits=dmw_starts)
    r_clow = fit_eec(mo, z_lo_all[mask_c], dat["val"][mask_c], dat["err"][mask_c], "dmw", dmw_init, dmw_bnds, free_norm=True, extra_inits=dmw_starts)
    syst["bin_mask_zmid_check"] = bin_mask_chk
    syst["chi_1.8_3.0_dmw_2p"] = dict(
        scales_7pt=chi_scales,
        fin_cap=chi_fc,
        z_pos=dict(bin_avg_alpha_s=fits_free["chi_1.8_3.0"]["dmw_2p"]["params"][0],
                   z_mid_alpha_s=r_cmid["params"][0], z_mid_N_ch=r_cmid["params"][1],
                   z_low_alpha_s=r_clow["params"][0], z_low_N_ch=r_clow["params"][1]),
    )
    print(f"  chi [1.8,3.0] dmw_2p: 7-pt=[{min(x['alpha_s'] for x in chi_scales):.4f}, {max(x['alpha_s'] for x in chi_scales):.4f}], fin_cap={[round(x['alpha_s'],4) for x in chi_fc]}, z_mid={r_cmid['params'][0]:.4f}, z_low={r_clow['params'][0]:.4f}")

    # 5. Numerical convergence table (Hankel/Bessel quadrature + bin-averaging convergence!)
    print("\n=== 5. Bessel/Hankel quadrature & bin-averaging convergence tables ===")
    z_conv = np.array([0.85, 0.95, 0.99, 0.998, 0.9995, 0.9999])
    q_ref = np.array([mo.eval_eec_quad(z, 0.119, "dmw_cs", (0.5, 0.4, 0.9), b_upper=30.0)[0] for z in z_conv])
    conv = []
    for bu, npan, ngl in [(10.0, 12, 16), (15.0, 18, 24), (20.0, 24, 32), (25.0, 36, 48), (30.0, 48, 64)]:
        mc = ee.EECModel(Q=Q_MZ, order=3, b_upper=bu, n_panels=npan, n_gl=ngl, fin_cap=0.98)
        v = mc.eval_eec(z_conv, 0.119, "dmw_cs", (0.5, 0.4, 0.9))
        mr = float(np.max(np.abs(v - q_ref) / np.maximum(1e-12, np.abs(q_ref))))
        conv.append(dict(b_upper=bu, n_panels=npan, n_gl=ngl, max_rel_err_vs_quad=mr))
        print(f"  b_upper={bu:4.1f}, panels={npan:2d}, GL={ngl:2d}: max rel vs quad = {mr:.2e}")

    m_bconv = (z_lo_all >= 0.6136) & (z_lo_all <= 0.99999)
    v_bref = mo.eval_eec_bin_avg_gl(z_lo_all[m_bconv], z_hi_all[m_bconv], 0.119, "dmw_cs", (0.5, 0.4, 0.9), n_gl=32)
    v_bex = mo.eval_eec_bin_avg(z_lo_all[m_bconv], z_hi_all[m_bconv], 0.119, "dmw_cs", (0.5, 0.4, 0.9), n_gl_fin=16)
    bin_conv = []
    for ngl in [4, 8, 16, 32]:
        v_b = mo.eval_eec_bin_avg_gl(z_lo_all[m_bconv], z_hi_all[m_bconv], 0.119, "dmw_cs", (0.5, 0.4, 0.9), n_gl=ngl)
        mr = float(np.max(np.abs(v_b - v_bref) / np.maximum(1e-12, np.abs(v_bref))))
        bin_conv.append(dict(method=f"split_gl_{ngl}", max_rel_err_vs_gl32=mr))
        print(f"  bin_avg split_GL({ngl:2d}) vs GL(32): max rel = {mr:.2e}")
    mr_ex = float(np.max(np.abs(v_bex - v_bref) / np.maximum(1e-12, np.abs(v_bref))))
    bin_conv.append(dict(method="exact_J1_plus_split_gl16", max_rel_err_vs_gl32=mr_ex))
    print(f"  bin_avg exact_J1+split_GL(16) vs GL(32): max rel = {mr_ex:.2e}")

    out = dict(
        meta=dict(
            data_url="https://raw.githubusercontent.com/Electron-Positron-Alliance/PhysicsEEJetEEC/main/data/points_Sept15th.txt",
            repo_commit="1c78078432ce2884bc83a2046f3ac37b396c516a",
            data_date="2026-09-15",
            n_bins_total=int(len(dat["val"])),
            grid_rel_check=dat["grid_rel_check"],
            integral_data=float(np.sum(dat["val"] * dat["dz"])),
            integral_5th=float(np.sum(th["central"] * dat["dz"])),
            norm_matched_5th=norm_ref,
            data_theory_comparison="bin_averaged_over_[z_low,z_high]",
            cross_check_5theory_comparison="pointwise_at_z_low_(matching_5theory_bands_tabulation)",
            note_single_energy="Single energy sqrt(s)=91.2 GeV cannot break the Collins-Soper Q-evolution degeneracy between (f1, f2) and g0; multi-energy data are required.",
            note_region="All Target B fits cover the back-to-back region (z from ~0.61 towards 1); the small-opening-angle (z -> 0) correlator is not studied.",
        ),
        cross_check_5theory=dict(
            fit_as_fixed_0118=xc_dmw,
            rms_rel_diff_pct=float(math.sqrt(np.mean(rel_xc**2)) * 100),
            max_abs_rel_diff_pct=float(np.max(np.abs(rel_xc)) * 100),
            frac_inside_band=float(in_band.mean()),
            pub_2603_params_norm=norm_pub,
            pub_2603_frac_inside_band=float(in_band_pub.mean()),
            sample_table=xchk_table,
            data_vs_fixed0118_chi=data_vs_fixed0118_chi,
        ),
        fits_free_norm=fits_free,
        fits_fixed_norm=fits_fixed,
        profile_chi2_intervals=profile_ci,
        systematics=syst,
        convergence=conv,
        bin_avg_convergence=bin_conv,
        elapsed_sec=time.time() - t0,
    )
    out_path = os.path.join(BASE_DIR, "outputs_target_b.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {out['elapsed_sec']:.1f}s. Saved {out_path}")


if __name__ == "__main__":
    main()
