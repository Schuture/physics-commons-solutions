#!/usr/bin/env python3
"""
Target B (Fresh Sep 2026 Public ALEPH EEC Data — PhysicsEEJetEEC/data/points_Sept15th.txt):
Quantify alpha_s(m_Z) vs non-perturbative power-correction degeneracy in back-to-back EEC
at sqrt(s) = 91.2 GeV (single energy!), cross-checked against EPA's published
5theory_bands_with_evo_omega1g_zstar004.txt (NNLL_col + NNLO_FO + N^4LL_b2b).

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
scale variation, b_max sensitivity, fin_cap sensitivity, rho=0 vs rho=0.5 adjacent-bin
correlation, and full Bessel/Hankel quadrature convergence table.

Note on scope: Single-energy (91.2 GeV) ALEPH data alone CANNOT break the Collins-Soper
Q-evolution degeneracy between f_1, f_2, and g_0; multi-energy data are required for that
(as in arXiv:2603.19162).
"""
import json
import math
import re
import sys
import time
import numpy as np
from scipy import optimize

sys.path.insert(0, "submission/PC-001497")
import eec_engine as ee

Q_MZ = 91.1876


def load_aleph_eec(path="submission/PC-001497/data/points_Sept15th.txt"):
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


def load_5theory_bands(path="submission/PC-001497/data/5theory_bands_with_evo_omega1g_zstar004.txt"):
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
            fixed_g0=None, rho=0.0, use_z_shift=False, extra_inits=None):
    cov = build_cov(err, rho=rho)
    cinv = np.linalg.inv(cov)
    n = len(y)

    def predict(p):
        al = p[0]
        if free_norm:
            norm = p[1]
            np_p = p[2:]
        else:
            norm = fixed_norm
            np_p = p[1:]
        if use_z_shift:
            return norm * model_obj.eval_eec_z_shift(z, al, np_p[0])
        if fixed_g0 is not None:
            return norm * model_obj.eval_eec(z, al, "dmw_cs", (np_p[0], np_p[1], fixed_g0))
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

    # Multi-start optimization for robustness against flat directions / double minima
    starts = [init] + (list(extra_inits) if extra_inits else [])
    best_p, best_c = None, float("inf")
    for st in starts:
        st_c = tuple(min(max(st[i], bounds[i][0] + 1e-6), bounds[i][1] - 1e-6) for i in range(len(st)))
        res1 = optimize.minimize(chi2, st_c, method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-5, "maxiter": 600})
        res2 = optimize.minimize(chi2, res1.x, method="L-BFGS-B", bounds=bounds, options={"ftol": 1e-11, "eps": 1e-5})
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


def main():
    t0 = time.time()
    dat = load_aleph_eec()
    th = load_5theory_bands()
    print(f"Loaded points_Sept15th.txt: {len(dat['val'])} bins [{dat['index'][0]}-{dat['index'][-1]}], grid rel check={dat['grid_rel_check']:.2e}")
    print(f"Integrated EEC over bins 17-183: data={float(np.sum(dat['val']*dat['dz'])):.5f}, 5theory={float(np.sum(th['central']*dat['dz'])):.5f}")
    # Note: ALEPH EEC is charged-track EEC; check integral of 2*EEC ~ 0.348 ~ (0.59)^2!

    # Note: evaluate theory at z_low (matching PhysicsEEJetEEC README & 5theory_bands!) AND check sensitivity to z_mid!
    z_eval = dat["z_low"]
    mo = ee.EECModel(Q=Q_MZ, order=3, fin_cap=0.98)

    # 1. Cross-check N^3LL+NNLO EECModel against 5theory_bands_with_evo_omega1g_zstar004.txt (alpha_s = 0.118 fixed!)
    print("\n=== 1. Cross-check EECModel (N^3LL+NNLO, a_s=0.118) vs 5theory_bands (NNLL_col+NNLO_FO+N^4LL_b2b) ===")
    m_xchk = (z_eval >= 0.6136) & (z_eval <= 0.9995)  # chi in [1.8, ~3.10]
    def xchk_fit(np_m, init, bnds, fixed_g0=None):
        f_r = fit_eec(mo, z_eval[m_xchk], th["central"][m_xchk], 0.02 * th["central"][m_xchk],
                      np_m, init, bnds, free_norm=True, fixed_g0=fixed_g0)
        return f_r
    # Fit with alpha_s pinned at 0.118
    xc_dmw = fit_eec(mo, z_eval[m_xchk], th["central"][m_xchk], 0.02 * th["central"][m_xchk],
                     "dmw", (0.118, 0.19, 0.45, 0.9), ((0.11799, 0.11801), (0.10, 0.30), (0.0, 3.0), (-0.5, 4.0)))
    norm_ref = xc_dmw["params"][1]
    pred_xc = norm_ref * mo.eval_eec(z_eval[m_xchk], 0.118, "dmw", tuple(xc_dmw["params"][2:]))
    in_band = (pred_xc >= th["lower"][m_xchk]) & (pred_xc <= th["upper"][m_xchk])
    rel_xc = (pred_xc - th["central"][m_xchk]) / th["central"][m_xchk]
    print(f"  a_s=0.118 fixed, z in [0.614, 0.9995] ({m_xchk.sum()} bins): N_ch={norm_ref:.5f}, f1={xc_dmw['params'][2]:.4f}, f2={xc_dmw['params'][3]:.4f}")
    print(f"  rms rel diff vs central = {math.sqrt(np.mean(rel_xc**2))*100:.2f}%, max |rel| = {np.max(np.abs(rel_xc))*100:.2f}%, frac inside [lower,upper] = {in_band.mean()*100:.1f}%")
    # Also check with 2603.19162 published params (a_s=0.1192, f1=1.0, f2=0.5, g0=0.9), fitting only N_ch:
    pred_pub_raw = mo.eval_eec(z_eval[m_xchk], 0.1192, "dmw_cs", (1.0, 0.5, 0.9))
    norm_pub = float(np.sum(pred_pub_raw * th["central"][m_xchk] / th["central"][m_xchk]**2) / np.sum((pred_pub_raw / th["central"][m_xchk])**2))
    pred_pub = norm_pub * pred_pub_raw
    in_band_pub = (pred_pub >= th["lower"][m_xchk]) & (pred_pub <= th["upper"][m_xchk])
    print(f"  2603.19162 params (0.1192, f1=1.0, f2=0.5, g0=0.9), N_ch={norm_pub:.5f}: rms rel={math.sqrt(np.mean(((pred_pub-th['central'][m_xchk])/th['central'][m_xchk])**2))*100:.2f}%, inside band={in_band_pub.mean()*100:.1f}%")

    # Record sample points of cross-check
    sample_idx = [np.argmin(np.abs(z_eval - zt)) for zt in [0.614, 0.75, 0.85, 0.92, 0.96, 0.985, 0.995, 0.998, 0.999, 0.9995, 0.9998]]
    xchk_table = []
    pred_all_xc = norm_ref * mo.eval_eec(z_eval, 0.118, "dmw", tuple(xc_dmw["params"][2:]))
    for i in sample_idx:
        xchk_table.append(dict(z=float(z_eval[i]), data=float(dat["val"][i]), th5_c=float(th["central"][i]),
                               th5_lo=float(th["lower"][i]), th5_hi=float(th["upper"][i]),
                               our_n3ll=float(pred_all_xc[i]),
                               inside=bool(th["lower"][i] <= pred_all_xc[i] <= th["upper"][i])))

    # 2. Check N_ch stability and fit windows approaching z -> 1!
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

    def make_extra_inits(init_p, mkey):
        # Provide low-alpha_s and high-alpha_s starts to escape double minima (esp. anom_q vs linear_b)
        if mkey in ("linear_b", "anom_q", "anom_b"):
            hi_np = 4.0 if mkey != "linear_b" else 2.5
            return [(0.098, init_p[1], hi_np), (0.130, init_p[1], 0.5)]
        if mkey in ("dmw_2p", "dmw_cs_g0_0.9", "anom_b_f2"):
            return [(0.102, init_p[1], 2.2) + init_p[3:], (0.128, init_p[1], 0.3) + init_p[3:]]
        if mkey == "dmw_cs_free":
            return [(0.105, init_p[1], 1.8, 0.5, 0.2), (0.128, init_p[1], 0.2, 1.2, 0.5)]
        return []

    print("\n=== 2. Fits to ALEPH Sep 2026 EEC (points_Sept15th.txt) across windows (free N_ch, rho=0) ===")
    fits_free = {}
    for wname, zlo, zhi in windows:
        mask = (z_eval >= zlo) & (z_eval <= zhi)
        print(f"\n  --- Window {wname}: [{zlo}, {zhi}] ({mask.sum()} bins) ---")
        fits_free[wname] = {}
        for mkey, np_m, init_p, bnds, fg0, uzs in model_specs:
            r = fit_eec(mo, z_eval[mask], dat["val"][mask], dat["err"][mask], np_m,
                        init_p, bnds, free_norm=True, fixed_g0=fg0, rho=0.0, use_z_shift=uzs,
                        extra_inits=make_extra_inits(init_p, mkey))
            fits_free[wname][mkey] = r
            p0, e0 = r["params"][0], r["errors"][0]
            pn, en = r["params"][1], r["errors"][1]
            rest = ", ".join(f"{v:.3f}±{e:.3f}" for v, e in zip(r["params"][2:], r["errors"][2:]))
            corr_a_np = r["corr"][0][2] if len(r["params"]) > 2 else 0.0
            bf = " [BND]" if r["hit_bound"] else ""
            print(f"    {mkey:15s}: a_s={p0:.4f}±{e0:.4f}, N={pn:.4f}±{en:.4f}, NP=[{rest}] | ρ(a_s,p1)={corr_a_np:+.3f}, c_eig_min={r['corr_min_eig']:.2e}, χ²/dof={r['chi2_dof']:.3f}{bf}")

    # 3. Also run fixed N_ch = norm_ref on key windows (showing how fixing N_ch changes alpha_s & NP error/correlation!)
    print(f"\n=== 3. Fixed N_ch = {norm_ref:.5f} comparison on z in [0.614, 0.995] and [0.80, 0.9999] ===")
    fits_fixed = {}
    for wname, zlo, zhi in [("chi_1.8_3.0", 0.6136, 0.9950), ("z_0.80_0.9999", 0.80, 0.9999)]:
        mask = (z_eval >= zlo) & (z_eval <= zhi)
        fits_fixed[wname] = {}
        for mkey, np_m, init_p, bnds, fg0, uzs in model_specs:
            init_f = (init_p[0],) + init_p[2:]
            bnds_f = (bnds[0],) + bnds[2:]
            ex_f = [(e[0],) + e[2:] for e in make_extra_inits(init_p, mkey)]
            r = fit_eec(mo, z_eval[mask], dat["val"][mask], dat["err"][mask], np_m,
                        init_f, bnds_f, free_norm=False, fixed_norm=norm_ref, fixed_g0=fg0, rho=0.0, use_z_shift=uzs, extra_inits=ex_f)
            fits_fixed[wname][mkey] = r
            r5 = fit_eec(mo, z_eval[mask], dat["val"][mask], dat["err"][mask], np_m,
                         tuple(r["params"]), bnds_f, free_norm=False, fixed_norm=norm_ref, fixed_g0=fg0, rho=0.5, use_z_shift=uzs, extra_inits=ex_f)
            fits_fixed[wname][mkey + "_rho05"] = r5
            p0, e0 = r["params"][0], r["errors"][0]
            corr_a_np = r["corr"][0][1] if len(r["params"]) > 1 else 0.0
            bf = " [BND]" if r["hit_bound"] else ""
            print(f"  {wname:14s} {mkey:15s}: a_s={p0:.4f}±{e0:.4f} (ρ=0.5: {r5['params'][0]:.4f}, χ²/d={r5['chi2_dof']:.3f}), ρ(a_s,p1)={corr_a_np:+.3f}, c_eig_min={r['corr_min_eig']:.2e}, χ²/d={r['chi2_dof']:.3f}{bf}")

    # 4. Systematics scan on chi in [1.8, 3.0] & z in [0.80, 0.9999] with dmw_2p (fixed N_ch & free N_ch)
    print("\n=== 4. Theory systematics: 7-pt (mu_R, mu_Q), b_max, fin_cap, z_low vs z_mid, order ===")
    mask_s = (z_eval >= 0.80) & (z_eval <= 0.9999)
    syst = {"scales_7pt": [], "b_max": [], "fin_cap": [], "orders": [], "z_pos": []}
    for mr, mq in [(1, 1), (0.5, 1), (2, 1), (1, 0.5), (1, 2), (0.5, 0.5), (2, 2)]:
        ms = ee.EECModel(Q=Q_MZ, order=3, mu_R_fac=mr, mu_Q_fac=mq, fin_cap=0.98)
        r = fit_eec(ms, z_eval[mask_s], dat["val"][mask_s], dat["err"][mask_s], "dmw",
                    (0.119, norm_ref, 0.6, 0.5), ((0.080, 0.155), (0.12, 0.28), (0.0, 4.0), (-0.5, 4.0)), free_norm=True,
                    extra_inits=[(0.105, norm_ref, 2.0, 0.8), (0.128, norm_ref, 0.3, 1.5)])
        syst["scales_7pt"].append(dict(mu_R=mr, mu_Q=mq, alpha_s=r["params"][0], f1=r["params"][2], f2=r["params"][3], chi2_dof=r["chi2_dof"], hit_bound=r["hit_bound"]))
        print(f"  scale ({mr},{mq}): a_s={r['params'][0]:.4f}, f1={r['params'][2]:.3f}, f2={r['params'][3]:.3f}, χ²/dof={r['chi2_dof']:.3f}{' [BND]' if r['hit_bound'] else ''}")
    as_vals = [x["alpha_s"] for x in syst["scales_7pt"]]
    print(f"  7-pt envelope: [{min(as_vals):.4f}, {max(as_vals):.4f}] (half-width={0.5*(max(as_vals)-min(as_vals)):.4f})")

    for bm_fac in [0.5, 1.0, 2.0]:
        ms = ee.EECModel(Q=Q_MZ, order=3, b_max=bm_fac * ee.B0_CONST, fin_cap=0.98)
        r = fit_eec(ms, z_eval[mask_s], dat["val"][mask_s], dat["err"][mask_s], "dmw",
                    (0.119, norm_ref, 0.6, 0.5), ((0.095, 0.145), (0.12, 0.28), (0.0, 3.0), (-0.5, 4.0)), free_norm=True)
        syst["b_max"].append(dict(b_max_fac=bm_fac, alpha_s=r["params"][0], f1=r["params"][2], f2=r["params"][3], chi2_dof=r["chi2_dof"]))
    for fc in [None, 0.97, 0.98, 0.99]:
        if fc is None:
            ms = ee.EECModel(Q=Q_MZ, order=3, include_fin=False)
        else:
            ms = ee.EECModel(Q=Q_MZ, order=3, include_fin=True, fin_cap=fc)
        r = fit_eec(ms, z_eval[mask_s], dat["val"][mask_s], dat["err"][mask_s], "dmw",
                    (0.119, norm_ref, 0.6, 0.5), ((0.095, 0.145), (0.12, 0.28), (0.0, 3.0), (-0.5, 4.0)), free_norm=True)
        syst["fin_cap"].append(dict(fin_cap=str(fc), alpha_s=r["params"][0], chi2_dof=r["chi2_dof"]))
    for ord_k in [1, 2, 3]:
        ms = ee.EECModel(Q=Q_MZ, order=ord_k, fin_cap=0.98)
        r = fit_eec(ms, z_eval[mask_s], dat["val"][mask_s], dat["err"][mask_s], "dmw",
                    (0.119, norm_ref, 0.6, 0.5), ((0.095, 0.145), (0.12, 0.28), (0.0, 3.0), (-0.5, 4.0)), free_norm=True)
        syst["orders"].append(dict(order=ord_k, alpha_s=r["params"][0], chi2_dof=r["chi2_dof"]))
    # Check z_low vs z_mid (bin-center sensitivity!)
    r_mid = fit_eec(mo, dat["z_mid"][mask_s], dat["val"][mask_s], dat["err"][mask_s], "dmw",
                    (0.119, norm_ref, 0.6, 0.5), ((0.095, 0.145), (0.12, 0.28), (0.0, 3.0), (-0.5, 4.0)), free_norm=True)
    syst["z_pos"] = dict(z_mid_alpha_s=r_mid["params"][0], z_low_alpha_s=fits_free["z_0.80_0.9999"]["dmw_2p"]["params"][0],
                         z_mid_chi2_dof=r_mid["chi2_dof"])
    print(f"  z_low vs z_mid (dmw_2p, [0.80,0.9999]): z_low={syst['z_pos']['z_low_alpha_s']:.4f}, z_mid={syst['z_pos']['z_mid_alpha_s']:.4f}")
    print(f"  b_max sensitivity: {[(x['b_max_fac'], round(x['alpha_s'],4)) for x in syst['b_max']]}")
    print(f"  fin_cap sensitivity: {[(x['fin_cap'], round(x['alpha_s'],4)) for x in syst['fin_cap']]}")
    print(f"  order progression (NLL,NNLL,N3LL): {[(x['order'], round(x['alpha_s'],4), round(x['chi2_dof'],3)) for x in syst['orders']]}")

    # 5. Numerical convergence table (Hankel/Bessel quadrature + one refinement beyond default!)
    print("\n=== 5. Bessel/Hankel quadrature convergence table ===")
    z_conv = np.array([0.85, 0.95, 0.99, 0.998, 0.9995, 0.9999])
    q_ref = np.array([mo.eval_eec_quad(z, 0.119, "dmw_cs", (0.5, 0.4, 0.9), b_upper=30.0)[0] for z in z_conv])
    conv = []
    for bu, npan, ngl in [(10.0, 12, 16), (15.0, 18, 24), (20.0, 24, 32), (25.0, 36, 48), (30.0, 48, 64)]:
        mc = ee.EECModel(Q=Q_MZ, order=3, b_upper=bu, n_panels=npan, n_gl=ngl, fin_cap=0.98)
        v = mc.eval_eec(z_conv, 0.119, "dmw_cs", (0.5, 0.4, 0.9))
        mr = float(np.max(np.abs(v - q_ref) / np.maximum(1e-12, np.abs(q_ref))))
        conv.append(dict(b_upper=bu, n_panels=npan, n_gl=ngl, max_rel_err_vs_quad=mr))
        print(f"  b_upper={bu:4.1f}, panels={npan:2d}, GL={ngl:2d}: max rel vs quad = {mr:.2e}")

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
            note_single_energy="Single energy sqrt(s)=91.2 GeV cannot break the Collins-Soper Q-evolution degeneracy between (f1, f2) and g0; multi-energy data are required.",
        ),
        cross_check_5theory=dict(
            fit_as_fixed_0118=xc_dmw,
            rms_rel_diff_pct=float(math.sqrt(np.mean(rel_xc**2)) * 100),
            max_abs_rel_diff_pct=float(np.max(np.abs(rel_xc)) * 100),
            frac_inside_band=float(in_band.mean()),
            pub_2603_params_norm=norm_pub,
            pub_2603_frac_inside_band=float(in_band_pub.mean()),
            sample_table=xchk_table,
        ),
        fits_free_norm=fits_free,
        fits_fixed_norm=fits_fixed,
        systematics=syst,
        convergence=conv,
        elapsed_sec=time.time() - t0,
    )
    with open("submission/PC-001497/outputs_target_b.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {out['elapsed_sec']:.1f}s. Saved submission/PC-001497/outputs_target_b.json")


if __name__ == "__main__":
    main()
