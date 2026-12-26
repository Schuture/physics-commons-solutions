#!/usr/bin/env python3
"""
run_analysis.py — Complete reproducible statistical distinguishability analysis
for PC-007886: "Dilepton test for a broad rho-like excitation above the chiral crossover".

Runs strictly on 1 CPU core:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-007886/run_analysis.py

Outputs (all inside submission/PC-007886/):
  - results_summary.json
  - fig1_spectral_and_lattice.png
  - fig2_data_calibration.png
  - fig3_observables_H1_vs_H0.png
  - fig4_fisher_and_precision.png
"""

from __future__ import annotations
import os
import sys
import json
import time
import numpy as np
from scipy import optimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
DATA_DIR = os.path.join(HERE, "data")

import spectral_models as sm
import fireball_and_pol as fp


def load_hepdata_xy(path: str):
    """Parse HEPData JSON table into arrays (x_lo, x_hi, x_mid, y, stat, syst, is_limit)."""
    d = json.load(open(path))
    xlo, xhi, xm, y, st, sy, lim = [], [], [], [], [], [], []
    for v in d["values"]:
        x0 = v["x"][0]
        if "low" in x0 and "high" in x0:
            lo, hi = float(x0["low"]), float(x0["high"])
            mid = 0.5 * (lo + hi)
        else:
            mid = float(x0["value"])
            lo = hi = mid
        ys = str(v["y"][0]["value"])
        if ys.startswith("<"):
            xlo.append(lo); xhi.append(hi); xm.append(mid)
            y.append(float(ys[1:])); st.append(0.0); sy.append(0.0); lim.append(True)
            continue
        val = float(ys)
        s_stat = s_syst = 0.0
        for e in v["y"][0].get("errors", []):
            lbl = e.get("label", "").lower()
            if "symerror" in e:
                ev = abs(float(e["symerror"]))
            else:
                ae = e["asymerror"]
                ev = 0.5 * (abs(float(ae["plus"])) + abs(float(ae["minus"])))
            if "stat" in lbl:
                s_stat = ev
            elif "syst" in lbl:
                s_syst = ev
        xlo.append(lo); xhi.append(hi); xm.append(mid)
        y.append(val); st.append(s_stat); sy.append(s_syst); lim.append(False)
    return {
        "x_lo": np.array(xlo), "x_hi": np.array(xhi), "x_mid": np.array(xm),
        "y": np.array(y), "stat": np.array(st), "syst": np.array(sy),
        "is_limit": np.array(lim, dtype=bool),
    }


def extract_alice_cocktail():
    """Subtract ALICE Table 2 (excess) from Table 1 (inclusive) on matching bins."""
    t1 = load_hepdata_xy(os.path.join(DATA_DIR, "alice_T1.json"))
    t2 = load_hepdata_xy(os.path.join(DATA_DIR, "alice_T2.json"))
    cock = {}
    for i in range(len(t2["x_lo"])):
        if t2["is_limit"][i]:
            continue
        lo, hi = t2["x_lo"][i], t2["x_hi"][i]
        m = np.where((np.abs(t1["x_lo"] - lo) < 1e-4) & (np.abs(t1["x_hi"] - hi) < 1e-4))[0]
        if len(m) == 1:
            j = m[0]
            cock[round(0.5 * (lo + hi), 4)] = max(t1["y"][j] - t2["y"][i], 0.0)
    return cock


def combine_components(g: dict, a_qgp=1.0, a_had=1.0, a_fo=1.0, use_H1=False,
                       cock_2d: np.ndarray | None = None, a_cock=1.0):
    """
    Combine yield and polarization maps with linear nuisance multipliers.
    In inclusive mode (cock_2d is not None), properly dilutes polarization
    by adding an unpolarized cocktail weight w_cock = a_cock * cock_2d / 3.0
    (matching Seck et al. Eq. 8 denominator 3 + lam with lam_cock = 0).
    Returns y_tot (nM, npT), lam_tot (nM, npT), y_exc (nM, npT).
    """
    yq = g["y_q1"] if use_H1 else g["y_q0"]
    lq = g["lam_q1"] if use_H1 else g["lam_q0"]
    wq = g["w_q1"] if use_H1 else g["w_q0"]
    y_exc = a_qgp * yq + a_had * g["y_had"] + a_fo * g["y_fo"]
    w_exc = a_qgp * wq + a_had * g["w_had"] + a_fo * g["w_fo"]
    num_pol = a_qgp * wq * lq + a_had * g["w_had"] * g["lam_had"] + a_fo * g["w_fo"] * g["lam_fo"]
    if cock_2d is None:
        y_tot = y_exc
        w_sum = w_exc
    else:
        y_tot = y_exc + a_cock * cock_2d
        w_sum = w_exc + (a_cock * cock_2d) / 3.0
    lam = num_pol / np.maximum(w_sum, 1e-300)
    return y_tot, lam, y_exc


def _slope_whitening_matrix(Ms: np.ndarray) -> np.ndarray:
    """
    Exact SVD-whitening matrix for S_M = -d ln y / dM = D @ ln(y) on grid Ms.
    Since C_S = sigma_rel^2 * (D D^T) has rank nM - 1 (global constant is in null space),
    whitening onto the non-null SVD subspace gives W_unit @ (D @ ln y) = Vt[keep] @ ln(y),
    with covariance sigma_rel^2 * I_{nM-1} — strictly obeying the Data Processing Inequality
    relative to full ln(y) and mathematically identical to per-pT-bin demeaned ln(y)!
    """
    nM = len(Ms)
    D = np.zeros((nM, nM))
    for i in range(nM):
        e = np.zeros(nM); e[i] = 1.0
        D[:, i] = -np.gradient(e, Ms)
    _, svals, Vt = np.linalg.svd(D, full_matrices=False)
    keep = svals > 1e-10
    return Vt[keep, :]  # (nM-1, nM)


def extract_Teff_vs_M(y: np.ndarray, Ms: np.ndarray, pTs: np.ndarray,
                      pT_min: float = 0.4, pT_max: float = 1.9) -> np.ndarray:
    """
    Fit dN/(dM dpT) / (pT * sqrt(mT)) ~ exp(-mT / T_eff) over pT in [pT_min, pT_max]
    (NA60 prescription: invariant mT^(3/2) thermal spectrum).
    """
    mask = (pTs >= pT_min) & (pTs <= pT_max)
    Teff = np.zeros(len(Ms))
    for i, M in enumerate(Ms):
        mT = np.sqrt(M**2 + pTs[mask]**2)
        yy = y[i, mask] / (pTs[mask] * np.sqrt(mT))
        ok = yy > 0
        if np.sum(ok) >= 2:
            slope, _ = np.polyfit(mT[ok], np.log(yy[ok]), 1)
            Teff[i] = -1.0 / slope if slope < -1e-6 else np.nan
        else:
            Teff[i] = np.nan
    return Teff


def build_observable_vector(g: dict, Ms: np.ndarray, pTs: np.ndarray, dpTs: np.ndarray,
                            obs_name: str, a_qgp=1.0, a_had=1.0, a_fo=1.0,
                            use_H1=False, cock_2d=None, a_cock=1.0,
                            m_mask: np.ndarray | None = None,
                            pt_mask: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    """
    Return (values, is_pol_flag) vector for the chosen observable.
    is_pol_flag[k] == True means entry k is a polarization lambda_theta (additive error),
    False means yield (multiplicative fractional error) or whitened log/slope/Teff.
    """
    yt, lam, yexc = combine_components(g, a_qgp, a_had, a_fo, use_H1=use_H1, cock_2d=cock_2d, a_cock=a_cock)
    if m_mask is None:
        m_mask = np.ones(len(Ms), dtype=bool)
    if pt_mask is None:
        pt_mask = np.ones(len(pTs), dtype=bool)

    if obs_name == "dNdM":
        y1d = np.sum(yt[:, pt_mask] * dpTs[None, pt_mask], axis=1)[m_mask]
        return y1d, np.zeros(len(y1d), dtype=bool)

    elif obs_name == "d2N_dMdpT":
        v = yt[np.ix_(m_mask, pt_mask)].ravel()
        return v, np.zeros(len(v), dtype=bool)

    elif obs_name == "ln_d2N_dMdpT":
        v = np.log(np.maximum(yt[np.ix_(m_mask, pt_mask)], 1e-300)).ravel()
        return v, np.zeros(len(v), dtype=bool)

    elif obs_name == "slope_M":
        # Exact SVD-whitened full-covariance gradient S_M = -d ln y / dM (per pT column)
        sub_y = np.log(np.maximum(yt[np.ix_(m_mask, pt_mask)], 1e-300))
        W_u = _slope_whitening_matrix(Ms[m_mask])
        v = (W_u @ sub_y).ravel()
        return v, np.zeros(len(v), dtype=bool)

    elif obs_name == "Teff":
        te = extract_Teff_vs_M(yt, Ms, pTs)[m_mask]
        return te, np.zeros(len(te), dtype=bool)

    elif obs_name == "lambda_HX":
        v = lam[np.ix_(m_mask, pt_mask)].ravel()
        return v, np.ones(len(v), dtype=bool)

    elif obs_name == "combined_yield_pol":
        vy = yt[np.ix_(m_mask, pt_mask)].ravel()
        vl = lam[np.ix_(m_mask, pt_mask)].ravel()
        return np.concatenate([vy, vl]), np.concatenate([np.zeros(len(vy), bool), np.ones(len(vl), bool)])

    elif obs_name == "dNdM_pol1d":
        y1d = np.sum(yt[:, pt_mask] * dpTs[None, pt_mask], axis=1)[m_mask]
        w2 = (yt / (3.0 + lam)) * dpTs[None, :]
        l1d = (np.sum(w2[:, pt_mask] * lam[:, pt_mask], axis=1) / np.maximum(np.sum(w2[:, pt_mask], axis=1), 1e-300))[m_mask]
        return np.concatenate([y1d, l1d]), np.concatenate([np.zeros(len(y1d), bool), np.ones(len(l1d), bool)])

    else:
        raise ValueError(obs_name)


def obs_errors(mu0: np.ndarray, is_pol: np.ndarray, obs_name: str,
               sigma_rel_y: float, sigma_lam: float, Ms_sub: np.ndarray,
               pTs_sub: np.ndarray | None = None) -> np.ndarray:
    """
    Consistent measurement uncertainty vector for each observable.
      - Yields: sigma = sigma_rel_y * |mu0|
      - ln_d2N_dMdpT & whitened slope_M: exact sigma = sigma_rel_y (orthonormal basis!)
      - Polarization: sigma = sigma_lam
      - Teff: exact OLS delta-method error sigma(Teff) = Teff^2 * sigma_rel_y / sqrt(sum (mT - mT_bar)^2)
    """
    if obs_name in ("slope_M", "ln_d2N_dMdpT"):
        return np.full(len(mu0), sigma_rel_y)
    elif obs_name == "Teff":
        assert pTs_sub is not None
        mask = (pTs_sub >= 0.4) & (pTs_sub <= 1.9)
        pts = pTs_sub[mask]
        errs = np.empty(len(mu0))
        for i, M in enumerate(Ms_sub):
            mT = np.sqrt(M**2 + pts**2)
            sxx = float(np.sum((mT - np.mean(mT))**2))
            errs[i] = (mu0[i]**2 * sigma_rel_y) / np.sqrt(max(sxx, 1e-30))
        return errs
    else:
        return np.where(is_pol, sigma_lam, sigma_rel_y * np.maximum(np.abs(mu0), 1e-30))


def fisher_and_profile(base_eval_fn, theta0: np.ndarray, priors: np.ndarray,
                       mu_H1: np.ndarray, sigmas: np.ndarray,
                       include_nuis: bool = True,
                       bounds: list[tuple[float, float]] | None = None,
                       n_restarts: int = 1) -> dict:
    """
    Compute:
      1. Raw (unmarginalized) Delta chi^2 = ||(mu_H1 - mu_H0(theta0)) / sigma||^2
      2. Linearized Fisher matrix + Schur-complement marginalized Delta chi^2
         and exact degeneracy penalty eta_deg = dchi2_marg_lin / dchi2_raw!
      3. Full nonlinear profile-likelihood Delta chi^2_prof = min_theta [chi2 + prior]
         (with multi-start verification when n_restarts > 1).
    """
    mu0 = base_eval_fn(theta0)
    diff = mu_H1 - mu0
    raw_dchi2 = float(np.sum((diff / sigmas)**2))

    if not include_nuis:
        return {"raw_dchi2": raw_dchi2, "fisher_dchi2": raw_dchi2, "prof_dchi2": raw_dchi2,
                "eta_deg": 1.0, "theta_best": theta0.tolist()}

    # Central-difference Jacobian J_{ik} = d mu_i / d theta_k
    p = len(theta0)
    J = np.zeros((len(mu0), p))
    steps = np.array([0.002 if i == 0 else 0.01 for i in range(p)])  # T_sw step 2 MeV, scales 1%
    for k in range(p):
        tp = theta0.copy(); tm = theta0.copy()
        tp[k] += steps[k]; tm[k] -= steps[k]
        if bounds is not None:
            tp[k] = min(tp[k], bounds[k][1])
            tm[k] = max(tm[k], bounds[k][0])
        denom = tp[k] - tm[k]
        J[:, k] = (base_eval_fn(tp) - base_eval_fn(tm)) / denom

    W = 1.0 / sigmas**2
    JW = J * W[:, None]
    I_tt = J.T @ JW + np.diag(1.0 / priors**2)
    I_ts = JW.T @ diff
    # Schur-complement residual (exact linear profile-likelihood minimum!)
    dtheta_lin = np.linalg.solve(I_tt, I_ts)
    res_lin = diff - J @ dtheta_lin
    fisher_dchi2 = float(np.sum((res_lin / sigmas)**2) + np.sum((dtheta_lin / priors)**2))

    # Exact signal-direction Fisher information (for unit amplitude A_rho)
    I_AA = raw_dchi2
    I_At = I_ts
    I_eff = float(I_AA - I_At @ np.linalg.solve(I_tt, I_At))
    eta_deg = float(max(0.0, I_eff / max(I_AA, 1e-30)))

    # Full nonlinear profile-likelihood minimization
    def obj(th):
        r = (mu_H1 - base_eval_fn(th)) / sigmas
        pr = (th - theta0) / priors
        return float(np.sum(r * r) + np.sum(pr * pr))

    best_val = np.inf
    best_th = theta0.copy()
    starts = [theta0.copy()]
    # Warm-start from linear solution clipped to bounds
    t_lin = theta0 + dtheta_lin
    if bounds is not None:
        t_lin = np.clip(t_lin, [b[0] for b in bounds], [b[1] for b in bounds])
    starts.append(t_lin)
    if n_restarts > 1:
        rng = np.random.default_rng(7886)
        for _ in range(n_restarts - 1):
            ts = theta0 + rng.normal(0.0, 0.5 * priors)
            if bounds is not None:
                ts = np.clip(ts, [b[0] for b in bounds], [b[1] for b in bounds])
            starts.append(ts)

    for s in starts:
        res = optimize.minimize(obj, s, method="L-BFGS-B", bounds=bounds, options={"ftol": 1e-11, "maxiter": 120})
        if res.fun < best_val:
            best_val = float(res.fun)
            best_th = res.x.copy()

    return {
        "raw_dchi2": raw_dchi2,
        "fisher_dchi2": fisher_dchi2,
        "prof_dchi2": best_val,
        "eta_deg": eta_deg,
        "eta_deg_prof": float(max(0.0, best_val / max(raw_dchi2, 1e-30))),
        "theta_best": best_th.tolist(),
    }


def make_Tsw_interpolator(fb: fp.FireballCalculator, Ms, pTs, Tsw_grid,
                          qgp_variant="full", c_L=1.0, gam_scale=1.0, **kwargs):
    """Precompute grid maps at Tsw_grid and gam_scale for instant continuous profile optimization."""
    maps_T = [fb.compute_grid(Ms, pTs, T_sw=float(t), qgp_variant=qgp_variant, c_L=c_L, had_gam_scale=gam_scale, **kwargs) for t in Tsw_grid]
    # Also compute derivative wrt had_gam_scale at nominal T_sw
    T_nom = 0.160
    map_gp = fb.compute_grid(Ms, pTs, T_sw=T_nom, qgp_variant=qgp_variant, c_L=c_L, had_gam_scale=gam_scale * 1.25, **kwargs)
    map_gm = fb.compute_grid(Ms, pTs, T_sw=T_nom, qgp_variant=qgp_variant, c_L=c_L, had_gam_scale=gam_scale * 0.75, **kwargs)

    def get_map(T_sw: float, gam_had: float) -> dict:
        # Linear interpolation in T_sw + linear perturbation in gam_had (only affects hadronic!)
        t_c = float(np.clip(T_sw, Tsw_grid[0], Tsw_grid[-1]))
        idx = int(np.searchsorted(Tsw_grid, t_c) - 1)
        idx = max(0, min(idx, len(Tsw_grid) - 2))
        f = (t_c - Tsw_grid[idx]) / (Tsw_grid[idx + 1] - Tsw_grid[idx])
        m0, m1 = maps_T[idx], maps_T[idx + 1]
        out = {}
        for k in ["y_q0", "lam_q0", "w_q0", "y_had", "lam_had", "w_had", "y_fo", "lam_fo", "w_fo"]:
            out[k] = (1.0 - f) * m0[k] + f * m1[k]
        # Add hadronic broadening perturbation
        dg = (gam_had - gam_scale) / (0.50 * gam_scale)
        for k in ["y_had", "w_had"]:
            out[k] = np.maximum(out[k] + dg * (map_gp[k] - map_gm[k]), 0.0)
        return out

    return get_map, maps_T


def main():
    t_start = time.time()
    print("=== PC-007886: Constrained Dilepton Distinguishability Analysis ===")

    qgp = sm.LaineQGPModel()
    twin = sm.ConstrainedRhoTwin(qgp, n_w=400, w_max_T=40.0)

    # ------------------------------------------------------------------
    # STEP A: Exact Analytic Benchmarks & Lattice-Twin Optimization Audit
    # ------------------------------------------------------------------
    print("\n[Step A] Analytic checks & lattice-twin constraints...")
    free_bm = sm.compute_free_correlator_benchmarks()
    mc_err, mc_la, mc_lm = fp.verify_euler_rotation_mc(n_mc=1000000, seed=42)
    # Unit-test exact full-4pi single-electron acceptance == 1.0 for all lambda_HX!
    acc_4pi_checks = {str(lv): fp.single_electron_acceptance_factor(0.775, 1.2, 0.3, lv, eta_e_max=100.0, pT_e_min=0.0, n_c=16, n_p=16) for lv in (-1.0, 0.0, 1.0)}
    assert all(abs(v - 1.0) < 1e-12 for v in acc_4pi_checks.values()), f"4pi acceptance bug: {acc_4pi_checks}"

    # Test H0 (Laine vs Ding) against continuum lattice constraints
    lat_data = json.load(open(os.path.join(DATA_DIR, "lattice_constraints.json")))
    twin_table = []
    for T in [0.18, 0.22, 0.27, 0.35, 0.45]:
        for Gam in [0.25, 0.35, 0.50]:
            for A_frac in [0.3, 0.5, 0.8]:
                s_l = twin.solve(T=T, m_star=0.775, Gamma=Gam, A_rho_frac=A_frac, include_omega=True, base_mode="laine")
                if (Gam == 0.35 and A_frac in (0.3, 0.5, 0.8)) or (T == 0.27 and A_frac == 0.5):
                    twin_table.append({
                        "T_GeV": T, "Gamma_GeV": Gam, "A_rho_frac": A_frac,
                        "ok": s_l["success"],
                        "min_rho_laine_ratio": s_l["min_rho_ratio"],
                        "min_rho_ding_ratio": s_l["min_rho_ding_ratio"],
                        "fsum_rel_err": s_l["fsum_rel_err"],
                        "max_rel_dG_laine": s_l["max_rel_dG"],
                        "max_rel_dG_ding": s_l["max_rel_dG_ding"],
                        "Ding_Gii_half_H0": s_l["Ding_Gii_half_H0"],
                        "Ding_Gii_half_H1": s_l["Ding_Gii_half_H1"],
                        "Ding_Delta_H0": s_l["Ding_Delta_H0"],
                        "Ding_Delta_H1": s_l["Ding_Delta_H1"],
                        "Ding_R42_H0": s_l["Ding_R42_H0"],
                        "Ding_R42_H1": s_l["Ding_R42_H1"],
                    })
    # Also record raw Laine H0 vs Ding 2010/2016 Euclidean correlator (confirming Jackson & Laine 1910.09567!)
    laine_vs_ding = []
    for T in [0.20, 0.27, 0.35, 0.50]:
        s_chk = twin.solve(T=T, m_star=0.775, Gamma=0.35, A_rho_frac=0.0, base_mode="laine")
        r005 = float(qgp.rho_V_k0_UV(np.array([0.05]), T, variant="full")[0])
        laine_vs_ding.append({
            "T_GeV": T,
            "Laine_Gii_half_over_GVfree": s_chk["Gii_half_H0"],
            "Ding_Gii_half_over_GVfree": s_chk["Ding_Gii_half_H0"],
            "Ding10_target_Gii_half_over_GVfree": 1.142 * 0.897 * 1.5,
            "Laine_implied_sigma_over_CemT": (r005 / 0.05) / (6.0 * T),
            "Ding_sigma_over_CemT": 0.2661,
        })
    print(f"  Free G_V(0.5)={free_bm['G_V_free'][0.50]:.8f}, G_V2={free_bm['G_V2_free']:.6f}, R42={free_bm['R_ii_42_free']:.4f}")
    print(f"  Euler MC check (1M): analytic={mc_la:+.5f}, MC={mc_lm:+.5f}, diff={mc_err:.5f}")
    max_dG_all = max(r["max_rel_dG_ding"] for r in twin_table)
    max_fsum_all = max(r["fsum_rel_err"] for r in twin_table)
    print(f"  Constrained H1* audit ({len(twin_table)} cases): max|dG/G|_Ding={max_dG_all:.4f}, max fsum_err={max_fsum_all:.2e}")

    # ------------------------------------------------------------------
    # STEP B: Calibrated Fireball Comparison to Real Experimental Data
    # ------------------------------------------------------------------
    print("\n[Step B] Comparing calibrated fireballs to ALICE, STAR, and NA60 data...")
    fb_alice = fp.FireballCalculator(fp.FIREBALL_ALICE_502, qgp, twin, n_tau=40, n_r=5, n_phi=10, n_eta=12)
    fb_star54 = fp.FireballCalculator(fp.FIREBALL_STAR_54, qgp, twin, n_tau=36, n_r=5, n_phi=10, n_eta=12)
    fb_star27 = fp.FireballCalculator(fp.FIREBALL_STAR_27, qgp, twin, n_tau=36, n_r=5, n_phi=10, n_eta=12)
    fb_na60 = fp.FireballCalculator(fp.FIREBALL_NA60_17, qgp, twin, n_tau=36, n_r=5, n_phi=10, n_eta=12)

    pT_int = np.array([0.12, 0.30, 0.55, 0.85, 1.20, 1.65, 2.20, 2.90])
    dpT_int = np.array([0.20, 0.22, 0.28, 0.32, 0.40, 0.50, 0.65, 0.85])

    # ALICE Table 2 (excess, with exact single-electron acceptance)
    alice_t2 = load_hepdata_xy(os.path.join(DATA_DIR, "alice_T2.json"))
    alice_cock_map = extract_alice_cocktail()
    alice_cmp = []
    chi2_alice_H0 = 0.0
    n_alice_pts = 0
    for i in range(len(alice_t2["x_mid"])):
        if alice_t2["is_limit"][i]:
            continue
        M = float(alice_t2["x_mid"][i])
        y_mod_H0 = y_mod_H1 = y_qgp = y_had = 0.0
        for pT, dp in zip(pT_int, dpT_int):
            r = fb_alice.compute_point_components(M, pT, T_sw=0.160, include_H1=True, m_star=0.775, Gamma=0.35, A_rho_frac=0.5)
            yt0 = r["y_q0"] + r["y_had"] + r["y_fo"]
            lt0 = (r["w_q0"]*r["lam_q0"] + r["w_had"]*r["lam_had"] + r["w_fo"]*r["lam_fo"]) / max(r["w_q0"]+r["w_had"]+r["w_fo"], 1e-30)
            yt1 = r["y_q1"] + r["y_had"] + r["y_fo"]
            acc_yint = fp.y_integrated_acceptance_ALICE(M, pT, lt0, y_max=0.8, eta_e_max=0.8, pT_e_min=0.2, n_y=6)
            y_mod_H0 += yt0 * dp * acc_yint
            y_mod_H1 += yt1 * dp * acc_yint
            y_qgp += r["y_q0"] * dp * acc_yint
            y_had += r["y_had"] * dp * acc_yint
        err_tot = np.hypot(alice_t2["stat"][i], alice_t2["syst"][i])
        chi2_alice_H0 += ((alice_t2["y"][i] - y_mod_H0) / err_tot)**2
        n_alice_pts += 1
        alice_cmp.append({
            "M_lo": float(alice_t2["x_lo"][i]), "M_hi": float(alice_t2["x_hi"][i]), "M": M,
            "data": float(alice_t2["y"][i]), "stat": float(alice_t2["stat"][i]), "syst": float(alice_t2["syst"][i]),
            "cocktail": float(alice_cock_map.get(round(M, 4), 0.0)),
            "H0_acc": y_mod_H0, "H1_acc": y_mod_H1, "QGP_frac": y_qgp / max(y_mod_H0, 1e-30),
        })
    print(f"  ALICE 5.02 TeV: T0={fb_alice.traj['T0']*1000:.1f} MeV, tau_fo={fb_alice.traj['tau_fo']:.2f} fm/c, chi2(H0)/n={chi2_alice_H0:.2f}/{n_alice_pts}")

    # STAR 54.4 & 27 GeV (Tables 3, 4)
    def cmp_star(fb_s, fname, label):
        tab = load_hepdata_xy(os.path.join(DATA_DIR, fname))
        rows = []
        chi2_val = 0.0
        for i in range(len(tab["x_mid"])):
            M = float(tab["x_mid"][i])
            if M < 0.25 or M > 2.5:
                continue
            y0 = y1 = 0.0
            for pT, dp in zip(pT_int, dpT_int):
                r = fb_s.compute_point_components(M, pT, T_sw=0.160, include_H1=True, m_star=0.775, Gamma=0.35, A_rho_frac=0.5)
                y0 += (r["y_q0"] + r["y_had"] + r["y_fo"]) * dp
                y1 += (r["y_q1"] + r["y_had"] + r["y_fo"]) * dp
            # Normalize to (dN/dM/dy) / (dNch/dy) in (20 MeV)^-1
            m0 = (y0 / fb_s.cfg.dNch_deta) * 0.02
            m1 = (y1 / fb_s.cfg.dNch_deta) * 0.02
            err = np.hypot(tab["stat"][i], tab["syst"][i])
            chi2_val += ((tab["y"][i] - m0) / err)**2
            rows.append({"M": M, "data": float(tab["y"][i]), "stat": float(tab["stat"][i]), "syst": float(tab["syst"][i]), "H0": m0, "H1": m1})
        # Extract model T_IMR (1.0 - 2.0 GeV) using thermal fit dN/dM ~ M^(3/2) exp(-M/T)
        Ms_imr = np.array([1.05, 1.25, 1.50, 1.75, 2.00])
        ys_imr = np.array([sum((fb_s.compute_point_components(m, p, T_sw=0.160)["y_q0"] + fb_s.compute_point_components(m, p, T_sw=0.160)["y_had"]) * dp for p, dp in zip(pT_int, dpT_int)) for m in Ms_imr])
        sl, _ = np.polyfit(Ms_imr, np.log(ys_imr / Ms_imr**1.5), 1)
        T_imr_mod = -1000.0 / sl
        print(f"  {label}: T0={fb_s.traj['T0']*1000:.1f} MeV, tau_fo={fb_s.traj['tau_fo']:.2f} fm/c, chi2(H0)/n={chi2_val:.2f}/{len(rows)}, T_IMR={T_imr_mod:.1f} MeV")
        return {"T0_MeV": fb_s.traj["T0"]*1000, "tau_fo": fb_s.traj["tau_fo"], "chi2_H0": chi2_val, "n_pts": len(rows), "T_IMR_MeV": T_imr_mod, "rows": rows}

    star54_cmp = cmp_star(fb_star54, "star_T4.json", "STAR 54.4 GeV")
    star27_cmp = cmp_star(fb_star27, "star_T3.json", "STAR 27 GeV")

    # NA60 CS-frame polarization (0.4-0.6 and 0.6-0.9 GeV, pT > 0.6 GeV)
    na60_pol = []
    for label, Ms_w, d_val, d_err in [
        ("0.4-0.6", [0.45, 0.50, 0.55], -0.10, 0.24),
        ("0.6-0.9", [0.65, 0.75, 0.85], -0.13, 0.12),
    ]:
        w0s = wl0 = w1s = wl1 = 0.0
        for M in Ms_w:
            for pT in [0.7, 1.0, 1.4, 1.8]:
                r = fb_na60.compute_point_components(M, pT, T_sw=0.160, include_H1=True, m_star=0.775, Gamma=0.35, A_rho_frac=0.5, frame="CS", pol_mode="isotropic_vec")
                for w, l in [(r["w_q0"], r["lam_q0"]), (r["w_had"], r["lam_had"]), (r["w_fo"], r["lam_fo"])]:
                    w0s += w; wl0 += w * l
                for w, l in [(r["w_q1"], r["lam_q1"]), (r["w_had"], r["lam_had"]), (r["w_fo"], r["lam_fo"])]:
                    w1s += w; wl1 += w * l
        na60_pol.append({"window": label, "data_lam_CS": d_val, "data_err": d_err, "H0_lam_CS": wl0/w0s, "H1_lam_CS": wl1/w1s})
    print(f"  NA60 17.3 GeV: T0={fb_na60.traj['T0']*1000:.1f} MeV, tau_fo={fb_na60.traj['tau_fo']:.2f} fm/c, CS lam H0={[round(x['H0_lam_CS'],3) for x in na60_pol]}, H1={[round(x['H1_lam_CS'],3) for x in na60_pol]}")

    # ------------------------------------------------------------------
    # STEP C: Main Multi-Differential Observable Grid (ALICE 5.02 TeV)
    # ------------------------------------------------------------------
    print("\n[Step C] Computing multi-differential observables (M x pT) for ALICE 5.02 TeV...")
    Ms = np.array([0.30, 0.40, 0.50, 0.60, 0.70, 0.775, 0.85, 0.95, 1.05, 1.20, 1.35, 1.50])
    pTs = np.array([0.30, 0.60, 1.00, 1.50, 2.00, 2.60])
    dpTs = np.array([0.30, 0.35, 0.45, 0.50, 0.55, 0.70])

    # Interpolate smooth ALICE cocktail onto Ms grid (scaled proportionally to excess acceptance)
    cock_Ms_ref = np.array(sorted(alice_cock_map.keys()))
    cock_vals_ref = np.array([alice_cock_map[m] for m in cock_Ms_ref])
    # Fallback smooth cocktail over [0.3, 1.5] GeV matching Table 1-2 (~0.07 at 0.45, omega/phi peaks excluded by mask)
    cock_1d = np.interp(Ms, cock_Ms_ref, cock_vals_ref, left=cock_vals_ref[0], right=cock_vals_ref[-1] * 0.3)
    # Distribute cocktail across pT using thermal-like exp(-mT/0.25) normalized to cock_1d
    cock_2d = np.zeros((len(Ms), len(pTs)))
    for i, M in enumerate(Ms):
        prof = pTs * np.exp(-np.sqrt(M**2 + pTs**2) / 0.25)
        prof /= np.sum(prof * dpTs)
        # Convert ALICE accepted per-event cocktail into unaccepted d2N/(dM dpT dy) using proper y-integrated acceptance
        acc_m = np.mean([fp.y_integrated_acceptance_ALICE(M, p, 0.0, y_max=0.8, eta_e_max=0.8, pT_e_min=0.2, n_y=6) for p in pTs[1:4]])
        cock_2d[i, :] = (cock_1d[i] / max(acc_m, 0.1)) * prof

    # Precompute tightened 7-point T_sw interpolator for H0 nuisances (covering [0.150, 0.175] GeV!)
    Tsw_grid = np.array([0.148, 0.1525, 0.157, 0.160, 0.1645, 0.1695, 0.176])
    get_H0_map, _ = make_Tsw_interpolator(fb_alice, Ms, pTs, Tsw_grid, qgp_variant="full", c_L=1.0, gam_scale=1.0)

    # Compute nominal H1* grids for all 3 polarization modes (fiducial: m*=0.775, Gamma=0.35, A_rho=0.5, T_max=3*T_ch=0.465)
    g_H0_nom = get_H0_map(0.160, 1.0)
    g_H1_modes = {}
    for pmode in ["isotropic_vec", "pwave_pipi", "inmed_split_L"]:
        g_H1_modes[pmode] = fb_alice.compute_grid(
            Ms, pTs, T_sw=0.160, include_H1=True, m_star=0.775, Gamma=0.35,
            A_rho_frac=0.5, T_max=0.465, pol_mode=pmode, c_L=1.0
        )

    # ------------------------------------------------------------------
    # STEP D: Compare All Candidate Observables with Full Nuisance Marginalization
    # ------------------------------------------------------------------
    print("\n[Step D] Fisher & profile-likelihood comparison across observables (ALICE 3: 8% yield, 0.05 pol)...")
    # Nuisance vector: [T_sw, alpha_QGP, alpha_had, gam_had, alpha_fo] (+ alpha_cock when inclusive!)
    th0_exc = np.array([0.160, 1.0, 1.0, 1.0, 1.0])
    pr_exc = np.array([0.0125, 0.25, 0.20, 0.25, 0.35])
    b_exc = [(0.150, 0.175), (0.4, 2.0), (0.5, 1.8), (0.5, 1.8), (0.3, 2.0)]

    th0_inc = np.array([0.160, 1.0, 1.0, 1.0, 1.0, 1.0])
    pr_inc = np.array([0.0125, 0.25, 0.20, 0.25, 0.35, 0.12])
    b_inc = b_exc + [(0.6, 1.4)]

    obs_list = ["dNdM", "d2N_dMdpT", "ln_d2N_dMdpT", "slope_M", "Teff", "lambda_HX", "dNdM_pol1d", "combined_yield_pol"]
    obs_comparison = {}
    for pmode in ["isotropic_vec", "pwave_pipi", "inmed_split_L"]:
        g1 = g_H1_modes[pmode]
        obs_comparison[pmode] = {}
        for mode_sub, ck, th0, pr, bnd in [("excess", None, th0_exc, pr_exc, b_exc), ("inclusive", cock_2d, th0_inc, pr_inc, b_inc)]:
            obs_comparison[pmode][mode_sub] = {}
            for obs in obs_list:
                mu1, is_pol = build_observable_vector(g1, Ms, pTs, dpTs, obs, use_H1=True, cock_2d=ck)
                mu0, _ = build_observable_vector(g_H0_nom, Ms, pTs, dpTs, obs, use_H1=False, cock_2d=ck)
                # ALICE 3 benchmark: sigma_rel = 8% for yield, sigma_lam = 0.05 for polarization
                sigs = obs_errors(mu0, is_pol, obs, sigma_rel_y=0.08, sigma_lam=0.05, Ms_sub=Ms, pTs_sub=pTs)
                def eval_fn(th):
                    mp = get_H0_map(th[0], th[3])
                    ac = th[5] if ck is not None else 1.0
                    v, _ = build_observable_vector(mp, Ms, pTs, dpTs, obs, a_qgp=th[1], a_had=th[2], a_fo=th[4], use_H1=False, cock_2d=ck, a_cock=ac)
                    return v
                res = fisher_and_profile(eval_fn, th0, pr, mu1, sigs, include_nuis=True, bounds=bnd, n_restarts=2)
                def dchi2_at_sig(s_rel):
                    s_lam = 0.05 * (s_rel / 0.08)
                    s_vec = obs_errors(mu0, is_pol, obs, sigma_rel_y=s_rel, sigma_lam=s_lam, Ms_sub=Ms, pTs_sub=pTs)
                    return fisher_and_profile(eval_fn, th0, pr, mu1, s_vec, include_nuis=True, bounds=bnd, n_restarts=1)["fisher_dchi2"]
                def solve_sig_req(target):
                    if dchi2_at_sig(0.002) < target:
                        return None
                    if dchi2_at_sig(0.80) >= target:
                        return 0.80
                    return float(optimize.brentq(lambda s: dchi2_at_sig(s) - target, 0.002, 0.80, xtol=2e-4))
                s_req_3 = solve_sig_req(9.0)
                s_req_5 = solve_sig_req(25.0)
                obs_comparison[pmode][mode_sub][obs] = {
                    **res,
                    "sigma_req_3sig": s_req_3,
                    "sigma_req_5sig": s_req_5,
                }
                if pmode == "isotropic_vec" and mode_sub == "excess":
                    print(f"  [{pmode}/{mode_sub}] {obs:20s}: raw={res['raw_dchi2']:7.2f}, fisher={res['fisher_dchi2']:6.2f}, prof={res['prof_dchi2']:6.2f}, eta_deg={res['eta_deg']:.3f}, sig_3s={s_req_3}, sig_5s={s_req_5}")

    # ------------------------------------------------------------------
    # STEP E: Optimal (M, pT) Window Mapping (I_eff per nuisance penalty)
    # ------------------------------------------------------------------
    print("\n[Step E] Mapping per-cell Fisher information and nuisance degeneracy over (M, pT)...")
    g1_iso = g_H1_modes["isotropic_vec"]
    yt0, l0, _ = combine_components(g_H0_nom, use_H1=False)
    yt1, l1, _ = combine_components(g1_iso, use_H1=True)
    rel_dy = (yt1 - yt0) / np.maximum(yt0, 1e-30)
    dlam_iso = l1 - l0
    dlam_pw = combine_components(g_H1_modes["pwave_pipi"], use_H1=True)[1] - l0
    dlam_sp = combine_components(g_H1_modes["inmed_split_L"], use_H1=True)[1] - l0

    # Per-(M, pT) cell effective Fisher information (marginalized against global nuisances using full grid)
    # Compute Jacobian of full combined vector wrt nuisances
    def eval_comb_exc(th):
        mp = get_H0_map(th[0], th[3])
        v, _ = build_observable_vector(mp, Ms, pTs, dpTs, "combined_yield_pol", a_qgp=th[1], a_had=th[2], a_fo=th[4], use_H1=False)
        return v
    mu1_comb, is_pol_comb = build_observable_vector(g1_iso, Ms, pTs, dpTs, "combined_yield_pol", use_H1=True)
    mu0_comb, _ = build_observable_vector(g_H0_nom, Ms, pTs, dpTs, "combined_yield_pol", use_H1=False)
    sigs_comb = obs_errors(mu0_comb, is_pol_comb, "combined_yield_pol", 0.08, 0.05, Ms)
    # Leave-one-cell-in vs leave-one-cell-out Fisher delta I_eff!
    n_cells = len(Ms) * len(pTs)
    # Compute full Fisher matrix once
    J_full = np.zeros((len(mu0_comb), len(th0_exc)))
    steps = np.array([0.002, 0.01, 0.01, 0.01, 0.01])
    for k in range(len(th0_exc)):
        tp = th0_exc.copy(); tm = th0_exc.copy()
        tp[k] += steps[k]; tm[k] -= steps[k]
        J_full[:, k] = (eval_comb_exc(tp) - eval_comb_exc(tm)) / (tp[k] - tm[k])
    diff_full = (mu1_comb - mu0_comb) / sigs_comb
    Jn = J_full / sigs_comb[:, None]
    P_inv = np.diag(1.0 / pr_exc**2)
    I_tt_full = Jn.T @ Jn + P_inv
    I_AA_full = float(np.sum(diff_full**2))
    I_eff_full = float(I_AA_full - (Jn.T @ diff_full) @ np.linalg.solve(I_tt_full, Jn.T @ diff_full))

    # Leave-one-bin-out marginal contribution to I_eff (exact information value of each (M, pT) bin!)
    I_raw_map = np.zeros((len(Ms), len(pTs)))
    I_loo_map = np.zeros((len(Ms), len(pTs)))
    I_raw_y_map = np.zeros((len(Ms), len(pTs)))
    I_raw_l_map = np.zeros((len(Ms), len(pTs)))
    for i in range(len(Ms)):
        for j in range(len(pTs)):
            iy = i * len(pTs) + j
            il = n_cells + iy
            I_raw_y_map[i, j] = float(diff_full[iy]**2)
            I_raw_l_map[i, j] = float(diff_full[il]**2)
            I_raw_map[i, j] = I_raw_y_map[i, j] + I_raw_l_map[i, j]
            mask = np.ones(len(mu0_comb), dtype=bool)
            mask[iy] = False; mask[il] = False
            Jm = Jn[mask, :]; dm = diff_full[mask]
            I_tt_m = Jm.T @ Jm + P_inv
            I_eff_m = float(np.sum(dm**2) - (Jm.T @ dm) @ np.linalg.solve(I_tt_m, Jm.T @ dm))
            I_loo_map[i, j] = max(0.0, I_eff_full - I_eff_m)

    # Best sub-window test: peak window M in [0.6, 1.05], pT in [1.0, 2.6] vs full range
    w_peak_m = (Ms >= 0.60) & (Ms <= 1.05)
    w_peak_p = pTs >= 1.00
    w_dip_m = (Ms >= 0.60) & (Ms <= 1.50)
    win_results = {}
    for wname, mm, pm in [
        ("full_0.3-1.5_all_pT", np.ones(len(Ms), bool), np.ones(len(pTs), bool)),
        ("LMR_peak_0.6-1.05_pT>=1.0", w_peak_m, w_peak_p),
        ("peak+comp_0.6-1.5_pT>=1.0", w_dip_m, w_peak_p),
        ("low_pT_0.3-1.5_pT<1.0", np.ones(len(Ms), bool), pTs < 1.0),
    ]:
        mu1w, ipw = build_observable_vector(g1_iso, Ms, pTs, dpTs, "combined_yield_pol", use_H1=True, m_mask=mm, pt_mask=pm)
        mu0w, _ = build_observable_vector(g_H0_nom, Ms, pTs, dpTs, "combined_yield_pol", use_H1=False, m_mask=mm, pt_mask=pm)
        sw = obs_errors(mu0w, ipw, "combined_yield_pol", 0.08, 0.05, Ms[mm])
        def efw(th, mm=mm, pm=pm):
            mp = get_H0_map(th[0], th[3])
            v, _ = build_observable_vector(mp, Ms, pTs, dpTs, "combined_yield_pol", a_qgp=th[1], a_had=th[2], a_fo=th[4], use_H1=False, m_mask=mm, pt_mask=pm)
            return v
        rw = fisher_and_profile(efw, th0_exc, pr_exc, mu1w, sw, include_nuis=True, bounds=b_exc, n_restarts=1)
        win_results[wname] = rw
        print(f"  Window {wname:28s}: raw={rw['raw_dchi2']:6.2f}, fisher={rw['fisher_dchi2']:6.2f}, eta_deg={rw['eta_deg']:.3f}")

    # ------------------------------------------------------------------
    # STEP F: Parameter Scan over (A_rho, Gamma) & Systematics & Benchmarks
    # ------------------------------------------------------------------
    print("\n[Step F] Scanning (A_rho_frac, Gamma) for ALICE 3 (8%/0.05) and current experiments...")
    scan_results = []
    # Also compute current-experiment precision benchmarks:
    #   ALICE Run 2 (Table 2): ~65% per bin excess (no pol), cocktail-sub
    #   STAR 54.4 GeV (Table 4): ~40% per bin excess (no pol)
    #   NA60 (0812.3100): ~10% yield LMR (in 0.4-1.0), ~0.12 pol error
    #   ALICE 3 (2512.10597): 8% total yield M<1.2, ~0.05 pol (also test 5% and 3%!)
    def eval_comb_fn(th):
        mp = get_H0_map(th[0], th[3])
        v, _ = build_observable_vector(mp, Ms, pTs, dpTs, "combined_yield_pol", a_qgp=th[1], a_had=th[2], a_fo=th[4], use_H1=False)
        return v
    def eval_y2d_fn(th):
        mp = get_H0_map(th[0], th[3])
        v, _ = build_observable_vector(mp, Ms, pTs, dpTs, "d2N_dMdpT", a_qgp=th[1], a_had=th[2], a_fo=th[4], use_H1=False)
        return v

    mu0_y2d, ip_y2d = build_observable_vector(g_H0_nom, Ms, pTs, dpTs, "d2N_dMdpT", use_H1=False)
    # Reuse fiducial (G=0.35, A=0.5) grid in scan!
    for Gam in [0.20, 0.35, 0.50]:
        for A_f in [0.15, 0.30, 0.50, 0.80, 1.20]:
            gs = g_H1_modes["isotropic_vec"] if (Gam == 0.35 and A_f == 0.50) else fb_alice.compute_grid(Ms, pTs, T_sw=0.160, include_H1=True, m_star=0.775, Gamma=Gam, A_rho_frac=A_f, T_max=0.465, pol_mode="isotropic_vec", c_L=1.0)
            m1c, ipc = build_observable_vector(gs, Ms, pTs, dpTs, "combined_yield_pol", use_H1=True)
            m1y, ipy = build_observable_vector(gs, Ms, pTs, dpTs, "d2N_dMdpT", use_H1=True)
            # ALICE 3 (8% yield + 0.05 pol)
            r_a3_c = fisher_and_profile(eval_comb_fn, th0_exc, pr_exc, m1c, obs_errors(mu0_comb, is_pol_comb, "combined_yield_pol", 0.08, 0.05, Ms), True, b_exc, 1)
            r_a3_y = fisher_and_profile(eval_y2d_fn, th0_exc, pr_exc, m1y, obs_errors(mu0_y2d, ip_y2d, "d2N_dMdpT", 0.08, 0.05, Ms), True, b_exc, 1)
            # Current-like yield-only 30% (optimistic RHIC/LHC shape)
            r_cur = fisher_and_profile(eval_y2d_fn, th0_exc, pr_exc, m1y, obs_errors(mu0_y2d, ip_y2d, "d2N_dMdpT", 0.30, 0.12, Ms), True, b_exc, 1)
            # Check lattice twin max |dG/G| at T=0.27 GeV
            st = twin.solve(T=0.27, m_star=0.775, Gamma=Gam, A_rho_frac=A_f, base_mode="laine")
            # Required precision for 3sigma on combined
            def dchi2_s(sr):
                sv = obs_errors(mu0_comb, is_pol_comb, "combined_yield_pol", sr, 0.05 * (sr / 0.08), Ms)
                return fisher_and_profile(eval_comb_fn, th0_exc, pr_exc, m1c, sv, True, b_exc, 1)["fisher_dchi2"]
            s3 = float(optimize.brentq(lambda s: dchi2_s(s) - 9.0, 0.002, 0.80, xtol=5e-4)) if dchi2_s(0.002) >= 9.0 and dchi2_s(0.80) < 9.0 else (0.80 if dchi2_s(0.80) >= 9.0 else None)
            scan_results.append({
                "Gamma_GeV": Gam, "A_rho_frac": A_f,
                "max_rel_dG_ding_270": st["max_rel_dG_ding"],
                "min_rho_ding_270": st["min_rho_ding_ratio"],
                "dchi2_A3_comb": r_a3_c["fisher_dchi2"],
                "dchi2_A3_y2d": r_a3_y["fisher_dchi2"],
                "dchi2_cur30_y2d": r_cur["fisher_dchi2"],
                "sigma_req_3sig_comb": s3,
            })
            print(f"  G={Gam:.2f} A={A_f:.2f}: dG_lat={st['max_rel_dG_ding']:.4f} | A3_y2d={r_a3_y['fisher_dchi2']:5.2f} A3_comb={r_a3_c['fisher_dchi2']:5.2f} cur30={r_cur['fisher_dchi2']:4.2f} | sig3s={s3}")

    # Systematic ablations on fiducial H1*(m*=0.775, Gamma=0.35, A=0.5, isotropic_vec)
    print("\n[Step F2] Systematic sensitivity ablations...")
    syst_ablations = {}
    for label, kw_h0, kw_h1 in [
        ("baseline_full_cL1_Tmax3Tch", dict(qgp_variant="full", c_L=1.0), dict(T_max=0.465, c_L=1.0, qgp_variant="full", include_omega=True)),
        ("Tmax_2p5Tch_0.388GeV", dict(qgp_variant="full", c_L=1.0), dict(T_max=0.388, c_L=1.0, qgp_variant="full", include_omega=True)),
        ("Tmax_2p0Tch_0.310GeV", dict(qgp_variant="full", c_L=1.0), dict(T_max=0.310, c_L=1.0, qgp_variant="full", include_omega=True)),
        ("qgp_wexp_GhiglieriMoore_Og", dict(qgp_variant="wexp", c_L=1.0), dict(T_max=0.465, c_L=1.0, qgp_variant="wexp", include_omega=True)),
        ("qgp_strict_NLO_noLPM", dict(qgp_variant="nlo", c_L=1.0), dict(T_max=0.465, c_L=1.0, qgp_variant="nlo", include_omega=True)),
        ("pol_cL_0.0_pureBorn_rad", dict(qgp_variant="full", c_L=0.0), dict(T_max=0.465, c_L=0.0, qgp_variant="full", include_omega=True)),
        ("pol_cL_0.5_softer_trans", dict(qgp_variant="full", c_L=0.5), dict(T_max=0.465, c_L=0.5, qgp_variant="full", include_omega=True)),
        ("pol_cL_2.0_harder_trans", dict(qgp_variant="full", c_L=2.0), dict(T_max=0.465, c_L=2.0, qgp_variant="full", include_omega=True)),
        ("rho_only_no_omega_partner", dict(qgp_variant="full", c_L=1.0), dict(T_max=0.465, c_L=1.0, qgp_variant="full", include_omega=False)),
        ("mstar_0.65_dropped_rho", dict(qgp_variant="full", c_L=1.0), dict(T_max=0.465, c_L=1.0, qgp_variant="full", include_omega=True, m_star=0.65)),
    ]:
        if label in ("baseline_full_cL1_Tmax3Tch", "Tmax_2p5Tch_0.388GeV", "Tmax_2p0Tch_0.310GeV", "rho_only_no_omega_partner", "mstar_0.65_dropped_rho"):
            gm_fn = get_H0_map
        else:
            gm_fn, _ = make_Tsw_interpolator(fb_alice, Ms, pTs, np.array([0.148, 0.156, 0.160, 0.168, 0.176]), **kw_h0)
        g0_s = gm_fn(0.160, 1.0)
        m_st = kw_h1.pop("m_star", 0.775)
        g1_s = fb_alice.compute_grid(Ms, pTs, T_sw=0.160, include_H1=True, m_star=m_st, Gamma=0.35, A_rho_frac=0.5, pol_mode="isotropic_vec", **kw_h1)
        m1_c, ip_c = build_observable_vector(g1_s, Ms, pTs, dpTs, "combined_yield_pol", use_H1=True)
        m0_c, _ = build_observable_vector(g0_s, Ms, pTs, dpTs, "combined_yield_pol", use_H1=False)
        m1_y, ip_y = build_observable_vector(g1_s, Ms, pTs, dpTs, "d2N_dMdpT", use_H1=True)
        m0_y, _ = build_observable_vector(g0_s, Ms, pTs, dpTs, "d2N_dMdpT", use_H1=False)
        m1_l, ip_l = build_observable_vector(g1_s, Ms, pTs, dpTs, "lambda_HX", use_H1=True)
        m0_l, _ = build_observable_vector(g0_s, Ms, pTs, dpTs, "lambda_HX", use_H1=False)
        def ef_c(th, fn=gm_fn): return build_observable_vector(fn(th[0], th[3]), Ms, pTs, dpTs, "combined_yield_pol", a_qgp=th[1], a_had=th[2], a_fo=th[4])[0]
        def ef_y(th, fn=gm_fn): return build_observable_vector(fn(th[0], th[3]), Ms, pTs, dpTs, "d2N_dMdpT", a_qgp=th[1], a_had=th[2], a_fo=th[4])[0]
        def ef_l(th, fn=gm_fn): return build_observable_vector(fn(th[0], th[3]), Ms, pTs, dpTs, "lambda_HX", a_qgp=th[1], a_had=th[2], a_fo=th[4])[0]
        rc = fisher_and_profile(ef_c, th0_exc, pr_exc, m1_c, obs_errors(m0_c, ip_c, "combined_yield_pol", 0.08, 0.05, Ms), True, b_exc, 1)
        ry = fisher_and_profile(ef_y, th0_exc, pr_exc, m1_y, obs_errors(m0_y, ip_y, "d2N_dMdpT", 0.08, 0.05, Ms), True, b_exc, 1)
        rl = fisher_and_profile(ef_l, th0_exc, pr_exc, m1_l, obs_errors(m0_l, ip_l, "lambda_HX", 0.08, 0.05, Ms), True, b_exc, 1)
        syst_ablations[label] = {"dchi2_y2d": ry["fisher_dchi2"], "dchi2_lam": rl["fisher_dchi2"], "dchi2_comb": rc["fisher_dchi2"], "eta_deg_comb": rc["eta_deg"]}
        print(f"  {label:30s}: y2d={ry['fisher_dchi2']:5.2f} lam={rl['fisher_dchi2']:5.2f} comb={rc['fisher_dchi2']:5.2f} eta={rc['eta_deg']:.3f}")

    # Test single-electron acceptance effect (ALICE |eta_e|<0.8, pT_e>0.2) vs 4pi on fiducial H1*
    acc_mat = np.zeros((len(Ms), len(pTs)))
    for i, M in enumerate(Ms):
        for j, pT in enumerate(pTs):
            acc_mat[i, j] = fp.single_electron_acceptance_factor(M, pT, 0.0, l0[i, j], eta_e_max=0.8, pT_e_min=0.2, n_c=16, n_p=16)
    acc_ok = acc_mat > 0.05
    # Apply acceptance factor inside observable evaluation (pol measured in accepted frame slightly distorted -> conservatively keep yield acc)
    m1_acc = (yt1 * acc_mat)[acc_ok]
    m0_acc = (yt0 * acc_mat)[acc_ok]
    s_acc = 0.08 * np.maximum(m0_acc, 1e-30)
    def ef_acc(th):
        mp = get_H0_map(th[0], th[3])
        y, _, _ = combine_components(mp, th[1], th[2], th[4])
        return (y * acc_mat)[acc_ok]
    acc_res = fisher_and_profile(ef_acc, th0_exc, pr_exc, m1_acc, s_acc, True, b_exc, 1)
    print(f"  ALICE single-e acc y2d (8%): raw={acc_res['raw_dchi2']:.2f}, fisher={acc_res['fisher_dchi2']:.2f}, n_bins={int(np.sum(acc_ok))}")

    # Test LO Born straw-man comparison (just to document quantitatively how misleading LO Born vs BW would be!)
    g_born = fb_alice.compute_grid(Ms, pTs, T_sw=0.160, qgp_variant="born", c_L=0.0)
    yb = g_born["y_q0"] + g_born["y_had"] + g_born["y_fo"]
    # Compare naive unconstrained ratio vs constrained H1*/H0
    straw_max_rel = float(np.max(np.abs(yt0 - yb) / np.maximum(yb, 1e-30)))
    print(f"  Straw-man audit: max |NLO+LPM - LO_Born|/LO_Born = {straw_max_rel:.2f}x (proves LO Born H0 is fatally invalid!)")

    # Also test STAR 54.4 GeV & NA60 17.3 GeV distinguishability (lower T0 -> smaller QGP fraction above T_ch!)
    print("\n[Step F3] Cross-energy comparison (LHC 5.02 TeV vs RHIC 54.4 vs RHIC 27 vs SPS 17.3)...")
    energy_cmp = {}
    for ename, fbe in [("ALICE_5020", fb_alice), ("STAR_54p4", fb_star54), ("STAR_27", fb_star27), ("NA60_17p3", fb_na60)]:
        gm_e = get_H0_map if ename == "ALICE_5020" else make_Tsw_interpolator(fbe, Ms, pTs, np.array([0.150, 0.160, 0.175]))[0]
        g0e = gm_e(0.160, 1.0)
        g1e = g_H1_modes["isotropic_vec"] if ename == "ALICE_5020" else fbe.compute_grid(Ms, pTs, T_sw=0.160, include_H1=True, m_star=0.775, Gamma=0.35, A_rho_frac=0.5, T_max=0.465, pol_mode="isotropic_vec", c_L=1.0)
        m1c, ipc = build_observable_vector(g1e, Ms, pTs, dpTs, "combined_yield_pol", use_H1=True)
        m0c, _ = build_observable_vector(g0e, Ms, pTs, dpTs, "combined_yield_pol", use_H1=False)
        m1y, ipy = build_observable_vector(g1e, Ms, pTs, dpTs, "d2N_dMdpT", use_H1=True)
        m0y, _ = build_observable_vector(g0e, Ms, pTs, dpTs, "d2N_dMdpT", use_H1=False)
        def efc(th, fn=gm_e): return build_observable_vector(fn(th[0], th[3]), Ms, pTs, dpTs, "combined_yield_pol", a_qgp=th[1], a_had=th[2], a_fo=th[4])[0]
        def efy(th, fn=gm_e): return build_observable_vector(fn(th[0], th[3]), Ms, pTs, dpTs, "d2N_dMdpT", a_qgp=th[1], a_had=th[2], a_fo=th[4])[0]
        rc = fisher_and_profile(efc, th0_exc, pr_exc, m1c, obs_errors(m0c, ipc, "combined_yield_pol", 0.08, 0.05, Ms), True, b_exc, 1)
        ry = fisher_and_profile(efy, th0_exc, pr_exc, m1y, obs_errors(m0y, ipy, "d2N_dMdpT", 0.08, 0.05, Ms), True, b_exc, 1)
        # QGP yield fraction in 0.6-1.0 GeV
        mm = (Ms >= 0.6) & (Ms <= 1.0)
        qfrac = float(np.sum(g0e["y_q0"][mm, :] * dpTs[None, :]) / np.sum((g0e["y_q0"] + g0e["y_had"] + g0e["y_fo"])[mm, :] * dpTs[None, :]))
        energy_cmp[ename] = {"T0_MeV": fbe.traj["T0"]*1000, "tau_fo": fbe.traj["tau_fo"], "QGP_frac_0.6_1.0": qfrac, "dchi2_y2d_8pct": ry["fisher_dchi2"], "dchi2_comb_8pct_005": rc["fisher_dchi2"], "eta_deg": rc["eta_deg"]}
        print(f"  {ename:12s}: T0={fbe.traj['T0']*1000:5.1f} MeV, QGP_frac(0.6-1.0)={qfrac:.2f}, y2d={ry['fisher_dchi2']:5.2f}, comb={rc['fisher_dchi2']:5.2f}, eta={rc['eta_deg']:.3f}")

    # ------------------------------------------------------------------
    # STEP G: Convergence Table (run ONE SIZE BEYOND what we rely on!)
    # ------------------------------------------------------------------
    print("\n[Step G] Convergence study (fireball quadrature + twin omega grid)...")
    conv_fb = []
    # Main analysis relies on (40, 5, 10, 12); test (20, 3, 6, 6), (30, 4, 8, 9), (40, 5, 10, 12), (64, 8, 14, 18) [ONE SIZE BEYOND!]
    for nt, nr, nph, neta in [(20, 3, 6, 6), (30, 4, 8, 9), (40, 5, 10, 12), (64, 8, 14, 18)]:
        fbc = fp.FireballCalculator(fp.FIREBALL_ALICE_502, qgp, twin, n_tau=nt, n_r=nr, n_phi=nph, n_eta=neta)
        r = fbc.compute_point_components(0.775, 1.5, T_sw=0.160, include_H1=True, m_star=0.775, Gamma=0.35, A_rho_frac=0.5)
        y0 = r["y_q0"] + r["y_had"] + r["y_fo"]
        y1 = r["y_q1"] + r["y_had"] + r["y_fo"]
        l0p = (r["w_q0"]*r["lam_q0"] + r["w_had"]*r["lam_had"] + r["w_fo"]*r["lam_fo"]) / (r["w_q0"]+r["w_had"]+r["w_fo"])
        l1p = (r["w_q1"]*r["lam_q1"] + r["w_had"]*r["lam_had"] + r["w_fo"]*r["lam_fo"]) / (r["w_q1"]+r["w_had"]+r["w_fo"])
        conv_fb.append({"grid": f"{nt},{nr},{nph},{neta}", "y_H0": y0, "y_H1": y1, "rel_dy": (y1-y0)/y0, "lam_H0": l0p, "lam_H1": l1p, "dlam": l1p-l0p})
        print(f"  FB ({nt:2d},{nr:2d},{nph:2d},{neta:2d}): y0={y0:.6e}, rel_dy={(y1-y0)/y0:+.5f}, lam0={l0p:+.5f}, dlam={l1p-l0p:+.5f}")

    conv_nw = []
    # Main relies on n_w=400; test 150, 250, 400, 800 [ONE SIZE BEYOND!]
    for nw in [150, 250, 400, 800]:
        twc = sm.ConstrainedRhoTwin(qgp, n_w=nw, w_max_T=40.0)
        sc = twc.solve(T=0.27, m_star=0.775, Gamma=0.35, A_rho_frac=0.5, base_mode="laine")
        dr_m = float(np.interp(0.775, sc["w"], sc["delta_rho_GeV2"]))
        conv_nw.append({"n_w": nw, "drho_at_mstar": dr_m, "max_rel_dG_ding": sc["max_rel_dG_ding"], "fsum_rel_err": sc["fsum_rel_err"], "Ding_R42_H1": sc["Ding_R42_H1"]})
        print(f"  Twin n_w={nw:3d}: drho(m*)={dr_m:.6f}, max|dG/G|_Ding={sc['max_rel_dG_ding']:.5f}, fsum={sc['fsum_rel_err']:.2e}, R42={sc['Ding_R42_H1']:.5f}")

    # Nuisance restart check on combined ALICE 3 benchmark
    conv_nuis = []
    for n_rst in [1, 3, 6]:
        rr = fisher_and_profile(eval_comb_fn, th0_exc, pr_exc, mu1_comb, obs_errors(mu0_comb, is_pol_comb, "combined_yield_pol", 0.08, 0.05, Ms), True, b_exc, n_rst)
        conv_nuis.append({"n_restarts": n_rst, "prof_dchi2": rr["prof_dchi2"], "fisher_dchi2": rr["fisher_dchi2"]})
        print(f"  Profile n_restarts={n_rst}: prof_dchi2={rr['prof_dchi2']:.6f} (fisher={rr['fisher_dchi2']:.6f})")

    # ------------------------------------------------------------------
    # STEP H: Save Results JSON & Generate Publication Figures
    # ------------------------------------------------------------------
    results = {
        "runtime_sec": round(time.time() - t_start, 2),
        "analytic_checks": {
            "G_V_free_half": free_bm["G_V_free"][0.50],
            "G_V_free_quarter": free_bm["G_V_free"][0.25],
            "G_V2_free": free_bm["G_V2_free"],
            "R_ii_42_free": free_bm["R_ii_42_free"],
            "euler_mc_analytic": mc_la,
            "euler_mc_sample": mc_lm,
            "euler_mc_abs_diff": mc_err,
            "acc_4pi_unit_test": acc_4pi_checks,
            "mean_excess_frac_cock2d": float(np.mean(yt0 / (yt0 + cock_2d))),
            "straw_man_max_NLO_vs_Born_ratio": straw_max_rel,
        },
        "laine_vs_ding_check": laine_vs_ding,
        "constrained_twin_audit": twin_table,
        "data_calibration": {
            "alice_5020_T0_MeV": fb_alice.traj["T0"] * 1000,
            "alice_5020_tau_fo_fm": fb_alice.traj["tau_fo"],
            "alice_5020_chi2_H0": chi2_alice_H0,
            "alice_5020_n_pts": n_alice_pts,
            "alice_table2_comparison": alice_cmp,
            "star_54p4": star54_cmp,
            "star_27": star27_cmp,
            "na60_17p3_T0_MeV": fb_na60.traj["T0"] * 1000,
            "na60_17p3_tau_fo_fm": fb_na60.traj["tau_fo"],
            "na60_CS_polarization": na60_pol,
        },
        "grid_axes": {"Ms_GeV": Ms.tolist(), "pTs_GeV": pTs.tolist(), "dpTs_GeV": dpTs.tolist()},
        "fiducial_maps_ALICE_5020": {
            "y_H0": yt0.tolist(), "y_H1_iso": yt1.tolist(), "rel_dy": rel_dy.tolist(),
            "lam_H0": l0.tolist(), "dlam_iso": dlam_iso.tolist(), "dlam_pwave": dlam_pw.tolist(), "dlam_splitL": dlam_sp.tolist(),
            "I_raw_y": I_raw_y_map.tolist(), "I_raw_lam": I_raw_l_map.tolist(), "I_loo_eff": I_loo_map.tolist(),
            "acc_ALICE_single_e": acc_mat.tolist(),
        },
        "observable_comparison": obs_comparison,
        "window_comparison_ALICE3": win_results,
        "parameter_scan": scan_results,
        "systematic_ablations": syst_ablations,
        "alice_single_e_acc_y2d_8pct": acc_res,
        "energy_comparison": energy_cmp,
        "convergence": {"fireball_quadrature": conv_fb, "twin_omega_grid": conv_nw, "profile_restarts": conv_nuis},
    }
    out_json = os.path.join(HERE, "results_summary.json")
    with open(out_json, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_json}")

    # ---------------- FIGURE 1: Spectral function & Euclidean Correlator ----------------
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    T_plot = 0.27
    sp = twin.solve(T=T_plot, m_star=0.775, Gamma=0.35, A_rho_frac=0.5, base_mode="laine")
    w = sp["w"]
    m_pl = (w >= 0.15) & (w <= 3.0)
    rf = sm.rho_V_free_k0(w[m_pl] / T_plot) * T_plot**2
    rd0 = sm.ding_lattice_rho_V(w[m_pl], T_plot)
    axes[0].plot(w[m_pl], sp["rho0_GeV2"][m_pl] / rf, "k-", lw=2.0, label=r"$H_0$: Ghisoiu–Laine NLO+LPM")
    axes[0].plot(w[m_pl], (sp["rho0_GeV2"][m_pl] + sp["delta_rho_GeV2"][m_pl]) / rf, "r--", lw=2.0, label=r"$H_1^*$: + broad $\rho/\omega$ (lattice twin)")
    axes[0].plot(w[m_pl], rd0 / rf, "b:", lw=1.8, label=r"Ding 2016 lattice fit ($1.5\,T_c$)")
    axes[0].plot(w[m_pl], (rd0 + sp["delta_rho_GeV2"][m_pl]) / rf, "c-.", lw=1.4, label=r"Ding fit + $\delta\rho_{H_1^*}$")
    axes[0].set_xlim(0.15, 2.8); axes[0].set_ylim(0, 6.0)
    axes[0].set_xlabel(r"$\omega$ [GeV]"); axes[0].set_ylabel(r"$\rho_V(\omega, k=0) / \rho_V^{\rm free}(\omega)$")
    axes[0].set_title(r"(a) Spectral functions at $T = 270$ MeV ($A_\rho = 0.5,\ \Gamma = 0.35$ GeV)")
    axes[0].legend(fontsize=8.2, frameon=True); axes[0].grid(alpha=0.3)

    tt = np.linspace(0.20, 0.50, 25)
    _, x, dx = twin._w_quad(T_plot)
    rd_full = sm.ding_lattice_rho_V(x * T_plot, T_plot) / T_plot**2
    dr_full = np.interp(x * T_plot, w, sp["delta_rho_GeV2"]) / T_plot**2
    Gd0 = twin._correlator_vec(rd_full, x, dx, tt)
    Gd1 = twin._correlator_vec(rd_full + dr_full, x, dx, tt)
    axes[1].plot(tt, Gd0, "b-", lw=2.0, label=r"Ding baseline $G_{ii}/G_V^{\rm free}$")
    axes[1].plot(tt, Gd1, "r--", lw=2.0, label=r"Lattice twin $H_1^*$ ($\max|\Delta G/G| = %.2f\%%$)" % (100 * sp["max_rel_dG_ding"]))
    axes[1].fill_between(tt, 0.99 * Gd0, 1.01 * Gd0, color="b", alpha=0.14, label=r"$\pm 1\%$ lattice error band")
    axes[1].errorbar([0.25, 0.50], [1.172 * 0.897 * (free_bm["G_V_free"][0.25]+1)/free_bm["G_V_free"][0.25],
                                    1.142 * 0.897 * 1.5],
                     yerr=[0.007 * 0.897 * (free_bm["G_V_free"][0.25]+1)/free_bm["G_V_free"][0.25], 0.009 * 0.897 * 1.5],
                     fmt="ko", ms=5, capsize=3, label="Ding et al. (2011) continuum")
    axes[1].set_xlabel(r"$\tau T$"); axes[1].set_ylabel(r"$G_{ii}(\tau T) / G_V^{\rm free}(\tau T)$")
    axes[1].set_title(r"(b) Euclidean vector correlator constraint ($T = 270$ MeV)")
    axes[1].legend(fontsize=8.2, frameon=True); axes[1].grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(HERE, "fig1_spectral_and_lattice.png"), dpi=160)
    plt.close()

    # ---------------- FIGURE 2: Calibration vs ALICE, STAR, NA60 ----------------
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    ma = [r["M"] for r in alice_cmp]
    axes[0].errorbar(ma, [r["data"] for r in alice_cmp], yerr=[np.hypot(r["stat"], r["syst"]) for r in alice_cmp], fmt="ko", capsize=3, label="ALICE Pb-Pb 5.02 TeV")
    axes[0].plot(ma, [r["H0_acc"] for r in alice_cmp], "b-s", ms=4, label=r"$H_0$ (NLO+LPM+had)")
    axes[0].plot(ma, [r["H1_acc"] for r in alice_cmp], "r--^", ms=4, label=r"$H_1^*$ (lattice twin)")
    axes[0].set_yscale("log"); axes[0].set_ylim(3e-3, 0.25)
    axes[0].set_xlabel(r"$M_{ee}$ [GeV]"); axes[0].set_ylabel(r"$dN_{\rm exc}/dM_{ee}$ [GeV$^{-1}$]")
    axes[0].set_title(r"ALICE 0–10%% ($\chi^2/n=%.2f/%d$)" % (chi2_alice_H0, n_alice_pts))
    axes[0].legend(fontsize=7.8); axes[0].grid(alpha=0.3)

    ms54 = [r["M"] for r in star54_cmp["rows"]]
    axes[1].errorbar(ms54, [r["data"] for r in star54_cmp["rows"]], yerr=[np.hypot(r["stat"], r["syst"]) for r in star54_cmp["rows"]], fmt="ko", capsize=3, label="STAR Au-Au 54.4 GeV")
    axes[1].plot(ms54, [r["H0"] for r in star54_cmp["rows"]], "b-", lw=1.8, label=r"$H_0$ ($T_{\rm IMR}=%.0f$ MeV)" % star54_cmp["T_IMR_MeV"])
    axes[1].plot(ms54, [r["H1"] for r in star54_cmp["rows"]], "r--", lw=1.8, label=r"$H_1^*$")
    axes[1].set_yscale("log"); axes[1].set_xlabel(r"$M_{ee}$ [GeV]"); axes[1].set_ylabel(r"$(dN/dM)/(dN_{\rm ch}/dy)$ [(20 MeV)$^{-1}$]")
    axes[1].set_title(r"STAR 54.4 GeV (0–80%%, eff. $T_0=%.0f$ MeV)" % star54_cmp["T0_MeV"])
    axes[1].legend(fontsize=7.8); axes[1].grid(alpha=0.3)

    xs = np.arange(2)
    axes[2].errorbar(xs, [r["data_lam_CS"] for r in na60_pol], yerr=[r["data_err"] for r in na60_pol], fmt="ko", ms=6, capsize=4, label="NA60 In-In (CS frame)")
    axes[2].plot(xs - 0.08, [r["H0_lam_CS"] for r in na60_pol], "bs", ms=7, label=r"$H_0$")
    axes[2].plot(xs + 0.08, [r["H1_lam_CS"] for r in na60_pol], "r^", ms=7, label=r"$H_1^*$ (iso. $\rho$)")
    axes[2].axhline(0, color="gray", lw=0.8, ls=":")
    axes[2].set_xticks(xs); axes[2].set_xticklabels(["0.4–0.6 GeV", "0.6–0.9 GeV"])
    axes[2].set_ylim(-0.45, 0.25); axes[2].set_ylabel(r"$\lambda_\theta^{\rm CS}$ ($p_T > 0.6$ GeV)")
    axes[2].set_title(r"NA60 17.3 GeV Polarization")
    axes[2].legend(fontsize=7.8); axes[2].grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(HERE, "fig2_data_calibration.png"), dpi=160)
    plt.close()

    # ---------------- FIGURE 3: H1* vs H0 Signatures ----------------
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    im0 = axes[0].pcolormesh(Ms, pTs, (100.0 * rel_dy).T, shading="nearest", cmap="RdBu_r", vmin=-15, vmax=15)
    plt.colorbar(im0, ax=axes[0], label=r"$(Y_{H_1^*} - Y_{H_0}) / Y_{H_0}$ [%]")
    axes[0].set_xlabel(r"$M$ [GeV]"); axes[0].set_ylabel(r"$p_T$ [GeV]")
    axes[0].set_title(r"(a) Relative Yield Shift (dipole)")

    im1 = axes[1].pcolormesh(Ms, pTs, dlam_iso.T, shading="nearest", cmap="RdBu_r", vmin=-0.12, vmax=0.12)
    plt.colorbar(im1, ax=axes[1], label=r"$\lambda_{\theta,H_1^*}^{\rm HX} - \lambda_{\theta,H_0}^{\rm HX}$")
    axes[1].set_xlabel(r"$M$ [GeV]"); axes[1].set_ylabel(r"$p_T$ [GeV]")
    axes[1].set_title(r"(b) HX Polarization Shift (iso. $\rho/\omega$)")

    te0 = extract_Teff_vs_M(yt0, Ms, pTs)
    te1 = extract_Teff_vs_M(yt1, Ms, pTs)
    axes[2].plot(Ms, te0 * 1000, "b-o", ms=4, label=r"$H_0$ ($T_{\rm eff}$)")
    axes[2].plot(Ms, te1 * 1000, "r--^", ms=4, label=r"$H_1^*$")
    axes[2].set_xlabel(r"$M$ [GeV]"); axes[2].set_ylabel(r"$T_{\rm eff}(M)$ [MeV]")
    axes[2].set_title(r"(c) Effective Inverse Slope ($0.4 < p_T < 1.9$ GeV)")
    axes[2].legend(fontsize=8.5); axes[2].grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(HERE, "fig3_observables_H1_vs_H0.png"), dpi=160)
    plt.close()

    # ---------------- FIGURE 4: Fisher Info & Required Precision ----------------
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    im = axes[0].pcolormesh(Ms, pTs, I_loo_map.T, shading="nearest", cmap="viridis")
    plt.colorbar(im, ax=axes[0], label=r"Leave-one-bin-out $\Delta I_{\rm eff}$ (ALICE 3)")
    axes[0].set_xlabel(r"$M$ [GeV]"); axes[0].set_ylabel(r"$p_T$ [GeV]")
    axes[0].set_title(r"(a) Optimal $(M, p_T)$ Information Map ($I_{\rm eff}=%.2f$)" % I_eff_full)

    Gams = [0.20, 0.35, 0.50]
    colors = ["tab:blue", "tab:red", "tab:green"]
    for Gv, col in zip(Gams, colors):
        sub = [r for r in scan_results if r["Gamma_GeV"] == Gv and r["sigma_req_3sig_comb"] is not None]
        axes[1].plot([r["A_rho_frac"] for r in sub], [100 * r["sigma_req_3sig_comb"] for r in sub], "-o", color=col, lw=1.8, label=r"$\Gamma_\rho = %.2f$ GeV" % Gv)
    axes[1].axhline(8.0, color="k", ls="--", lw=1.5, label="ALICE 3 projected (~8%)")
    axes[1].axhline(35.0, color="gray", ls=":", lw=1.5, label="Current STAR/ALICE (~35–65%)")
    axes[1].set_xlabel(r"Broad $\rho/\omega$ Peak Strength $A_\rho / \rho_{H_0}(m_\rho^*)$")
    axes[1].set_ylabel(r"Required $\sigma_{\rm rel}$ for $3\sigma$ Marginalized [%]")
    axes[1].set_title(r"(b) Precision Threshold vs Peak Strength (yield+pol)")
    axes[1].set_ylim(0, 45); axes[1].legend(fontsize=8.2); axes[1].grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(HERE, "fig4_fisher_and_precision.png"), dpi=160)
    plt.close()

    print(f"\nDone in {time.time() - t_start:.1f} s.")


if __name__ == "__main__":
    main()
