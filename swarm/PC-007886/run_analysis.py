#!/usr/bin/env python3
"""
run_analysis.py — Complete reproducible statistical distinguishability analysis
for PC-007886: "Dilepton test for a broad rho-like excitation above the chiral crossover".

Uses a unified count- and correlated-systematics covariance model (error_model.py)
calibrated to the ALICE 3 Letter of Intent (arXiv:2211.02491, Tables 2-4 & Sec. 3.3.3,
Figs. 53-60) and ALICE Run 2 (arXiv:2308.16704, Sec. 3.3 & Fig. 5), propagated
consistently via C_obs = G Sigma_2D G^T to every 1D and 2D observable.

Primary 6-year central (0-10%) benchmark keeps the published LoI Sec. 3.3.3.1 acceptance
(|eta_e| < 0.8) and simulated S/B(M) scaled to 6-year Run 5+6 Pb-Pb luminosity
(35 nb^-1, Table 2: 33.6 nb^-1); full-barrel |eta_e| < 1.75 central configurations are
evaluated separately and explicitly labeled as author extrapolations (LoI Sec. 3.3.3.2
uses |eta_e| <= 1.75 and 35 nb^-1 for semi-central 30-50% v2).

Runs strictly on 1 CPU core:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/run_analysis.py

Outputs (all inside the script directory):
  - results_summary.json
  - fig1_spectral_and_lattice.png
  - fig2_data_calibration.png
  - fig3_observables_H1_vs_H0.png
  - fig4_fisher_and_precision.png
  - fig5_error_model_and_corr.png
  - fig6_validation_and_roadmap.png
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
import error_model as emod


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


def make_Tsw_interpolator(fb: fp.FireballCalculator, Ms, pTs, Tsw_grid,
                          qgp_variant="full", c_L=1.0, gam_scale=1.0, **kwargs):
    """Precompute grid maps at Tsw_grid and gam_scale for continuous profile optimization."""
    maps_T = [fb.compute_grid(Ms, pTs, T_sw=float(t), qgp_variant=qgp_variant, c_L=c_L, had_gam_scale=gam_scale, **kwargs) for t in Tsw_grid]
    T_nom = 0.160
    map_gp = fb.compute_grid(Ms, pTs, T_sw=T_nom, qgp_variant=qgp_variant, c_L=c_L, had_gam_scale=gam_scale * 1.25, **kwargs)
    map_gm = fb.compute_grid(Ms, pTs, T_sw=T_nom, qgp_variant=qgp_variant, c_L=c_L, had_gam_scale=gam_scale * 0.75, **kwargs)

    def get_map(T_sw: float, gam_had: float) -> dict:
        t_c = float(np.clip(T_sw, Tsw_grid[0], Tsw_grid[-1]))
        idx = int(np.searchsorted(Tsw_grid, t_c) - 1)
        idx = max(0, min(idx, len(Tsw_grid) - 2))
        f = (t_c - Tsw_grid[idx]) / (Tsw_grid[idx + 1] - Tsw_grid[idx])
        m0, m1 = maps_T[idx], maps_T[idx + 1]
        out = {}
        for k in ["y_q0", "lam_q0", "w_q0", "y_had", "lam_had", "w_had", "y_fo", "lam_fo", "w_fo"]:
            out[k] = (1.0 - f) * m0[k] + f * m1[k]
        dg = (gam_had - gam_scale) / (0.50 * gam_scale)
        for k in ["y_had", "w_had"]:
            out[k] = np.maximum(out[k] + dg * (map_gp[k] - map_gm[k]), 0.0)
        return out

    return get_map, maps_T


def eval_obs_suite(Sigma_2D: np.ndarray, g0: dict, g1: dict, get_H0_map,
                   Ms: np.ndarray, pTs: np.ndarray, dpTs: np.ndarray,
                   obs_list: list[str], th0: np.ndarray, pr: np.ndarray, bnd: list,
                   cock_2d: np.ndarray | None = None,
                   n_restarts: int = 2, compute_kappa_req: bool = True,
                   m_mask: np.ndarray | None = None, pt_mask: np.ndarray | None = None) -> dict:
    """
    Propagate a SINGLE 2n x 2n covariance matrix Sigma_2D via exact Jacobian
    C_obs = G Sigma_2D G^T to every observable in obs_list and compute raw,
    linearized Fisher, and nonlinear profile-likelihood Delta chi^2.
    """
    yt0, l0, _ = combine_components(g0, use_H1=False, cock_2d=cock_2d)
    yt1, l1, _ = combine_components(g1, use_H1=True, cock_2d=cock_2d)
    x0 = np.concatenate([yt0.ravel(), l0.ravel()])
    x1 = np.concatenate([yt1.ravel(), l1.ravel()])

    # Reference 1D M=0.70 GeV relative error under this exact Sigma_2D (for unified precision reporting)
    C_1d_ref = emod.propagate_observable_covariance(Sigma_2D, x0, "dNdM", Ms, pTs, dpTs)
    y1d_0 = np.sum(yt0 * dpTs[None, :], axis=1)
    rel_1d_all = np.sqrt(np.diag(C_1d_ref)) / np.maximum(y1d_0, 1e-30)
    idx_070 = int(np.argmin(np.abs(Ms - 0.70)))
    sig1d_070 = float(rel_1d_all[idx_070])

    results = {}
    for obs in obs_list:
        C_obs = emod.propagate_observable_covariance(Sigma_2D, x0, obs, Ms, pTs, dpTs, m_mask=m_mask, pt_mask=pt_mask)
        W_sl = emod._slope_whitening_matrix(Ms[m_mask] if m_mask is not None else Ms) if obs == "slope_M" else None
        mu1 = emod.observable_from_2d(x1, obs, Ms, pTs, dpTs, W_slope=W_sl, m_mask=m_mask, pt_mask=pt_mask)

        def eval_fn(th, obs=obs, W_sl=W_sl):
            mp = get_H0_map(th[0], th[3])
            ac = th[5] if cock_2d is not None else 1.0
            y, l, _ = combine_components(mp, th[1], th[2], th[4], use_H1=False, cock_2d=cock_2d, a_cock=ac)
            return emod.observable_from_2d(np.concatenate([y.ravel(), l.ravel()]), obs, Ms, pTs, dpTs, W_slope=W_sl, m_mask=m_mask, pt_mask=pt_mask)

        r = emod.fisher_and_profile_cov(
            eval_fn, th0, pr, mu1, C_obs, include_nuis=True, bounds=bnd,
            n_restarts=n_restarts, compute_kappa_req=compute_kappa_req
        )
        if compute_kappa_req:
            k3 = r.get("kappa_req_3sig")
            k5 = r.get("kappa_req_5sig")
            r["sig1D_070_req_3sig"] = float(k3 * sig1d_070) if k3 is not None else None
            r["sig1D_070_req_5sig"] = float(k5 * sig1d_070) if k5 is not None else None
        results[obs] = r

    return results, rel_1d_all


def main():
    t_start = time.time()
    print("=== PC-007886: Unified Count & Correlated-Systematics Dilepton Distinguishability Analysis ===")

    qgp = sm.LaineQGPModel()
    twin = sm.ConstrainedRhoTwin(qgp, n_w=400, w_max_T=40.0)

    # ------------------------------------------------------------------
    # STEP A: Exact Analytic Benchmarks & Lattice-Twin Optimization Audit
    # ------------------------------------------------------------------
    print("\n[Step A] Analytic checks & lattice-twin constraints...")
    free_bm = sm.compute_free_correlator_benchmarks()
    mc_err, mc_la, mc_lm = fp.verify_euler_rotation_mc(n_mc=1000000, seed=42)
    acc_4pi_checks = {
        str(lv): fp.single_electron_acceptance_factor(0.775, 1.2, 0.3, lv, eta_e_max=100.0, pT_e_min=0.0, n_c=16, n_p=16)
        for lv in (-1.0, 0.0, 1.0)
    }
    assert all(abs(v - 1.0) < 1e-12 for v in acc_4pi_checks.values()), f"4pi acceptance bug: {acc_4pi_checks}"

    # Unit test: uniform-4pi Cramér-Rao limit K_pol = sqrt(45/4), rho_yl = 0
    acc_u, kpol_u, rhoyl_u = fp.acceptance_profile_and_Kpol(0.775, 1.5, 0.0, eta_e_max=50.0, pT_e_min=0.0, n_y=4, n_c=32, n_p=16)
    kpol_exact = float(np.sqrt(45.0 / 4.0))
    assert abs(kpol_u - kpol_exact) < 1e-12 and abs(rhoyl_u) < 1e-12, f"K_pol uniform limit failed: {kpol_u} vs {kpol_exact}, rho={rhoyl_u}"
    # Exact analytical bound on max single-electron pT_e across the entire (M<=1.50, pT<=2.60) grid
    max_pTe_grid = float(0.5 * (2.60 + np.sqrt(1.50**2 + 2.60**2)))
    assert max_pTe_grid < 4.0, f"Single-electron pT_e exceeds ALICE 3 LoI 4 GeV/c upper PID cut: {max_pTe_grid}"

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
    print(f"  Uniform 4pi Cramér-Rao check: K_pol={kpol_u:.12f} (exact sqrt(45/4)={kpol_exact:.12f}), rho_yl={rhoyl_u:.2e}")
    print(f"  Euler MC check (1M): analytic={mc_la:+.5f}, MC={mc_lm:+.5f}, diff={mc_err:.5f}")
    print(f"  Constrained H1* audit ({len(twin_table)} cases): max|dG/G|_Ding={max(r['max_rel_dG_ding'] for r in twin_table):.4f}, max fsum_err={max(r['fsum_rel_err'] for r in twin_table):.2e}")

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

    alice_t2 = load_hepdata_xy(os.path.join(DATA_DIR, "alice_T2.json"))
    alice_cock_map = extract_alice_cocktail()
    alice_cmp = []
    chi2_alice_H0 = chi2_alice_H1 = 0.0
    n_alice_pts = 0
    for i in range(len(alice_t2["x_mid"])):
        if alice_t2["is_limit"][i]:
            continue
        M = float(alice_t2["x_mid"][i])
        y_mod_H0 = y_mod_H1 = y_qgp = y_had = 0.0
        for pT, dp in zip(pT_int, dpT_int):
            r = fb_alice.compute_point_components(M, pT, T_sw=0.160, include_H1=True, m_star=0.775, Gamma=0.35, A_rho_frac=0.5)
            yt0_p = r["y_q0"] + r["y_had"] + r["y_fo"]
            lt0_p = (r["w_q0"]*r["lam_q0"] + r["w_had"]*r["lam_had"] + r["w_fo"]*r["lam_fo"]) / max(r["w_q0"]+r["w_had"]+r["w_fo"], 1e-30)
            yt1_p = r["y_q1"] + r["y_had"] + r["y_fo"]
            acc_yint = fp.y_integrated_acceptance_ALICE(M, pT, lt0_p, y_max=0.8, eta_e_max=0.8, pT_e_min=0.2, n_y=6)
            y_mod_H0 += yt0_p * dp * acc_yint
            y_mod_H1 += yt1_p * dp * acc_yint
            y_qgp += r["y_q0"] * dp * acc_yint
            y_had += r["y_had"] * dp * acc_yint
        err_tot = np.hypot(alice_t2["stat"][i], alice_t2["syst"][i])
        chi2_alice_H0 += ((alice_t2["y"][i] - y_mod_H0) / err_tot)**2
        chi2_alice_H1 += ((alice_t2["y"][i] - y_mod_H1) / err_tot)**2
        n_alice_pts += 1
        alice_cmp.append({
            "M_lo": float(alice_t2["x_lo"][i]), "M_hi": float(alice_t2["x_hi"][i]), "M": M,
            "data": float(alice_t2["y"][i]), "stat": float(alice_t2["stat"][i]), "syst": float(alice_t2["syst"][i]),
            "cocktail": float(alice_cock_map.get(round(M, 4), 0.0)),
            "H0_acc": y_mod_H0, "H1_acc": y_mod_H1, "QGP_frac": y_qgp / max(y_mod_H0, 1e-30),
        })
    print(f"  ALICE 5.02 TeV: T0={fb_alice.traj['T0']*1000:.1f} MeV, tau_fo={fb_alice.traj['tau_fo']:.2f} fm/c, chi2(H0)={chi2_alice_H0:.3f}/{n_alice_pts}, chi2(H1*)={chi2_alice_H1:.3f}/{n_alice_pts}")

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
            m0 = (y0 / fb_s.cfg.dNch_deta) * 0.02
            m1 = (y1 / fb_s.cfg.dNch_deta) * 0.02
            err = np.hypot(tab["stat"][i], tab["syst"][i])
            chi2_val += ((tab["y"][i] - m0) / err)**2
            rows.append({"M": M, "data": float(tab["y"][i]), "stat": float(tab["stat"][i]), "syst": float(tab["syst"][i]), "H0": m0, "H1": m1})
        Ms_imr = np.array([1.05, 1.25, 1.50, 1.75, 2.00])
        ys_imr = np.array([sum((fb_s.compute_point_components(m, p, T_sw=0.160)["y_q0"] + fb_s.compute_point_components(m, p, T_sw=0.160)["y_had"]) * dp for p, dp in zip(pT_int, dpT_int)) for m in Ms_imr])
        sl, _ = np.polyfit(Ms_imr, np.log(ys_imr / Ms_imr**1.5), 1)
        T_imr_mod = -1000.0 / sl
        print(f"  {label}: T0={fb_s.traj['T0']*1000:.1f} MeV, tau_fo={fb_s.traj['tau_fo']:.2f} fm/c, chi2(H0)/n={chi2_val:.2f}/{len(rows)}, T_IMR={T_imr_mod:.1f} MeV")
        return {"T0_MeV": fb_s.traj["T0"]*1000, "tau_fo": fb_s.traj["tau_fo"], "chi2_H0": chi2_val, "n_pts": len(rows), "T_IMR_MeV": T_imr_mod, "rows": rows}

    star54_cmp = cmp_star(fb_star54, "star_T4.json", "STAR 54.4 GeV")
    star27_cmp = cmp_star(fb_star27, "star_T3.json", "STAR 27 GeV")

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
    # STEP C: Main Multi-Differential Grid & Unified ALICE 3 Error Model
    # ------------------------------------------------------------------
    print("\n[Step C] Computing ALICE 5.02 TeV (M, pT) grid & unified count+correlated-systematics covariance...")
    Ms = np.array([0.30, 0.40, 0.50, 0.60, 0.70, 0.775, 0.85, 0.95, 1.05, 1.20, 1.35, 1.50])
    dMs = emod.DEFAULT_DMS.copy()
    pTs = np.array([0.30, 0.60, 1.00, 1.50, 2.00, 2.60])
    dpTs = np.array([0.30, 0.35, 0.45, 0.50, 0.55, 0.70])

    # Build unsubtracted ALICE Run 2-like cocktail map (for inclusive vs subtracted check)
    cock_Ms_ref = np.array(sorted(alice_cock_map.keys()))
    cock_vals_ref = np.array([alice_cock_map[m] for m in cock_Ms_ref])
    cock_1d = np.interp(Ms, cock_Ms_ref, cock_vals_ref, left=cock_vals_ref[0], right=cock_vals_ref[-1] * 0.3)
    cock_2d = np.zeros((len(Ms), len(pTs)))
    for i, M in enumerate(Ms):
        prof = pTs * np.exp(-np.sqrt(M**2 + pTs**2) / 0.25)
        prof /= np.sum(prof * dpTs)
        acc_m = np.mean([fp.y_integrated_acceptance_ALICE(M, p, 0.0, y_max=0.8, eta_e_max=0.8, pT_e_min=0.2, n_y=6) for p in pTs[1:4]])
        cock_2d[i, :] = (cock_1d[i] / max(acc_m, 0.1)) * prof

    Tsw_grid = np.array([0.148, 0.1525, 0.157, 0.160, 0.1645, 0.1695, 0.176])
    get_H0_map, _ = make_Tsw_interpolator(fb_alice, Ms, pTs, Tsw_grid, qgp_variant="full", c_L=1.0, gam_scale=1.0)
    g_H0_nom = get_H0_map(0.160, 1.0)
    yt0, l0, _ = combine_components(g_H0_nom, use_H1=False)

    g_H1_modes = {}
    for pmode in ["isotropic_vec", "pwave_pipi", "inmed_split_L"]:
        g_H1_modes[pmode] = fb_alice.compute_grid(
            Ms, pTs, T_sw=0.160, include_H1=True, m_star=0.775, Gamma=0.35,
            A_rho_frac=0.5, T_max=0.465, pol_mode=pmode, c_L=1.0
        )

    # Exact acceptance & Cramér-Rao K_pol grids for published central |eta_e|<0.8
    # (LoI Sec. 3.3.3.1) and author full-barrel extrapolations |eta_e|<1.75 (uncut & matched |deta_ee|<1.6)
    acc_grids_08 = emod.compute_acceptance_grids(Ms, pTs, l0, eta_e_max=0.8, pT_e_min=0.2, n_y=6, n_c=48, n_p=24)
    acc_grids_175 = emod.compute_acceptance_grids(Ms, pTs, l0, eta_e_max=1.75, pT_e_min=0.2, n_y=6, n_c=48, n_p=24)
    acc_grids_175_d16 = emod.compute_acceptance_grids(Ms, pTs, l0, eta_e_max=1.75, pT_e_min=0.2, n_y=6, n_c=48, n_p=24, deta_max=1.6)

    # First-principles 3M-pair MC combinatorial pairing at |eta_e|<0.8, |eta_e|<1.75 (uncut),
    # and |eta_e|<1.75 with matched pair gap |Delta eta_ee|<1.6 (same max separation as |eta_e|<0.8)
    mc_bkg_08 = emod.simulate_mc_combinatorial_bkg(Ms, pTs, l0, eta_e_max=0.80, pT_e_min=0.20, n_pairs=3000000, seed=7886)
    mc_bkg_175 = emod.simulate_mc_combinatorial_bkg(Ms, pTs, l0, eta_e_max=1.75, pT_e_min=0.20, n_pairs=3000000, seed=7886)
    mc_bkg_175_d16 = emod.simulate_mc_combinatorial_bkg(Ms, pTs, l0, eta_e_max=1.75, pT_e_min=0.20, n_pairs=3000000, seed=7886, deta_max=1.6)
    S08_mc = np.sum(yt0 * dpTs[None, :] * acc_grids_08[0], axis=1)
    S175_mc = np.sum(yt0 * dpTs[None, :] * acc_grids_175[0], axis=1)
    S175_d16_mc = np.sum(yt0 * dpTs[None, :] * acc_grids_175_d16[0], axis=1)
    B08_mc = np.sum(mc_bkg_08["counts"], axis=1)
    B175_mc = np.sum(mc_bkg_175["counts"], axis=1) * (1.75 / 0.80)**2
    B175_d16_mc = np.sum(mc_bkg_175_d16["counts"], axis=1) * (1.75 / 0.80)**2
    S175_over_S08_mc = S175_mc / np.maximum(S08_mc, 1e-30)
    B175_over_B08_mc = B175_mc / np.maximum(B08_mc, 1e-30)
    sb_ratio_mc_175_over_08 = S175_over_S08_mc / np.maximum(B175_over_B08_mc, 1e-30)
    sb_ratio_mc_175_d16_over_08 = (S175_d16_mc / np.maximum(S08_mc, 1e-30)) / (B175_d16_mc / np.maximum(B08_mc, 1e-30))
    print(f"  MC wide-eta scaling (|eta|<1.75 uncut vs <0.8): S_rat={np.round(S175_over_S08_mc[[4,6,9]],2)}, "
          f"B_rat={np.round(B175_over_B08_mc[[4,6,9]],2)}, (S/B)_rat={np.round(sb_ratio_mc_175_over_08[[4,6,9]],3)} at M=0.70,0.85,1.20")
    print(f"  MC wide-eta scaling (|eta|<1.75, |deta|<1.6):   (S/B)_rat={np.round(sb_ratio_mc_175_d16_over_08[[4,6,9]],3)} at M=0.70,0.85,1.20")

    # Published LoI Sec. 3.3.3.1 central 0-10% (|eta_e|<0.8, 5.6 nb^-1) and primary 6-year
    # central midrapidity benchmark (|eta_e|<0.8, 35 nb^-1; Table 2 exact 33.6 nb^-1)
    em_1yr = emod.build_alice3_covariance(yt0, l0, Ms, dMs, pTs, dpTs, acc_grids_08, L_int_nb=5.6, corr_regime="nominal")
    em_6yr = emod.build_alice3_covariance(yt0, l0, Ms, dMs, pTs, dpTs, acc_grids_08, L_int_nb=35.0, corr_regime="nominal")
    em_6yr_33p6 = emod.build_alice3_covariance(yt0, l0, Ms, dMs, pTs, dpTs, acc_grids_08, L_int_nb=33.6, corr_regime="nominal")

    # Author full-barrel extrapolations (|eta_e|<1.75, 35 nb^-1): constant-S/B, matched |deta|<1.6, & uncut MC S/B
    em_6yr_extrap_constSB = emod.build_alice3_covariance(yt0, l0, Ms, dMs, pTs, dpTs, acc_grids_175, L_int_nb=35.0, corr_regime="nominal")
    em_6yr_extrap_deta1p6 = emod.build_alice3_covariance(yt0, l0, Ms, dMs, pTs, dpTs, acc_grids_175_d16, L_int_nb=35.0, corr_regime="nominal", sb_scale=sb_ratio_mc_175_d16_over_08)
    em_6yr_extrap_mcSB = emod.build_alice3_covariance(yt0, l0, Ms, dMs, pTs, dpTs, acc_grids_175, L_int_nb=35.0, corr_regime="nominal", sb_scale=sb_ratio_mc_175_over_08)

    # Inclusive (ALICE Run 2-like unsubtracted cocktail, no DCA cut) covariance on primary A3_6yr (|eta_e|<0.8)
    yt0_inc, l0_inc, _ = combine_components(g_H0_nom, use_H1=False, cock_2d=cock_2d)
    Sig_6yr_inc = emod.build_inclusive_covariance(yt0_inc, l0_inc, yt0, em_6yr, Ms, pTs, corr_regime="nominal")

    # Validate against ALICE 3 LoI Figs. 53 & 55 (|eta_e|<0.8, PF1, eps_pair=0.55)
    loi_fig53_ref = {0.50: 2.2e-2, 0.70: 2.4e-2, 0.85: 8.5e-3, 1.05: 4.0e-3, 1.20: 2.6e-3, 1.50: 1.0e-3}
    loi_fig55_ref = {0.50: 1.1e-2, 0.70: 1.2e-2, 0.85: 5.5e-3, 1.20: 2.7e-3, 1.50: 1.8e-3}
    loi_validation = []
    for i, M in enumerate(Ms):
        if M in loi_fig53_ref:
            raw_th = float(np.sum(em_1yr["N_exc"][i]) / (em_1yr["N_ev"] * dMs[i]))
            S_1d = float(np.sum(em_1yr["S_raw"][i]) / (em_1yr["N_ev"] * dMs[i]))
            B_1d = float(np.sum(em_1yr["B_comb"][i]) / (em_1yr["N_ev"] * dMs[i]))
            sig_per = S_1d / np.sqrt(S_1d + 2.0 * B_1d)
            loi_validation.append({
                "M_GeV": float(M),
                "model_raw_thermal_dNdM": raw_th,
                "LoI_Fig53_raw_thermal": loi_fig53_ref[M],
                "model_sig_per_sqrtNev_dM": sig_per,
                "LoI_Fig55_sig": loi_fig55_ref.get(M),
            })

    # ------------------------------------------------------------------
    # STEP D: Consistent Observable Comparison & Correlation / Reconciliation Audit
    # ------------------------------------------------------------------
    print("\n[Step D] Consistent 1D & 2D observable comparison under ONE unified covariance matrix...")
    th0_exc = np.array([0.160, 1.0, 1.0, 1.0, 1.0])
    pr_exc = np.array([0.0125, 0.25, 0.20, 0.25, 0.35])
    b_exc = [(0.150, 0.175), (0.4, 2.0), (0.5, 1.8), (0.5, 1.8), (0.3, 2.0)]

    th0_inc = np.array([0.160, 1.0, 1.0, 1.0, 1.0, 1.0])
    pr_inc = np.array([0.0125, 0.25, 0.20, 0.25, 0.35, 0.12])
    b_inc = b_exc + [(0.6, 1.4)]

    obs_list = ["dNdM", "dNdM_pol1d", "Teff", "slope_M", "ln_d2N_dMdpT", "d2N_dMdpT", "lambda_HX", "combined_yield_pol"]

    obs_comparison = {
        "ALICE3_6yr": {},
        "ALICE3_6yr_33p6nb": {},
        "ALICE3_1yr": {},
        "ALICE3_6yr_barrel_extrap_constSB": {},
        "ALICE3_6yr_barrel_extrap_deta1p6": {},
        "ALICE3_6yr_barrel_extrap_mcSB": {},
    }
    rel_1d_summary = {}
    for btag, em_cur, sig_inc_cur in [
        ("ALICE3_6yr", em_6yr, Sig_6yr_inc),
        ("ALICE3_6yr_33p6nb", em_6yr_33p6, None),
        ("ALICE3_1yr", em_1yr, None),
        ("ALICE3_6yr_barrel_extrap_constSB", em_6yr_extrap_constSB, None),
        ("ALICE3_6yr_barrel_extrap_deta1p6", em_6yr_extrap_deta1p6, None),
        ("ALICE3_6yr_barrel_extrap_mcSB", em_6yr_extrap_mcSB, None),
    ]:
        for pmode in ["isotropic_vec", "pwave_pipi", "inmed_split_L"]:
            g1 = g_H1_modes[pmode]
            obs_comparison[btag][pmode] = {}
            res_exc, rel_1d_e = eval_obs_suite(
                em_cur["Sigma_tot"], g_H0_nom, g1, get_H0_map, Ms, pTs, dpTs,
                obs_list, th0_exc, pr_exc, b_exc, cock_2d=None, n_restarts=2, compute_kappa_req=True
            )
            obs_comparison[btag][pmode]["excess"] = res_exc
            if pmode == "isotropic_vec":
                rel_1d_summary[btag] = rel_1d_e.tolist()
            # Strict Data Processing Inequality checks under ONE covariance matrix!
            assert res_exc["dNdM"]["fisher_dchi2"] <= res_exc["d2N_dMdpT"]["fisher_dchi2"] + 1e-5
            assert res_exc["d2N_dMdpT"]["fisher_dchi2"] <= res_exc["combined_yield_pol"]["fisher_dchi2"] + 1e-5
            assert res_exc["dNdM_pol1d"]["fisher_dchi2"] <= res_exc["combined_yield_pol"]["fisher_dchi2"] + 1e-5
            assert res_exc["lambda_HX"]["fisher_dchi2"] <= res_exc["combined_yield_pol"]["fisher_dchi2"] + 1e-5
            assert res_exc["slope_M"]["fisher_dchi2"] <= res_exc["ln_d2N_dMdpT"]["fisher_dchi2"] + 1e-5
            assert res_exc["Teff"]["fisher_dchi2"] <= res_exc["d2N_dMdpT"]["fisher_dchi2"] + 1e-5

            if sig_inc_cur is not None:
                res_inc, _ = eval_obs_suite(
                    sig_inc_cur, g_H0_nom, g1, get_H0_map, Ms, pTs, dpTs,
                    obs_list, th0_inc, pr_inc, b_inc, cock_2d=cock_2d, n_restarts=2, compute_kappa_req=True
                )
                obs_comparison[btag][pmode]["inclusive"] = res_inc

        print(f"\n  --- {btag} (isotropic_vec, excess) | 1D rel err M=0.70: {100*rel_1d_summary[btag][4]:.2f}% ---")
        print(f"  1D dN/dM rel err [%]: {np.round(100*np.array(rel_1d_summary[btag]), 2)}")
        for obs in obs_list:
            v = obs_comparison[btag]["isotropic_vec"]["excess"][obs]
            s1d3 = f"{100*v['sig1D_070_req_3sig']:.2f}%" if v["sig1D_070_req_3sig"] is not None else "N/A"
            k3s = f"{v['kappa_req_3sig']:.2f}" if v["kappa_req_3sig"] is not None else "N/A"
            print(f"    {obs:20s}: raw={v['raw_dchi2']:6.2f}, fish={v['fisher_dchi2']:5.2f}, prof={v['prof_dchi2']:5.2f} ({np.sqrt(v['prof_dchi2']):.2f}s), eta={v['eta_deg']:.3f}, k3={k3s:>4s}, 1D_req3={s1d3}")
        for pm in ("pwave_pipi", "inmed_split_L"):
            vc = obs_comparison[btag][pm]["excess"]["combined_yield_pol"]
            vl = obs_comparison[btag][pm]["excess"]["lambda_HX"]
            print(f"    [{pm:13s}] lam: prof={vl['prof_dchi2']:5.2f} | comb: prof={vc['prof_dchi2']:5.2f} ({np.sqrt(vc['prof_dchi2']):.2f}s), k3={vc['kappa_req_3sig']:.2f}")

    # D2: Error-model & systematic-correlation sensitivity + Reviewer Reconciliation Audit
    print("\n[Step D2] Systematic-correlation sensitivity & reviewer reconciliation audit...")
    obs_short = ["dNdM", "dNdM_pol1d", "d2N_dMdpT", "lambda_HX", "combined_yield_pol"]
    g1_iso = g_H1_modes["isotropic_vec"]
    corr_sensitivity = {}
    for cname, eta_m, L_i, kw in [
        ("A3_6yr_nominal",                 0.80, 35.0, dict(corr_regime="nominal",      sig_pol_acc=0.03)),
        ("A3_6yr_33p6nb_table2",           0.80, 33.6, dict(corr_regime="nominal",      sig_pol_acc=0.03)),
        ("A3_6yr_conservative_corr",       0.80, 35.0, dict(corr_regime="conservative", sig_pol_acc=0.03)),
        ("A3_6yr_long_range_corr",         0.80, 35.0, dict(corr_regime="long_range",   sig_pol_acc=0.03)),
        ("A3_6yr_blockM_corrpT",           0.80, 35.0, dict(corr_regime="blockM_corrpT",sig_pol_acc=0.03)),
        ("A3_6yr_uncorrelated_syst",       0.80, 35.0, dict(corr_regime="uncorrelated", sig_pol_acc=0.03)),
        ("A3_6yr_pol_acc_0.015",           0.80, 35.0, dict(corr_regime="nominal",      sig_pol_acc=0.015)),
        ("A3_6yr_pol_acc_0.050",           0.80, 35.0, dict(corr_regime="nominal",      sig_pol_acc=0.05)),
        ("A3_6yr_b_bkg_5e-4",              0.80, 35.0, dict(corr_regime="nominal",      b_bkg=5e-4)),
        ("A3_6yr_sig_eff_loc_0.04",        0.80, 35.0, dict(corr_regime="nominal",      sig_eff_loc=0.04)),
        ("A3_6yr_Tcomb_0.16",              0.80, 35.0, dict(corr_regime="nominal",      T_comb=0.16)),
        ("A3_6yr_Tcomb_0.25",              0.80, 35.0, dict(corr_regime="nominal",      T_comb=0.25)),
        ("A3_6yr_dlam_bs_0.0",             0.80, 35.0, dict(corr_regime="nominal",      dlam_bs=0.0)),
        ("A3_6yr_dlam_bs_0.6",             0.80, 35.0, dict(corr_regime="nominal",      dlam_bs=0.60)),
        ("A3_6yr_syst_scale_0.70",         0.80, 35.0, dict(corr_regime="nominal",      syst_scale=0.70)),
        ("A3_6yr_Lint_100nb",              0.80, 100.0,dict(corr_regime="nominal",      sig_pol_acc=0.03)),
        ("A3_6yr_barrel_extrap_constSB",   1.75, 35.0, dict(corr_regime="nominal",      sig_pol_acc=0.03)),
        ("A3_6yr_barrel_extrap_deta1p6",   1.75, 35.0, dict(corr_regime="nominal",      sig_pol_acc=0.03, sb_scale=sb_ratio_mc_175_d16_over_08)),
        ("A3_6yr_barrel_extrap_mcSB",      1.75, 35.0, dict(corr_regime="nominal",      sig_pol_acc=0.03, sb_scale=sb_ratio_mc_175_over_08)),
        ("A3_1yr_nominal",                 0.80, 5.6,  dict(corr_regime="nominal",      sig_pol_acc=0.03)),
        ("A3_1yr_conservative_corr",       0.80, 5.6,  dict(corr_regime="conservative", sig_pol_acc=0.03)),
        ("A3_1yr_blockM_corrpT",           0.80, 5.6,  dict(corr_regime="blockM_corrpT",sig_pol_acc=0.03)),
        ("A3_1yr_uncorrelated_syst",       0.80, 5.6,  dict(corr_regime="uncorrelated", sig_pol_acc=0.03)),
    ]:
        if cname == "A3_6yr_barrel_extrap_deta1p6":
            ag = acc_grids_175_d16
        else:
            ag = acc_grids_175 if eta_m > 1.0 else acc_grids_08
        em_s = emod.build_alice3_covariance(yt0, l0, Ms, dMs, pTs, dpTs, ag, L_int_nb=L_i, **kw)
        rs, r1d = eval_obs_suite(em_s["Sigma_tot"], g_H0_nom, g1_iso, get_H0_map, Ms, pTs, dpTs,
                                 obs_short, th0_exc, pr_exc, b_exc, n_restarts=1, compute_kappa_req=False)
        corr_sensitivity[cname] = {
            "rel_1d_070": float(r1d[4]),
            "rel_1d_med_04_13": float(np.median(r1d[[1, 2, 3, 4, 6, 7, 9]])),
            "dNdM_prof": rs["dNdM"]["prof_dchi2"],
            "dNdM_fish": rs["dNdM"]["fisher_dchi2"],
            "dNdM_pol1d_prof": rs["dNdM_pol1d"]["prof_dchi2"],
            "y2d_prof": rs["d2N_dMdpT"]["prof_dchi2"],
            "lam_prof": rs["lambda_HX"]["prof_dchi2"],
            "comb_prof": rs["combined_yield_pol"]["prof_dchi2"],
            "comb_fish": rs["combined_yield_pol"]["fisher_dchi2"],
            "comb_over_dNdM": rs["combined_yield_pol"]["prof_dchi2"] / max(rs["dNdM"]["prof_dchi2"], 1e-30),
        }
        cs = corr_sensitivity[cname]
        print(f"  {cname:28s}: 1D(0.7)={100*cs['rel_1d_070']:4.2f}% | dNdM={cs['dNdM_prof']:5.2f} | y2d={cs['y2d_prof']:5.2f} | lam={cs['lam_prof']:4.2f} | comb={cs['comb_prof']:5.2f} ({np.sqrt(cs['comb_prof']):.2f}s) | ratio={cs['comb_over_dNdM']:.2f}x")

    # Published LoI Sec. 3.3.3.2 semi-central 30-50% Pb-Pb configuration (|eta_e|<1.75, 35 nb^-1, 20% width)
    fb_alice_3050 = fp.FireballCalculator(fp.FIREBALL_ALICE_502_30_50, qgp, twin, n_tau=36, n_r=5, n_phi=10, n_eta=12)
    gm_3050, _ = make_Tsw_interpolator(fb_alice_3050, Ms, pTs, Tsw_grid)
    g0_3050 = gm_3050(0.160, 1.0)
    g1_3050 = fb_alice_3050.compute_grid(Ms, pTs, T_sw=0.160, include_H1=True, m_star=0.775, Gamma=0.35, A_rho_frac=0.5, T_max=0.465, pol_mode="isotropic_vec", c_L=1.0)
    y0_3050, l0_3050, _ = combine_components(g0_3050, use_H1=False)
    ag175_3050 = emod.compute_acceptance_grids(Ms, pTs, l0_3050, eta_e_max=1.75, pT_e_min=0.2)
    th_rat_30 = np.sum(y0_3050 * dpTs[None, :] * acc_grids_08[0], axis=1) / np.maximum(S08_mc, 1e-30)
    lf_mult_30 = (426.0 / 1943.0) / np.maximum(th_rat_30, 1e-30)
    hf_mult_30 = (263.0 / 1501.0) / np.maximum(th_rat_30, 1e-30)
    lf0_sum = emod.LOI_LF_ETA_RAT + emod.LOI_LF_OM_RAT + emod.LOI_LF_PHI_RAT
    Sraw_rat_30 = (th_rat_30 * (1.0 + lf0_sum * lf_mult_30 + emod.LOI_HF_RAT_1D * hf_mult_30)) / (1.0 + lf0_sum + emod.LOI_HF_RAT_1D) * S175_over_S08_mc
    sb_mult_30 = Sraw_rat_30 / np.maximum((426.0 / 1943.0)**2 * B175_over_B08_mc, 1e-30)
    em_3050 = emod.build_alice3_covariance(
        y0_3050, l0_3050, Ms, dMs, pTs, dpTs, ag175_3050,
        L_int_nb=35.0, cent_frac=0.20, corr_regime="nominal",
        sb_scale=sb_mult_30, hf_rat_1d=emod.LOI_HF_RAT_1D * hf_mult_30, lf_scale=lf_mult_30,
    )
    rs_3050, r1d_3050 = eval_obs_suite(em_3050["Sigma_tot"], g0_3050, g1_3050, gm_3050, Ms, pTs, dpTs,
                                       obs_short, th0_exc, pr_exc, b_exc, n_restarts=1, compute_kappa_req=False)
    mm_q30 = (Ms >= 0.6) & (Ms <= 1.0)
    qfrac_3050 = float(np.sum(g0_3050["y_q0"][mm_q30, :] * dpTs[None, :]) / np.sum((g0_3050["y_q0"] + g0_3050["y_had"] + g0_3050["y_fo"])[mm_q30, :] * dpTs[None, :]))
    corr_sensitivity["A3_6yr_semicentral_30_50"] = {
        "T0_MeV": fb_alice_3050.traj["T0"] * 1000.0,
        "tau_fo_fm": fb_alice_3050.traj["tau_fo"],
        "QGP_frac_0.6_1.0": qfrac_3050,
        "rel_1d_070": float(r1d_3050[4]),
        "rel_1d_med_04_13": float(np.median(r1d_3050[[1, 2, 3, 4, 6, 7, 9]])),
        "med_pol_err": float(np.median(em_3050["sig_l_tot"])),
        "dNdM_prof": rs_3050["dNdM"]["prof_dchi2"],
        "dNdM_fish": rs_3050["dNdM"]["fisher_dchi2"],
        "dNdM_pol1d_prof": rs_3050["dNdM_pol1d"]["prof_dchi2"],
        "y2d_prof": rs_3050["d2N_dMdpT"]["prof_dchi2"],
        "lam_prof": rs_3050["lambda_HX"]["prof_dchi2"],
        "comb_prof": rs_3050["combined_yield_pol"]["prof_dchi2"],
        "comb_fish": rs_3050["combined_yield_pol"]["fisher_dchi2"],
        "comb_over_dNdM": rs_3050["combined_yield_pol"]["prof_dchi2"] / max(rs_3050["dNdM"]["prof_dchi2"], 1e-30),
    }
    cs30 = corr_sensitivity["A3_6yr_semicentral_30_50"]
    print(f"  A3_6yr_semicentral_30_50    : T0={cs30['T0_MeV']:.1f} MeV, QGP={qfrac_3050:.2f}, 1D(0.7)={100*cs30['rel_1d_070']:4.2f}% | dNdM={cs30['dNdM_prof']:5.2f} | y2d={cs30['y2d_prof']:5.2f} | lam={cs30['lam_prof']:4.2f} | comb={cs30['comb_prof']:5.2f} ({np.sqrt(cs30['comb_prof']):.2f}s) | ratio={cs30['comb_over_dNdM']:.2f}x")

    # Drop low-acceptance (M=0.30, pT=0.30) polarization bin stability check
    keep_no00 = np.ones(2 * len(Ms) * len(pTs), dtype=bool)
    keep_no00[len(Ms) * len(pTs)] = False
    Sig_no00 = em_6yr["Sigma_tot"][np.ix_(keep_no00, keep_no00)]
    yt1_i, l1_i, _ = combine_components(g1_iso, use_H1=True)
    x1_no00 = np.concatenate([yt1_i.ravel(), l1_i.ravel()])[keep_no00]
    def _ef_no00(th):
        mp = get_H0_map(th[0], th[3])
        y, l, _ = combine_components(mp, th[1], th[2], th[4], use_H1=False)
        return np.concatenate([y.ravel(), l.ravel()])[keep_no00]
    r_no00 = emod.fisher_and_profile_cov(_ef_no00, th0_exc, pr_exc, x1_no00, Sig_no00, True, b_exc, n_restarts=1)
    drop_pol00_diff = float(r_no00["prof_dchi2"] - obs_comparison["ALICE3_6yr"]["isotropic_vec"]["excess"]["combined_yield_pol"]["prof_dchi2"])
    print(f"  Drop (M=0.30, pT=0.30) pol bin check: prof={r_no00['prof_dchi2']:.6f} (diff={drop_pol00_diff:+.6f})")

    # Explicit Reviewer Reconciliation Benchmarks (diagonal 8%/0.05 propagated vs 1D-8% pT-sharing)
    y1d_0 = np.sum(yt0 * dpTs[None, :], axis=1)
    w_pt = (yt0 * dpTs[None, :]) / y1d_0[:, None]
    reconcil = {}
    for rname, sy_mat, sl_mat in [
        ("v1_diag_8pct_005_consistent_1D", 0.08 * yt0, np.full_like(yt0, 0.05)),
        ("shared_1D_8pct_const_rel_pol005", (0.08 / np.sqrt(np.sum(w_pt**2, axis=1))[:, None]) * yt0, np.full_like(yt0, 0.05)),
        ("shared_1D_8pct_poisson_pol005", (0.08 * y1d_0[:, None] * np.sqrt(w_pt)) / dpTs[None, :], np.full_like(yt0, 0.05)),
        ("shared_1D_8pct_const_rel_pol1yr", (0.08 / np.sqrt(np.sum(w_pt**2, axis=1))[:, None]) * yt0, em_1yr["sig_l_tot"]),
    ]:
        Sig_d = np.diag(np.concatenate([sy_mat.ravel(), sl_mat.ravel()])**2)
        rs, r1d = eval_obs_suite(Sig_d, g_H0_nom, g1_iso, get_H0_map, Ms, pTs, dpTs,
                                 obs_short, th0_exc, pr_exc, b_exc, n_restarts=2, compute_kappa_req=False)
        reconcil[rname] = {
            "rel_1d_range": [float(np.min(r1d)), float(np.max(r1d))],
            "dNdM_prof": rs["dNdM"]["prof_dchi2"],
            "dNdM_fish": rs["dNdM"]["fisher_dchi2"],
            "y2d_prof": rs["d2N_dMdpT"]["prof_dchi2"],
            "lam_prof": rs["lambda_HX"]["prof_dchi2"],
            "comb_prof": rs["combined_yield_pol"]["prof_dchi2"],
            "comb_fish": rs["combined_yield_pol"]["fisher_dchi2"],
            "comb_over_dNdM": rs["combined_yield_pol"]["prof_dchi2"] / max(rs["dNdM"]["prof_dchi2"], 1e-30),
        }
        rc = reconcil[rname]
        print(f"  [Reconcil] {rname:32s}: 1D_err={100*rc['rel_1d_range'][0]:.1f}-{100*rc['rel_1d_range'][1]:.1f}% | dNdM={rc['dNdM_prof']:5.2f} | y2d={rc['y2d_prof']:5.2f} | lam={rc['lam_prof']:4.2f} | comb={rc['comb_prof']:5.2f} | ratio={rc['comb_over_dNdM']:.2f}x")

    # D3: First-principles kinematic combinatorial pairing, single-e efficiency-tilt
    #     Physical Factor model, ALICE Run 4 (ITS3), pT-rebinning ladder, & paired Toy MC
    print("\n[Step D3] First-principles kinematic bkg, physical factor model, ITS3, rebinning ladder, & paired Toy MC...")
    dY_eff_m, dL_eff_m = emod.single_e_efficiency_modes(Ms, pTs, l0, eta_e_max=0.80, pT_e_min=0.20)
    quad_dL_eff = np.sqrt(np.sum(dL_eff_m**2, axis=0))
    med_dL_eff = float(np.median(quad_dL_eff[1:]))
    p90_dL_eff = float(np.percentile(quad_dL_eff[1:], 90))
    print(f"  Single-e efficiency tilt (|eta|<0.8) -> induced dlam_eff (M>=0.40): median={med_dL_eff:.4f}, p90={p90_dL_eff:.4f} (justifies nominal 0.03!)")

    # Test primary ALICE3_6yr (|eta|<0.8) OU model with MC-derived Kpol_MC & median |dlam/deps|
    ag08_mc = (acc_grids_08[0], mc_bkg_08["Kpol_MC"], acc_grids_08[2])
    med_dlam_deps = float(np.median(np.abs(mc_bkg_08["dlam_deps"][1:])))
    em_6yr_mcbkg = emod.build_alice3_covariance(yt0, l0, Ms, dMs, pTs, dpTs, ag08_mc, L_int_nb=35.0, corr_regime="nominal", dlam_bs=med_dlam_deps)
    r_mcbkg, _ = eval_obs_suite(em_6yr_mcbkg["Sigma_tot"], g_H0_nom, g1_iso, get_H0_map, Ms, pTs, dpTs,
                                obs_short, th0_exc, pr_exc, b_exc, n_restarts=1, compute_kappa_req=False)
    print(f"  ALICE3_6yr (|eta|<0.8) w/ MC Kpol_MC & |dlam/deps|={med_dlam_deps:.2f}: dNdM={r_mcbkg['dNdM']['prof_dchi2']:.2f}, y2d={r_mcbkg['d2N_dMdpT']['prof_dchi2']:.2f}, lam={r_mcbkg['lambda_HX']['prof_dchi2']:.2f}, comb={r_mcbkg['combined_yield_pol']['prof_dchi2']:.2f}")

    # Zero-kernel Physical Factor covariance model (|eta|<0.8, 35 nb^-1)
    Sig_factor = emod.build_physical_factor_covariance(em_6yr, yt0, l0, Ms, pTs, dpTs, mc_bkg_08, dY_eff_m, dL_eff_m)
    r_factor, r1d_factor = eval_obs_suite(Sig_factor, g_H0_nom, g1_iso, get_H0_map, Ms, pTs, dpTs,
                                          obs_list, th0_exc, pr_exc, b_exc, n_restarts=2, compute_kappa_req=True)
    print(f"  Physical Factor model (zero corr-length params): 1D(0.7)={100*r1d_factor[4]:.2f}% | dNdM={r_factor['dNdM']['prof_dchi2']:.2f}, y2d={r_factor['d2N_dMdpT']['prof_dchi2']:.2f}, lam={r_factor['lambda_HX']['prof_dchi2']:.2f}, comb={r_factor['combined_yield_pol']['prof_dchi2']:.2f} ({np.sqrt(r_factor['combined_yield_pol']['prof_dchi2']):.2f}s), ratio={r_factor['combined_yield_pol']['prof_dchi2']/r_factor['dNdM']['prof_dchi2']:.2f}x")

    # ALICE Run 4 (ITS3) benchmark (LoI Fig. 60)
    em_its3 = emod.build_its3_covariance(yt0, l0, Ms, dMs, pTs, dpTs, acc_grids_08)
    r_its3, r1d_its3 = eval_obs_suite(em_its3["Sigma_tot"], g_H0_nom, g1_iso, get_H0_map, Ms, pTs, dpTs,
                                      obs_short, th0_exc, pr_exc, b_exc, n_restarts=1, compute_kappa_req=False)
    print(f"  ALICE Run 4 (ITS3, 10 nb^-1, |eta|<0.8): 1D(0.7)={100*r1d_its3[4]:.1f}%, 1D(1.2)={100*r1d_its3[9]:.1f}% | dNdM={r_its3['dNdM']['prof_dchi2']:.2f}, y2d={r_its3['d2N_dMdpT']['prof_dchi2']:.2f}, lam={r_its3['lambda_HX']['prof_dchi2']:.2f}, comb={r_its3['combined_yield_pol']['prof_dchi2']:.2f} ({np.sqrt(r_its3['combined_yield_pol']['prof_dchi2']):.2f}s)")

    # Consistent pT-rebinning ladder (12x1 -> 12x2 -> 12x3 -> 12x6)
    rebin_ou = emod.evaluate_rebinning_ladder(em_6yr["Sigma_tot"], g_H0_nom, g1_iso, get_H0_map, combine_components, Ms, pTs, dpTs, th0_exc, pr_exc, b_exc)
    rebin_fac = emod.evaluate_rebinning_ladder(Sig_factor, g_H0_nom, g1_iso, get_H0_map, combine_components, Ms, pTs, dpTs, th0_exc, pr_exc, b_exc)
    for row in rebin_ou:
        print(f"  [Rebin OU ] {row['scheme']:12s} ({row['n_bins']:2d} bins): med_Y={100*row['med_rel_y_err']:4.1f}% med_l={row['med_pol_err']:.3f} | yld={row['yield_prof']:5.2f} | comb={row['comb_prof']:5.2f}")

    # Paired correlated pseudo-experiment (toy MC) validation (N_toy = 400)
    toy_mc_val = emod.run_paired_toy_mc_validation(em_6yr["Sigma_tot"], g_H0_nom, g1_iso, get_H0_map, combine_components, Ms, pTs, dpTs, th0_exc, pr_exc, b_exc, n_toys=400, seed=2026)
    for obs_t, vt in toy_mc_val["observables"].items():
        print(f"  [Toy-MC 400] {obs_t:18s}: H0 P(>0)={vt['H0_frac_pos']:.3f}, q95={vt['H0_q95']:.2f} | H1* med q0={vt['H1_q0_median']:.2f} -> Z={vt['H1_Z_median']:.2f}s [{vt['H1_Z_p16']:.2f},{vt['H1_Z_p84']:.2f}] | P(>=3s)={100*vt['H1_power_3sig']:.1f}%")
    print(f"  [Toy-MC 400] Paired win-rate under H1*: P(comb > dNdM)={100*toy_mc_val['paired_win_comb_over_dNdM']:.1f}%, P(y2d > dNdM)={100*toy_mc_val['paired_win_y2d_over_dNdM']:.1f}%")

    # ------------------------------------------------------------------
    # STEP E: Optimal (M, pT) Window Mapping under Unified ALICE3_6yr Covariance
    # ------------------------------------------------------------------
    print("\n[Step E] Mapping full-covariance leave-one-bin-out Fisher info over (M, pT) [ALICE3_6yr]...")
    yt1, l1, _ = combine_components(g1_iso, use_H1=True)
    rel_dy = (yt1 - yt0) / np.maximum(yt0, 1e-30)
    dlam_iso = l1 - l0
    dlam_pw = combine_components(g_H1_modes["pwave_pipi"], use_H1=True)[1] - l0
    dlam_sp = combine_components(g_H1_modes["inmed_split_L"], use_H1=True)[1] - l0

    n_cells = len(Ms) * len(pTs)
    Sig6 = em_6yr["Sigma_tot"]
    x0_c = np.concatenate([yt0.ravel(), l0.ravel()])
    x1_c = np.concatenate([yt1.ravel(), l1.ravel()])
    diff_c = x1_c - x0_c

    def eval_comb_exc(th):
        mp = get_H0_map(th[0], th[3])
        y, l, _ = combine_components(mp, th[1], th[2], th[4], use_H1=False)
        return np.concatenate([y.ravel(), l.ravel()])

    J_full = np.zeros((2 * n_cells, len(th0_exc)))
    steps_j = np.array([0.002, 0.01, 0.01, 0.01, 0.01])
    for k in range(len(th0_exc)):
        tp = th0_exc.copy(); tm = th0_exc.copy()
        tp[k] += steps_j[k]; tm[k] -= steps_j[k]
        J_full[:, k] = (eval_comb_exc(tp) - eval_comb_exc(tm)) / (tp[k] - tm[k])

    P_inv = np.diag(1.0 / pr_exc**2)
    def I_eff_subset(mask: np.ndarray) -> float:
        Sm = Sig6[np.ix_(mask, mask)]
        dm = diff_c[mask]; Jm = J_full[mask, :]
        d_s, L_r, _ = emod._cholesky_equilibrated(Sm)
        wd = np.linalg.solve(L_r, dm / d_s)
        WJ = np.linalg.solve(L_r, Jm / d_s[:, None])
        I_tt = WJ.T @ WJ + P_inv
        I_ts = WJ.T @ wd
        return float(np.dot(wd, wd) - I_ts @ np.linalg.solve(I_tt, I_ts))

    I_eff_full = I_eff_subset(np.ones(2 * n_cells, dtype=bool))
    I_loo_map = np.zeros((len(Ms), len(pTs)))
    I_raw_y_map = ((yt1 - yt0) / (yt0 * em_6yr["sig_y_tot_rel"]))**2
    I_raw_l_map = ((l1 - l0) / em_6yr["sig_l_tot"])**2
    loo_ranked = []
    for i in range(len(Ms)):
        for j in range(len(pTs)):
            iy = i * len(pTs) + j
            il = n_cells + iy
            mask = np.ones(2 * n_cells, dtype=bool)
            mask[iy] = False; mask[il] = False
            di = max(0.0, I_eff_full - I_eff_subset(mask))
            I_loo_map[i, j] = di
            loo_ranked.append({
                "M_GeV": float(Ms[i]), "pT_GeV": float(pTs[j]),
                "dI_eff": float(di), "rel_dy": float(rel_dy[i, j]),
                "lam_H0": float(l0[i, j]), "dlam_iso": float(dlam_iso[i, j]),
                "sig_y_tot_rel": float(em_6yr["sig_y_tot_rel"][i, j]),
                "sig_l_tot": float(em_6yr["sig_l_tot"][i, j]),
            })
    loo_ranked.sort(key=lambda r: r["dI_eff"], reverse=True)
    print(f"  Full I_eff (ALICE3_6yr) = {I_eff_full:.3f}; Top 6 bins:")
    for r in loo_ranked[:6]:
        print(f"    (M={r['M_GeV']:5.3f}, pT={r['pT_GeV']:4.2f}): dI_eff={r['dI_eff']:.3f}, dY/Y={100*r['rel_dy']:+5.2f}% (sig={100*r['sig_y_tot_rel']:4.1f}%), dlam={r['dlam_iso']:+6.3f} (sig={r['sig_l_tot']:.3f})")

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
        rw, _ = eval_obs_suite(Sig6, g_H0_nom, g1_iso, get_H0_map, Ms, pTs, dpTs,
                               ["combined_yield_pol"], th0_exc, pr_exc, b_exc,
                               n_restarts=1, compute_kappa_req=False, m_mask=mm, pt_mask=pm)
        win_results[wname] = rw["combined_yield_pol"]
        v = win_results[wname]
        print(f"  Window {wname:28s}: raw={v['raw_dchi2']:5.2f}, fisher={v['fisher_dchi2']:5.2f}, prof={v['prof_dchi2']:5.2f}, eta={v['eta_deg']:.3f}")

    # ------------------------------------------------------------------
    # STEP F: Parameter Scan over (A_rho, Gamma), Ablations & Cross-Energy
    # ------------------------------------------------------------------
    print("\n[Step F] Scanning (A_rho_frac, Gamma) under unified ALICE 3 covariance & Run 2-like baseline...")
    Sig_run2 = emod.build_current_run2like_covariance(yt0, Ms, pTs, rel_stat=0.20, rel_syst=0.25)
    Sig_run2_full = np.zeros((2 * n_cells, 2 * n_cells))
    Sig_run2_full[:n_cells, :n_cells] = Sig_run2
    Sig_run2_full[n_cells:, n_cells:] = np.diag(np.full(n_cells, 0.25**2))

    scan_results = []
    for Gam in [0.20, 0.35, 0.50]:
        for A_f in [0.15, 0.30, 0.50, 0.80, 1.20]:
            gs = g1_iso if (Gam == 0.35 and A_f == 0.50) else fb_alice.compute_grid(
                Ms, pTs, T_sw=0.160, include_H1=True, m_star=0.775, Gamma=Gam,
                A_rho_frac=A_f, T_max=0.465, pol_mode="isotropic_vec", c_L=1.0
            )
            r6, _ = eval_obs_suite(em_6yr["Sigma_tot"], g_H0_nom, gs, get_H0_map, Ms, pTs, dpTs,
                                   ["dNdM", "d2N_dMdpT", "combined_yield_pol"], th0_exc, pr_exc, b_exc,
                                   n_restarts=1, compute_kappa_req=True)
            r1, _ = eval_obs_suite(em_1yr["Sigma_tot"], g_H0_nom, gs, get_H0_map, Ms, pTs, dpTs,
                                   ["combined_yield_pol"], th0_exc, pr_exc, b_exc,
                                   n_restarts=1, compute_kappa_req=False)
            rcur, _ = eval_obs_suite(Sig_run2_full, g_H0_nom, gs, get_H0_map, Ms, pTs, dpTs,
                                     ["dNdM", "d2N_dMdpT"], th0_exc, pr_exc, b_exc,
                                     n_restarts=1, compute_kappa_req=False)
            st = twin.solve(T=0.27, m_star=0.775, Gamma=Gam, A_rho_frac=A_f, base_mode="laine")
            row = {
                "Gamma_GeV": Gam, "A_rho_frac": A_f,
                "max_rel_dG_ding_270": st["max_rel_dG_ding"],
                "min_rho_ding_270": st["min_rho_ding_ratio"],
                "dchi2_6yr_dNdM": r6["dNdM"]["fisher_dchi2"],
                "dchi2_6yr_y2d": r6["d2N_dMdpT"]["fisher_dchi2"],
                "dchi2_6yr_comb": r6["combined_yield_pol"]["fisher_dchi2"],
                "dchi2_6yr_comb_prof": r6["combined_yield_pol"]["prof_dchi2"],
                "dchi2_1yr_comb": r1["combined_yield_pol"]["fisher_dchi2"],
                "dchi2_run2like_dNdM": rcur["dNdM"]["prof_dchi2"],
                "dchi2_run2like_y2d": rcur["d2N_dMdpT"]["fisher_dchi2"],
                "dchi2_run2like_y2d_prof": rcur["d2N_dMdpT"]["prof_dchi2"],
                "kappa_req_3sig_comb": r6["combined_yield_pol"]["kappa_req_3sig"],
                "sig1D_070_req_3sig_comb": r6["combined_yield_pol"]["sig1D_070_req_3sig"],
                "sig1D_070_req_3sig_dNdM": r6["dNdM"]["sig1D_070_req_3sig"],
            }
            scan_results.append(row)
            s1d3 = f"{100*row['sig1D_070_req_3sig_comb']:.2f}%" if row["sig1D_070_req_3sig_comb"] is not None else "N/A"
            print(f"  G={Gam:.2f} A={A_f:.2f}: dG_lat={st['max_rel_dG_ding']:.4f} | 6yr: 1D={row['dchi2_6yr_dNdM']:5.2f} y2d={row['dchi2_6yr_y2d']:5.2f} comb={row['dchi2_6yr_comb']:5.2f} | 1yr={row['dchi2_1yr_comb']:5.2f} | cur={row['dchi2_run2like_y2d']:4.2f} | 1D_req3={s1d3}")

    # Step F2: Systematic physics ablations (ALL using unified 7-pt Tsw_grid & ALICE3_6yr covariance!)
    print("\n[Step F2] Physics systematic ablations (unified 7-pt Tsw_grid & ALICE3_6yr covariance)...")
    syst_ablations = {}
    for label, kw_h0, kw_h1 in [
        ("baseline_full_cL1_Tmax3Tch", dict(qgp_variant="full", c_L=1.0), dict(T_max=0.465, c_L=1.0, qgp_variant="full", include_omega=True)),
        ("Tmax_2p5Tch_0.388GeV",       dict(qgp_variant="full", c_L=1.0), dict(T_max=0.388, c_L=1.0, qgp_variant="full", include_omega=True)),
        ("Tmax_2p0Tch_0.310GeV",       dict(qgp_variant="full", c_L=1.0), dict(T_max=0.310, c_L=1.0, qgp_variant="full", include_omega=True)),
        ("qgp_wexp_GhiglieriMoore_Og", dict(qgp_variant="wexp", c_L=1.0), dict(T_max=0.465, c_L=1.0, qgp_variant="wexp", include_omega=True)),
        ("qgp_strict_NLO_noLPM",       dict(qgp_variant="nlo",  c_L=1.0), dict(T_max=0.465, c_L=1.0, qgp_variant="nlo",  include_omega=True)),
        ("pol_cL_0.0_pureBorn_rad",    dict(qgp_variant="full", c_L=0.0), dict(T_max=0.465, c_L=0.0, qgp_variant="full", include_omega=True)),
        ("pol_cL_0.5_softer_trans",    dict(qgp_variant="full", c_L=0.5), dict(T_max=0.465, c_L=0.5, qgp_variant="full", include_omega=True)),
        ("pol_cL_2.0_harder_trans",    dict(qgp_variant="full", c_L=2.0), dict(T_max=0.465, c_L=2.0, qgp_variant="full", include_omega=True)),
        ("rho_only_no_omega_partner",  dict(qgp_variant="full", c_L=1.0), dict(T_max=0.465, c_L=1.0, qgp_variant="full", include_omega=False)),
        ("mstar_0.65_dropped_rho",     dict(qgp_variant="full", c_L=1.0), dict(T_max=0.465, c_L=1.0, qgp_variant="full", include_omega=True, m_star=0.65)),
    ]:
        if label in ("baseline_full_cL1_Tmax3Tch", "Tmax_2p5Tch_0.388GeV", "Tmax_2p0Tch_0.310GeV", "rho_only_no_omega_partner", "mstar_0.65_dropped_rho"):
            gm_fn = get_H0_map
        else:
            gm_fn, _ = make_Tsw_interpolator(fb_alice, Ms, pTs, Tsw_grid, **kw_h0)
        g0_s = gm_fn(0.160, 1.0)
        yt0_s, l0_s, _ = combine_components(g0_s, use_H1=False)
        m_st = kw_h1.pop("m_star", 0.775)
        g1_s = g1_iso if label == "baseline_full_cL1_Tmax3Tch" else fb_alice.compute_grid(
            Ms, pTs, T_sw=0.160, include_H1=True, m_star=m_st, Gamma=0.35, A_rho_frac=0.5, pol_mode="isotropic_vec", **kw_h1
        )
        Sig_s = em_6yr["Sigma_tot"] if label in ("baseline_full_cL1_Tmax3Tch", "Tmax_2p5Tch_0.388GeV", "Tmax_2p0Tch_0.310GeV", "rho_only_no_omega_partner", "mstar_0.65_dropped_rho") else emod.build_scaled_fractional_covariance(em_6yr, yt0, yt0_s)
        rs, _ = eval_obs_suite(Sig_s, g0_s, g1_s, gm_fn, Ms, pTs, dpTs,
                               ["dNdM", "d2N_dMdpT", "lambda_HX", "combined_yield_pol"], th0_exc, pr_exc, b_exc,
                               n_restarts=1, compute_kappa_req=False)
        syst_ablations[label] = {
            "dchi2_dNdM": rs["dNdM"]["fisher_dchi2"],
            "dchi2_y2d": rs["d2N_dMdpT"]["fisher_dchi2"],
            "dchi2_lam": rs["lambda_HX"]["fisher_dchi2"],
            "dchi2_comb": rs["combined_yield_pol"]["fisher_dchi2"],
            "dchi2_comb_prof": rs["combined_yield_pol"]["prof_dchi2"],
            "eta_deg_comb": rs["combined_yield_pol"]["eta_deg"],
        }
        sa = syst_ablations[label]
        print(f"  {label:30s}: 1D={sa['dchi2_dNdM']:5.2f} y2d={sa['dchi2_y2d']:5.2f} lam={sa['dchi2_lam']:4.2f} comb={sa['dchi2_comb']:5.2f} (prof={sa['dchi2_comb_prof']:5.2f}) eta={sa['eta_deg_comb']:.3f}")

    # Straw-man LO Born check
    g_born = fb_alice.compute_grid(Ms, pTs, T_sw=0.160, qgp_variant="born", c_L=0.0)
    yb = g_born["y_q0"] + g_born["y_had"] + g_born["y_fo"]
    straw_max_rel = float(np.max(np.abs(yt0 - yb) / np.maximum(yb, 1e-30)))
    print(f"  Straw-man audit: max |NLO+LPM - LO_Born|/LO_Born = {straw_max_rel:.2f}x")

    # Step F3: Cross-energy comparison at fixed ALICE3_6yr fractional detector precision
    print("\n[Step F3] Cross-energy comparison (fixed ALICE3_6yr-equivalent fractional precision)...")
    energy_cmp = {}
    for ename, fbe in [("ALICE_5020", fb_alice), ("STAR_54p4", fb_star54), ("STAR_27", fb_star27), ("NA60_17p3", fb_na60)]:
        gm_e = get_H0_map if ename == "ALICE_5020" else make_Tsw_interpolator(fbe, Ms, pTs, np.array([0.150, 0.160, 0.175]))[0]
        g0e = gm_e(0.160, 1.0)
        g1e = g1_iso if ename == "ALICE_5020" else fbe.compute_grid(
            Ms, pTs, T_sw=0.160, include_H1=True, m_star=0.775, Gamma=0.35, A_rho_frac=0.5, T_max=0.465, pol_mode="isotropic_vec", c_L=1.0
        )
        yt0e, _, _ = combine_components(g0e, use_H1=False)
        Sig_e = em_6yr["Sigma_tot"] if ename == "ALICE_5020" else emod.build_scaled_fractional_covariance(em_6yr, yt0, yt0e)
        re, _ = eval_obs_suite(Sig_e, g0e, g1e, gm_e, Ms, pTs, dpTs,
                               ["dNdM", "d2N_dMdpT", "combined_yield_pol"], th0_exc, pr_exc, b_exc,
                               n_restarts=1, compute_kappa_req=False)
        mm = (Ms >= 0.6) & (Ms <= 1.0)
        qfrac = float(np.sum(g0e["y_q0"][mm, :] * dpTs[None, :]) / np.sum((g0e["y_q0"] + g0e["y_had"] + g0e["y_fo"])[mm, :] * dpTs[None, :]))
        energy_cmp[ename] = {
            "T0_MeV": fbe.traj["T0"]*1000, "tau_fo": fbe.traj["tau_fo"],
            "QGP_frac_0.6_1.0": qfrac,
            "dchi2_dNdM": re["dNdM"]["fisher_dchi2"],
            "dchi2_y2d": re["d2N_dMdpT"]["fisher_dchi2"],
            "dchi2_comb": re["combined_yield_pol"]["fisher_dchi2"],
            "dchi2_comb_prof": re["combined_yield_pol"]["prof_dchi2"],
            "eta_deg": re["combined_yield_pol"]["eta_deg"],
        }
        ec = energy_cmp[ename]
        print(f"  {ename:12s}: T0={ec['T0_MeV']:5.1f} MeV, QGP_frac={qfrac:.2f}, 1D={ec['dchi2_dNdM']:5.2f}, y2d={ec['dchi2_y2d']:5.2f}, comb={ec['dchi2_comb']:5.2f} (prof={ec['dchi2_comb_prof']:5.2f}), eta={ec['eta_deg']:.3f}")

    # ------------------------------------------------------------------
    # STEP G: Convergence Study (One Size Beyond Relied Grid on ALL Discretizations)
    # ------------------------------------------------------------------
    print("\n[Step G] Convergence study (fireball, twin omega, acceptance K_pol, profile restarts)...")
    conv_fb = []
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
    for nw in [150, 250, 400, 800]:
        twc = sm.ConstrainedRhoTwin(qgp, n_w=nw, w_max_T=40.0)
        sc = twc.solve(T=0.27, m_star=0.775, Gamma=0.35, A_rho_frac=0.5, base_mode="laine")
        dr_m = float(np.interp(0.775, sc["w"], sc["delta_rho_GeV2"]))
        conv_nw.append({"n_w": nw, "drho_at_mstar": dr_m, "max_rel_dG_ding": sc["max_rel_dG_ding"], "fsum_rel_err": sc["fsum_rel_err"], "Ding_R42_H1": sc["Ding_R42_H1"]})
        print(f"  Twin n_w={nw:3d}: drho(m*)={dr_m:.6f}, max|dG/G|_Ding={sc['max_rel_dG_ding']:.5f}, fsum={sc['fsum_rel_err']:.2e}")

    conv_acc = []
    for ny, nc, np_ in [(4, 24, 12), (6, 48, 24), (10, 80, 40)]:
        a1, k1, r1 = fp.acceptance_profile_and_Kpol(0.70, 1.50, float(l0[4, 3]), eta_e_max=0.80, pT_e_min=0.2, n_y=ny, n_c=nc, n_p=np_)
        a2, k2, r2 = fp.acceptance_profile_and_Kpol(0.85, 2.60, float(l0[6, 5]), eta_e_max=0.80, pT_e_min=0.2, n_y=ny, n_c=nc, n_p=np_)
        conv_acc.append({
            "grid": f"{ny},{nc},{np_}",
            "acc_070_150": a1, "Kpol_070_150": k1, "rho_070_150": r1,
            "acc_085_260": a2, "Kpol_085_260": k2, "rho_085_260": r2,
        })
        print(f"  Acc/Kpol |eta|<0.8 ({ny:2d},{nc:2d},{np_:2d}): (0.70,1.50) acc={a1:.5f} Kpol={k1:.4f} | (0.85,2.60) acc={a2:.5f} Kpol={k2:.4f}")

    conv_nuis = []
    for n_rst in [1, 3, 6]:
        rr = emod.fisher_and_profile_cov(eval_comb_exc, th0_exc, pr_exc, x1_c, em_6yr["Sigma_tot"], True, b_exc, n_restarts=n_rst)
        conv_nuis.append({"n_restarts": n_rst, "prof_dchi2": rr["prof_dchi2"], "fisher_dchi2": rr["fisher_dchi2"], "cond_corr": rr["cond_corr"]})
        print(f"  Profile n_restarts={n_rst}: prof_dchi2={rr['prof_dchi2']:.6f} (fisher={rr['fisher_dchi2']:.6f}, cond_R={rr['cond_corr']:.1f})")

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
            "Kpol_uniform_4pi": kpol_u,
            "Kpol_uniform_exact": kpol_exact,
            "rho_yl_uniform_4pi": rhoyl_u,
            "max_single_e_pT_grid_GeV": max_pTe_grid,
            "mean_excess_frac_cock2d": float(np.mean(yt0 / (yt0 + cock_2d))),
            "straw_man_max_NLO_vs_Born_ratio": straw_max_rel,
        },
        "laine_vs_ding_check": laine_vs_ding,
        "constrained_twin_audit": twin_table,
        "data_calibration": {
            "alice_5020_T0_MeV": fb_alice.traj["T0"] * 1000,
            "alice_5020_tau_fo_fm": fb_alice.traj["tau_fo"],
            "alice_5020_chi2_H0": chi2_alice_H0,
            "alice_5020_chi2_H1": chi2_alice_H1,
            "alice_5020_n_pts": n_alice_pts,
            "alice_table2_comparison": alice_cmp,
            "star_54p4": star54_cmp,
            "star_27": star27_cmp,
            "na60_17p3_T0_MeV": fb_na60.traj["T0"] * 1000,
            "na60_17p3_tau_fo_fm": fb_na60.traj["tau_fo"],
            "na60_CS_polarization": na60_pol,
        },
        "grid_axes": {"Ms_GeV": Ms.tolist(), "dMs_GeV": dMs.tolist(), "pTs_GeV": pTs.tolist(), "dpTs_GeV": dpTs.tolist()},
        "alice3_error_model": {
            "primary_6yr_config": "central 0-10% Pb-Pb, |eta_e|<0.8 (LoI Sec. 3.3.3.1 acceptance), L_int=35 nb^-1 (Table 2: 33.6 nb^-1)",
            "LoI_validation": loi_validation,
            "rel_1d_dNdM_6yr": rel_1d_summary["ALICE3_6yr"],
            "rel_1d_dNdM_6yr_33p6nb": rel_1d_summary["ALICE3_6yr_33p6nb"],
            "rel_1d_dNdM_1yr": rel_1d_summary["ALICE3_1yr"],
            "rel_1d_dNdM_6yr_barrel_extrap_constSB": rel_1d_summary["ALICE3_6yr_barrel_extrap_constSB"],
            "rel_1d_dNdM_6yr_barrel_extrap_deta1p6": rel_1d_summary["ALICE3_6yr_barrel_extrap_deta1p6"],
            "rel_1d_dNdM_6yr_barrel_extrap_mcSB": rel_1d_summary["ALICE3_6yr_barrel_extrap_mcSB"],
            "mc_wide_eta_S175_over_S08": S175_over_S08_mc.tolist(),
            "mc_wide_eta_B175_over_B08": B175_over_B08_mc.tolist(),
            "mc_wide_eta_SB_ratio_175_over_08": sb_ratio_mc_175_over_08.tolist(),
            "mc_wide_eta_SB_ratio_175_deta1p6_over_08": sb_ratio_mc_175_d16_over_08.tolist(),
            "A3_6yr_N_ev": em_6yr["N_ev"],
            "A3_1yr_N_ev": em_1yr["N_ev"],
            "A3_6yr_N_exc": em_6yr["N_exc"].tolist(),
            "A3_6yr_SB_2d": em_6yr["SB_2d"].tolist(),
            "A3_6yr_f_exc": em_6yr["f_exc"].tolist(),
            "A3_6yr_K_pol": em_6yr["K_pol"].tolist(),
            "A3_6yr_sig_y_stat_rel": em_6yr["sig_y_stat_rel"].tolist(),
            "A3_6yr_sig_y_syst_rel": em_6yr["sig_y_syst_rel"].tolist(),
            "A3_6yr_sig_y_tot_rel": em_6yr["sig_y_tot_rel"].tolist(),
            "A3_6yr_sig_l_stat": em_6yr["sig_l_stat"].tolist(),
            "A3_6yr_sig_l_syst": em_6yr["sig_l_syst"].tolist(),
            "A3_6yr_sig_l_tot": em_6yr["sig_l_tot"].tolist(),
            "A3_1yr_sig_y_stat_rel": em_1yr["sig_y_stat_rel"].tolist(),
            "A3_1yr_sig_y_tot_rel": em_1yr["sig_y_tot_rel"].tolist(),
            "A3_1yr_sig_l_stat": em_1yr["sig_l_stat"].tolist(),
            "A3_1yr_sig_l_tot": em_1yr["sig_l_tot"].tolist(),
        },
        "fiducial_maps_ALICE_5020": {
            "y_H0": yt0.tolist(), "y_H1_iso": yt1.tolist(), "rel_dy": rel_dy.tolist(),
            "lam_H0": l0.tolist(), "dlam_iso": dlam_iso.tolist(), "dlam_pwave": dlam_pw.tolist(), "dlam_splitL": dlam_sp.tolist(),
            "I_raw_y": I_raw_y_map.tolist(), "I_raw_lam": I_raw_l_map.tolist(), "I_loo_eff": I_loo_map.tolist(),
            "loo_top10": loo_ranked[:10],
        },
        "observable_comparison": obs_comparison,
        "correlation_sensitivity": corr_sensitivity,
        "drop_pol00_bin_check": {"prof_dchi2": r_no00["prof_dchi2"], "diff_vs_full": drop_pol00_diff},
        "reviewer_reconciliation": reconcil,
        "extended_validation": {
            "single_e_eff_dlam_median_Mge04": med_dL_eff,
            "single_e_eff_dlam_p90_Mge04": p90_dL_eff,
            "mc_comb_median_abs_dlam_deps": med_dlam_deps,
            "A3_6yr_with_MC_Kpol_and_dlam": r_mcbkg,
            "physical_factor_model": {"rel_1d_dNdM": r1d_factor.tolist(), "observables": r_factor},
            "ALICE_Run4_ITS3": {"rel_1d_dNdM": r1d_its3.tolist(), "observables": r_its3, "med_pol_err": float(np.median(em_its3["sig_l_tot"]))},
            "rebinning_ladder_OU": rebin_ou,
            "rebinning_ladder_factor": rebin_fac,
            "paired_toy_mc_400": {
                "n_toys": toy_mc_val["n_toys"],
                "paired_win_comb_over_dNdM": toy_mc_val["paired_win_comb_over_dNdM"],
                "paired_win_y2d_over_dNdM": toy_mc_val["paired_win_y2d_over_dNdM"],
                "observables": {k: {kk: vv for kk, vv in v.items() if not kk.endswith("_samples")} for k, v in toy_mc_val["observables"].items()},
            },
        },
        "window_comparison_ALICE3_6yr": win_results,
        "parameter_scan": scan_results,
        "systematic_ablations": syst_ablations,
        "energy_comparison": energy_cmp,
        "convergence": {
            "fireball_quadrature": conv_fb,
            "twin_omega_grid": conv_nw,
            "acceptance_Kpol_quadrature": conv_acc,
            "profile_restarts": conv_nuis,
        },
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

    te0 = emod.extract_Teff_vs_M(yt0, Ms, pTs)
    te1 = emod.extract_Teff_vs_M(yt1, Ms, pTs)
    axes[2].plot(Ms, te0 * 1000, "b-o", ms=4, label=r"$H_0$ ($T_{\rm eff}$)")
    axes[2].plot(Ms, te1 * 1000, "r--^", ms=4, label=r"$H_1^*$")
    axes[2].set_xlabel(r"$M$ [GeV]"); axes[2].set_ylabel(r"$T_{\rm eff}(M)$ [MeV]")
    axes[2].set_title(r"(c) Effective Inverse Slope ($0.4 < p_T < 1.9$ GeV)")
    axes[2].legend(fontsize=8.5); axes[2].grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(HERE, "fig3_observables_H1_vs_H0.png"), dpi=160)
    plt.close()

    # ---------------- FIGURE 4: Full-Covariance Fisher Info & Unified Required Precision ----------------
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.4))
    im = axes[0].pcolormesh(Ms, pTs, I_loo_map.T, shading="nearest", cmap="viridis")
    plt.colorbar(im, ax=axes[0], label=r"Leave-one-bin-out $\Delta I_{\rm eff}$ (ALICE 3 6-yr, $|\eta_e|<0.8$)")
    axes[0].set_xlabel(r"$M$ [GeV]"); axes[0].set_ylabel(r"$p_T$ [GeV]")
    axes[0].set_title(r"(a) Optimal $(M, p_T)$ Information Map ($I_{\rm eff}=%.2f$)" % I_eff_full)

    Gams = [0.20, 0.35, 0.50]
    colors = ["tab:blue", "tab:red", "tab:green"]
    for Gv, col in zip(Gams, colors):
        sub = [r for r in scan_results if r["Gamma_GeV"] == Gv and r["sig1D_070_req_3sig_comb"] is not None]
        axes[1].plot([r["A_rho_frac"] for r in sub], [100 * r["sig1D_070_req_3sig_comb"] for r in sub], "-o", color=col, lw=1.8, label=r"Comb. 2D ($\Gamma_\rho = %.2f$ GeV)" % Gv)
    sub_1d = [r for r in scan_results if r["Gamma_GeV"] == 0.35 and r["sig1D_070_req_3sig_dNdM"] is not None]
    axes[1].plot([r["A_rho_frac"] for r in sub_1d], [100 * r["sig1D_070_req_3sig_dNdM"] for r in sub_1d], "--s", color="tab:red", alpha=0.65, lw=1.5, label=r"1D $dN/dM$ ($\Gamma_\rho = 0.35$ GeV)")
    e1d_070_pct = 100.0 * rel_1d_summary["ALICE3_6yr"][4]
    axes[1].axhline(e1d_070_pct, color="k", ls="--", lw=1.5, label=r"ALICE 3 6-yr $|\eta_e|<0.8$ ($M=0.70$: %.1f%%)" % e1d_070_pct)
    axes[1].axhspan(6.0, 8.0, color="gray", alpha=0.14, label=r"ALICE 3 LoI 1D band (6–8%)")
    axes[1].set_xlabel(r"Broad $\rho/\omega$ Peak Strength $A_\rho / \rho_{H_0}(m_\rho^*)$")
    axes[1].set_ylabel(r"Required 1D-Equivalent $\sigma_{\rm tot}(M=0.70)$ for $3\sigma$ [%]")
    axes[1].set_title(r"(b) Unified Precision Threshold vs Peak Strength")
    axes[1].set_ylim(0, 26); axes[1].legend(fontsize=7.5); axes[1].grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(HERE, "fig4_fisher_and_precision.png"), dpi=160)
    plt.close()

    # ---------------- FIGURE 5: ALICE 3 Error Model & Correlation Sensitivity ----------------
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.3))
    # Panel (a): Propagated 1D dN/dM total uncertainty vs ALICE 3 LoI 6-8% band + 2D median
    e1d_6 = 100.0 * np.array(rel_1d_summary["ALICE3_6yr"])
    e1d_1 = 100.0 * np.array(rel_1d_summary["ALICE3_1yr"])
    e2d_6_med = 100.0 * np.median(em_6yr["sig_y_tot_rel"], axis=1)
    axes[0].axhspan(6.0, 8.0, color="tab:green", alpha=0.18, label=r"ALICE 3 LoI 1D band (6–8%)")
    axes[0].plot(Ms, e1d_6, "b-o", lw=1.9, ms=4.5, label=r"Propagated 1D $dN/dM$ (6-yr, $|\eta_e|<0.8$)")
    axes[0].plot(Ms, e1d_1, "c--^", lw=1.5, ms=4.0, label=r"Propagated 1D $dN/dM$ (1-yr, $|\eta_e|<0.8$)")
    axes[0].plot(Ms, e2d_6_med, "r:s", lw=1.7, ms=4.0, label=r"2D bin median $\sigma_Y/Y$ (6-yr)")
    axes[0].set_xlabel(r"$M$ [GeV]"); axes[0].set_ylabel(r"Total Relative Yield Uncertainty [%]")
    axes[0].set_title(r"(a) Propagated 1D vs 2D Yield Errors ($|\eta_e|<0.8$)")
    axes[0].set_ylim(0, 22); axes[0].legend(fontsize=7.3); axes[0].grid(alpha=0.3)

    # Panel (b): Polarization per-bin total uncertainty across pT at M=0.70 and 0.85 GeV (1-yr vs 6-yr, |eta|<0.8)
    axes[1].plot(pTs, em_6yr["sig_l_tot"][4], "b-o", lw=1.9, label=r"6-yr $|\eta_e|<0.8$, $M=0.70$ (tot)")
    axes[1].plot(pTs, em_6yr["sig_l_stat"][4], "b:", lw=1.3, label=r"6-yr $|\eta_e|<0.8$, $M=0.70$ (stat)")
    axes[1].plot(pTs, em_6yr["sig_l_tot"][6], "r-s", lw=1.9, label=r"6-yr $|\eta_e|<0.8$, $M=0.85$ (tot)")
    axes[1].plot(pTs, em_1yr["sig_l_tot"][4], "c--^", lw=1.6, label=r"1-yr $|\eta_e|<0.8$, $M=0.70$ (tot)")
    axes[1].plot(pTs, em_1yr["sig_l_tot"][6], "m--d", lw=1.6, label=r"1-yr $|\eta_e|<0.8$, $M=0.85$ (tot)")
    axes[1].axhline(0.05, color="k", ls=":", lw=1.2, label=r"Prior assumed 0.05")
    axes[1].set_xlabel(r"$p_T$ [GeV]"); axes[1].set_ylabel(r"$\sigma(\lambda_\theta^{\rm HX})$ per $(M, p_T)$ bin")
    axes[1].set_title(r"(b) Count+Syst Polarization Precision")
    axes[1].set_ylim(0, 0.22); axes[1].legend(fontsize=7.1, ncol=1); axes[1].grid(alpha=0.3)

    # Panel (c): Consistent 1D vs 2D Delta chi^2_prof across LoI configs, corr. regimes & barrel extrap.
    reg_keys = [
        "A3_6yr_semicentral_30_50", "A3_1yr_nominal", "A3_6yr_conservative_corr",
        "A3_6yr_nominal", "A3_6yr_barrel_extrap_mcSB", "A3_6yr_barrel_extrap_deta1p6",
        "A3_6yr_barrel_extrap_constSB", "A3_6yr_long_range_corr",
    ]
    reg_lbls = [
        "30–50%\nLoI", "1-yr\n0–10%", "6-yr\ncons.",
        "6-yr\nnom.", "extrap\nuncut", "extrap\n|Δη|<1.6",
        "extrap\nfix S/B", "6-yr\nlong-r.",
    ]
    x_pos = np.arange(len(reg_keys))
    w_bar = 0.26
    axes[2].bar(x_pos - w_bar, [corr_sensitivity[k]["dNdM_prof"] for k in reg_keys], width=w_bar, color="tab:blue", label=r"1D $dN/dM$")
    axes[2].bar(x_pos,         [corr_sensitivity[k]["y2d_prof"]  for k in reg_keys], width=w_bar, color="tab:orange", label=r"2D $d^2N/dMdp_T$")
    axes[2].bar(x_pos + w_bar, [corr_sensitivity[k]["comb_prof"] for k in reg_keys], width=w_bar, color="tab:red", label=r"2D yield+$\lambda_\theta^{\rm HX}$")
    axes[2].axhline(9.0, color="k", ls="--", lw=1.2, label=r"$3\sigma$ ($\Delta\chi^2=9$)")
    axes[2].set_xticks(x_pos); axes[2].set_xticklabels(reg_lbls, fontsize=7.0)
    axes[2].set_ylabel(r"Profile $\Delta\chi^2_{\rm prof}$ (isotropic $\rho/\omega$)")
    axes[2].set_title(r"(c) Centrality, Corr. & Barrel Extrap.")
    axes[2].legend(fontsize=7.0); axes[2].grid(axis="y", alpha=0.3)

    plt.tight_layout()
    plt.savefig(os.path.join(HERE, "fig5_error_model_and_corr.png"), dpi=160)
    plt.close()

    # ---------------- FIGURE 6: Experimental Roadmap, Rebinning Ladder & Paired Toy MC ----------------
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.3))
    # Panel (a): LHC experimental progression (Run 2 -> ITS3 -> ALICE 3 1-yr -> 6-yr |eta|<0.8 OU -> Factor)
    rm_lbls = ["Run 2-like\n(y2d)", "Run 4\nITS3", "ALICE 3\n1-yr", "ALICE 3\n6-yr (OU)", "ALICE 3\n6-yr (Fac)"]
    x_rm = np.arange(len(rm_lbls))
    w_b = 0.26
    fid_row = [r for r in scan_results if r["Gamma_GeV"] == 0.35 and r["A_rho_frac"] == 0.50][0]
    r2_1d = fid_row["dchi2_run2like_dNdM"]
    r2_y2d = fid_row["dchi2_run2like_y2d_prof"]
    v_1d   = [r2_1d,  r_its3["dNdM"]["prof_dchi2"], obs_comparison["ALICE3_1yr"]["isotropic_vec"]["excess"]["dNdM"]["prof_dchi2"], obs_comparison["ALICE3_6yr"]["isotropic_vec"]["excess"]["dNdM"]["prof_dchi2"], r_factor["dNdM"]["prof_dchi2"]]
    v_2d   = [r2_y2d, r_its3["d2N_dMdpT"]["prof_dchi2"], obs_comparison["ALICE3_1yr"]["isotropic_vec"]["excess"]["d2N_dMdpT"]["prof_dchi2"], obs_comparison["ALICE3_6yr"]["isotropic_vec"]["excess"]["d2N_dMdpT"]["prof_dchi2"], r_factor["d2N_dMdpT"]["prof_dchi2"]]
    v_comb = [r2_y2d, r_its3["combined_yield_pol"]["prof_dchi2"], obs_comparison["ALICE3_1yr"]["isotropic_vec"]["excess"]["combined_yield_pol"]["prof_dchi2"], obs_comparison["ALICE3_6yr"]["isotropic_vec"]["excess"]["combined_yield_pol"]["prof_dchi2"], r_factor["combined_yield_pol"]["prof_dchi2"]]
    axes[0].bar(x_rm - w_b, v_1d,   width=w_b, color="tab:blue",   label=r"1D $dN/dM$")
    axes[0].bar(x_rm,       v_2d,   width=w_b, color="tab:orange", label=r"2D $d^2N/dMdp_T$")
    axes[0].bar(x_rm + w_b, v_comb, width=w_b, color="tab:red",    label=r"2D yield+$\lambda_\theta^{\rm HX}$")
    axes[0].axhline(9.0, color="k", ls="--", lw=1.2, label=r"$3\sigma$ ($\Delta\chi^2=9$)")
    axes[0].set_xticks(x_rm); axes[0].set_xticklabels(rm_lbls, fontsize=7.8)
    axes[0].set_ylabel(r"Profile $\Delta\chi^2_{\rm prof}$ (isotropic $\rho/\omega$)")
    axes[0].set_title(r"(a) LHC Roadmap ($|\eta_e|<0.8$)")
    axes[0].legend(fontsize=7.3); axes[0].grid(axis="y", alpha=0.3)

    # Panel (b): Consistent pT-rebinning ladder (12x1 -> 12x2 -> 12x3 -> 12x6) under ALICE3_6yr OU (|eta|<0.8)
    rb_x = np.arange(len(rebin_ou))
    rb_lbls = ["12x1\n(1D)", "12x2\n(24 bins)", "12x3\n(36 bins)", "12x6\n(72 bins)"]
    axes[1].plot(rb_x, [r["comb_prof"] for r in rebin_ou], "r-o", lw=2.0, ms=6, label=r"2D yield+$\lambda_\theta^{\rm HX}$ (OU)")
    axes[1].plot(rb_x, [r["yield_prof"] for r in rebin_ou], "b--s", lw=1.8, ms=5.5, label=r"Yield only (OU)")
    axes[1].axhline(9.0, color="k", ls=":", lw=1.2, label=r"$3\sigma$ threshold")
    for idx_r, r in enumerate(rebin_ou):
        dy_off = -0.52 if idx_r == len(rebin_ou) - 1 else 0.25
        axes[1].annotate(f"{r['comb_prof']:.2f}", (rb_x[idx_r], r["comb_prof"] + dy_off), ha="center", fontsize=8.0, color="darkred")
    axes[1].set_xticks(rb_x); axes[1].set_xticklabels(rb_lbls, fontsize=8.2)
    axes[1].set_ylim(4.0, 10.5); axes[1].set_ylabel(r"Profile $\Delta\chi^2_{\rm prof}$ (6-yr, $|\eta_e|<0.8$)")
    axes[1].set_title(r"(b) Consistent $p_T$-Rebinning Ladder (DPI)")
    axes[1].legend(fontsize=7.8, loc="lower right"); axes[1].grid(alpha=0.3)

    # Panel (c): Paired correlated Toy-MC (N=400) q_0 distributions under H0 and H1* (|eta|<0.8)
    q_h0_c = np.array(toy_mc_val["observables"]["combined_yield_pol"]["q0_H0_samples"])
    q_h1_c = np.array(toy_mc_val["observables"]["combined_yield_pol"]["q0_H1_samples"])
    q_h1_1 = np.array(toy_mc_val["observables"]["dNdM"]["q0_H1_samples"])
    bins_q = np.linspace(0, 24, 25)
    axes[2].hist(q_h0_c, bins=bins_q, density=True, alpha=0.35, color="gray", edgecolor="k", label=r"$H_0$ toys (comb., $q_{95}=%.2f$)" % toy_mc_val["observables"]["combined_yield_pol"]["H0_q95"])
    axes[2].hist(q_h1_1, bins=bins_q, density=True, alpha=0.45, color="tab:blue", label=r"$H_1^*$ 1D $dN/dM$ ($P_{3\sigma}=%.1f\%%$)" % (100*toy_mc_val["observables"]["dNdM"]["H1_power_3sig"]))
    axes[2].hist(q_h1_c, bins=bins_q, density=True, alpha=0.45, color="tab:red", label=r"$H_1^*$ 2D comb. ($P_{3\sigma}=%.1f\%%$)" % (100*toy_mc_val["observables"]["combined_yield_pol"]["H1_power_3sig"]))
    axes[2].axvline(9.0, color="k", ls="--", lw=1.3, label=r"$q_0 = 9$ ($3\sigma$)")
    axes[2].set_xlabel(r"Profile-Likelihood Test Statistic $q_0$ ($N_{\rm toy}=400$)")
    axes[2].set_ylabel(r"Probability Density")
    axes[2].set_title(r"(c) Paired Toy-MC ($|\eta_e|<0.8$, win=%.1f%%)" % (100*toy_mc_val["paired_win_comb_over_dNdM"]))
    axes[2].legend(fontsize=7.2); axes[2].grid(alpha=0.3)

    plt.tight_layout()
    plt.savefig(os.path.join(HERE, "fig6_validation_and_roadmap.png"), dpi=160)
    plt.close()

    print(f"\nDone in {time.time() - t_start:.1f} s.")


if __name__ == "__main__":
    main()
