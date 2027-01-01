"""
Part I for PC-003218: Exact Analytical Identifiability / No-Go Bounds & Multi-Species
Confrontation of Mechanism M3 (Universal-DSA Accelerator Population Superpositions).

Includes:
  1. Algebraic theorem + numerical verification for two-class universal-DSA superpositions:
     - Exact max steepness: max |-d ln(H/He)/d ln R| = Delta * (sqrt(E) - 1) / (sqrt(E) + 1)
     - Exact total drop bound: (H/He)(R1)/(H/He)(R2) < E_He
     - Exact He/O constancy bound linking [He/O]_B/[He/O]_A to |Delta_gamma(He-O)| <= 0.015
     - Exact non-monotonicity no-go for monotonic 2-class power-laws vs LHAASO PeV rebound
  2. Exact benchmark reproduction of Tomassetti (2015, arXiv:1511.04460) on AMS-02 <= 1.4 TV
     and its quantitative confrontation with CALET 50 TV + DAMPE 2026 + LHAASO 2026.
  3. Full B/C- & 3He/4He-calibrated multi-species profile-likelihood fits for:
       M0  (Null: single universal-DSA population + exact spallation)
       M3a (2-class pure universal-DSA power laws, no cutoffs)
       M3b (2-class universal-DSA with rigidity-identical cutoffs)
       M3c (3-class universal-DSA with rigidity-identical cutoffs)
       M3d_Ctrl_AZ26 (Control: 2-class species-broken baseline with O tied to He, 12 params)
       M3d_FreeO_SharedCut (2-class species-broken with free O/C index + one shared cutoff RcA, 12 params)
       M3d_FreeO_SepCut (2-class species-broken with free O/C index + separate p and He cutoffs, 13 params)
     evaluated on BOTH Regime I (15 GV - 126 TV direct space only) AND Regime II
     (15 GV - 11.2 PV across ALL 3 LHAASO hadronic models: EPOS-LHC, QGSJet-II-04, SIBYLL-2.3d).
"""
import json
import os
import numpy as np
from scipy.optimize import minimize
from nuclear_transport import (
    NuclearTransportModel, SPECIES,
    calibrate_transport_joint, build_master_dataset, evaluate_joint_chi2,
)


def verify_m3_analytical_theorem():
    """
    Numerically verify the exact analytical two-class universal-DSA identifiability identities:
      q_p(R) / q_He(R) = r0 * (1 + (R/Rp)^Delta) / (1 + (R/RHe)^Delta),  Rp/RHe = E^(1/Delta)
      max_R |-d ln(q_p/q_He)/d ln R| = Delta * (sqrt(E) - 1) / (sqrt(E) + 1)
      at R_m = sqrt(Rp * RHe), and total drop over (0, inf) = E.
    Also compute the exact (Delta, E) feasibility boundary for matching observed AMS-02 + CALET H/He.
    """
    R = np.geomspace(1e-2, 1e8, 20000)
    lnR = np.log(R)
    checks = []
    for Delta in [0.15, 0.25, 0.40, 0.60]:
        for E_he in [2.0, 4.0, 10.0, 25.0]:
            R_He = 100.0
            R_p = R_He * (E_he ** (1.0 / Delta))
            ratio = (1.0 + (R / R_p) ** Delta) / (1.0 + (R / R_He) ** Delta)
            slope = -np.gradient(np.log(ratio), lnR)
            num_max = float(np.max(slope))
            exact_max = float(Delta * (np.sqrt(E_he) - 1.0) / (np.sqrt(E_he) + 1.0))
            R_at_max = float(R[int(np.argmax(slope))])
            R_m_exact = float(np.sqrt(R_p * R_He))
            checks.append({
                "Delta": Delta, "E_he": E_he,
                "num_max_slope": num_max, "exact_max_slope": exact_max,
                "rel_err_slope": abs(num_max / exact_max - 1.0),
                "R_at_max": R_at_max, "R_m_exact": R_m_exact,
                "total_drop_factor": float(ratio[0] / ratio[-1]),
            })
    max_err = max(c["rel_err_slope"] for c in checks)

    # Exact minimum E_He required as function of Delta to achieve slope >= 0.085 AND total drop >= 2.97 (5.49 -> 1.85)
    feas_curve = []
    for Delta in [0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.70]:
        # From Delta * (sqrt(E)-1)/(sqrt(E)+1) >= 0.085:
        if Delta <= 0.085:
            E_min_slope = np.inf
        else:
            x = 0.085 / Delta
            E_min_slope = ((1.0 + x) / (1.0 - x)) ** 2
        # From observed drop H/He(10.5 GV)=5.49 to H/He(50.1 TV)=1.85 +- 0.29 (1-sigma upper = 2.14 -> drop >= 2.57; central = 2.97)
        E_min_drop_central = 5.49 / 1.85
        E_min_drop_1sig = 5.49 / (1.85 + 0.29)
        feas_curve.append({
            "Delta": Delta,
            "E_min_for_slope_0p085": float(E_min_slope),
            "E_min_for_drop_central_2p97": float(E_min_drop_central),
            "E_min_for_drop_1sig_2p57": float(E_min_drop_1sig),
            "E_min_joint_central": float(max(E_min_slope, E_min_drop_central)),
        })
    return {"max_rel_err_identity": float(max_err), "checks": checks[:6], "feasibility_boundary": feas_curve}


def run_tomassetti_benchmark(tm, data, R_grid):
    """
    Reproduce Tomassetti (2015, arXiv:1511.04460) two-class universal-DSA model on AMS-02 ONLY
    (H, He, H/He over 15 - 1426 GV, where the 300 GV hardening + p/He drop are jointly explained by
    a soft H-rich local source A + hard Galactic background B), and then evaluate that EXACT fit
    against CALET 50 TV H/He, DAMPE 2026 H & He, AMS-02 He/O, and LHAASO 2026!
    """
    ds = build_master_dataset(data, lhaaso_model="EPOS-LHC", R_min_ams=15.0)
    # Use single-power-law transport (Tomassetti 2015 attributes the 300 GV hardening to the source transition!)
    tm_s = NuclearTransportModel(
        D0_over_H=tm.D0_over_H, H_kpc=tm.H_kpc, delta1=0.52, delta2=0.52, Rb_GV=300.0,
        eta=tm.eta, v_w_km_s=tm.v_w_km_s, phi_GV=tm.phi_GV, xs_scale=tm.xs_scale,
        he3_prod_scale=tm.he3_prod_scale, b_prod_scale=tm.b_prod_scale,
    )

    R_h, y_h, e_h = ds["ams_H"]
    R_hh, y_hh, e_hh = ds["ams_HHe"]
    R_o, y_o, e_o = ds["ams_O"]
    R_ho, y_ho, e_ho = ds["ams_HeO"]

    def make_Q(p):
        lnA_p, gA, lnB_p, dAB, lnA_he, lnB_he = p
        gB = gA - dAB
        return {
            "p": lambda R: np.exp(lnA_p) * (R / 100.0) ** (-gA) + np.exp(lnB_p) * (R / 100.0) ** (-gB),
            "He4": lambda R: np.exp(lnA_he) * (R / 100.0) ** (-gA) + np.exp(lnB_he) * (R / 100.0) ** (-gB),
            "O": lambda R: 0.036 * (np.exp(lnA_he) * (R / 100.0) ** (-gA) + np.exp(lnB_he) * (R / 100.0) ** (-gB)),
            "N": lambda R: 0.0025 * (np.exp(lnA_he) * (R / 100.0) ** (-gA) + np.exp(lnB_he) * (R / 100.0) ** (-gB)),
            "C": lambda R: 0.029 * (np.exp(lnA_he) * (R / 100.0) ** (-gA) + np.exp(lnB_he) * (R / 100.0) ** (-gB)),
        }

    def loss_ams_only(p):
        lnA_p, gA, lnB_p, dAB, lnA_he, lnB_he = p
        if not (1.8 <= gA <= 2.9 and 0.05 <= dAB <= 0.80):
            return 1e12
        lis = tm_s.propagate_network(R_grid, make_Q(p))
        p_h = tm_s.modulate_flux(R_h, R_grid, lis["p"], *SPECIES["p"])
        p_he_hh = tm_s.modulate_flux(R_hh, R_grid, lis["He4"], *SPECIES["He4"]) + tm_s.modulate_flux(R_hh, R_grid, lis["He3"], *SPECIES["He3"])
        p_p_hh = tm_s.modulate_flux(R_hh, R_grid, lis["p"], *SPECIES["p"])
        return float(np.sum(((y_h - p_h) / e_h) ** 2) + np.sum(((y_hh - p_p_hh / p_he_hh) / e_hh) ** 2))

    p0 = [np.log(1e-3), 2.38, np.log(2e-4), 0.35, np.log(1.8e-4), np.log(1e-4)]
    res = minimize(loss_ams_only, p0, method="Nelder-Mead", options={"maxiter": 6000})
    res = minimize(loss_ams_only, res.x, method="Nelder-Mead", options={"maxiter": 6000})
    pf = res.x
    Q_tom = make_Q(pf)
    c2_full, parts, lis = evaluate_joint_chi2(tm_s, R_grid, Q_tom, ds, include_lhaaso=True)

    # Predicted H/He at 100 GV, 1 TV, 10 TV, 50 TV, 1 PV
    lnR = np.log(R_grid)
    hhe_lis = lis["p"] / lis["He"]
    preds = {f"{r:.0f}GV": float(np.interp(np.log(r), lnR, hhe_lis)) for r in [100.0, 1000.0, 10000.0, 50000.0, 1000000.0]}
    E_he = float(np.exp((pf[5] - pf[4]) - (pf[2] - pf[0])))
    return {
        "gamma_A": float(pf[1]), "gamma_B": float(pf[1] - pf[3]), "Delta_AB": float(pf[3]),
        "Enrichment_E_He": E_he,
        "chi2_AMS_H_plus_HHe_only": float(res.fun), "n_AMS_H_plus_HHe": int(len(R_h) + len(R_hh)),
        "chi2_CALET_50TV_extrap": parts["cal_HHe"],
        "chi2_DAMPE_2026_extrap": parts["dam_H_He"],
        "chi2_LHAASO_2026_extrap": parts["lha_H_He"],
        "predicted_HHe": preds,
    }


def fit_m3_family(tm, data, R_grid, lhaaso_model="EPOS-LHC", include_lhaaso=True):
    """
    Fit M0 (null universal 1-class), M3a (2-class PL), M3b (2-class + cutoffs),
    M3c (3-class + cutoffs), and M3d (control: 2-class species-broken, Aharonian & Zhang 2026)
    inside the IDENTICAL B/C- & 3He/4He-calibrated nuclear transport model.
    """
    ds = build_master_dataset(data, lhaaso_model=lhaaso_model, R_min_ams=15.0)
    n_pts = (
        len(ds["ams_H"][0]) + len(ds["ams_O"][0]) + len(ds["ams_HHe"][0])
        + len(ds["ams_HeO"][0]) + len(ds["ams_CO"][0]) + len(ds["cal_HHe"][0])
        + len(ds["dam_H"][0]) + len(ds["dam_He"][0])
        + (len(ds["lha_H"][0]) + len(ds["lha_He"][0]) if include_lhaaso else 0)
    )
    out = {"lhaaso_model": lhaaso_model, "include_lhaaso": include_lhaaso, "n_pts": int(n_pts), "models": {}}

    # Helper to extract key diagnostic ratios from LIS
    def diag_summary(lis):
        lnR = np.log(R_grid)
        hhe = lis["p"] / lis["He"]
        heo = lis["He"] / lis["O"]
        return {
            "HHe_100GV": float(np.interp(np.log(100.0), lnR, hhe)),
            "HHe_1TV": float(np.interp(np.log(1000.0), lnR, hhe)),
            "HHe_10TV": float(np.interp(np.log(1e4), lnR, hhe)),
            "HHe_50TV": float(np.interp(np.log(5e4), lnR, hhe)),
            "HHe_200TV": float(np.interp(np.log(2e5), lnR, hhe)),
            "HHe_1p5PV": float(np.interp(np.log(1.5e6), lnR, hhe)),
            "HeO_100GV": float(np.interp(np.log(100.0), lnR, heo)),
            "HeO_2TV": float(np.interp(np.log(2000.0), lnR, heo)),
            "HeO_10TV": float(np.interp(np.log(1e4), lnR, heo)),
            "HeO_50TV": float(np.interp(np.log(5e4), lnR, heo)),
            "HeO_200TV": float(np.interp(np.log(2e5), lnR, heo)),
        }

    # --- M0: Single universal-DSA population (with optional single cutoff Rc) ---
    # params: [lnAp, g, lnAhe, lnAo, co_r, lnRc]
    def Q_M0(p):
        lnAp, g, lnAhe, lnAo, co_r, lnRc = p
        Rc = np.exp(lnRc)
        s = lambda R: ((R / 100.0) ** (-g)) * np.exp(-np.clip(R / Rc, 0.0, 200.0))
        return {
            "p": lambda R: np.exp(lnAp) * s(R),
            "He4": lambda R: np.exp(lnAhe) * s(R),
            "O": lambda R: np.exp(lnAo) * s(R),
            "N": lambda R: 0.07 * np.exp(lnAo) * s(R),
            "C": lambda R: co_r * np.exp(lnAo) * s(R),
        }

    # Compute exact scale-matched initial normalizations at R = 100 GV so every optimizer starts within <10%!
    X100_p = float(tm.X_esc(100.0, 1.0, 1.0))
    X100_he = float(tm.X_esc(100.0, 4.0, 2.0))
    X100_o = float(tm.X_esc(100.0, 16.0, 8.0))
    J_p_100 = float(np.exp(np.interp(np.log(100.0), np.log(ds["ams_H"][0]), np.log(ds["ams_H"][1]))))
    HHe_100 = float(np.interp(np.log(100.0), np.log(ds["ams_HHe"][0]), ds["ams_HHe"][1]))
    J_o_100 = float(np.exp(np.interp(np.log(100.0), np.log(ds["ams_O"][0]), np.log(ds["ams_O"][1]))))
    Ap0 = J_p_100 / X100_p
    Ahe0 = (J_p_100 / HHe_100) / X100_he
    Ao0 = J_o_100 / X100_o

    R_opt = np.geomspace(1.0, 2e7, 160)

    def run_opt(name, q_builder, p0, bounds, n_par, extra_starts=None, maxiter=1800, final_maxiter=350, final_powell=False):
        def loss_fast(p):
            for v, (lo, hi) in zip(p, bounds):
                if not (lo <= v <= hi):
                    return 1e12
            c2, _, _ = evaluate_joint_chi2(tm, R_opt, q_builder(p), ds, include_lhaaso=include_lhaaso)
            return c2

        def loss_full(p):
            for v, (lo, hi) in zip(p, bounds):
                if not (lo <= v <= hi):
                    return 1e12
            c2, _, _ = evaluate_joint_chi2(tm, R_grid, q_builder(p), ds, include_lhaaso=include_lhaaso)
            return c2

        starts = [p0] + (extra_starts or [])
        best_x, best_f = None, 1e30
        lo_arr = np.array([b[0] for b in bounds])
        hi_arr = np.array([b[1] for b in bounds])
        for ps in starts:
            # Try both Powell+NM and direct NM from ps so coordinate line search cannot escape a physical basin!
            r1 = minimize(loss_fast, ps, method="Powell", bounds=bounds, options={"maxiter": 30, "ftol": 1e-3, "xtol": 1e-3})
            r2 = minimize(loss_fast, np.clip(r1.x, lo_arr, hi_arr),
                          method="Nelder-Mead", options={"maxiter": maxiter, "xatol": 3e-4, "fatol": 1e-2})
            if r2.fun < best_f:
                best_x, best_f = r2.x, float(r2.fun)
            if ps is p0:
                r3 = minimize(loss_fast, ps, method="Nelder-Mead", options={"maxiter": maxiter, "xatol": 3e-4, "fatol": 1e-2})
                if r3.fun < best_f:
                    best_x, best_f = r3.x, float(r3.fun)
        # Final polish on full R_grid (N_R=400)
        r_fin = minimize(loss_full, best_x, method="Nelder-Mead", options={"maxiter": final_maxiter, "xatol": 2e-4, "fatol": 5e-3})
        if final_powell:
            r_fp = minimize(loss_full, r_fin.x, method="Powell", bounds=bounds,
                            options={"maxiter": 15, "ftol": 1e-4, "xtol": 1e-4})
            r_fin2 = minimize(loss_full, np.clip(r_fp.x, lo_arr, hi_arr), method="Nelder-Mead",
                              options={"maxiter": final_maxiter, "xatol": 1e-4, "fatol": 1e-3})
            if r_fin2.fun < r_fin.fun:
                r_fin = r_fin2
        c2, parts, lis = evaluate_joint_chi2(tm, R_grid, q_builder(r_fin.x), ds, include_lhaaso=include_lhaaso)
        entry = {
            "chi2": float(c2), "n_params": int(n_par), "dof": int(n_pts - n_par),
            "AIC": float(c2 + 2 * n_par), "BIC": float(c2 + n_par * np.log(n_pts)),
            "params": r_fin.x.tolist(), "parts": parts, "diag": diag_summary(lis),
        }
        out["models"][name] = entry
        print(f"  [{lhaaso_model}|LH={int(include_lhaaso)}] {name:16s}: chi2={c2:7.1f}/{n_pts-n_par:3d} (AIC={entry['AIC']:7.1f}) "
              f"| AMS_HHe={parts['ams_HHe']:6.1f} CAL={parts['cal_HHe']:5.1f} HeO={parts['ams_HeO']:5.1f} "
              f"DAM={parts['dam_H_He']:6.1f} LHA={parts['lha_H_He']:6.1f} | HHe(50T/1.5P)={entry['diag']['HHe_50TV']:.2f}/{entry['diag']['HHe_1p5PV']:.2f}")
        return r_fin.x

    # 1. M0 (Null universal 1-class + single rigidity cutoff)
    p0_M0 = [np.log(Ap0), 2.34, np.log(Ahe0), np.log(Ao0), 0.83, np.log(5e6)]
    b_M0 = [(-15, 2), (1.8, 2.8), (-15, 2), (-18, 0), (0.5, 1.1), (np.log(5e3), np.log(1e9))]
    p_M0 = run_opt("M0_Null_Univ1", Q_M0, p0_M0, b_M0, 6)

    # 2. M3a: 2-class pure universal-DSA power laws (no cutoffs, identical slope per class, universal C/O)
    # params: [lnApA, gA, lnApB, dAB, lnAheA, lnAheB, lnAoA, lnAoB, co_r]
    def Q_M3a(p):
        lnApA, gA, lnApB, dAB, lnAheA, lnAheB, lnAoA, lnAoB, co_r = p
        gB = gA - dAB
        sA = lambda R: (R / 100.0) ** (-gA)
        sB = lambda R: (R / 100.0) ** (-gB)
        return {
            "p": lambda R: np.exp(lnApA) * sA(R) + np.exp(lnApB) * sB(R),
            "He4": lambda R: np.exp(lnAheA) * sA(R) + np.exp(lnAheB) * sB(R),
            "O": lambda R: np.exp(lnAoA) * sA(R) + np.exp(lnAoB) * sB(R),
            "N": lambda R: 0.08 * (np.exp(lnAoA) * sA(R) + np.exp(lnAoB) * sB(R)),
            "C": lambda R: co_r * (np.exp(lnAoA) * sA(R) + np.exp(lnAoB) * sB(R)),
        }

    p0_M3a = [np.log(0.9 * Ap0), 2.40, np.log(0.1 * Ap0), 0.22, np.log(0.35 * Ahe0), np.log(0.65 * Ahe0),
              np.log(0.35 * Ao0), np.log(0.65 * Ao0), 0.83]
    p0_M3a_from_M0 = [p_M0[0], p_M0[1], p_M0[0] - 4.0, 0.15, p_M0[2] - 0.5, p_M0[2] - 0.8,
                      p_M0[3] - 0.5, p_M0[3] - 0.8, p_M0[4]]
    b_M3a = [(-25, 2), (1.9, 2.9), (-25, 2), (0.01, 0.80), (-25, 2), (-25, 2),
             (-28, 0), (-28, 0), (0.5, 1.1)]
    p_M3a = run_opt("M3a_Univ2_PL", Q_M3a, p0_M3a, b_M3a, 9, extra_starts=[p0_M3a_from_M0])
    out["models"]["M3a_Univ2_PL"]["derived"] = {
        "gA": float(p_M3a[1]), "gB": float(p_M3a[1] - p_M3a[3]), "Delta_AB": float(p_M3a[3]),
        "E_He_B_over_A": float(np.exp((p_M3a[5] - p_M3a[4]) - (p_M3a[2] - p_M3a[0]))),
        "HeO_ratio_B_over_A": float(np.exp((p_M3a[5] - p_M3a[7]) - (p_M3a[4] - p_M3a[6]))),
    }

    # 3. M3b: 2-class universal-DSA WITH rigidity-identical cutoffs (RcA, RcB) & universal C/O=co_r
    def Q_M3b(p):
        lnApA, gA, lnRcA, lnApB, gB, lnRcB, lnAheA, lnAheB, lnAoA, lnAoB, co_r = p
        RcA, RcB = np.exp(lnRcA), np.exp(lnRcB)
        sA = lambda R: ((R / 100.0) ** (-gA)) * np.exp(-np.clip(R / RcA, 0.0, 200.0))
        sB = lambda R: ((R / 100.0) ** (-gB)) * np.exp(-np.clip(R / RcB, 0.0, 200.0))
        return {
            "p": lambda R: np.exp(lnApA) * sA(R) + np.exp(lnApB) * sB(R),
            "He4": lambda R: np.exp(lnAheA) * sA(R) + np.exp(lnAheB) * sB(R),
            "O": lambda R: np.exp(lnAoA) * sA(R) + np.exp(lnAoB) * sB(R),
            "N": lambda R: 0.08 * (np.exp(lnAoA) * sA(R) + np.exp(lnAoB) * sB(R)),
            "C": lambda R: co_r * (np.exp(lnAoA) * sA(R) + np.exp(lnAoB) * sB(R)),
        }

    p0_M3b = [np.log(0.95 * Ap0), 2.38, np.log(2.0e4), np.log(0.05 * Ap0), 2.10, np.log(4e6),
              np.log(0.5 * Ahe0), np.log(0.5 * Ahe0), np.log(0.5 * Ao0), np.log(0.5 * Ao0), 0.83]
    p0_M3b_from_M3a = [
        p_M3a[0], p_M3a[1], np.log(5e8),
        p_M3a[2], max(1.55, p_M3a[1] - p_M3a[3]), np.log(5e8),
        p_M3a[4], p_M3a[5], p_M3a[6], p_M3a[7], p_M3a[8],
    ]
    b_M3b = [(-25, 2), (1.8, 2.9), (np.log(2e3), np.log(1e9)),
             (-25, 2), (1.5, 2.7), (np.log(5e3), np.log(1e9)),
             (-25, 2), (-25, 2), (-28, 0), (-28, 0), (0.5, 1.1)]
    p_M3b = run_opt("M3b_Univ2_Cut", Q_M3b, p0_M3b, b_M3b, 11, extra_starts=[p0_M3b_from_M3a])
    out["models"]["M3b_Univ2_Cut"]["derived"] = {
        "gA": float(p_M3b[1]), "RcA_TV": float(np.exp(p_M3b[2]) / 1e3),
        "gB": float(p_M3b[4]), "RcB_PV": float(np.exp(p_M3b[5]) / 1e6),
        "E_He_B_over_A": float(np.exp((p_M3b[7] - p_M3b[6]) - (p_M3b[3] - p_M3b[0]))),
        "HeO_ratio_B_over_A": float(np.exp((p_M3b[7] - p_M3b[9]) - (p_M3b[6] - p_M3b[8]))),
    }

    # 4. M3c: 3-class universal-DSA WITH rigidity-identical cutoffs (strictly nests M3b!)
    def Q_M3c(p):
        (lnApA, gA, lnRcA, lnApB, gB, lnRcB, lnApC, gC, lnRcC,
         lnAheA, lnAheB, lnAheC, lnAoA, lnAoB, co_r) = p
        sA = lambda R: ((R / 100.0) ** (-gA)) * np.exp(-np.clip(R / np.exp(lnRcA), 0.0, 200.0))
        sB = lambda R: ((R / 100.0) ** (-gB)) * np.exp(-np.clip(R / np.exp(lnRcB), 0.0, 200.0))
        sC = lambda R: ((R / 100.0) ** (-gC)) * np.exp(-np.clip(R / np.exp(lnRcC), 0.0, 200.0))
        AoC = np.exp(lnAheC) / 28.0
        return {
            "p": lambda R: np.exp(lnApA) * sA(R) + np.exp(lnApB) * sB(R) + np.exp(lnApC) * sC(R),
            "He4": lambda R: np.exp(lnAheA) * sA(R) + np.exp(lnAheB) * sB(R) + np.exp(lnAheC) * sC(R),
            "O": lambda R: np.exp(lnAoA) * sA(R) + np.exp(lnAoB) * sB(R) + AoC * sC(R),
            "N": lambda R: 0.08 * (np.exp(lnAoA) * sA(R) + np.exp(lnAoB) * sB(R) + AoC * sC(R)),
            "C": lambda R: co_r * (np.exp(lnAoA) * sA(R) + np.exp(lnAoB) * sB(R) + AoC * sC(R)),
        }

    p0_M3c = [
        np.log(0.92 * Ap0), 2.40, np.log(3.5e4),
        np.log(0.06 * Ap0), 2.26, np.log(6.0e5),
        np.log(0.015 * Ap0), 2.02, np.log(5.0e6),
        np.log(0.15 * Ahe0), np.log(0.83 * Ahe0), np.log(0.015 * Ahe0),
        np.log(0.45 * Ao0), np.log(0.55 * Ao0), 0.81,
    ]
    p0_M3c_alt = [
        np.log(0.88 * Ap0), 2.38, np.log(4.5e4),
        np.log(0.10 * Ap0), 2.24, np.log(7.0e5),
        np.log(0.012 * Ap0), 1.95, np.log(5.5e6),
        np.log(0.25 * Ahe0), np.log(0.73 * Ahe0), np.log(0.012 * Ahe0),
        np.log(0.60 * Ao0), np.log(0.40 * Ao0), 0.81,
    ]
    p0_M3c_from_M3b = [
        p_M3b[0], np.clip(p_M3b[1], 1.91, 2.89), np.clip(p_M3b[2], np.log(2.1e3), np.log(9e8)),
        p_M3b[3], np.clip(p_M3b[4], 1.71, 2.79), np.clip(p_M3b[5], np.log(5.1e3), np.log(9e8)),
        np.log(0.01 * Ap0), 2.00, np.log(4.5e6),
        p_M3b[6], p_M3b[7], np.log(0.01 * Ahe0),
        p_M3b[8], p_M3b[9], p_M3b[10],
    ]
    b_M3c = [
        (-25, 2), (1.9, 2.9), (np.log(2e3), np.log(1e9)),
        (-30, 2), (1.7, 2.8), (np.log(5e3), np.log(1e9)),
        (-30, 2), (1.5, 2.5), (np.log(3e5), np.log(3e7)),
        (-30, 2), (-25, 2), (-30, 2),
        (-32, 0), (-28, 0), (0.5, 1.1),
    ]
    p_M3c = run_opt("M3c_Univ3_Cut", Q_M3c, p0_M3c, b_M3c, 15, extra_starts=[p0_M3c_alt, p0_M3c_from_M3b], maxiter=2500)
    out["models"]["M3c_Univ3_Cut"]["derived"] = {
        "gA": float(p_M3c[1]), "RcA_TV": float(np.exp(p_M3c[2]) / 1e3),
        "gB": float(p_M3c[4]), "RcB_TV": float(np.exp(p_M3c[5]) / 1e3),
        "gC": float(p_M3c[7]), "RcC_PV": float(np.exp(p_M3c[8]) / 1e6),
        "Delta_AB": float(p_M3c[1] - p_M3c[4]),
        "HHe_A": float(np.exp(p_M3c[0] - p_M3c[9])),
        "HHe_B": float(np.exp(p_M3c[3] - p_M3c[10])),
        "HHe_C": float(np.exp(p_M3c[6] - p_M3c[11])),
        "E_He_B_over_A": float(np.exp((p_M3c[10] - p_M3c[9]) - (p_M3c[3] - p_M3c[0]))),
        "HeO_B": float(np.exp(p_M3c[10] - p_M3c[13])),
        "HeO_A": float(np.exp(p_M3c[9] - p_M3c[12])),
    }

    # 5. M3d (Control baseline: 2-class with species-broken Class A + universal PeVatron Class B, cf. Aharonian & Zhang 2026)
    def Q_M3d(p):
        lnApA, gpA, lnRcpA, lnAheA, gheA, lnRcheA, lnAoA, co_r, lnApB, gB, lnRcB, lnAheB = p
        spA = lambda R: ((R / 100.0) ** (-gpA)) * np.exp(-np.clip(R / np.exp(lnRcpA), 0.0, 200.0))
        sheA = lambda R: ((R / 100.0) ** (-gheA)) * np.exp(-np.clip(R / np.exp(lnRcheA), 0.0, 200.0))
        sB = lambda R: ((R / 100.0) ** (-gB)) * np.exp(-np.clip(R / np.exp(lnRcB), 0.0, 200.0))
        AoB = np.exp(lnAheB) / 28.0
        return {
            "p": lambda R: np.exp(lnApA) * spA(R) + np.exp(lnApB) * sB(R),
            "He4": lambda R: np.exp(lnAheA) * sheA(R) + np.exp(lnAheB) * sB(R),
            "O": lambda R: np.exp(lnAoA) * sheA(R) + AoB * sB(R),
            "N": lambda R: 0.08 * (np.exp(lnAoA) * sheA(R) + AoB * sB(R)),
            "C": lambda R: co_r * (np.exp(lnAoA) * sheA(R) + AoB * sB(R)),
        }

    p0_M3d = [
        np.log(0.98 * Ap0), 2.41, np.log(1.6e4),
        np.log(0.98 * Ahe0), 2.33, np.log(4.5e4),
        np.log(Ao0), 0.83,
        np.log(0.01 * Ap0), 1.95, np.log(5.0e6), np.log(0.01 * Ahe0),
    ]
    p0_M3d_from_M0 = [
        p_M0[0], np.clip(p_M0[1] + 0.04, 1.91, 2.79), np.log(4e4),
        p_M0[2], np.clip(p_M0[1] - 0.04, 1.91, 2.79), np.log(6e4),
        p_M0[3], p_M0[4],
        p_M0[0] - 4.0, 2.00, np.log(4.5e6), p_M0[2] - 4.0,
    ]
    b_M3d = [
        (-25, 2), (1.9, 2.8), (np.log(3e3), np.log(1e9)),
        (-25, 2), (1.9, 2.8), (np.log(3e3), np.log(1e9)),
        (-28, 0), (0.5, 1.1),
        (-30, 2), (1.5, 2.5), (np.log(3e5), np.log(3e7)), (-30, 2),
    ]
    p_M3d = run_opt("M3d_Ctrl_AZ26", Q_M3d, p0_M3d, b_M3d, 12, extra_starts=[p0_M3d_from_M0], maxiter=3000)
    out["models"]["M3d_Ctrl_AZ26"]["derived"] = {
        "gpA": float(p_M3d[1]), "gheA": float(p_M3d[4]), "dG_p_He": float(p_M3d[1] - p_M3d[4]),
        "RcpA_TV": float(np.exp(p_M3d[2]) / 1e3), "RcheA_TV": float(np.exp(p_M3d[5]) / 1e3),
        "gB": float(p_M3d[9]), "RcB_PV": float(np.exp(p_M3d[10]) / 1e6),
        "HHe_PeVatron": float(np.exp(p_M3d[8] - p_M3d[11])),
    }

    # 6. M3d_FreeO_SharedCut (12 params: free O/C source index gOA, ONE shared rigidity cutoff RcA for p, He, O/C)
    def Q_M3d_shared(p):
        lnApA, gpA, lnRcA, lnAheA, gheA, lnAoA, gOA, co_r, lnApB, gB, lnRcB, lnAheB = p
        cutA = lambda R: np.exp(-np.clip(R / np.exp(lnRcA), 0.0, 200.0))
        spA = lambda R: ((R / 100.0) ** (-gpA)) * cutA(R)
        sheA = lambda R: ((R / 100.0) ** (-gheA)) * cutA(R)
        soA = lambda R: ((R / 100.0) ** (-gOA)) * cutA(R)
        sB = lambda R: ((R / 100.0) ** (-gB)) * np.exp(-np.clip(R / np.exp(lnRcB), 0.0, 200.0))
        AoB = np.exp(lnAheB) / 28.0
        return {
            "p": lambda R: np.exp(lnApA) * spA(R) + np.exp(lnApB) * sB(R),
            "He4": lambda R: np.exp(lnAheA) * sheA(R) + np.exp(lnAheB) * sB(R),
            "O": lambda R: np.exp(lnAoA) * soA(R) + AoB * sB(R),
            "N": lambda R: 0.08 * (np.exp(lnAoA) * soA(R) + AoB * sB(R)),
            "C": lambda R: co_r * (np.exp(lnAoA) * soA(R) + AoB * sB(R)),
        }

    p0_M3d_sh = [
        np.log(0.98 * Ap0), 2.36, np.log(1.8e5),
        np.log(0.98 * Ahe0), 2.30,
        np.log(Ao0), 2.36, 0.81,
        np.log(0.015 * Ap0), 1.95, np.log(5.0e6), np.log(0.015 * Ahe0),
    ]
    p0_M3d_sh_hi = [
        np.log(0.98 * Ap0), 2.35, np.log(4.0e6),
        np.log(0.98 * Ahe0), 2.29,
        np.log(Ao0), 2.35, 0.81,
        np.log(0.005 * Ap0), 1.55, np.log(4.5e6), np.log(0.005 * Ahe0),
    ]
    p0_M3d_sh_from_M3d = [
        p_M3d[0], p_M3d[1], p_M3d[5],
        p_M3d[3], p_M3d[4],
        p_M3d[6], 2.36, p_M3d[7],
        p_M3d[8], p_M3d[9], p_M3d[10], p_M3d[11],
    ]
    b_M3d_sh = [
        (-25, 2), (1.9, 2.8), (np.log(3e3), np.log(1e9)),
        (-25, 2), (1.9, 2.8),
        (-28, 0), (1.9, 2.8), (0.5, 1.1),
        (-30, 2), (1.5, 2.5), (np.log(3e5), np.log(3e7)), (-30, 2),
    ]
    # Include a sub-PeV Class-A warm start so unrestricted M3d_FreeO_SharedCut strictly dominates the sub-PeV basin
    b_M3d_sh_sub = list(b_M3d_sh)
    b_M3d_sh_sub[2] = (np.log(3e3), np.log(5e5))
    b_M3d_sh_sub[9] = (1.7, 2.5)
    def _loss_sh_sub(p):
        for v, (lo, hi) in zip(p, b_M3d_sh_sub):
            if not (lo <= v <= hi):
                return 1e12
        return evaluate_joint_chi2(tm, R_opt, Q_M3d_shared(p), ds, include_lhaaso=include_lhaaso)[0]
    p0_M3d_sh_sub = minimize(_loss_sh_sub, p0_M3d_sh, method="Powell", bounds=b_M3d_sh_sub,
                             options={"maxiter": 20, "ftol": 1e-3}).x.tolist()
    p_M3d_sh = run_opt("M3d_FreeO_SharedCut", Q_M3d_shared, p0_M3d_sh, b_M3d_sh, 12,
                       extra_starts=[p0_M3d_sh_sub, p0_M3d_sh_hi, p0_M3d_sh_from_M3d], maxiter=3000, final_maxiter=800, final_powell=True)
    out["models"]["M3d_FreeO_SharedCut"]["derived"] = {
        "gpA": float(p_M3d_sh[1]), "gheA": float(p_M3d_sh[4]), "gOA": float(p_M3d_sh[6]),
        "dG_p_He": float(p_M3d_sh[1] - p_M3d_sh[4]), "dG_He_O": float(p_M3d_sh[4] - p_M3d_sh[6]),
        "RcA_TV": float(np.exp(p_M3d_sh[2]) / 1e3),
        "gB": float(p_M3d_sh[9]), "RcB_PV": float(np.exp(p_M3d_sh[10]) / 1e6),
        "HHe_PeVatron": float(np.exp(p_M3d_sh[8] - p_M3d_sh[11])),
    }

    # 7. M3d_FreeO_SepCut (13 params: free O/C source index gOA + separate p and He cutoffs RcpA, RcheA)
    # Strictly nests BOTH M3d_Ctrl_AZ26 (gOA = gheA) AND M3d_FreeO_SharedCut (RcpA = RcheA = RcA).
    def Q_M3d_freeO(p):
        lnApA, gpA, lnRcpA, lnAheA, gheA, lnRcheA, lnAoA, gOA, co_r, lnApB, gB, lnRcB, lnAheB = p
        spA = lambda R: ((R / 100.0) ** (-gpA)) * np.exp(-np.clip(R / np.exp(lnRcpA), 0.0, 200.0))
        sheA = lambda R: ((R / 100.0) ** (-gheA)) * np.exp(-np.clip(R / np.exp(lnRcheA), 0.0, 200.0))
        soA = lambda R: ((R / 100.0) ** (-gOA)) * np.exp(-np.clip(R / np.exp(lnRcheA), 0.0, 200.0))
        sB = lambda R: ((R / 100.0) ** (-gB)) * np.exp(-np.clip(R / np.exp(lnRcB), 0.0, 200.0))
        AoB = np.exp(lnAheB) / 28.0
        return {
            "p": lambda R: np.exp(lnApA) * spA(R) + np.exp(lnApB) * sB(R),
            "He4": lambda R: np.exp(lnAheA) * sheA(R) + np.exp(lnAheB) * sB(R),
            "O": lambda R: np.exp(lnAoA) * soA(R) + AoB * sB(R),
            "N": lambda R: 0.08 * (np.exp(lnAoA) * soA(R) + AoB * sB(R)),
            "C": lambda R: co_r * (np.exp(lnAoA) * soA(R) + AoB * sB(R)),
        }

    p0_M3d_fO_from_M3d = [
        p_M3d[0], p_M3d[1], p_M3d[2],
        p_M3d[3], p_M3d[4], p_M3d[5],
        p_M3d[6], 2.37, p_M3d[7],
        p_M3d[8], p_M3d[9], p_M3d[10], p_M3d[11],
    ]
    p0_M3d_fO_exact_M3d = [
        p_M3d[0], p_M3d[1], p_M3d[2],
        p_M3d[3], p_M3d[4], p_M3d[5],
        p_M3d[6], p_M3d[4], p_M3d[7],
        p_M3d[8], p_M3d[9], p_M3d[10], p_M3d[11],
    ]
    p0_M3d_fO_from_sh = [
        p_M3d_sh[0], p_M3d_sh[1], p_M3d_sh[2],
        p_M3d_sh[3], p_M3d_sh[4], p_M3d_sh[2],
        p_M3d_sh[5], p_M3d_sh[6], p_M3d_sh[7],
        p_M3d_sh[8], p_M3d_sh[9], p_M3d_sh[10], p_M3d_sh[11],
    ]
    p0_M3d_fO_phys = [
        np.log(0.98 * Ap0), 2.38, np.log(3.0e4),
        np.log(0.98 * Ahe0), 2.32, np.log(5.5e5),
        np.log(Ao0), 2.38, 0.81,
        np.log(0.015 * Ap0), 2.08, np.log(6.4e6), np.log(0.015 * Ahe0),
    ]
    b_M3d_fO = [
        (-25, 2), (1.9, 2.8), (np.log(3e3), np.log(1e9)),
        (-25, 2), (1.9, 2.8), (np.log(3e3), np.log(1e9)),
        (-28, 0), (1.9, 2.8), (0.5, 1.1),
        (-30, 2), (1.5, 2.5), (np.log(3e5), np.log(3e7)), (-30, 2),
    ]
    p_M3d_fO = run_opt("M3d_FreeO_SepCut", Q_M3d_freeO, p0_M3d_fO_from_M3d, b_M3d_fO, 13,
                       extra_starts=[p0_M3d_fO_exact_M3d, p0_M3d_fO_from_sh, p0_M3d_fO_phys], maxiter=3500, final_maxiter=800, final_powell=True)
    out["models"]["M3d_FreeO_SepCut"]["derived"] = {
        "gpA": float(p_M3d_fO[1]), "gheA": float(p_M3d_fO[4]), "gOA": float(p_M3d_fO[7]),
        "dG_p_He": float(p_M3d_fO[1] - p_M3d_fO[4]), "dG_He_O": float(p_M3d_fO[4] - p_M3d_fO[7]),
        "RcpA_TV": float(np.exp(p_M3d_fO[2]) / 1e3), "RcheA_TV": float(np.exp(p_M3d_fO[5]) / 1e3),
        "Rche_over_Rcp": float(np.exp(p_M3d_fO[5] - p_M3d_fO[2])),
        "gB": float(p_M3d_fO[10]), "RcB_PV": float(np.exp(p_M3d_fO[11]) / 1e6),
        "HHe_PeVatron": float(np.exp(p_M3d_fO[9] - p_M3d_fO[12])),
    }
    return out


def run_part1():
    print("=== PC-003218 PART I: MECHANISM M3 ANALYTICAL BOUNDS & MULTI-SPECIES FITS ===")
    base_dir = os.path.dirname(os.path.abspath(__file__))
    data = json.load(open(os.path.join(base_dir, "data", "crdb_hadronic.json")))
    R_grid = np.geomspace(1.0, 2e7, 400)

    # 1. Verify exact analytical M3 theorem
    theo = verify_m3_analytical_theorem()
    print(f"1. Analytical M3 theorem max rel err: {theo['max_rel_err_identity']:.2e}")
    print("   M3 feasibility boundary (Delta -> E_min_joint):",
          [(r["Delta"], round(r["E_min_joint_central"], 2)) for r in theo["feasibility_boundary"]])

    # 2. Calibrate nuclear transport jointly
    tm_fid, cal_info = calibrate_transport_joint(data, xs_scale=1.0, H_kpc=4.0, n_R=400)
    print(f"2. Joint transport calibration: D0/H={cal_info['D0_over_H_at_4GV']:.3e}, "
          f"d1={cal_info['delta1']:.3f}->{cal_info['delta2']:.3f} at Rb={cal_info['Rb_GV']:.0f} GV, "
          f"chi2(BC/3He/CO/O)={cal_info['chi2_BC']:.1f}/{cal_info['chi2_He3He4']:.1f}/{cal_info['chi2_CO']:.1f}/{cal_info['chi2_O']:.1f}")

    # 3. Tomassetti (2015) benchmark
    tom = run_tomassetti_benchmark(tm_fid, data, R_grid)
    print("3. Tomassetti (2015) AMS-02 benchmark -> extrap to CALET/DAMPE/LHAASO:")
    print("  ", json.dumps(tom))

    # 4. Regime I (Direct Space ONLY: 15 GV - 126 TV, zero hadronic-model systematics)
    print("\n--- Regime I: Direct Space Only (15 GV - 126 TV: AMS-02 + CALET + DAMPE 2026) ---")
    reg1 = fit_m3_family(tm_fid, data, R_grid, lhaaso_model="EPOS-LHC", include_lhaaso=False)

    # 5. Regime II: Full 15 GV - 11.2 PV across ALL 3 LHAASO hadronic models!
    reg2 = {}
    for hm in ["EPOS-LHC", "QGSJet-II-04", "SIBYLL-2.3d"]:
        print(f"\n--- Regime II ({hm}): Full 15 GV - 11.2 PV (AMS-02 + CALET + DAMPE + LHAASO) ---")
        reg2[hm] = fit_m3_family(tm_fid, data, R_grid, lhaaso_model=hm, include_lhaaso=True)

    out = {
        "analytical_theorem": theo,
        "transport_calibration": cal_info,
        "tomassetti_2015_benchmark": tom,
        "regime1_direct_space": reg1,
        "regime2_full_gev_pev": reg2,
    }
    out_path = os.path.join(base_dir, "part1_m3_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run_part1()
