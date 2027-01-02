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
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import minimize
from nuclear_transport import (
    NuclearTransportModel, SPECIES,
    calibrate_transport_joint, build_master_dataset, evaluate_joint_chi2,
    ekn_of_R, R_of_ekn, beta_of_R,
)


def verify_m3_analytical_theorem(tm=None, data=None, R_grid=None):
    """
    1. Numerically verify the exact analytical two-power-law SOURCE-TERM identities:
         q_p(R) / q_He4(R) = r0 * (1 + (R/Rp)^Delta) / (1 + (R/RHe)^Delta),  Rp/RHe = E^(1/Delta)
         max_R |-d ln(q_p/q_He4)/d ln R| = Delta * (sqrt(E) - 1) / (sqrt(E) + 1)
         at R_m = sqrt(Rp * RHe), and total source drop over (0, inf) = E.
    2. Include exact 1D slab-halo propagation (escape, inelastic loss, secondary 3He conservation)
       and Gleeson-Axford solar modulation to connect observed TOA H/He(R) to E_He:
         rho_TOA(R) = [K0(R) / (1 + f3_TOA(R))] * [q_He4(R_IS,p) / q_He4(R_IS,He4)] * rho_src(R_IS,p)
       evaluating the exact transfer drop T_prop+mod(R1)/T_prop+mod(R2) across the fiducial
       model and +-15% differential cross-section / proton-elasticity bracket.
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

    # Pure source-term feasibility boundary (before propagation/modulation) for reference
    src_feas_curve = []
    for Delta in [0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.70]:
        E_min_slope = np.inf if Delta <= 0.085 else ((1.0 + 0.085 / Delta) / (1.0 - 0.085 / Delta)) ** 2
        src_feas_curve.append({
            "Delta": Delta,
            "E_min_src_slope_0p085": float(E_min_slope),
        })

    prop_mod_summary = None
    feas_curve = src_feas_curve
    if tm is not None and data is not None and R_grid is not None:
        def exact_K0(tm_obj, R_val):
            R_arr = np.array([R_val])
            phi = tm_obj.phi_GV
            res = {}
            for sp in ("p", "He4"):
                A, Z = SPECIES[sp]
                R_is = float(R_of_ekn(ekn_of_R(R_arr, A, Z) + (Z / A) * phi, A, Z)[0])
                M = float(((R_val / R_is) ** 2) * (beta_of_R(R_val, A, Z) / beta_of_R(R_is, A, Z)))
                X_tot = float(1.0 / (1.0 / tm_obj.X_esc(R_is, A=A, Z=Z) + tm_obj._grammage_inv_inel(sp, R_is)))
                res[sp] = (R_is, M, X_tot)
            K0 = (res["p"][1] * res["p"][2]) / (res["He4"][1] * res["He4"][2])
            return res["p"][0], res["He4"][0], K0

        ams_hh = data["H_He_R"]["AMS02(2011/05-2018/05)"]
        pt10 = min(ams_hh, key=lambda r: abs(r["E"] - 10.54))
        pt15 = min([r for r in ams_hh if r["E"] >= 15.0], key=lambda r: r["E"])
        pt50k = data["H_He_R"]["CALET(2015/10-2022/04)"][-1]
        R1, y1, e1 = pt10["E"], pt10["val"], float(np.hypot(0.5 * (pt10["stat_lo"] + pt10["stat_hi"]), 0.5 * (pt10["sys_lo"] + pt10["sys_hi"])))
        R1_15, y1_15, e1_15 = pt15["E"], pt15["val"], float(np.hypot(0.5 * (pt15["stat_lo"] + pt15["stat_hi"]), 0.5 * (pt15["sys_lo"] + pt15["sys_hi"])))
        R2, y2, e2 = pt50k["E"], pt50k["val"], float(np.hypot(0.5 * (pt50k["stat_lo"] + pt50k["stat_hi"]), 0.5 * (pt50k["sys_lo"] + pt50k["sys_hi"])))

        # Verify exact factorization on a two-class power-law test spectrum (Delta=0.25, E=4.0)
        R_He_t, Delta_t, E_t, gA_t = 1000.0, 0.25, 4.0, 2.40
        R_p_t = R_He_t * (E_t ** (1.0 / Delta_t))
        Q_test = {
            "p": lambda Rv: 5.0 * ((Rv / 100.0) ** (-gA_t)) * (1.0 + (Rv / R_p_t) ** Delta_t),
            "He4": lambda Rv: 1.0 * ((Rv / 100.0) ** (-gA_t)) * (1.0 + (Rv / R_He_t) ** Delta_t),
            "O": lambda Rv: 0.036 * ((Rv / 100.0) ** (-gA_t)),
            "N": lambda Rv: 0.003 * ((Rv / 100.0) ** (-gA_t)),
            "C": lambda Rv: 0.030 * ((Rv / 100.0) ** (-gA_t)),
        }
        lis_t = tm.propagate_network(R_grid, Q_test)
        fac_errs = []
        for R_chk in [R1, R1_15, R2]:
            Rp_is, Rhe_is, K0 = exact_K0(tm, R_chk)
            p_toa = float(tm.modulate_flux([R_chk], R_grid, lis_t["p"], *SPECIES["p"])[0])
            he4_toa = float(tm.modulate_flux([R_chk], R_grid, lis_t["He4"], *SPECIES["He4"])[0])
            he3_toa = float(tm.modulate_flux([R_chk], R_grid, lis_t["He3"], *SPECIES["He3"])[0])
            f3_toa = he3_toa / he4_toa
            rho_num = p_toa / (he4_toa + he3_toa)
            rho_ex = (K0 / (1.0 + f3_toa)) * float(Q_test["He4"](Rp_is) / Q_test["He4"](Rhe_is)) * float(Q_test["p"](Rp_is) / Q_test["He4"](Rp_is))
            fac_errs.append(abs(rho_ex / rho_num - 1.0))

        # Transfer drop T_prop+mod(R1)/T_prop+mod(R2) across fiducial and +-15% differential XS / elasticity bracket
        Q_u = {
            "p": lambda Rv: 5.0 * (Rv / 100.0) ** (-2.35),
            "He4": lambda Rv: 1.0 * (Rv / 100.0) ** (-2.35),
            "O": lambda Rv: 0.036 * (Rv / 100.0) ** (-2.35),
            "N": lambda Rv: 0.003 * (Rv / 100.0) ** (-2.35),
            "C": lambda Rv: 0.030 * (Rv / 100.0) ** (-2.35),
        }
        r_obs_10 = float(y1 / y2)
        err_r_10 = float(r_obs_10 * np.hypot(e1 / y1, e2 / y2))
        r_obs_15 = float(y1_15 / y2)
        err_r_15 = float(r_obs_15 * np.hypot(e1_15 / y1_15, e2 / y2))

        xs_cases = []
        for label, he3_m, b_m, p_mb in [
            ("fiducial_p29", 1.0, 1.0, 29.0),
            ("catastrophic_p41", 1.0, 1.0, 41.0),
            ("low_3He_0p85", 0.85, 1.0, 29.0),
            ("high_3He_1p15", 1.15, 1.0, 29.0),
            ("high_Xesc_b0p85", 1.0, 0.85, 29.0),
            ("low_Xesc_b1p15", 1.0, 1.15, 29.0),
        ]:
            tm_t = NuclearTransportModel(
                D0_over_H=tm.D0_over_H * b_m, H_kpc=tm.H_kpc, delta1=tm.delta1, delta2=tm.delta2,
                Rb_GV=tm.Rb_GV, Rl_GV=tm.Rl_GV, eta=tm.eta, phi_GV=tm.phi_GV,
                b_prod_scale=tm.b_prod_scale * b_m, he3_prod_scale=tm.he3_prod_scale * he3_m,
                p_base_mb=p_mb,
            )
            Rp1, Rhe1, K0_1 = exact_K0(tm_t, R1)
            Rp15, Rhe15, K0_15 = exact_K0(tm_t, R1_15)
            Rp2, Rhe2, K0_2 = exact_K0(tm_t, R2)
            lis_u = tm_t.propagate_network(R_grid, Q_u)
            def get_f3(Rv):
                return float(
                    tm_t.modulate_flux([Rv], R_grid, lis_u["He3"], *SPECIES["He3"])[0]
                    / tm_t.modulate_flux([Rv], R_grid, lis_u["He4"], *SPECIES["He4"])[0]
                )
            f3_10, f3_15, f3_50k = get_f3(R1), get_f3(R1_15), get_f3(R2)
            T_drop_10 = float((K0_1 / K0_2) * ((1.0 + f3_50k) / (1.0 + f3_10)) * ((Rhe1 / Rp1) ** 2.35))
            T_drop_15 = float((K0_15 / K0_2) * ((1.0 + f3_50k) / (1.0 + f3_15)) * ((Rhe15 / Rp15) ** 2.35))
            dg_1TV = float(np.interp(np.log(1000.0), np.log(R_grid), -np.gradient(np.log(lis_u["p"] / lis_u["He"]), np.log(R_grid))))
            xs_cases.append({
                "case": label, "K0_10_over_50k": float(K0_1 / K0_2),
                "f3_10GV": f3_10, "f3_50TV": f3_50k,
                "T_drop_10p5_to_50k": T_drop_10, "T_drop_15p9_to_50k": T_drop_15,
                "E_min_drop_central_10p5": float(r_obs_10 / T_drop_10),
                "E_min_drop_1sig_10p5": float((r_obs_10 - err_r_10) / T_drop_10),
                "E_min_drop_central_15p9": float(r_obs_15 / T_drop_15),
                "dG_spall_1TV": dg_1TV,
            })

        fid = xs_cases[0]
        dg_spall_1TV_fid = fid["dG_spall_1TV"]
        dg_spall_1TV_hi = max(c["dG_spall_1TV"] for c in xs_cases)
        # Propagation+modulation corrected feasibility curve (10.54 GV -> 50.1 TV drop + >= 1 TV slope 0.085 - dG_spall_1TV)
        feas_curve = []
        dg_src_target_fid = 0.085 - dg_spall_1TV_fid
        dg_src_target_cons = 0.085 - dg_spall_1TV_hi
        for Delta in [0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.70]:
            E_sl_fid = np.inf if Delta <= dg_src_target_fid else ((Delta + dg_src_target_fid) / (Delta - dg_src_target_fid)) ** 2
            E_sl_cons = np.inf if Delta <= dg_src_target_cons else ((Delta + dg_src_target_cons) / (Delta - dg_src_target_cons)) ** 2
            feas_curve.append({
                "Delta": Delta,
                "E_min_src_slope_fid_1TV": float(E_sl_fid),
                "E_min_src_slope_cons_1TV": float(E_sl_cons),
                "E_min_drop_propmod_central": fid["E_min_drop_central_10p5"],
                "E_min_drop_propmod_1sig": fid["E_min_drop_1sig_10p5"],
                "E_min_joint_propmod_central": float(max(E_sl_fid, fid["E_min_drop_central_10p5"])),
            })

        # Sweep across 240 two-power-law source spectra to verify source-spectrum robustness of T_prop+mod(R1)/T_prop+mod(R2)
        t_sweep = []
        t_sweep_ams3he = []
        for gA_s in [2.30, 2.40, 2.50, 2.65]:
            for D_s in [0.10, 0.25, 0.50, 0.80]:
                gB_s = gA_s - D_s
                for E_s in [1.5, 2.5, 4.0, 10.0, 50.0]:
                    for Rp_s in [50.0, 500.0, 5000.0]:
                        Rhe_s = Rp_s * (E_s ** (-1.0 / D_s))
                        Q_s = {
                            "p": lambda Rg, gA=gA_s, gB=gB_s, Rp=Rp_s, D=D_s: 1e-2 * ((Rg / 100.0) ** (-gA) + ((Rp / 100.0) ** (-D)) * (Rg / 100.0) ** (-gB)),
                            "He4": lambda Rg, gA=gA_s, gB=gB_s, Rhe=Rhe_s, D=D_s: (1e-2 / 4.7) * ((Rg / 100.0) ** (-gA) + ((Rhe / 100.0) ** (-D)) * (Rg / 100.0) ** (-gB)),
                            "O": lambda Rg: 1e-4 * (Rg / 100.0) ** (-2.355),
                            "N": lambda Rg: 0.07e-4 * (Rg / 100.0) ** (-2.355),
                            "C": lambda Rg: 0.81e-4 * (Rg / 100.0) ** (-2.355),
                        }
                        lis_s = tm.propagate_network(R_grid, Q_s)
                        R_pair = np.array([R1, R2])
                        jp_s = tm.modulate_flux(R_pair, R_grid, lis_s["p"], *SPECIES["p"])
                        jhe4_s = tm.modulate_flux(R_pair, R_grid, lis_s["He4"], *SPECIES["He4"])
                        jhe3_s = tm.modulate_flux(R_pair, R_grid, lis_s["He3"], *SPECIES["He3"])
                        rho_toa_s = jp_s / (jhe4_s + jhe3_s)
                        R_isp_s = np.sqrt(R_pair ** 2 + 2.0 * tm.phi_GV * np.sqrt(R_pair ** 2 + 0.93827208816 ** 2) + tm.phi_GV ** 2)
                        rho_src_s = Q_s["p"](R_isp_s) / Q_s["He4"](R_isp_s)
                        Tr_s = float((rho_toa_s[0] / rho_src_s[0]) / (rho_toa_s[1] / rho_src_s[1]))
                        f3_10 = float(jhe3_s[0] / jhe4_s[0])
                        t_sweep.append(Tr_s)
                        if 0.094 <= f3_10 <= 0.127:
                            t_sweep_ams3he.append(Tr_s)

        prop_mod_summary = {
            "max_rel_err_factorization": float(max(fac_errs)),
            "R1_10p5_GV": float(R1), "HHe_10p5": float(y1), "err_10p5": e1,
            "R1_15p9_GV": float(R1_15), "HHe_15p9": float(y1_15), "err_15p9": e1_15,
            "R2_50p1_TV": float(R2), "HHe_50p1": float(y2), "err_50p1": e2,
            "obs_drop_10p5_to_50k": r_obs_10, "obs_drop_10p5_err": err_r_10,
            "obs_drop_15p9_to_50k": r_obs_15, "obs_drop_15p9_err": err_r_15,
            "T_drop_10p5_fid": fid["T_drop_10p5_to_50k"],
            "T_drop_10p5_bracket": [min(c["T_drop_10p5_to_50k"] for c in xs_cases), max(c["T_drop_10p5_to_50k"] for c in xs_cases)],
            "T_drop_240_source_grid_range": [float(min(t_sweep)), float(max(t_sweep))],
            "T_drop_ams3he_matched_range": [float(min(t_sweep_ams3he)), float(max(t_sweep_ams3he))],
            "n_source_grid": len(t_sweep), "n_ams3he_matched": len(t_sweep_ams3he),
            "E_min_drop_central_fid": fid["E_min_drop_central_10p5"],
            "E_min_drop_central_bracket": [min(c["E_min_drop_central_10p5"] for c in xs_cases), max(c["E_min_drop_central_10p5"] for c in xs_cases)],
            "E_min_drop_1sig_fid": fid["E_min_drop_1sig_10p5"],
            "E_min_drop_1sig_bracket": [min(c["E_min_drop_1sig_10p5"] for c in xs_cases), max(c["E_min_drop_1sig_10p5"] for c in xs_cases)],
            "xs_cases": xs_cases,
        }

    return {
        "max_rel_err_identity": float(max_err),
        "checks": checks[:6],
        "propagation_modulation_bound": prop_mod_summary,
        "feasibility_boundary": feas_curve,
    }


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
                            options={"maxiter": 20, "ftol": 1e-4, "xtol": 1e-4})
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
    p0_M3b_subPeV = [np.log(0.65 * Ap0), 2.44, np.log(6.0e3), np.log(0.35 * Ap0), 2.24, np.log(1.0e7),
                     np.log(0.35 * Ahe0), np.log(0.65 * Ahe0), np.log(0.60 * Ao0), np.log(0.40 * Ao0), 0.81]
    p0_M3b_from_M3a = [
        p_M3a[0], p_M3a[1], np.log(5e8),
        p_M3a[2], max(1.55, p_M3a[1] - p_M3a[3]), np.log(5e8),
        p_M3a[4], p_M3a[5], p_M3a[6], p_M3a[7], p_M3a[8],
    ]
    b_M3b = [(-25, 2), (1.8, 2.9), (np.log(2e3), np.log(1e9)),
             (-25, 2), (1.5, 2.7), (np.log(5e3), np.log(1e9)),
             (-25, 2), (-25, 2), (-28, 0), (-28, 0), (0.5, 1.1)]
    p_M3b = run_opt("M3b_Univ2_Cut", Q_M3b, p0_M3b_subPeV, b_M3b, 11,
                    extra_starts=[p0_M3b, p0_M3b_from_M3a], maxiter=1800, final_maxiter=700, final_powell=True)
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
        np.log(0.95 * Ap0), 2.37, np.log(4.5e4),
        np.log(0.05 * Ap0), 1.98, np.log(2.2e5),
        np.log(0.02 * Ap0), 1.95, np.log(5.5e6),
        np.log(0.80 * Ahe0), np.log(0.18 * Ahe0), np.log(0.02 * Ahe0),
        np.log(0.95 * Ao0), np.log(0.04 * Ao0), 0.81,
    ]
    p0_M3c_enr15 = [
        np.log(0.96 * Ap0), 2.37, np.log(8.0e4),
        np.log(0.015 * Ap0), 1.99, np.log(2.2e5),
        np.log(0.02 * Ap0), 2.02, np.log(5.8e6),
        np.log(0.80 * Ahe0), np.log(0.18 * Ahe0), np.log(0.02 * Ahe0),
        np.log(0.98 * Ao0), np.log(0.005 * Ao0), 0.81,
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
    p_M3c = run_opt("M3c_Univ3_Cut", Q_M3c, p0_M3c_enr15, b_M3c, 15,
                    extra_starts=[p0_M3c, p0_M3c_from_M3b],
                    maxiter=2500, final_maxiter=2000, final_powell=True)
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


def _fit_m3_worker(args):
    tm_fid, data, R_grid, hm, inc = args
    return fit_m3_family(tm_fid, data, R_grid, lhaaso_model=hm, include_lhaaso=inc)


def run_part1():
    print("=== PC-003218 PART I: MECHANISM M3 ANALYTICAL BOUNDS & MULTI-SPECIES FITS ===")
    base_dir = os.path.dirname(os.path.abspath(__file__))
    data = json.load(open(os.path.join(base_dir, "data", "crdb_hadronic.json")))
    R_grid = np.geomspace(1.0, 2e7, 400)

    # 1. Calibrate nuclear transport jointly
    tm_fid, cal_info = calibrate_transport_joint(data, xs_scale=1.0, H_kpc=4.0, n_R=400)
    print(f"1. Joint transport calibration: D0/H={cal_info['D0_over_H_at_4GV']:.3e}, "
          f"d1={cal_info['delta1']:.3f}->{cal_info['delta2']:.3f} at Rb={cal_info['Rb_GV']:.0f} GV, "
          f"chi2(BC/3He/CO/O)={cal_info['chi2_BC']:.1f}/{cal_info['chi2_He3He4']:.1f}/{cal_info['chi2_CO']:.1f}/{cal_info['chi2_O']:.1f}")

    # 2. Verify exact analytical two-power-law source theorem + propagation/modulation bound
    theo = verify_m3_analytical_theorem(tm_fid, data, R_grid)
    pm_b = theo["propagation_modulation_bound"]
    print(f"2. Analytical two-power-law source theorem max rel err: {theo['max_rel_err_identity']:.2e} "
          f"| exact prop+mod factorization err: {pm_b['max_rel_err_factorization']:.2e} "
          f"| T_drop(10.5->50k)={pm_b['T_drop_10p5_fid']:.4f} -> E_min(cen)={pm_b['E_min_drop_central_fid']:.3f}")
    print("   Propagation-corrected M3 feasibility boundary (Delta -> E_min_joint):",
          [(r["Delta"], round(r["E_min_joint_propmod_central"], 2)) for r in theo["feasibility_boundary"]])

    # 3. Tomassetti (2015) benchmark
    tom = run_tomassetti_benchmark(tm_fid, data, R_grid)
    print("3. Tomassetti (2015) AMS-02 benchmark -> extrap to CALET/DAMPE/LHAASO:")
    print("  ", json.dumps(tom))

    # 4-5. Regime I & Regime II across all 3 LHAASO hadronic models (deterministic 2-worker execution)
    jobs = [
        (tm_fid, data, R_grid, "EPOS-LHC", False),
        (tm_fid, data, R_grid, "EPOS-LHC", True),
        (tm_fid, data, R_grid, "QGSJet-II-04", True),
        (tm_fid, data, R_grid, "SIBYLL-2.3d", True),
    ]
    with ProcessPoolExecutor(max_workers=2) as ex:
        res_list = list(ex.map(_fit_m3_worker, jobs))
    reg1 = res_list[0]
    reg2 = {"EPOS-LHC": res_list[1], "QGSJet-II-04": res_list[2], "SIBYLL-2.3d": res_list[3]}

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
