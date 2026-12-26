"""
Addendum verification script reproducing R1-R3 audit tables cited in solution.md:
  1. verify_muon_cooling.csv           (R2: exact mu/pi synch cooling breaks on all 19/19 B_proton_synch rows)
  2. verify_blr_profile_sensitivity.csv (R3: piecewise step vs smooth GT09 (17/12)/(1+(r/R)^3) BLR profile)
  3. verify_r1_highiter.csv            (R1: max_iter=250 audit of worst-case AM3, tau_gg, and flaring B=100 G rows)

Runs strictly single-core and offline using bundled data/model_parameters.csv and sweep_results.csv.
"""

import math
import os
import sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import microphysics as mp
import lephad_solver as ls
import verify_solver as vs
import run_mechanism_sweep as rms

# Physical constants (CGS / PeV)
C_LIGHT = 2.99792458e10
SIGMA_T = 6.6524587321e-25
M_E_G = 9.1093837015e-28
M_MU_G = 1.883531627e-25
TAU_MU_S = 2.1969811e-6
M_MU_PEV = 105.6583755e-9
M_PI_G = 2.488068e-25
TAU_PI_S = 2.6033e-8
M_PI_PEV = 139.57039e-9


def run_muon_cooling_audit(df_sw, states_map):
    sub = df_sw[df_sw["regime"] == "B_proton_synch"].copy()
    rows = []
    for _, r in sub.iterrows():
        sid = str(r["state_id"])
        b = states_map[sid]
        B = float(r["B_G"])
        uB = B * B / (8.0 * math.pi)
        gam_mu_c = math.sqrt(3.0 * M_MU_G**3 * C_LIGHT / (4.0 * M_E_G**2 * SIGMA_T * uB * TAU_MU_S))
        gam_pi_c = math.sqrt(3.0 * M_PI_G**3 * C_LIGHT / (4.0 * M_E_G**2 * SIGMA_T * uB * TAU_PI_S))
        boost = b.delta_D / (1.0 + b.z)
        E_mu_c = (1.0 / 3.0) * boost * gam_mu_c * M_MU_PEV
        E_pi_c = (1.0 / 4.0) * boost * gam_pi_c * M_PI_PEV
        E_pk = float(r["E_nu_pk_PeV"])
        # Prompt pi->mu+nu_mu accounts for 1/3 of all-flavor neutrinos; mu decay supplies 2/3.
        f_surv_mu = (1.0 / 3.0) + (2.0 / 3.0) / (1.0 + (E_pk / E_mu_c) ** 2)
        f_surv_pi = 1.0 / (1.0 + (E_pk / E_pi_c) ** 2)
        f_surv_tot = f_surv_pi * f_surv_mu
        r_unc = float(r["L_nu_over_L_GeV"])
        rows.append({
            "state_id": sid,
            "B_G": B,
            "delta_D": float(b.delta_D),
            "z": float(b.z),
            "converged": bool(r["converged"]),
            "E_nu_pk_PeV": E_pk,
            "E_mu_c_PeV": E_mu_c,
            "E_pi_c_PeV": E_pi_c,
            "f_surv_mu": f_surv_mu,
            "f_surv_pi": f_surv_pi,
            "f_surv_tot": f_surv_tot,
            "Lnu_LGeV_uncooled": r_unc,
            "Lnu_LGeV_cooled_est": r_unc * f_surv_tot,
            "rat_X": float(r["rat_X"]),
            "rat_GeV": float(r["rat_GeV"]),
        })
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(HERE, "verify_muon_cooling.csv"), index=False)
    print(f"Saved verify_muon_cooling.csv ({len(out)} rows)", flush=True)


def build_external_field_gt09(params, x_grid, dlnx):
    """Smooth Ghisellini & Tavecchio (2009) BLR/torus profile with (17/12)/(1+(r/R)^3)."""
    n_ext = np.zeros_like(x_grid)
    if params.R_diss <= 0.0 or params.L_disk <= 0.0:
        return n_ext, {"u_BLR_prime": 0.0, "u_torus_prime": 0.0, "delta_BLR": 0.0, "delta_torus": 0.0}

    L_d = params.L_disk
    G = params.Gamma_b
    beta_b = math.sqrt(max(0.0, 1.0 - 1.0 / (G * G)))
    R_BLR = 1.0e17 * math.sqrt(L_d / 1.0e45)
    R_torus = 2.5e18 * math.sqrt(L_d / 1.0e45)

    def d_smooth(r_diss, r_ext):
        return math.sqrt(17.0 / 12.0) * G / math.sqrt(1.0 + (r_diss / r_ext) ** 3)

    d_BLR = d_smooth(params.R_diss, R_BLR)
    d_torus = d_smooth(params.R_diss, R_torus)
    mu_BLR = 1.0 / math.sqrt(1.0 + (R_BLR / params.R_diss) ** 2) if params.R_diss > R_BLR else 0.0
    mu_tor = 1.0 / math.sqrt(1.0 + (R_torus / params.R_diss) ** 2) if params.R_diss > R_torus else 0.0
    boost_BLR = G if params.R_diss <= R_BLR else max(1.0 / G, G * (1.0 - beta_b * mu_BLR))
    boost_tor = G if params.R_diss <= R_torus else max(1.0 / G, G * (1.0 - beta_b * mu_tor))

    def add_gaussian_line(E_eV, L_line, R_ext, d_rel, boost, frac_width=0.05):
        u_prime = (d_rel * d_rel * L_line) / (4.0 * math.pi * R_ext * R_ext * mp.C_LIGHT)
        xc = (boost * E_eV) / mp.ME_C2_EV
        sig = frac_width * xc
        prof = np.exp(-0.5 * ((x_grid - xc) / sig) ** 2)
        integ = np.trapezoid(prof * x_grid, x_grid)
        if integ > 0.0:
            n_ext[:] += (u_prime / mp.ME_C2_ERG) * (prof / integ)
        return u_prime

    u_blr = 0.0
    u_blr += add_gaussian_line(10.2, params.xi_BLR_Lya * L_d, R_BLR, d_BLR, boost_BLR, 0.05)
    u_blr += add_gaussian_line(40.8, params.xi_BLR_HeII * L_d, R_BLR, d_BLR, boost_BLR, 0.05)

    # Thomson-scattered Shakura-Sunyaev disk (matches lephad_solver.build_external_photon_field)
    G_grav = 6.67430e-8
    M_sun = 1.98847e33
    sigma_SB = 5.670374419e-5
    R_in = 6.0 * G_grav * params.M_BH * M_sun / (mp.C_LIGHT ** 2)
    Mdot = L_d / (0.1 * mp.C_LIGHT ** 2)
    T_max = (3.0 * G_grav * params.M_BH * M_sun * Mdot / (8.0 * math.pi * sigma_SB * R_in ** 3)) ** 0.25 * 0.488
    u_sc_disk = (d_BLR * d_BLR * params.xi_BLR_disk * L_d) / (4.0 * math.pi * R_BLR * R_BLR * mp.C_LIGHT)
    x_kT_d = (boost_BLR * mp.K_BOLTZ * T_max) / mp.ME_C2_ERG
    arg_d = np.clip(x_grid / max(x_kT_d, 1e-30), 1e-30, 500.0)
    bb_d = (x_grid ** 2) / np.expm1(arg_d)
    bb_d[x_grid / max(x_kT_d, 1e-30) > 500.0] = 0.0
    int_d = np.trapezoid(bb_d * x_grid, x_grid)
    if int_d > 0.0:
        n_ext[:] += (u_sc_disk / mp.ME_C2_ERG) * (bb_d / int_d)
    u_blr += u_sc_disk

    L_tor = params.xi_torus * L_d
    u_tor = (d_torus * d_torus * L_tor) / (4.0 * math.pi * R_torus * R_torus * mp.C_LIGHT)
    x_kT_t = (boost_tor * mp.K_BOLTZ * params.T_torus) / mp.ME_C2_ERG
    arg_t = np.clip(x_grid / max(x_kT_t, 1e-30), 1e-30, 500.0)
    bb_t = (x_grid ** 2) / np.expm1(arg_t)
    bb_t[x_grid / max(x_kT_t, 1e-30) > 500.0] = 0.0
    int_t = np.trapezoid(bb_t * x_grid, x_grid)
    if int_t > 0.0:
        n_ext[:] += (u_tor / mp.ME_C2_ERG) * (bb_t / int_t)

    return n_ext, {
        "R_BLR": R_BLR,
        "R_torus": R_torus,
        "u_BLR_prime": float(u_blr),
        "u_torus_prime": float(u_tor),
        "delta_BLR": float(d_BLR),
        "delta_torus": float(d_torus),
        "boost_BLR": float(boost_BLR),
        "boost_torus": float(boost_tor),
    }


def run_blr_profile_sensitivity(states_map):
    cases = [
        ("FSRQ_Q_3C279", 1.0e45),
        ("FSRQ_F_3C279", 1.0e45),
        ("FSRQ_Q_PKS2345", 2.53e46),
    ]
    sv = ls.LepHadSolver(ls.SolverConfig(n_dec_e=12, n_dec_p=12, n_dec_ph=12, max_iter=120, tol=5e-5, damping=0.45))
    orig_fn = ls.build_external_photon_field
    rows = []
    for sid, lp in cases:
        p = rms.clone_params(states_map[sid], L_p=lp)
        R_BLR = 1.0e17 * math.sqrt(p.L_disk / 1.0e45)
        for prof_name, fn in [("piecewise_step", orig_fn), ("gt09_smooth_17_12", build_external_field_gt09)]:
            ls.build_external_photon_field = fn
            try:
                res = sv.solve(p)
            finally:
                ls.build_external_photon_field = orig_fn
            m = res["metrics"]
            rows.append({
                "state_id": sid,
                "R_diss_over_RBLR": p.R_diss / R_BLR,
                "profile": prof_name,
                "u_BLR_prime": float(res["ext_info"]["u_BLR_prime"]),
                "converged": bool(res["converged"]),
                "rel_diff": float(res["rel_diff"]),
                "F_X": float(m["F_X"]),
                "F_GeV": float(m["F_GeV"]),
                "F_nu_all": float(m["F_nu_all"]),
                "L_nu_over_L_GeV": float(m["L_nu_over_L_GeV"]),
                "nu_eff_pg": float(m["nu_eff_pg"]),
                "f_had_GeV": float(m["f_had_GeV"]),
                "e_res_glob": float(m["e_res_glob"]),
            })
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(HERE, "verify_blr_profile_sensitivity.csv"), index=False)
    print(f"Saved verify_blr_profile_sensitivity.csv ({len(out)} rows)", flush=True)


def run_r1_highiter_audit(df_cat, df_sw, states_map):
    sv = ls.LepHadSolver(ls.SolverConfig(n_dec_e=12, n_dec_p=12, n_dec_ph=12, max_iter=250, tol=5e-5, damping=0.45))
    rows = []
    for name in ["3C 279", "Mkn 421", "PKS 2345-16", "PKS 0426-380"]:
        p = vs.make_params_from_csv(df_cat, name)
        res = sv.solve(p)
        m = res["metrics"]
        rows.append({
            "case": f"AM3_{name}",
            "n_iter": int(res["n_iter"]),
            "converged": bool(res["converged"]),
            "rel_diff": float(res["rel_diff"]),
            "F_X": float(m["F_X"]),
            "F_GeV": float(m["F_GeV"]),
            "F_nu_all": float(m["F_nu_all"]),
            "L_nu_over_L_GeV": float(m["L_nu_over_L_GeV"]),
            "e_res_glob": float(m["e_res_glob"]),
        })

    pt = vs.make_params_from_csv(df_cat, "PKS 2345-16", R_blob=1.0e14, gamma_p_max=1.0e6)
    res = sv.solve(pt)
    m = res["metrics"]
    rows.append({
        "case": "tau_PKS2345_R1e14",
        "n_iter": int(res["n_iter"]),
        "converged": bool(res["converged"]),
        "rel_diff": float(res["rel_diff"]),
        "F_X": float(m["F_X"]),
        "F_GeV": float(m["F_GeV"]),
        "F_nu_all": float(m["F_nu_all"]),
        "L_nu_over_L_GeV": float(m["L_nu_over_L_GeV"]),
        "e_res_glob": float(m["e_res_glob"]),
    })

    for sid, bg in [("FSRQ_F_3C279", 100.0), ("LBL_F_PKS0426", 100.0)]:
        rr = df_sw[(df_sw["state_id"] == sid) & (df_sw["regime"] == "B_proton_synch") & (df_sw["B_G"] == bg)].iloc[0]
        p = rms.clone_params(states_map[sid], B=bg, gamma_p_max=float(rr["gamma_p_max"]), L_e=float(rr["L_e"]), L_p=float(rr["L_p"]))
        res = sv.solve(p)
        m = res["metrics"]
        rows.append({
            "case": f"{sid}_B100G",
            "n_iter": int(res["n_iter"]),
            "converged": bool(res["converged"]),
            "rel_diff": float(res["rel_diff"]),
            "F_X": float(m["F_X"]),
            "F_GeV": float(m["F_GeV"]),
            "F_nu_all": float(m["F_nu_all"]),
            "L_nu_over_L_GeV": float(m["L_nu_over_L_GeV"]),
            "e_res_glob": float(m["e_res_glob"]),
        })

    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(HERE, "verify_r1_highiter.csv"), index=False)
    print(f"Saved verify_r1_highiter.csv ({len(out)} rows)", flush=True)


def main():
    df_cat = pd.read_csv(os.path.join(HERE, "data", "model_parameters.csv"))
    df_sw = pd.read_csv(os.path.join(HERE, "sweep_results.csv"))
    states_map = {s["state_id"]: s["base"] for s in rms.build_states(df_cat)}
    run_muon_cooling_audit(df_sw, states_map)
    run_blr_profile_sensitivity(states_map)
    run_r1_highiter_audit(df_cat, df_sw, states_map)


if __name__ == "__main__":
    main()
