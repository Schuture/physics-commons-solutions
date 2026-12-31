#!/usr/bin/env python3
"""
Benchmarks, sum rules, convergence studies, and comparisons against published
2022-2026 results for PC-004776:
  1. Skyrme EOS saturation, Fermi velocity v_Fn/c, and Landau parameters
     vs Duan & Urban (2024, arXiv:2401.15916) Table III & (2025, arXiv:2501.03411).
  2. Exact identities: analytic Lindhard, detailed balance (NC/CC),
     SNM isospin invariance (with SO + spin-gradient + tensor),
     compressibility sum rule m_{-1}, energy-weighted f-sum rule m_1
     (HF m* and RPA Galilean bare-m restoration + Thouless isovector kappa),
     dilute free-nucleon NC/CC limits, and WM vs Horowitz (2002).
  3. Numerical convergence tables (n_gl, n_w, n_mu) including one size beyond relied on.
  4. Pure neutron matter static structure factors S_V(0), S_A(0) vs
     Guo, Martinez-Pinedo & Wu (2024, arXiv:2401.10737) BHF+virial fits.
  5. Pure neutron matter EOS (mu, P) vs Ma et al. (2024, PRL 132, 232502 / arXiv:2306.04500)
     Table I (T=20 MeV) and SM Table I (T=10 MeV) ab initio NLEFT N3LO chiral EFT.
  6. Charged-current opacities vs Duan & Urban (2026, arXiv:2605.04814 & 2611.29499)
     conditions (a) and (b) across Sky3s, Sky4s, Sky3, SLy4, SLy5, BSk20, BSk21.

Saves compact JSON output to submission/PC-004776/data/benchmarks.json.
"""

from __future__ import annotations
import json
import math
import os
import pathlib
import time
import numpy as np

import skyrme_eos as eos
import skyrme_rpa as rpa
import fast_rpa as frpa

OUT_DIR = pathlib.Path(__file__).resolve().parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# Published BHF + virial fit from Guo, Martinez-Pinedo & Wu (2024, arXiv:2401.10737)
# Valid for 5 <= T <= 30 MeV and 1e-4 <= n <= 0.063 fm^-3.
# ---------------------------------------------------------------------------
_BHF_COEFFS = {
    "z":  (0.8373, -2.959e-3, -0.2851,  9.174e-3,  5.156e-2, -1.001e-2, -5.276e-3,  1.480e-3),
    "SV": (1.056,  -2.660e-2, -1.011,   4.185e-2,  1.704e-1, -1.047e-2, -1.319e-2,  1.036e-3),
    "SA": (-1.135, -1.604e-3,  0.7773, -2.669e-3, -9.112e-2,  2.724e-3,  6.354e-3, -4.824e-4),
}


def bhf_virial_fit(n: float, T: float) -> dict[str, float]:
    """Eqs. (16)-(17) & Table I of arXiv:2401.10737."""
    TF = ((3.0 * math.pi * math.pi * n) ** (2.0 / 3.0)) * eos.HBAR2_2M
    eta = TF / T
    out = {}
    for k, c in _BHF_COEFFS.items():
        val = (
            (c[0] + c[1] * T) * (eta ** 1.5)
            + (c[2] + c[3] * T) * (eta ** 2.0)
            + (c[4] + c[5] * T) * (eta ** 3.0)
            + (c[6] + c[7] * T) * (eta ** 4.0)
        )
        out[k] = val if k == "z" else 1.0 + val
    out["eta"] = eta
    return out


# Published NLEFT N3LO chiral EFT PNM EOS from Ma et al. (2024, arXiv:2306.04500)
# Table I (T = 20 MeV): (rho [fm^-3], mu [MeV], p [MeV fm^-3])
NLEFT_T20 = [
    (0.014274, -23.78,  0.2458),
    (0.02122,  -16.58,  0.3618),
    (0.02961,  -10.787, 0.4901),
    (0.03758,  -6.450,  0.6287),
    (0.04560,  -2.828,  0.7737),
]
# SM Table I (T = 10 MeV): (rho [fm^-3], mu_WFM_N3LO [MeV])
NLEFT_T10 = [
    (0.012, -4.717),
    (0.016, -2.609),
    (0.020, -0.934),
    (0.024,  0.456),
    (0.028,  1.744),
    (0.033,  2.990),
]


def run_exact_identities() -> dict:
    res = {}
    p_id = eos.get_skyrme("Ideal")
    st_id = eos.compute_eos(p_id, 0.08, 12.0, 0.25)
    q_t, w_t = 0.4, 15.0
    m_id = rpa.lindhard_moments(q_t, w_t, eos.M_N_AVG, eos.M_N_AVG, 0.0, 0.0, st_id.mu_n, st_id.mu_n, st_id.T, n_gl=64)
    i2m = eos.HBAR2_2M
    e_m = ((w_t - q_t * q_t * i2m) / (2.0 * q_t * i2m)) ** 2 * i2m
    e_p = ((w_t + q_t * q_t * i2m) / (2.0 * q_t * i2m)) ** 2 * i2m
    lp = lambda x: math.log1p(math.exp(x)) if x < 50 else x
    im_ex = -(eos.M_N_AVG ** 2 * st_id.T) / (2.0 * math.pi * (q_t * eos.HBARC) * eos.HBARC ** 3) * (
        lp((st_id.mu_n - e_m) / st_id.T) - lp((st_id.mu_n - e_p) / st_id.T)
    )
    res["lindhard_im_relerr"] = abs(m_id["1"].imag - im_ex) / abs(im_ex)

    # Detailed balance (NC and CC, with SO + tensor + grad_s)
    p = eos.get_skyrme("Sky3s")
    p.C_F0, p.C_F1, p.dC_grad_s0, p.dC_grad_s1 = 35.0, -25.0, -40.0, 55.0
    st = eos.compute_eos(p, 0.16, 10.0, 0.20)
    rp = rpa.nc_response(st, 0.5, 22.0, approx="RPA")
    rm = rpa.nc_response(st, 0.5, -22.0, approx="RPA")
    res["db_nc_S0"] = float(np.max(np.abs(rm["S_S0"] - math.exp(-22.0 / st.T) * rp["S_S0"])) / np.max(rp["S_S0"]))
    res["db_nc_M0"] = float(np.max(np.abs(rm["S_M0"] - math.exp(-22.0 / st.T) * rp["S_M0"])) / np.max(rp["S_M0"]))
    res["db_nc_M1"] = float(np.max(np.abs(rm["S_M1"] - math.exp(-22.0 / st.T) * rp["S_M1"])) / np.max(rp["S_M1"]))
    cpn = rpa.cc_response(st, 0.5, 18.0, direction="pn", approx="RPA")
    cnp = rpa.cc_response(st, 0.5, -18.0, direction="np", approx="RPA")
    res["db_cc_S0"] = float(abs(cnp["S_S0"] - math.exp(-(18.0 + st.mu_n - st.mu_p) / st.T) * cpn["S_S0"]) / cpn["S_S0"])
    res["db_cc_M0"] = float(abs(cnp["S_M0"] - math.exp(-(18.0 + st.mu_n - st.mu_p) / st.T) * cpn["S_M0"]) / cpn["S_M0"])
    res["db_cc_M1"] = float(abs(cnp["S_M1"] - math.exp(-(18.0 + st.mu_n - st.mu_p) / st.T) * cpn["S_M1"]) / cpn["S_M1"])

    # SNM isospin invariance (SLy5 with eta_J=1 + added tensor/grad_s)
    p5 = eos.get_skyrme("SLy5")
    p5.C_F0, p5.C_F1, p5.dC_grad_s0, p5.dC_grad_s1 = 25.0, -20.0, -30.0, 45.0
    st5 = eos.compute_eos(p5, 0.16, 10.0, 0.5)
    rn5 = rpa.nc_response(st5, 0.5, 12.0, approx="RPA")
    rc5 = rpa.cc_response(st5, 0.5, 12.0, direction="pn", approx="RPA")
    res["isospin_snm_S0"] = float(abs((rn5["S_S0"][0, 0] - rn5["S_S0"][0, 1]) - rc5["S_S0"]) / rc5["S_S0"])
    res["isospin_snm_M0"] = float(abs((rn5["S_M0"][0, 0] - rn5["S_M0"][0, 1]) - rc5["S_M0"]) / rc5["S_M0"])
    res["isospin_snm_M1"] = float(abs((rn5["S_M1"][0, 0] - rn5["S_M1"][0, 1]) - rc5["S_M1"]) / rc5["S_M1"])

    # Sum rules (m_{-1} compressibility & m_1 energy-weighted f-sum rule)
    sr = {}
    for nm in ("Sky3s", "Sky4s", "SLy4", "BSk20"):
        pp = eos.get_skyrme(nm)
        # m_{-1} at PNM 0.08, T=12
        rho0, T0 = 0.08, 12.0
        ss = eos.compute_eos(pp, rho0, T0, 0.0)
        h = 1e-5
        dmu = (eos.compute_eos(pp, rho0 + h, T0, 0.0).mu_n - eos.compute_eos(pp, rho0 - h, T0, 0.0).mu_n) / (2 * h)
        sv_th = T0 / (rho0 * dmu)
        rn0 = rpa.nc_response(ss, 1e-4, 0.0, approx="RPA", n_gl=64)
        sv_rpa = -T0 * float(rn0["Pi_S0"][0, 0].real) / rho0
        # m_1 at SNM 0.16, T=10, q=0.35
        q_f = 0.35
        snm = eos.compute_eos(pp, 0.16, 10.0, 0.5)
        sf_hf = rpa.static_structure_factors_nc(snm, q_f, approx="HF", n_w=96, n_gl=48)
        sf_rpa = rpa.static_structure_factors_nc(snm, q_f, approx="RPA", n_w=96, n_gl=48)
        m1_bare = (q_f * q_f * eos.HBARC ** 2 / (2.0 * eos.M_N_AVG)) * snm.rho
        m1_eff = (q_f * q_f * eos.HBARC ** 2 / (2.0 * snm.m_star_n)) * snm.rho
        kap_iv = (2.0 * eos.M_N_AVG / eos.HBARC ** 2) * (snm.C["C0_tau"] - snm.C["C1_tau"]) * snm.rho
        m1_iv_th = m1_bare * (1.0 + kap_iv)
        sr[nm] = {
            "SV_thermo": sv_th, "SV_rpa_q0": sv_rpa, "SV_relerr": abs(sv_th - sv_rpa) / sv_th,
            "m1_hf": sf_hf["m1_is"], "m1_eff_th": m1_eff, "m1_hf_relerr": abs(sf_hf["m1_is"] - m1_eff) / m1_eff,
            "m1_is": sf_rpa["m1_is"], "m1_bare_th": m1_bare, "m1_is_relerr": abs(sf_rpa["m1_is"] - m1_bare) / m1_bare,
            "m1_iv": sf_rpa["m1_iv"], "m1_iv_th": m1_iv_th, "m1_iv_relerr": abs(sf_rpa["m1_iv"] - m1_iv_th) / m1_iv_th,
            "kappa_iv": kap_iv,
        }
    res["sum_rules"] = sr

    # Thermodynamic consistency at (0.12, 12, 0.25)
    td = {}
    for nm in ("Sky3s", "Sky4s", "SLy4", "BSk20"):
        pp = eos.get_skyrme(nm)
        rho, T, Yp = 0.12, 12.0, 0.25
        st0 = eos.compute_eos(pp, rho, T, Yp)
        h = 1e-6
        stp = eos.compute_eos(pp, rho + h, T, Yp)
        stm = eos.compute_eos(pp, rho - h, T, Yp)
        P_fd = rho * rho * (stp.free_energy_per_A - stm.free_energy_per_A) / (2 * h)
        td[nm] = {
            "dP_rel": abs(st0.pressure - P_fd) / abs(st0.pressure),
            "vFn_over_c_032": eos.compute_eos(pp, 0.32, 10.0, 0.05).vFn_over_c,
            "vFn_over_c_048": eos.compute_eos(pp, 0.48, 10.0, 0.05).vFn_over_c,
        }
    res["thermo"] = td

    # Free-nucleon dilute limit (T=0.5 MeV, rho=1e-6, including m_n - m_p = DELTA_M_NP)
    st_d = eos.compute_eos(p_id, 1e-6, 0.5, 0.0)
    E0 = 5.0
    nc_d = rpa.nc_scattering_opacity(st_d, E0, approx="Ideal", include_wm=False, n_mu=16, n_w=48, n_gl=48)
    sig_nc = ((eos.G_F_MEVFM3 / eos.HBARC ** 3) ** 2) * E0 ** 2 / (4.0 * math.pi) * (eos.C_V["n"] ** 2 + 3 * eos.C_A["n"] ** 2) * eos.HBARC ** 2
    cc_d = rpa.cc_absorption_opacity(st_d, E0, -50.0, False, "Ideal", False, n_mu=16, n_w=48, n_gl=48)
    Ee0 = E0 + eos.DELTA_M_NP
    pe = math.sqrt(Ee0 ** 2 - eos.M_E ** 2)
    sig_cc = ((eos.G_CC_MEVFM3 / eos.HBARC ** 3) ** 2) * pe * Ee0 / math.pi * (eos.G_V ** 2 + 3 * eos.G_A ** 2) * eos.HBARC ** 2
    res["dilute_E5_T05"] = {
        "nc_ratio": nc_d["kappa_tot_fm"] / (sig_nc * st_d.rho_n),
        "cc_ratio": cc_d["kappa_abs_fm"] / (sig_cc * st_d.rho_n),
        "approx_recoil": -3.0 * E0 / eos.M_N_AVG + 3.0 * 0.5 / eos.M_N_AVG,
    }
    return res


def run_eos_table() -> dict:
    names = ["Sky3", "Sky4", "Sky3s", "Sky4s", "SLy4", "SLy5", "BSk19", "BSk20", "BSk21"]
    table = {}
    for nm in names:
        p = eos.get_skyrme(nm)
        sat = eos.saturation_properties(p)
        lp_s = eos.landau_parameters(p, 0.16, "SNM")
        lp_p = eos.landau_parameters(p, 0.16, "PNM")
        lp_p2 = eos.landau_parameters(p, 0.32, "PNM")
        # Find density where vFn/c = 1 in PNM (or None if > 1.0 fm^-3)
        vfn_crit = None
        for r in np.linspace(0.15, 0.90, 76):
            if eos.compute_eos(p, float(r), 0.1, 0.0).vFn_over_c >= 1.0:
                vfn_crit = float(r)
                break
        table[nm] = {
            **{k: round(float(v), 5) for k, v in sat.items()},
            "G0_snm_016": round(lp_s["G0"], 4),
            "G0p_snm_016": round(lp_s["G0p"], 4),
            "G0_pnm_016": round(lp_p["G0"], 4),
            "G0_pnm_032": round(lp_p2["G0"], 4),
            "rho_superluminal_pnm": vfn_crit,
        }
    return table


def run_convergence() -> dict:
    """Test quadrature convergence (n_gl, n_w, n_mu) at a demanding high-density PNS state,
    including one grid size BEYOND what we rely on (production: n_gl=40, n_w=40, n_mu=12)."""
    p = eos.get_skyrme("Sky3s")
    st = eos.compute_eos(p, 0.256, 27.6, 0.069)
    mu_e = eos.solve_mu_lepton(st.rho * 0.048, 27.6, eos.M_E)
    E_nu = 30.0
    configs = [
        (16, 16, 8),
        (24, 24, 10),
        (32, 32, 12),
        (40, 40, 12),  # production
        (64, 64, 16),  # beyond production
        (96, 96, 20),  # reference
    ]
    rows = []
    for n_gl, n_w, n_mu in configs:
        nc = frpa.nc_scattering_opacity_fast(st, E_nu, approx="RPA", include_wm=True, n_mu=n_mu, n_w=n_w, n_gl=n_gl)
        cc_nu = frpa.cc_absorption_opacity_fast(st, E_nu, mu_e, False, approx="RPA", include_wm=True, n_mu=n_mu, n_w=n_w, n_gl=n_gl)
        cc_an = frpa.cc_absorption_opacity_fast(st, E_nu, mu_e, True, approx="RPA", include_wm=True, n_mu=n_mu, n_w=n_w, n_gl=n_gl)
        rows.append({
            "n_gl": n_gl, "n_w": n_w, "n_mu": n_mu,
            "nc_tot_cm": nc["kappa_tot_cm"],
            "nc_tr_cm": nc["kappa_tr_cm"],
            "cc_nu_cm": cc_nu["kappa_star_cm"],
            "cc_nubar_cm": cc_an["kappa_star_cm"],
        })
    ref = rows[-1]
    for r in rows:
        r["rel_nc_tot"] = abs(r["nc_tot_cm"] - ref["nc_tot_cm"]) / ref["nc_tot_cm"]
        r["rel_nc_tr"] = abs(r["nc_tr_cm"] - ref["nc_tr_cm"]) / ref["nc_tr_cm"]
        r["rel_cc_nu"] = abs(r["cc_nu_cm"] - ref["cc_nu_cm"]) / ref["cc_nu_cm"]
        r["rel_cc_nubar"] = abs(r["cc_nubar_cm"] - ref["cc_nubar_cm"]) / ref["cc_nubar_cm"]
    return {"condition": "Sky3s rho=0.256 T=27.6 Yp=0.069 Ye=0.048 E=30 MeV", "rows": rows}


def run_bhf_comparison() -> dict:
    """Compare PNM static structure factors S_V(0), S_A(0) against BHF+virial fits (arXiv:2401.10737)."""
    points = [
        (0.002, 5.0), (0.005, 5.0), (0.01, 5.0), (0.02, 5.0), (0.04, 5.0), (0.06, 5.0),
        (0.005, 10.0), (0.01, 10.0), (0.02, 10.0), (0.04, 10.0), (0.06, 10.0),
        (0.01, 20.0), (0.02, 20.0), (0.04, 20.0), (0.06, 20.0),
        (0.02, 30.0), (0.04, 30.0), (0.06, 30.0),
    ]
    models = ["Sky3s", "Sky4s", "Sky3", "SLy4", "SLy5", "BSk20", "Ideal"]
    rows = []
    for n, T in points:
        bhf = bhf_virial_fit(n, T)
        row = {"n": n, "T": T, "eta": bhf["eta"], "BHF_SV": bhf["SV"], "BHF_SA": bhf["SA"], "BHF_z": bhf["z"]}
        for nm in models:
            p = eos.get_skyrme(nm)
            st = eos.compute_eos(p, n, T, 0.0)
            if nm == "Ideal":
                rn0 = rpa.nc_response(st, 1e-4, 0.0, approx="Ideal", n_gl=48)
            else:
                rn0 = rpa.nc_response(st, 1e-4, 0.0, approx="RPA", n_gl=48)
            sv = -T * float(rn0["Pi_S0"][0, 0].real) / n
            sa = -T * float(rn0["Pi_M0"][0, 0].real) / n
            row[nm] = {"SV": sv, "SA": sa}
        rows.append(row)
    # Also compute RMSE vs BHF+virial over all 18 points
    rmse = {}
    for nm in models:
        rmse[nm] = {
            "SV_rmse": math.sqrt(sum((r[nm]["SV"] - r["BHF_SV"]) ** 2 for r in rows) / len(rows)),
            "SA_rmse": math.sqrt(sum((r[nm]["SA"] - r["BHF_SA"]) ** 2 for r in rows) / len(rows)),
        }
    return {"points": rows, "rmse_vs_bhf_virial": rmse}


def run_nleft_comparison() -> dict:
    """Compare Skyrme PNM EOS (mu, P) vs ab initio NLEFT N3LO (Ma et al. 2024, arXiv:2306.04500)."""
    models = ["Sky3s", "Sky4s", "SLy4", "BSk20", "BSk21", "Ideal"]
    t20_rows = []
    for rho, mu_nl, p_nl in NLEFT_T20:
        row = {"rho": rho, "NLEFT_mu": mu_nl, "NLEFT_P": p_nl}
        for nm in models:
            st = eos.compute_eos(eos.get_skyrme(nm), rho, 20.0, 0.0)
            row[nm] = {"mu": st.mu_n, "P": st.pressure}
        t20_rows.append(row)
    t10_rows = []
    for rho, mu_nl in NLEFT_T10:
        row = {"rho": rho, "NLEFT_mu": mu_nl}
        for nm in models:
            st = eos.compute_eos(eos.get_skyrme(nm), rho, 10.0, 0.0)
            row[nm] = {"mu": st.mu_n, "P": st.pressure}
        t10_rows.append(row)
    rmse = {}
    for nm in models:
        rmse[nm] = {
            "T20_mu_rmse": math.sqrt(sum((r[nm]["mu"] - r["NLEFT_mu"]) ** 2 for r in t20_rows) / len(t20_rows)),
            "T20_P_rmse": math.sqrt(sum((r[nm]["P"] - r["NLEFT_P"]) ** 2 for r in t20_rows) / len(t20_rows)),
            "T10_mu_rmse": math.sqrt(sum((r[nm]["mu"] - r["NLEFT_mu"]) ** 2 for r in t10_rows) / len(t10_rows)),
        }
    return {"T20": t20_rows, "T10": t10_rows, "rmse": rmse}


def run_duan_urban_cc_benchmark() -> dict:
    """Compare CC opacities at conditions (a) and (b) of arXiv:2611.29499 Table I."""
    conds = {
        "a": {"rho": 0.08, "T": 27.6, "Yp": 0.069, "Ye": 0.054},
        "b": {"rho": 0.256, "T": 27.6, "Yp": 0.069, "Ye": 0.048},
    }
    energies = [10.0, 20.0, 40.0, 60.0]
    models = ["Sky3s", "Sky4s", "Sky3", "SLy4", "BSk20"]
    out = {}
    for lbl, c in conds.items():
        mu_e = eos.solve_mu_lepton(c["rho"] * c["Ye"], c["T"], eos.M_E)
        block = {"cond": c, "mu_e": mu_e, "models": {}}
        for nm in models:
            st = eos.compute_eos(eos.get_skyrme(nm), c["rho"], c["T"], c["Yp"])
            m_data = {"vFn_c": st.vFn_over_c, "U_n": st.U_n, "U_p": st.U_p,
                      "dU": st.U_n - st.U_p, "dU_tot": st.U_n - st.U_p + eos.DELTA_M_NP,
                      "m_star_n": st.m_star_n / eos.M_N_AVG, "m_star_p": st.m_star_p / eos.M_N_AVG,
                      "energies": {}}
            for E in energies:
                r_no = frpa.cc_absorption_opacity_fast(st, E, mu_e, False, "RPA", include_wm=False, n_mu=12, n_w=40, n_gl=40)
                r_wm = frpa.cc_absorption_opacity_fast(st, E, mu_e, False, "RPA", include_wm=True, wm_mode="exact", n_mu=12, n_w=40, n_gl=40)
                r_hw = frpa.cc_absorption_opacity_fast(st, E, mu_e, False, "RPA", include_wm=True, wm_mode="horowitz", n_mu=12, n_w=40, n_gl=40)
                r_ld = frpa.cc_absorption_opacity_fast(st, E, mu_e, False, "Landau", include_wm=True, n_mu=12, n_w=40, n_gl=40)
                r_hf = frpa.cc_absorption_opacity_fast(st, E, mu_e, False, "HF", include_wm=True, n_mu=12, n_w=40, n_gl=40)
                a_no = frpa.cc_absorption_opacity_fast(st, E, mu_e, True, "RPA", include_wm=False, n_mu=12, n_w=40, n_gl=40)
                a_wm = frpa.cc_absorption_opacity_fast(st, E, mu_e, True, "RPA", include_wm=True, wm_mode="exact", n_mu=12, n_w=40, n_gl=40)
                a_hw = frpa.cc_absorption_opacity_fast(st, E, mu_e, True, "RPA", include_wm=True, wm_mode="horowitz", n_mu=12, n_w=40, n_gl=40)
                m_data["energies"][str(int(E))] = {
                    "nue_rpa_nowm": r_no["kappa_star_cm"],
                    "nue_rpa_wm": r_wm["kappa_star_cm"],
                    "nue_rpa_horowitz": r_hw["kappa_star_cm"],
                    "nue_landau_wm": r_ld["kappa_star_cm"],
                    "nue_hf_wm": r_hf["kappa_star_cm"],
                    "nue_wm_ratio": r_wm["kappa_star_cm"] / max(r_no["kappa_star_cm"], 1e-30),
                    "nue_pure_wm_naive": 1.0 + (4.0 * eos.G_A * eos.G_M_TILDE / (eos.G_V ** 2 + 3.0 * eos.G_A ** 2)) * E / eos.M_N_AVG,
                    "nuebar_rpa_nowm": a_no["kappa_star_cm"],
                    "nuebar_rpa_wm": a_wm["kappa_star_cm"],
                    "nuebar_rpa_horowitz": a_hw["kappa_star_cm"],
                    "nuebar_wm_ratio": a_wm["kappa_star_cm"] / max(a_no["kappa_star_cm"], 1e-30),
                    "nuebar_pure_wm_naive": 1.0 - (4.0 * eos.G_A * eos.G_M_TILDE / (eos.G_V ** 2 + 3.0 * eos.G_A ** 2)) * E / eos.M_N_AVG,
                }
            block["models"][nm] = m_data
        out[lbl] = block
    return out


def main() -> None:
    t0 = time.time()
    print("Running EOS table...")
    eos_tab = run_eos_table()
    print("Running exact identities & sum rules...")
    ids = run_exact_identities()
    print("Running convergence table...")
    conv = run_convergence()
    print("Running BHF+virial comparison (arXiv:2401.10737)...")
    bhf = run_bhf_comparison()
    print("Running NLEFT comparison (arXiv:2306.04500)...")
    nleft = run_nleft_comparison()
    print("Running Duan-Urban CC & WM benchmark (arXiv:2605.04814, 2611.29499)...")
    du = run_duan_urban_cc_benchmark()

    data = {
        "eos_table": eos_tab,
        "exact_identities": ids,
        "convergence": conv,
        "bhf_virial_comparison": bhf,
        "nleft_comparison": nleft,
        "duan_urban_cc_benchmark": du,
        "runtime_sec": round(time.time() - t0, 2),
    }
    out_path = OUT_DIR / "benchmarks.json"
    out_path.write_text(json.dumps(data, indent=2))
    print(f"\nSaved {out_path} in {data['runtime_sec']} s")

    # Quick console summary
    print("\n--- Exact identity highlights ---")
    print(f"Lindhard Im Pi_0 relerr: {ids['lindhard_im_relerr']:.2e}")
    print(f"Detailed balance NC/CC: {ids['db_nc_S0']:.2e}, {ids['db_nc_M0']:.2e}, {ids['db_nc_M1']:.2e}, "
          f"{ids['db_cc_S0']:.2e}, {ids['db_cc_M0']:.2e}, {ids['db_cc_M1']:.2e}")
    print(f"SNM isospin (SLy5+tensor+gradS): {ids['isospin_snm_S0']:.2e}, {ids['isospin_snm_M0']:.2e}, {ids['isospin_snm_M1']:.2e}")
    for nm, s in ids["sum_rules"].items():
        print(f"Sum rules {nm:6s}: m-1 err={s['SV_relerr']:.2e}  HF m1 err={s['m1_hf_relerr']:.2e}  "
              f"RPA m1_is err={s['m1_is_relerr']:.2e}  RPA m1_iv err={s['m1_iv_relerr']:.2e} (kap={s['kappa_iv']:.3f})")
    print("\n--- Convergence (relerr vs 96/96/20) ---")
    for r in conv["rows"]:
        print(f"  ({r['n_gl']:2d},{r['n_w']:2d},{r['n_mu']:2d}): nc_tot={r['rel_nc_tot']:.2e}  "
              f"nc_tr={r['rel_nc_tr']:.2e}  cc_nu={r['rel_cc_nu']:.2e}  cc_nubar={r['rel_cc_nubar']:.2e}")
    print("\n--- RMSE vs BHF+virial (arXiv:2401.10737) ---")
    for nm, e in bhf["rmse_vs_bhf_virial"].items():
        print(f"  {nm:6s}: SV_rmse={e['SV_rmse']:.4f}  SA_rmse={e['SA_rmse']:.4f}")
    print("\n--- RMSE vs NLEFT N3LO (arXiv:2306.04500) ---")
    for nm, e in nleft["rmse"].items():
        print(f"  {nm:6s}: T20_mu={e['T20_mu_rmse']:.3f} MeV  T20_P={e['T20_P_rmse']:.4f}  T10_mu={e['T10_mu_rmse']:.3f} MeV")


if __name__ == "__main__":
    main()
