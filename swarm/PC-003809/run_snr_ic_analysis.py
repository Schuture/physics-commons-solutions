"""
PC-003809: Full numerical convergence & limiting-case test suite for snr_ic_model.py
(Verner+1996 photoabsorption, SIMPL Comptonization, Sedov-Taylor thermal SNR, and
Blumenthal & Gould 1970 IC-CMB CR-electron cooling).
Writes results/snr_ic_convergence.json alongside this script.
"""

from __future__ import annotations

import json
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import snr_ic_model as sim


def main() -> None:
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    E_edges = np.geomspace(0.05, 100.0, 61)
    E_cen = np.sqrt(E_edges[:-1] * E_edges[1:])
    dE = np.diff(E_edges)

    out = {"sedov": {}, "snr_convergence": [], "ic_convergence": [], "ic_limits": [], "simpl_check": {}}

    # 1. Sedov profile resolution convergence
    for nr in [40, 80, 160, 320]:
        _, _, _, _, xi0, im = sim.get_sedov_profile(nr)
        out["sedov"][str(nr)] = {"xi_0": float(xi0), "mass_int": float(im),
                                 "xi_0_rel_err": float(abs(xi0 - 1.15167) / 1.15167)}

    # 2. SNR thermal ODE convergence (n_t, n_r_sedov) at representative Pop III CCSN & PISN
    for label, E_sn, M_ej, n_h, z in [
        ("CCSN_1e51_n1_z20", 1e51, 10.0, 1.0, 20.0),
        ("CCSN_1e51_n0.01_z20", 1e51, 10.0, 0.01, 20.0),
        ("PISN_3e52_n1_z20", 3e52, 100.0, 1.0, 20.0),
        ("CCSN_1e51_n10_z10", 1e51, 10.0, 10.0, 10.0),
    ]:
        rows = []
        for nt, nr in [(160, 30), (320, 60), (640, 120), (1280, 160)]:
            r = sim.compute_snr_thermal_yield(E_sn, M_ej, n_h, z, E_cen, E_edges, n_t=nt, n_r_sedov=nr)
            rows.append({
                "n_t": nt, "n_r": nr,
                "E_05_2": r["E_05_2"], "E_01_2": r["E_01_2"],
                "E_rad_tot": r["E_rad_tot"], "E_cool_ic": r["E_cool_ic"],
                "t_cool_yr": r["t_cool_yr"],
            })
        ref = rows[-1]["E_05_2"]
        for row in rows:
            row["rel_err_vs_finest"] = abs(row["E_05_2"] - ref) / max(ref, 1e-99)
        out["snr_convergence"].append({"case": label, "rows": rows})

    # 3. IC-CMB grid convergence (n_gamma, n_eps_cmb)
    for label, z, B_G, p in [
        ("z20_B1e-6_p2.2", 20.0, 1e-6, 2.2),
        ("z10_B1e-5_p2.0", 10.0, 1e-5, 2.0),
        ("z30_B1e-7_p2.5", 30.0, 1e-7, 2.5),
    ]:
        rows = []
        for ng, neps in [(160, 20), (320, 40), (640, 80), (960, 120)]:
            r = sim.compute_ic_cmb_yield(1e51, z, B_G, 1e-3, E_cen, E_edges, eps_e=2e-3, p_inj=p,
                                         n_gamma=ng, n_eps_cmb=neps)
            rows.append({
                "n_gamma": ng, "n_eps": neps,
                "E_05_2": r["E_05_2"], "E_01_2": r["E_01_2"],
                "E_ic_tot": r["E_ic_tot"], "cool_frac": r["cooling_complete_frac"],
            })
        ref = rows[-1]["E_05_2"]
        for row in rows:
            row["rel_err_vs_finest"] = abs(row["E_05_2"] - ref) / max(ref, 1e-99)
        out["ic_convergence"].append({"case": label, "rows": rows})

    # 4. Analytic Thomson-limit checks (varying p and B/CMB ratio)
    for p in [2.0, 2.2, 2.5]:
        for B_G in [1e-6, 1e-4, 5e-4]:
            r = sim.compute_ic_cmb_yield(1e51, 20.0, B_G, 1e-4, E_cen, E_edges, eps_e=1e-3, p_inj=p,
                                         n_gamma=480, n_eps_cmb=60)
            m = (E_cen >= 0.5) & (E_cen <= 5.0)
            slope_E = float(np.polyfit(np.log(E_cen[m]), np.log(r["dErad_dE"][m]), 1)[0])
            gamma_eff = 1.0 - slope_E
            gamma_exact = 0.5 * (p + 2.0)
            out["ic_limits"].append({
                "p": p, "B_G": B_G,
                "E_ic_over_E_sync": r["E_ic_tot"] / max(r["E_sync_tot"], 1e-99),
                "U_cmb_over_U_B": r["thomson_ratio"],
                "ratio_rel_err": abs(r["E_ic_tot"] / max(r["E_sync_tot"], 1e-99) - r["thomson_ratio"]) / r["thomson_ratio"],
                "gamma_eff": gamma_eff, "gamma_exact": gamma_exact,
                "gamma_abs_err": abs(gamma_eff - gamma_exact),
                "cool_frac": r["cooling_complete_frac"],
            })

    # 5. SIMPL photon number conservation (broad energy grid)
    E_wide = np.geomspace(0.05, 500.0, 121)
    Ec_w = np.sqrt(E_wide[:-1] * E_wide[1:])
    dE_w = np.diff(E_wide)
    spec = np.exp(-Ec_w / 0.4)
    n_in = float(np.sum(spec * dE_w / Ec_w))
    for fsc, gc in [(0.15, 1.8), (0.30, 1.7), (0.30, 2.2), (0.50, 2.5)]:
        sc = sim.apply_simpl_comptonization(E_wide, spec, f_sc=fsc, gamma_c=gc)
        n_out = float(np.sum(sc * dE_w / Ec_w))
        out["simpl_check"][f"f{fsc}_g{gc}"] = {"n_out_over_n_in": n_out / n_in}

    # 6. Verner+1996 primordial vs 0.03 Zsun vs 1 Zsun cross-section check
    vt = sim.load_verner96_table()
    E_chk = np.array([0.1, 0.25, 0.5, 1.0, 2.0, 5.0])
    out["verner96_sigma_cm2"] = {
        "E_keV": E_chk.tolist(),
        "Z0": sim.ism_sigma_per_H(E_chk, 0.0, 0.0, vt).tolist(),
        "Z0_ionized": sim.ism_sigma_per_H(E_chk, 0.0, 1.0, vt).tolist(),
        "Z003": sim.ism_sigma_per_H(E_chk, 0.03, 0.0, vt).tolist(),
        "Z1": sim.ism_sigma_per_H(E_chk, 1.0, 0.0, vt).tolist(),
    }

    p_out = os.path.join(HERE, "results", "snr_ic_convergence.json")
    with open(p_out, "w") as f:
        json.dump(out, f, indent=2)
    print(f"[OK] Saved {p_out}")
    for c in out["snr_convergence"]:
        errs = [f"{r['n_t']}:{r['rel_err_vs_finest']:.2e}" for r in c["rows"]]
        print(f"  SNR {c['case']}: " + ", ".join(errs))
    for c in out["ic_convergence"]:
        errs = [f"{r['n_gamma']}:{r['rel_err_vs_finest']:.2e}" for r in c["rows"]]
        print(f"  IC  {c['case']}: " + ", ".join(errs))
    print("  IC limits max ratio_rel_err:", max(x["ratio_rel_err"] for x in out["ic_limits"]),
          "max gamma_abs_err:", max(x["gamma_abs_err"] for x in out["ic_limits"]))


if __name__ == "__main__":
    main()
