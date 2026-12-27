"""Complete Stage 5 (convergence, including MW_disk_s150_1e21g with sane N),
Stage 6 (max_orbits=32000 for all 12 points with u > 0.01), and exact PBH self-perturber
shot-noise amplitude diagnostic (Y_fluct / S_0 and sqrt(D_ph * P_orb) / L_NS).

Updates work/PC-001699/kstar_results.json in place (with atomic temp-replace checkpointing).
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np

from physics_profiles import (
    G, C, M_SUN, PC, GYR, GEV_CM3_TO_KG_M3,
    make_star_models, interior_crossing_table,
    t_consumption_ns_max_sec, t_sink_subsonic_sec,
)
from kstar_resume import kstar_mc_ex, save_ckpt


def main() -> None:
    t0 = time.time()
    res_path = Path(__file__).resolve().parent / "kstar_results.json"
    all_res = json.loads(res_path.read_text())

    ns = make_star_models()["NS_uniform_HGS25"]
    tab = interior_crossing_table(ns, 120)
    y_u, cde_u, doi_u, dog_u = [np.ascontiguousarray(tab[k]) for k in ("y", "c_de_const_v", "domega_int", "domega_gr")]
    rho1 = GEV_CM3_TO_KG_M3
    t_age = 10.0 * GYR
    K_prod = 30.0

    # ---- Stage 5: Reproducible convergence table across all 3 anchor regimes ----
    print("=== Stage 5: Convergence Table ===", flush=True)
    conv: dict = {}
    anchors = [
        ("Dwarf_3.16e21g", 3e-5 * C, 3e-5 * C, 1.0 / PC ** 3, 3.16227766e21, 40000, 160000, 20000, 48),
        ("GC_47Tuc_3.16e22g", 10e3, 10e3, 1e4 / PC ** 3, 3.16227766e22, 60000, 320000, 20000, 48),
        ("MW_disk_s150_1e21g", 5e-4 * C, 5e-4 * C, 0.14 / PC ** 3, 1.0e21, 8000, 24000, 6000, 48),
    ]
    for label, s_dm, s_st, np_m3, mg, nmc_b, nmc_hi, nmc_ff, smax_b in anchors:
        m_kg = mg * 1e-3
        ts = t_sink_subsonic_sec(ns, m_kg, True)
        tc = t_consumption_ns_max_sec(m_kg)
        c_rows = []
        # K_mean sweep
        for Km in [1.0, 5.0, 15.0, 30.0, 60.0, 120.0]:
            nk = (5000 if Km >= 60.0 else nmc_b) if label == "MW_disk_s150_1e21g" else nmc_b
            r = kstar_mc_ex(m_kg, ns.mass, ns.radius, rho1, s_dm, s_st, np_m3, t_age, ts, tc, 16.0, 1.0,
                            y_u, cde_u, doi_u, dog_u, Km, nk, 91000, True, False, True, False, sub_max=smax_b)
            c_rows.append({"test": f"K_mean={Km:.0f}", "n_mc": nk, "Gamma_mrg": r[3], "sigma_mrg": r[4], "Gamma_unres": r[8]})
        # n_mc sweep
        for nmc in [nmc_b, nmc_hi]:
            r = kstar_mc_ex(m_kg, ns.mass, ns.radius, rho1, s_dm, s_st, np_m3, t_age, ts, tc, 16.0, 1.0,
                            y_u, cde_u, doi_u, dog_u, K_prod, nmc, 92000, True, False, True, False, sub_max=smax_b)
            c_rows.append({"test": f"n_mc={nmc}", "n_mc": nmc, "Gamma_mrg": r[3], "sigma_mrg": r[4], "Gamma_unres": r[8]})
        # gl_order, sub_fac, sub_max sweep (non-vacuous on MW_disk_s150_1e21g!)
        for glo, sf, smax in [(16, 0.25, 48), (16, 0.25, 96), (16, 0.125, 192), (32, 0.25, 48)]:
            ng = 5000 if (label == "MW_disk_s150_1e21g" and (smax >= 192 or glo == 32)) else nmc_b
            r = kstar_mc_ex(m_kg, ns.mass, ns.radius, rho1, s_dm, s_st, np_m3, t_age, ts, tc, 16.0, 1.0,
                            y_u, cde_u, doi_u, dog_u, K_prod, ng, 93000, True, False, True, False,
                            gl_order=glo, sub_fac=sf, sub_max=smax)
            c_rows.append({"test": f"gl={glo}_sub={sf}_cap={smax}", "n_mc": ng, "Gamma_mrg": r[3], "sigma_mrg": r[4], "Gamma_unres": r[8]})
        # softening, max_orbits, fast_forward sweep
        for sft, mo, ff in [(0.01, 4000, True), (0.05, 4000, True), (0.20, 4000, True), (0.05, 16000, True), (0.05, 4000, False)]:
            nf = nmc_ff if (not ff or mo >= 16000) else nmc_b
            r = kstar_mc_ex(m_kg, ns.mass, ns.radius, rho1, s_dm, s_st, np_m3, t_age, ts, tc, 16.0, 1.0,
                            y_u, cde_u, doi_u, dog_u, K_prod, nf, 94000, True, False, True, False,
                            soft_frac=sft, max_orbits=mo, sub_max=smax_b, use_fast_forward=ff)
            c_rows.append({"test": f"soft={sft}_maxo={mo}_ff={int(ff)}", "n_mc": nf, "Gamma_mrg": r[3], "sigma_mrg": r[4], "Gamma_unres": r[8]})
        conv[label] = c_rows
        all_res["convergence"] = conv
        save_ckpt(res_path, all_res)
        print(f"  {label} (t={time.time()-t0:.1f}s):", flush=True)
        for x in c_rows:
            print(f"    {x['test']:24s} (N={x['n_mc']:6d}): mrg={x['Gamma_mrg']:.3e}±{x['sigma_mrg']:.1e} unres={x['Gamma_unres']:.2e}", flush=True)

    # ---- Stage 6: Targeted max_orbits=32000 for ALL points with u > 0.01 ----
    print("\n=== Stage 6: Targeted max_orbits=32000 (u > 0.01) ===", flush=True)
    env_map = {
        "Dwarf_np1": (3e-5 * C, 3e-5 * C, 1.0 / PC ** 3),
        "MW_disk_star30": (5e-4 * C, 30e3, 0.14 / PC ** 3),
        "MW_disk_hgs_sig150": (5e-4 * C, 5e-4 * C, 0.14 / PC ** 3),
        "GC_M4_np1e3_s5": (5e3, 5e3, 1e3 / PC ** 3),
        "GC_47Tuc_np1e4_s10": (10e3, 10e3, 1e4 / PC ** 3),
        "GC_Ter5_np1e5_s15": (15e3, 15e3, 1e5 / PC ** 3),
        "GalCenter_np1e6_s150": (150e3, 150e3, 1e6 / PC ** 3),
    }
    hi_mo = {}
    for ename, e_data in all_res["envs"].items():
        s_dm, s_st, np_m3 = env_map[ename]
        for row in e_data["modes"]["M3_K30_moving_multi"]:
            u_frac = row["Gamma_unres"] / (row["Gamma_cap"] + 1e-99)
            if u_frac > 0.01:
                mg = row["m_g"]; m_kg = mg * 1e-3
                ts = t_sink_subsonic_sec(ns, m_kg, True)
                tc = t_consumption_ns_max_sec(m_kg)
                nmc_hi = 10000 if (ename == "MW_disk_hgs_sig150" and mg < 5e21) else 25000
                r = kstar_mc_ex(m_kg, ns.mass, ns.radius, rho1, s_dm, s_st, np_m3, t_age, ts, tc, 16.0, 1.0,
                                y_u, cde_u, doi_u, dog_u, K_prod, nmc_hi, 99001, True, False, True, False,
                                max_orbits=32000, sub_max=48)
                u_new = r[8] / (r[1] + 1e-99)
                key = f"{ename}_m{mg:.2e}"
                hi_mo[key] = {
                    "env": ename, "m_g": mg, "n_mc": nmc_hi,
                    "Gamma_mrg_4k": row["Gamma_mrg"], "sigma_4k": row["sigma_mrg"], "u_4k": u_frac,
                    "Gamma_mrg_32k": r[3], "sigma_mrg_32k": r[4], "Gamma_unres_32k": r[8], "u_32k": u_new,
                    "rel_shift": (r[3] - row["Gamma_mrg"]) / max(row["Gamma_mrg"], 1e-99),
                }
                print(f"  {key} (N={nmc_hi}): 4k={row['Gamma_mrg']:.3e} (u={u_frac:.3f}) -> 32k={r[3]:.3e}±{r[4]:.1e} (u={u_new:.4f}, shift={hi_mo[key]['rel_shift']:+.3f}) t={time.time()-t0:.1f}s", flush=True)
    all_res["max_orbits_32k_followup"] = hi_mo

    # ---- Stage 7: Exact PBH self-perturber shot-noise diagnostic (f_PBH=1) ----
    print("\n=== Stage 7: PBH Self-Perturber Shot-Noise Diagnostic (f_PBH=1) ===", flush=True)
    L_NS = math.sqrt(2.0 * G * ns.mass * ns.radius)
    # Exact Salpeter mean mass [0.5, 10] M_sun, gamma=2.3
    p1_imf = 1.0 - 2.3; p2_imf = 2.0 - 2.3
    mp_mean_kg = (((2.3 - 1.0) / (0.5 ** p1_imf - 10.0 ** p1_imf)) * (10.0 ** p2_imf - 0.5 ** p2_imf) / p2_imf) * M_SUN
    sp_diag = {}
    for label, sig, np_m3, rho_gev in [
        ("Dwarf_rho1", 3e-5 * C, 1.0 / PC ** 3, 1.0),
        ("Dwarf_rho100", 3e-5 * C, 1.0 / PC ** 3, 100.0),
        ("UFD_rho1000_np0.05", 4e3, 0.05 / PC ** 3, 1000.0),
        ("GC_M4_rho1000", 5e3, 1e3 / PC ** 3, 1000.0),
    ]:
        rho_si = rho_gev * GEV_CM3_TO_KG_M3
        rows = []
        for mg in [1e18, 1e19, 1e20, 1e21, 1e22, 1e23]:
            m_kg = mg * 1e-3
            dE1 = float(cde_u[0]) * 16.0 * G * m_kg / ns.radius
            a1 = G * ns.mass / (2.0 * dE1)
            P1 = 2.0 * math.pi * math.sqrt(a1 ** 3 / (G * ns.mass))
            Lam0_spec = 15.0 * math.pi * math.sqrt(G / ns.mass) * (a1 ** 3.5)
            S0 = L_NS / Lam0_spec
            # RMS tidal field from PBHs outside a1: sigma_S = sqrt(4 pi / 3 * rho * m / a1^3)
            sig_S_pbh = math.sqrt((4.0 * math.pi / 3.0) * rho_si * m_kg / (a1 ** 3))
            # Crossing time averaging factor: sqrt(min(1, (a1/sigma_dm) / P1))
            t_cr_pbh = a1 / sig
            avg_fac = math.sqrt(min(1.0, t_cr_pbh / P1))
            # Diffusive kick over 1 orbit from PBHs outside 0.1*a1
            n_pbh = rho_si / m_kg
            diff_h = (8.0 * math.pi / 5.0) * math.sqrt(2.0 / math.pi) * G * G * n_pbh * m_kg * m_kg / sig
            b_min = max(10.0 * ns.radius, 0.1 * a1)
            b_ad = max(b_min, sig * P1 / (2.0 * math.pi))
            inv_b2 = max(0.0, 1.0 / (b_min * b_min) - 1.0 / (b_ad * b_ad))
            dh_1orb_pbh = math.sqrt(diff_h * (a1 ** 4) * 7.875 * inv_b2 * P1)
            rows.append({
                "m_g": mg, "a1_pc": a1 / PC, "P1_yr": P1 / (365.25 * 86400),
                "t_cr_pbh_over_P1": t_cr_pbh / P1,
                "sig_S_pbh_over_S0": sig_S_pbh / S0,
                "avg_sig_S_pbh_over_S0": sig_S_pbh * avg_fac / S0,
                "dh_1orb_pbh_over_LNS": dh_1orb_pbh / L_NS,
                "sig_S_pbh_over_gamC_star": sig_S_pbh / ((4.0 * math.pi / 9.0) * np_m3 * mp_mean_kg),
            })
        sp_diag[label] = rows
        print(f"  {label}: " + ", ".join(f"m={r['m_g']:.0e}:(dL_rms/LNS={r['avg_sig_S_pbh_over_S0']:.2e},diff/LNS={r['dh_1orb_pbh_over_LNS']:.2e},tcr/P={r['t_cr_pbh_over_P1']:.2f})" for r in rows[3:]), flush=True)
    all_res["pbh_self_diagnostic"] = sp_diag
    all_res["elapsed_finish_s"] = time.time() - t0
    save_ckpt(res_path, all_res)
    print(f"\nDONE in {all_res['elapsed_finish_s']:.1f} s", flush=True)


if __name__ == "__main__":
    main()
