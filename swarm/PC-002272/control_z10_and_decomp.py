#!/usr/bin/env python3
"""
Apples-to-apples mechanism decomposition (z_cut=7 and z_cut=10, step-by-step
from legacy B_raw -> +baryon budget -> +hardening [B_matched] -> +cohort halo
freezing -> +Poisson feedback), exact PR fractional growth, exact F_bar vs old
floor, q3_max (sigma=0.6 & 1.5), r_pair_cap & bilinear-VT precision audits,
isolated parameter convergence, Peters+64 hardening ODE check, R_L3 depletion
audit, and GWTC-4.0 binned catalog summary for PC-002272.
"""
import json, math, time, sys
from pathlib import Path
import numpy as np
from scipy.stats import chi2

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
import pbh_coupled_solver as S

OUT = BASE / "results"


def main():
    t0 = time.time()
    ad_cache = S.build_ad_variance_interp()
    sel = S.build_lvk_selection(S.PSD_DIR)
    cal = json.loads((OUT / "selection_calibration.json").read_text())["c_cal"]
    vt_pack = S.build_vt_interp(sel, cal_factor=cal, snr_thr=8.0)

    # 1. Exact PR fractional growth (dm/m) and bound shift (df/f)
    print("=== [1] Exact PR fractional growth & bound shifts (Mc=20, sig=0.6, f_i=1e-4) ===")
    ev_a = S.evolve_population(20.0, 0.6, 1e-4, model_mode="A", accretion="none", ad_cache=ad_cache, n_z=120)
    rt_a = S.expected_detections(ev_a, vt_pack, xi0=0.0, torque_on=False)
    pr_exact = []
    for cs_v, cs_r in [(5.0, None), (10.0, None), (23.0, None), (40.0, None), (None, 25.0)]:
        ev = S.evolve_population(
            20.0, 0.6, 1e-4, model_mode="C", accretion="PR", cs_in_kms=cs_v, cs_ratio=cs_r,
            edd_cap=1.0, torque_mode="jeans", ad_cache=ad_cache, n_z=120,
        )
        rt = S.expected_detections(ev, vt_pack, xi0=0.0, torque_on=True)
        lbl = f"cs={cs_v}kms" if cs_v is not None else f"ratio={cs_r}"
        dm_f = ev["growth_ratio_z0"] - 1.0
        dN_f = (rt["N_exp_tot"] - rt_a["N_exp_tot"]) / rt_a["N_exp_tot"]
        pr_exact.append({
            "label": lbl, "frac_mass_growth": dm_f, "frac_N_exp_shift": dN_f,
            "approx_fmax_shift": -37.0 / 53.0 * dN_f,
        })
        print(f"  PR {lbl:12s}: dM/M = {dm_f:.3e}, dN_exp/N_exp = {dN_f:.3e}")

    # 2. Isolated convergence audit (vary n_z, n_m, n_sig_m, n_Mh, n_v ONE AT A TIME!)
    print("\n=== [2] Isolated Convergence Audit (C_coupled BHL_edd1 & BHL_edd01, Mc=20, sig=0.6, f_i=1e-4) ===")
    iso_conv = {"BHL_edd1": [], "BHL_edd01": []}
    for acc_lbl, edd_v, nz_base in [("BHL_edd1", 1.0, 220), ("BHL_edd01", 0.1, 160)]:
        print(f"  -- {acc_lbl} --")
        base_kw = dict(model_mode="C", accretion="BHL", edd_cap=edd_v, ad_cache=ad_cache,
                       n_m=31, n_z=nz_base, n_v=24, n_Mh=80, n_sig_m=5.5)
        tests = [
            ("n_z=55", dict(n_z=55)),
            ("n_z=110", dict(n_z=110)),
            (f"n_z={nz_base}", dict(n_z=nz_base)),
            ("n_z=440", dict(n_z=440)),
            ("n_m=17", dict(n_m=17)),
            ("n_m=31", dict(n_m=31)),
            ("n_m=61", dict(n_m=61)),
            ("n_sig=4.5", dict(n_sig_m=4.5)),
            ("n_sig=5.5", dict(n_sig_m=5.5)),
            ("n_sig=6.5", dict(n_sig_m=6.5)),
            ("n_Mh=40", dict(n_Mh=40)),
            ("n_Mh=80", dict(n_Mh=80)),
            ("n_Mh=160", dict(n_Mh=160)),
            ("n_v=14", dict(n_v=14)),
            ("n_v=48", dict(n_v=48)),
        ]
        for label, ov in tests:
            kw = {**base_kw, **ov}
            ev = S.evolve_population(20.0, 0.6, 1e-4, **kw)
            rt = S.expected_detections(ev, vt_pack, xi0=0.0, torque_on=True)
            rec = {
                "vary": label, "growth_z0": ev["growth_ratio_z0"], "F_halo_z0": float(ev["F_halo"][-1]),
                "R_tot_z0": float(rt["R_tot"][0]), "N_exp_tot": rt["N_exp_tot"],
                "N_e2": rt["N_exp_e2"], "N_e3": rt["N_exp_e3"],
                "N_l2": rt["N_exp_l2"], "N_l3": rt["N_exp_l3"],
            }
            iso_conv[acc_lbl].append(rec)
            print(f"    {label:10s}: growth={ev['growth_ratio_z0']:9.4f}, F_h={ev['F_halo'][-1]:.4f}, N_exp={rt['N_exp_tot']:.6f} (e2={rt['N_exp_e2']:.5f}, e3={rt['N_exp_e3']:.5f})")

    # 3. Step-by-step mechanism decomposition (z_cut=10 AND z_cut=7) for BHL_edd1 & BHL_edd01!
    print("\n=== [3] Step-by-Step Mechanism Decomposition (Exact F_bar, n_z=160) ===")
    decomp = {"BHL_edd1": [], "BHL_edd01": []}
    bench_pts = [(1.0, 0.0), (1.0, 0.6), (3.0, 0.0), (10.0, 0.6), (30.0, 0.0), (30.0, 0.6), (30.0, 1.0), (100.0, 0.0)]
    for acc_lbl, edd_v in [("BHL_edd1", 1.0), ("BHL_edd01", 0.1)]:
        print(f"  -- {acc_lbl} --")
        for mc, sg in bench_pts:
            fA, _ = S.solve_fmax_bound(mc, sg, vt_pack, ad_cache, model_mode="A", accretion="none",
                                       torque_on=False, n_m=31, n_z=55, n_v=24, n_Mh=60)
            # Step 0: legacy unbudgeted, unhardened B_raw(z10)
            fBraw10, dBraw10 = S.solve_fmax_bound(
                mc, sg, vt_pack, ad_cache, model_mode="B_raw", accretion="BHL", edd_cap=edd_v,
                z_cut_sep=10.0, enforce_baryon_budget=False, torque_on=False, include_poisson=False,
                n_m=31, n_z=160, n_v=24, n_Mh=60,
            )
            # Step 1: + cosmic baryon budget only (B_budg_noHard z10)
            fBbudg10, _ = S.solve_fmax_bound(
                mc, sg, vt_pack, ad_cache, model_mode="B", accretion="BHL", edd_cap=edd_v,
                z_cut_sep=10.0, enforce_baryon_budget=True, torque_on=False, include_poisson=False,
                n_m=31, n_z=160, n_v=24, n_Mh=60,
            )
            # Step 2a: + Jeans hardening (like-for-like B_matched z10)
            fBm10, dBm10 = S.solve_fmax_bound(
                mc, sg, vt_pack, ad_cache, model_mode="B", accretion="BHL", edd_cap=edd_v,
                z_cut_sep=10.0, enforce_baryon_budget=True, torque_on=True, torque_mode="jeans",
                include_poisson=False, n_m=31, n_z=160, n_v=24, n_Mh=60,
            )
            # Step 2b: same at z_cut=7 (like-for-like B_matched z7)
            fBm7, dBm7 = S.solve_fmax_bound(
                mc, sg, vt_pack, ad_cache, model_mode="B", accretion="BHL", edd_cap=edd_v,
                z_cut_sep=7.0, enforce_baryon_budget=True, torque_on=True, torque_mode="jeans",
                include_poisson=False, n_m=31, n_z=160, n_v=24, n_Mh=60,
            )
            # Step 3: + continuous Sheth-Tormen halo cohort freezing (no Poisson) at z=7 & z=10
            fC7_noPois, _ = S.solve_fmax_bound(
                mc, sg, vt_pack, ad_cache, model_mode="C", accretion="BHL", edd_cap=edd_v,
                z_reion=7.0, torque_on=True, torque_mode="jeans", include_poisson=False,
                n_m=31, n_z=160, n_v=24, n_Mh=80,
            )
            fC10_noPois, _ = S.solve_fmax_bound(
                mc, sg, vt_pack, ad_cache, model_mode="C", accretion="BHL", edd_cap=edd_v,
                z_reion=10.0, torque_on=True, torque_mode="jeans", include_poisson=False,
                n_m=31, n_z=160, n_v=24, n_Mh=80,
            )
            # Step 4: + compound-Poisson halo feedback (init vs evol) at z=7 & z=10
            fC10_j, _ = S.solve_fmax_bound(
                mc, sg, vt_pack, ad_cache, model_mode="C", accretion="BHL", edd_cap=edd_v,
                z_reion=10.0, torque_on=True, torque_mode="jeans", include_poisson=True, poisson_mode="evol",
                n_m=31, n_z=160, n_v=24, n_Mh=80,
            )
            fC7_j_pinit, _ = S.solve_fmax_bound(
                mc, sg, vt_pack, ad_cache, model_mode="C", accretion="BHL", edd_cap=edd_v,
                z_reion=7.0, torque_on=True, torque_mode="jeans", include_poisson=True, poisson_mode="init",
                n_m=31, n_z=160, n_v=24, n_Mh=80,
            )
            fC7_j, dC7j = S.solve_fmax_bound(
                mc, sg, vt_pack, ad_cache, model_mode="C", accretion="BHL", edd_cap=edd_v,
                z_reion=7.0, torque_on=True, torque_mode="jeans", include_poisson=True, poisson_mode="evol",
                n_m=31, n_z=160, n_v=24, n_Mh=80,
            )
            fC7_noMH, dC7nh = S.solve_fmax_bound(
                mc, sg, vt_pack, ad_cache, model_mode="C", accretion="BHL", edd_cap=edd_v,
                z_reion=7.0, use_halo_boost=False, torque_on=True, torque_mode="jeans", include_poisson=True,
                n_m=31, n_z=160, n_v=24, n_Mh=60,
            )
            row = {
                "M_cN": mc, "sigma": sg,
                "fA_fixed": fA,
                "fB_raw_z10": fBraw10, "f_z0_Braw10": dBraw10["evo"]["f_z0"],
                "fB_budg_noHard_z10": fBbudg10,
                "fB_matched_z10": fBm10, "fB_matched_z7": fBm7,
                "fC10_noPoisson": fC10_noPois, "fC10_jeans": fC10_j,
                "fC7_noPoisson": fC7_noPois, "fC7_jeans_pinit": fC7_j_pinit,
                "fC7_jeans": fC7_j, "fC7_noMiniHalo": fC7_noMH,
                "ratio_C7j_over_Bm7": fC7_j / fBm7,
                "ratio_C10j_over_Bm10": fC10_j / fBm10,
                "ratio_C7j_over_Bm10": fC7_j / fBm10,
                "ratio_C7j_over_A": fC7_j / fA,
                "barC7_frac": dC7j["evo"]["baryon_frac_used"],
                "barBm7_frac": dBm7["evo"]["baryon_frac_used"],
                "grC7_noMiniHalo": dC7nh["evo"]["growth_ratio_z0"],
            }
            decomp[acc_lbl].append(row)
            print(
                f"    ({mc:5.1f},{sg:.1f}): A={fA:.2e} | Braw10={fBraw10:.2e}(fz={dBraw10['evo']['f_z0']:.2f}) "
                f"-> Bbudg={fBbudg10:.2e} -> Bm10={fBm10:.2e} Bm7={fBm7:.2e} "
                f"-> C7_noP={fC7_noPois:.2e} C7_pi={fC7_j_pinit:.2e} C7_j={fC7_j:.2e} | "
                f"C7/Bm7={fC7_j/fBm7:.3f} C10/Bm10={fC10_j/fBm10:.3f} barC={dC7j['evo']['baryon_frac_used']*100:5.2f}%"
            )

    # 4. Exact F_bar vs legacy floor, q3_max (sigma=0.6 & 1.5), r_pair_cap, and bilinear-VT precision audit
    print("\n=== [4] Exact F_bar vs Legacy Floor, q3_max, r_pair_cap & Bilinear-VT Audit ===")
    from scipy.interpolate import RegularGridInterpolator
    lm_tab, z_vt_tab, _, vt_z_tab, _, (lm0_t, inv_dlm_t, n_tab_t) = vt_pack
    ev_bhl1 = S.evolve_population(20.0, 0.6, 1e-4, model_mode="C", accretion="BHL", edd_cap=1.0,
                                  ad_cache=ad_cache, n_m=31, n_z=220, n_v=24, n_Mh=80, n_sig_m=5.5)
    lm_test = np.log10(ev_bhl1["m_i"])
    lm_test_clip = np.clip(lm_test, lm_tab[0], lm_tab[-1])
    vt_max_rel_err = 0.0
    for iz_t in range(len(z_vt_tab)):
        rgi = RegularGridInterpolator((lm_tab, lm_tab), vt_z_tab[iz_t], bounds_error=False, fill_value=None)
        pts = np.stack(np.meshgrid(lm_test_clip, lm_test_clip, indexing="ij"), axis=-1)
        ref_v = rgi(pts)
        got_v = S._bilinear_vt_sym(vt_z_tab[iz_t], lm_test, lm0_t, inv_dlm_t, n_tab_t)
        vmax = float(np.max(ref_v))
        if vmax > 0.0:
            vt_max_rel_err = max(vt_max_rel_err, float(np.max(np.abs(got_v - ref_v)) / vmax))

    rt_exact = S.expected_detections(ev_bhl1, vt_pack, xi0=0.0, torque_on=True, use_Fbar=True, m_rat3_floor=0.0, q3_max=None, r_pair_cap=100.0)
    rt_q100 = S.expected_detections(ev_bhl1, vt_pack, xi0=0.0, torque_on=True, use_Fbar=True, m_rat3_floor=0.0, q3_max=100.0, r_pair_cap=100.0)
    rt_legacy05 = S.expected_detections(ev_bhl1, vt_pack, xi0=0.0, torque_on=True, use_Fbar=False, m_rat3_floor=0.5, q3_max=100.0, r_pair_cap=100.0)

    ev_sig15 = S.evolve_population(20.0, 1.5, 1e-4, model_mode="A", accretion="none",
                                   ad_cache=ad_cache, n_m=31, n_z=55, n_v=24, n_Mh=80, n_sig_m=5.5)
    rt_s15_un = S.expected_detections(ev_sig15, vt_pack, xi0=0.0, torque_on=False, use_Fbar=True, m_rat3_floor=0.0, q3_max=None)
    rt_s15_q100 = S.expected_detections(ev_sig15, vt_pack, xi0=0.0, torque_on=False, use_Fbar=True, m_rat3_floor=0.0, q3_max=100.0)
    q100_s15_Re3_diff = abs(rt_s15_q100["R_e3"][0] - rt_s15_un["R_e3"][0]) / max(rt_s15_un["R_e3"][0], 1e-30)
    q100_s15_Ne3_diff = abs(rt_s15_q100["N_exp_e3"] - rt_s15_un["N_exp_e3"]) / max(rt_s15_un["N_exp_e3"], 1e-30)

    r_cap_sens = []
    for cap in [10.0, 100.0, math.inf]:
        rt = S.expected_detections(ev_bhl1, vt_pack, xi0=0.0, torque_on=True, use_Fbar=True, r_pair_cap=cap)
        r_cap_sens.append({"cap": "inf" if not math.isfinite(cap) else cap, "N_exp_tot": rt["N_exp_tot"], "N_e2": rt["N_exp_e2"], "N_e3": rt["N_exp_e3"]})
        print(f"  r_pair_cap={str(cap):5s}: N_tot={rt['N_exp_tot']:.6f} (e2={rt['N_exp_e2']:.5f}, e3={rt['N_exp_e3']:.5f})")
    fbar_audit = {
        "bilinear_vt_vs_RGI_max_rel_err": vt_max_rel_err,
        "exact_Fbar_no_qcut": {"N_exp_tot": rt_exact["N_exp_tot"], "N_e2": rt_exact["N_exp_e2"], "N_e3": rt_exact["N_exp_e3"]},
        "exact_Fbar_q100": {"N_exp_tot": rt_q100["N_exp_tot"], "N_e2": rt_q100["N_exp_e2"], "N_e3": rt_q100["N_exp_e3"]},
        "legacy_Fbar1_fl05": {"N_exp_tot": rt_legacy05["N_exp_tot"], "N_e2": rt_legacy05["N_exp_e2"], "N_e3": rt_legacy05["N_exp_e3"]},
        "e3_ratio_exact_over_legacy": rt_exact["N_exp_e3"] / max(rt_legacy05["N_exp_e3"], 1e-30),
        "sigma15_q100_Re3_rel_diff": q100_s15_Re3_diff,
        "sigma15_q100_Ne3_rel_diff": q100_s15_Ne3_diff,
        "r_pair_cap": r_cap_sens,
    }
    print(f"  Bilinear VT vs RegularGridInterpolator max rel err = {vt_max_rel_err:.2e}")
    print(f"  Exact F_bar N_e3={rt_exact['N_exp_e3']:.6f} vs legacy (F_bar=1, fl=0.5) N_e3={rt_legacy05['N_exp_e3']:.6f} (ratio={fbar_audit['e3_ratio_exact_over_legacy']:.4f})")
    print(f"  Exact F_bar q<=100 vs unclipped rel diff: (20,0.6) N_e3={abs(rt_q100['N_exp_e3'] - rt_exact['N_exp_e3'])/rt_exact['N_exp_e3']:.2e}; (20,1.5) R_e3(0)={q100_s15_Re3_diff*100:.4f}%, N_e3={q100_s15_Ne3_diff*100:.6f}%")

    # 5. Direct Peters (1964) + mass-growth numerical verification of e2 AND e3 hardening exponents
    print("\n=== [5] Direct Peters (1964) + Mass-Growth Hardening Exponent Check (e2 & e3) ===")
    hard_check = []
    for alpha, lbl in [(1.0, "jeans_lconst"), (3.0, "zeroAM_Lconst")]:
        exp_e2 = 3.0 * (4.0 * alpha + 3.0) / 37.0
        exp_e3 = (4.0 * alpha + 3.0) / 7.0
        ratios = []
        for r_f in [2.0, 5.0, 10.0]:
            t0_a, t1_a = 1e-6, 2e-6
            lnr = math.log(r_f)
            rate_m = lnr / (t1_a - t0_a)
            def survives_to_1(a_init):
                u0 = a_init**4 - 4.0 * t0_a
                if u0 <= 0.0:
                    return False
                k = (4.0 * alpha + 3.0) * rate_m
                I_acc = 4.0 * (math.exp(k * (t1_a - t0_a)) - 1.0) / k
                u1 = (u0 - I_acc) * (r_f ** (-4.0 * alpha))
                if u1 <= 0.0:
                    return False
                return (u1 - 4.0 * (r_f**3) * (1.0 - t1_a)) > 0.0
            lo, hi = 0.0, 100.0 * (r_f ** ((4.0 * alpha + 3.0) / 4.0))
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                if survives_to_1(mid):
                    hi = mid
                else:
                    lo = mid
            t_c_ratio = ((0.5 * (lo + hi)) / (4.0**0.25))**4
            p_e2 = t_c_ratio ** (3.0 / 37.0)
            p_e3 = t_c_ratio ** (1.0 / 7.0)
            ratios.append({
                "r_f": r_f,
                "e2_num": p_e2, "e2_th": r_f**exp_e2, "e2_rel_err": abs(p_e2 - r_f**exp_e2) / (r_f**exp_e2),
                "e3_num": p_e3, "e3_th": r_f**exp_e3, "e3_rel_err": abs(p_e3 - r_f**exp_e3) / (r_f**exp_e3),
            })
        hard_check.append({"mode": lbl, "alpha": alpha, "e2_exp": exp_e2, "e3_exp": exp_e3, "tests": ratios})
        print(f"  {lbl:14s}: max e2_err={max(x['e2_rel_err'] for x in ratios):.2e}, e3_err={max(x['e3_rel_err'] for x in ratios):.2e}")

    # 6. R_L3 PBH-depletion audit for BOTH BHL_edd01 (viable) and BHL_edd1 (extreme)
    print("\n=== [6] R_L3 Depletion Audit (BHL_edd01 vs BHL_edd1 at Mc=20, sig=0.6, f_i=1e-4) ===")
    l3_audit = {}
    rho_c0_msun_gpc3 = S.RHO_C0 * ((S.MPC_M * 1e3)**3) / S.M_SUN
    for acc_lbl, edd_v, nz_u in [("BHL_edd01", 0.1, 160), ("BHL_edd1", 1.0, 220)]:
        ev_aud = S.evolve_population(20.0, 0.6, 1e-4, model_mode="C", accretion="BHL", edd_cap=edd_v,
                                     ad_cache=ad_cache, n_m=31, n_z=nz_u, n_v=24, n_Mh=80, n_sig_m=5.5)
        rt_aud = S.expected_detections(ev_aud, vt_pack, xi0=0.0, torque_on=True)
        de_l3_0 = float(ev_aud["delta_eff_L3"][-1])
        l3_coh = []
        for zc, dF, mv in zip(ev_aud["cohorts_z"], ev_aud["cohorts_dF"], ev_aud["cohorts_m"]):
            if zc <= 1e-12 or dF <= 1e-10:
                continue
            mc_c = float(ev_aud["w_N"] @ mv)
            fc_c = min(ev_aud["f_i"] * mc_c / ev_aud["m_mean_i"], 1.0)
            M_mat = mv[:, None] + mv[None, :]
            eta_mat = (mv[:, None] * mv[None, :]) / (M_mat**2)
            pw_c = (ev_aud["w_N"][:, None] * ev_aud["w_N"][None, :]) * (mv[:, None] * mv[None, :]) / (mc_c**2)
            kap = (mc_c / (2.0 * eta_mat * M_mat)) * 5.0
            rl3_c = float(np.sum(1.3e-16 * math.exp(-6.0) * (fc_c**3) * de_l3_0 * (eta_mat**(-5.0 / 7.0)) * (M_mat**(19.0 / 7.0)) * S.F_late3(kap, 2.0) * pw_c * dF))
            l3_coh.append((rl3_c, zc, dF, mc_c, fc_c))
        l3_coh.sort(reverse=True)
        dom = l3_coh[0] if l3_coh else (0, 0, 0, 0, 0)
        n_pbh_dom_gpc3 = rho_c0_msun_gpc3 * ev_aud["f_i"] * dom[2] / ev_aud["m_mean_i"]
        depl_ratio = dom[0] * (S.T_UNIV_0 / S.YR_S) / max(n_pbh_dom_gpc3, 1e-30)
        l3_audit[acc_lbl] = {
            "R_l3_z0_collapsed_only": float(rt_aud["R_l3"][0]),
            "N_exp_l3": float(rt_aud["N_exp_l3"]),
            "dom_cohort_Rl3": dom[0], "dom_cohort_z": float(dom[1]), "dom_cohort_dF": float(dom[2]),
            "dom_cohort_m_mean": float(dom[3]), "dom_cohort_fc": float(dom[4]),
            "n_pbh_dom_gpc3": float(n_pbh_dom_gpc3), "Rl3_t0_over_n_pbh": float(depl_ratio),
        }
        print(f"  {acc_lbl:9s}: R_L3(0)={rt_aud['R_l3'][0]:.3e}, dom z={dom[1]:.2f}, <m>_c={dom[3]:.2e} Msun, f_c={dom[4]:.4f}, R_L3*t0/n_PBH={depl_ratio:.2e}")

    # 7. GWTC-4.0 binned catalog summary (86 events)
    print("\n=== [7] GWTC-4.0 Binned Summary & Ultra-Conservative Bounds ===")
    gwtc4 = json.loads((BASE / "data" / "gwtc4_86_summary.json").read_text())
    m1c = np.array([e["m1"] for e in gwtc4])
    m2c = np.array([e["m2"] for e in gwtc4])
    bins = [(0.1, 1.0, "sub-solar"), (1.0, 3.0, "NS-mass"), (3.0, 5.0, "lower-gap"),
            (5.0, 50.0, "stellar"), (50.0, 120.0, "PISN-gap"), (120.0, 300.0, "IMBH")]
    gwtc_bins = []
    for lo, hi, bname in bins:
        n_m1 = int(np.sum((m1c >= lo) & (m1c < hi)))
        n_m2 = int(np.sum((m2c >= lo) & (m2c < hi)))
        n_both = int(np.sum((m1c >= lo) & (m1c < hi) & (m2c >= lo) & (m2c < hi)))
        gwtc_bins.append({
            "bin": bname, "range_Msun": [lo, hi], "N_m1": n_m1, "N_m2": n_m2, "N_both": n_both,
            "N95_both": 0.5 * float(chi2.ppf(0.95, 2 * (n_both + 1))),
        })
        print(f"  {bname:10s} [{lo:5.1f},{hi:5.1f}): N_m1={n_m1:2d}, N_m2={n_m2:2d}, N_both={n_both:2d}, N95(both)={gwtc_bins[-1]['N95_both']:.2f}")

    (OUT / "control_z10_and_decomp.json").write_text(json.dumps({
        "pr_exact_growth": pr_exact,
        "isolated_convergence": iso_conv,
        "mechanism_decomposition": decomp,
        "fbar_and_cap_audit": fbar_audit,
        "hardening_ode_check": hard_check,
        "l3_depletion_audit": l3_audit,
        "gwtc4_bins": gwtc_bins,
    }, indent=2))
    print(f"\nDONE in {time.time() - t0:.1f} s!")


if __name__ == "__main__":
    main()
