#!/usr/bin/env python3
"""
Apples-to-apples z_cut=10 control, one-by-one mechanism decomposition,
PR exact fractional growth, channel breakdown, and isolated parameter convergence
for PC-002272.
"""
import json, math, time, sys
from pathlib import Path
import numpy as np

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
import pbh_coupled_solver as S

OUT = BASE / "results"

def main():
    t0 = time.time()
    ad_cache = S.build_ad_variance_interp()
    sel = S.build_lvk_selection(Path(".tmp/PC-002272/psd"))
    cal = json.loads((OUT / "selection_calibration.json").read_text())["c_cal"]
    vt_pack = S.build_vt_interp(sel, cal_factor=cal, snr_thr=8.0)

    # 1. Exact PR fractional growth (dm/m) and bound shift (df/f)
    print("=== [1] Exact PR fractional growth & bound shifts (Mc=20, sig=0.6, f_i=1e-4) ===")
    ev_a = S.evolve_population(20.0, 0.6, 1e-4, model_mode="A", accretion="none", ad_cache=ad_cache, n_z=120)
    rt_a = S.expected_detections(ev_a, vt_pack, xi0=0.0, torque_on=False)
    pr_exact = []
    for cs_v, cs_r in [(5.0, None), (10.0, None), (23.0, None), (40.0, None), (None, 25.0)]:
        ev = S.evolve_population(20.0, 0.6, 1e-4, model_mode="C", accretion="PR", cs_in_kms=cs_v, cs_ratio=cs_r,
                                 edd_cap=1.0, torque_mode="jeans", ad_cache=ad_cache, n_z=120)
        rt = S.expected_detections(ev, vt_pack, xi0=0.0, torque_on=True)
        lbl = f"cs={cs_v}kms" if cs_v is not None else f"ratio={cs_r}"
        dm_f = ev["growth_ratio_z0"] - 1.0
        dN_f = (rt["N_exp_tot"] - rt_a["N_exp_tot"]) / rt_a["N_exp_tot"]
        pr_exact.append({"label": lbl, "frac_mass_growth": dm_f, "frac_N_exp_shift": dN_f, "approx_fmax_shift": -37.0/53.0 * dN_f})
        print(f"  PR {lbl:12s}: dM/M = {dm_f:.3e}, dN_exp/N_exp = {dN_f:.3e}")

    # 2. Isolated convergence audit (vary n_z, n_m, n_sig_m, n_Mh, n_v ONE AT A TIME!)
    print("\n=== [2] Isolated Convergence Audit (C_coupled BHL_edd1, Mc=20, sig=0.6, f_i=1e-4) ===")
    iso_conv = []
    base_kw = dict(model_mode="C", accretion="BHL", edd_cap=1.0, ad_cache=ad_cache,
                   n_m=31, n_z=220, n_v=24, n_Mh=80, n_sig_m=5.5)
    tests = [
        ("n_z=55", dict(n_z=55)),
        ("n_z=110", dict(n_z=110)),
        ("n_z=220", dict(n_z=220)),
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
        ("n_Mh=320", dict(n_Mh=320)),
        ("n_v=14", dict(n_v=14)),
        ("n_v=48", dict(n_v=48)),
    ]
    for label, ov in tests:
        kw = {**base_kw, **ov}
        ev = S.evolve_population(20.0, 0.6, 1e-4, **kw)
        rt = S.expected_detections(ev, vt_pack, xi0=0.0, torque_on=True)
        rec = {"vary": label, "growth_z0": ev["growth_ratio_z0"], "F_halo_z0": float(ev["F_halo"][-1]),
               "R_tot_z0": float(rt["R_tot"][0]), "N_exp_tot": rt["N_exp_tot"],
               "N_e2": rt["N_exp_e2"], "N_e3": rt["N_exp_e3"], "N_l2": rt["N_exp_l2"], "N_l3": rt["N_exp_l3"]}
        iso_conv.append(rec)
        print(f"  {label:10s}: growth={ev['growth_ratio_z0']:10.5f}, F_h={ev['F_halo'][-1]:.4f}, N_exp={rt['N_exp_tot']:.6f} (e2={rt['N_exp_e2']:.5f}, e3={rt['N_exp_e3']:.5f}, l2={rt['N_exp_l2']:.2e}, l3={rt['N_exp_l3']:.2e})")

    # 3. Apples-to-apples z_cut=10 control: B(z_cut=10) vs C_z10 (reion forced to 10!) vs C_z7!
    print("\n=== [3] Apples-to-Apples z_cut=10 Control (BHL_edd1, n_z=160) ===")
    old_zreion = S.Z_REION
    decomp_rows = []
    for mc, sg in [(3.0, 0.0), (10.0, 0.0), (10.0, 0.6), (30.0, 0.0), (30.0, 0.6), (30.0, 1.0)]:
        S.Z_REION = 7.0
        fA, dA = S.solve_fmax_bound(mc, sg, vt_pack, ad_cache, model_mode="A", accretion="none",
                                    torque_on=False, n_m=31, n_z=160, n_v=24, n_Mh=60)
        fB, dB = S.solve_fmax_bound(mc, sg, vt_pack, ad_cache, model_mode="B", accretion="BHL", edd_cap=1.0,
                                    z_cut_sep=10.0, torque_on=False, include_poisson=False, n_m=31, n_z=160, n_v=24, n_Mh=60)
        # C_z10: exact same cutoff redshift z=10 as Model B! (test BOTH evol and init Poisson!)
        S.Z_REION = 10.0
        fC10_nt, dC10nt = S.solve_fmax_bound(mc, sg, vt_pack, ad_cache, model_mode="C", accretion="BHL", edd_cap=1.0,
                                             torque_on=False, include_poisson=True, poisson_mode="evol", n_m=31, n_z=160, n_v=24, n_Mh=80)
        fC10_np, dC10np = S.solve_fmax_bound(mc, sg, vt_pack, ad_cache, model_mode="C", accretion="BHL", edd_cap=1.0,
                                             torque_on=True, torque_mode="jeans", include_poisson=False, n_m=31, n_z=160, n_v=24, n_Mh=80)
        fC10_j, dC10j = S.solve_fmax_bound(mc, sg, vt_pack, ad_cache, model_mode="C", accretion="BHL", edd_cap=1.0,
                                           torque_on=True, torque_mode="jeans", include_poisson=True, poisson_mode="evol", n_m=31, n_z=160, n_v=24, n_Mh=80)
        fC10_jp, _ = S.solve_fmax_bound(mc, sg, vt_pack, ad_cache, model_mode="C", accretion="BHL", edd_cap=1.0,
                                        torque_on=True, torque_mode="jeans", include_poisson=True, poisson_mode="init", n_m=31, n_z=160, n_v=24, n_Mh=80)
        fC10_0, dC100 = S.solve_fmax_bound(mc, sg, vt_pack, ad_cache, model_mode="C", accretion="BHL", edd_cap=1.0,
                                           torque_on=True, torque_mode="zeroAM", include_poisson=True, poisson_mode="evol", n_m=31, n_z=160, n_v=24, n_Mh=80)
        # C_z7: full window down to z_reion = 7!
        S.Z_REION = 7.0
        fC7_j, dC7j = S.solve_fmax_bound(mc, sg, vt_pack, ad_cache, model_mode="C", accretion="BHL", edd_cap=1.0,
                                         torque_on=True, torque_mode="jeans", include_poisson=True, poisson_mode="evol", n_m=31, n_z=160, n_v=24, n_Mh=80)
        # Also C_z10 with NO halo boost (checking DM mini-halo sensitivity!)
        S.Z_REION = 10.0
        fC10_nh, dC10nh = S.solve_fmax_bound(mc, sg, vt_pack, ad_cache, model_mode="C", accretion="BHL", edd_cap=1.0,
                                             use_halo_boost=False, torque_on=True, torque_mode="jeans", include_poisson=True, n_m=31, n_z=160, n_v=24, n_Mh=60)
        row = {
            "M_cN": mc, "sigma": sg,
            "fA_fixed": fA, "fB_sep_z10": fB,
            "fC10_noTorque": fC10_nt, "fC10_noPoisson_jeans": fC10_np,
            "fC10_jeans": fC10_j, "fC10_jeans_pinit": fC10_jp, "fC10_zeroAM": fC10_0, "fC10_noMiniHalo": fC10_nh,
            "fC7_jeans": fC7_j,
            "ratio_C10j_over_B": fC10_j / fB, "ratio_C10j_over_A": fC10_j / fA,
            "ratio_C7j_over_C10j": fC7_j / fC10_j,
            "grB": dB["evo"]["growth_ratio_z0"],
            "grC10": dC10j["evo"]["growth_ratio_z0"],
            "grC7": dC7j["evo"]["growth_ratio_z0"],
            "grC10_noMiniHalo": dC10nh["evo"]["growth_ratio_z0"],
            "fC10_baryon_frac_used": float((dC10j["evo"]["f_z0"] - fC10_j) / S.F_BARYON_MAX),
            "fC7_baryon_frac_used": float((dC7j["evo"]["f_z0"] - fC7_j) / S.F_BARYON_MAX),
        }
        decomp_rows.append(row)
        print(f"  Mc={mc:4.0f} sig={sg:.1f}: A={fA:.2e} | B(z10)={fB:.2e} | C10_nt={fC10_nt:.2e} C10_np={fC10_np:.2e} C10_j={fC10_j:.2e} C10_0={fC10_0:.2e} | C10_noMH={fC10_nh:.2e} | C7_j={fC7_j:.2e} | C10j/B={fC10_j/fB:.3f} grB={row['grB']:.1f} grC10={row['grC10']:.1f} grC7={row['grC7']:.1f}")
    S.Z_REION = old_zreion

    # 4. Clamp sensitivity (m_rat3_floor and r_pair_cap) on BOTH N_exp and f_{i,max}!
    print("\n=== [4] Clamp Sensitivity (m_rat3_floor & r_pair_cap) ===")
    ev_bhl = S.evolve_population(20.0, 0.6, 1e-4, model_mode="C", accretion="BHL", edd_cap=1.0,
                                 ad_cache=ad_cache, n_m=31, n_z=220, n_v=24, n_Mh=80, n_sig_m=5.5)
    clamp_sens = {"m_rat3_floor": [], "r_pair_cap": [], "fmax_mrat3_bracket": []}
    for fl in [0.25, 0.5, 1.0]:
        rt = S.expected_detections(ev_bhl, vt_pack, xi0=0.0, torque_on=True, m_rat3_floor=fl, r_pair_cap=100.0)
        clamp_sens["m_rat3_floor"].append({"floor": fl, "N_exp_tot": rt["N_exp_tot"], "N_e2": rt["N_exp_e2"], "N_e3": rt["N_exp_e3"]})
        print(f"  m_rat3_floor={fl:4.2f}: N_tot={rt['N_exp_tot']:.6f} (e2={rt['N_exp_e2']:.5f}, e3={rt['N_exp_e3']:.5f})")
    for cap in [10.0, 100.0, math.inf]:
        rt = S.expected_detections(ev_bhl, vt_pack, xi0=0.0, torque_on=True, m_rat3_floor=0.5, r_pair_cap=cap)
        clamp_sens["r_pair_cap"].append({"cap": "inf" if not math.isfinite(cap) else cap, "N_exp_tot": rt["N_exp_tot"], "N_e2": rt["N_exp_e2"], "N_e3": rt["N_exp_e3"]})
        print(f"  r_pair_cap={str(cap):5s}: N_tot={rt['N_exp_tot']:.6f} (e2={rt['N_exp_e2']:.5f}, e3={rt['N_exp_e3']:.5f})")
    # Also compute exact f_{i,max} sensitivity bracket to m_rat3_floor={0.25, 0.5, 1.0} and e2-only at (10, 0.6), (30, 0.6), (30, 1.0)
    # Note: pass custom wrapper through solve_fmax_bound via small bisect helper
    def bisect_custom(mc, sg, m_fl, inc_e=True, inc_l=True):
        lo, hi = -6.0, 0.0
        for _ in range(18):
            mid = 0.5 * (lo + hi)
            ev = S.evolve_population(mc, sg, 10.0**mid, model_mode="C", accretion="BHL", edd_cap=1.0,
                                     ad_cache=ad_cache, n_m=31, n_z=160, n_v=24, n_Mh=80)
            rt = S.expected_detections(ev, vt_pack, xi0=0.0, include_early=inc_e, include_late=inc_l,
                                       torque_on=True, m_rat3_floor=m_fl)
            if rt["N_exp_tot"] > 3.0:
                hi = mid
            else:
                lo = mid
        return 10.0**(0.5 * (lo + hi))
    for mc, sg in [(10.0, 0.6), (30.0, 0.6), (30.0, 1.0)]:
        f025 = bisect_custom(mc, sg, 0.25)
        f050 = bisect_custom(mc, sg, 0.50)
        f100 = bisect_custom(mc, sg, 1.00)
        clamp_sens["fmax_mrat3_bracket"].append({"M_cN": mc, "sigma": sg, "fmax_fl025": f025, "fmax_fl050": f050, "fmax_fl100": f100})
        print(f"  fmax BHL1 (Mc={mc:2.0f}, sig={sg:.1f}): fl=0.25 -> {f025:.2e}, fl=0.50 -> {f050:.2e}, fl=1.00 -> {f100:.2e}")

    # 5. Direct Peters (1964) + mass-growth numerical verification of e2 AND e3 hardening exponents (fixed j = sqrt(1-e^2))
    print("\n=== [5] Direct Peters (1964) + Mass-Growth Hardening Exponent Check (e2 & e3) ===")
    hard_check = []
    for alpha, lbl in [(1.0, "jeans_lconst"), (3.0, "zeroAM_Lconst")]:
        exp_e2 = 3.0 * (4.0 * alpha + 3.0) / 37.0
        exp_e3 = (4.0 * alpha + 3.0) / 7.0  # 2605.15749 Eq. 12, gamma=1 (t^-6/7 -> P ~ T^(1/7))
        ratios = []
        for r_f in [2.0, 5.0, 10.0]:
            t0_a, t1_a = 1e-6, 2e-6
            lnr = math.log(r_f)
            rate_m = lnr / (t1_a - t0_a)
            def survives_to_1(a_init, use_acc):
                if use_acc:
                    u0 = a_init**4 - 4.0 * t0_a
                    if u0 <= 0.0:
                        return False
                    k = (4.0 * alpha + 3.0) * rate_m
                    I_acc = 4.0 * (math.exp(k * (t1_a - t0_a)) - 1.0) / k
                    u1 = (u0 - I_acc) * (r_f ** (-4.0 * alpha))
                    if u1 <= 0.0:
                        return False
                    return (u1 - 4.0 * (r_f**3) * (1.0 - t1_a)) > 0.0
                else:
                    return (a_init**4 - 4.0 * 1.0) > 0.0
            lo, hi = 0.0, 100.0 * (r_f ** ((4.0 * alpha + 3.0) / 4.0))
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                if survives_to_1(mid, True):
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
        print(f"  {lbl:14s} (e2={exp_e2:.5f}, e3={exp_e3:.5f}): max e2_err={max(x['e2_rel_err'] for x in ratios):.2e}, e3_err={max(x['e3_rel_err'] for x in ratios):.2e}")

    # 5b. R_L3 cohort-mass, PBH-depletion & e3 F_bar proxy P(m3 < min(m1, m2)) audit
    print("\n=== [5b] R_L3 Depletion Audit & e3 F_bar Proxy Check ===")
    ev_audit = S.evolve_population(20.0, 0.6, 1e-4, model_mode="C", accretion="BHL", edd_cap=1.0,
                                   ad_cache=ad_cache, n_m=31, n_z=220, n_v=24, n_Mh=80, n_sig_m=5.5)
    rt_audit = S.expected_detections(ev_audit, vt_pack, xi0=0.0, torque_on=True)
    # Identify dominant collapsed z=0 R_L3 cohort (note cohorts_z >= 0; last collapsed before z=0)
    l3_coh = []
    de_l3_0 = float(ev_audit["delta_eff_L3"][-1])
    for ic, (zc, dF, mv) in enumerate(zip(ev_audit["cohorts_z"], ev_audit["cohorts_dF"], ev_audit["cohorts_m"])):
        if zc <= 1e-12 or dF <= 1e-10:
            continue
        mc_c = float(ev_audit["w_N"] @ mv)
        fc_c = min(ev_audit["f_i"] * mc_c / ev_audit["m_mean_i"], 1.0)
        M_mat = mv[:, None] + mv[None, :]
        eta_mat = (mv[:, None] * mv[None, :]) / (M_mat**2)
        pw_c = (ev_audit["w_N"][:, None] * ev_audit["w_N"][None, :]) * (mv[:, None] * mv[None, :]) / (mc_c**2)
        kap = (mc_c / (2.0 * eta_mat * M_mat)) * 5.0
        rl3_c = float(np.sum(1.3e-16 * math.exp(-6.0) * (fc_c**3) * de_l3_0 * (eta_mat**(-5.0 / 7.0)) * (M_mat**(19.0 / 7.0)) * S.F_late3(kap, 2.0) * pw_c * dF))
        l3_coh.append((rl3_c, zc, dF, mc_c, fc_c))
    l3_coh.sort(reverse=True)
    dom = l3_coh[0] if l3_coh else (0, 0, 0, 0, 0)
    # PBH number density in cohort [Gpc^-3]: rho_c0 * f_i * dF / m_mean_i (1 Mpc^3 = 1e-9 Gpc^3)
    rho_c0_msun_gpc3 = S.RHO_C0 * ((S.MPC_M * 1e3)**3) / S.M_SUN
    n_pbh_dom_gpc3 = rho_c0_msun_gpc3 * ev_audit["f_i"] * dom[2] / ev_audit["m_mean_i"]
    depl_ratio = dom[0] * (S.T_UNIV_0 / S.YR_S) / max(n_pbh_dom_gpc3, 1e-30)
    l3_audit = {
        "R_l3_z0_collapsed_only": float(rt_audit["R_l3"][0]),
        "dom_cohort_Rl3": dom[0], "dom_cohort_z": float(dom[1]), "dom_cohort_dF": float(dom[2]),
        "dom_cohort_m_mean": float(dom[3]), "dom_cohort_fc": float(dom[4]),
        "n_pbh_dom_gpc3": float(n_pbh_dom_gpc3), "Rl3_t0_over_n_pbh": float(depl_ratio),
    }
    print(f"  Collapsed-only R_L3(z=0)={rt_audit['R_l3'][0]:.3e}; dom z={dom[1]:.2f}, dF={dom[2]:.4f}, <m>_c={dom[3]:.2e} Msun, f_c={dom[4]:.3f}, R_L3*t0/n_PBH={depl_ratio:.2e}")

    # e3 F_bar proxy P(m3 < min(m1, m2)) ratio across m_rat3_floor
    mi = ev_audit["m_i"]; wi = ev_audit["w_N"]
    cdf_i = np.cumsum(wi)
    p_m3_lt_min = np.minimum(cdf_i[:, None], cdf_i[None, :])
    M_i = mi[:, None] + mi[None, :]
    eta_i = (mi[:, None] * mi[None, :]) / (M_i**2)
    pw_i = (wi[:, None] * wi[None, :]) * (mi[:, None] * mi[None, :]) / (ev_audit["m_mean_i"]**2)
    fbar_ratios = {}
    for fl in [0.25, 0.50, 1.00]:
        kern = (np.maximum(M_i / (2.0 * ev_audit["m_mean_i"]), fl)**(179.0/259.0 - 2122.0/333.0)) * ((4.0 * eta_i)**(-10.0/7.0)) * pw_i
        kern = np.where(np.maximum(mi[:, None]/mi[None, :], mi[None, :]/mi[:, None]) <= 100.0, kern, 0.0)
        fbar_ratios[str(fl)] = float(np.sum(kern * p_m3_lt_min) / max(np.sum(kern), 1e-30))
    print(f"  e3 F_bar proxy P(m3<min(m1,m2)) suppression ratios: { {k: round(v,3) for k,v in fbar_ratios.items()} }")

    # 6. GWTC-4.0 binned catalog summary (86 events)
    print("\n=== [6] GWTC-4.0 Binned Summary & Ultra-Conservative Bounds ===")
    from scipy.stats import chi2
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
        n95_any = 0.5 * float(chi2.ppf(0.95, 2 * (max(n_m1, n_m2) + 1)))
        gwtc_bins.append({"bin": bname, "range_Msun": [lo, hi], "N_m1": n_m1, "N_m2": n_m2, "N_both": n_both,
                          "N95_both": 0.5 * float(chi2.ppf(0.95, 2 * (n_both + 1)))})
        print(f"  {bname:10s} [{lo:5.1f},{hi:5.1f}): N_m1={n_m1:2d}, N_m2={n_m2:2d}, N_both={n_both:2d}, N95(both)={gwtc_bins[-1]['N95_both']:.2f}")

    # 7. Print summary of ablation_3way.json channel fractions & GWTC-4.0 ultra-cons bounds
    ab = json.loads((OUT / "ablation_3way.json").read_text())
    print("\n=== [7] GWTC-4.0 ultra-conservative bounds (N_95=102.9) & channel breakdown ===")
    for r in ab:
        if r["fC_gwtc4_ultra_cons"] is not None:
            print(f"  {r['acc_mode']} Mc={r['M_cN']:4.0f} sig={r['sigma']:.1f}: fC(N=3)={r['fC_coupled_jeans']:.3e}, fC_GWTC4(N=102.9)={r['fC_gwtc4_ultra_cons']:.3e}, ch={ [round(x,4) for x in r['ch_frac_Cj_e2_e3_l2_l3']] }")
    print("  Sample BHL_edd1 channel fractions (e2, e3, l2, l3):")
    for r in ab:
        if r["acc_mode"] == "BHL_edd1" and r["xi0"] == 0.0 and r["M_cN"] in (3.0, 10.0, 30.0) and r["sigma"] in (0.0, 1.0):
            print(f"    Mc={r['M_cN']:4.0f} sig={r['sigma']:.1f}: {[round(x,4) for x in r['ch_frac_Cj_e2_e3_l2_l3']]}")

    (OUT / "control_z10_and_decomp.json").write_text(json.dumps({
        "pr_exact_growth": pr_exact,
        "isolated_convergence": iso_conv,
        "z10_control_and_decomposition": decomp_rows,
        "clamp_sensitivity": clamp_sens,
        "hardening_ode_check": hard_check,
        "l3_depletion_audit": l3_audit,
        "e3_fbar_proxy_ratios": fbar_ratios,
        "gwtc4_bins": gwtc_bins,
    }, indent=2))
    print(f"\nDONE in {time.time() - t0:.1f} s!")


if __name__ == "__main__":
    main()
