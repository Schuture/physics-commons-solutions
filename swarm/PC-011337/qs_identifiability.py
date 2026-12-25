"""
Part 3 of PC-011337: Quantitative Q_s(x_B, A) identifiability, null-rejection
significance, and systematic-error budget for far-forward NEC observables across
EIC (89, 140 GeV), HERA (318 GeV), LHeC (1300 GeV), and FCC-eh (3464 GeV),
combining Part 1 (rcBK parton-level scan), Part 2 (Pythia 8.319 hadronization
and remnant systematics), and the explicit Q_s-barrier scan.

Outputs:
  submission/PC-011337/qs_identifiability_results.json
"""
import json
import math


def dis_yield(xB, Q2, sqs, lumi_fb_inv, dlnx=0.5, dlnQ2=0.5):
    """
    Approximate inclusive DIS yield per (x_B, Q^2) bin with widths (dln x_B, dln Q^2):
      d^2 sigma / (dln x dln Q^2) = (2 pi alpha^2 / Q^2) * [1 + (1-y)^2] * F_2(x, Q^2)
    Using HERA-like parameterization F_2(x, Q^2) = 0.18 * (x/1e-3)^{-0.28} * (Q^2/10)^{0.22}.
    1 GeV^{-2} = 0.389379 mb = 3.89379e11 fb.
    """
    y = Q2 / (xB * sqs**2)
    if y <= 0.0 or y >= 1.0:
        return 0.0
    alpha = 1.0 / 137.036
    F2 = 0.18 * ((xB / 1e-3) ** (-0.28)) * ((Q2 / 10.0) ** 0.22)
    dsigma_gev2 = (2.0 * math.pi * alpha**2 / Q2) * (1.0 + (1.0 - y) ** 2) * F2
    sigma_fb = dsigma_gev2 * 3.89379e11 * dlnx * dlnQ2
    return float(sigma_fb * lumi_fb_inv)


def fmt_opt(val, fmt=".3f"):
    return f"{val:{fmt}}" if val is not None else "   N/A"


def main():
    p1 = json.load(open("submission/PC-011337/nec_cgc_parton_results.json"))
    p2 = json.load(open("submission/PC-011337/pythia_nec_results.json"))

    # 1. Systematic error budget at EIC 140 GeV (x_B = 1e-3, Q^2 = 10)
    eic_sys = p2["eic_140_systematics"]
    sym_keys = [
        "baseline_beta05_1", "rem_hard_beta3_1", "rem_soft_beta1_3",
        "rem_kT_0p5_sym", "rem_kT_1p0_sym", "target_gluon_isr",
        "lund_hard", "lund_soft", "fsr_pTmin15", "fsr_off", "cr_mode1",
    ]
    rem_keys = [
        "baseline_beta05_1", "rem_hard_beta3_1", "rem_soft_beta1_3",
        "rem_kT_0p5_sym", "rem_kT_1p0_sym", "target_gluon_isr",
    ]
    lund_keys = [
        "baseline_beta05_1", "lund_hard", "lund_soft",
        "fsr_pTmin15", "fsr_off", "cr_mode1",
    ]
    obs_list = [
        "hard_qq", "hard_EQ2",
        "had_all", "had_chg", "had_meson", "had_baryon",
        "had_EQ", "had_EQ2", "had_EQ2_mes",
        "had_pt05", "had_pt10", "had_ptw",
    ]

    qs_lookup = {q["x"]: q for q in p1["Qs_table"]}
    dlnQs_1e3 = math.log(qs_lookup[1e-3]["Qs_rcbk_au_cA10"] / qs_lookup[1e-3]["Qs_rcbk_au_cA05"])

    sys_budget = {}
    print("=== 1. EIC 140 GeV (xB=1e-3, Q2=10) Systematic Envelope on [0.10, 0.25] ===")
    print(f"  {'obs':12s} | {'R_base':6s} | {'D_surv':6s} | {'bg/sig':7s} | {'sig_sym':7s} | {'sig_rem':7s} | {'sig_lund':8s} | {'sig_asym':8s} | {'R_sing':6s} | {'R_cA05':6s} | {'SSR_sym':7s}")
    for obs in obs_list:
        base_d = eic_sys["baseline_beta05_1"][obs]
        r_base = base_d["R_lo"]
        if r_base is None:
            sys_budget[obs] = {"R_base": None, "cnt_p_lo": base_d["cnt_p_lo"], "bg_over_sig": base_d["bg_over_sig"]}
            print(f"  {obs:12s} |    N/A |    N/A | {base_d['bg_over_sig']:7.1f} | (cnt_p={base_d['cnt_p_lo']})")
            continue
        vals = [eic_sys[k][obs]["R_lo"] for k in sym_keys if eic_sys[k][obs]["R_lo"] is not None]
        rem_vals = [eic_sys[k][obs]["R_lo"] for k in rem_keys if eic_sys[k][obs]["R_lo"] is not None]
        lund_vals = [eic_sys[k][obs]["R_lo"] for k in lund_keys if eic_sys[k][obs]["R_lo"] is not None]
        r_hard = base_d["Rh_lo"]
        d_surv = base_d["dilution_factor"]
        r_sing = eic_sys["color_singlet"][obs]["R_lo"]
        r_asym = eic_sys["rem_kT_Au_asym03"][obs]["R_lo"]
        r_c05 = eic_sys["cA_0p5_weak_sat"][obs]["R_lo"]
        sig_sym = 0.5 * (max(vals) - min(vals))
        sig_rem = 0.5 * (max(rem_vals) - min(rem_vals))
        sig_lund = 0.5 * (max(lund_vals) - min(lund_vals))
        sig_asym = abs(r_asym - r_base) if r_asym is not None else None
        sig_col = abs(r_sing - r_base) if r_sing is not None else None
        ssr = abs(1.0 - r_base) / max(sig_sym, 1e-6)
        dR_dlnQs = ((r_c05 - r_base) / dlnQs_1e3) if r_c05 is not None else None
        sys_budget[obs] = {
            "R_base": r_base, "R_hard": r_hard, "D_surv": d_surv,
            "bg_over_sig": base_d["bg_over_sig"],
            "raw_p_lo": base_d["raw_p_lo"], "raw_au_lo": base_d["raw_au_lo"],
            "cnt_p_lo": base_d["cnt_p_lo"], "cnt_au_lo": base_d["cnt_au_lo"],
            "n_sym_valid": len(vals),
            "R_min_sym": float(min(vals)), "R_max_sym": float(max(vals)),
            "sig_sym": float(sig_sym), "sig_rem": float(sig_rem), "sig_lund": float(sig_lund),
            "sig_asym": float(sig_asym) if sig_asym is not None else None,
            "sig_color_topo": float(sig_col) if sig_col is not None else None,
            "R_singlet": r_sing, "R_cA05": r_c05,
            "dR_dlnQs_emp": float(dR_dlnQs) if dR_dlnQs is not None else None,
            "SSR_sym": float(ssr),
        }
        print(
            f"  {obs:12s} | {r_base:6.3f} | {fmt_opt(d_surv):>6s} | {base_d['bg_over_sig']:7.1f} | "
            f"{sig_sym:7.4f} | {sig_rem:7.4f} | {sig_lund:8.4f} | {fmt_opt(sig_asym, '.4f'):>8s} | "
            f"{fmt_opt(r_sing):>6s} | {fmt_opt(r_c05):>6s} | {ssr:7.2f}"
        )

    # 2. Facility-level identifiability table (stat + EIC-calibrated sym/asym/color systematics)
    lumi_map = {
        "EIC_140_x3e-4_Q4":      10.0,
        "EIC_140_x1e-3_Q10":     10.0,
        "EIC_140_x2e-3_Q25":     10.0,
        "HERA_318_x3e-4_Q10":    0.5,
        "HERA_318_x3e-3_Q100":   0.5,
        "LHeC_1300_x1e-4_Q25":   1000.0,
        "LHeC_1300_x1e-4_Q100":  1000.0,
        "FCCeh_3464_x1e-5_Q100": 1000.0,
    }
    fac_obs = [
        "hard_qq", "hard_EQ2",
        "had_all", "had_meson", "had_EQ", "had_EQ2",
        "had_EQ2_pt05", "had_EQ_pt10", "had_pt05", "had_pt10", "had_ptw",
    ]
    n_mc = 10000.0
    fac_ident = {}
    print("\n=== 2. Facility Identifiability (stat + EIC-calibrated sym/asym/color systematics) ===")
    print(f"  {'tag':22s} | {'obs':12s} | {'N_evt':9s} | {'R_lo':6s} | {'R_sing':6s} | {'D_surv':6s} | {'sig_st':7s} | {'Z_sym':6s} | {'Z_asym':6s} | {'dQs/Qs':7s}")
    for tag, frow in p2["facility_scan"].items():
        sqs = frow["sqrt_s"]; xB = frow["xB"]; Q2 = frow["Q2"]
        lumi = lumi_map[tag]
        n_evt = dis_yield(xB, Q2, sqs, lumi)
        qs_r = qs_lookup[xB]
        dlnQs = math.log(qs_r["Qs_rcbk_au_cA10"] / qs_r["Qs_rcbk_au_cA05"])
        entries = {}
        for obs in fac_obs:
            o_d = frow["obs"][obs]
            o_s = frow["obs"][obs + "_singlet"]
            o_c05 = frow["obs"][obs + "_cA05"]
            r_lo = o_d["R_lo"]
            r_s = o_s["R_lo"]
            r_c05 = o_c05["R_lo"]
            d_surv = o_d["dilution_factor"]
            cnt_per_evt = o_d["cnt_p_lo"] / n_mc
            # Statistical error estimate on unit-area band ratio (equal per-nucleon luminosity => sqrt(2));
            # assumes small-x qqbar dipole fraction f_qq ~ 0.25 and energy-weight variance penalty ~ 1.5.
            f_evt_eff = min(cnt_per_evt, 1.0) * 0.25
            sig_stat = (1.5 * math.sqrt(2.0 / max(f_evt_eff * n_evt, 1.0))) if cnt_per_evt > 0 else None
            if obs in sys_budget and sys_budget[obs].get("sig_sym") is not None:
                sig_sym = sys_budget[obs]["sig_sym"]
                sig_asym = sys_budget[obs]["sig_asym"]
                sys_src = "eic_140_exact"
            else:
                # For rescue cuts empty at EIC Q=3.16 (had_EQ2_pt05, had_EQ_pt10), use had_EQ2/had_EQ as proxy and flag it.
                proxy = "had_EQ2" if obs == "had_EQ2_pt05" else ("had_EQ" if obs == "had_EQ_pt10" else None)
                sig_sym = sys_budget[proxy]["sig_sym"] if (proxy and sys_budget[proxy].get("sig_sym") is not None) else None
                sig_asym = sys_budget[proxy]["sig_asym"] if (proxy and sys_budget[proxy].get("sig_asym") is not None) else None
                sys_src = f"proxy_{proxy}" if proxy else "none"
            sig_col = abs(r_s - r_lo) if (r_s is not None and r_lo is not None) else None
            if r_lo is None or sig_stat is None or sig_sym is None:
                entries[obs] = {
                    "N_evt": n_evt, "R_lo": r_lo, "R_singlet": r_s, "R_cA05": r_c05,
                    "D_surv": d_surv, "bg_over_sig": o_d["bg_over_sig"],
                    "cnt_p_lo": o_d["cnt_p_lo"], "cnt_au_lo": o_d["cnt_au_lo"],
                    "sig_stat": sig_stat, "sig_sym": sig_sym, "sys_source": sys_src,
                    "Z_sym": None, "Z_asym": None, "dQs_over_Qs_sym": None,
                }
                continue
            tot_sym = math.hypot(sig_stat, sig_sym)
            tot_asym = math.sqrt(sig_stat**2 + sig_sym**2 + (sig_asym or 0.0) ** 2)
            tot_col = math.sqrt(sig_stat**2 + sig_sym**2 + (sig_col or 0.0) ** 2)
            z_sym = abs(1.0 - r_lo) / max(tot_sym, 1e-6)
            z_asym = abs(1.0 - r_lo) / max(tot_asym, 1e-6)
            z_col = abs(1.0 - r_lo) / max(tot_col, 1e-6)
            dR_dlnQs = abs(r_lo - r_c05) / max(dlnQs, 1e-6) if r_c05 is not None else 0.0
            dQs_sym = float(tot_sym / dR_dlnQs) if dR_dlnQs > 1e-3 else None
            dQs_col = float(tot_col / dR_dlnQs) if dR_dlnQs > 1e-3 else None
            entries[obs] = {
                "N_evt": n_evt, "R_lo": r_lo, "R_singlet": r_s, "R_cA05": r_c05,
                "D_surv": d_surv, "bg_over_sig": o_d["bg_over_sig"],
                "cnt_p_lo": o_d["cnt_p_lo"], "cnt_au_lo": o_d["cnt_au_lo"],
                "sig_stat": float(sig_stat), "sig_sym": float(sig_sym),
                "sig_asym": float(sig_asym) if sig_asym is not None else None,
                "sig_color_topo": float(sig_col) if sig_col is not None else None,
                "sys_source": sys_src,
                "Z_sym": float(z_sym), "Z_asym": float(z_asym), "Z_color": float(z_col),
                "dR_dlnQs": float(dR_dlnQs), "dQs_over_Qs_sym": dQs_sym, "dQs_over_Qs_color": dQs_col,
            }
            if obs in ("had_all", "had_meson", "had_EQ2", "had_EQ2_pt05", "had_pt10"):
                dq_s = f"{dQs_sym:.2f}" if (dQs_sym is not None and dQs_sym < 99) else ">99"
                print(
                    f"  {tag:22s} | {obs:12s} | {n_evt:9.2e} | {r_lo:6.3f} | {fmt_opt(r_s):>6s} | "
                    f"{fmt_opt(d_surv):>6s} | {sig_stat:7.4f} | {z_sym:6.2f} | {z_asym:6.2f} | {dq_s:>7s}"
                )
        fac_ident[tag] = entries

    # 3. Q_s-barrier scan summary (GBW dipole at Q=10 GeV, sqrt(s)=1300 GeV, xB=1e-4)
    barrier_summary = []
    print("\n=== 3. Q_s-barrier scan summary (Q=10 GeV, Qs_p=0.8 vs Qs_A=1.6..5.0 GeV) ===")
    sig_sym_eq2 = sys_budget["had_EQ2"].get("sig_sym", 0.01) or 0.01
    sig_sym_all = sys_budget["had_all"].get("sig_sym", 0.01) or 0.01
    for row in p2["qs_barrier_scan"]:
        qsa = row["QsA"]
        b_item = {
            "QsA": qsa, "QsA_over_Q": row["QsA_over_Q"],
            "pT_sig_half_QsA": 0.5 * qsa,
            "hard_EQ2_R_det": row["hard_EQ2"]["Rh_lo"],
            "hard_EQ2_R_pool": row["hard_EQ2"]["Rh_pool_lo"],
            "ess_e0_au": row["hard_EQ2"]["ess_e0_au"],
            "had_all_R_lo": row["had_all"]["R_lo"],
            "had_all_R_lo_err": row["had_all"]["R_lo_err"],
            "had_all_D_surv": row["had_all"]["dilution_factor"],
            "had_all_SSR_sym": abs(1.0 - row["had_all"]["R_lo"]) / sig_sym_all if row["had_all"]["R_lo"] is not None else None,
            "had_EQ2_R_lo": row["had_EQ2"]["R_lo"],
            "had_EQ2_R_lo_err": row["had_EQ2"]["R_lo_err"],
            "had_EQ2_singlet_R_lo": row["had_EQ2_singlet"]["R_lo"],
            "had_EQ2_from_lt_R_lo": row["had_EQ2_from_lt"]["R_lo"],
            "had_EQ2_from_ge_R_lo": row["had_EQ2_from_ge"]["R_lo"],
            "had_EQ2_singlet_from_lt_R_lo": row["had_EQ2_from_lt_singlet"]["R_lo"],
            "had_EQ2_singlet_from_ge_R_lo": row["had_EQ2_from_ge_singlet"]["R_lo"],
            "eq2_frac_from_ge_au": row["had_EQ2"]["eq2_frac_from_ge_au"],
            "eq2_singlet_frac_from_ge_au": row["had_EQ2_singlet"]["eq2_frac_from_ge_au"],
            "had_EQ2_D_surv": row["had_EQ2"]["dilution_factor"],
            "had_EQ2_D_surv_err": row["had_EQ2"]["D_surv_err"],
            "had_EQ2_bg_over_sig_p": row["had_EQ2"]["bg_over_sig"],
            "had_EQ2_bg_over_sig_au": row["had_EQ2"]["bg_over_sig_au"],
            "had_EQ2_SSR_sym": abs(1.0 - row["had_EQ2"]["R_lo"]) / sig_sym_eq2 if row["had_EQ2"]["R_lo"] is not None else None,
            "had_EQ2_pt05_R_lo": row["had_EQ2_pt05"]["R_lo"],
            "had_EQ2_pt05_R_lo_err": row["had_EQ2_pt05"]["R_lo_err"],
            "had_EQ2_pt05_D_surv": row["had_EQ2_pt05"]["dilution_factor"],
            "had_EQ2_pt05_bg_over_sig_p": row["had_EQ2_pt05"]["bg_over_sig"],
            "had_EQ2_pt05_bg_over_sig_au": row["had_EQ2_pt05"]["bg_over_sig_au"],
            "had_EQ_pt10_R_lo": row["had_EQ_pt10"]["R_lo"],
            "had_EQ_pt10_D_surv": row["had_EQ_pt10"]["dilution_factor"],
            "had_pt10_R_lo": row["had_pt10"]["R_lo"],
            "had_pt10_D_surv": row["had_pt10"]["dilution_factor"],
        }
        barrier_summary.append(b_item)
        print(
            f"  QsA={qsa:.1f}: hEQ2_det={fmt_opt(b_item['hard_EQ2_R_det'])}, "
            f"EQ2={fmt_opt(b_item['had_EQ2_R_lo'])}+-{fmt_opt(b_item['had_EQ2_R_lo_err'])}(D={fmt_opt(b_item['had_EQ2_D_surv'])}, s={fmt_opt(b_item['had_EQ2_singlet_R_lo'])}, bg_p={b_item['had_EQ2_bg_over_sig_p']:.0f}x, bg_au={b_item['had_EQ2_bg_over_sig_au']:.0f}x), "
            f"EQ2pt05={fmt_opt(b_item['had_EQ2_pt05_R_lo'])}(D={fmt_opt(b_item['had_EQ2_pt05_D_surv'])})"
        )

    # 4. Charm-tagged identifiability
    charm_lumi = {
        "EIC_140_c_Q10":                (140.0,  1e-3,  10.0,   10.0, 0.25),
        "HERA_318_c_Q25":               (318.0,  1e-3,  25.0,    0.5, 0.28),
        "LHeC_1300_c_Q100":            (1300.0,  1e-4, 100.0, 1000.0, 0.35),
        "LHeC_1300_c_Q100_allDecayOff":(1300.0,  1e-4, 100.0, 1000.0, 0.35),
    }
    charm_ident = {}
    print("\n=== 4. Charm-tagged (D-meson) NEC Identifiability (F_2^c/F_2 * eps_D=0.08) ===")
    for tag, (sqs, xB, Q2, lumi, fc) in charm_lumi.items():
        crow = p2["charm_tagged"][tag]
        n_mc_c = float(crow.get("n_events", 10000))
        n_c = dis_yield(xB, Q2, sqs, lumi) * fc * 0.08
        ch = crow["had_charm"]
        chs = crow["had_charm_singlet"]
        che = crow["had_charm_EQ2"]
        r_lo = ch["R_lo"]
        r_sing = chs["R_lo"]
        cnt_f = max(ch["cnt_p_lo"] / n_mc_c, 1e-4)
        sig_stat = (1.5 * math.sqrt(2.0 / max(cnt_f * n_c, 1.0))) if r_lo is not None else None
        drag_sys = abs(r_lo - r_sing) if (r_lo is not None and r_sing is not None) else None
        z_st = abs(1.0 - r_lo) / max(sig_stat, 1e-6) if (r_lo is not None and sig_stat is not None) else None
        charm_ident[tag] = {
            "n_mc_events": int(n_mc_c),
            "N_charm_reco": n_c,
            "R_hard_cc": crow["hard_qq"]["Rh_lo"],
            "R_hard_cc_EQ2_det": crow["hard_EQ2"]["Rh_lo"],
            "R_hard_cc_EQ2_pool": crow["hard_EQ2"]["Rh_pool_lo"],
            "ess_e0_au": crow["hard_EQ2"]["ess_e0_au"],
            "R_charm_had": r_lo,
            "R_charm_had_err": ch["R_lo_err"],
            "R_charm_singlet": r_sing,
            "D_surv": ch["dilution_factor"],
            "bg_over_sig": ch["bg_over_sig"],
            "bg_over_sig_au": ch["bg_over_sig_au"],
            "cnt_p_lo": ch["cnt_p_lo"],
            "cnt_au_lo": ch["cnt_au_lo"],
            "R_charm_EQ2": che["R_lo"],
            "R_charm_EQ2_err": che["R_lo_err"],
            "D_surv_EQ2": che["dilution_factor"],
            "D_surv_EQ2_err": che["D_surv_err"],
            "bg_over_sig_EQ2": che["bg_over_sig"],
            "bg_over_sig_EQ2_au": che["bg_over_sig_au"],
            "cnt_p_lo_EQ2": che["cnt_p_lo"],
            "cnt_au_lo_EQ2": che["cnt_au_lo"],
            "frac_xg_clipped_p": ch["frac_xg_clipped_p"],
            "sig_stat": float(sig_stat) if sig_stat is not None else None,
            "color_drag_shift": float(drag_sys) if drag_sys is not None else None,
            "Z_stat_only": float(z_st) if z_st is not None else None,
        }
        print(
            f"  {tag:28s}: N_D={n_c:.2e}, hcc={fmt_opt(crow['hard_qq']['Rh_lo'])}(EQ2_det={fmt_opt(crow['hard_EQ2']['Rh_lo'])}), "
            f"R_D={fmt_opt(r_lo)}(s={fmt_opt(r_sing)}, bg={ch['bg_over_sig']:.2f}, cnt={ch['cnt_p_lo']}), "
            f"R_D_EQ2={fmt_opt(che['R_lo'])}+-{fmt_opt(che['R_lo_err'])}(D={fmt_opt(che['dilution_factor'])}, cnt={che['cnt_p_lo']}/{che['cnt_au_lo']})"
        )

    out = {
        "eic_140_sys_budget": sys_budget,
        "facility_identifiability": fac_ident,
        "qs_barrier_summary": barrier_summary,
        "charm_identifiability": charm_ident,
        "assumptions": {
            "EIC_lumi_fb_inv_per_A": 10.0,
            "HERA_lumi_fb_inv": 0.5,
            "LHeC_lumi_fb_inv_per_A": 1000.0,
            "FCCeh_lumi_fb_inv_per_A_assumed": 1000.0,
            "bin_widths": {"dln_xB": 0.5, "dln_Q2": 0.5},
            "f_qq_dipole_fraction": 0.25,
            "energy_weight_variance_factor": 1.5,
            "charm_reco_eff": 0.08,
            "note": (
                "sig_sym is the half-range across 11 symmetric Pythia 8.319 remnant/Lund/FSR/CR/ISR "
                "variants at EIC 140 GeV (xB=1e-3, Q2=10); sig_asym is |R(Au kT kick +0.3 GeV) - R(base)|; "
                "sig_color_topo is |R(color_singlet) - R(color_octet)|. "
                "For had_EQ2_pt05 and had_EQ_pt10 (empty at EIC Q=3.16 GeV), sig_sym/sig_asym use had_EQ2/had_EQ "
                "as explicitly flagged proxies. D_TV_global_recoil_ref from arXiv:2609.04964 = 0.068-0.073."
            ),
        },
    }
    with open("submission/PC-011337/qs_identifiability_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved submission/PC-011337/qs_identifiability_results.json")


if __name__ == "__main__":
    main()
