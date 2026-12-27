#!/usr/bin/env python3
"""
Combines Pillar 1 (GSE98119 mouse activated B-cell Hi-C re-analysis),
Pillar 2 (exact analytical hybrid active-passive theory & RPA Jacobian), and
Pillar 3 (417-trajectory 3D C++ Brownian Dynamics campaign on real chr19 A/B sequence)
to compute:
  1. Empirical GSE98119 persistence fractions (strictly reported as persistence, not
     equilibrium lower bounds).
  2. Active ON vs. OFF decomposition at fixed (eps, phi) under BOTH passive-OFF
     calibration (eps=0.32, 0.40) and forcing-ON WT calibrations (white-noise Ta=2.5
     at eps=0.72, 0.46; full forced+LEF at eps=0.41, 0.43).
  3. Non-equilibrium kinetic cross-link reversibility toy-model sweep with
     parameter-matched no-cross-link control (xl_kon=0 at identical eps=(0, 0.15), Ta=3).
  4. Nonlinear 4x4 BD elasticity Jacobians & tentative/conditional GSE98119
     inversions (component-by-component observed vs. predicted shifts and unexplained
     shift-norm fractions) for both passive-OFF and forcing-ON operating points, plus
     direct nonlinear forward BD checks.
  5. Full convergence and hysteresis verification tables.
"""
import json
import os
import numpy as np
from scipy.optimize import lsq_linear
from scipy.stats import t as t_dist


def frac_and_sem(val, sem, v0, s0):
    fval = (val - v0) / val
    fsem = np.sqrt((s0 / val) ** 2 + (v0 * sem / (val ** 2)) ** 2)
    fex = (val - v0) / (val - 1.0)
    fex_sem = np.sqrt((s0 / (val - 1.0)) ** 2 + ((v0 - 1.0) * sem / ((val - 1.0) ** 2)) ** 2)
    return float(fval), float(fsem), float(fex), float(fex_sem)


def welch_test(r1, r0, key="S_comp"):
    dS = r1[key] - r0[key]
    v0, v1 = r0[key + "_sem"] ** 2, r1[key + "_sem"] ** 2
    dS_sem = float(np.sqrt(v0 + v1))
    z_stat = float(dS / max(1e-12, dS_sem))
    n0, n1 = r0["n_reps"], r1["n_reps"]
    df_w = ((v0 + v1) ** 2) / max(1e-18, (v0 ** 2) / max(1, n0 - 1) + (v1 ** 2) / max(1, n1 - 1))
    p_val = float(2.0 * t_dist.sf(abs(z_stat), df_w))
    return float(dS), dS_sem, z_stat, float(df_w), p_val


def main():
    base_dir = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(base_dir, "gse98119_summary.json")) as f:
        hic = json.load(f)
    with open(os.path.join(base_dir, "analytical_results.json")) as f:
        ana = json.load(f)
    with open(os.path.join(base_dir, "bd_campaign_results.json")) as f:
        bd = json.load(f)

    g = bd["groups"]
    cal = bd["calibrated_params"]
    ps100 = hic["res100_KR_19chr"]["ps_agg"]
    sum100 = hic["res100_KR_19chr"]["summary"]
    paired100 = hic["res100_KR_19chr"]["paired_changes"]
    chr19 = hic["per_chr_100kb_KR"]["chr19"]
    s_bp = np.array(ps100["WT_24h"]["s_bp"])
    m_bin = s_bp >= 1e6

    print("==========================================================================")
    print("  0. EMPIRICAL GSE98119 PERSISTENCE FRACTIONS (NOT EQUILIBRIUM BOUNDS)")
    print("==========================================================================")
    persistence = {}
    for trt in ("Oligo_24h", "Flavo_24h"):
        pk = f"{trt}_vs_WT_24h"
        p_top20 = 100.0 + paired100[pk]["S_comp"]["pct_change_mean"]
        p_top20_sem = paired100[pk]["S_comp"]["pct_change_sem"]
        p_bin = 100.0 + paired100[pk]["S_comp_bin"]["pct_change_mean"]
        p_bin_sem = paired100[pk]["S_comp_bin"]["pct_change_sem"]
        wt_ld = 0.5 * (
            float(np.mean(np.array(ps100["WT_24h"]["P_AA_mean"])[m_bin] / np.array(ps100["WT_24h"]["P_AB_mean"])[m_bin]))
            + float(np.mean(np.array(ps100["WT_24h"]["P_BB_mean"])[m_bin] / np.array(ps100["WT_24h"]["P_AB_mean"])[m_bin]))
        )
        tr_ld = 0.5 * (
            float(np.mean(np.array(ps100[trt]["P_AA_mean"])[m_bin] / np.array(ps100[trt]["P_AB_mean"])[m_bin]))
            + float(np.mean(np.array(ps100[trt]["P_BB_mean"])[m_bin] / np.array(ps100[trt]["P_AB_mean"])[m_bin]))
        )
        p_ld = 100.0 * tr_ld / wt_ld
        p_comp2 = 100.0 * sum100[trt]["comp2"][0] / sum100["WT_24h"]["comp2"][0]
        persistence[trt] = {
            "top20_S_comp_persist_pct": [p_top20, p_top20_sem],
            "pair_weighted_binary_persist_pct": [p_bin, p_bin_sem],
            "log_dist_binary_persist_pct": p_ld,
            "comp2_persist_pct": p_comp2,
            "pc1_corr": sum100[trt]["pc1_corr_vs_WT24"][0],
        }
        print(f"  {trt}: top20={p_top20:.2f}%+/-{p_top20_sem:.2f}%, pair-bin={p_bin:.2f}%+/-{p_bin_sem:.2f}%, "
              f"log-dist-bin={p_ld:.1f}%, comp2={p_comp2:.1f}%, r_PC1={sum100[trt]['pc1_corr_vs_WT24'][0]:.4f}")

    print("\n==========================================================================")
    print("  1. CORE ACTIVE ON vs OFF AT FIXED (eps, phi): PASSIVE-OFF & FORCING-ON")
    print("==========================================================================")
    base0 = g["hyb_white_Ta0.0"]
    print(f"1a. Passive-OFF calibration (Ta=0 -> WT chr19; eps_AA={cal['eps_AA']}, eps_BB={cal['eps_BB']}, phi={cal['phi']}):")
    decomp_white = []
    for Ta in (0.0, 0.5, 1.0, 1.5, 2.5, 5.0, 8.0):
        k = f"hyb_white_Ta{Ta:.1f}"
        if k not in g:
            continue
        r = g[k]
        fc, fcs, fce, fces = frac_and_sem(r["S_comp"], r["S_comp_sem"], base0["S_comp"], base0["S_comp_sem"])
        fa, fas, _, _ = frac_and_sem(r["S_AA"], r["S_AA_sem"], base0["S_AA"], base0["S_AA_sem"])
        fb, fbs, _, _ = frac_and_sem(r["S_BB"], r["S_BB_sem"], base0["S_BB"], base0["S_BB_sem"])
        print(f"  Ta={Ta:3.1f} | SAA={r['S_AA']:.3f}({r['S_AA_sem']:.3f}) SBB={r['S_BB']:.3f}({r['S_BB_sem']:.3f}) "
              f"Sc={r['S_comp']:.3f}({r['S_comp_sem']:.3f}) | f_act={100*fc:+6.1f}%+/-{100*fcs:4.1f}% | msdR={r['msd_ratio_last']:.3f}")
        decomp_white.append({
            "Ta": Ta, "S_AA": r["S_AA"], "S_AA_sem": r["S_AA_sem"],
            "S_BB": r["S_BB"], "S_BB_sem": r["S_BB_sem"],
            "S_comp": r["S_comp"], "S_comp_sem": r["S_comp_sem"],
            "f_act_Scomp": fc, "f_act_Scomp_sem": fcs,
            "f_act_excess_Scomp": fce, "f_act_excess_Scomp_sem": fces,
            "f_act_SAA": fa, "f_act_SAA_sem": fas,
            "f_act_SBB": fb, "f_act_SBB_sem": fbs,
            "dr_BA": r["dr_BA"], "dr_BA_sem": r["dr_BA_sem"],
            "msd_ratio": r["msd_ratio_last"], "msd_ratio_sem": r["msd_ratio_last_sem"],
        })

    print("\n1b. Colored AOUP active forcing (passive-OFF calibrated eps=0.32, 0.40):")
    decomp_aoup = []
    for Ta in (1.5, 3.0):
        for tau in (0.0, 0.5, 2.0, 8.0):
            k = f"hyb_white_Ta{Ta:.1f}" if tau == 0.0 else f"hyb_aoup_Ta{Ta:.1f}_tau{tau:.1f}"
            if k not in g:
                continue
            r = g[k]
            fc, fcs, fce, fces = frac_and_sem(r["S_comp"], r["S_comp_sem"], base0["S_comp"], base0["S_comp_sem"])
            print(f"  Ta={Ta:3.1f}, tau={tau:3.1f} | SAA={r['S_AA']:.3f} SBB={r['S_BB']:.3f} Sc={r['S_comp']:.3f}({r['S_comp_sem']:.3f}) "
                  f"| f_act={100*fc:+6.1f}%+/-{100*fcs:4.1f}% | msdR={r['msd_ratio_last']:.3f}")
            decomp_aoup.append({
                "Ta": Ta, "tau_a": tau, "S_AA": r["S_AA"], "S_AA_sem": r["S_AA_sem"],
                "S_BB": r["S_BB"], "S_BB_sem": r["S_BB_sem"],
                "S_comp": r["S_comp"], "S_comp_sem": r["S_comp_sem"],
                "f_act_Scomp": fc, "f_act_Scomp_sem": fcs, "f_act_excess": fce,
                "dr_BA": r["dr_BA"], "msd_ratio": r["msd_ratio_last"],
            })

    print("\n1c. Forcing-ON White-Noise Calibration (Ta=2.5 -> WT chr19; eps_AA=0.72, eps_BB=0.46, phi=0.18):")
    on_w0 = g["hyb_on_white_Ta0.0"]
    decomp_on_white = []
    for Ta in (0.0, 0.5, 1.5, 2.5, 5.0):
        k = f"hyb_on_white_Ta{Ta:.1f}"
        r = g[k]
        fc, fcs, fce, fces = frac_and_sem(r["S_comp"], r["S_comp_sem"], on_w0["S_comp"], on_w0["S_comp_sem"])
        rel_drop_from_pass = (r["S_comp"] - on_w0["S_comp"]) / on_w0["S_comp"]
        print(f"  Ta={Ta:3.1f} | SAA={r['S_AA']:.3f}({r['S_AA_sem']:.3f}) SBB={r['S_BB']:.3f}({r['S_BB_sem']:.3f}) "
              f"Sc={r['S_comp']:.3f}({r['S_comp_sem']:.3f}) | f_act={100*fc:+7.1f}%+/-{100*fcs:4.1f}% "
              f"(vs pass: {100*rel_drop_from_pass:+5.1f}%) | msdR={r['msd_ratio_last']:.3f}")
        decomp_on_white.append({
            "Ta": Ta, "S_AA": r["S_AA"], "S_AA_sem": r["S_AA_sem"],
            "S_BB": r["S_BB"], "S_BB_sem": r["S_BB_sem"],
            "S_comp": r["S_comp"], "S_comp_sem": r["S_comp_sem"],
            "f_act_Scomp": fc, "f_act_Scomp_sem": fcs,
            "rel_vs_passive": float(rel_drop_from_pass),
            "dr_BA": r["dr_BA"], "msd_ratio": r["msd_ratio_last"],
        })
    # Pre-segregated hysteresis for forcing-ON white noise
    on_seg0, on_seg25 = g["hyb_on_seg_Ta0.0"], g["hyb_on_seg_Ta2.5"]
    fc_seg, fcs_seg, _, _ = frac_and_sem(on_seg25["S_comp"], on_seg25["S_comp_sem"], on_seg0["S_comp"], on_seg0["S_comp_sem"])
    z_on_0 = abs(on_w0["S_comp"] - on_seg0["S_comp"]) / np.sqrt(on_w0["S_comp_sem"]**2 + on_seg0["S_comp_sem"]**2)
    z_on_25 = abs(g["hyb_on_white_Ta2.5"]["S_comp"] - on_seg25["S_comp"]) / np.sqrt(g["hyb_on_white_Ta2.5"]["S_comp_sem"]**2 + on_seg25["S_comp_sem"]**2)
    print(f"  Forcing-ON hysteresis: Ta=0 mixed={on_w0['S_comp']:.3f} vs seg={on_seg0['S_comp']:.3f} ({z_on_0:.2f} sigma); "
          f"Ta=2.5 mixed={g['hyb_on_white_Ta2.5']['S_comp']:.3f} vs seg={on_seg25['S_comp']:.3f} ({z_on_25:.2f} sigma); "
          f"seg f_act={100*fc_seg:+.1f}%+/-{100*fcs_seg:.1f}%")

    print("\n1d. Forcing-ON + LEF Calibration (Ta=1.5, tau_a=1.0, n_LEF=12; eps_AA=0.41, eps_BB=0.43, n=6 reps):")
    wb = g["wt_on_base"]
    wt_on_decomp = {}
    for label, k_off in [
        ("Ta_off_at_nLEF12", "wt_on_Ta_zero"),
        ("LEF_off_at_Ta1.5", "wt_on_lef_zero"),
        ("Both_Ta_and_LEF_off", "wt_on_both_off"),
    ]:
        r_off = g[k_off]
        fc, fcs, fce, fces = frac_and_sem(wb["S_comp"], wb["S_comp_sem"], r_off["S_comp"], r_off["S_comp_sem"])
        print(f"  {label:20s}: ON={wb['S_comp']:.3f}({wb['S_comp_sem']:.3f}) -> OFF={r_off['S_comp']:.3f}({r_off['S_comp_sem']:.3f}) "
              f"(SAA={r_off['S_AA']:.3f}, SBB={r_off['S_BB']:.3f}) | f_act={100*fc:+6.1f}%+/-{100*fcs:4.1f}%")
        wt_on_decomp[label] = {
            "S_on": wb["S_comp"], "S_on_sem": wb["S_comp_sem"],
            "S_off": r_off["S_comp"], "S_off_sem": r_off["S_comp_sem"],
            "S_AA_off": r_off["S_AA"], "S_BB_off": r_off["S_BB"],
            "f_act": fc, "f_act_sem": fcs,
        }
    # Also AOUP ON vs OFF at (0.41, 0.43) without LEFs (wt_on_lef_zero vs wt_on_both_off)
    fc_aoup_on, fcs_aoup_on, _, _ = frac_and_sem(g["wt_on_lef_zero"]["S_comp"], g["wt_on_lef_zero"]["S_comp_sem"],
                                                 g["wt_on_both_off"]["S_comp"], g["wt_on_both_off"]["S_comp_sem"])
    print(f"  AOUP_only_noLEF     : ON={g['wt_on_lef_zero']['S_comp']:.3f}({g['wt_on_lef_zero']['S_comp_sem']:.3f}) "
          f"-> OFF={g['wt_on_both_off']['S_comp']:.3f}({g['wt_on_both_off']['S_comp_sem']:.3f}) | f_act={100*fc_aoup_on:+6.1f}%+/-{100*fcs_aoup_on:4.1f}%")
    wt_on_decomp["AOUP_only_noLEF"] = {
        "S_on": g["wt_on_lef_zero"]["S_comp"], "S_on_sem": g["wt_on_lef_zero"]["S_comp_sem"],
        "S_off": g["wt_on_both_off"]["S_comp"], "S_off_sem": g["wt_on_both_off"]["S_comp_sem"],
        "f_act": fc_aoup_on, "f_act_sem": fcs_aoup_on,
    }

    controls = {}
    for pref in ("pure_act", "sym_hyb", "Bonly_hyb"):
        controls[pref] = []
        for Ta in (0.0, 1.0, 1.5, 2.5, 5.0, 8.0):
            k = f"{pref}_Ta{Ta:.1f}"
            if k in g:
                r = g[k]
                controls[pref].append({
                    "Ta": Ta, "S_AA": r["S_AA"], "S_AA_sem": r["S_AA_sem"],
                    "S_BB": r["S_BB"], "S_BB_sem": r["S_BB_sem"],
                    "S_comp": r["S_comp"], "S_comp_sem": r["S_comp_sem"], "dr_BA": r["dr_BA"],
                })

    print("\n==========================================================================")
    print("  2. KINETIC CROSS-LINK REVERSIBILITY TOY-MODEL SWEEP (NON-HYDRODYNAMIC)")
    print("==========================================================================")
    xl_table = []
    for label, k0, k3, koff_val in [
        ("k_off=0.000", "xl_koff0.000_Ta0.0", "xl_koff0.000_Ta3.0", 0.0),
        ("k_off=0.005", "xl_koff0.005_Ta0.0", "xl_koff0.005_Ta3.0", 0.005),
        ("k_off=0.020", "xl_koff0.020_Ta0.0", "xl_koff0.020_Ta3.0", 0.02),
        ("k_off=0.100", "xl_koff0.100_Ta0.0", "xl_koff0.100_Ta3.0", 0.1),
        ("k_off=0.500", "xl_koff0.500_Ta0.0", "xl_koff0.500_Ta3.0", 0.5),
        ("no_xl (matched)", "xl_none_Ta0.0", "xl_none_Ta3.0", None),
    ]:
        r0, r3 = g[k0], g[k3]
        dS, dS_sem, z_stat, df_w, p_val = welch_test(r3, r0, "S_comp")
        rel = 100.0 * dS / r0["S_comp"]
        print(f"  {label:16s} (n={r0['n_reps']},{r3['n_reps']}) | Pass={r0['S_comp']:.3f}({r0['S_comp_sem']:.3f}, xl={100*r0['xl_frac']:4.1f}%) "
              f"| Act(Ta=3)={r3['S_comp']:.3f}({r3['S_comp_sem']:.3f}) | dS={dS:+.3f}({dS_sem:.3f}) ({rel:+5.1f}%, t={z_stat:+.2f}, p={p_val:.4f})")
        xl_table.append({
            "label": label, "k_off": koff_val, "n_pass": r0["n_reps"], "n_act": r3["n_reps"],
            "S_pass": r0["S_comp"], "S_pass_sem": r0["S_comp_sem"],
            "S_BB_pass": r0["S_BB"], "xl_frac_pass": r0["xl_frac"],
            "S_act": r3["S_comp"], "S_act_sem": r3["S_comp_sem"],
            "S_BB_act": r3["S_BB"], "xl_frac_act": r3["xl_frac"],
            "dS": dS, "dS_sem": dS_sem, "rel_pct": float(rel),
            "welch_t": z_stat, "welch_df": df_w, "welch_p": p_val,
        })
    # Matched difference-in-differences (same eps=(0, 0.15) and Ta=3!)
    d0 = xl_table[0]
    d05 = xl_table[4]
    dnone = xl_table[5]
    did_0_vs_05 = d0["dS"] - d05["dS"]
    did_0_vs_05_sem = float(np.sqrt(d0["dS_sem"]**2 + d05["dS_sem"]**2))
    did_0_vs_none = d0["dS"] - dnone["dS"]
    did_0_vs_none_sem = float(np.sqrt(d0["dS_sem"]**2 + dnone["dS_sem"]**2))
    print(f"  Matched DiD (k_off=0 vs k_off=0.5): {did_0_vs_05:+.3f} +/- {did_0_vs_05_sem:.3f} (z={did_0_vs_05/did_0_vs_05_sem:+.2f})")
    print(f"  Matched DiD (k_off=0 vs no_xl)    : {did_0_vs_none:+.3f} +/- {did_0_vs_none_sem:.3f} (z={did_0_vs_none/did_0_vs_none_sem:+.2f})")

    xl_hyst = {}
    for koff in (0.0, 0.5):
        ks, km = f"xl_seg_koff{koff:.3f}_Ta0.0", f"xl_koff{koff:.3f}_Ta0.0"
        diff = g[ks]["S_comp"] - g[km]["S_comp"]
        csem = float(np.sqrt(g[ks]["S_comp_sem"] ** 2 + g[km]["S_comp_sem"] ** 2))
        z_h = float(diff / max(1e-12, csem))
        xl_hyst[str(koff)] = {
            "n_mixed": g[km]["n_reps"], "n_seg": g[ks]["n_reps"],
            "mixed": [g[km]["S_comp"], g[km]["S_comp_sem"]],
            "segregated": [g[ks]["S_comp"], g[ks]["S_comp_sem"]],
            "gap": float(diff), "z": z_h,
        }

    lef_table = []
    for nlef, k in [(0, "jac_lef_zero"), (4, "jac_lef_lo"), (12, "jac_base"), (20, "jac_lef_hi"), (28, "jac_lef_28")]:
        r = g[k]
        lef_table.append({
            "n_LEF": nlef, "S_AA": r["S_AA"], "S_AA_sem": r["S_AA_sem"],
            "S_BB": r["S_BB"], "S_BB_sem": r["S_BB_sem"],
            "S_comp": r["S_comp"], "S_comp_sem": r["S_comp_sem"],
            "extr_shoulder": r["extr_shoulder"], "extr_shoulder_sem": r["extr_shoulder_sem"],
            "slope_mid": r["slope_mid"],
        })

    print("\n==========================================================================")
    print("  3. 4x4 BD JACOBIANS & CONDITIONAL GSE98119 INVERSIONS (OFF & ON CALS)")
    print("==========================================================================")
    def get_y_and_sem(grp):
        y = np.array([np.log(grp["S_AA"]), np.log(grp["S_BB"]), grp["extr_shoulder"], grp["slope_mid"]])
        s = np.array([grp["S_AA_sem"] / grp["S_AA"], grp["S_BB_sem"] / grp["S_BB"],
                      grp["extr_shoulder_sem"], grp["slope_mid_sem"]])
        return y, s

    def build_jacobian(cols_spec):
        J_rel = np.zeros((4, 4))
        J_rel_sem = np.zeros((4, 4))
        aux_sens = {}
        for j, (pname, klo, khi, x0, dx) in enumerate(cols_spec):
            ylo, slo = get_y_and_sem(g[klo])
            yhi, shi = get_y_and_sem(g[khi])
            J_rel[:, j] = ((yhi - ylo) / dx) * x0
            J_rel_sem[:, j] = (np.sqrt(shi ** 2 + slo ** 2) / dx) * x0
            dr_diff = (g[khi]["dr_BA"] - g[klo]["dr_BA"]) * (x0 / dx)
            dr_sem = np.sqrt(g[khi]["dr_BA_sem"] ** 2 + g[klo]["dr_BA_sem"] ** 2) * (x0 / dx)
            mr_diff = (np.log(g[khi]["msd_ratio_last"]) - np.log(g[klo]["msd_ratio_last"])) * (x0 / dx)
            aux_sens[pname] = {"d_drBA_dlnp": float(dr_diff), "sem": float(dr_sem), "d_lnMSD_dlnp": float(mr_diff)}
        sv = np.linalg.svd(J_rel, compute_uv=False)
        return J_rel, J_rel_sem, float(np.linalg.det(J_rel)), float(sv[0] / sv[-1]), aux_sens

    cols_off = [
        ("Ta_act", "jac_Ta_lo", "jac_Ta_hi", 1.5, 2.0),
        ("n_LEF", "jac_lef_lo", "jac_lef_hi", 12.0, 16.0),
        ("eps_scale", "jac_eps_lo", "jac_eps_hi", 1.0, 0.40),
        ("phi_conf", "jac_phi_lo", "jac_phi_hi", 0.18, 0.10),
    ]
    cols_on = [
        ("Ta_act", "wt_on_Ta_lo", "wt_on_Ta_hi", 1.5, 2.0),
        ("n_LEF", "wt_on_lef_lo", "wt_on_lef_hi", 12.0, 16.0),
        ("eps_scale", "wt_on_eps_lo", "wt_on_eps_hi", 1.0, 0.40),
        ("phi_conf", "wt_on_phi_lo", "wt_on_phi_hi", 0.18, 0.10),
    ]
    J_off, J_off_sem, det_off, cond_off, aux_off = build_jacobian(cols_off)
    J_on, J_on_sem, det_on, cond_on, aux_on = build_jacobian(cols_on)
    obs_labels = ["ln(S_AA)", "ln(S_BB)", "extr_shld", "slope_mid"]

    def emp_obs_matched_bd(cond):
        return np.array([np.log(sum100[cond]["S_AA_bin_pair"][0]), np.log(sum100[cond]["S_BB_bin_pair"][0]),
                         sum100[cond]["extr_shoulder_bd"][0], sum100[cond]["slope_mid_15_60"][0]])

    def emp_obs_chr19_bd(cond):
        return np.array([np.log(chr19[cond]["S_AA_bin_pair"]), np.log(chr19[cond]["S_BB_bin_pair"]),
                         chr19[cond]["bd_matched_slopes"]["extr_shoulder_bd"], chr19[cond]["bd_matched_slopes"]["slope_mid_15_60"]])

    def emp_obs_matched_logdist(cond):
        pA = np.array(ps100[cond]["P_AA_mean"])[m_bin]
        pB = np.array(ps100[cond]["P_BB_mean"])[m_bin]
        pAB = np.array(ps100[cond]["P_AB_mean"])[m_bin]
        pall = np.array(ps100[cond]["P_all_mean"])
        ms = (s_bp >= 0.3e6) & (s_bp <= 1.2e6)
        mm = (s_bp >= 1.5e6) & (s_bp <= 6.0e6)
        sl_sh = float(np.polyfit(np.log(s_bp[ms]), np.log(pall[ms]), 1)[0])
        sl_md = float(np.polyfit(np.log(s_bp[mm]), np.log(pall[mm]), 1)[0])
        return np.array([np.log(np.mean(pA / pAB)), np.log(np.mean(pB / pAB)), sl_sh - sl_md, sl_md])

    def emp_obs_50kb_peakdip(cond):
        pA = np.array(ps100[cond]["P_AA_mean"])[m_bin]
        pB = np.array(ps100[cond]["P_BB_mean"])[m_bin]
        pAB = np.array(ps100[cond]["P_AB_mean"])[m_bin]
        shs = []
        for ch in ("chr18", "chr19"):
            pp = np.array(hic["ps50_chr18_chr19"][ch][cond]["Pprime"])
            sk = np.array(hic["ps50_chr18_chr19"][ch][cond]["s_kb"])
            shs.append(np.max(pp[(sk >= 180) & (sk <= 350)]) - np.min(pp[(sk >= 700) & (sk <= 2200)]))
        mm = (s_bp >= 1.5e6) & (s_bp <= 6.5e6)
        sl_mid = float(np.polyfit(np.log(s_bp[mm]), np.log(np.array(ps100[cond]["P_all_mean"])[mm]), 1)[0])
        return np.array([np.log(np.mean(pA / pAB)), np.log(np.mean(pB / pAB)), float(np.mean(shs)), sl_mid])

    def run_inv_for_J(J_rel, J_rel_sem, base_key, Ta0_key, label_J):
        print(f"\n--- Inversions with {label_J} ---")
        lb_log = np.array([-2.3026, -2.3026, -0.5, -0.5])
        ub = np.array([0.0, 0.0, 0.5, 0.5])
        dy_pure_act, _ = get_y_and_sem(g[Ta0_key])
        dy_base, _ = get_y_and_sem(g[base_key])
        d_act_only = dy_pure_act - dy_base
        suites = [
            ("primary_matched_bd_100kb", emp_obs_matched_bd),
            ("sensitivity_chr19_matched_100kb", emp_obs_chr19_bd),
            ("sensitivity_matched_logdist_100kb", emp_obs_matched_logdist),
            ("sensitivity_50kb_peakdip", emp_obs_50kb_peakdip),
        ]
        all_out = {}
        for sname, obs_fn in suites:
            rng = np.random.default_rng(2026)
            y_wt = obs_fn("WT_24h")
            all_out[sname] = {}
            for trt in ("Oligo_24h", "Flavo_24h"):
                dy = obs_fn(trt) - y_wt
                dlnp = np.linalg.solve(J_rel, dy)
                res_c = lsq_linear(J_rel, dy, bounds=(lb_log, ub))
                res_act = lsq_linear(J_rel[:, :2], dy, bounds=([-2.3026, -2.3026], [0.0, 0.0]))
                pred = J_rel @ res_c.x
                resid = dy - pred
                mc = np.array([lsq_linear(J_rel + rng.normal(0.0, J_rel_sem), dy, bounds=(lb_log, ub)).x for _ in range(1000)])
                c_q16, c_med, c_q84 = np.percentile(mc, [16, 50, 84], axis=0)
                rn = float(np.linalg.norm(resid))
                dyn = float(np.linalg.norm(dy))
                print(f"  [{sname} | {trt}] ||r||/||dy||={100*rn/dyn:4.1f}% | "
                      f"obs={np.round(dy,3)} pred={np.round(pred,3)} | "
                      f"dlnEps={res_c.x[2]:+.3f} [{c_q16[2]:+.3f},{c_q84[2]:+.3f}], dlnPhi={res_c.x[3]:+.3f} [{c_q16[3]:+.3f},{c_q84[3]:+.3f}]")
                all_out[sname][trt] = {
                    "y_wt": y_wt.tolist(),
                    "dy_emp": dy.tolist(),
                    "dy_pred_constrained": pred.tolist(),
                    "resid_vec": resid.tolist(),
                    "unconstrained_dlnp": dlnp.tolist(),
                    "constrained_dlnp": res_c.x.tolist(),
                    "constrained_mc_median": c_med.tolist(),
                    "constrained_mc_ci68": [c_q16.tolist(), c_q84.tolist()],
                    "constrained_resid_norm": rn,
                    "unexplained_norm_frac": rn / dyn,
                    "act_only_resid_norm": float(np.linalg.norm(res_act.fun)),
                    "dy_norm": dyn,
                    "pure_Ta_zero_dy": d_act_only.tolist(),
                }
        return all_out

    inv_off = run_inv_for_J(J_off, J_off_sem, "jac_base", "jac_Ta_zero", f"Passive-OFF Calibrated Jacobian (n=4, cond={cond_off:.1f})")
    inv_on = run_inv_for_J(J_on, J_on_sem, "wt_on_base", "wt_on_Ta_zero", f"Forcing-ON Calibrated Jacobian (n=6, cond={cond_on:.1f})")

    # 5-parameter check with independent eps_AA and eps_BB around wt_on_base
    cols5 = [
        ("Ta_act", "wt_on_Ta_lo", "wt_on_Ta_hi", 1.5, 2.0),
        ("n_LEF", "wt_on_lef_lo", "wt_on_lef_hi", 12.0, 16.0),
        ("eps_AA", "wt_on_epsA_lo", "wt_on_epsA_hi", 1.0, 0.40),
        ("eps_BB", "wt_on_epsB_lo", "wt_on_epsB_hi", 1.0, 0.40),
        ("phi_conf", "wt_on_phi_lo", "wt_on_phi_hi", 0.18, 0.10),
    ]
    J5 = np.column_stack([((get_y_and_sem(g[khi])[0] - get_y_and_sem(g[klo])[0]) / dx) * x0 for _, klo, khi, x0, dx in cols5])
    lb5 = np.array([-2.3026, -2.3026, -0.5, -0.5, -0.5])
    ub5 = np.array([0.0, 0.0, 0.5, 0.5, 0.5])
    inv_5param = {}
    for sname, obs_fn in [("primary_matched_bd_100kb", emp_obs_matched_bd), ("sensitivity_chr19_matched_100kb", emp_obs_chr19_bd)]:
        y_wt = obs_fn("WT_24h")
        inv_5param[sname] = {}
        for trt in ("Oligo_24h", "Flavo_24h"):
            dy = obs_fn(trt) - y_wt
            res5 = lsq_linear(J5, dy, bounds=(lb5, ub5))
            pred5 = J5 @ res5.x
            rn5, dyn5 = float(np.linalg.norm(dy - pred5)), float(np.linalg.norm(dy))
            inv_5param[sname][trt] = {
                "dy_emp": dy.tolist(), "dy_pred": pred5.tolist(),
                "constrained_dlnp": res5.x.tolist(),
                "unexplained_norm_frac": rn5 / dyn5,
            }

    # Physiological-scale LEF (500 kb & 1 Mb, n_lefs=30) ON/OFF & 5-parameter (+lef_lambda) check
    r_l5_on, r_l5_off = g["wt_on_lef_lam5_Ta1.5"], g["wt_on_lef_lam5_Ta0.0"]
    f_l5, f_l5_s, _, _ = frac_and_sem(r_l5_on["S_comp"], r_l5_on["S_comp_sem"], r_l5_off["S_comp"], r_l5_off["S_comp_sem"])
    col_lam = (get_y_and_sem(g["wt_on_lef_lam10_Ta1.5"])[0] - get_y_and_sem(r_l5_on)[0]) / np.log(2.0)
    J5_lam = np.column_stack([J_on, col_lam])
    dy_ol = emp_obs_matched_bd("Oligo_24h") - emp_obs_matched_bd("WT_24h")
    res_l5 = lsq_linear(J5_lam, dy_ol, bounds=([-2.3026, -2.3026, -0.5, -0.5, -1.0], [0.0, 0.0, 0.5, 0.5, 1.0]))
    pred_l5 = J5_lam @ res_l5.x
    lef_scale_check = {
        "lam5_Ta1.5_S_comp": [r_l5_on["S_comp"], r_l5_on["S_comp_sem"]],
        "lam5_Ta0.0_S_comp": [r_l5_off["S_comp"], r_l5_off["S_comp_sem"]],
        "lam10_Ta1.5_S_comp": [g["wt_on_lef_lam10_Ta1.5"]["S_comp"], g["wt_on_lef_lam10_Ta1.5"]["S_comp_sem"]],
        "lam5_f_act": [f_l5, f_l5_s],
        "dobs_dln_lef_lambda": col_lam.tolist(),
        "oligo_5param_plus_lambda_pred": pred_l5.tolist(),
        "oligo_5param_plus_lambda_dlnp": res_l5.x.tolist(),
        "oligo_5param_plus_lambda_unexplained_frac": float(np.linalg.norm(dy_ol - pred_l5) / np.linalg.norm(dy_ol)),
    }

    # Direct nonlinear forward checks from wt_on_base
    y_on_base, _ = get_y_and_sem(g["wt_on_base"])
    fwd_checks = {}
    print("\n--- Direct Nonlinear Forward BD Checks vs wt_on_base ---")
    for fk in ("fwd_eps_drop_Ta1.5", "fwd_eps_drop_Ta0.15"):
        r = g[fk]
        yf, _ = get_y_and_sem(r)
        dy_nl = yf - y_on_base
        print(f"  {fk:20s}: SAA={r['S_AA']:.3f}({r['S_AA_sem']:.3f}) SBB={r['S_BB']:.3f}({r['S_BB_sem']:.3f}) "
              f"Sc={r['S_comp']:.3f}({r['S_comp_sem']:.3f}) | dy_nl={np.round(dy_nl, 4)}")
        fwd_checks[fk] = {
            "S_AA": r["S_AA"], "S_AA_sem": r["S_AA_sem"],
            "S_BB": r["S_BB"], "S_BB_sem": r["S_BB_sem"],
            "S_comp": r["S_comp"], "S_comp_sem": r["S_comp_sem"],
            "extr_shoulder": r["extr_shoulder"], "slope_mid": r["slope_mid"],
            "dy_nl_vs_wt_on_base": dy_nl.tolist(),
        }

    bin_prov = {}
    for cond in ("WT_24h", "Oligo_24h", "Flavo_24h", "WT_30h", "HU_30h"):
        pA = np.array(ps100[cond]["P_AA_mean"])[m_bin]
        pB = np.array(ps100[cond]["P_BB_mean"])[m_bin]
        pAB = np.array(ps100[cond]["P_AB_mean"])[m_bin]
        ld_A, ld_B = float(np.mean(pA / pAB)), float(np.mean(pB / pAB))
        pw_A, pw_A_s = sum100[cond]["S_AA_bin_pair"]
        pw_B, pw_B_s = sum100[cond]["S_BB_bin_pair"]
        pw_C, pw_C_s = sum100[cond]["S_comp_bin_pair"]
        bin_prov[cond] = {
            "pair_weighted": {"S_AA": pw_A, "S_AA_sem": pw_A_s, "S_BB": pw_B, "S_BB_sem": pw_B_s, "S_comp": pw_C, "S_comp_sem": pw_C_s},
            "log_dist_avg": {"S_AA": ld_A, "S_BB": ld_B, "S_comp": 0.5 * (ld_A + ld_B)},
        }

    # Convergence tables
    conv = {"hysteresis": {}, "hysteresis_forcing_on": {}, "hysteresis_forcing_on_lef": {}, "dt": {}, "run_length": {}, "size": {}, "r_contact": {}}
    for Ta in (0.0, 2.5):
        rm, rs = g[f"hyb_white_Ta{Ta:.1f}"], g[f"conv_hyst_seg_Ta{Ta:.1f}"]
        z = abs(rm["S_comp"] - rs["S_comp"]) / np.sqrt(rm["S_comp_sem"] ** 2 + rs["S_comp_sem"] ** 2)
        conv["hysteresis"][f"Ta{Ta:.1f}"] = {"mixed": [rm["S_comp"], rm["S_comp_sem"]], "seg": [rs["S_comp"], rs["S_comp_sem"]], "z": float(z)}
    for Ta in (0.0, 2.5):
        rm, rs = g[f"hyb_on_white_Ta{Ta:.1f}"], g[f"hyb_on_seg_Ta{Ta:.1f}"]
        z = abs(rm["S_comp"] - rs["S_comp"]) / np.sqrt(rm["S_comp_sem"] ** 2 + rs["S_comp_sem"] ** 2)
        conv["hysteresis_forcing_on"][f"Ta{Ta:.1f}"] = {"mixed": [rm["S_comp"], rm["S_comp_sem"]], "seg": [rs["S_comp"], rs["S_comp_sem"]], "z": float(z)}
    rb_s, rbo_s = g["wt_on_seg_base"], g["wt_on_seg_both_off"]
    f_wseg, f_wseg_s, _, _ = frac_and_sem(rb_s["S_comp"], rb_s["S_comp_sem"], rbo_s["S_comp"], rbo_s["S_comp_sem"])
    conv["hysteresis_forcing_on_lef"] = {
        "base_seg": [rb_s["S_comp"], rb_s["S_comp_sem"]],
        "both_off_seg": [rbo_s["S_comp"], rbo_s["S_comp_sem"]],
        "f_act_combined_seg": [f_wseg, f_wseg_s],
    }
    for dt_v in (0.004, 0.002, 0.001):
        r = g[f"conv_dt{dt_v}"]
        conv["dt"][str(dt_v)] = {"S_AA": r["S_AA"], "S_BB": r["S_BB"], "S_comp": r["S_comp"], "S_comp_sem": r["S_comp_sem"]}
    for lb, k in [("T05 (130 tau_B)", "conv_len_T05"), ("T10 (260 tau_B)", "conv_dt0.004"), ("T20 (520 tau_B)", "conv_len_T20")]:
        r = g[k]
        conv["run_length"][lb] = {"S_AA": r["S_AA"], "S_BB": r["S_BB"], "S_comp": r["S_comp"], "S_comp_sem": r["S_comp_sem"]}
    for rlab, k0, k2 in [("N291_200kb", "conv_size_N291_200kb_Ta0.0", "conv_size_N291_200kb_Ta2.5"),
                         ("N583_100kb", "hyb_white_Ta0.0", "hyb_white_Ta2.5"),
                         ("N1163_50kb", "conv_size_N1163_50kb_Ta0.0", "conv_size_N1163_50kb_Ta2.5")]:
        r0, r2 = g[k0], g[k2]
        fa, fas, _, _ = frac_and_sem(r2["S_comp"], r2["S_comp_sem"], r0["S_comp"], r0["S_comp_sem"])
        conv["size"][rlab] = {"Ta0": [r0["S_comp"], r0["S_comp_sem"]], "Ta2.5": [r2["S_comp"], r2["S_comp_sem"]], "f_act": [fa, fas]}
    for rc, k0, k2 in [(1.8, "conv_rc1.8_Ta0.0", "conv_rc1.8_Ta2.5"),
                       (2.0, "hyb_white_Ta0.0", "hyb_white_Ta2.5"),
                       (2.4, "conv_rc2.4_Ta0.0", "conv_rc2.4_Ta2.5")]:
        r0, r2 = g[k0], g[k2]
        fa, fas, _, _ = frac_and_sem(r2["S_comp"], r2["S_comp_sem"], r0["S_comp"], r0["S_comp_sem"])
        conv["r_contact"][str(rc)] = {"Ta0": [r0["S_comp"], r0["S_comp_sem"]], "Ta2.5": [r2["S_comp"], r2["S_comp_sem"]], "f_act": [fa, fas]}

    summary_out = {
        "empirical_persistence_fractions": persistence,
        "decomp_white_passive_off_cal": decomp_white,
        "decomp_aoup_passive_off_cal": decomp_aoup,
        "decomp_white_forcing_on_cal": decomp_on_white,
        "decomp_wt_lef_forcing_on_cal": wt_on_decomp,
        "controls": controls,
        "xl_reversibility_toy_model": xl_table,
        "xl_matched_did": {
            "koff0_vs_koff0.5": {"did": float(did_0_vs_05), "sem": did_0_vs_05_sem, "z": float(did_0_vs_05 / did_0_vs_05_sem)},
            "koff0_vs_no_xl_matched": {"did": float(did_0_vs_none), "sem": did_0_vs_none_sem, "z": float(did_0_vs_none / did_0_vs_none_sem)},
        },
        "xl_hysteresis": xl_hyst,
        "lef_sweep": lef_table,
        "jacobian_3D_BD_passive_off_cal": {
            "obs_labels": obs_labels, "param_labels": [c[0] for c in cols_off],
            "J_rel": J_off.tolist(), "J_rel_sem": J_off_sem.tolist(),
            "det": det_off, "cond": cond_off, "aux_sens": aux_off,
        },
        "jacobian_3D_BD_forcing_on_cal": {
            "obs_labels": obs_labels, "param_labels": [c[0] for c in cols_on],
            "J_rel": J_on.tolist(), "J_rel_sem": J_on_sem.tolist(),
            "det": det_on, "cond": cond_on, "aux_sens": aux_on,
        },
        "gse98119_inversions_passive_off_cal": inv_off,
        "gse98119_inversions_forcing_on_cal": inv_on,
        "gse98119_inversions_5param_separate_eps": {"param_labels": [c[0] for c in cols5], "J5": J5.tolist(), "fits": inv_5param},
        "physiological_lef_scale_check": lef_scale_check,
        "nonlinear_forward_checks": fwd_checks,
        "binary_compartment_provenance": bin_prov,
        "convergence": conv,
    }
    out_path = os.path.join(base_dir, "final_summary_tables.json")
    with open(out_path, "w") as f:
        json.dump(summary_out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
