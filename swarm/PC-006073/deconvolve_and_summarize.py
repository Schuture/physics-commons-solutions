#!/usr/bin/env python3
"""
Combines Pillar 1 (GSE98119 mouse activated B-cell Hi-C re-analysis),
Pillar 2 (exact analytical hybrid active-passive theory & RPA Jacobian), and
Pillar 3 (converged 3D C++ Brownian Dynamics on real chr19 A/B sequence)
to compute exact active vs. equilibrium decompositions, the Mahajan-vs-Rautu
cross-link reversibility crossover, the nonlinear 4x4 BD Jacobian & GSE98119
inversion, and all convergence/hysteresis verification tables.
"""
import json
import numpy as np


def main():
    with open("submission/PC-006073/gse98119_summary.json") as f:
        hic = json.load(f)
    with open("submission/PC-006073/analytical_results.json") as f:
        ana = json.load(f)
    with open("submission/PC-006073/bd_campaign_results.json") as f:
        bd = json.load(f)

    g = bd["groups"]
    cal = bd["calibrated_params"]

    print("==========================================================================")
    print("  1. CORE PC-006073 DECOMPOSITION: ACTIVE ON vs OFF AT FIXED (eps, phi)")
    print("==========================================================================")
    base0 = g["hyb_white_Ta0.0"]
    print(f"Calibrated passive baseline (Ta=0, eps_AA={cal['eps_AA']}, eps_BB={cal['eps_BB']}, phi={cal['phi']}):")
    print(f"  S_AA={base0['S_AA']:.3f}+/-{base0['S_AA_sem']:.3f}, "
          f"S_BB={base0['S_BB']:.3f}+/-{base0['S_BB_sem']:.3f}, "
          f"S_comp={base0['S_comp']:.3f}+/-{base0['S_comp_sem']:.3f}, "
          f"dr_BA={base0['dr_BA']:+.3f}+/-{base0['dr_BA_sem']:.3f}, "
          f"MSD_A/B={base0['msd_ratio_last']:.3f}")

    def frac_and_sem(val, sem, v0, s0):
        fval = (val - v0) / val
        fsem = np.sqrt((s0 / val) ** 2 + (v0 * sem / (val ** 2)) ** 2)
        fex = (val - v0) / (val - 1.0)
        fex_sem = np.sqrt((s0 / (val - 1.0)) ** 2 + ((v0 - 1.0) * sem / ((val - 1.0) ** 2)) ** 2)
        return float(fval), float(fsem), float(fex), float(fex_sem)

    decomp_white = []
    print("\n--- White-noise active forcing sweep (tau_a = 0, fixed eps & phi) ---")
    print("  Ta   |  S_AA +/- sem   |  S_BB +/- sem   | S_comp +/- sem  | f_act(S_comp)   | f_ex(S_comp-1)  | f_act(S_AA)   | f_act(S_BB)   | dr_BA  | MSD_A/B")
    for Ta in (0.0, 0.5, 1.0, 1.5, 2.5, 5.0, 8.0):
        k = f"hyb_white_Ta{Ta:.1f}"
        if k not in g:
            continue
        r = g[k]
        fc, fcs, fce, fces = frac_and_sem(r["S_comp"], r["S_comp_sem"], base0["S_comp"], base0["S_comp_sem"])
        fa, fas, _, _ = frac_and_sem(r["S_AA"], r["S_AA_sem"], base0["S_AA"], base0["S_AA_sem"])
        fb, fbs, _, _ = frac_and_sem(r["S_BB"], r["S_BB_sem"], base0["S_BB"], base0["S_BB_sem"])
        print(f"  {Ta:4.1f} | {r['S_AA']:6.3f} +/- {r['S_AA_sem']:.3f} | {r['S_BB']:6.3f} +/- {r['S_BB_sem']:.3f} | "
              f"{r['S_comp']:6.3f} +/- {r['S_comp_sem']:.3f} | {100*fc:+5.1f}% +/- {100*fcs:4.1f}% | "
              f"{100*fce:+5.1f}% +/- {100*fces:4.1f}% | {100*fa:+5.1f}% +/- {100*fas:4.1f}% | "
              f"{100*fb:+5.1f}% +/- {100*fbs:4.1f}% | {r['dr_BA']:+6.3f} | {r['msd_ratio_last']:6.3f}")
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

    print("\n--- Colored AOUP active forcing (finite tau_a, fixed eps & phi) ---")
    decomp_aoup = []
    for Ta in (1.5, 3.0):
        for tau in (0.0, 0.5, 2.0, 8.0):
            k = f"hyb_white_Ta{Ta:.1f}" if tau == 0.0 else f"hyb_aoup_Ta{Ta:.1f}_tau{tau:.1f}"
            if k not in g:
                continue
            r = g[k]
            fc, fcs, fce, fces = frac_and_sem(r["S_comp"], r["S_comp_sem"], base0["S_comp"], base0["S_comp_sem"])
            print(f"  Ta={Ta:3.1f}, tau_a={tau:3.1f} | S_AA={r['S_AA']:.3f}+/-{r['S_AA_sem']:.3f} "
                  f"| S_BB={r['S_BB']:.3f}+/-{r['S_BB_sem']:.3f} | S_comp={r['S_comp']:.3f}+/-{r['S_comp_sem']:.3f} "
                  f"| f_act={100*fc:+5.1f}%+/-{100*fcs:4.1f}% (f_ex={100*fce:+5.1f}%) | dr_BA={r['dr_BA']:+.3f} | MSD_A/B={r['msd_ratio_last']:.3f}")
            decomp_aoup.append({
                "Ta": Ta, "tau_a": tau, "S_AA": r["S_AA"], "S_AA_sem": r["S_AA_sem"],
                "S_BB": r["S_BB"], "S_BB_sem": r["S_BB_sem"],
                "S_comp": r["S_comp"], "S_comp_sem": r["S_comp_sem"],
                "f_act_Scomp": fc, "f_act_Scomp_sem": fcs, "f_act_excess": fce,
                "dr_BA": r["dr_BA"], "msd_ratio": r["msd_ratio_last"],
            })

    print("\n--- Purely active (eps=0), Symmetric passive, and B-only passive controls ---")
    controls = {}
    for pref, label in [("pure_act", "Pure active (eps=0)"), ("sym_hyb", "Symmetric passive"), ("Bonly_hyb", "B-only passive")]:
        print(f"  [{label}]")
        controls[pref] = []
        for Ta in (0.0, 1.0, 1.5, 2.5, 5.0, 8.0):
            k = f"{pref}_Ta{Ta:.1f}"
            if k not in g:
                continue
            r = g[k]
            print(f"    Ta={Ta:3.1f} | S_AA={r['S_AA']:.3f}+/-{r['S_AA_sem']:.3f} | S_BB={r['S_BB']:.3f}+/-{r['S_BB_sem']:.3f} "
                  f"| S_comp={r['S_comp']:.3f}+/-{r['S_comp_sem']:.3f} | dr_BA={r['dr_BA']:+.3f} | MSD_A/B={r['msd_ratio_last']:.3f}")
            controls[pref].append({"Ta": Ta, "S_AA": r["S_AA"], "S_AA_sem": r["S_AA_sem"],
                                   "S_BB": r["S_BB"], "S_BB_sem": r["S_BB_sem"],
                                   "S_comp": r["S_comp"], "S_comp_sem": r["S_comp_sem"], "dr_BA": r["dr_BA"]})

    print("\n==========================================================================")
    print("  2. CROSS-LINK REVERSIBILITY CROSSOVER (MAHAJAN 2022 vs RAUTU 2026)")
    print("==========================================================================")
    from scipy.stats import t as t_dist
    xl_table = []
    for koff in (0.0, 0.005, 0.02, 0.1, 0.5):
        k0 = f"xl_koff{koff:.3f}_Ta0.0"
        k3 = f"xl_koff{koff:.3f}_Ta3.0"
        if k0 not in g or k3 not in g:
            continue
        r0, r3 = g[k0], g[k3]
        dS = r3["S_comp"] - r0["S_comp"]
        dS_sem = float(np.sqrt(r3["S_comp_sem"] ** 2 + r0["S_comp_sem"] ** 2))
        z_stat = float(dS / max(1e-12, dS_sem))
        # Welch-Satterthwaite df and two-sided p-value from group SEMs & n_reps
        n0, n3 = r0["n_reps"], r3["n_reps"]
        v0, v3 = r0["S_comp_sem"] ** 2, r3["S_comp_sem"] ** 2
        df_w = ((v0 + v3) ** 2) / max(1e-18, (v0 ** 2) / max(1, n0 - 1) + (v3 ** 2) / max(1, n3 - 1))
        p_val = float(2.0 * t_dist.sf(abs(z_stat), df_w))
        rel = 100.0 * dS / r0["S_comp"]
        print(f"  k_off={koff:5.3f} (n={n0},{n3}) | Pass(Ta=0): S_comp={r0['S_comp']:.3f}+/-{r0['S_comp_sem']:.3f} (S_BB={r0['S_BB']:.3f}, xl={100*r0['xl_frac']:4.1f}%) "
              f"| Act(Ta=3): S_comp={r3['S_comp']:.3f}+/-{r3['S_comp_sem']:.3f} (S_BB={r3['S_BB']:.3f}, xl={100*r3['xl_frac']:4.1f}%) "
              f"| dS={dS:+.3f}+/-{dS_sem:.3f} ({rel:+5.1f}%, t={z_stat:+.2f}, p={p_val:.4f})")
        xl_table.append({
            "k_off": koff, "n_pass": n0, "n_act": n3,
            "S_pass": r0["S_comp"], "S_pass_sem": r0["S_comp_sem"],
            "S_BB_pass": r0["S_BB"], "xl_frac_pass": r0["xl_frac"],
            "S_act": r3["S_comp"], "S_act_sem": r3["S_comp_sem"],
            "S_BB_act": r3["S_BB"], "xl_frac_act": r3["xl_frac"],
            "dS": float(dS), "dS_sem": dS_sem, "rel_pct": float(rel),
            "welch_t": z_stat, "welch_df": float(df_w), "welch_p": p_val,
        })
    xl_hyst = {}
    for koff in (0.0, 0.5):
        ks = f"xl_seg_koff{koff:.3f}_Ta0.0"
        km = f"xl_koff{koff:.3f}_Ta0.0"
        if ks in g and km in g:
            diff = g[ks]["S_comp"] - g[km]["S_comp"]
            csem = float(np.sqrt(g[ks]["S_comp_sem"] ** 2 + g[km]["S_comp_sem"] ** 2))
            z_h = float(diff / max(1e-12, csem))
            print(f"  Hysteresis check k_off={koff:.3f} (Ta=0, n={g[km]['n_reps']},{g[ks]['n_reps']}): "
                  f"mixed S_comp={g[km]['S_comp']:.3f}+/-{g[km]['S_comp_sem']:.3f} "
                  f"vs pre-segregated S_comp={g[ks]['S_comp']:.3f}+/-{g[ks]['S_comp_sem']:.3f} "
                  f"(gap={diff:+.3f}, {z_h:.2f} sigma)")
            xl_hyst[str(koff)] = {
                "n_mixed": g[km]["n_reps"], "n_seg": g[ks]["n_reps"],
                "mixed": [g[km]["S_comp"], g[km]["S_comp_sem"]],
                "segregated": [g[ks]["S_comp"], g[ks]["S_comp_sem"]],
                "gap": float(diff), "z": z_h,
            }

    print("\n==========================================================================")
    print("  3. COHESIN LOOP EXTRUSION ANTAGONISM (GUARDRAIL #2)")
    print("==========================================================================")
    lef_table = []
    for nlef, k in [(0, "jac_lef_zero"), (4, "jac_lef_lo"), (12, "jac_base"), (20, "jac_lef_hi"), (28, "jac_lef_28")]:
        if k not in g:
            continue
        r = g[k]
        print(f"  n_LEF={nlef:2d} | S_AA={r['S_AA']:.3f}+/-{r['S_AA_sem']:.3f} | S_BB={r['S_BB']:.3f}+/-{r['S_BB_sem']:.3f} "
              f"| S_comp={r['S_comp']:.3f}+/-{r['S_comp_sem']:.3f} | extr_shoulder={r['extr_shoulder']:+.3f}+/-{r['extr_shoulder_sem']:.3f} "
              f"| slope_mid={r['slope_mid']:+.3f}")
        lef_table.append({"n_LEF": nlef, "S_AA": r["S_AA"], "S_AA_sem": r["S_AA_sem"],
                          "S_BB": r["S_BB"], "S_BB_sem": r["S_BB_sem"],
                          "S_comp": r["S_comp"], "S_comp_sem": r["S_comp_sem"],
                          "extr_shoulder": r["extr_shoulder"], "extr_shoulder_sem": r["extr_shoulder_sem"],
                          "slope_mid": r["slope_mid"]})

    print("\n==========================================================================")
    print("  4. NONLINEAR 4x4 SENSITIVITY JACOBIAN (3D BD) & GSE98119 INVERSION")
    print("==========================================================================")
    def get_y_and_sem(grp):
        y = np.array([np.log(grp["S_AA"]), np.log(grp["S_BB"]), grp["extr_shoulder"], grp["slope_mid"]])
        s = np.array([grp["S_AA_sem"] / grp["S_AA"], grp["S_BB_sem"] / grp["S_BB"],
                      grp["extr_shoulder_sem"], grp["slope_mid_sem"]])
        return y, s

    cols = [
        ("Ta_act", "jac_Ta_lo", "jac_Ta_hi", 1.5, 2.0),
        ("n_LEF", "jac_lef_lo", "jac_lef_hi", 12.0, 16.0),
        ("eps_scale", "jac_eps_lo", "jac_eps_hi", 1.0, 0.40),
        ("phi_conf", "jac_phi_lo", "jac_phi_hi", 0.18, 0.10),
    ]
    J_raw = np.zeros((4, 4))
    J_raw_sem = np.zeros((4, 4))
    J_rel = np.zeros((4, 4))
    J_rel_sem = np.zeros((4, 4))
    for j, (pname, klo, khi, x0, dx) in enumerate(cols):
        ylo, slo = get_y_and_sem(g[klo])
        yhi, shi = get_y_and_sem(g[khi])
        J_raw[:, j] = (yhi - ylo) / dx
        J_raw_sem[:, j] = np.sqrt(shi ** 2 + slo ** 2) / dx
        J_rel[:, j] = J_raw[:, j] * x0
        J_rel_sem[:, j] = J_raw_sem[:, j] * x0

    sv = np.linalg.svd(J_rel, compute_uv=False)
    det_J = float(np.linalg.det(J_rel))
    cond_J = float(sv[0] / sv[-1])
    print(f"  3D BD 4x4 Elasticity Jacobian J_rel = d(obs)/d(ln param): det={det_J:+.4e}, cond={cond_J:.2f}")
    obs_labels = ["ln(S_AA)", "ln(S_BB)", "extr_shld", "slope_mid"]
    print("              " + "  ".join(f"{c[0]:>14s}" for c in cols))
    for i, ol in enumerate(obs_labels):
        print(f"  {ol:10s}  " + "  ".join(f"{J_rel[i,j]:+6.3f}+/-{J_rel_sem[i,j]:.3f}" for j in range(4)))

    print("\n  Auxiliary distinguishing observables (dr_BA and MSD_A/B) across orthogonal perturbations:")
    aux_sens = {}
    for pname, klo, khi, x0, dx in cols:
        dr_diff = (g[khi]["dr_BA"] - g[klo]["dr_BA"]) * (x0 / dx)
        dr_sem = np.sqrt(g[khi]["dr_BA_sem"] ** 2 + g[klo]["dr_BA_sem"] ** 2) * (x0 / dx)
        mr_diff = (np.log(g[khi]["msd_ratio_last"]) - np.log(g[klo]["msd_ratio_last"])) * (x0 / dx)
        print(f"    {pname:10s}: d(dr_BA)/d(ln p) = {dr_diff:+.3f} +/- {dr_sem:.3f} | d ln(MSD_A/B)/d(ln p) = {mr_diff:+.3f}")
        aux_sens[pname] = {"d_drBA_dlnp": float(dr_diff), "sem": float(dr_sem), "d_lnMSD_dlnp": float(mr_diff)}

    # Empirical GSE98119 observable shifts & both unconstrained and physically-constrained inversion
    # Report BOTH:
    #   (A) PRIMARY matched-functional observables: exact chromatin_bd.cpp definitions on 100 kb KR
    #       (pair-weighted binary S_AA/S_BB, integer-bin slope[0.3..1.2 Mb] - slope[1.5..6.0 Mb], slope[1.5..6.0 Mb])
    #   (B) Sensitivity 1: log-distance-binned 100 kb P_all(s) slope[0.3..1.2 Mb] - slope[1.5..6.0 Mb]
    #   (C) Sensitivity 2: 50 kb local P'(s) 230 kb cohesin peak-minus-dip (addresses 2.5 Mb vs 230 kb LEF scale)
    from scipy.optimize import lsq_linear
    ps100 = hic["res100_KR_19chr"]["ps_agg"]
    sum100 = hic["res100_KR_19chr"]["summary"]
    s_bp = np.array(ps100["WT_24h"]["s_bp"])
    m_bin = s_bp >= 1e6

    def emp_obs_matched_bd(cond):
        """Exact mathematical functional matching chromatin_bd.cpp (pair-weighted binary S_AA/S_BB + integer-bin 3..12 vs 15..60 slopes)."""
        sAA = sum100[cond]["S_AA_bin_pair"][0]
        sBB = sum100[cond]["S_BB_bin_pair"][0]
        extr = sum100[cond]["extr_shoulder_bd"][0]
        sl_mid = sum100[cond]["slope_mid_15_60"][0]
        return np.array([np.log(sAA), np.log(sBB), extr, sl_mid])

    def emp_obs_matched_logdist(cond):
        """Log-distance-binned 100 kb P_all(s) matched [0.3..1.2 Mb] - [1.5..6.0 Mb] shoulder + log-dist binary S_AA/S_BB."""
        pA = np.array(ps100[cond]["P_AA_mean"])[m_bin]
        pB = np.array(ps100[cond]["P_BB_mean"])[m_bin]
        pAB = np.array(ps100[cond]["P_AB_mean"])[m_bin]
        sAA = float(np.mean(pA / pAB))
        sBB = float(np.mean(pB / pAB))
        pall = np.array(ps100[cond]["P_all_mean"])
        ms = (s_bp >= 0.3e6) & (s_bp <= 1.2e6)
        mm = (s_bp >= 1.5e6) & (s_bp <= 6.0e6)
        sl_sh = float(np.polyfit(np.log(s_bp[ms]), np.log(pall[ms]), 1)[0])
        sl_md = float(np.polyfit(np.log(s_bp[mm]), np.log(pall[mm]), 1)[0])
        return np.array([np.log(sAA), np.log(sBB), sl_sh - sl_md, sl_md])

    def emp_obs_50kb_peakdip(cond):
        """50 kb fine-scale 230 kb cohesin peak-minus-dip sensitivity check (log-dist binary S_AA/S_BB)."""
        pA = np.array(ps100[cond]["P_AA_mean"])[m_bin]
        pB = np.array(ps100[cond]["P_BB_mean"])[m_bin]
        pAB = np.array(ps100[cond]["P_AB_mean"])[m_bin]
        sAA = float(np.mean(pA / pAB))
        sBB = float(np.mean(pB / pAB))
        shs = []
        for ch in ("chr18", "chr19"):
            pp = np.array(hic["ps50_chr18_chr19"][ch][cond]["Pprime"])
            sk = np.array(hic["ps50_chr18_chr19"][ch][cond]["s_kb"])
            pk = np.max(pp[(sk >= 180) & (sk <= 350)])
            dp = np.min(pp[(sk >= 700) & (sk <= 2200)])
            shs.append(pk - dp)
        extr = float(np.mean(shs))
        mm = (s_bp >= 1.5e6) & (s_bp <= 6.5e6)
        sl_mid = float(np.polyfit(np.log(s_bp[mm]), np.log(np.array(ps100[cond]["P_all_mean"])[mm]), 1)[0])
        return np.array([np.log(sAA), np.log(sBB), extr, sl_mid])

    def run_inversion_suite(obs_fn, suite_label):
        y_wt = obs_fn("WT_24h")
        out_inv = {}
        rng = np.random.default_rng(2026)
        # True log bounds for up to 90% loss (ln(0.1) = -2.3026); also check [-1.0, 0.0] fractional bound
        lb_log = np.array([-2.3026, -2.3026, -0.5, -0.5])
        lb_lin = np.array([-1.0, -1.0, -0.5, -0.5])
        ub = np.array([0.0, 0.0, 0.5, 0.5])
        w = np.array([1.0, 1.0, 1.0, 1.0])
        print(f"\n  === GSE98119 4x4 Deconvolution [{suite_label}] ===")
        for trt in ("Oligo_24h", "Flavo_24h"):
            dy = obs_fn(trt) - y_wt
            dlnp = np.linalg.solve(J_rel, dy)
            res_c = lsq_linear(J_rel * w[:, None], dy * w, bounds=(lb_log, ub))
            res_lin = lsq_linear(J_rel * w[:, None], dy * w, bounds=(lb_lin, ub))
            res_act_only = lsq_linear(J_rel[:, :2] * w[:, None], dy * w, bounds=([-2.3026, -2.3026], [0.0, 0.0]))
            mc_c = []
            for _ in range(1000):
                Jm = J_rel + rng.normal(0.0, J_rel_sem)
                mc_c.append(lsq_linear(Jm * w[:, None], dy * w, bounds=(lb_log, ub)).x)
            mc_c = np.array(mc_c)
            c_med = np.median(mc_c, axis=0)
            c_q16 = np.percentile(mc_c, 16, axis=0)
            c_q84 = np.percentile(mc_c, 84, axis=0)
            dy_pure_act, _ = get_y_and_sem(g["jac_Ta_zero"])
            dy_base, _ = get_y_and_sem(g["jac_base"])
            d_act_only = dy_pure_act - dy_base
            print(f"  [{trt} vs WT_24h] dy = [dlnS_AA={dy[0]:+.4f}, dlnS_BB={dy[1]:+.4f}, dExtr={dy[2]:+.4f}, dSlopeMid={dy[3]:+.4f}]")
            print(f"    Unconstrained J^-1 dy: dlnTa={dlnp[0]:+.3f}, dlnLEF={dlnp[1]:+.3f}, dlnEps={dlnp[2]:+.3f}, dlnPhi={dlnp[3]:+.3f}")
            print(f"    Constrained (lb=-2.303, 90% loss): ||r||={np.linalg.norm(res_c.fun):.4f} "
                  f"(||r_act||={np.linalg.norm(res_act_only.fun):.4f}, ||dy||={np.linalg.norm(dy):.4f}; "
                  f"max_diff vs lb=-1.0: {np.max(np.abs(res_c.x - res_lin.x)):.2e})")
            for j, c in enumerate(cols):
                print(f"      d(ln {c[0]:9s}) = {res_c.x[j]:+6.3f} (MC med {c_med[j]:+6.3f}, 68% CI [{c_q16[j]:+6.3f}, {c_q84[j]:+6.3f}])")
            out_inv[trt] = {
                "y_wt": y_wt.tolist(),
                "dy_emp": dy.tolist(),
                "unconstrained_dlnp": dlnp.tolist(),
                "constrained_dlnp": res_c.x.tolist(),
                "constrained_dlnp_lb1": res_lin.x.tolist(),
                "constrained_mc_median": c_med.tolist(),
                "constrained_mc_ci68": [c_q16.tolist(), c_q84.tolist()],
                "constrained_resid_norm": float(np.linalg.norm(res_c.fun)),
                "act_only_resid_norm": float(np.linalg.norm(res_act_only.fun)),
                "dy_norm": float(np.linalg.norm(dy)),
                "pure_Ta_zero_dy": d_act_only.tolist(),
            }
        return out_inv

    inversions = {
        "primary_matched_bd_100kb": run_inversion_suite(emp_obs_matched_bd, "PRIMARY: Exact BD-Matched 100kb Functional"),
        "sensitivity_matched_logdist_100kb": run_inversion_suite(emp_obs_matched_logdist, "Sensitivity 1: Log-Dist 100kb Matched [0.3-1.2 vs 1.5-6.0 Mb]"),
        "sensitivity_50kb_peakdip": run_inversion_suite(emp_obs_50kb_peakdip, "Sensitivity 2: 50kb Cohesin 230kb Peak-minus-Dip"),
    }

    print("\n  Binary compartment provenance summary (pair-weighted vs log-distance-averaged, 19 autosomes):")
    bin_prov = {}
    for cond in ("WT_24h", "Oligo_24h", "Flavo_24h", "WT_30h", "HU_30h"):
        pA = np.array(ps100[cond]["P_AA_mean"])[m_bin]
        pB = np.array(ps100[cond]["P_BB_mean"])[m_bin]
        pAB = np.array(ps100[cond]["P_AB_mean"])[m_bin]
        ld_A, ld_B = float(np.mean(pA / pAB)), float(np.mean(pB / pAB))
        ld_C = 0.5 * (ld_A + ld_B)
        pw_A, pw_A_s = sum100[cond]["S_AA_bin_pair"]
        pw_B, pw_B_s = sum100[cond]["S_BB_bin_pair"]
        pw_C, pw_C_s = sum100[cond]["S_comp_bin_pair"]
        print(f"    {cond:10s} | pair-weighted: S_comp={pw_C:.3f}+/-{pw_C_s:.3f} (AA={pw_A:.3f}, BB={pw_B:.3f}) "
              f"| log-dist-avg: S_comp={ld_C:.3f} (AA={ld_A:.3f}, BB={ld_B:.3f})")
        bin_prov[cond] = {
            "pair_weighted": {"S_AA": pw_A, "S_AA_sem": pw_A_s, "S_BB": pw_B, "S_BB_sem": pw_B_s, "S_comp": pw_C, "S_comp_sem": pw_C_s},
            "log_dist_avg": {"S_AA": ld_A, "S_BB": ld_B, "S_comp": ld_C},
        }

    print("\n==========================================================================")
    print("  5. CONVERGENCE & HYSTERESIS VERIFICATION TABLES (GUARDRAIL #3)")
    print("==========================================================================")
    conv = {}
    print("--- 5a. Hysteresis: Mixed vs Pre-Segregated Initial States ---")
    conv["hysteresis"] = {}
    for Ta in (0.0, 2.5):
        rm = g[f"hyb_white_Ta{Ta:.1f}"]
        rs = g[f"conv_hyst_seg_Ta{Ta:.1f}"]
        diff = abs(rm["S_comp"] - rs["S_comp"])
        comb_sem = np.sqrt(rm["S_comp_sem"] ** 2 + rs["S_comp_sem"] ** 2)
        z = diff / max(1e-9, comb_sem)
        print(f"  Ta={Ta:.1f} | mixed S_comp={rm['S_comp']:.3f}+/-{rm['S_comp_sem']:.3f} (S_AA={rm['S_AA']:.3f}, S_BB={rm['S_BB']:.3f}) "
              f"| seg S_comp={rs['S_comp']:.3f}+/-{rs['S_comp_sem']:.3f} (S_AA={rs['S_AA']:.3f}, S_BB={rs['S_BB']:.3f}) | |diff|={diff:.3f} ({z:.2f} sigma)")
        conv["hysteresis"][f"Ta{Ta:.1f}"] = {"mixed": [rm["S_comp"], rm["S_comp_sem"]], "seg": [rs["S_comp"], rs["S_comp_sem"]], "z": float(z)}

    print("--- 5b. Timestep Convergence (dt = 0.004, 0.002, 0.001 at matched T=260 tau_B) ---")
    conv["dt"] = {}
    for dt_v in (0.004, 0.002, 0.001):
        r = g[f"conv_dt{dt_v}"]
        print(f"  dt={dt_v:.4f} | S_AA={r['S_AA']:.3f}+/-{r['S_AA_sem']:.3f} | S_BB={r['S_BB']:.3f}+/-{r['S_BB_sem']:.3f} | S_comp={r['S_comp']:.3f}+/-{r['S_comp_sem']:.3f}")
        conv["dt"][str(dt_v)] = {"S_AA": r["S_AA"], "S_BB": r["S_BB"], "S_comp": r["S_comp"], "S_comp_sem": r["S_comp_sem"]}

    print("--- 5c. Run-Length Convergence (T05=130, T10=260, T20=520 tau_B) ---")
    conv["run_length"] = {}
    for lb, k in [("T05 (130 tau_B)", "conv_len_T05"), ("T10 (260 tau_B)", "conv_dt0.004"), ("T20 (520 tau_B)", "conv_len_T20")]:
        r = g[k]
        print(f"  {lb:16s} | S_AA={r['S_AA']:.3f}+/-{r['S_AA_sem']:.3f} | S_BB={r['S_BB']:.3f}+/-{r['S_BB_sem']:.3f} | S_comp={r['S_comp']:.3f}+/-{r['S_comp_sem']:.3f}")
        conv["run_length"][lb] = {"S_AA": r["S_AA"], "S_BB": r["S_BB"], "S_comp": r["S_comp"], "S_comp_sem": r["S_comp_sem"]}

    print("--- 5d. System-Size / Resolution Convergence (N=291, 583, 1163 [1 size beyond!]) ---")
    conv["size"] = {}
    for rlab, k0, k2 in [
        ("N291_200kb", "conv_size_N291_200kb_Ta0.0", "conv_size_N291_200kb_Ta2.5"),
        ("N583_100kb", "hyb_white_Ta0.0", "hyb_white_Ta2.5"),
        ("N1163_50kb", "conv_size_N1163_50kb_Ta0.0", "conv_size_N1163_50kb_Ta2.5"),
    ]:
        r0, r2 = g[k0], g[k2]
        fa, fas, _, _ = frac_and_sem(r2["S_comp"], r2["S_comp_sem"], r0["S_comp"], r0["S_comp_sem"])
        print(f"  {rlab:11s} | Ta=0: S_comp={r0['S_comp']:.3f}+/-{r0['S_comp_sem']:.3f} "
              f"| Ta=2.5: S_comp={r2['S_comp']:.3f}+/-{r2['S_comp_sem']:.3f} | f_act={100*fa:+5.1f}%+/-{100*fas:4.1f}%")
        conv["size"][rlab] = {"Ta0": [r0["S_comp"], r0["S_comp_sem"]], "Ta2.5": [r2["S_comp"], r2["S_comp_sem"]], "f_act": [fa, fas]}

    print("--- 5e. Contact Cutoff Sensitivity (r_contact = 1.8, 2.0, 2.4) ---")
    conv["r_contact"] = {}
    for rc, k0, k2 in [
        (1.8, "conv_rc1.8_Ta0.0", "conv_rc1.8_Ta2.5"),
        (2.0, "hyb_white_Ta0.0", "hyb_white_Ta2.5"),
        (2.4, "conv_rc2.4_Ta0.0", "conv_rc2.4_Ta2.5"),
    ]:
        r0, r2 = g[k0], g[k2]
        fa, fas, _, _ = frac_and_sem(r2["S_comp"], r2["S_comp_sem"], r0["S_comp"], r0["S_comp_sem"])
        print(f"  r_c={rc:.1f} | Ta=0: S_comp={r0['S_comp']:.3f}+/-{r0['S_comp_sem']:.3f} "
              f"| Ta=2.5: S_comp={r2['S_comp']:.3f}+/-{r2['S_comp_sem']:.3f} | f_act={100*fa:+5.1f}%+/-{100*fas:4.1f}%")
        conv["r_contact"][str(rc)] = {"Ta0": [r0["S_comp"], r0["S_comp_sem"]], "Ta2.5": [r2["S_comp"], r2["S_comp_sem"]], "f_act": [fa, fas]}

    summary_out = {
        "decomp_white": decomp_white,
        "decomp_aoup": decomp_aoup,
        "controls": controls,
        "xl_reversibility_crossover": xl_table,
        "xl_hysteresis": xl_hyst,
        "lef_sweep": lef_table,
        "jacobian_3D_BD": {
            "obs_labels": obs_labels,
            "param_labels": [c[0] for c in cols],
            "J_rel": J_rel.tolist(),
            "J_rel_sem": J_rel_sem.tolist(),
            "det": det_J,
            "cond": cond_J,
            "aux_sens": aux_sens,
        },
        "gse98119_inversions": inversions,
        "binary_compartment_provenance": bin_prov,
        "convergence": conv,
    }
    with open("submission/PC-006073/final_summary_tables.json", "w") as f:
        json.dump(summary_out, f, indent=2)
    print("\nSaved submission/PC-006073/final_summary_tables.json")


if __name__ == "__main__":
    main()
