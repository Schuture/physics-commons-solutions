#!/usr/bin/env python3
"""
Master reproducible analysis & figure generator for PC-003905.
Produces:
  - results/master_summary.json (all suites, fit ranges, held-out N, LRT/AIC/BIC, KS,
    crossover hazard fits, event-class diagnostics, sig0 coupling, convergence & eig checks)
  - figs/fig1_overview.png (4-panel: <x1(N)>, compensated N^{3/5}<x1>, per-N theta_shape, hazard collapse)
  - figs/fig2_forest.png (forest plot comparing theta_shape, theta_joint, theta_FSS across all suites vs 2/3 & 1/2)
  - figs/fig3_diagnostics.png (step-size convergence curve, sig0 coupling, dU_drop vs N, 3D vs 2D PR*N)
Usage:
  OMP_NUM_THREADS=1 python3 master_report.py [base_dir]
"""
import glob, json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import optimize, stats, special
from analyze_x1 import (
    load_file, weibull_mle_1d, weibull_mle_fixed_shape,
    joint_evt_mle, joint_scale_free_mle, crossover_evt_mle,
    wls_powerlaw, bootstrap_stats, weibull_loglik_fixed_k,
)


def load_suite(pattern):
    by_N = {}
    for f in sorted(glob.glob(pattern)):
        meta, d = load_file(f)
        if d is None or len(d["x1"]) == 0:
            continue
        N = int(meta["N"])
        if N not in by_N:
            by_N[N] = {k: [] for k in d}
        for k, v in d.items():
            by_N[N][k].append(v)
    out = {}
    for N, dd in by_N.items():
        out[N] = {k: np.concatenate(v) for k, v in dd.items()}
    return out


def summarize_suite(name, pat, fit_Ns_main, hold_Ns, rng):
    by_N = load_suite(pat)
    Ns = sorted(by_N.keys())
    if not Ns:
        return None
    per_N = {}
    xs_by_N = {}
    for N in Ns:
        d = by_N[N]
        fnd = (d["found"] == 1) & (d["x1"] > 0)
        x = d["x1"][fnd]
        xs_by_N[N] = x
        bs = bootstrap_stats(x, rng, nboot=2000)
        k, lam, ll, se_k = weibull_mle_1d(x)
        lam23, ll23 = weibull_mle_fixed_shape(x, 5.0 / 3.0)
        lam12, ll12 = weibull_mle_fixed_shape(x, 1.5)
        s0 = d["sig0"][fnd]
        lr_s = stats.linregress(s0, np.log(x))
        x_adj = x * np.exp(-lr_s.slope * s0)
        k_adj, _, _, _ = weibull_mle_1d(x_adj)
        per_N[N] = {
            "N": N, "M": int(len(x)), "found_frac": float(np.mean(fnd)),
            "e_is": float(np.mean(d["e_is"])), "e_is_std": float(np.std(d["e_is"])),
            "press": float(np.mean(d["press"])),
            "sig0_std": float(np.std(s0)),
            "rho_sig0_x": float(stats.spearmanr(s0, x).statistic),
            "p_sig0_x": float(stats.spearmanr(s0, x).pvalue),
            "mean": float(np.mean(x)),
            "se_mean": float(np.std(x, ddof=1) / np.sqrt(len(x))),
            "median": float(np.median(x)),
            "q10": float(np.quantile(x, 0.10)),
            "q90": float(np.quantile(x, 0.90)),
            "k_mle": float(k), "se_k": float(se_k), "theta_shape": float(k - 1.0),
            "k_sig0_adj": float(k_adj),
            "ks_free_p": float(stats.kstest(x, "weibull_min", args=(k, 0.0, lam)).pvalue),
            "ks_23_p": float(stats.kstest(x, "weibull_min", args=(5.0/3.0, 0.0, lam23)).pvalue),
            "ks_12_p": float(stats.kstest(x, "weibull_min", args=(1.5, 0.0, lam12)).pvalue),
            "frac_irr0": float(np.mean(d["irrev0_dr"][fnd] > 1e-4)),
            "med_dU": float(np.median(d["dU_drop"][fnd])),
            "frac_dU_gt_1e2": float(np.mean(d["dU_drop"][fnd] > 1e-2)),
            "min_d_back": float(np.min(d["d_back"][fnd])),
            "med_pr_inv": float(np.median(d["pr_inv"][fnd])),
            "mean_pr_inv": float(np.mean(d["pr_inv"][fnd])),
            **bs,
        }

    def run_fit(fNs, hNs):
        fNs = [N for N in fNs if N in xs_by_N]
        hNs = [N for N in hNs if N in xs_by_N]
        if len(fNs) < 2:
            return None
        xs = [xs_by_N[N] for N in fNs]
        ntot = int(sum(len(x) for x in xs))
        wls = {}
        for qn, key, sk in [("mean", "mean", "se_ln_mean"), ("median", "median", "se_ln_med"),
                            ("q10", "q10", "se_ln_q10"), ("q90", "q90", "se_ln_q90")]:
            a, sea, c, chi2, dof, pval = wls_powerlaw(fNs, [per_N[N][key] for N in fNs], [per_N[N][sk] for N in fNs])
            wls[qn] = {
                "alpha": float(a), "se_alpha": float(sea),
                "theta": float(-1.0/a - 1.0), "se_theta": float(sea/(a*a)),
                "chi2": float(chi2), "dof": int(dof), "p": float(pval),
                "z_23": float((a + 0.6) / sea), "z_12": float((a + 2.0/3.0) / sea),
            }
        th_f, A_f, ll_f, _, se_th = joint_evt_mle(fNs, xs, None)
        _, A_23, ll_23, _ = joint_evt_mle(fNs, xs, 2.0/3.0)
        _, A_12, ll_12, _ = joint_evt_mle(fNs, xs, 0.5)
        ths, lls, se_ths = joint_scale_free_mle(fNs, xs, None)
        _, lls_23 = joint_scale_free_mle(fNs, xs, 2.0/3.0)
        _, lls_12 = joint_scale_free_mle(fNs, xs, 0.5)
        # Collapsed KS
        yf = np.concatenate([xs_by_N[N] / (A_f * N**(-1.0/(1.0+th_f))) for N in fNs])
        y23 = np.concatenate([xs_by_N[N] / (A_23 * N**(-0.6)) for N in fNs])
        y12 = np.concatenate([xs_by_N[N] / (A_12 * N**(-2.0/3.0)) for N in fNs])
        hold = {}
        for hN in hNs:
            xh = xs_by_N[hN]
            mh = float(np.mean(xh)); seh = float(np.std(xh, ddof=1)/np.sqrt(len(xh)))
            pf = float(A_f * hN**(-1.0/(1.0+th_f)) * special.gamma(1.0 + 1.0/(1.0+th_f)))
            p23 = float(A_23 * hN**(-0.6) * special.gamma(1.6))
            p12 = float(A_12 * hN**(-2.0/3.0) * special.gamma(1.0 + 2.0/3.0))
            llh_23 = float(weibull_loglik_fixed_k(xh, 5.0/3.0, A_23 * hN**(-0.6)))
            llh_12 = float(weibull_loglik_fixed_k(xh, 1.5, A_12 * hN**(-2.0/3.0)))
            hold[str(hN)] = {"obs": mh, "se": seh, "pred_free": pf, "pred_23": p23, "pred_12": p12,
                             "z_free": (mh-pf)/seh, "z_23": (mh-p23)/seh, "z_12": (mh-p12)/seh,
                             "oos_dLL_23_12": llh_23 - llh_12}
        cx = {}
        if len(fNs) >= 4:
            bf, llxf, npxf = crossover_evt_mle(fNs, xs, None, None)
            b23, llx23, npx23 = crossover_evt_mle(fNs, xs, 2.0/3.0, None)
            b12, llx12, npx12 = crossover_evt_mle(fNs, xs, 0.5, None)
            bic_f = 2*np.log(ntot) - 2*ll_f
            cx = {
                "free": {"th": float(bf.x[2]), "th2": float(bf.x[3]), "ll": float(llxf), "bic": float(npxf*np.log(ntot)-2*llxf), "dBIC_vs_pure": float((npxf*np.log(ntot)-2*llxf)-bic_f)},
                "fix23": {"th2": float(b23.x[2]), "ll": float(llx23), "bic": float(npx23*np.log(ntot)-2*llx23)},
                "fix12": {"th2": float(b12.x[2]), "ll": float(llx12), "bic": float(npx12*np.log(ntot)-2*llx12)},
                "dLL_23_minus_12": float(llx23 - llx12),
            }
        # Stratified WLS for irr0 and dU>1e-2
        strat = {}
        for cname, mfn in [("irr0", lambda d: d["irrev0_dr"] > 1e-4),
                           ("rev0", lambda d: d["irrev0_dr"] <= 1e-4),
                           ("dU_gt_1e2", lambda d: d["dU_drop"] > 1e-2)]:
            sn, sm, ss = [], [], []
            sxs = []
            for N in fNs:
                d = by_N[N]
                m = (d["found"] == 1) & (d["x1"] > 0) & mfn(d)
                if np.sum(m) >= 15:
                    x_s = d["x1"][m]
                    sn.append(N); sm.append(np.mean(x_s)); ss.append(np.std(x_s, ddof=1)/np.sqrt(len(x_s))/np.mean(x_s))
                    sxs.append(x_s)
            if len(sn) >= 3:
                a, sea, _, chi2, dof, pval = wls_powerlaw(sn, sm, ss)
                ths_c, _, se_ths_c = joint_scale_free_mle(sn, sxs, None)
                strat[cname] = {"Ns": sn, "alpha": float(a), "se_alpha": float(sea),
                                "theta_shape": float(ths_c), "se_theta_shape": float(se_ths_c)}
        # sig0-adjusted pooled shape
        xadj_list = []
        for N in fNs:
            d = by_N[N]; fnd = (d["found"]==1)&(d["x1"]>0)
            x = d["x1"][fnd]; s0 = d["sig0"][fnd]
            lr_s = stats.linregress(s0, np.log(x))
            xadj_list.append(x * np.exp(-lr_s.slope * s0))
        ths_adj, _, se_ths_adj = joint_scale_free_mle(fNs, xadj_list, None)
        return {
            "Ns": fNs, "held_out": hold, "ntot": ntot, "wls": wls,
            "joint": {
                "theta": float(th_f), "se": float(se_th), "alpha": float(-1.0/(1.0+th_f)), "A": float(A_f),
                "ll_free": float(ll_f), "ll_23": float(ll_23), "ll_12": float(ll_12),
                "bic_free": float(2*np.log(ntot) - 2*ll_f),
                "bic_23": float(np.log(ntot) - 2*ll_23),
                "bic_12": float(np.log(ntot) - 2*ll_12),
                "lrt_23": float(2*(ll_f-ll_23)), "p_23": float(stats.chi2.sf(2*(ll_f-ll_23), 1)),
                "lrt_12": float(2*(ll_f-ll_12)), "p_12": float(stats.chi2.sf(2*(ll_f-ll_12), 1)),
                "dLL_23_minus_12": float(ll_23 - ll_12),
            },
            "shape_only": {
                "theta": float(ths), "se": float(se_ths),
                "theta_sig0_adj": float(ths_adj), "se_sig0_adj": float(se_ths_adj),
                "lrt_23": float(2*(lls-lls_23)), "p_23": float(stats.chi2.sf(2*(lls-lls_23), 1)),
                "lrt_12": float(2*(lls-lls_12)), "p_12": float(stats.chi2.sf(2*(lls-lls_12), 1)),
                "dLL_23_minus_12": float(lls_23 - lls_12),
            },
            "ks_collapsed": {
                "free_p": float(stats.kstest(yf, "weibull_min", args=(1.0+th_f, 0.0, 1.0)).pvalue),
                "p23": float(stats.kstest(y23, "weibull_min", args=(5.0/3.0, 0.0, 1.0)).pvalue),
                "p12": float(stats.kstest(y12, "weibull_min", args=(1.5, 0.0, 1.0)).pvalue),
            },
            "crossover": cx, "stratified": strat,
        }

    return {
        "name": name, "per_N": per_N,
        "fit_all": run_fit(Ns, []),
        "fit_main": run_fit(fit_Ns_main, hold_Ns),
        "fit_all_no_hold": run_fit(fit_Ns_main + hold_Ns, []),
    }


def main():
    base = sys.argv[1] if len(sys.argv) > 1 else "."
    d_dir = os.path.join(base, "data")
    r_dir = os.path.join(base, "results")
    f_dir = os.path.join(base, "figs")
    os.makedirs(r_dir, exist_ok=True)
    os.makedirs(f_dir, exist_ok=True)
    rng = np.random.default_rng(20261225)

    specs = [
        ("2d_ipl_Tp050",  f"{d_dir}/2d_ipl_Tp050_N*_p*.dat",  [128, 256, 512, 1024, 2048], [4096]),
        ("2d_harm_Tp005", f"{d_dir}/2d_harm_Tp005_N*_p*.dat", [128, 256, 512, 1024, 2048, 4096], [8192]),
        ("3d_ipl_Tp050",  f"{d_dir}/3d_ipl_Tp050_N*_p*.dat",  [256, 512, 1024], [2048]),
        ("2d_ipl_Tp008",  f"{d_dir}/2d_ipl_Tp008_N*_p*.dat",  [128, 256, 512], [1024]),
        ("2d_ljsm_Tp100", f"{d_dir}/2d_ljsm_Tp100_N*_p*.dat", [128, 256], [512]),
    ]
    all_res = {}
    for name, pat, fNs, hNs in specs:
        res = summarize_suite(name, pat, fNs, hNs, rng)
        if res is not None:
            all_res[name] = res
            fm = res["fit_main"] or res["fit_all"]
            print(f"\n=== {name} (main N={fm['Ns']}, hold={list(fm['held_out'].keys())}, M={fm['ntot']}) ===")
            print(f"  WLS mean  : alpha={fm['wls']['mean']['alpha']:+.4f}+/-{fm['wls']['mean']['se_alpha']:.4f} (z23={fm['wls']['mean']['z_23']:+.2f}, z12={fm['wls']['mean']['z_12']:+.2f})")
            print(f"  Joint EVT : theta={fm['joint']['theta']:.4f}+/-{fm['joint']['se']:.4f} p23={fm['joint']['p_23']:.3g} p12={fm['joint']['p_12']:.3g} dLL(2/3-1/2)={fm['joint']['dLL_23_minus_12']:+.2f}")
            print(f"  Shape-only: theta={fm['shape_only']['theta']:.4f}+/-{fm['shape_only']['se']:.4f} (sig0_adj={fm['shape_only']['theta_sig0_adj']:.4f}) p23={fm['shape_only']['p_23']:.3g} p12={fm['shape_only']['p_12']:.3g}")
            print(f"  KS coll   : free={fm['ks_collapsed']['free_p']:.3g} 2/3={fm['ks_collapsed']['p23']:.3g} 1/2={fm['ks_collapsed']['p12']:.3g}")
            if fm["held_out"]:
                for hk, hv in fm["held_out"].items():
                    print(f"  Held-out N={hk}: obs={hv['obs']:.4e}+/-{hv['se']:.2e} free={hv['pred_free']:.4e}(z={hv['z_free']:+.2f}) 2/3={hv['pred_23']:.4e}(z={hv['z_23']:+.2f}) 1/2={hv['pred_12']:.4e}(z={hv['z_12']:+.2f})")

    # Validation files
    val = {}
    for label, fp in [
        ("zerosig_2d_ipl_N256", f"{d_dir}/val_zerosig_2d_ipl_N256.dat"),
        ("eq_Tp050_mc2000_N256", f"{d_dir}/val_eq_Tp050_mc2000_N256.dat"),
        ("eq_Tp008_mc5000_N256", f"{d_dir}/val_eq_Tp008_mc5000_N256.dat"),
        ("bothdirs_2d_ipl_N256", f"{d_dir}/bothdirs_2d_ipl_N256.dat"),
    ]:
        if os.path.exists(fp):
            _, d = load_file(fp)
            if d is not None and len(d["x1"]) > 0:
                fnd = (d["found"]==1)&(d["x1"]>0)
                x = d["x1"][fnd]
                k, lam, _, sk = weibull_mle_1d(x)
                val[label] = {
                    "M": int(len(x)), "e_is": float(np.mean(d["e_is"])),
                    "sig0_std": float(np.std(d["sig0"][fnd])),
                    "mean": float(np.mean(x)), "se_mean": float(np.std(x, ddof=1)/np.sqrt(len(x))),
                    "median": float(np.median(x)),
                    "k_mle": float(k), "se_k": float(sk), "theta_shape": float(k - 1.0),
                    "frac_irr0": float(np.mean(d["irrev0_dr"][fnd] > 1e-4)),
                }
                print(f"\n[VAL {label}] M={len(x)} <e_is>={val[label]['e_is']:.5f} std(s0)={val[label]['sig0_std']:.3e} <x1>={val[label]['mean']:.5e}+/-{val[label]['se_mean']:.2e} theta_k={k-1:.3f}+/-{sk:.3f}")

    # Paired zero-sigma_xy vs raw fixed-gamma=0 (2D IPL N=256)
    zs_p = f"{d_dir}/val_zerosig_2d_ipl_N256.dat"
    raw_p = f"{d_dir}/2d_ipl_Tp050_N256_p1.dat"
    zerosig_paired = {}
    if os.path.exists(zs_p) and os.path.exists(raw_p):
        _, dz = load_file(zs_p); _, dr = load_file(raw_p)
        mz = {int(dz["sample"][i]): i for i in range(len(dz["sample"])) if dz["found"][i] == 1}
        mr = {int(dr["sample"][i]): i for i in range(len(dr["sample"])) if dr["found"][i] == 1}
        ks_p = sorted(set(mz) & set(mr))
        iz = np.array([mz[k] for k in ks_p]); ir = np.array([mr[k] for k in ks_p])
        xr = dr["x1"][ir]; xz = dz["x1"][iz]
        er = dr["e_is"][ir]; ez = dz["e_is"][iz]
        s0r = dr["sig0"][ir]
        plastic = np.abs(er - ez) > 1e-4
        kr, _, _, skr = weibull_mle_1d(xr)
        kz, _, _, skz = weibull_mle_1d(xz)
        ksb_r, _, _, sksbr = weibull_mle_1d(xr[~plastic]) if np.sum(~plastic) >= 10 else (np.nan, np.nan, np.nan, np.nan)
        ksb_z, _, _, sksbz = weibull_mle_1d(xz[~plastic]) if np.sum(~plastic) >= 10 else (np.nan, np.nan, np.nan, np.nan)
        wil = stats.wilcoxon(xz, xr)
        rh = stats.spearmanr(s0r, xz - xr)
        ks_rz = stats.ks_2samp(xr, xz)
        zerosig_paired = {
            "n_matched": int(len(ks_p)),
            "frac_plastic_relax": float(np.mean(plastic)),
            "n_same_basin": int(np.sum(~plastic)),
            "mean_raw": float(np.mean(xr)), "se_raw": float(np.std(xr, ddof=1)/np.sqrt(len(xr))),
            "mean_zero": float(np.mean(xz)), "se_zero": float(np.std(xz, ddof=1)/np.sqrt(len(xz))),
            "rel_shift_mean": float(np.mean(xz)/np.mean(xr) - 1.0),
            "wilcoxon_p": float(wil.pvalue), "ks_2samp_p": float(ks_rz.pvalue),
            "rho_sig0_dx": float(rh.statistic), "p_sig0_dx": float(rh.pvalue),
            "k_raw": float(kr), "se_k_raw": float(skr),
            "k_zero": float(kz), "se_k_zero": float(skz),
            "same_basin_k_raw": float(ksb_r), "same_basin_k_zero": float(ksb_z),
            "std_s0_raw": float(np.std(s0r)), "std_s0_zero": float(np.std(dz["sig0"][iz])),
        }
        print(f"[ZEROSIG PAIRED] n={len(ks_p)} plastic={zerosig_paired['frac_plastic_relax']:.3f} <x> {xr.mean():.5e}->{xz.mean():.5e} ({zerosig_paired['rel_shift_mean']:+.3f}, Wil p={wil.pvalue:.3g}) k {kr:.3f}->{kz:.3f} same_basin(n={np.sum(~plastic)}) {ksb_r:.3f}->{ksb_z:.3f} rho(s0,dx)={rh.statistic:+.3f}(p={rh.pvalue:.2e})")

    # Equilibration comparisons
    eq_comp = {}
    for lbl, base_p, deep_p in [
        ("Tp050_mc200_vs_mc2000_N256", f"{d_dir}/2d_ipl_Tp050_N256_p1.dat", f"{d_dir}/val_eq_Tp050_mc2000_N256.dat"),
        ("Tp008_mc2000_vs_mc5000_N256", f"{d_dir}/2d_ipl_Tp008_N256_p2.dat", f"{d_dir}/val_eq_Tp008_mc5000_N256.dat"),
    ]:
        if os.path.exists(base_p) and os.path.exists(deep_p):
            _, db = load_file(base_p); _, dd = load_file(deep_p)
            xb = db["x1"][db["found"]==1]; xd = dd["x1"][dd["found"]==1]
            kb, _, _, skb = weibull_mle_1d(xb); kd, _, _, skd = weibull_mle_1d(xd)
            ks2 = stats.ks_2samp(xb, xd)
            eq_comp[lbl] = {
                "M_base": int(len(xb)), "M_deep": int(len(xd)),
                "e_is_base": float(np.mean(db["e_is"])), "e_is_deep": float(np.mean(dd["e_is"])),
                "mean_base": float(np.mean(xb)), "se_base": float(np.std(xb, ddof=1)/np.sqrt(len(xb))),
                "mean_deep": float(np.mean(xd)), "se_deep": float(np.std(xd, ddof=1)/np.sqrt(len(xd))),
                "k_base": float(kb), "se_k_base": float(skb),
                "k_deep": float(kd), "se_k_deep": float(skd),
                "ks_2samp_p": float(ks2.pvalue),
            }
            print(f"[EQ {lbl}] e_is {eq_comp[lbl]['e_is_base']:.5f}->{eq_comp[lbl]['e_is_deep']:.5f} <x1> {xb.mean():.4e}->{xd.mean():.4e} k {kb:.3f}->{kd:.3f} KS p={ks2.pvalue:.4f}")

    # Both-dirs isotropy
    bothdirs_info = {}
    bd_p = f"{d_dir}/bothdirs_2d_ipl_N256.dat"
    if os.path.exists(bd_p):
        _, dbd = load_file(bd_p)
        pp = {int(dbd["sample"][i]): dbd["x1"][i] for i in range(len(dbd["sample"])) if dbd["found"][i]==1 and int(dbd["dir"][i])==1}
        mm = {int(dbd["sample"][i]): dbd["x1"][i] for i in range(len(dbd["sample"])) if dbd["found"][i]==1 and int(dbd["dir"][i])==-1}
        ksb = sorted(set(pp) & set(mm))
        if len(ksb) >= 5:
            xp = np.array([pp[k] for k in ksb]); xm = np.array([mm[k] for k in ksb])
            ks_pm = stats.ks_2samp(xp, xm); sp_pm = stats.spearmanr(xp, xm)
            bothdirs_info = {
                "pairs": int(len(ksb)), "mean_plus": float(np.mean(xp)), "mean_minus": float(np.mean(xm)),
                "ks_p": float(ks_pm.pvalue), "spearman": float(sp_pm.statistic), "spearman_p": float(sp_pm.pvalue),
            }
            print(f"[BOTH-DIRS] pairs={len(ksb)} <x+>={xp.mean():.5e} <x->={xm.mean():.5e} KS p={ks_pm.pvalue:.4f} rho={sp_pm.statistic:+.3f}(p={sp_pm.pvalue:.3g})")

    # Deeply annealed 2D IPL Tp=0.08 crossover + right-censored small-x EVT MLE + hazard ratio vs Tp=0.50
    tp008_cx = {}
    by_008 = load_suite(f"{d_dir}/2d_ipl_Tp008_N*_p*.dat")
    by_050 = load_suite(f"{d_dir}/2d_ipl_Tp050_N*_p*.dat")
    if by_008:
        Ns08 = sorted(by_008.keys())
        xs08 = [by_008[N]["x1"][(by_008[N]["found"]==1)&(by_008[N]["x1"]>0)] for N in Ns08]
        nt08 = int(sum(len(x) for x in xs08))
        allN08 = np.concatenate([np.full(len(x), float(N)) for N, x in zip(Ns08, xs08)])
        allx08 = np.concatenate(xs08)
        # Pure Weibull
        thp, Ap, llp, _, sep = joint_evt_mle(Ns08, xs08, None)
        bic_pure = 2*np.log(nt08) - 2*llp
        # Crossover F(x) = a x^(1+th) + b x^(1+th2)
        cx_fits = {}
        for cname, th_fix in [("free", None), ("fix_13", 1.0/3.0), ("fix_12", 0.5), ("fix_23", 2.0/3.0)]:
            bf, llx, npx = crossover_evt_mle(Ns08, xs08, th_fix, None)
            bicx = npx*np.log(nt08) - 2*llx
            if th_fix is None:
                a_v, b_v, th_v, th2_v = float(np.exp(bf.x[0])), float(np.exp(bf.x[1])), float(bf.x[2]), float(bf.x[3])
            else:
                a_v, b_v, th_v, th2_v = float(np.exp(bf.x[0])), float(np.exp(bf.x[1])), float(th_fix), float(bf.x[2])
            cx_fits[cname] = {"a": a_v, "b": b_v, "theta": th_v, "theta2": th2_v,
                              "ll": float(llx), "bic": float(bicx), "dBIC_vs_pure": float(bicx - bic_pure),
                              "two_dLL_vs_pure": float(2*(llx - llp))}
        # Right-censored EVT MLE for x <= xc: L = prod_{x<=xc} [N a k x^(k-1) exp(-N a x^k)] * prod_{x>xc} exp(-N a xc^k)
        rc_fits = {}
        for xc in [0.025, 0.030, 0.040]:
            m_in = allx08 <= xc
            n_in = int(np.sum(m_in))
            if n_in >= 15:
                xin = allx08[m_in]; Nin = allN08[m_in]; Nout = allN08[~m_in]
                lxin = np.log(xin)
                def nll_rc(th):
                    if th <= -0.3 or th > 3.0: return 1e30
                    k = 1.0 + th
                    denom = np.sum(Nin * (xin ** k)) + np.sum(Nout) * (xc ** k)
                    a_opt = n_in / denom
                    return -(n_in * np.log(a_opt * k) + np.sum(np.log(Nin)) + (k - 1.0) * np.sum(lxin) - n_in)
                res = optimize.minimize_scalar(nll_rc, bounds=(-0.1, 2.5), method="bounded", options={"xatol": 1e-10})
                eps = 1e-4
                d2 = (nll_rc(res.x + eps) - 2*nll_rc(res.x) + nll_rc(res.x - eps)) / (eps*eps)
                se_rc = float(1.0 / np.sqrt(max(d2, 1e-12)))
                ll_rc_f = -res.fun
                rc_fits[f"{xc:.3f}"] = {
                    "n_in": n_in, "n_tot": nt08, "theta": float(res.x), "se": se_rc,
                    "two_dLL_13": float(2*(ll_rc_f - (-nll_rc(1.0/3.0)))),
                    "two_dLL_12": float(2*(ll_rc_f - (-nll_rc(0.5)))),
                    "two_dLL_23": float(2*(ll_rc_f - (-nll_rc(2.0/3.0)))),
                    "p_23": float(stats.chi2.sf(2*(ll_rc_f - (-nll_rc(2.0/3.0))), 1)),
                }
        # Hazard ratio F_Tp050(x) / F_Tp008(x) across overlap range
        hr_info = {}
        if by_050:
            xgrid = np.array([0.012, 0.015, 0.018, 0.022, 0.025])
            allN50 = np.concatenate([np.full(int(np.sum(by_050[N]["found"]==1)), float(N)) for N in [128,256,512,1024] if N in by_050])
            allx50 = np.concatenate([by_050[N]["x1"][by_050[N]["found"]==1] for N in [128,256,512,1024] if N in by_050])
            ratios = []
            for xv in xgrid:
                # Nelson-Aalen-like empirical F(x) = -ln(S)/N pooled by matching N via mean of per-N hazard or overall survival approx
                # Better: solve sum_i I(x_i <= xv) = F * sum_i N_i * I(...) => exponential MLE for F(xv) on censored count!
                def est_F(Ns_a, xs_a):
                    hit = xs_a <= xv
                    # Exact MLE for constant cumulative hazard F_xv: S_i = exp(-N_i F_xv)
                    def nll_F(F):
                        if F <= 1e-12: return 1e30
                        return -np.sum(np.log(np.maximum(1.0 - np.exp(-Ns_a[hit]*F), 1e-300))) + np.sum(Ns_a[~hit]*F)
                    r = optimize.minimize_scalar(nll_F, bounds=(1e-8, 10.0), method="bounded")
                    return float(r.x)
                f50 = est_F(allN50, allx50); f08 = est_F(allN08, allx08)
                ratios.append({"x": float(xv), "F_Tp050": f50, "F_Tp008": f08, "ratio": f50/max(f08, 1e-30)})
            rvals = [d["ratio"] for d in ratios]
            hr_info = {"grid": ratios, "mean_ratio": float(np.mean(rvals)), "std_ratio": float(np.std(rvals, ddof=1))}
        tp008_cx = {"Ns": Ns08, "ntot": nt08, "pure_weibull": {"theta": float(thp), "se": float(sep), "bic": float(bic_pure)},
                    "crossover": cx_fits, "right_censored": rc_fits, "hazard_ratio_vs_Tp050": hr_info}
        print(f"\n[TP008 CROSSOVER] pure BIC={bic_pure:.2f} (th={thp:.3f}); free cx th={cx_fits['free']['theta']:.4f} th2={cx_fits['free']['theta2']:.3f} dBIC={cx_fits['free']['dBIC_vs_pure']:+.2f}; fix1/3 BIC={cx_fits['fix_13']['bic']:.2f}, fix1/2 BIC={cx_fits['fix_12']['bic']:.2f}, fix2/3 BIC={cx_fits['fix_23']['bic']:.2f}")
        for xck, rcv in rc_fits.items():
            print(f"  RC x<={xck} (n={rcv['n_in']}/{rcv['n_tot']}): th={rcv['theta']:.3f}+/-{rcv['se']:.3f} 2dLL(1/3,1/2,2/3)=({rcv['two_dLL_13']:.2f},{rcv['two_dLL_12']:.2f},{rcv['two_dLL_23']:.2f} p23={rcv['p_23']:.3g})")
        if hr_info:
            print(f"  Hazard ratio F_Tp050/F_Tp008 (x=0.012..0.025): {hr_info['mean_ratio']:.2f}+/-{hr_info['std_ratio']:.2f}")

    # Step-size convergence summaries
    conv_pairs = [
        ("2d_ipl_h02_vs_h0003", f"{d_dir}/conv_h0003_2d_ipl_N256.dat", f"{d_dir}/conv_fast_2d_ipl_N256.dat"),
        ("2d_ipl_h005_vs_h0003", f"{d_dir}/conv_h0003_2d_ipl_N256.dat", f"{d_dir}/conv_h005_2d_ipl_N256.dat"),
        ("2d_ipl_h00125_vs_h0003", f"{d_dir}/conv_h0003_2d_ipl_N256.dat", f"{d_dir}/conv_h00125_2d_ipl_N256.dat"),
        ("2d_ipl_h0003_vs_h000075", f"{d_dir}/conv_h000075_2d_ipl_N256.dat", f"{d_dir}/conv_h0003_2d_ipl_N256.dat"),
        ("2d_harm_h_vs_h4", f"{d_dir}/val_h4_2d_harm_N256.dat", f"{d_dir}/2d_harm_Tp005_N256_p1.dat"),
        ("3d_ipl_h_vs_h4", f"{d_dir}/val_h4_3d_ipl_N256.dat", f"{d_dir}/3d_ipl_Tp050_N256_p1.dat"),
        ("2d_Tp008_h_vs_h4", f"{d_dir}/val_h4_2d_Tp008_N256.dat", f"{d_dir}/2d_ipl_Tp008_N256_p2.dat"),
    ]
    conv = {}
    for lbl, rpath, tpath in conv_pairs:
        if os.path.exists(rpath) and os.path.exists(tpath):
            _, dr = load_file(rpath); _, dt = load_file(tpath)
            mr = {(int(dr["sample"][i]), int(dr["dir"][i])): i for i in range(len(dr["sample"]))}
            mt = {(int(dt["sample"][i]), int(dt["dir"][i])): i for i in range(len(dt["sample"]))}
            ks = sorted(set(mr) & set(mt))
            xr = np.array([dr["x1"][mr[k]] for k in ks])
            xt = np.array([dt["x1"][mt[k]] for k in ks])
            rel = (xt - xr) / np.maximum(xr, 1e-30)
            conv[lbl] = {
                "matched": int(len(ks)),
                "frac_within_1pct": float(np.mean(np.abs(rel) < 1e-2)),
                "n_test_gt_ref": int(np.sum(rel > 1e-2)),
                "n_test_lt_ref": int(np.sum(rel < -1e-2)),
                "mean_bias": float(np.mean(xt) / np.mean(xr) - 1.0),
                "med_bias": float(np.median(xt) / np.median(xr) - 1.0),
            }
            print(f"[CONV {lbl}] n={len(ks)} <1%={conv[lbl]['frac_within_1pct']:.3f} gt={conv[lbl]['n_test_gt_ref']} lt={conv[lbl]['n_test_lt_ref']} mean_bias={conv[lbl]['mean_bias']:+.4f} med_bias={conv[lbl]['med_bias']:+.4f}")

    # Eigenvalue fold & cubic-mode check
    eig_info = {}
    ep = f"{d_dir}/val_eig_2d_ipl_N256.dat"
    if os.path.exists(ep):
        _, de = load_file(ep)
        ok = (de["found"]==1) & (de["lam0"]>0) & (de["lam_90"]>0) & (de["lam_98"]>0) & (de["lam_995"]>0)
        if np.sum(ok) >= 5:
            r98_90 = de["lam_98"][ok] / de["lam_90"][ok]
            r995_98 = de["lam_995"][ok] / de["lam_98"][ok]
            dive = de["lam_995"][ok] / de["lam0"][ok] < 0.5
            w0 = np.sqrt(de["lam0"][ok])
            x1 = de["x1"][ok]
            eig_info = {
                "n_ok": int(np.sum(ok)),
                "n_total": int(len(de["found"])),
                "frac_lam0_pos": float(np.mean(de["lam0"] > 0)),
                "med_r98_90": float(np.median(r98_90)),
                "med_r995_98": float(np.median(r995_98)),
                "fold_expected_98_90": float(np.sqrt(0.2)),
                "fold_expected_995_98": 0.5,
                "frac_dive": float(np.mean(dive)),
                "med_r995_98_dive": float(np.median(r995_98[dive])) if np.any(dive) else None,
                "spearman_w0_x1": float(stats.spearmanr(w0, x1).statistic),
                "p_w0_x1": float(stats.spearmanr(w0, x1).pvalue),
            }
            print(f"[EIG] ok={eig_info['n_ok']}/{eig_info['n_total']} med(l98/l90)={eig_info['med_r98_90']:.4f}(fold=0.4472) med(l995/l98)={eig_info['med_r995_98']:.4f}(fold=0.5000) dive={eig_info['frac_dive']:.2f}(r={eig_info['med_r995_98_dive']:.4f}) rho(w0,x1)={eig_info['spearman_w0_x1']:+.3f}(p={eig_info['p_w0_x1']:.2g})")

    out = {
        "suites": all_res, "validation": val, "zerosig_paired": zerosig_paired,
        "eq_comparison": eq_comp, "bothdirs": bothdirs_info,
        "tp008_crossover": tp008_cx, "convergence": conv, "eig_check": eig_info,
    }
    with open(os.path.join(r_dir, "master_summary.json"), "w") as fp:
        json.dump(out, fp, indent=2)

    # ---------- FIGURES ----------
    # Fig 1: 4-panel overview
    fig, axes = plt.subplots(2, 2, figsize=(12, 9.4), dpi=140)
    ax_a, ax_b, ax_c, ax_d = axes.ravel()
    palette = {
        "2d_ipl_Tp050": ("#1f77b4", "o", "2D IPL $r^{-12}$ ($T_p=0.50$)"),
        "2d_harm_Tp005": ("#ff7f0e", "s", "2D Harmonic ($T_p=0.05$)"),
        "3d_ipl_Tp050": ("#2ca02c", "^", "3D IPL $r^{-12}$ ($T_p=0.50$)"),
        "2d_ipl_Tp008": ("#d62728", "D", "2D IPL $r^{-12}$ ($T_p=0.08$, deep)"),
        "2d_ljsm_Tp100": ("#9467bd", "v", "2D KA-LJ smooth ($T_p=1.00$)"),
    }
    for name, res in all_res.items():
        col, mk, lbl = palette[name]
        Ns = sorted(res["per_N"].keys())
        Narr = np.array(Ns, dtype=float)
        means = np.array([res["per_N"][N]["mean"] for N in Ns])
        ses = np.array([res["per_N"][N]["se_mean"] for N in Ns])
        thk = np.array([res["per_N"][N]["theta_shape"] for N in Ns])
        sek = np.array([res["per_N"][N]["se_k"] for N in Ns])
        ax_a.errorbar(Narr, means, yerr=ses, fmt=mk+"-", color=col, label=lbl, ms=5, lw=1.4, capsize=2)
        comp = means * Narr**0.6
        cse = ses * Narr**0.6
        ref = comp[min(2, len(comp)-1)]
        ax_b.errorbar(Narr, comp/ref, yerr=cse/ref, fmt=mk+"-", color=col, label=lbl, ms=5, lw=1.4, capsize=2)
        ax_c.errorbar(Narr, thk, yerr=sek, fmt=mk+"-", color=col, label=lbl, ms=5, lw=1.4, capsize=2)
    Ng = np.array([64.0, 8192.0])
    ax_a.loglog(Ng, 0.55 * Ng**(-0.6), "k--", lw=1.1, label=r"$N^{-3/5}\ (\theta=2/3)$")
    ax_a.loglog(Ng, 0.75 * Ng**(-2.0/3.0), "k:", lw=1.1, label=r"$N^{-2/3}\ (\theta=1/2)$")
    ax_a.set_xscale("log"); ax_a.set_yscale("log")
    ax_a.set_xlabel("$N$"); ax_a.set_ylabel(r"$\langle x_1 \rangle$"); ax_a.set_title("(a) Mean first-event strain vs $N$")
    ax_a.legend(fontsize=7.5); ax_a.grid(True, which="both", alpha=0.25)

    ax_b.axhline(1.0, color="k", ls="--", lw=1.1, label=r"$\theta=2/3$ (flat)")
    ax_b.plot(Ng, (Ng/256.0)**(-1.0/15.0), "k:", lw=1.1, label=r"$\theta=1/2$ ($N^{-1/15}$)")
    ax_b.plot(Ng, (Ng/256.0)**(-0.15), color="gray", ls="-.", lw=1.0, label=r"$\theta=1/3$ ($N^{-0.15}$)")
    ax_b.set_xscale("log"); ax_b.set_xlabel("$N$"); ax_b.set_ylabel(r"Normalized $N^{3/5}\langle x_1 \rangle$")
    ax_b.set_title("(b) Compensated FSS (normalized at $N=256$)"); ax_b.legend(fontsize=7.5); ax_b.grid(True, which="both", alpha=0.25)

    ax_c.axhline(2.0/3.0, color="k", ls="--", lw=1.1, label=r"$\theta=2/3$")
    ax_c.axhline(0.5, color="k", ls=":", lw=1.1, label=r"$\theta=1/2$")
    ax_c.axhline(1.0/3.0, color="gray", ls="-.", lw=1.0, label=r"$\theta=1/3$")
    ax_c.set_xscale("log"); ax_c.set_xlabel("$N$"); ax_c.set_ylabel(r"Weibull shape $\theta_k = \hat{k}-1$")
    ax_c.set_title("(c) Direct per-$N$ Weibull shape exponent"); ax_c.set_ylim(-0.05, 1.15); ax_c.legend(fontsize=7.5); ax_c.grid(True, which="both", alpha=0.25)

    # Panel (d): bin-free cumulative hazard collapse for 2d_ipl_Tp050
    by_N = load_suite(f"{d_dir}/2d_ipl_Tp050_N*_p*.dat")
    for N in sorted(by_N.keys()):
        x = np.sort(by_N[N]["x1"][by_N[N]["found"]==1])
        m = int(0.95 * len(x))
        S = 1.0 - (np.arange(1, m+1) - 0.5) / len(x)
        ax_d.loglog(x[:m], -np.log(S)/N, "-", lw=1.2, alpha=0.85, label=f"$N={N}$")
    xg = np.geomspace(5e-4, 8e-2, 50)
    ax_d.loglog(xg, 2.5*xg**(5.0/3.0), "k--", lw=1.1, label=r"$x^{5/3}\ (\theta=2/3)$")
    ax_d.loglog(xg, 1.2*xg**(1.5), "k:", lw=1.1, label=r"$x^{3/2}\ (\theta=1/2)$")
    ax_d.loglog(xg, 0.7*xg**(4.0/3.0), color="gray", ls="-.", lw=1.0, label=r"$x^{4/3}\ (\theta=1/3)$")
    ax_d.set_xlabel("$x$"); ax_d.set_ylabel(r"$-\frac{1}{N}\ln\hat{S}_N(x)$")
    ax_d.set_title("(d) Cumulative hazard collapse (2D IPL $T_p=0.50$)"); ax_d.legend(fontsize=7); ax_d.grid(True, which="both", alpha=0.25)
    plt.tight_layout(); plt.savefig(os.path.join(f_dir, "fig1_overview.png")); plt.close()

    # Fig 2: Forest plot of theta estimates across all suites
    fig, ax = plt.subplots(figsize=(9.8, 5.4), dpi=140)
    names = list(all_res.keys())
    y = np.arange(len(names))
    ylabels = []
    for i, name in enumerate(names):
        if name == "2d_ipl_Tp008" and tp008_cx:
            rc30 = tp008_cx["right_censored"].get("0.030")
            cxf = tp008_cx["crossover"]["free"]
            ax.plot(cxf["theta"], i + 0.14, "D", color="#d62728", ms=7, label="Crossover low-$x$ $\\hat{\\theta}$ ($T_p=0.08$)" if i==names.index(name) else None)
            if rc30:
                ax.errorbar(rc30["theta"], i - 0.14, xerr=1.96*rc30["se"], fmt="P", color="#8c564b", capsize=3, ms=7, label=r"Right-censored $x\leq 0.030$ (95% CI)" if i==names.index(name) else None)
            ylabels.append("2D IPL $r^{-12}$ ($T_p=0.08$, crossover)")
            continue
        fm = all_res[name]["fit_all"] if name == "2d_ljsm_Tp100" else (all_res[name]["fit_main"] or all_res[name]["fit_all"])
        ax.errorbar(fm["shape_only"]["theta"], i + 0.18, xerr=1.96*fm["shape_only"]["se"], fmt="o", color="#1f77b4", capsize=3, ms=6, label="Shape-only $\\theta_k$ (95% CI)" if i==0 else None)
        ax.errorbar(fm["joint"]["theta"], i, xerr=1.96*fm["joint"]["se"], fmt="s", color="#d62728", capsize=3, ms=6, label="Joint EVT-Weibull (95% CI)" if i==0 else None)
        ax.errorbar(fm["wls"]["mean"]["theta"], i - 0.18, xerr=1.96*fm["wls"]["mean"]["se_theta"], fmt="^", color="#2ca02c", capsize=3, ms=6, label=r"WLS $\langle x_1\rangle$ $\theta_{\rm FSS}$ (95% CI)" if i==0 else None)
        ns_lbl = f"$N={fm['Ns'][0]}..{fm['Ns'][-1]}$"
        ylabels.append(f"{palette[name][2]}\n({ns_lbl})")
    ax.axvline(2.0/3.0, color="k", ls="--", lw=1.3, label=r"$\theta=2/3$ (cubic NQE)")
    ax.axvline(0.5, color="k", ls=":", lw=1.3, label=r"$\theta=1/2$ (Lin-Wyart MF)")
    ax.axvline(1.0/3.0, color="gray", ls="-.", lw=1.1, label=r"$\theta=1/3$")
    ax.set_yticks(y); ax.set_yticklabels(ylabels, fontsize=9)
    ax.set_xlabel(r"Pseudogap exponent $\theta$"); ax.set_xlim(-0.05, 1.05)
    ax.set_title("Comparison of $\\theta$ across dimensions, potentials, and annealing (main fit ranges)")
    ax.legend(fontsize=7.8, loc="lower right"); ax.grid(True, axis="x", alpha=0.3)
    plt.tight_layout(); plt.savefig(os.path.join(f_dir, "fig2_forest.png")); plt.close()

    # Fig 3: Step-size convergence + sig0 coupling + med_dU + PR*N
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.8), dpi=140)
    a1, a2, a3, a4 = axes.ravel()
    # (a) h0 convergence at N=256 2D IPL
    h_pts = []
    for hval, fp in [(0.02, f"{d_dir}/conv_fast_2d_ipl_N256.dat"),
                     (0.005, f"{d_dir}/conv_h005_2d_ipl_N256.dat"),
                     (0.00125, f"{d_dir}/conv_h00125_2d_ipl_N256.dat"),
                     (0.0003, f"{d_dir}/conv_h0003_2d_ipl_N256.dat"),
                     (0.000075, f"{d_dir}/conv_h000075_2d_ipl_N256.dat")]:
        if os.path.exists(fp):
            _, dd = load_file(fp)
            h_pts.append((hval, np.mean(dd["x1"]), np.median(dd["x1"]), np.std(dd["x1"], ddof=1)/np.sqrt(len(dd["x1"]))))
    if h_pts:
        hp = np.array(h_pts)
        a1.errorbar(hp[:,0], hp[:,1], yerr=hp[:,3], fmt="o-", label="Mean", capsize=3)
        a1.plot(hp[:,0], hp[:,2], "s--", label="Median")
        a1.axvline(4.5e-4, color="r", ls=":", label="Production $h_0$ ($N=256$)")
        a1.set_xscale("log"); a1.set_xlabel("Strain step $h_0$"); a1.set_ylabel("$x_1$")
        a1.set_title("(a) Step-size convergence (2D IPL $N=256$, matched seeds)")
        a1.legend(fontsize=8); a1.grid(True, which="both", alpha=0.25)

    # (b) sig0 coupling in 2D IPL Tp=0.50
    r0 = all_res.get("2d_ipl_Tp050")
    if r0:
        Ns = sorted(r0["per_N"].keys())
        a2.plot(Ns, [r0["per_N"][N]["k_mle"]-1 for N in Ns], "o-", label="Raw $\\theta_k$")
        a2.plot(Ns, [r0["per_N"][N]["k_sig0_adj"]-1 for N in Ns], "s--", label=r"$\sigma_0$-adjusted $\theta_k$")
        a2.axhline(2/3, color="k", ls="--", lw=1.0); a2.axhline(0.5, color="k", ls=":", lw=1.0)
        a2.set_xscale("log"); a2.set_xlabel("$N$"); a2.set_ylabel(r"Weibull shape $\theta_k$")
        a2.set_title(r"(b) Effect of residual shear stress $\sigma_0$ (2D IPL)")
        a2.legend(fontsize=8); a2.grid(True, which="both", alpha=0.25)

    # (c) med_dU vs N
    for name, res in all_res.items():
        col, mk, lbl = palette[name]
        Ns = sorted(res["per_N"].keys())
        a3.loglog(Ns, [res["per_N"][N]["med_dU"] for N in Ns], mk+"-", color=col, label=lbl, ms=5)
    a3.loglog([64, 4096], [2.0*64**(-0.8), 2.0*4096**(-0.8)], "k--", lw=1.0, label=r"$N^{-4/5}$")
    a3.set_xlabel("$N$"); a3.set_ylabel(r"Median $\Delta U_{\rm drop}$")
    a3.set_title(r"(c) First-event energy drop scaling"); a3.legend(fontsize=7); a3.grid(True, which="both", alpha=0.25)

    # (d) PR*N vs N
    for name, res in all_res.items():
        col, mk, lbl = palette[name]
        Ns = sorted(res["per_N"].keys())
        a4.loglog(Ns, [res["per_N"][N]["med_pr_inv"] for N in Ns], mk+"-", color=col, label=lbl, ms=5)
    a4.set_xlabel("$N$"); a4.set_ylabel(r"Median $N \cdot \mathrm{PR}$")
    a4.set_title("(d) Event participation number ($d=2$ vs $d=3$)"); a4.legend(fontsize=7); a4.grid(True, which="both", alpha=0.25)
    plt.tight_layout(); plt.savefig(os.path.join(f_dir, "fig3_diagnostics.png")); plt.close()
    print(f"\nWrote {r_dir}/master_summary.json and figs/fig1..3.png")


if __name__ == "__main__":
    main()
