#!/usr/bin/env python3
"""
Master reproducible analysis & figure generator for PC-003905.
Produces:
  - results/master_summary.json (all suites, fit ranges, held-out N, LRT/AIC/BIC, KS,
    small-x right-censored quantile & fixed-x cuts, parametric bootstrap tail-shift checks,
    crossover hazard fits, event-class diagnostics, sig0 coupling, robustness audit,
    convergence & eig checks)
  - figs/fig1_overview.png (4-panel: <x1(N)>, compensated N^{3/5}<x1>, per-N theta_shape, hazard collapse)
  - figs/fig2_forest.png (forest plot comparing whole-distribution and small-x cut / large-N theta across suites)
  - figs/fig3_diagnostics.png (step-size convergence curve, sig0 coupling, dU_drop vs N, 3D vs 2D PR*N)
  - figs/fig4_tail_cuts.png (small-x quantile cuts, fixed-x cuts, per-N drift, and Tp=0.08 cutoff sensitivity)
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
    rc_weibull_shape_quantile, rc_weibull_joint_quantile,
    rc_weibull_fixed_x, left_trunc_shape_mle, burr_xii_shape_mle,
    pooled_hill_tail, wls_powerlaw, bootstrap_stats, weibull_loglik_fixed_k,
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


def load_suite_meta(pattern):
    meta_by_N = {}
    for f in sorted(glob.glob(pattern)):
        meta, d = load_file(f)
        if d is None or len(d["x1"]) == 0:
            continue
        N = int(meta["N"])
        if N not in meta_by_N:
            meta_by_N[N] = meta
    return meta_by_N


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
                "chi2": float(chi2), "dof": int(dof), "p": (None if np.isnan(pval) else float(pval)),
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

    extra_ranges = {
        "2d_ipl_Tp050": [
            ("N_256_4096", [256, 512, 1024, 2048, 4096]),
            ("N_512_4096", [512, 1024, 2048, 4096]),
            ("N_1024_4096", [1024, 2048, 4096]),
        ],
        "2d_harm_Tp005": [
            ("N_512_8192", [512, 1024, 2048, 4096, 8192]),
            ("N_1024_8192", [1024, 2048, 4096, 8192]),
        ],
        "3d_ipl_Tp050": [
            ("N_512_2048", [512, 1024, 2048]),
        ],
        "2d_ljsm_Tp100": [
            ("N_256_512", [256, 512]),
        ],
    }
    fit_subsets = {}
    for rlbl, rNs in extra_ranges.get(name, []):
        fit_subsets[rlbl] = run_fit(rNs, [])

    return {
        "name": name, "per_N": per_N,
        "fit_all": run_fit(Ns, []),
        "fit_main": run_fit(fit_Ns_main, hold_Ns),
        "fit_all_no_hold": run_fit(fit_Ns_main + hold_Ns, []),
        "fit_subsets": fit_subsets,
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
        ("eq_Tp050_mc12000_N256", f"{d_dir}/val_eq_Tp050_mc12000_N256.dat"),
        ("eq_Tp008_mc40000_N256", f"{d_dir}/val_eq_Tp008_mc40000_N256.dat"),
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
            "tail_cuts_zero": {f"{q:.2f}": rc_weibull_shape_quantile([xz], q) for q in [1.0, 0.50, 0.25]},
            "tail_cuts_raw": {f"{q:.2f}": rc_weibull_shape_quantile([xr], q) for q in [1.0, 0.50, 0.25]},
        }
        print(f"[ZEROSIG PAIRED] n={len(ks_p)} plastic={zerosig_paired['frac_plastic_relax']:.3f} <x> {xr.mean():.5e}->{xz.mean():.5e} ({zerosig_paired['rel_shift_mean']:+.3f}, Wil p={wil.pvalue:.3g}) k {kr:.3f}->{kz:.3f} same_basin(n={np.sum(~plastic)}) {ksb_r:.3f}->{ksb_z:.3f} rho(s0,dx)={rh.statistic:+.3f}(p={rh.pvalue:.2e})")

    # Equilibration trajectory proofs (--eq-diag 1)
    eq_proof = {}
    for lbl, fn in [
        ("2d_ipl_Tp050_hot_N256", f"{d_dir}/val_eq_diag_Tp050_hot_N256.dat"),
        ("2d_ipl_Tp008_hot_N256", f"{d_dir}/val_eq_diag_Tp008_hot_N256.dat"),
        ("2d_ipl_Tp008_cold_N256", f"{d_dir}/val_eq_diag_Tp008_cold_N256.dat"),
        ("2d_harm_Tp005_N256", f"{d_dir}/val_eq_diag_harm_N256.dat"),
    ]:
        if os.path.exists(fn):
            meta_e, de = load_file(fn)
            if de is not None and "sweeps" in de:
                rows_e = []
                for idx_e in range(len(de["sweeps"])):
                    rows_e.append({
                        "sweeps": int(de["sweeps"][idx_e]),
                        "e_liq": float(de["e_liq"][idx_e]),
                        "se_eliq": float(de["se_eliq"][idx_e]),
                        "e_is": float(de["e_is"][idx_e]),
                        "se_eis": float(de["se_eis"][idx_e]),
                        "d_eis_prev": float(de["d_eis_prev"][idx_e]),
                        "se_deis": float(de["se_deis"][idx_e]),
                        "Fs_2pi": float(de["Fs_2pi"][idx_e]),
                    })
                eq_proof[lbl] = {"meta": meta_e, "rows": rows_e}
                print(f"[EQ-DIAG {lbl}] n_pts={len(rows_e)} final sw={rows_e[-1]['sweeps']} e_is={rows_e[-1]['e_is']:.5f}+/-{rows_e[-1]['se_eis']:.5f} d_prev={rows_e[-1]['d_eis_prev']:+.5f}+/-{rows_e[-1]['se_deis']:.5f} Fs={rows_e[-1]['Fs_2pi']:.4f}")

    # Equilibration comparisons (paired same-seed 4x / 2x longer Swap MC AQS checks)
    eq_comp = {}
    for lbl, base_p, deep_p in [
        ("Tp050_mc3000_vs_mc12000_N256", f"{d_dir}/2d_ipl_Tp050_N256_p1.dat", f"{d_dir}/val_eq_Tp050_mc12000_N256.dat"),
        ("Tp008_mc20000_vs_mc40000_N256", f"{d_dir}/2d_ipl_Tp008_N256_p2.dat", f"{d_dir}/val_eq_Tp008_mc40000_N256.dat"),
    ]:
        if os.path.exists(base_p) and os.path.exists(deep_p):
            _, db = load_file(base_p); _, dd = load_file(deep_p)
            xb = db["x1"][db["found"]==1]; xd = dd["x1"][dd["found"]==1]
            kb, _, _, skb = weibull_mle_1d(xb); kd, _, _, skd = weibull_mle_1d(xd)
            ks2 = stats.ks_2samp(xb, xd)
            # Paired same-seed e_is and x1 comparison
            mb = {int(db["sample"][i]): i for i in range(len(db["sample"])) if db["found"][i] == 1}
            md = {int(dd["sample"][i]): i for i in range(len(dd["sample"])) if dd["found"][i] == 1}
            pk = sorted(set(mb) & set(md))
            paired_info = {}
            if len(pk) >= 5:
                ib = np.array([mb[k] for k in pk]); idd = np.array([md[k] for k in pk])
                de_p = dd["e_is"][idd] - db["e_is"][ib]
                se_de = float(np.std(de_p, ddof=1) / np.sqrt(len(pk)))
                t_de = float(np.mean(de_p) / max(se_de, 1e-30))
                p_de = float(2.0 * stats.t.sf(abs(t_de), df=len(pk) - 1))
                wil_x = stats.wilcoxon(dd["x1"][idd], db["x1"][ib])
                paired_info = {
                    "n_paired": int(len(pk)),
                    "e_is_base_paired": float(np.mean(db["e_is"][ib])),
                    "e_is_deep_paired": float(np.mean(dd["e_is"][idd])),
                    "paired_de_is": float(np.mean(de_p)),
                    "paired_se_de_is": se_de,
                    "paired_t_de_is": t_de,
                    "paired_p_de_is": p_de,
                    "corr_e_is": float(np.corrcoef(db["e_is"][ib], dd["e_is"][idd])[0, 1]),
                    "wilcoxon_x1_p": float(wil_x.pvalue),
                }
            eq_comp[lbl] = {
                "M_base": int(len(xb)), "M_deep": int(len(xd)),
                "e_is_base": float(np.mean(db["e_is"])), "e_is_deep": float(np.mean(dd["e_is"])),
                "mean_base": float(np.mean(xb)), "se_base": float(np.std(xb, ddof=1)/np.sqrt(len(xb))),
                "mean_deep": float(np.mean(xd)), "se_deep": float(np.std(xd, ddof=1)/np.sqrt(len(xd))),
                "k_base": float(kb), "se_k_base": float(skb),
                "k_deep": float(kd), "se_k_deep": float(skd),
                "ks_2samp_p": float(ks2.pvalue),
                "paired": paired_info,
            }
            p_str = f" paired_de={paired_info['paired_de_is']:+.5f}+/-{paired_info['paired_se_de_is']:.5f}(p={paired_info['paired_p_de_is']:.3f}) Wil_x1={paired_info['wilcoxon_x1_p']:.3f}" if paired_info else ""
            print(f"[EQ {lbl}] e_is {eq_comp[lbl]['e_is_base']:.5f}->{eq_comp[lbl]['e_is_deep']:.5f} <x1> {xb.mean():.4e}->{xd.mean():.4e} k {kb:.3f}->{kd:.3f} KS p={ks2.pvalue:.4f}{p_str}")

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
        # Right-censored EVT MLE for x <= xc (both joint EVT and free-scale per N)
        rc_fits = {}
        rc_fits_free = {}
        for xc in [0.020, 0.025, 0.030, 0.035, 0.040, 0.050]:
            rj = rc_weibull_fixed_x(Ns08, xs08, xc, free_scale=False)
            rf = rc_weibull_fixed_x(Ns08, xs08, xc, free_scale=True)
            if rj is not None:
                rc_fits[f"{xc:.3f}"] = rj
            if rf is not None:
                rc_fits_free[f"{xc:.3f}"] = rf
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
                    "crossover": cx_fits, "right_censored": rc_fits, "right_censored_free_scale": rc_fits_free,
                    "hazard_ratio_vs_Tp050": hr_info}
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
            kr, _, _, skr = weibull_mle_1d(xr)
            kt, _, _, skt = weibull_mle_1d(xt)
            ks2_c = stats.ks_2samp(xr, xt)
            conv[lbl] = {
                "matched": int(len(ks)),
                "frac_within_1pct": float(np.mean(np.abs(rel) < 1e-2)),
                "n_test_gt_ref": int(np.sum(rel > 1e-2)),
                "n_test_lt_ref": int(np.sum(rel < -1e-2)),
                "mean_bias": float(np.mean(xt) / np.mean(xr) - 1.0),
                "med_bias": float(np.median(xt) / np.median(xr) - 1.0),
                "k_ref": float(kr), "se_k_ref": float(skr),
                "k_test": float(kt), "se_k_test": float(skt),
                "ks_2samp_p": float(ks2_c.pvalue),
            }
            print(f"[CONV {lbl}] n={len(ks)} <1%={conv[lbl]['frac_within_1pct']:.3f} gt={conv[lbl]['n_test_gt_ref']} lt={conv[lbl]['n_test_lt_ref']} mean_bias={conv[lbl]['mean_bias']:+.4f} med_bias={conv[lbl]['med_bias']:+.4f} k={kr:.3f}->{kt:.3f} KS={ks2_c.pvalue:.4f}")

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
            p_eff = np.log(r995_98) / np.log(0.005 / 0.02)
            loc = de["pr_v0"][ok] < 0.15 * 256.0
            eig_info = {
                "n_ok": int(np.sum(ok)),
                "n_total": int(len(de["found"])),
                "frac_lam0_pos": float(np.mean(de["lam0"] > 0)),
                "min_lam0": float(np.min(de["lam0"][ok])),
                "med_bw_rel": float(np.median(de["bw"][ok] / x1)),
                "med_l995_over_l0": float(np.median(de["lam_995"][ok] / de["lam0"][ok])),
                "med_r98_90": float(np.median(r98_90)),
                "med_r995_98": float(np.median(r995_98)),
                "iqr_r995_98": [float(np.quantile(r995_98, 0.25)), float(np.quantile(r995_98, 0.75))],
                "frac_r995_98_within_005": float(np.mean(np.abs(r995_98 - 0.5) < 0.05)),
                "med_p_eff": float(np.median(p_eff)),
                "iqr_p_eff": [float(np.quantile(p_eff, 0.25)), float(np.quantile(p_eff, 0.75))],
                "fold_expected_98_90": float(np.sqrt(0.2)),
                "fold_expected_995_98": 0.5,
                "frac_dive": float(np.mean(dive)),
                "med_r995_98_dive": float(np.median(r995_98[dive])) if np.any(dive) else None,
                "n_loc": int(np.sum(loc)),
                "frac_loc": float(np.mean(loc)),
                "spearman_w0_x1": float(stats.spearmanr(w0, x1).statistic),
                "p_w0_x1": float(stats.spearmanr(w0, x1).pvalue),
            }
            print(f"[EIG] ok={eig_info['n_ok']}/{eig_info['n_total']} med(l98/l90)={eig_info['med_r98_90']:.4f}(fold=0.4472) med(l995/l98)={eig_info['med_r995_98']:.4f}(fold=0.5000) dive={eig_info['frac_dive']:.2f}(r={eig_info['med_r995_98_dive']:.4f}) rho(w0,x1)={eig_info['spearman_w0_x1']:+.3f}(p={eig_info['p_w0_x1']:.2g})")

    # ---------- SMALL-X CUT & SYSTEM-SIZE DEPENDENCE ----------
    tail_cuts = {}
    tail_specs = [
        ("2d_ipl_Tp050", f"{d_dir}/2d_ipl_Tp050_N*_p*.dat",
         [("N_128_2048", [128, 256, 512, 1024, 2048]),
          ("N_128_4096", [128, 256, 512, 1024, 2048, 4096]),
          ("N_256_4096", [256, 512, 1024, 2048, 4096]),
          ("N_512_2048", [512, 1024, 2048]),
          ("N_512_4096", [512, 1024, 2048, 4096]),
          ("N_1024_4096", [1024, 2048, 4096])],
         [("N_128_4096", [128, 256, 512, 1024, 2048, 4096], [0.001, 0.002, 0.003, 0.005, 0.010, 0.020]),
          ("N_512_4096", [512, 1024, 2048, 4096], [0.001, 0.002, 0.003, 0.005, 0.010])]),
        ("2d_harm_Tp005", f"{d_dir}/2d_harm_Tp005_N*_p*.dat",
         [("N_128_4096", [128, 256, 512, 1024, 2048, 4096]),
          ("N_128_8192", [128, 256, 512, 1024, 2048, 4096, 8192]),
          ("N_512_4096", [512, 1024, 2048, 4096]),
          ("N_512_8192", [512, 1024, 2048, 4096, 8192]),
          ("N_1024_8192", [1024, 2048, 4096, 8192])],
         [("N_128_8192", [128, 256, 512, 1024, 2048, 4096, 8192], [0.001, 0.002, 0.003, 0.005, 0.010]),
          ("N_512_8192", [512, 1024, 2048, 4096, 8192], [0.001, 0.002, 0.003, 0.005])]),
        ("2d_ljsm_Tp100", f"{d_dir}/2d_ljsm_Tp100_N*_p*.dat",
         [("N_128_512", [128, 256, 512]),
          ("N_256_512", [256, 512]),
          ("N_512", [512])],
         [("N_128_512", [128, 256, 512], [0.005, 0.010, 0.015, 0.020])]),
        ("3d_ipl_Tp050", f"{d_dir}/3d_ipl_Tp050_N*_p*.dat",
         [("N_256_1024", [256, 512, 1024]),
          ("N_256_2048", [256, 512, 1024, 2048]),
          ("N_512_2048", [512, 1024, 2048])],
         [("N_256_2048", [256, 512, 1024, 2048], [0.003, 0.005, 0.010, 0.015])]),
    ]
    print("\n=== Small-x Right-Censored Cut & System-Size Sensitivity ===")
    for sname, pat, q_ranges, fx_ranges in tail_specs:
        by_N_s = load_suite(pat)
        q_out = {}
        for rlbl, rNs in q_ranges:
            rNs = [N for N in rNs if N in by_N_s]
            xs = [by_N_s[N]["x1"][(by_N_s[N]["found"]==1)&(by_N_s[N]["x1"]>0)] for N in rNs]
            q_out[rlbl] = {"Ns": rNs, "shape_only": {}, "joint_evt": {}}
            for q in [1.0, 0.50, 0.25, 0.15, 0.10]:
                qkey = f"{q:.2f}"
                q_out[rlbl]["shape_only"][qkey] = rc_weibull_shape_quantile(xs, q, rmode="ceil")
                q_out[rlbl]["joint_evt"][qkey] = rc_weibull_joint_quantile(rNs, xs, q, rmode="ceil")
            if rlbl in ("N_512_4096", "N_512_8192", "N_1024_8192", "N_512", "N_512_2048"):
                q_out[rlbl]["shape_only_reml"] = {
                    f"{q:.2f}": rc_weibull_shape_quantile(xs, q, rmode="ceil", marginal=True)
                    for q in [1.0, 0.50, 0.25]
                }
            if rlbl in ("N_512_4096", "N_512_8192"):
                q_out[rlbl]["shape_only_floor"] = {
                    f"{q:.2f}": rc_weibull_shape_quantile(xs, q, rmode="floor")
                    for q in [0.50, 0.25]
                }
                q_out[rlbl]["fine_quantile_scan"] = {
                    f"{q:.2f}": rc_weibull_shape_quantile(xs, q, rmode="ceil")
                    for q in [1.00, 0.95, 0.90, 0.80, 0.70, 0.60, 0.50, 0.40, 0.30, 0.25, 0.20, 0.15, 0.10]
                }
        per_N_q = {}
        for N in sorted(by_N_s.keys()):
            x = by_N_s[N]["x1"][(by_N_s[N]["found"]==1)&(by_N_s[N]["x1"]>0)]
            per_N_q[str(N)] = {
                f"{q:.2f}": rc_weibull_shape_quantile([x], q, rmode="ceil")
                for q in [1.0, 0.50, 0.25]
            }
        fx_out = {}
        for rlbl, rNs, xcs in fx_ranges:
            rNs = [N for N in rNs if N in by_N_s]
            xs = [by_N_s[N]["x1"][(by_N_s[N]["found"]==1)&(by_N_s[N]["x1"]>0)] for N in rNs]
            fx_out[rlbl] = {"Ns": rNs, "joint_evt": {}, "free_scale": {}}
            for xc in xcs:
                xkey = f"{xc:.4f}"
                rj = rc_weibull_fixed_x(rNs, xs, xc, free_scale=False)
                rf = rc_weibull_fixed_x(rNs, xs, xc, free_scale=True)
                if rj is not None:
                    fx_out[rlbl]["joint_evt"][xkey] = rj
                if rf is not None:
                    fx_out[rlbl]["free_scale"][xkey] = rf
        # sig0-adjusted and (sig0 + e_is)-adjusted quantile cuts for N >= 512
        sig0_q = {}
        sig0_eis_q = {}
        if sname in ("2d_ipl_Tp050", "2d_harm_Tp005"):
            rNs = [N for N in sorted(by_N_s.keys()) if N >= 512]
            xadj_l = []
            xadj2_l = []
            for N in rNs:
                d = by_N_s[N]; m = (d["found"]==1)&(d["x1"]>0)
                x = d["x1"][m]; lx = np.log(x); s0 = d["sig0"][m]; e = d["e_is"][m]
                lr = stats.linregress(s0, lx)
                xadj_l.append(x * np.exp(-lr.slope * s0))
                X2 = np.column_stack([np.ones_like(s0), s0, e])
                b2, *_ = np.linalg.lstsq(X2, lx, rcond=None)
                xadj2_l.append(np.exp(lx - (X2[:,1:] @ b2[1:])))
            sig0_q = {f"{q:.2f}": rc_weibull_shape_quantile(xadj_l, q, rmode="ceil") for q in [1.0, 0.50, 0.25]}
            sig0_eis_q = {f"{q:.2f}": rc_weibull_shape_quantile(xadj2_l, q, rmode="ceil") for q in [1.0, 0.50, 0.25]}
        tail_cuts[sname] = {
            "quantile_cuts": q_out,
            "per_N_quantile_cuts": per_N_q,
            "fixed_x_cuts": fx_out,
            "sig0_adj_N_ge_512": sig0_q,
            "sig0_eis_adj_N_ge_512": sig0_eis_q,
        }
        # Print concise headline check
        for hl in ("N_512_4096", "N_512_8192", "N_512", "N_512_2048"):
            if hl in q_out:
                s1 = q_out[hl]["shape_only"]["1.00"]
                s5 = q_out[hl]["shape_only"]["0.50"]
                s25 = q_out[hl]["shape_only"]["0.25"]
                print(f"  {sname:14s} {hl:10s} (free scale): full={s1['theta']:.3f}+/-{s1['se']:.3f}(p23={s1['p_23']:.2g}) | q=0.50={s5['theta']:.3f}+/-{s5['se']:.3f}(p23={s5['p_23']:.3g}) | q=0.25={s25['theta']:.3f}+/-{s25['se']:.3f}(p23={s25['p_23']:.3g})")

    # Parametric bootstrap test of (theta_q - theta_full) under pure Weibull at N >= 512
    boot_rng = np.random.default_rng(20261227)
    boot_tail = {}
    for sname, rlbl in [("2d_ipl_Tp050", "N_512_4096"), ("2d_harm_Tp005", "N_512_8192")]:
        rNs = tail_cuts[sname]["quantile_cuts"][rlbl]["Ns"]
        Ms = [all_res[sname]["per_N"][N]["M"] for N in rNs]
        obs_full = tail_cuts[sname]["quantile_cuts"][rlbl]["shape_only"]["1.00"]["theta"]
        obs_50 = tail_cuts[sname]["quantile_cuts"][rlbl]["shape_only"]["0.50"]["theta"]
        obs_25 = tail_cuts[sname]["quantile_cuts"][rlbl]["shape_only"]["0.25"]["theta"]
        d50_obs = obs_50 - obs_full
        d25_obs = obs_25 - obs_full
        d50_sim, d25_sim, th25_sim = [], [], []
        for _ in range(500):
            xs_b = [boot_rng.weibull(1.0 + obs_full, size=m) for m in Ms]
            tf = rc_weibull_shape_quantile(xs_b, 1.0, rmode="ceil", compute_ci=False)["theta"]
            t5 = rc_weibull_shape_quantile(xs_b, 0.50, rmode="ceil", compute_ci=False)["theta"]
            t2 = rc_weibull_shape_quantile(xs_b, 0.25, rmode="ceil", compute_ci=False)["theta"]
            d50_sim.append(t5 - tf); d25_sim.append(t2 - tf); th25_sim.append(t2)
        d50_sim = np.array(d50_sim); d25_sim = np.array(d25_sim); th25_sim = np.array(th25_sim)
        boot_tail[sname] = {
            "Ns": rNs, "Ms": Ms, "nboot": 500, "theta_null": float(obs_full),
            "obs_diff_50": float(d50_obs), "null_mean_diff_50": float(d50_sim.mean()),
            "null_sd_diff_50": float(d50_sim.std()),
            "p_one_sided_50": float(np.mean(d50_sim >= d50_obs)),
            "obs_diff_25": float(d25_obs), "null_mean_diff_25": float(d25_sim.mean()),
            "null_sd_diff_25": float(d25_sim.std()),
            "p_one_sided_25": float(np.mean(d25_sim >= d25_obs)),
            "null_bias_q25": float(th25_sim.mean() - obs_full),
        }
        print(f"  [BOOT {sname} {rlbl}] null_bias(q=0.25)={boot_tail[sname]['null_bias_q25']:+.4f} | d50={d50_obs:+.3f}(p={boot_tail[sname]['p_one_sided_50']:.3f}) | d25={d25_obs:+.3f}(p={boot_tail[sname]['p_one_sided_25']:.3f})")

    # ---------- ROBUSTNESS AUDIT (PRIMARY AQS .DAT FILES) ----------
    dat_files = sorted(
        f for f in glob.glob(f"{d_dir}/*.dat")
        if not os.path.basename(f).startswith("val_supp_")
        and not os.path.basename(f).startswith("val_eq_diag_")
    )
    tot_rows = 0; tot_found = 0; tot_low_dback = 0; max_dU_low = 0.0
    low_dback_by_file = {}
    for fp in dat_files:
        _, dd = load_file(fp)
        if dd is None: continue
        tot_rows += int(len(dd["x1"]))
        tot_found += int(np.sum(dd["found"] == 1))
        ml = dd["d_back"] <= 1e-4
        if np.any(ml):
            c = int(np.sum(ml))
            low_dback_by_file[os.path.basename(fp)] = c
            tot_low_dback += c
            max_dU_low = max(max_dU_low, float(np.max(dd["dU_back"][ml])))

    drop_dback = {}
    for sname, pat, fNs in [
        ("2d_harm_Tp005", f"{d_dir}/2d_harm_Tp005_N*_p*.dat", [128, 256, 512, 1024, 2048, 4096]),
        ("2d_ipl_Tp008", f"{d_dir}/2d_ipl_Tp008_N*_p*.dat", [128, 256, 512]),
    ]:
        bs = load_suite(pat)
        xs = [bs[N]["x1"][(bs[N]["found"]==1)&(bs[N]["x1"]>0)&(bs[N]["d_back"]>1e-4)] for N in fNs]
        thj, _, _, _, sej = joint_evt_mle(fNs, xs, None)
        ths, _, ses = joint_scale_free_mle(fNs, xs, None)
        drop_dback[sname] = {"joint_theta": float(thj), "joint_se": float(sej), "shape_theta": float(ths), "shape_se": float(ses)}

    hmin_trunc = {}
    for sname, pat, fNs in [
        ("2d_ipl_Tp050", f"{d_dir}/2d_ipl_Tp050_N*_p*.dat", [128, 256, 512, 1024, 2048]),
        ("2d_harm_Tp005", f"{d_dir}/2d_harm_Tp005_N*_p*.dat", [128, 256, 512, 1024, 2048, 4096]),
    ]:
        bs = load_suite(pat); ms_meta = load_suite_meta(pat)
        xs = [bs[N]["x1"][(bs[N]["found"]==1)&(bs[N]["x1"]>0)] for N in fNs]
        hmins = [float(ms_meta[N]["hmin"]) for N in fNs]
        t2, d2 = left_trunc_shape_mle(xs, [2.0*h for h in hmins])
        t4, d4 = left_trunc_shape_mle(xs, [4.0*h for h in hmins])
        hmin_trunc[sname] = {"2hmin_theta": t2, "2hmin_dropped": d2, "4hmin_theta": t4, "4hmin_dropped": d4}

    cov_adj = {}
    for sname, pat, fNs in [
        ("2d_ipl_Tp050", f"{d_dir}/2d_ipl_Tp050_N*_p*.dat", [128, 256, 512, 1024, 2048]),
        ("2d_harm_Tp005", f"{d_dir}/2d_harm_Tp005_N*_p*.dat", [128, 256, 512, 1024, 2048, 4096]),
        ("3d_ipl_Tp050", f"{d_dir}/3d_ipl_Tp050_N*_p*.dat", [256, 512, 1024]),
    ]:
        bs = load_suite(pat)
        xq, xle = [], []
        for N in fNs:
            d = bs[N]; m = (d["found"]==1)&(d["x1"]>0)
            x = d["x1"][m]; lx = np.log(x); s0 = d["sig0"][m]; e = d["e_is"][m]
            Xq = np.column_stack([np.ones_like(s0), s0, s0**2])
            bq, *_ = np.linalg.lstsq(Xq, lx, rcond=None)
            xq.append(np.exp(lx - (Xq[:,1:] @ bq[1:])))
            Xle = np.column_stack([np.ones_like(s0), s0, e])
            ble, *_ = np.linalg.lstsq(Xle, lx, rcond=None)
            xle.append(np.exp(lx - (Xle[:,1:] @ ble[1:])))
        tq, _, _ = joint_scale_free_mle(fNs, xq, None)
        tle, _, _ = joint_scale_free_mle(fNs, xle, None)
        cov_adj[sname] = {"quad_sig0_shape": float(tq), "lin_sig0_eis_shape": float(tle)}

    # Small-x observed vs expected counts for 2d_ipl_Tp050 (N=128..4096)
    ipl_counts = {}
    if by_050:
        Ns50 = [128, 256, 512, 1024, 2048, 4096]
        xs50 = [by_050[N]["x1"][by_050[N]["found"]==1] for N in Ns50]
        th_f50, A_f50, ll_f50, _, _ = joint_evt_mle(Ns50, xs50, None)
        _, A_23_50, _, _ = joint_evt_mle(Ns50, xs50, 2.0/3.0)
        _, A_12_50, _, _ = joint_evt_mle(Ns50, xs50, 0.5)
        _, ll_cx50, _ = crossover_evt_mle(Ns50, xs50, None, None)
        ipl_counts["crossover_two_dLL_N128_4096"] = float(2.0 * (ll_cx50 - ll_f50))
        for xc in [0.002, 0.001]:
            ipl_counts[f"x_le_{xc:.3f}"] = {
                "obs": int(sum(np.sum(x <= xc) for x in xs50)),
                "exp_free": float(sum(len(x)*(1.0 - np.exp(-N*(xc/A_f50)**(1.0+th_f50))) for N, x in zip(Ns50, xs50))),
                "exp_23": float(sum(len(x)*(1.0 - np.exp(-N*(xc/A_23_50)**(5.0/3.0))) for N, x in zip(Ns50, xs50))),
                "exp_12": float(sum(len(x)*(1.0 - np.exp(-N*(xc/A_12_50)**1.5)) for N, x in zip(Ns50, xs50))),
            }

    # Also check 2d_harm_Tp005 N>=512 lower-tail q=0.25 after dropping d_back<=1e-4 or left-truncating at 2*hmin/4*hmin
    harm_tail_robust = {}
    bs_h = load_suite(f"{d_dir}/2d_harm_Tp005_N*_p*.dat")
    ms_h = load_suite_meta(f"{d_dir}/2d_harm_Tp005_N*_p*.dat")
    hNs512 = [512, 1024, 2048, 4096, 8192]
    xs_h_clean = [bs_h[N]["x1"][(bs_h[N]["found"]==1)&(bs_h[N]["x1"]>0)&(bs_h[N]["d_back"]>1e-4)] for N in hNs512]
    harm_tail_robust["drop_low_dback_N512_8192"] = {
        f"{q:.2f}": rc_weibull_shape_quantile(xs_h_clean, q) for q in [1.0, 0.50, 0.25]
    }
    for mult in [2.0, 4.0]:
        cuts_lr = []
        for N in hNs512:
            x0 = mult * float(ms_h[N]["hmin"])
            x = np.sort(bs_h[N]["x1"][(bs_h[N]["found"]==1)&(bs_h[N]["x1"]>x0)])
            n = len(x); r = max(1, int(np.ceil(0.25 * n)))
            cuts_lr.append((x[:r], float(x[r-1]), x0, r, n - r))
        def nll_lr(th):
            k = 1.0 + th
            if k <= 0.05: return 1e30
            ll = 0.0
            for xi, xc, x0, nin, nout in cuts_lr:
                S = np.sum(xi**k - x0**k) + nout * (xc**k - x0**k)
                if S <= 0: return 1e30
                ll += nin*np.log(k) - nin*np.log(S/nin) + (k-1.0)*np.sum(np.log(xi)) - nin
            return -ll
        rlr = optimize.minimize_scalar(nll_lr, bounds=(-0.5, 4.0), method="bounded", options={"xatol": 1e-10})
        eps_lr = 1e-4
        d2_lr = (nll_lr(rlr.x+eps_lr) - 2*nll_lr(rlr.x) + nll_lr(rlr.x-eps_lr)) / (eps_lr**2)
        p23_lr = float(stats.chi2.sf(max(2*(-rlr.fun - (-nll_lr(2.0/3.0))), 0.0), 1))
        harm_tail_robust[f"left_trunc_{int(mult)}hmin_q025"] = {
            "theta": float(rlr.x), "se": float(1.0/np.sqrt(max(d2_lr, 1e-12))), "p_23": p23_lr
        }

    robustness_audit = {
        "n_files": int(len(dat_files)), "total_rows": tot_rows, "total_found": tot_found,
        "n_low_dback": tot_low_dback, "max_dU_low_dback": max_dU_low,
        "low_dback_by_file": low_dback_by_file,
        "drop_low_dback": drop_dback,
        "hmin_left_truncation": hmin_trunc,
        "harm_N512_tail_robustness": harm_tail_robust,
        "covariate_adjustments": cov_adj,
        "ipl_Tp050_small_x_counts": ipl_counts,
    }

    # ---------- BURR-XII OVERDISPERSION & RESIDUAL GOF (CvM / AD) ----------
    burr_out = {}
    gof_res = {}
    burr_specs = [
        ("2d_ipl_Tp050_N128_2048", f"{d_dir}/2d_ipl_Tp050_N*_p*.dat", [128, 256, 512, 1024, 2048]),
        ("2d_ipl_Tp050_N128_4096", f"{d_dir}/2d_ipl_Tp050_N*_p*.dat", [128, 256, 512, 1024, 2048, 4096]),
        ("2d_ipl_Tp050_N512_4096", f"{d_dir}/2d_ipl_Tp050_N*_p*.dat", [512, 1024, 2048, 4096]),
        ("2d_harm_Tp005_N128_4096", f"{d_dir}/2d_harm_Tp005_N*_p*.dat", [128, 256, 512, 1024, 2048, 4096]),
        ("2d_harm_Tp005_N512_8192", f"{d_dir}/2d_harm_Tp005_N*_p*.dat", [512, 1024, 2048, 4096, 8192]),
        ("2d_ljsm_Tp100_N128_512", f"{d_dir}/2d_ljsm_Tp100_N*_p*.dat", [128, 256, 512]),
        ("3d_ipl_Tp050_N256_2048", f"{d_dir}/3d_ipl_Tp050_N*_p*.dat", [256, 512, 1024, 2048]),
        ("3d_ipl_Tp050_N512_2048", f"{d_dir}/3d_ipl_Tp050_N*_p*.dat", [512, 1024, 2048]),
    ]
    print("\n=== Burr-XII (Gamma-Mixed Weibull) Overdispersion & Residual GOF ===")
    for blbl, pat, bNs in burr_specs:
        bs = load_suite(pat)
        xs = [bs[N]["x1"][(bs[N]["found"]==1)&(bs[N]["x1"]>0)] for N in bNs]
        br = burr_xii_shape_mle(xs)
        burr_out[blbl] = br
        th_sh, _, _ = joint_scale_free_mle(bNs, xs, None)
        k_sh = 1.0 + th_sh
        u_f = np.concatenate([(x**k_sh)/np.mean(x**k_sh) for x in xs])
        u_23 = np.concatenate([(x**(5.0/3.0))/np.mean(x**(5.0/3.0)) for x in xs])
        u_12 = np.concatenate([(x**1.5)/np.mean(x**1.5) for x in xs])
        gof_res[blbl] = {
            "cvm_free_p": float(stats.cramervonmises(u_f, "expon").pvalue),
            "cvm_23_p": float(stats.cramervonmises(u_23, "expon").pvalue),
            "cvm_12_p": float(stats.cramervonmises(u_12, "expon").pvalue),
            "ad_free_stat": float(stats.anderson(u_f, dist="expon").statistic),
            "ad_23_stat": float(stats.anderson(u_23, dist="expon").statistic),
            "ad_12_stat": float(stats.anderson(u_12, dist="expon").statistic),
        }
        print(f"  {blbl:25s}: Weib={br['weib_theta']:.3f} | Burr={br['burr_theta']:.3f} nu={br['burr_nu']:.2f} 2dLL={br['two_dLL_vs_weib']:.2f}(p={br['p_vs_weib']:.3g}) p23={br['p_23']:.3g} | CvM_f={gof_res[blbl]['cvm_free_p']:.3f} AD_f={gof_res[blbl]['ad_free_stat']:.3f}")
    # Covariate-adjusted Burr-XII for 2d_ipl_Tp050 N>=512
    if by_050:
        s0_l, s0e_l = [], []
        for N in [512, 1024, 2048, 4096]:
            d = by_050[N]; m = (d["found"]==1)&(d["x1"]>0)
            x = d["x1"][m]; lx = np.log(x); s0 = d["sig0"][m]; e = d["e_is"][m]
            lr = stats.linregress(s0, lx)
            s0_l.append(x * np.exp(-lr.slope * s0))
            X2 = np.column_stack([np.ones_like(s0), s0, e])
            b2, *_ = np.linalg.lstsq(X2, lx, rcond=None)
            s0e_l.append(np.exp(lx - (X2[:,1:] @ b2[1:])))
        burr_out["2d_ipl_Tp050_N512_4096_sig0_adj"] = burr_xii_shape_mle(s0_l)
        burr_out["2d_ipl_Tp050_N512_4096_sig0_eis_adj"] = burr_xii_shape_mle(s0e_l)

    # Model-free scale-invariant pooled Hill / truncated-Pareto lower-tail check
    hill_out = {}
    for hlbl, pat, hNs in [
        ("2d_ipl_Tp050_N512_4096", f"{d_dir}/2d_ipl_Tp050_N*_p*.dat", [512, 1024, 2048, 4096]),
        ("2d_harm_Tp005_N512_8192", f"{d_dir}/2d_harm_Tp005_N*_p*.dat", [512, 1024, 2048, 4096, 8192]),
        ("3d_ipl_Tp050_N512_2048", f"{d_dir}/3d_ipl_Tp050_N*_p*.dat", [512, 1024, 2048]),
        ("2d_ljsm_Tp100_N128_512", f"{d_dir}/2d_ljsm_Tp100_N*_p*.dat", [128, 256, 512]),
    ]:
        bs = load_suite(pat)
        xs = [bs[N]["x1"][(bs[N]["found"]==1)&(bs[N]["x1"]>0)] for N in hNs]
        hill_out[hlbl] = {f"{q:.2f}": pooled_hill_tail(xs, q) for q in [0.50, 0.35, 0.25, 0.15]}
    tail_cuts["model_free_hill"] = hill_out

    # ---------- SUPPLEMENTAL FOLLOW-UP CHECKS (SEPARATE FROM 42 PRIMARY FILES) ----------
    supp_checks = {}
    sp_ipl = f"{d_dir}/val_supp_2d_ipl_N2048.dat"
    if os.path.exists(sp_ipl) and by_050:
        _, ds = load_file(sp_ipl)
        xs_new = ds["x1"][(ds["found"]==1)&(ds["x1"]>0)]
        xo = by_050[2048]["x1"][by_050[2048]["found"]==1]
        xc2048 = np.concatenate([xo, xs_new])
        comb_512 = [by_050[512]["x1"][by_050[512]["found"]==1],
                    by_050[1024]["x1"][by_050[1024]["found"]==1],
                    xc2048,
                    by_050[4096]["x1"][by_050[4096]["found"]==1]]
        supp_checks["2d_ipl_Tp050_N2048_supp"] = {
            "M_new": int(len(xs_new)), "found_new": int(np.sum(ds["found"]==1)),
            "mean_new": float(np.mean(xs_new)), "ks_vs_orig_p": float(stats.ks_2samp(xo, xs_new).pvalue),
            "new_alone": {f"{q:.2f}": rc_weibull_shape_quantile([xs_new], q) for q in [1.0, 0.50, 0.25]},
            "combined_N2048": {f"{q:.2f}": rc_weibull_shape_quantile([xc2048], q) for q in [1.0, 0.50, 0.25]},
            "combined_N_ge_512": {f"{q:.2f}": rc_weibull_shape_quantile(comb_512, q) for q in [1.0, 0.50, 0.25]},
            "combined_N_ge_512_reml": {f"{q:.2f}": rc_weibull_shape_quantile(comb_512, q, marginal=True) for q in [1.0, 0.50, 0.25]},
        }
    sp_lj = f"{d_dir}/val_supp_2d_ljsm_N1024.dat"
    by_lj = load_suite(f"{d_dir}/2d_ljsm_Tp100_N*_p*.dat")
    if os.path.exists(sp_lj) and by_lj:
        _, ds = load_file(sp_lj)
        xl = ds["x1"][(ds["found"]==1)&(ds["x1"]>0)]
        kl, _, _, skl = weibull_mle_1d(xl)
        xs_512_1024 = [by_lj[512]["x1"][by_lj[512]["found"]==1], xl]
        xs_128_1024 = [by_lj[128]["x1"][by_lj[128]["found"]==1], by_lj[256]["x1"][by_lj[256]["found"]==1], by_lj[512]["x1"][by_lj[512]["found"]==1], xl]
        thj_all, _, _, _, sej_all = joint_evt_mle([128, 256, 512, 1024], xs_128_1024, None)
        supp_checks["2d_ljsm_Tp100_N1024_supp"] = {
            "M": int(len(xl)), "found": int(np.sum(ds["found"]==1)),
            "e_is": float(np.mean(ds["e_is"])), "sig0_std": float(np.std(ds["sig0"])),
            "mean": float(np.mean(xl)), "se_mean": float(np.std(xl, ddof=1)/np.sqrt(len(xl))),
            "median": float(np.median(xl)), "frac_irr0": float(np.mean(ds["irrev0_dr"]>1e-4)),
            "med_pr_inv": float(np.median(ds["pr_inv"])),
            "theta_k_fisher": float(kl - 1.0), "se_k_fisher": float(skl),
            "N1024_alone": {f"{q:.2f}": rc_weibull_shape_quantile([xl], q) for q in [1.0, 0.50, 0.25]},
            "N_512_1024": {f"{q:.2f}": rc_weibull_shape_quantile(xs_512_1024, q) for q in [1.0, 0.50, 0.25]},
            "N_128_1024_joint_theta": float(thj_all), "N_128_1024_joint_se": float(sej_all),
        }
    sp_zs = f"{d_dir}/val_supp_zerosig_N512.dat"
    if os.path.exists(sp_zs) and by_050:
        _, ds = load_file(sp_zs)
        xz = ds["x1"][(ds["found"]==1)&(ds["x1"]>0)]
        xr = by_050[512]["x1"][by_050[512]["found"]==1]
        supp_checks["zerosig_2d_ipl_N512_supp"] = {
            "M": int(len(xz)), "found": int(np.sum(ds["found"]==1)),
            "e_is": float(np.mean(ds["e_is"])), "sig0_std": float(np.std(ds["sig0"])),
            "mean": float(np.mean(xz)), "se_mean": float(np.std(xz, ddof=1)/np.sqrt(len(xz))),
            "rel_shift_vs_raw_N512": float(np.mean(xz)/np.mean(xr) - 1.0),
            "ks_vs_raw_N512_p": float(stats.ks_2samp(xr, xz).pvalue),
            "tail_cuts": {f"{q:.2f}": rc_weibull_shape_quantile([xz], q) for q in [1.0, 0.50, 0.25]},
        }
    sp_08 = f"{d_dir}/val_supp_2d_Tp008_N1024.dat"
    if os.path.exists(sp_08) and by_008:
        _, ds = load_file(sp_08)
        x08_new = ds["x1"][(ds["found"]==1)&(ds["x1"]>0)]
        x08_orig = by_008[1024]["x1"][by_008[1024]["found"]==1]
        x08_c1024 = np.concatenate([x08_orig, x08_new])
        xs08_comb = [by_008[128]["x1"][by_008[128]["found"]==1],
                     by_008[256]["x1"][by_008[256]["found"]==1],
                     by_008[512]["x1"][by_008[512]["found"]==1],
                     x08_c1024]
        kn, _, _, skn = weibull_mle_1d(x08_new)
        kc, _, _, skc = weibull_mle_1d(x08_c1024)
        supp_checks["2d_ipl_Tp008_N1024_supp"] = {
            "M_new": int(len(x08_new)), "found_new": int(np.sum(ds["found"]==1)),
            "mean_new": float(np.mean(x08_new)), "k_new": float(kn), "se_k_new": float(skn),
            "ks_vs_orig_N1024_p": float(stats.ks_2samp(x08_orig, x08_new).pvalue),
            "k_comb_N1024": float(kc), "se_k_comb_N1024": float(skc),
            "combined_right_censored": {
                f"{xc:.3f}": rc_weibull_fixed_x([128, 256, 512, 1024], xs08_comb, xc, free_scale=False)
                for xc in [0.020, 0.025, 0.030, 0.035, 0.040]
            },
        }
    sp_hm = f"{d_dir}/val_supp_2d_harm_N2048.dat"
    by_hm = load_suite(f"{d_dir}/2d_harm_Tp005_N*_p*.dat")
    if os.path.exists(sp_hm) and by_hm:
        _, ds = load_file(sp_hm)
        xh_new = ds["x1"][(ds["found"]==1)&(ds["x1"]>0)]
        xh_orig = by_hm[2048]["x1"][by_hm[2048]["found"]==1]
        xh_c2048 = np.concatenate([xh_orig, xh_new])
        comb_h1024 = [by_hm[1024]["x1"][by_hm[1024]["found"]==1],
                      xh_c2048,
                      by_hm[4096]["x1"][by_hm[4096]["found"]==1],
                      by_hm[8192]["x1"][by_hm[8192]["found"]==1]]
        comb_h512 = [by_hm[512]["x1"][by_hm[512]["found"]==1]] + comb_h1024
        supp_checks["2d_harm_Tp005_N2048_supp"] = {
            "M_new": int(len(xh_new)), "found_new": int(np.sum(ds["found"]==1)),
            "n_low_dback_new": int(np.sum(ds["d_back"]<=1e-4)),
            "mean_new": float(np.mean(xh_new)), "ks_vs_orig_p": float(stats.ks_2samp(xh_orig, xh_new).pvalue),
            "new_alone": {f"{q:.2f}": rc_weibull_shape_quantile([xh_new], q) for q in [1.0, 0.50, 0.25]},
            "combined_N2048": {f"{q:.2f}": rc_weibull_shape_quantile([xh_c2048], q) for q in [1.0, 0.50, 0.25]},
            "combined_N_ge_512": {f"{q:.2f}": rc_weibull_shape_quantile(comb_h512, q) for q in [1.0, 0.50, 0.25]},
            "combined_N_ge_1024": {f"{q:.2f}": rc_weibull_shape_quantile(comb_h1024, q) for q in [1.0, 0.50, 0.25]},
            "combined_N_ge_1024_reml": {f"{q:.2f}": rc_weibull_shape_quantile(comb_h1024, q, marginal=True) for q in [1.0, 0.50, 0.25]},
            "combined_N_ge_1024_joint": {f"{q:.2f}": rc_weibull_joint_quantile([1024, 2048, 4096, 8192], comb_h1024, q) for q in [1.0, 0.50, 0.25]},
        }

    out = {
        "suites": all_res, "validation": val, "zerosig_paired": zerosig_paired,
        "equilibration_proof": eq_proof, "eq_comparison": eq_comp, "bothdirs": bothdirs_info,
        "tp008_crossover": tp008_cx, "tail_cuts": tail_cuts,
        "bootstrap_tail_shift": boot_tail, "burr_xii_overdispersion": burr_out,
        "gof_residuals": gof_res, "robustness_audit": robustness_audit,
        "supplemental_checks": supp_checks,
        "convergence": conv, "eig_check": eig_info,
    }
    with open(os.path.join(r_dir, "master_summary.json"), "w") as fp:
        json.dump(out, fp, indent=2, allow_nan=False)

    # ---------- FIGURES ----------
    # Fig 1: 4-panel overview
    fig, axes = plt.subplots(2, 2, figsize=(12, 9.4), dpi=140)
    ax_a, ax_b, ax_c, ax_d = axes.ravel()
    palette = {
        "2d_ipl_Tp050": ("#1f77b4", "o", "2D IPL $r^{-12}$ ($T_p=0.50$, eq.)"),
        "2d_harm_Tp005": ("#ff7f0e", "s", "2D Harmonic ($T_p=0.05$, eq.)"),
        "3d_ipl_Tp050": ("#2ca02c", "^", "3D IPL $r^{-12}$ ($T_p=0.50$, fixed mc=200)"),
        "2d_ipl_Tp008": ("#d62728", "D", "2D IPL $r^{-12}$ ($T_p=0.08$, eq. deep)"),
        "2d_ljsm_Tp100": ("#9467bd", "v", "2D KA-LJ smooth ($T_p=1.00$, fixed MD)"),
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

    # Fig 2: Forest plot comparing whole-distribution and small-x cut / large-N theta across suites
    fig, ax = plt.subplots(figsize=(11.8, 6.2), dpi=140)
    names = list(all_res.keys())
    y = np.arange(len(names), dtype=float)
    ylabels = []
    def _pl_xerr(entry):
        th = entry["theta"]; lo, hi = entry["pl_ci95"]
        return [[th - lo], [hi - th]]
    for i, name in enumerate(names):
        if name == "2d_ipl_Tp008" and tp008_cx:
            rc25 = tp008_cx["right_censored"].get("0.025")
            rc30 = tp008_cx["right_censored"].get("0.030")
            rc40 = tp008_cx["right_censored"].get("0.040")
            if rc25:
                ax.errorbar(rc25["theta"], i + 0.20, xerr=_pl_xerr(rc25), fmt="P", color="#8c564b", capsize=3, ms=6,
                            label=rf"$T_p=0.08$ RC $x\leq 0.025$ ($p_{{2/3}}={rc25['p_23']:.3f}$, 95% PL-CI)")
            if rc30:
                ax.errorbar(rc30["theta"], i, xerr=_pl_xerr(rc30), fmt="D", color="#d62728", capsize=3, ms=6,
                            label=rf"$T_p=0.08$ RC $x\leq 0.030$ ($p_{{2/3}}={rc30['p_23']:.3f}$, 95% PL-CI)")
            if rc40:
                ax.errorbar(rc40["theta"], i - 0.20, xerr=_pl_xerr(rc40), fmt="X", color="#e377c2", capsize=3, ms=6,
                            label=rf"$T_p=0.08$ RC $x\leq 0.040$ ($p_{{2/3}}={rc40['p_23']:.3f}$, 95% PL-CI)")
            ylabels.append("2D IPL $r^{-12}$ ($T_p=0.08$, eq.\ncensored small-$x$)")
            continue
        fm = all_res[name]["fit_all"] if name == "2d_ljsm_Tp100" else (all_res[name]["fit_main"] or all_res[name]["fit_all"])
        ax.errorbar(fm["shape_only"]["theta"], i + 0.24, xerr=1.96*fm["shape_only"]["se"], fmt="o", color="#1f77b4", capsize=3, ms=5.5,
                    label="Full-dist. shape-only $\\theta_k$ (95% CI)" if i==0 else None)
        ax.errorbar(fm["joint"]["theta"], i + 0.08, xerr=1.96*fm["joint"]["se"], fmt="s", color="#d62728", capsize=3, ms=5.5,
                    label="Full-dist. joint EVT-Weibull (95% CI)" if i==0 else None)
        ax.errorbar(fm["wls"]["mean"]["theta"], i - 0.08, xerr=1.96*fm["wls"]["mean"]["se_theta"], fmt="^", color="#2ca02c", capsize=3, ms=5.5,
                    label=r"WLS $\langle x_1\rangle$ $\theta_{\rm FSS}$ (95% CI)" if i==0 else None)
        # Overlay small-x cut / largest-N sensitivity with exact 95% profile-likelihood CIs
        if name == "2d_ipl_Tp050":
            q25 = tail_cuts[name]["quantile_cuts"]["N_512_4096"]["shape_only"]["0.25"]
            ax.errorbar(q25["theta"], i - 0.25, xerr=_pl_xerr(q25), fmt="*", color="#9467bd", capsize=3, ms=8,
                        label=r"Lowest 25% at $N\geq 512$ (free scale, 95% PL-CI)")
        elif name == "2d_harm_Tp005":
            q25 = tail_cuts[name]["quantile_cuts"]["N_512_8192"]["shape_only"]["0.25"]
            ax.errorbar(q25["theta"], i - 0.25, xerr=_pl_xerr(q25), fmt="*", color="#9467bd", capsize=3, ms=8)
        elif name == "3d_ipl_Tp050":
            q25 = tail_cuts[name]["quantile_cuts"]["N_512_2048"]["shape_only"]["0.25"]
            ax.errorbar(q25["theta"], i - 0.25, xerr=_pl_xerr(q25), fmt="*", color="#9467bd", capsize=3, ms=8)
        elif name == "2d_ljsm_Tp100":
            n512 = tail_cuts[name]["quantile_cuts"]["N_512"]["shape_only"]["1.00"]
            ax.errorbar(n512["theta"], i - 0.25, xerr=_pl_xerr(n512), fmt="h", color="#ff7f0e", capsize=3, ms=6.5,
                        label=r"KA-LJ $N=512$ alone (95% PL-CI)")
        ns_lbl = f"$N={fm['Ns'][0]}..{fm['Ns'][-1]}$"
        ylabels.append(f"{palette[name][2]}\n({ns_lbl})")
    ax.axvline(2.0/3.0, color="k", ls="--", lw=1.3, label=r"$\theta=2/3$ (cubic NQE)")
    ax.axvline(0.5, color="k", ls=":", lw=1.3, label=r"$\theta=1/2$ (Lin-Wyart MF)")
    ax.axvline(1.0/3.0, color="gray", ls="-.", lw=1.1, label=r"$\theta=1/3$")
    ax.set_yticks(y); ax.set_yticklabels(ylabels, fontsize=8.8)
    ax.set_xlabel(r"Fitted Weibull / small-$x$ exponent $\theta$"); ax.set_xlim(-0.02, 1.12)
    ax.set_title("Finite-size Weibull exponents vs small-$x$ cut and large-$N$ sensitivity")
    ax.legend(fontsize=7.5, bbox_to_anchor=(1.02, 0.5), loc="center left", borderaxespad=0.0)
    ax.grid(True, axis="x", alpha=0.3)
    plt.tight_layout(); plt.savefig(os.path.join(f_dir, "fig2_forest.png"), bbox_inches="tight"); plt.close()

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

    # Fig 4: 4-panel small-x cut & system-size sensitivity + Tp=0.08 cutoff scan
    fig, axes = plt.subplots(2, 2, figsize=(12.0, 9.2), dpi=140)
    b1, b2, b3, b4 = axes.ravel()
    qs_fine = [1.00, 0.90, 0.80, 0.70, 0.60, 0.50, 0.40, 0.30, 0.25, 0.20, 0.15, 0.10]
    for sname, rlbl, col, mk, lbl in [
        ("2d_ipl_Tp050", "N_512_4096", "#1f77b4", "o", "2D IPL ($N\\geq 512$)"),
        ("2d_harm_Tp005", "N_512_8192", "#ff7f0e", "s", "2D Harmonic ($N\\geq 512$)"),
    ]:
        qd = tail_cuts[sname]["quantile_cuts"][rlbl]["fine_quantile_scan"]
        ys = [qd[f"{q:.2f}"]["theta"] for q in qs_fine]
        es = [qd[f"{q:.2f}"]["se"] for q in qs_fine]
        b1.errorbar(qs_fine, ys, yerr=es, fmt=mk+"-", color=col, capsize=2.5, ms=4.8, lw=1.5, label=lbl)
    qs_coarse = [1.0, 0.50, 0.25, 0.15, 0.10]
    for sname, rlbl, col, mk, lbl in [
        ("2d_ipl_Tp050", "N_128_4096", "#6baed6", "o", "2D IPL ($N\\geq 128$)"),
        ("3d_ipl_Tp050", "N_512_2048", "#2ca02c", "^", "3D IPL ($N\\geq 512$)"),
    ]:
        qd = tail_cuts[sname]["quantile_cuts"][rlbl]["shape_only"]
        ys = [qd[f"{q:.2f}"]["theta"] for q in qs_coarse]
        es = [qd[f"{q:.2f}"]["se"] for q in qs_coarse]
        ls = "--" if "128" in rlbl else "-"
        b1.errorbar(qs_coarse, ys, yerr=es, fmt=mk+ls, color=col, capsize=2.5, ms=5.0, lw=1.3, label=lbl)
    b1.axhline(2.0/3.0, color="k", ls="--", lw=1.1, label=r"$\theta=2/3$")
    b1.axhline(0.5, color="k", ls=":", lw=1.1, label=r"$\theta=1/2$")
    b1.set_xscale("log"); b1.invert_xaxis()
    b1.set_xticks([1.0, 0.70, 0.50, 0.35, 0.25, 0.15, 0.10])
    b1.set_xticklabels(["100%", "70%", "50%", "35%", "25%", "15%", "10%"])
    b1.set_xlabel("Lowest threshold quantile kept per $N$ (Type-II right-censored)")
    b1.set_ylabel(r"Shape-only $\hat\theta$ (free scale per $N$, $\pm 1\sigma$)")
    b1.set_title("(a) Dependence on small-$x$ quantile cut ($N\\geq 512$ vs $N\\geq 128$)")
    b1.set_ylim(-0.05, 1.05); b1.legend(fontsize=7.5); b1.grid(True, alpha=0.25)

    # (b) Absolute fixed-x right-censored cuts (free scale per N)
    for sname, rlbl, col, mk, lbl in [
        ("2d_ipl_Tp050", "N_128_4096", "#1f77b4", "o", "2D IPL ($N\\geq 128$)"),
        ("2d_ipl_Tp050", "N_512_4096", "#08306b", "d", "2D IPL ($N\\geq 512$)"),
        ("2d_harm_Tp005", "N_128_8192", "#ff7f0e", "s", "2D Harmonic ($N\\geq 128$)"),
        ("2d_harm_Tp005", "N_512_8192", "#b35806", "v", "2D Harmonic ($N\\geq 512$)"),
    ]:
        fxd = tail_cuts[sname]["fixed_x_cuts"][rlbl]["free_scale"]
        xcs = sorted(float(k) for k in fxd.keys())
        ys = [fxd[f"{x:.4f}"]["theta"] for x in xcs]
        es = [fxd[f"{x:.4f}"]["se"] for x in xcs]
        b2.errorbar(xcs, ys, yerr=es, fmt=mk+"-", color=col, capsize=3, ms=5.5, lw=1.3, label=lbl)
    b2.axhline(2.0/3.0, color="k", ls="--", lw=1.1, label=r"$\theta=2/3$")
    b2.axhline(0.5, color="k", ls=":", lw=1.1, label=r"$\theta=1/2$")
    b2.set_xscale("log"); b2.invert_xaxis()
    b2.set_xlabel(r"Fixed right-censoring cutoff $x_c$")
    b2.set_ylabel(r"Right-censored $\hat\theta$ (free scale per $N$, $\pm 1\sigma$)")
    b2.set_title("(b) Dependence on fixed threshold cutoff $x \\leq x_c$")
    b2.set_ylim(-0.05, 1.05); b2.legend(fontsize=7.5); b2.grid(True, which="both", alpha=0.25)

    # (c) Size dependence: full-dist vs lowest-25% per N for 2D ensembles
    for sname, col, mk, lbl in [
        ("2d_ipl_Tp050", "#1f77b4", "o", "2D IPL full"),
        ("2d_harm_Tp005", "#ff7f0e", "s", "2D Harmonic full"),
        ("2d_ljsm_Tp100", "#9467bd", "v", "2D KA-LJ full"),
    ]:
        pN = tail_cuts[sname]["per_N_quantile_cuts"]
        Ns_p = sorted(int(k) for k in pN.keys() if int(k) >= 128)
        y1 = [pN[str(N)]["1.00"]["theta"] for N in Ns_p]
        e1 = [pN[str(N)]["1.00"]["se"] for N in Ns_p]
        b3.errorbar(Ns_p, y1, yerr=e1, fmt=mk+"-", color=col, capsize=3, ms=5.5, lw=1.4, label=lbl)
    # Also show 2D IPL lowest-50% per N
    pN_i = tail_cuts["2d_ipl_Tp050"]["per_N_quantile_cuts"]
    Ns_i = [128, 256, 512, 1024, 2048, 4096]
    b3.errorbar(Ns_i, [pN_i[str(N)]["0.50"]["theta"] for N in Ns_i],
                yerr=[pN_i[str(N)]["0.50"]["se"] for N in Ns_i],
                fmt="o--", color="#08306b", capsize=3, ms=5, lw=1.2, alpha=0.85, label="2D IPL lowest 50%")
    b3.axhline(2.0/3.0, color="k", ls="--", lw=1.1, label=r"$\theta=2/3$")
    b3.axhline(0.5, color="k", ls=":", lw=1.1, label=r"$\theta=1/2$")
    b3.set_xscale("log"); b3.set_xlabel("$N$"); b3.set_ylabel(r"Per-$N$ $\hat\theta$ ($\pm 1\sigma$)")
    b3.set_title("(c) System-size drift in 2D ensembles (incl. KA-LJ to $N=512$)")
    b3.set_ylim(-0.05, 1.25); b3.legend(fontsize=7.3); b3.grid(True, which="both", alpha=0.25)

    # (d) Deeply annealed Tp=0.08 right-censored cutoff scan (exact 95% PL-CIs)
    if tp008_cx and tp008_cx.get("right_censored"):
        rcd = tp008_cx["right_censored"]
        xcs = sorted(float(k) for k in rcd.keys())
        ths = np.array([rcd[f"{x:.3f}"]["theta"] for x in xcs])
        los = np.array([rcd[f"{x:.3f}"]["pl_ci95"][0] for x in xcs])
        his = np.array([rcd[f"{x:.3f}"]["pl_ci95"][1] for x in xcs])
        p23s = [rcd[f"{x:.3f}"]["p_23"] for x in xcs]
        b4.errorbar(xcs, ths, yerr=[ths - los, his - ths], fmt="D-", color="#d62728", capsize=3, ms=6, lw=1.5, label=r"Joint EVT RC $\hat\theta$ (exact 95% PL-CI)")
        for xv, hi_v, pv in zip(xcs, his, p23s):
            b4.annotate(f"$p_{{2/3}}={pv:.3f}$", (xv, hi_v), textcoords="offset points", xytext=(0, 5),
                        ha="center", fontsize=7.5, bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.8))
        b4.axhline(2.0/3.0, color="k", ls="--", lw=1.1, label=r"$\theta=2/3$")
        b4.axhline(0.5, color="k", ls=":", lw=1.1, label=r"$\theta=1/2$")
        b4.axhline(1.0/3.0, color="gray", ls="-.", lw=1.0, label=r"$\theta=1/3$")
        b4.set_xlabel(r"Right-censoring cutoff $x_c$ ($T_p=0.08$, $N=128..1024$)")
        b4.set_ylabel(r"Censored $\hat\theta$ (exact 95% PL-CI)")
        b4.set_title(r"(d) Equilibrated $T_p=0.08$ right-censored cutoff scan")
        b4.set_ylim(min(-0.05, float(np.min(los)) - 0.08), max(1.05, float(np.max(his)) + 0.18)); b4.legend(fontsize=7.5, loc="lower right"); b4.grid(True, alpha=0.25)
    plt.tight_layout(); plt.savefig(os.path.join(f_dir, "fig4_tail_cuts.png")); plt.close()

    # Fig 5: Equilibration convergence proof (e_IS, e_liq, Fs(2pi, t))
    if eq_proof:
        fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3), dpi=140)
        e1, e2, e3 = axes.ravel()
        if "2d_ipl_Tp050_hot_N256" in eq_proof:
            r50 = eq_proof["2d_ipl_Tp050_hot_N256"]["rows"]
            sw = [r["sweeps"] for r in r50]
            ei = [r["e_is"] for r in r50]; sei = [r["se_eis"] for r in r50]
            fs = [r["Fs_2pi"] for r in r50]
            e1.errorbar(sw, ei, yerr=sei, fmt="o-", color="#1f77b4", capsize=3, label=r"$e_{\rm IS}(t)$")
            e1.axvline(3000, color="r", ls=":", lw=1.2, label="Production (3000 sw)")
            e1.set_xscale("log"); e1.set_xlabel("Swap MC sweeps $t$"); e1.set_ylabel(r"$\langle e_{\rm IS}\rangle$")
            e1.set_title(r"(a) 2D IPL $T_p=0.50$ ($N=256$)"); e1.grid(True, which="both", alpha=0.25)
            e1b = e1.twinx()
            e1b.plot(sw, fs, "s--", color="#2ca02c", alpha=0.8, ms=4, label=r"$F_s(2\pi,t)$")
            e1b.set_ylabel(r"$F_s(2\pi,t)$", color="#2ca02c"); e1b.set_ylim(-0.05, 1.05)
            h1, l1 = e1.get_legend_handles_labels(); h2, l2 = e1b.get_legend_handles_labels()
            e1.legend(h1 + h2, l1 + l2, fontsize=7.5, loc="upper right")
        if "2d_ipl_Tp008_hot_N256" in eq_proof:
            r08h = eq_proof["2d_ipl_Tp008_hot_N256"]["rows"]
            swh = [r["sweeps"] for r in r08h]
            e2.errorbar(swh, [r["e_is"] for r in r08h], yerr=[r["se_eis"] for r in r08h], fmt="o-", color="#d62728", capsize=3, label=r"Hot start ($T=2.0\to0.14\to0.08$)")
            if "2d_ipl_Tp008_cold_N256" in eq_proof:
                r08c = eq_proof["2d_ipl_Tp008_cold_N256"]["rows"]
                swc = [r["sweeps"] for r in r08c]
                e2.errorbar(swc, [r["e_is"] for r in r08c], yerr=[r["se_eis"] for r in r08c], fmt="s--", color="#1f77b4", capsize=3, label=r"Cold start ($T=0.05\to0.08$)")
            e2.axvline(20000, color="k", ls=":", lw=1.2, label="Production (20000 sw)")
            e2.set_xscale("log"); e2.set_xlabel("Swap MC sweeps $t$"); e2.set_ylabel(r"$\langle e_{\rm IS}\rangle$")
            e2.set_title(r"(b) 2D IPL $T_p=0.08$ hot vs cold ($N=256$)")
            e2.legend(fontsize=7.2, loc="upper right"); e2.grid(True, which="both", alpha=0.25)
            e2b = e2.twinx()
            e2b.plot(swh, [r["Fs_2pi"] for r in r08h], "^:", color="#2ca02c", alpha=0.75, ms=4)
            e2b.set_ylabel(r"$F_s(2\pi,t)$ (hot)", color="#2ca02c"); e2b.set_ylim(-0.05, 1.05)
        if "2d_harm_Tp005_N256" in eq_proof:
            rh = eq_proof["2d_harm_Tp005_N256"]["rows"]
            swm = [r["sweeps"] for r in rh]
            e3.errorbar(swm, [r["e_is"] for r in rh], yerr=[r["se_eis"] for r in rh], fmt="o-", color="#ff7f0e", capsize=3, label=r"$e_{\rm IS}(t)$")
            e3.axvline(200, color="r", ls=":", lw=1.2, label="Production (200 sw)")
            e3.set_xscale("log"); e3.set_xlabel("Swap MC sweeps $t$"); e3.set_ylabel(r"$\langle e_{\rm IS}\rangle$")
            e3.set_title(r"(c) 2D Harmonic $T_p=0.05$ ($N=256$)")
            e3.legend(fontsize=7.5, loc="upper right"); e3.grid(True, which="both", alpha=0.25)
        plt.tight_layout(); plt.savefig(os.path.join(f_dir, "fig5_equilibration.png")); plt.close()
    print(f"\nWrote {r_dir}/master_summary.json and figs/fig1..5.png")


if __name__ == "__main__":
    main()
