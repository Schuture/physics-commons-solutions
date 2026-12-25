#!/usr/bin/env python3
"""Comprehensive statistical analysis & publication-quality figures for PC-011571."""
import glob
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run_dispersion as rd


def weighted_csn_mle_upper(omegas, weights, wmax, cfg_idx=None, n_boot=400, seed=0):
    """Weighted MLE for p(w) ~ w^beta on (0, wmax] with sample-level cluster bootstrap CI."""
    mask = (omegas > 1e-4) & (omegas <= wmax) & (weights > 0.0) & np.isfinite(weights)
    w = omegas[mask]
    wt = weights[mask]
    ci = cfg_idx[mask] if cfg_idx is not None else None
    wsum = float(np.sum(wt))
    if wsum <= 0 or len(w) < 8:
        return dict(wsum=wsum, n=int(len(w)), beta=np.nan, se_boot=np.nan, ci95=[np.nan, np.nan], dlogL_4_vs_35=np.nan, ks=np.nan)
    lr = np.log(wmax / w)
    s = float(np.sum(wt * lr))
    bp1 = wsum / s
    beta_hat = bp1 - 1.0
    def logL(b):
        return wsum * np.log(b + 1.0) - (b + 1.0) * s - wsum * np.log(wmax)
    # Weighted KS statistic
    order = np.argsort(w)
    ws, wts = w[order], wt[order]
    cdf_emp = np.cumsum(wts) / wsum
    cdf_emp_prev = cdf_emp - wts / wsum
    cdf_th = (ws / wmax) ** bp1
    ks = float(np.max(np.maximum(np.abs(cdf_emp - cdf_th), np.abs(cdf_th - cdf_emp_prev))))

    # Cluster bootstrap over configs
    ci95 = [np.nan, np.nan]
    se_boot = np.nan
    if ci is not None and n_boot > 0:
        uniq = np.unique(ci)
        if len(uniq) >= 6:
            # Pre-aggregate (sum wt, sum wt*lr) per config -> instant bootstrap!
            c_w = np.zeros(len(uniq))
            c_s = np.zeros(len(uniq))
            cmap = {c: i for i, c in enumerate(uniq)}
            idx_m = np.array([cmap[c] for c in ci])
            np.add.at(c_w, idx_m, wt)
            np.add.at(c_s, idx_m, wt * lr)
            rng = np.random.default_rng(seed)
            boots = []
            nu = len(uniq)
            for _ in range(n_boot):
                pick = rng.integers(0, nu, size=nu)
                sw = float(np.sum(c_w[pick]))
                ss = float(np.sum(c_s[pick]))
                if sw > 0 and ss > 0:
                    boots.append(sw / ss - 1.0)
            if len(boots) >= 20:
                boots = np.array(boots)
                se_boot = float(np.std(boots, ddof=1))
                ci95 = [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))]
    return dict(
        wsum=wsum, n=int(len(w)), beta=float(beta_hat),
        se_boot=se_boot, ci95=ci95,
        dlogL_4_vs_35=float(logL(4.0) - logL(3.5)),
        dAIC_4_vs_35=float(-2.0 * (logL(4.0) - logL(3.5))),  # negative favors 4.0!
        ks=ks,
    )


def weighted_csn_mle_band(omegas, weights, wmin, wmax, cfg_idx=None, n_boot=400, seed=0):
    """Truncated power-law MLE p(w) ~ w^beta on [wmin, wmax] (for mixed regime!).
    Uses exact Newton solve of E[ln w] = d/db [ln((wmax^(b+1) - wmin^(b+1))/(b+1))]."""
    mask = (omegas >= wmin) & (omegas <= wmax) & (weights > 0.0) & np.isfinite(weights)
    w = omegas[mask]; wt = weights[mask]
    ci = cfg_idx[mask] if cfg_idx is not None else None
    wsum = float(np.sum(wt))
    if wsum <= 0 or len(w) < 15:
        return dict(wsum=wsum, n=int(len(w)), beta=np.nan, ci95=[np.nan, np.nan], dlogL_4_vs_35=np.nan)
    lw = np.log(w); a = np.log(wmin); b = np.log(wmax)
    # Shift x = ln(w/wmin) in [0, D], D = ln(wmax/wmin), theta = beta + 1
    D = b - a
    x = lw - a
    mean_x = float(np.sum(wt * x) / wsum)
    def g(th):
        # E[x] for p(x) ~ exp(th * x) on [0, D]
        if abs(th * D) < 1e-6:
            return 0.5 * D + th * D * D / 12.0
        # Use stable formulation depending on sign of th
        if th > 0:
            em = np.exp(-th * D)
            return D / (1.0 - em) - 1.0 / th
        ep = np.exp(th * D)
        return -D * ep / (1.0 - ep) - 1.0 / th
    def solve_theta(mx):
        lo, hi = -10.0, 25.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if g(mid) < mx: lo = mid
            else: hi = mid
        return 0.5 * (lo + hi)
    def logL(beta, sw, sx):
        th = beta + 1.0
        if abs(th * D) < 1e-6:
            lnZ = np.log(D) + 0.5 * th * D
        elif th > 0:
            lnZ = th * D + np.log((1.0 - np.exp(-th * D)) / th)
        else:
            lnZ = np.log((np.exp(th * D) - 1.0) / th)
        return th * sx - sw * lnZ
    sx_tot = float(np.sum(wt * x))
    beta_hat = solve_theta(mean_x) - 1.0
    dlogL = float(logL(4.0, wsum, sx_tot) - logL(3.5, wsum, sx_tot))
    ci95 = [np.nan, np.nan]; se_boot = np.nan
    if ci is not None and n_boot > 0:
        uniq = np.unique(ci)
        if len(uniq) >= 6:
            c_w = np.zeros(len(uniq)); c_x = np.zeros(len(uniq))
            cmap = {c: i for i, c in enumerate(uniq)}
            idx_m = np.array([cmap[c] for c in ci])
            np.add.at(c_w, idx_m, wt); np.add.at(c_x, idx_m, wt * x)
            rng = np.random.default_rng(seed)
            boots = []
            for _ in range(n_boot):
                pick = rng.integers(0, len(uniq), size=len(uniq))
                sw = float(np.sum(c_w[pick])); sx = float(np.sum(c_x[pick]))
                if sw > 0:
                    boots.append(solve_theta(sx / sw) - 1.0)
            if len(boots) >= 20:
                boots = np.array(boots)
                se_boot = float(np.std(boots, ddof=1))
                ci95 = [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))]
    return dict(wsum=wsum, n=int(len(w)), beta=float(beta_hat), se_boot=se_boot, ci95=ci95, dlogL_4_vs_35=dlogL)


def bond_tail_mle(blam_all, n_cfg, n_bond_per_cfg, cfg_max_last=None):
    """Exact lower-truncated Pareto MLE p(lam) ~ lam^-alpha on [lmin, inf), beta_Q = 2*alpha - 3.
    Automatically enforces lmin > max_cfg(lam_K) so zero modes are missing!"""
    if len(blam_all) < 20:
        return None
    if cfg_max_last is None:
        # Assume blam_all packed n_bond_per_cfg per cfg (if exact)
        if len(blam_all) == n_cfg * n_bond_per_cfg:
            B = blam_all.reshape(n_cfg, n_bond_per_cfg)
            kth = B.min(axis=1)
            lmin_safe = float(np.percentile(kth, 99.0)) * 1.02
        else:
            lmin_safe = float(np.percentile(blam_all, 60.0))
    else:
        lmin_safe = cfg_max_last * 1.02
    x = blam_all[blam_all >= lmin_safe]
    if len(x) < 15:
        return dict(n=int(len(x)), lmin=lmin_safe, beta=np.nan)
    lr = np.log(x / lmin_safe)
    alpha_hat = 1.0 + len(x) / float(np.sum(lr))
    se_alpha = (alpha_hat - 1.0) / np.sqrt(len(x))
    beta_hat = 2.0 * alpha_hat - 3.0
    se_beta = 2.0 * se_alpha
    # Log-likelihood comparison alpha=3.5 (beta=4) vs alpha=3.25 (beta=3.5)
    def ll(a):
        return len(x) * np.log(a - 1.0) - a * float(np.sum(lr)) - len(x) * np.log(lmin_safe)
    return dict(n=int(len(x)), lmin=lmin_safe, alpha=float(alpha_hat), beta=float(beta_hat),
                se_beta=float(se_beta), dlogL_4_vs_35=float(ll(3.5) - ll(3.25)))


def calibrate_cr_baseline(d):
    """Fit ideal plane-wave CR energy fraction w_cr_PW(w) = b2 * w^2 + b4 * w^4 from pw_cr_mean."""
    sc = d["scalars"]
    cT = float(sc[:, 17].mean())
    cL = float(sc[:, 19].mean())
    k = d["pw_k"]; pol = d["pw_pol"]; wcr = d["pw_cr_mean"]
    if len(k) == 0:
        return 0.0, 0.0
    w_bare = np.where(pol == 0, cT, cL) * k
    mask = (pol == 0) & (k < 1.2) & (wcr < 0.8)
    if mask.sum() < 3:
        return 0.0, 0.0
    # Fit wcr = b2 * k^2 + b4 * k^4 (use k directly for pol=0, since w ~ cT*k!)
    ks = k[mask]
    X = np.column_stack([ks ** 2, ks ** 4])
    coef, _, _, _ = np.linalg.lstsq(X, wcr[mask], rcond=None)
    return float(max(coef[0], 0.0)), float(coef[1])


def w_cr_excess(d):
    sc = d["scalars"]
    cT = float(sc[:, 17].mean())
    b2, b4 = calibrate_cr_baseline(d)
    k_est = d["omegas"] / max(cT, 1e-6)
    base = np.clip(b2 * k_est ** 2 + b4 * k_est ** 4, 0.0, 0.99)
    return np.clip((d["w_cr"] - base) / (1.0 - base), 0.0, 1.0), (b2, b4)


def build_report(npz_dir, out_json, fig_dir):
    os.makedirs(fig_dir, exist_ok=True)
    files = sorted(glob.glob(os.path.join(npz_dir, "*.npz")))
    data = {}
    for fp in files:
        tag = os.path.splitext(os.path.basename(fp))[0]
        data[tag] = dict(np.load(fp, allow_pickle=True))

    report = {"ensembles": {}, "wsf_collapse": {}, "subtraction": {}, "eh_comparison": {}}

    for tag, d in sorted(data.items()):
        sc = d["scalars"]
        N = int(round(sc[:, 0].mean()))
        L = float(sc[:, 1].mean())
        n_cfg = int(d["n_cfg"][0])
        cT = float(sc[:, 17].mean())
        cL = float(sc[:, 19].mean())
        wT1 = cT * 2.0 * np.pi / L
        wL1 = cL * 2.0 * np.pi / L
        om = d["omegas"]; ci = d["cfg_idx"]
        pr = d["PR"]; wnpwb = d["w_nonPW_band"]; wnpw4 = d["w_nonPW_4"]
        wap = d["w_Aproj"]; wapd = d["w_Aproj_d"] if "w_Aproj_d" in d else np.zeros_like(om)
        wphm = d["w_PHM"]; sb = d["s_bond"]
        wcre, cr_coef = w_cr_excess(d)
        # Bond-strain excess weight: phonon floor ~ median s_bond near wT1
        m_near = (om >= 0.85 * wT1) & (om <= 1.25 * wT1)
        sb_floor = float(np.median(sb[m_near])) if m_near.sum() > 10 else 0.5
        # Soft continuous excess above acoustic floor (smooth sigmoid-like ratio in [0,1])
        w_sb = np.clip((sb - 1.5 * sb_floor) / (sb + 1e-6), 0.0, 1.0)

        # (a) Raw spectrum strictly below 0.85*wT1, 0.90*wT1, 0.70*wT1, 0.60*wT1
        raw_fits = {}
        for frac in (0.60, 0.75, 0.85, 0.95):
            raw_fits[f"{frac:.2f}wT1"] = weighted_csn_mle_upper(om, np.ones_like(om), frac * wT1, ci, n_boot=400, seed=11)
        # Fixed physical upper cutoff (for cross-N comparison in mixed regime!)
        # (b) Weighted original-eigenvector fits in MIXED regime [0.02, w_hi]
        #     Use w_hi = min(0.55, 0.85 * max_om_complete) where max_om_complete = min_cfg(max(om))
        max_om_complete = float(min(om[ci == c].max() for c in range(n_cfg)))
        w_lo_mix = min(wT1 * 0.5, max_om_complete * 0.25)
        w_hi_mix = min(0.60, 0.90 * max_om_complete)
        w_hi_below = 0.85 * wT1

        mixed_fits = {}
        weight_defs = {
            "raw_all": np.ones_like(om),
            "PR<0.02": (pr < 0.02).astype(float),
            "PR<0.05": (pr < 0.05).astype(float),
            "PR<0.10": (pr < 0.10).astype(float),
            "PR<0.20": (pr < 0.20).astype(float),
            "w_CR_exc": wcre,
            "w_nonPW_band": wnpwb,
            "w_s_bond": w_sb,
            "w_Aproj": wap,
            "w_Aproj_d": wapd,
        }
        if int(d["phm_n_cfg"][0]) > 0:
            phm_mask = ci < int(d["phm_n_cfg"][0])
            weight_defs["w_PHM_proj"] = np.where(phm_mask, wphm, 0.0)
        for wn, wt in weight_defs.items():
            # Fit below 0.9*wT1 AND inside the strongly mixed regime [wT1, w_hi_mix] (when w_hi_mix > 1.4*wT1)
            f_up = weighted_csn_mle_upper(om, wt, w_hi_mix, ci, n_boot=300, seed=21)
            f_mix = weighted_csn_mle_band(om, wt, wT1, w_hi_mix, ci, n_boot=300, seed=22) if w_hi_mix > 1.35 * wT1 else None
            # Also below 0.85*wT1 (cleanest non-mixed region!)
            f_sub = weighted_csn_mle_upper(om, wt, w_hi_below, ci, n_boot=300, seed=23)
            mixed_fits[wn] = dict(upper=f_up, mixed_band=f_mix, sub_wT1=f_sub)

        # Standalone PHM spectrum fit
        phm_fit = None
        if len(d["phm_freqs"]) >= 20:
            pf = d["phm_freqs"]
            phm_fit = {
                "0.45": weighted_csn_mle_upper(pf, np.ones_like(pf), 0.45),
                "0.60": weighted_csn_mle_upper(pf, np.ones_like(pf), 0.60),
                "0.80": weighted_csn_mle_upper(pf, np.ones_like(pf), 0.80),
            }
        # Standalone bond-operator A eigenvalue tail
        blam_fit = bond_tail_mle(d["blam"], n_cfg, 30)

        # Low-k acoustic dispersion from exact eigenvector projections
        pw_disp = {"T": [], "L": []}
        if len(d["pw_k"]) > 0:
            for pol_idx, pn in ((0, "T"), (1, "L")):
                uk = np.unique(np.round(d["pw_k"][d["pw_pol"] == pol_idx], 8))
                for kv in uk[:12]:
                    mm = (d["pw_pol"] == pol_idx) & (np.abs(d["pw_k"] - kv) < 1e-6)
                    ovm = float(d["pw_ov_mean"][mm].mean())
                    wfm = float(d["pw_wf_mean"][mm].mean())
                    if ovm > 0.70:
                        pw_disp[pn].append([float(kv), wfm, ovm])

        report["ensembles"][tag] = dict(
            N=N, L=L, n_cfg=n_cfg,
            e_IS_mean=float(sc[:, 2].mean()), e_IS_se=float(sc[:, 2].std(ddof=1) / np.sqrt(n_cfg)),
            p_mean=float(sc[:, 3].mean()), z_mean=float(sc[:, 9].mean()),
            psi6_mean=float(sc[:, 8].mean()), frms_max=float(sc[:, 7].max()),
            K=float(sc[:, 10].mean()), G_simple=float(sc[:, 11].mean()), G_pure=float(sc[:, 12].mean()),
            cT=cT, cL=cL, wT1=wT1, wL1=wL1,
            max_om_complete=max_om_complete, w_hi_mix=w_hi_mix,
            frac_neg_cfg=float((sc[:, 22] > 0).mean()),
            frac_eh_sym_unst=float((sc[:, 20] < 0).mean()),
            frac_eh_uni_unst=float((sc[:, 21] < 0).mean()),
            sb_floor=sb_floor, cr_baseline_coef=list(cr_coef),
            raw_sub_wT1=raw_fits,
            weighted_fits=mixed_fits,
            phm_fit=phm_fit,
            blam_fit=blam_fit,
            pw_disp=pw_disp,
        )

    with open(out_json, "w") as f:
        json.dump(report, f, indent=2)
    print(f"[report saved] {out_json}")
    # Print compact summary table
    print("\n=== SUMMARY TABLE (beta_hat [95% CI], dlogL(4 vs 3.5)) ===")
    for tag, r in sorted(report["ensembles"].items()):
        f85 = r["raw_sub_wT1"]["0.85wT1"]
        fcr = r["weighted_fits"]["w_CR_exc"]["mixed_band"] or r["weighted_fits"]["w_CR_exc"]["upper"]
        fnpw = r["weighted_fits"]["w_nonPW_band"]["mixed_band"] or r["weighted_fits"]["w_nonPW_band"]["upper"]
        fsb = r["weighted_fits"]["w_s_bond"]["mixed_band"] or r["weighted_fits"]["w_s_bond"]["upper"]
        fap = r["weighted_fits"]["w_Aproj"]["mixed_band"] or r["weighted_fits"]["w_Aproj"]["upper"]
        fapd = r["weighted_fits"]["w_Aproj_d"]["mixed_band"] or r["weighted_fits"]["w_Aproj_d"]["upper"]
        bl = r["blam_fit"]
        print(f"{tag:18s} N={r['N']:5d} n={r['n_cfg']:3d} wT1={r['wT1']:.3f} eIS={r['e_IS_mean']:.4f} ehU={r['frac_eh_uni_unst']:.2f} | "
              f"raw(<.85wT1)={f85['beta']:.2f} (n={f85['n']:4d}, dL={f85['dlogL_4_vs_35']:+.1f}) | "
              f"CR={fcr['beta']:.2f} nPW={fnpw['beta']:.2f} sb={fsb['beta']:.2f} Ap={fap['beta']:.2f} Ad={fapd['beta']:.2f} | "
              f"A_tail={(bl['beta'] if bl else np.nan):.2f}")


if __name__ == "__main__":
    build_report(sys.argv[1], sys.argv[2], sys.argv[3])
