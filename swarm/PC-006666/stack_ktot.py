#!/usr/bin/env python3
"""Clean, unsmeared stacked-spectrum break analysis for PC-006666!
Stacks in:
  (A) k_tot * rho_i = (2*pi*f*rho_i) / V_rel  (eliminates sin(theta_BV) smearing!)
  (B) k_perp * rho_i restricted to narrow theta_BV in [25, 55] deg (quasi-oblique, no smearing!)
  (C) k_tot * rho_i inside FIXED conv_fac_s tertiles (replicating McIntyre conditioning with stacked SNR!)
Fits sharp 3PL with min_width_dex=0.22 (fixing aT=2.2 vs aK=3.6 inversion!), smooth 3PL (n=4),
and non-parametric slope crossings (2.2, 2.5, 2.8), with encounter-cluster bootstrap CIs!
"""

import os, sys, json, time, argparse
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
from refit_from_npz import fit_sharp_3pl_clean, fit_smooth_3pl_clean

DATA = os.path.join(SCRIPT_DIR, "data", "psp_spectra_E01_E23_refit.csv.gz")
PSD = os.path.join(SCRIPT_DIR, "data", "psp_spectra_E01_E23_refit_psd.npz")
OUT_JSON = os.path.join(SCRIPT_DIR, "stacked_results.json")
FIG_PATH = os.path.join(SCRIPT_DIR, "figures", "fig5_stacked_spectra.png")


def build_mat(df_sub, p07, rw, freqs, x_grid, use_sin=False, norm_x=(0.03, 0.08)):
    idxs = df_sub.index.to_numpy()
    lxg = np.log10(x_grid)
    mat = np.full((len(idxs), len(x_grid)), np.nan)
    for k, i in enumerate(idxs):
        row = df_sub.iloc[k]
        V = row["V_rel_kms"]; rho = row["rho_i_perp_km"]; nf = row["noise_floor"]
        fac = np.sin(np.deg2rad(row["theta_bv_deg"])) if use_sin else 1.0
        xi = (2.0 * np.pi * fac * rho / V) * freqs
        pi = p07[i].astype(np.float64)
        ok = np.isfinite(pi) & (pi > 0) & (~rw[i]) & (freqs >= 0.025) & (freqs <= 20.0)
        if np.isfinite(nf) and nf > 0:
            bad = (freqs > 1.0) & (pi < 10.0 * nf)
            if np.any(bad):
                ok &= (freqs < float(freqs[bad].min()))
        if ok.sum() < 12:
            continue
        lx = np.log10(xi[ok]); lp = np.log10(pi[ok])
        ins = (lxg >= lx.min()) & (lxg <= lx.max())
        if ins.sum() < 10:
            continue
        lpi = np.interp(lxg[ins], lx, lp)
        nm = (x_grid[ins] >= norm_x[0]) & (x_grid[ins] <= norm_x[1])
        ref = float(np.mean(lpi[nm])) if nm.sum() >= 2 else float(np.mean(lpi[:3]))
        mat[k, ins] = lpi - ref
    return mat


def fit_one_stack(x_grid, mat, min_cnt=10, x_range=(0.02, 2.5), f_rt=1.0, fit_smooth=True):
    cnt = np.sum(np.isfinite(mat), axis=0)
    gm = np.full(mat.shape[1], np.nan, dtype=np.float64)
    valid_c = cnt >= min_cnt
    if np.any(valid_c):
        gm[valid_c] = 10.0 ** np.nanmean(mat[:, valid_c], axis=0)
    m = np.isfinite(gm) & (gm > 0) & (x_grid >= x_range[0]) & (x_grid <= x_range[1])
    if m.sum() < 18:
        return None, gm, cnt
    xg = x_grid[m]; sg = gm[m]
    sh = fit_sharp_3pl_clean(xg, sg, min_width_dex=0.22, f_rt=f_rt)
    sm2 = fit_smooth_3pl_clean(xg, sg, n=2.0, min_width_dex=0.22, init=sh) if (fit_smooth and sh) else None
    sm4 = fit_smooth_3pl_clean(xg, sg, n=4.0, min_width_dex=0.22, init=sh) if (fit_smooth and sh) else None
    # Non-parametric local slope crossing (5-point smooth ~0.2 dex)
    lx = np.log10(xg); lp = np.log10(sg)
    ker = np.ones(5) / 5.0
    lps = np.convolve(lp, ker, mode="valid"); lxs = lx[2:-2]
    sl = -np.gradient(lps, lxs)
    def cross(th):
        for j in range(1, len(sl)):
            if sl[j - 1] < th <= sl[j]:
                f = (th - sl[j - 1]) / max(sl[j] - sl[j - 1], 1e-9)
                return float(10 ** (lxs[j - 1] + f * (lxs[j] - lxs[j - 1])))
        return np.nan
    return {
        "sh_k1": sh["f1"] if sh else np.nan, "sh_k2": sh["f2"] if sh else np.nan,
        "sh_aI": sh["aI"] if sh else np.nan, "sh_aT": sh["aT"] if sh else np.nan, "sh_aK": sh["aK"] if sh else np.nan,
        "sm2_k1": sm2["f1"] if sm2 else np.nan, "sm2_aT": sm2["aT"] if sm2 else np.nan, "sm2_aK": sm2["aK"] if sm2 else np.nan,
        "sm4_k1": sm4["f1"] if sm4 else np.nan, "sm4_aT": sm4["aT"] if sm4 else np.nan,
        "sl22": cross(2.2), "sl25": cross(2.5), "sl28": cross(2.8),
        "max_slope": float(np.nanmax(sl)),
        "k_at_maxsl": float(10 ** lxs[int(np.nanargmax(sl))]),
    }, gm, cnt


def run_suite(df_sub, p07, rw, freqs, x_grid, edges, label, use_sin=False, boot_B=150):
    norm_x = (0.015, 0.04) if use_sin else (0.03, 0.09)
    xr = (0.01, 1.5) if use_sin else (0.02, 2.8)
    frt = 0.5 if use_sin else 1.0
    bins_out, plot_specs = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        b = df_sub[(df_sub["abs_sc"] >= lo) & (df_sub["abs_sc"] < hi)]
        if len(b) < 20:
            continue
        mat = build_mat(b, p07, rw, freqs, x_grid, use_sin=use_sin, norm_x=norm_x)
        res, gm, cnt = fit_one_stack(x_grid, mat, min_cnt=max(8, len(b) // 4), x_range=xr, f_rt=frt)
        if res is None:
            continue
        # Quick encounter-cluster bootstrap for sh_k1 & sl25
        rng = np.random.default_rng(42)
        encs = b["enc"].unique()
        cl = {e: np.where(b["enc"].to_numpy() == e)[0] for e in encs}
        shb, sm2b, sl25b, aTb = [], [], [], []
        if boot_B > 0 and len(encs) >= 4:
            for _ in range(boot_B):
                picks = rng.choice(encs, size=len(encs), replace=True)
                ii = np.concatenate([cl[e] for e in picks])
                rb, _, _ = fit_one_stack(x_grid, mat[ii], min_cnt=max(6, len(ii) // 5), x_range=xr, f_rt=frt, fit_smooth=True)
                if rb:
                    shb.append(rb["sh_k1"]); sm2b.append(rb["sm2_k1"]); sl25b.append(rb["sl25"]); aTb.append(rb["sh_aT"])
        sc_med = float(b["abs_sc"].median())
        rec = {
            "sc_lo": float(lo), "sc_hi": float(hi), "sc_med": sc_med, "one_m_sc": float(1.0 - sc_med),
            "n": int(len(b)), "n_enc": int(len(encs)),
            "r_med": float(b["r_rs"].median()), "beta_med": float(b["beta_i"].median()),
            "conv_med": float(b["conv_fac_s"].median()), "theta_med": float(b["theta_bv_deg"].median()),
        }
        rec.update(res)
        if shb:
            rec["sh_k1_ci95"] = [float(np.nanpercentile(shb, 2.5)), float(np.nanpercentile(shb, 97.5))]
            rec["sm2_k1_ci95"] = [float(np.nanpercentile(sm2b, 2.5)), float(np.nanpercentile(sm2b, 97.5))]
            rec["sl25_ci95"] = [float(np.nanpercentile(sl25b, 2.5)), float(np.nanpercentile(sl25b, 97.5))]
            rec["sh_aT_ci95"] = [float(np.nanpercentile(aTb, 2.5)), float(np.nanpercentile(aTb, 97.5))]
        bins_out.append(rec)
        plot_specs.append((sc_med, len(b), gm, cnt, rec))
    slopes = {}
    for kc in ("sh_k1", "sm2_k1", "sm4_k1", "sl22", "sl25", "sl28"):
        xs = [np.log10(r["one_m_sc"]) for r in bins_out if np.isfinite(r.get(kc, np.nan)) and r[kc] > 0]
        ys = [np.log10(r[kc]) for r in bins_out if np.isfinite(r.get(kc, np.nan)) and r[kc] > 0]
        slopes[kc] = float(np.polyfit(xs, ys, 1)[0]) if len(xs) >= 3 else np.nan
    wls_slopes = {}
    for kc, cc in (("sh_k1", "sh_k1_ci95"), ("sm2_k1", "sm2_k1_ci95"), ("sl25", "sl25_ci95")):
        valid = [
            r for r in bins_out
            if np.isfinite(r.get(kc, np.nan)) and r[kc] > 0
            and cc in r and len(r[cc]) == 2 and r[cc][0] > 0 and r[cc][1] > r[cc][0]
        ]
        if len(valid) >= 3:
            xv = np.array([np.log10(r["one_m_sc"]) for r in valid], dtype=float)
            yv = np.array([np.log10(r[kc]) for r in valid], dtype=float)
            sev = np.array([(np.log10(r[cc][1]) - np.log10(r[cc][0])) / (2.0 * 1.96) for r in valid], dtype=float)
            wv = 1.0 / (sev ** 2)
            Xv = np.column_stack([np.ones(len(xv)), xv])
            Wv = np.diag(wv)
            beta = np.linalg.solve(Xv.T @ Wv @ Xv, Xv.T @ Wv @ yv)
            cov = np.linalg.inv(Xv.T @ Wv @ Xv)
            sb = float(np.sqrt(cov[1, 1]))
            chi2 = float(np.sum(wv * (yv - Xv @ beta) ** 2))
            df_w = int(len(xv) - 2)
            wls_slopes[kc] = {
                "b": float(beta[1]),
                "se": sb,
                "z_vs_025": float((beta[1] - 0.25) / sb),
                "chi2": chi2,
                "df": df_w,
                "p_chi2": float(1.0 - stats.chi2.cdf(chi2, df_w)) if df_w > 0 else np.nan,
            }
    print(f"\n=== {label} | slopes vs log(1-|sc|): { {k: round(v,3) for k,v in slopes.items()} } ===")
    if wls_slopes:
        print("  WLS slopes:", {k: f"{v['b']:+.4f}±{v['se']:.4f} (z={v['z_vs_025']:+.2f})" for k, v in wls_slopes.items()})
    for r in bins_out:
        print(f"  |sc|=[{r['sc_lo']:.2f},{r['sc_hi']:.2f}] (med={r['sc_med']:.2f}, n={r['n']:3d}, r={r['r_med']:.1f}, th={r['theta_med']:.1f}, conv={r['conv_med']:.3f}): "
              f"sh_k1={r['sh_k1']:.3f} sl22={r['sl22']:.3f} sl25={r['sl25']:.3f} aI={r['sh_aI']:.2f} aT={r['sh_aT']:.2f} aK={r['sh_aK']:.2f} maxsl={r['max_slope']:.2f}")
    return {"label": label, "bins": bins_out, "slopes": slopes, "wls_slopes": wls_slopes}, plot_specs


def main():
    ap = argparse.ArgumentParser(description="Unsmeared stacked-spectrum break analysis for PC-006666.")
    ap.add_argument("--data", type=str, default=DATA)
    ap.add_argument("--psd", type=str, default=PSD)
    ap.add_argument("--out-json", type=str, default=OUT_JSON)
    ap.add_argument("--out-fig", type=str, default=FIG_PATH)
    args = ap.parse_args()

    t0 = time.time()
    df = pd.read_csv(args.data)
    npz = np.load(args.psd)
    assert len(df) == len(npz["t0"]) and np.allclose(df["t0"].to_numpy(), npz["t0"])
    freqs = npz["freqs"]; p07 = npz["psd_07"]; rw = npz["rw_flag"]
    df["abs_sc"] = df["sigma_c"].abs()
    df["conv_fac_s"] = 2.0 * np.pi * df["rho_i_perp_km"] / df["V_rel_kms"]
    df["sp_lh_band_avg"] = df["sp_lh_signed"]
    df["sp_lh_eff"] = df["sp_lh_mc"] if "sp_lh_mc" in df.columns else df["sp_lh_signed"]

    xg_tot = np.geomspace(0.012, 3.5, 68)
    xg_perp = np.geomspace(0.008, 2.0, 68)
    edges6 = [0.0, 0.35, 0.55, 0.72, 0.83, 0.91, 0.985]
    edges4 = [0.0, 0.45, 0.70, 0.85, 0.985]

    base = df[(df["beta_i"] <= 0.5) & (df["sp_lh_eff"] < 0.5) & (df["abs_sc"] < 0.985) & df["sigma_c"].notna()].copy()
    base_ba = df[(df["beta_i"] <= 0.5) & (df["sp_lh_band_avg"] < 0.5) & (df["abs_sc"] < 0.985) & df["sigma_c"].notna()].copy()
    allb = df[(df["sp_lh_eff"] < 0.5) & (df["abs_sc"] < 0.985) & df["sigma_c"].notna()].copy()
    out = {}

    out["ktot_beta05"], main_specs = run_suite(base, p07, rw, freqs, xg_tot, edges6, "k_tot*rho_i | beta<=0.5, McIntyre sp_LH<0.5", use_sin=False, boot_B=150)
    out["ktot_beta05_bandavg"], _ = run_suite(base_ba, p07, rw, freqs, xg_tot, edges6, "k_tot*rho_i | beta<=0.5, band-avg proxy<0.5", use_sin=False, boot_B=150)
    out["ktot_all_beta"], _ = run_suite(allb, p07, rw, freqs, xg_tot, edges6, "k_tot*rho_i | all beta, McIntyre sp_LH<0.5", use_sin=False, boot_B=100)
    out["ktot_beta_gt05"], _ = run_suite(df[(df["beta_i"]>0.5)&(df["sp_lh_eff"]<0.5)&(df["abs_sc"]<0.985)], p07, rw, freqs, xg_tot, edges4, "k_tot*rho_i | beta>0.5, McIntyre sp_LH<0.5", use_sin=False, boot_B=0)
    out["kperp_narrow_th"], _ = run_suite(base[(base["theta_bv_deg"]>=25)&(base["theta_bv_deg"]<=55)], p07, rw, freqs, xg_perp, edges4, "k_perp*rho_i | beta<=0.5, theta in [25,55]", use_sin=True, boot_B=100)

    # Fixed conv_fac_s tertiles in k_tot*rho_i
    cq = np.quantile(base["conv_fac_s"], [0.0, 1/3, 2/3, 1.0])
    out["ktot_conv_tertiles"] = {}
    for k in range(3):
        sub_c = base[(base["conv_fac_s"] >= cq[k]) & (base["conv_fac_s"] <= cq[k + 1] + 1e-9)]
        rc, _ = run_suite(sub_c, p07, rw, freqs, xg_tot, edges4, f"k_tot*rho_i | conv T{k+1} [{cq[k]:.3f},{cq[k+1]:.3f}]s", use_sin=False, boot_B=80)
        out["ktot_conv_tertiles"][f"T{k+1}"] = rc

    # Epoch split
    out["ktot_E01_E10"], _ = run_suite(base[base["enc"]<=10], p07, rw, freqs, xg_tot, edges4, "k_tot*rho_i | E01-E10, beta<=0.5", use_sin=False, boot_B=0)
    out["ktot_E12_E23"], _ = run_suite(base[base["enc"]>=12], p07, rw, freqs, xg_tot, edges4, "k_tot*rho_i | E12-E23, beta<=0.5", use_sin=False, boot_B=0)

    # Bin-7 conversion-factor tail (conv >= 0.256 s, matching top octile of QC low-ICW sample): rho_i vs d_i normalization
    tail_b7 = allb[allb["conv_fac_s"] >= 0.256].copy()
    edges_b7 = [0.0, 0.45, 0.72, 0.985]
    out["ktot_bin7_tail_rho"], _ = run_suite(tail_b7, p07, rw, freqs, xg_tot, edges_b7, "k_tot*rho_i | conv>=0.256s (bin-7 tail)", use_sin=False, boot_B=0)
    tail_b7_di = tail_b7.copy()
    tail_b7_di["rho_i_perp_km"] = tail_b7_di["d_i_km"]
    out["ktot_bin7_tail_di"], _ = run_suite(tail_b7_di, p07, rw, freqs, xg_tot, edges_b7, "k_tot*d_i | conv>=0.256s (bin-7 tail)", use_sin=False, boot_B=0)

    out_dir = os.path.dirname(os.path.abspath(args.out_json))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(args.out_json, "w") as f:
        json.dump(out, f, indent=2)

    # Figure 5: Unsmeared stacked spectra in k_tot*rho_i + break vs (1-|sigma_c|)
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25, "figure.dpi": 150})
    fig, ax = plt.subplots(1, 2, figsize=(11.4, 4.4))
    cmap = plt.cm.plasma(np.linspace(0.08, 0.88, len(main_specs)))
    for k, (sc_med, n, gm, cnt, rec) in enumerate(main_specs):
        m = np.isfinite(gm) & (cnt >= max(8, n // 4)) & (xg_tot >= 0.02) & (xg_tot <= 2.5)
        ax[0].plot(xg_tot[m], gm[m] * (xg_tot[m] ** 1.67), lw=1.8, color=cmap[k],
                   label=rf"$|\sigma_c|={sc_med:.2f}$ ($n={n}$, $\alpha_T={rec['sh_aT']:.2f}$)")
        if np.isfinite(rec["sh_k1"]):
            yv = np.interp(rec["sh_k1"], xg_tot[m], gm[m] * (xg_tot[m] ** 1.67))
            ax[0].plot([rec["sh_k1"]], [yv], "o", color=cmap[k], ms=6, mec="k", mew=0.6)
    ax[0].set_xscale("log"); ax[0].set_yscale("log")
    ax[0].set_xlim(0.02, 2.5)
    ax[0].set_xlabel(r"$k_{\rm tot} \rho_i = 2\pi f_{\rm sc}\rho_i / V_{\rm rel}$")
    ax[0].set_ylabel(r"Compensated $P_B \cdot (k_{\rm tot}\rho_i)^{5/3}$ [norm.]")
    ax[0].set_title(r"(a) Unsmeared stacked PSP spectra ($\beta_i\leq 0.5,\ \sigma_p^{\rm LH}<0.5$)")
    ax[0].legend(fontsize=7.3, loc="lower left")

    bs = out["ktot_beta05"]["bins"]
    x1m = np.array([r["one_m_sc"] for r in bs])
    for kc, cc, lbl, clr, mk in [("sh_k1", "sh_k1_ci95", "Sharp 3PL (stacked)", "#1f77b4", "o"),
                                  ("sl25", "sl25_ci95", "Slope = 2.5 crossing", "#d62728", "s")]:
        ys = np.array([r[kc] for r in bs])
        los = np.array([r[cc][0] for r in bs]); his = np.array([r[cc][1] for r in bs])
        ax[1].errorbar(x1m, ys, yerr=[np.maximum(0, ys - los), np.maximum(0, his - ys)],
                       fmt=f"{mk}-", color=clr, capsize=3, ms=5.5,
                       label=rf"{lbl} ($\hat\gamma={out['ktot_beta05']['slopes'][kc]:+.2f}$)")
    xg = np.geomspace(0.05, 0.95, 60)
    yref = np.nanmedian([r["sh_k1"] for r in bs]); xref = np.median(x1m)
    ax[1].plot(xg, yref * (xg / xref) ** 0.25, "k--", lw=1.4, label=r"$(1-|\sigma_c|)^{1/4}$")
    ax[1].plot(xg, yref * (xg / xref) ** 0.50, "purple", ls=":", lw=1.2, label=r"$(1-|\sigma_c|)^{1/2}$")
    ax[1].set_xscale("log"); ax[1].set_yscale("log")
    ax[1].set_xlabel(r"$1 - |\sigma_c|$"); ax[1].set_ylabel(r"$k_{{\rm tot},1}\rho_i$ (stacked)")
    ax[1].set_title(r"(b) Stacked break vs $1 - |\sigma_c|$ (95% enc. boot)")
    ax[1].legend(fontsize=7.3)
    fig.tight_layout()
    os.makedirs(os.path.dirname(os.path.abspath(args.out_fig)), exist_ok=True)
    fig.savefig(args.out_fig)
    plt.close(fig)
    print(f"\nDONE in {time.time()-t0:.1f}s -> {args.out_json} + {args.out_fig}")


if __name__ == "__main__":
    main()
