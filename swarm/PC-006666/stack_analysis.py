#!/usr/bin/env python3
"""High-SNR stacked-spectrum break analysis for PC-006666.

Bypasses single-interval 3PL fitting failures (aK > aT + 0.1) by normalizing each
Morlet wavelet PSD to dimensionless wavenumber x = k_perp * rho_i = (2*pi*f*sin(theta)/V_rel)*rho_i
(and also x_di = k_perp * d_i), stacking geometric-mean spectra inside joint bins of
(|sigma_c|, beta_i, 2*pi*rho_i/V_rel, r_rs, sp_lh_eff), and fitting sharp & smooth 3PL
breaks + slope-crossing breaks directly to the ultra-low-noise stacked spectra!

Computes encounter-cluster bootstrap 95% CIs on the break exponent gamma directly
from the stacked spectra (and also tests unconditional vs fixed-conv_fac vs low-ICW!).
"""

import os
import sys
import json
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
from spectral_engine import fit_sharp_3pl, fit_smooth_3pl, fit_single_2pl

DEFAULT_FIG_DIR = os.path.join(SCRIPT_DIR, "figures")


def build_stacked_spectrum(df_sub, npz_psd, freqs, x_grid, scale_col="rho_i_perp_km",
                           norm_x=(0.015, 0.04), snr_min=15.0):
    """Interpolate each interval's masked PSD onto common k_perp*scale grid x_grid,
    normalize to mean power in norm_x, mask RW spikes and low-SNR points, return geometric mean PSD."""
    idxs = df_sub.index.to_numpy()
    log_xg = np.log10(x_grid)
    mat = np.full((len(idxs), len(x_grid)), np.nan, dtype=np.float64)
    p07 = npz_psd["psd_07"]
    rw = npz_psd["rw_flag"] if "rw_flag" in npz_psd else np.zeros_like(p07, dtype=bool)
    for k, i in enumerate(idxs):
        row = df_sub.iloc[k]
        V = row["V_rel_kms"]
        sinth = np.sin(np.deg2rad(row["theta_bv_deg"]))
        sc = row[scale_col]
        nf = row["noise_floor"]
        if not (np.isfinite(V) and V > 0 and sinth > 0.01 and np.isfinite(sc) and sc > 0):
            continue
        x_i = (2.0 * np.pi * sinth / V) * freqs * sc
        pi = p07[i].astype(np.float64)
        ok = np.isfinite(pi) & (pi > 0) & (~rw[i]) & (freqs >= 0.025) & (freqs <= 16.0)
        if np.isfinite(nf) and nf > 0:
            bad = (freqs > 0.5) & (pi < snr_min * nf)
            if np.any(bad):
                ok &= (freqs < float(freqs[bad].min()))
        if ok.sum() < 12:
            continue
        lx = np.log10(x_i[ok])
        lp = np.log10(pi[ok])
        # Interpolate only inside observed support
        in_supp = (log_xg >= lx.min()) & (log_xg <= lx.max())
        if in_supp.sum() < 10:
            continue
        lpi = np.interp(log_xg[in_supp], lx, lp)
        # Normalize to mean log power in norm_x (fallback: lowest valid 5 bins)
        nm = (x_grid[in_supp] >= norm_x[0]) & (x_grid[in_supp] <= norm_x[1])
        if nm.sum() >= 2:
            ref = float(np.mean(lpi[nm]))
        else:
            ref = float(np.mean(lpi[:3]))
        mat[k, in_supp] = lpi - ref
    cnt = np.sum(np.isfinite(mat), axis=0)
    gmean = np.full(mat.shape[1], np.nan, dtype=np.float64)
    ok_c = cnt >= 10
    if np.any(ok_c):
        gmean[ok_c] = 10.0 ** np.nanmean(mat[:, ok_c], axis=0)
    return gmean, cnt, mat


def fit_stack(x_grid, spec, cnt, min_cnt=15, x_fit_range=(0.008, 0.8)):
    m = np.isfinite(spec) & (spec > 0) & (cnt >= min_cnt) & (x_grid >= x_fit_range[0]) & (x_grid <= x_fit_range[1])
    if m.sum() < 18:
        return None
    xg = x_grid[m]; sg = spec[m]
    sh = fit_sharp_3pl(xg, sg)
    sm4 = fit_smooth_3pl(xg, sg, n=4.0, init=sh) if sh else None
    sm2 = fit_smooth_3pl(xg, sg, n=2.0, init=sh) if sh else None
    # Local slope crossing at -d log P / d log x = 2.3 and 2.5
    lx = np.log10(xg); lp = np.log10(sg)
    ker = np.ones(5) / 5.0
    lps = np.convolve(lp, ker, mode="valid")
    lxs = lx[2:-2]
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
        "sm4_k1": sm4["f1"] if sm4 else np.nan, "sm4_aT": sm4["aT"] if sm4 else np.nan,
        "sm2_k1": sm2["f1"] if sm2 else np.nan, "sm2_aT": sm2["aT"] if sm2 else np.nan,
        "sl22_k1": cross(2.2), "sl25_k1": cross(2.5),
        "n_pts": int(m.sum()), "max_slope": float(np.nanmax(sl)),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=os.path.join(SCRIPT_DIR, "data", "psp_spectra_E01_E23_refit.csv.gz"))
    ap.add_argument("--psd", default=os.path.join(SCRIPT_DIR, "data", "psp_spectra_E01_E23_refit_psd.npz"))
    ap.add_argument("--out-json", default=os.path.join(SCRIPT_DIR, "stacked_kperp_legacy.json"))
    ap.add_argument("--out-fig", default=os.path.join(DEFAULT_FIG_DIR, "fig5_stacked_kperp_legacy.png"))
    ap.add_argument("--boot-B", type=int, default=400)
    args = ap.parse_args()

    df = pd.read_csv(args.data)
    npz = np.load(args.psd)
    assert len(df) == len(npz["t0"]) and np.allclose(df["t0"].to_numpy(), npz["t0"]), "CSV/NPZ row misalignment!"
    freqs = npz["freqs"]
    # Physical LH polarity is -sp_mean; in stream_spectra (updated) sp_lh_signed = -sp_w already!
    # Double check sign on high-|sc| beta<=0.5 just in case:
    df["abs_sc"] = df["sigma_c"].abs()
    df["conv_fac_s"] = 2.0 * np.pi * df["rho_i_perp_km"] / df["V_rel_kms"]
    if "sp_lh_mc" in df.columns:
        df["sp_lh_eff"] = df["sp_lh_mc"]
    else:
        hi_b = df[(df["abs_sc"] > 0.6) & (df["beta_i"] <= 0.5)]
        if len(hi_b) > 10 and hi_b["sp_lh_signed"].mean() < 0:
            print("Flipping sp_lh_signed sign to make physical LH positive!")
            df["sp_lh_eff"] = -df["sp_lh_signed"]
        else:
            df["sp_lh_eff"] = df["sp_lh_signed"]

    x_grid = np.geomspace(0.004, 1.5, 72)
    sc_edges = [0.0, 0.30, 0.50, 0.68, 0.80, 0.89, 0.985]
    # Primary low-beta, low-ICW stacked test
    mask_base = (df["beta_i"] <= 0.5) & (df["sp_lh_eff"] < 0.5) & (df["abs_sc"] < 0.985) & df["sigma_c"].notna()
    base_df = df[mask_base].copy()
    print(f"Stacked-spectrum base (beta<=0.5, sp_LH<0.5): n={len(base_df)} across {base_df['enc'].nunique()} enc")

    def run_sc_stack(sub_df, label, scale_col="rho_i_perp_km", edges=sc_edges, do_boot=False):
        bins_out = []
        spec_list = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            b = sub_df[(sub_df["abs_sc"] >= lo) & (sub_df["abs_sc"] < hi)]
            if len(b) < 20:
                continue
            gm, cnt, mat = build_stacked_spectrum(b, npz, freqs, x_grid, scale_col=scale_col)
            fs_res = fit_stack(x_grid, gm, cnt, min_cnt=max(10, len(b) // 4))
            if fs_res is None:
                continue
            sc_med = float(b["abs_sc"].median())
            rec = {
                "sc_lo": lo, "sc_hi": hi, "sc_med": sc_med, "one_m_sc": 1.0 - sc_med,
                "n": int(len(b)), "r_med": float(b["r_rs"].median()),
                "beta_med": float(b["beta_i"].median()), "conv_med": float(b["conv_fac_s"].median()),
                "tau_med": float(b["tau_ie"].median()), "theta_med": float(b["theta_bv_deg"].median()),
            }
            rec.update(fs_res)
            # Bootstrap CI on stacked k1 over encounters (if requested)
            if do_boot:
                rng = np.random.default_rng(42)
                encs = b["enc"].unique()
                cl_rows = {e: np.where(b["enc"].to_numpy() == e)[0] for e in encs}
                sh_bs, sm_bs, sl_bs, aT_bs = [], [], [], []
                for _ in range(args.boot_B):
                    picks = rng.choice(encs, size=len(encs), replace=True)
                    ii = np.concatenate([cl_rows[e] for e in picks])
                    mb = mat[ii]
                    cb = np.sum(np.isfinite(mb), axis=0)
                    gb = np.full(mb.shape[1], np.nan, dtype=np.float64)
                    ok_b = cb >= 8
                    if np.any(ok_b):
                        gb[ok_b] = 10.0 ** np.nanmean(mb[:, ok_b], axis=0)
                    fb = fit_stack(x_grid, gb, cb, min_cnt=8)
                    if fb:
                        sh_bs.append(fb["sh_k1"]); sm_bs.append(fb["sm4_k1"]); sl_bs.append(fb["sl22_k1"]); aT_bs.append(fb["sh_aT"])
                rec["sh_k1_ci95"] = [float(np.nanpercentile(sh_bs, 2.5)), float(np.nanpercentile(sh_bs, 97.5))] if len(sh_bs) > 20 else [np.nan, np.nan]
                rec["sm4_k1_ci95"] = [float(np.nanpercentile(sm_bs, 2.5)), float(np.nanpercentile(sm_bs, 97.5))] if len(sm_bs) > 20 else [np.nan, np.nan]
                rec["sl22_k1_ci95"] = [float(np.nanpercentile(sl_bs, 2.5)), float(np.nanpercentile(sl_bs, 97.5))] if len(sl_bs) > 20 else [np.nan, np.nan]
                rec["sh_aT_ci95"] = [float(np.nanpercentile(aT_bs, 2.5)), float(np.nanpercentile(aT_bs, 97.5))] if len(aT_bs) > 20 else [np.nan, np.nan]
            bins_out.append(rec)
            spec_list.append((sc_med, len(b), gm, cnt, rec))
        # Fit log10(k1) vs log10(1 - sc_med) across bins
        slopes = {}
        for kcol in ("sh_k1", "sm4_k1", "sm2_k1", "sl22_k1", "sl25_k1"):
            xs = [np.log10(r["one_m_sc"]) for r in bins_out if np.isfinite(r.get(kcol, np.nan)) and r[kcol] > 0]
            ys = [np.log10(r[kcol]) for r in bins_out if np.isfinite(r.get(kcol, np.nan)) and r[kcol] > 0]
            if len(xs) >= 3:
                p = np.polyfit(xs, ys, 1)
                slopes[kcol] = float(p[0])
            else:
                slopes[kcol] = np.nan
        print(f"\n=== Stacked {label} (bins={len(bins_out)}) | slopes vs log(1-|sc|): { {k: round(v,3) for k,v in slopes.items()} } ===")
        for r in bins_out:
            print(f"  |sc|=[{r['sc_lo']:.2f},{r['sc_hi']:.2f}] (med={r['sc_med']:.2f}, n={r['n']:3d}, r={r['r_med']:.1f}, conv={r['conv_med']:.3f}): "
                  f"sh_k1={r['sh_k1']:.4f} sm4_k1={r['sm4_k1']:.4f} sl22={r['sl22_k1']:.4f} aI={r['sh_aI']:.2f} aT={r['sh_aT']:.2f} aK={r['sh_aK']:.2f} maxsl={r['max_slope']:.2f}")
        return {"label": label, "bins": bins_out, "slopes": slopes}, spec_list

    out = {}
    out["beta_le_05_lowp"], main_specs = run_sc_stack(base_df, "beta<=0.5 & sp_LH<0.5 (rho_i)", do_boot=True)
    # All beta, low-ICW
    out["all_beta_lowp"], _ = run_sc_stack(df[(df["sp_lh_eff"] < 0.5) & (df["abs_sc"] < 0.985) & df["sigma_c"].notna()], "all beta & sp_LH<0.5 (rho_i)", do_boot=False)
    # Strict low-beta + high-beta contrast
    out["beta_gt_05_lowp"], _ = run_sc_stack(df[(df["beta_i"] > 0.5) & (df["sp_lh_eff"] < 0.5) & (df["abs_sc"] < 0.985) & df["sigma_c"].notna()], "beta>0.5 & sp_LH<0.5 (rho_i)", edges=[0.0, 0.35, 0.60, 0.80, 0.985])
    # d_i normalization
    out["beta_le_05_lowp_di"], _ = run_sc_stack(base_df, "beta<=0.5 & sp_LH<0.5 (d_i)", scale_col="d_i_km")
    # Strict angle theta_BV >= 25 deg
    out["beta_le_05_th25"], _ = run_sc_stack(base_df[base_df["theta_bv_deg"] >= 25.0], "beta<=0.5, sp_LH<0.5, theta>=25 (rho_i)", edges=[0.0, 0.35, 0.60, 0.78, 0.90, 0.985])
    # Fixed 2*pi*rho_i/V_rel tertiles inside beta<=0.5 & sp_LH<0.5!
    cq = np.quantile(base_df["conv_fac_s"], [0.0, 1/3, 2/3, 1.0])
    out["fixed_conv_tertiles"] = {}
    for k in range(3):
        sub_c = base_df[(base_df["conv_fac_s"] >= cq[k]) & (base_df["conv_fac_s"] <= cq[k + 1] + 1e-9)]
        res_c, _ = run_sc_stack(sub_c, f"conv tertile {k+1} [{cq[k]:.3f},{cq[k+1]:.3f}]s", edges=[0.0, 0.40, 0.68, 0.83, 0.985], do_boot=True)
        out["fixed_conv_tertiles"][f"T{k+1}"] = res_c
    # Fixed radial bins (13-25, 25-35, 35-47 Rs) inside beta<=0.5 & sp_LH<0.5!
    out["fixed_r_bins"] = {}
    for rlo, rhi in [(11.0, 26.0), (26.0, 36.0), (36.0, 48.0)]:
        sub_r = base_df[(base_df["r_rs"] >= rlo) & (base_df["r_rs"] < rhi)]
        if len(sub_r) >= 80:
            res_r, _ = run_sc_stack(sub_r, f"r=[{rlo:.0f},{rhi:.0f}] Rs", edges=[0.0, 0.40, 0.68, 0.83, 0.985])
            out["fixed_r_bins"][f"r_{int(rlo)}_{int(rhi)}"] = res_r
    # Fixed E01-E10 vs E12-E23
    out["epoch_E01_E10"], _ = run_sc_stack(base_df[base_df["enc"] <= 10], "E01-E10 (beta<=0.5, sp_LH<0.5)", edges=[0.0, 0.40, 0.68, 0.83, 0.985])
    out["epoch_E12_E23"], _ = run_sc_stack(base_df[base_df["enc"] >= 12], "E12-E23 (beta<=0.5, sp_LH<0.5)", edges=[0.0, 0.40, 0.68, 0.83, 0.985])

    # Fixed tau_ie (T_p/T_e) tertiles to test FLR dispersion coefficient c(tau) = 3/16 + 1/(4*tau)!
    btau = base_df[base_df["tau_ie"].notna()]
    tq = np.quantile(btau["tau_ie"], [0.0, 1/3, 2/3, 1.0])
    out["tau_tertiles"] = {}
    for k in range(3):
        sub_t = btau[(btau["tau_ie"] >= tq[k]) & (btau["tau_ie"] <= tq[k + 1] + 1e-9)]
        gm, cnt, _ = build_stacked_spectrum(sub_t, npz, freqs, x_grid)
        ft = fit_stack(x_grid, gm, cnt, min_cnt=15)
        tau_m = float(sub_t["tau_ie"].median())
        c_m = 3.0 / 16.0 + 1.0 / (4.0 * tau_m)
        out["tau_tertiles"][f"T{k+1}"] = {"tau_lo": float(tq[k]), "tau_hi": float(tq[k+1]), "tau_med": tau_m, "c_tau": c_m, "n": int(len(sub_t)), "sc_med": float(sub_t["abs_sc"].median()), "fit": ft}
        print(f"Tau tertile {k+1} [{tq[k]:.2f},{tq[k+1]:.2f}] (med={tau_m:.2f}, c={c_m:.3f}, sc={sub_t['abs_sc'].median():.2f}, n={len(sub_t)}): sh_k1={ft['sh_k1'] if ft else np.nan:.4f}, sm4_k1={ft['sm4_k1'] if ft else np.nan:.4f}, sl22={ft['sl22_k1'] if ft else np.nan:.4f}")

    # Make Figure 5: Stacked compensated spectra + stacked k1 vs (1 - |sigma_c|)
    fig, ax = plt.subplots(1, 2, figsize=(11.2, 4.3))
    cmap = plt.cm.plasma(np.linspace(0.1, 0.88, len(main_specs)))
    for k, (sc_med, n, gm, cnt, rec) in enumerate(main_specs):
        m = np.isfinite(gm) & (cnt >= max(10, n // 4))
        ax[0].plot(x_grid[m], gm[m] * (x_grid[m] ** 1.67), lw=1.7, color=cmap[k],
                   label=rf"$|\sigma_c|={sc_med:.2f}$ ($n={n}$, $\alpha_T={rec['sh_aT']:.2f}$)")
        if np.isfinite(rec["sh_k1"]):
            yv = np.interp(rec["sh_k1"], x_grid[m], gm[m] * (x_grid[m] ** 1.67))
            ax[0].plot([rec["sh_k1"]], [yv], "o", color=cmap[k], ms=5.5, mec="k", mew=0.6)
    ax[0].set_xscale("log"); ax[0].set_yscale("log")
    ax[0].set_xlim(0.008, 0.8)
    ax[0].set_xlabel(r"$k_\perp \rho_i$")
    ax[0].set_ylabel(r"Compensated $P_B(k_\perp\rho_i) \cdot (k_\perp\rho_i)^{5/3}$ [norm.]")
    ax[0].set_title(r"(a) Stacked PSP spectra ($\beta_i\leq 0.5,\ \sigma_p^{\rm LH}<0.5$)")
    ax[0].legend(fontsize=7.2, loc="lower left")

    # Panel (b): Stacked break wavenumbers vs 1 - |sigma_c|
    bs = out["beta_le_05_lowp"]["bins"]
    x1m = np.array([r["one_m_sc"] for r in bs])
    for kcol, cicol, lbl, clr, mk in [
        ("sh_k1", "sh_k1_ci95", "Sharp 3PL (stacked)", "#1f77b4", "o"),
        ("sm4_k1", "sm4_k1_ci95", "Smooth 3PL n=4 (stacked)", "#d62728", "s"),
        ("sl22_k1", "sl22_k1_ci95", "Slope = 2.2 crossing", "#2ca02c", "^"),
    ]:
        ys = np.array([r[kcol] for r in bs])
        los = np.array([r[cicol][0] for r in bs])
        his = np.array([r[cicol][1] for r in bs])
        ax[1].errorbar(x1m, ys, yerr=[np.maximum(0, ys - los), np.maximum(0, his - ys)],
                       fmt=f"{mk}-", color=clr, capsize=3, ms=5.5,
                       label=rf"{lbl} ($\hat\gamma={out['beta_le_05_lowp']['slopes'][kcol]:+.2f}$)")
    xg = np.geomspace(0.05, 0.95, 60)
    yref = np.nanmedian([r["sh_k1"] for r in bs])
    xref = np.median(x1m)
    ax[1].plot(xg, yref * (xg / xref) ** 0.25, "k--", lw=1.4, label=r"$(1-|\sigma_c|)^{1/4}$")
    ax[1].plot(xg, yref * (xg / xref) ** 0.50, "purple", ls=":", lw=1.2, label=r"$(1-|\sigma_c|)^{1/2}$")
    ax[1].set_xscale("log"); ax[1].set_yscale("log")
    ax[1].set_xlabel(r"$1 - |\sigma_c|$"); ax[1].set_ylabel(r"$k_{\perp,1}\rho_i$ (stacked)")
    ax[1].set_title(r"(b) Stacked break vs $1 - |\sigma_c|$ (95% enc. boot)")
    ax[1].legend(fontsize=7.2)
    fig.tight_layout()
    os.makedirs(os.path.dirname(os.path.abspath(args.out_fig)), exist_ok=True)
    fig.savefig(args.out_fig)
    plt.close(fig)

    out_dir = os.path.dirname(os.path.abspath(args.out_json))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(args.out_json, "w") as f:
        json.dump(out, f, indent=2)
    print("SAVED", args.out_json)


if __name__ == "__main__":
    main()
