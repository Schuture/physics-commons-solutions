#!/usr/bin/env python3
"""Generate publication-quality summary tables, statistical scaling fits
(cluster-bootstrapped by configuration id), and figures for PC-009295.
"""
import argparse, json, math, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analyze_exc_core import SSV2D_XI_PTS, periodic_dipole_profile, ssv3d_sconf

def fit_powerlaw_boot(fd_df, N_val, slice_fn, metric, xi_key="xi_th", n_boot=1000, seed=42):
    """Fit log(r_core) = a + alpha * log(xi_PTS) and r_core = c0 + c1 * xi_PTS
    with configuration-level cluster bootstrap across temperatures."""
    sub_all = fd_df[fd_df["N"] == N_val]
    Ts = sorted(sub_all["T"].unique())
    rows = []
    groups_by_T = {}
    for T in Ts:
        xi_info = SSV2D_XI_PTS.get(round(float(T), 4))
        if xi_info is None:
            continue
        xi = xi_info[xi_key]
        g = slice_fn(sub_all[sub_all["T"] == T], T)
        if len(g) == 0:
            continue
        m = np.isfinite(g[metric].values) & (g[metric].values > 0)
        vals = g[metric].values[m]
        cids = (g["cfg_uid"] if "cfg_uid" in g.columns else g["cfg_id"]).values[m]
        if len(vals) < 3:
            continue
        uniq = np.unique(cids)
        groups_by_T[T] = (xi, [vals[cids == c] for c in uniq])
        rows.append((T, xi, float(np.median(vals)), int(len(vals)), int(len(uniq))))
    if len(rows) < 3:
        return None
    xs = np.array([r[1] for r in rows])
    ys = np.array([r[2] for r in rows])
    alpha_pt, a_pt = np.polyfit(np.log(xs), np.log(ys), 1)
    b1_pt, b0_pt = np.polyfit(xs, ys, 1)
    ratio_lo_hi = float(ys[-1] / ys[0]) if ys[0] > 0 else np.nan
    xi_lo_hi = float(xs[-1] / xs[0])
    # Wait: rows sorted ascending by T, so ys[0] is lowest T (largest xi) and ys[-1] is highest T (smallest xi)!
    ratio_cold_hot = float(ys[0] / ys[-1])
    xi_cold_hot = float(xs[0] / xs[-1])

    rng = np.random.default_rng(seed)
    alphas, b1s = [], []
    for _ in range(n_boot):
        bx, by = [], []
        for T, (xi, grps) in groups_by_T.items():
            pick = rng.integers(0, len(grps), size=len(grps))
            samp = np.concatenate([grps[i] for i in pick])
            med = float(np.median(samp))
            if med > 0 and np.isfinite(med):
                bx.append(xi); by.append(med)
        if len(bx) >= 3:
            bx = np.asarray(bx); by = np.asarray(by)
            alphas.append(np.polyfit(np.log(bx), np.log(by), 1)[0])
            b1s.append(np.polyfit(bx, by, 1)[0])
    alo, ahi = np.percentile(alphas, [2.5, 97.5]) if alphas else (np.nan, np.nan)
    blo, bhi = np.percentile(b1s, [2.5, 97.5]) if b1s else (np.nan, np.nan)
    return {
        "N": int(N_val), "metric": metric, "xi_key": xi_key,
        "n_T": len(rows), "T_min": float(rows[0][0]), "T_max": float(rows[-1][0]),
        "xi_cold": float(xs[0]), "xi_hot": float(xs[-1]),
        "r_cold": float(ys[0]), "r_hot": float(ys[-1]),
        "r_ratio_cold_hot": ratio_cold_hot, "xi_ratio_cold_hot": xi_cold_hot,
        "alpha": float(alpha_pt), "alpha_ci95": [float(alo), float(ahi)],
        "linear_slope": float(b1_pt), "linear_slope_ci95": [float(blo), float(bhi)],
        "linear_intercept": float(b0_pt),
        "points": [{"T": r[0], "xi": r[1], "med": r[2], "n_ev": r[3], "n_cfg": r[4]} for r in rows],
    }

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--s2d_json", required=True)
    ap.add_argument("--s2d_csv", required=True)
    ap.add_argument("--s3d_json", default="")
    ap.add_argument("--s3d_csv", default="")
    ap.add_argument("--sens_json", default="")
    ap.add_argument("--out_dir", required=True)
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    s2 = json.load(open(args.s2d_json))
    fd2 = pd.read_csv(args.s2d_csv)
    has_3d = bool(args.s3d_json and os.path.exists(args.s3d_json) and os.path.exists(args.s3d_csv))
    s3 = json.load(open(args.s3d_json)) if has_3d else None
    fd3 = pd.read_csv(args.s3d_csv) if has_3d else None

    # Compute formal power-law & linear scaling fits against xi_PTS for SSV2D
    def sl_all_ns(df, T):
        return df[(df["source"] == "aseer") & (df["single_peak"] == 1) & (df["n_string"] == 0) & (df["E_bar_f"] > 1e-4)]
    def sl_ver_ns(df, T):
        return df[(df["source"] == "aseer") & (df["single_peak"] == 1) & (df["saddle_ver"] == 1) & (df["n_string"] == 0) & (df["E_bar_f"] > 1e-4)]
    def sl_inc_str(df, T):
        return df[(df["source"] == "aseer") & (df["single_peak"] == 1) & (df["E_bar_f"] > 1e-4)]
    def sl_fixed_E_2_4(df, T):
        return sl_all_ns(df, T)[(sl_all_ns(df, T)["E_bar_f"] >= 2.0) & (sl_all_ns(df, T)["E_bar_f"] <= 4.0)]
    def sl_low_q25(df, T):
        x = sl_all_ns(df, T)
        return x[x["E_bar_f"] <= np.quantile(x["E_bar_f"], 0.25)] if len(x) >= 4 else x
    def sl_hi_q25(df, T):
        x = sl_all_ns(df, T)
        return x[x["E_bar_f"] >= np.quantile(x["E_bar_f"], 0.75)] if len(x) >= 4 else x

    fit_metrics = ["r_d2_50", "r_d2_80", "r_d2_rms", "r_d2_pr", "r_pr", "r_cross_1p5", "r_ex_80", "sad_r_d2_50", "sad_r_d2_80", "r_d2_50_drmax", "r_d2_80_drmax"]
    fits_out = {}
    for N_val in sorted(fd2["N"].unique()):
        fits_out[f"N{int(N_val)}"] = {}
        for m in fit_metrics:
            for xi_key in ["xi_th", "xi_fit", "xi_peak"]:
                if xi_key != "xi_th" and m not in ("r_d2_50", "r_d2_80", "r_d2_rms", "r_pr", "sad_r_d2_50"):
                    continue
                res = fit_powerlaw_boot(fd2, N_val, sl_all_ns, m, xi_key=xi_key)
                if res:
                    fits_out[f"N{int(N_val)}"][f"{m}__{xi_key}"] = res
        for sname, sfn in [("verified_ns", sl_ver_ns), ("inc_str", sl_inc_str), ("fixed_E_2_4", sl_fixed_E_2_4), ("low_q25", sl_low_q25), ("hi_q25", sl_hi_q25)]:
            for m in ["r_d2_50", "r_d2_80", "r_d2_rms", "r_pr"]:
                res = fit_powerlaw_boot(fd2, N_val, sfn, m, xi_key="xi_th")
                if res:
                    fits_out[f"N{int(N_val)}"][f"{m}__{sname}"] = res

    with open(os.path.join(args.out_dir, "scaling_fits.json"), "w") as f:
        json.dump(fits_out, f, indent=2)

    # ---------------- FIGURE 1: Core size vs xi_PTS(T) ----------------
    plt.rcParams.update({"font.size": 9.5, "axes.linewidth": 0.9})
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 8.2))

    # Collect N=1000 points sorted by 1/T
    n1000_keys = sorted([k for k, v in s2["groups"].items() if v["N"] == 1000], key=lambda k: 1.0 / s2["groups"][k]["T"])
    invT = [1.0 / s2["groups"][k]["T"] for k in n1000_keys]
    xi_th = [s2["groups"][k]["xi_info"]["xi_th"] for k in n1000_keys]
    xi_fit = [s2["groups"][k]["xi_info"]["xi_fit"] for k in n1000_keys]
    xi_pk = [s2["groups"][k]["xi_info"]["xi_peak"] for k in n1000_keys]

    ax = axes[0, 0]
    ax.fill_between(invT, xi_th, xi_fit, color="gray", alpha=0.22, label=r"Published $\xi_{\mathrm{PTS}}(T)$ (1805.09035)")
    ax.plot(invT, xi_th, "k-o", lw=1.8, ms=4.5, label=r"$\xi_{\mathrm{PTS}}^{\mathrm{th}}$")
    ax.plot(invT, xi_pk, "k--", lw=1.0, alpha=0.7, label=r"$\xi_{\mathrm{PTS}}^{\mathrm{peak}}$")
    for m, lbl, col, mk in [
        ("r_d2_50", r"$r_{D^2,50}$", "#1f77b4", "s"),
        ("r_d2_80", r"$r_{D^2,80}$", "#2ca02c", "^"),
        ("r_d2_rms", r"$r_{D^2,\mathrm{rms}}$", "#d62728", "D"),
        ("r_d2_pr", r"$r_{D^2,\mathrm{PR}}$", "#9467bd", "v"),
        ("r_cross_1p5", r"$r_{\mathrm{cross}}(1.5)$", "#ff7f0e", "P"),
        ("sad_r_d2_50", r"$r_{D^2,50}^{\mathrm{sad}}$", "#17becf", "x"),
        ("r_pr", r"$r_{\mathrm{PR}}$ (raw $|\mathbf{dr}|$)", "#8c564b", "*"),
    ]:
        ys = [s2["groups"][k]["slices"]["all_elem_ns"][m]["med"] for k in n1000_keys]
        lo = [ys[i] - s2["groups"][k]["slices"]["all_elem_ns"][m]["ci_lo"] for i, k in enumerate(n1000_keys)]
        hi = [s2["groups"][k]["slices"]["all_elem_ns"][m]["ci_hi"] - ys[i] for i, k in enumerate(n1000_keys)]
        lo = [0 if not np.isfinite(v) else max(0, v) for v in lo]
        hi = [0 if not np.isfinite(v) else max(0, v) for v in hi]
        ax.errorbar(invT, ys, yerr=[lo, hi], color=col, marker=mk, ms=4.5, lw=1.2, capsize=2, label=lbl)
    ax.set_xlabel(r"Inverse temperature $1/T$")
    ax.set_ylabel(r"Length scale [$\bar{\sigma}$]")
    ax.set_title(r"(a) SSV2D ($N=1000$): core radii vs published $\xi_{\mathrm{PTS}}(T)$")
    ax.legend(fontsize=7.2, ncol=2, frameon=True, loc="upper left")
    ax.grid(alpha=0.25)

    # Panel (b): log-log r_core vs xi_PTS^th across N
    ax = axes[0, 1]
    xg = np.linspace(1.7, 7.2, 50)
    ax.plot(xg, xg, "k--", lw=1.1, label=r"slope $\alpha=1$ ($r_{\mathrm{core}}\propto\xi_{\mathrm{PTS}}$)")
    ax.plot(xg, np.full_like(xg, 1.05), "k:", lw=1.1, label=r"slope $\alpha=0$ (constant core)")
    for m, lbl, col, mk in [("r_d2_50", r"$r_{D^2,50}$", "#1f77b4", "s"), ("r_d2_80", r"$r_{D^2,80}$", "#2ca02c", "^"), ("r_d2_rms", r"$r_{D^2,\mathrm{rms}}$", "#d62728", "D"), ("r_pr", r"$r_{\mathrm{PR}}$ raw", "#8c564b", "*")]:
        f1 = fits_out.get("N1000", {}).get(f"{m}__xi_th")
        if f1:
            xs = [p["xi"] for p in f1["points"]]; ys = [p["med"] for p in f1["points"]]
            ax.plot(xs, ys, marker=mk, color=col, lw=1.4, ms=5.5,
                    label=f"{lbl}: $\\alpha={f1['alpha']:.2f}$ [{f1['alpha_ci95'][0]:.2f},{f1['alpha_ci95'][1]:.2f}]")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"Published $\xi_{\mathrm{PTS}}^{\mathrm{th}}(T)$ [$\bar{\sigma}$]")
    ax.set_ylabel(r"Elementary core radius [$\bar{\sigma}$]")
    ax.set_title(r"(b) Log-log scaling $r_{\mathrm{core}} \propto \xi_{\mathrm{PTS}}^{\alpha}$ ($N=1000$)")
    ax.legend(fontsize=7.6, frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    # Panel (c): Energy-sliced core radii (low q25, fixed [2,4], high q25, Ea_arrh)
    ax = axes[1, 0]
    for sname, lbl, col, mk in [
        ("E_low_q20", r"Lowest 20% $E$ ($E_{\min}$ proxy)", "#1f77b4", "o"),
        ("E_fixed_1p2_2p5", r"Fixed $E\in[1.2,2.5]$", "#2ca02c", "s"),
        ("E_fixed_2p5_4p5", r"Fixed $E\in[2.5,4.5]$", "#ff7f0e", "^"),
        ("E_near_Ea_arrh", r"$E\approx E_a^{\mathrm{Arrh}}(T)$", "#d62728", "D"),
    ]:
        xs_c, ys_c = [], []
        for k in n1000_keys:
            sl = s2["groups"][k]["slices"][sname]["r_d2_80"]
            if sl["n"] >= 3 and np.isfinite(sl["med"]):
                xs_c.append(s2["groups"][k]["xi_info"]["xi_th"])
                ys_c.append(sl["med"])
        if xs_c:
            ax.plot(xs_c, ys_c, marker=mk, color=col, lw=1.4, ms=5, label=lbl)
    ax.plot([1.8, 6.8], [1.8, 6.8], "k--", lw=0.9, alpha=0.6, label=r"$r = \xi_{\mathrm{PTS}}$")
    ax.set_xlabel(r"Published $\xi_{\mathrm{PTS}}^{\mathrm{th}}(T)$ [$\bar{\sigma}$]")
    ax.set_ylabel(r"$r_{D^2,80}$ [$\bar{\sigma}$]")
    ax.set_title(r"(c) SSV2D energy stratification ($E_{\min}$, fixed $E$, $E_a$)")
    ax.legend(fontsize=7.6, frameon=True)
    ax.grid(alpha=0.25)

    # Panel (d): SSV3D (if available) or SSV2D finite-size check
    ax = axes[1, 1]
    if has_3d:
        n3_keys = sorted([k for k, v in s3["groups"].items() if v["N"] == 1500], key=lambda k: 1.0 / s3["groups"][k]["T"])
        invT3 = [1.0 / s3["groups"][k]["T"] for k in n3_keys]
        for m, lbl, col, mk in [("r_d2_50", r"$r_{D^2,50}$", "#1f77b4", "s"), ("r_d2_80", r"$r_{D^2,80}$", "#2ca02c", "^"), ("r_d2_rms", r"$r_{D^2,\mathrm{rms}}$", "#d62728", "D"), ("r_pr", r"$r_{\mathrm{PR}}$ raw", "#8c564b", "*")]:
            ys = [s3["groups"][k]["slices"]["all_elem_ns"][m]["med"] for k in n3_keys]
            ax.plot(invT3, ys, marker=mk, color=col, lw=1.4, ms=5, label=lbl)
        ax.set_xlabel(r"Inverse temperature $1/T$")
        ax.set_ylabel(r"SSV3D core radius [$\bar{\sigma}$]")
        ax.set_title(r"(d) SSV3D ($d=3, N=1500$): core radii vs $1/T$")
        ax.legend(fontsize=7.8, frameon=True)
        ax.grid(alpha=0.25)
    else:
        for m, lbl, col, mk in [("r_d2_80", r"$r_{D^2,80}$", "#2ca02c", "^"), ("r_pr", r"$r_{\mathrm{PR}}$ raw", "#8c564b", "*")]:
            for Nv, ls in [(1000, "-"), (2000, "--"), (4000, ":")]:
                ks = sorted([k for k, v in s2["groups"].items() if v["N"] == Nv], key=lambda k: 1.0 / s2["groups"][k]["T"])
                if ks:
                    ax.plot([1.0/s2["groups"][k]["T"] for k in ks], [s2["groups"][k]["slices"]["all_elem_ns"][m]["med"] for k in ks], ls=ls, marker=mk, color=col, label=f"{lbl} N={Nv}")
        ax.set_xlabel(r"$1/T$"); ax.set_ylabel(r"Radius [$\bar{\sigma}$]")
        ax.set_title(r"(d) SSV2D finite-size check"); ax.legend(fontsize=7.5); ax.grid(alpha=0.25)

    plt.tight_layout()
    fig.savefig(os.path.join(args.out_dir, "fig1_core_vs_xi_pts.png"), dpi=160)
    plt.close(fig)

    # ---------------- FIGURE 2: Radial decomposition & cascades ----------------
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 8.2))
    pick_Ts = [k for k in n1000_keys if any(abs(s2["groups"][k]["T"] - t) < 0.002 for t in [0.200, 0.070, 0.035, 0.028])]
    cols_T = plt.cm.coolwarm(np.linspace(0.95, 0.05, max(len(pick_Ts), 2)))

    ax = axes[0, 0]
    for ci, k in enumerate(pick_Ts):
        rp = s2["radial_profiles"].get(k)
        if rp:
            Tval = s2["groups"][k]["T"]
            xip = s2["groups"][k]["xi_info"]["xi_th"]
            ax.semilogy(rp["r"], rp["u_norm_med"], color=cols_T[ci], lw=1.6, marker="o", ms=3.0,
                        label=rf"$T={Tval:.3f}$ ($\xi_{{\mathrm{{PTS}}}}={xip:.2f}$)")
    # Overlay periodic dipole Green's function for N=1000 L=31.466
    rg = np.linspace(1.2, 14.5, 80)
    gp = periodic_dipole_profile(31.465839, 2, rg)
    ax.semilogy(rg, 0.08 * gp, "k--", lw=1.4, label=r"Periodic Eshelby dipole $g_{\mathrm{per}}(r)$")
    ax.set_xlim(0, 15); ax.set_ylim(3e-3, 1.4)
    ax.set_xlabel(r"Distance from core $r$ [$\bar{\sigma}$]")
    ax.set_ylabel(r"$|\mathbf{dr}(r)| / |\mathbf{dr}(0)|$ (median)")
    ax.set_title(r"(a) SSV2D displacement profile vs elastic dipole")
    ax.legend(fontsize=7.6, frameon=True); ax.grid(True, which="both", alpha=0.25)

    ax = axes[0, 1]
    for ci, k in enumerate(pick_Ts):
        rp = s2["radial_profiles"].get(k)
        if rp:
            Tval = s2["groups"][k]["T"]
            ax.semilogy(rp["r"], rp["d2_norm_med"], color=cols_T[ci], lw=1.6, marker="s", ms=3.0, label=rf"$T={Tval:.3f}$")
    # Overlay dipole D2min baseline for coldest key
    if pick_Ts:
        dp = s2["dipoles"].get(pick_Ts[-1])
        if dp:
            d2d = np.array(dp["d2_med"], dtype=float)
            if np.nanmax(d2d[:3]) > 0:
                ax.semilogy(dp["r"], d2d / np.nanmax(d2d[:3]), "k:", lw=1.5, label=r"Linear dipole $D^2_{\min,\mathrm{dip}}(r)$")
    ax.set_xlim(0, 12); ax.set_ylim(1e-6, 1.5)
    ax.set_xlabel(r"Distance from core $r$ [$\bar{\sigma}$]")
    ax.set_ylabel(r"$D^2_{\min}(r) / D^2_{\min}(0)$ (median)")
    ax.set_title(r"(b) Non-affine core localization vs $D^2_{\min,\mathrm{dip}}(r)$")
    ax.legend(fontsize=7.6, frameon=True); ax.grid(True, which="both", alpha=0.25)

    ax = axes[1, 0]
    for sname, lbl, col, mk in [
        ("all_elem_ns", "Elem. non-string (IS→IS)", "#1f77b4", "s"),
        ("elem_strings", "Elem. strings ($n_p\\geq 1$)", "#ff7f0e", "^"),
    ]:
        xs_c, ys_c = [], []
        for k in n1000_keys:
            sl = s2["groups"][k]["slices"][sname]["r_d2_80"]
            if sl["n"] >= 2 and np.isfinite(sl["med"]):
                xs_c.append(1.0 / s2["groups"][k]["T"]); ys_c.append(sl["med"])
        if xs_c:
            ax.plot(xs_c, ys_c, marker=mk, color=col, lw=1.4, label=lbl)
    ys_sad = [s2["groups"][k]["slices"]["all_elem_ns"]["sad_r_d2_80"]["med"] for k in n1000_keys]
    ax.plot(invT, ys_sad, marker="o", color="#17becf", lw=1.4, label="Elem. non-string (IS→Saddle)")
    # Pre-split cascade radius proxy from V_pr
    v_ratios = [s2["groups"][k]["cascade_stats"]["median_V_ratio_pre_post"] for k in n1000_keys]
    ax2 = ax.twinx()
    ax2.plot(invT, v_ratios, "r--D", ms=4, lw=1.2, label=r"Cascade $V_{\mathrm{pre}}/V_{\mathrm{post}}$ (right)")
    ax.set_xlabel(r"$1/T$"); ax.set_ylabel(r"$r_{D^2,80}$ [$\bar{\sigma}$]")
    ax2.set_ylabel(r"Pre/post-split $V_{\mathrm{PR}}$ ratio", color="r")
    ax.set_title(r"(c) Cascade, string & saddle separation")
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, fontsize=7.0, loc="upper left")
    ax.grid(alpha=0.25)

    ax = axes[1, 1]
    sub_ns = fd2[(fd2["N"] == 1000) & (fd2["source"] == "aseer") & (fd2["single_peak"] == 1) & (fd2["n_string"] == 0) & (fd2["E_bar_f"] > 0.05)]
    sc = ax.scatter(sub_ns["E_bar_f"], sub_ns["dr_max"], c=np.log10(1.0 / sub_ns["T"]), s=12, alpha=0.55, cmap="coolwarm")
    plt.colorbar(sc, ax=ax, label=r"$\log_{10}(1/T)$")
    ex = np.logspace(np.log10(max(0.2, sub_ns["E_bar_f"].min())), np.log10(sub_ns["E_bar_f"].max()), 30)
    c0 = np.median(sub_ns["dr_max"] / (sub_ns["E_bar_f"] ** (1.0 / 3.0)))
    ax.plot(ex, c0 * ex ** (1.0 / 3.0), "k--", lw=1.4, label=r"$\delta \propto E^{1/3}$ (Ji et al. 2025)")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"Barrier energy $E = E_{\mathrm{sad}} - E_{\mathrm{IS},0}$")
    ax.set_ylabel(r"Max displacement $\delta = \max_i |\mathbf{dr}_i|$")
    ax.set_title(r"(d) SSV2D core $\delta(E, T)$ vs $E^{1/3}$ scaling")
    ax.legend(fontsize=7.6); ax.grid(True, which="both", alpha=0.25)

    plt.tight_layout()
    fig.savefig(os.path.join(args.out_dir, "fig2_radial_decomposition.png"), dpi=160)
    plt.close(fig)

    # ---------------- FIGURE 3: Finite-size, thermal MD, sensitivity ----------------
    fig, axes = plt.subplots(1, 3, figsize=(12.2, 4.0))
    ax = axes[0]
    for m, lbl, col, mk in [("r_d2_50", r"$r_{D^2,50}$", "#1f77b4", "s"), ("r_d2_80", r"$r_{D^2,80}$", "#2ca02c", "^"), ("r_pr", r"$r_{\mathrm{PR}}$ raw", "#8c564b", "*")]:
        for Nv, ls in [(1000, "-"), (2000, "--"), (4000, ":")]:
            ks = sorted([k for k, v in s2["groups"].items() if v["N"] == Nv], key=lambda k: 1.0 / s2["groups"][k]["T"])
            if ks:
                ax.plot([1.0/s2["groups"][k]["T"] for k in ks], [s2["groups"][k]["slices"]["all_elem_ns"][m]["med"] for k in ks], ls=ls, marker=mk, ms=4.5, color=col, label=f"{lbl} (N={Nv})")
    ax.set_xlabel(r"$1/T$"); ax.set_ylabel(r"Radius [$\bar{\sigma}$]")
    ax.set_title(r"(a) SSV2D system-size convergence")
    ax.legend(fontsize=6.8, ncol=1); ax.grid(alpha=0.25)

    ax = axes[1]
    th_Ts, th_vals, as_vals = [], [], []
    for k in n1000_keys:
        st = s2["groups"][k]["slices"]["thermal_md_elem"]["r_d2_80"]
        sa = s2["groups"][k]["slices"]["all_elem_ns"]["r_d2_80"]
        if st["n"] >= 3 and np.isfinite(st["med"]):
            th_Ts.append(s2["groups"][k]["T"]); th_vals.append(st["med"]); as_vals.append(sa["med"])
    if th_Ts:
        x = np.arange(len(th_Ts))
        ax.bar(x - 0.18, as_vals, 0.35, label="ASEER elem. non-string", color="#1f77b4")
        ax.bar(x + 0.18, th_vals, 0.35, label="Thermal NVT-MD elem.", color="#ff7f0e")
        ax.set_xticks(x); ax.set_xticklabels([f"T={t:.3f}" for t in th_Ts])
        ax.set_ylabel(r"$r_{D^2,80}$ [$\bar{\sigma}$]")
        ax.set_title(r"(b) Thermal MD vs ASEER validation")
        ax.legend(fontsize=7.6); ax.grid(alpha=0.25, axis="y")
    else:
        ax.text(0.5, 0.5, "No thermal MD events", ha="center", va="center", transform=ax.transAxes)
        ax.set_title("(b) Thermal MD vs ASEER")

    ax = axes[2]
    # Center-mode & r_cut sensitivity at N=1000
    for m, lbl, col in [("r_d2_50", r"$r_{D^2,50}$ (d2max)", "#1f77b4"), ("r_d2_50_drmax", r"$r_{D^2,50}$ (drmax)", "#17becf"), ("r_d2_80", r"$r_{D^2,80}$ (d2max)", "#2ca02c"), ("r_d2_80_drmax", r"$r_{D^2,80}$ (drmax)", "#bcbd22")]:
        ax.plot(invT, [s2["groups"][k]["slices"]["all_elem_ns"][m]["med"] for k in n1000_keys], marker="o", ms=4, color=col, label=lbl)
    ax.set_xlabel(r"$1/T$"); ax.set_ylabel(r"Radius [$\bar{\sigma}$]")
    ax.set_title(r"(c) Core-center definition sensitivity")
    ax.legend(fontsize=7.2); ax.grid(alpha=0.25)

    plt.tight_layout()
    fig.savefig(os.path.join(args.out_dir, "fig3_controls_and_3d.png"), dpi=160)
    plt.close(fig)
    print(f"Saved figures and scaling_fits.json to {args.out_dir}")

if __name__ == "__main__":
    main()
