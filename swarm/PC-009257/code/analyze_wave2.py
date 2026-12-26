#!/usr/bin/env python3
"""
Full analysis & publication-grade figures for PC-009257 Wave 2 LES runs.
Usage:
  OMP_NUM_THREADS=1 python3 work/PC-009257/analyze_wave2.py [runs_dir] [out_dir]
"""
import json
import math
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_les as al
import analytical_model as am


def parabolic_peak(xr, yr):
    """Find peak position of right-half symmetric profile with parabolic sub-grid refinement."""
    ip = int(np.argmax(yr))
    if ip == 0:
        return 0.0, float(yr[0])
    if ip >= len(yr) - 1:
        return float(xr[ip]), float(yr[ip])
    y0, y1, y2 = float(yr[ip - 1]), float(yr[ip]), float(yr[ip + 1])
    denom = (y0 - 2.0 * y1 + y2)
    dx = float(xr[1] - xr[0])
    if abs(denom) < 1e-15:
        return float(xr[ip]), y1
    shift = 0.5 * (y0 - y2) / denom
    shift = max(-0.5, min(0.5, shift))
    xp = float(xr[ip]) + shift * dx
    yp = y1 - 0.25 * (y0 - y2) * shift
    return max(0.0, xp), yp


def extract_pair_geometry(meta, fields, field_key="c"):
    """Extract x_c(z), z_t (saddle/touching), z_m (double->single peak), and c_center/c_peak."""
    nx, nz = meta["nx"], meta["nz"]
    dx, dz = meta["lx"] / nx, meta["lz"] / nz
    x = (np.arange(nx) + 0.5) * dx - 0.5 * meta["lx"]
    z = (np.arange(nz) + 0.5) * dz
    arr = fields[field_key]
    sym = 0.5 * (arr + arr[:, ::-1])
    xr = x[nx // 2:]

    xc = np.zeros(nz)
    peak = np.zeros(nz)
    center = np.zeros(nz)
    valley_ratio = np.zeros(nz)
    for k in range(nz):
        yr = sym[k, nx // 2:]
        xp, yp = parabolic_peak(xr, yr)
        xc[k] = xp
        peak[k] = yp
        center[k] = float(yr[0])
        valley_ratio[k] = center[k] / max(peak[k], 1e-12)

    # Touching height z_t: where centerline rises to 10% of peak (two plumes overlap meaningfully)
    z_t = None
    z_m = None
    if meta["n_plumes"] == 2:
        for k in range(1, nz):
            if z[k] < 1.0 or z[k] > meta["lz"] - 1.5:
                continue
            if z_t is None and valley_ratio[k] >= 0.10 and valley_ratio[k - 1] < 0.10:
                frac = (0.10 - valley_ratio[k - 1]) / max(valley_ratio[k] - valley_ratio[k - 1], 1e-12)
                z_t = float(z[k - 1] + frac * (z[k] - z[k - 1]))
            if z_m is None and z[k] >= 2.0 and xc[k] <= 0.15 * meta["sep"] * 0.5:
                # Single-peak transition: confirm next 2 slices also single-peaked
                ok = True
                for kk in range(k, min(k + 3, nz - 2)):
                    if xc[kk] > 0.25 * meta["sep"] * 0.5:
                        ok = False
                if ok:
                    z_m = float(z[k])
        # Fallback: first height where valley_ratio >= 0.995
        if z_m is None:
            for k in range(1, nz):
                if z[k] >= 2.0 and z[k] <= meta["lz"] - 1.5 and valley_ratio[k] >= 0.99:
                    z_m = float(z[k])
                    break
    return z, xc, peak, center, valley_ratio, z_t, z_m


def block_stats(blk_df, col, z_target, bmin=0):
    """Mean and SEM across independent stationary time blocks (cnt >= 10, block >= bmin) at nearest z."""
    d = blk_df[(blk_df["cnt"] >= 10) & (blk_df["block"] >= bmin)]
    if len(d) == 0:
        d = blk_df
    zs = np.sort(d["z"].unique())
    zn = zs[int(np.argmin(np.abs(zs - z_target)))]
    vals = d.loc[d["z"] == zn, col].values
    n = len(vals)
    if n <= 1:
        return float(np.mean(vals)), 0.0, n
    return float(np.mean(vals)), float(np.std(vals, ddof=1) / math.sqrt(n)), n


def summarize_run(run_dir):
    meta, prof, blk, fields = al.load_run(run_dir)
    z = prof["z"].values
    dz = meta["lz"] / meta["nz"]
    ok = (z >= 0.5) & (z <= meta["lz"] - 1.5)

    Q = prof["Q_tot"].values
    M = prof["M_tot"].values
    F = prof["F_tot"].values
    Cf = prof["Cf_tot"].values
    Qlat_cum = np.cumsum(prof["Q_lat_per_dz"].values) * dz
    Qh_cum = np.cumsum(prof["Q_heat_dA"].values) * dz

    vol_err = float(np.max(np.abs((Q[ok] - Q[0]) - (Qlat_cum[ok] - Qlat_cum[0]))) / max(np.max(np.abs(Q[ok])), 1e-12))
    F_err = float(np.max(np.abs((F[ok] - F[0]) - (Qh_cum[ok] - Qh_cum[0]))) / max(np.max(np.abs(F[ok])), 1e-12))
    Cf_ratio = Cf[ok] / max(Cf[1], 1e-12)

    use_m = np.all(prof["Q_m"].values[ok] > 1e-12)
    Qa = prof["Q_m"].values if use_m else Q
    Ma = prof["M_m"].values if use_m else M
    dQdz = np.gradient(Qa, z)
    alpha_Q = dQdz / (2.0 * math.sqrt(math.pi) * np.sqrt(np.maximum(Ma, 1e-12)))
    alpha_norm = alpha_Q if meta["n_plumes"] == 1 else alpha_Q / math.sqrt(2.0)

    r_m = Qa / (math.sqrt(math.pi) * np.sqrt(np.maximum(Ma, 1e-12)))
    rm_fit_mask = (z >= 4.0) & (z <= 14.0)
    drm_dz = float(np.polyfit(z[rm_fit_mask], r_m[rm_fit_mask], 1)[0]) if meta["n_plumes"] == 1 else None

    _, xc, cpeak, ccent, vratio, z_t, z_m = extract_pair_geometry(meta, fields, "c")
    _, xcb, _, _, _, z_tb, z_mb = extract_pair_geometry(meta, fields, "b")

    i12 = int(np.argmin(np.abs(z - min(meta["z2"] + 1.5, meta["lz"] - 2.0))))
    i15 = int(np.argmin(np.abs(z - 15.0)))
    F_gain = float(F[i12] / max(F[1], 1e-12))

    # Block error bars on Q(15), F(15), cmax(15) — prefer Qp (plume-fluid w>0 & c>0.005) if present
    qcol = "Qp" if "Qp" in blk.columns else "Q"
    Q15_m, Q15_se, nb = block_stats(blk, qcol, 15.0)
    F15_m, F15_se, _ = block_stats(blk, "F", 15.0)
    c15_m, c15_se, _ = block_stats(blk, "cmax", 15.0)

    return {
        "name": os.path.basename(run_dir),
        "grid": f"{meta['nx']}x{meta['ny']}x{meta['nz']}",
        "box": f"{meta['lx']:.0f}x{meta['ly']:.0f}x{meta['lz']:.0f}",
        "n_plumes": meta["n_plumes"], "sep": meta["sep"],
        "Re0": meta["Re0"], "cV": meta["cV"],
        "heat_mode": meta["heat_mode"], "G_h": meta["G_h"],
        "z1": meta["z1"], "z2": meta["z2"],
        "wall_s": meta["wall_s"], "s_per_step": meta["s_per_step"], "steps": meta["steps"],
        "n_blocks": nb, "max_div": meta["max_div"],
        "c_over": meta["c_overshoot"], "c_under": meta["c_undershoot"],
        "vol_bal_err": vol_err, "F_budg_err": F_err,
        "Cf_min_ratio": float(Cf_ratio.min()), "Cf_max_ratio": float(Cf_ratio.max()),
        "F_gain": F_gain,
        "alpha_mid": float(np.mean(alpha_norm[(z >= 5.0) & (z <= 9.0)])),
        "alpha_hi": float(np.mean(alpha_norm[(z >= 10.5) & (z <= 14.5)])),
        "drm_dz": drm_dz,
        "z_t_c": z_t, "z_m_c": z_m, "z_m_b": z_mb,
        "Q15": Q15_m, "Q15_se": Q15_se,
        "F15": F15_m, "F15_se": F15_se,
        "c15": c15_m, "c15_se": c15_se,
        "Q_tot_15": float(Q[i15]), "Q_m_15": float(Qa[i15]),
        "beta_mid": float(np.mean(prof.loc[(z >= 6) & (z <= 14), "beta_tot"])),
        "gamma_mid": float(np.mean(prof.loc[(z >= 6) & (z <= 14), "gamma_tot"])),
        "theta_f_mid": float(np.mean(prof.loc[(z >= 6) & (z <= 14), "theta_f"])),
        "_meta": meta, "_prof": prof, "_blk": blk, "_fields": fields,
        "_xc": xc, "_cpeak": cpeak, "_vratio": vratio, "_alpha_norm": alpha_norm,
    }


def pair_comparison(pair_s, iso_s, z_list=(6.0, 10.0, 12.0, 14.0, 15.0, 16.0)):
    out = {}
    zp = pair_s["_prof"]["z"].values
    zi = iso_s["_prof"]["z"].values
    for zt in z_list:
        if zt > pair_s["_meta"]["lz"] - 1.5:
            continue
        qp_col = "Qp" if ("Qp" in pair_s["_blk"].columns and "Qp" in iso_s["_blk"].columns) else "Q"
        Qp, Qp_se, npb = block_stats(pair_s["_blk"], qp_col, zt)
        Qi, Qi_se, nib = block_stats(iso_s["_blk"], qp_col, zt)
        Qtp, Qtp_se, _ = block_stats(pair_s["_blk"], "Q", zt)
        Qti, Qti_se, _ = block_stats(iso_s["_blk"], "Q", zt)
        Fp, Fp_se, _ = block_stats(pair_s["_blk"], "F", zt)
        Fi, Fi_se, _ = block_stats(iso_s["_blk"], "F", zt)
        cp, cp_se, _ = block_stats(pair_s["_blk"], "cmax", zt)
        ci, ci_se, _ = block_stats(iso_s["_blk"], "cmax", zt)
        DQ = Qp / max(2.0 * Qi, 1e-12)
        DQ_se = DQ * math.sqrt((Qp_se / max(Qp, 1e-12))**2 + (Qi_se / max(Qi, 1e-12))**2)
        DQt = Qtp / max(2.0 * Qti, 1e-12)
        DF = Fp / max(2.0 * Fi, 1e-12)
        DF_se = DF * math.sqrt((Fp_se / max(Fp, 1e-12))**2 + (Fi_se / max(Fi, 1e-12))**2)
        cr = cp / max(ci, 1e-12)
        cr_se = cr * math.sqrt((cp_se / max(cp, 1e-12))**2 + (ci_se / max(ci, 1e-12))**2)
        # Also masked mean-field Q_m ratio (van Reeuwijk 2016 w > 0.02 w_max)
        ip = int(np.argmin(np.abs(zp - zt)))
        ii = int(np.argmin(np.abs(zi - zt)))
        DQm = float(pair_s["_prof"]["Q_m"].values[ip] / max(2.0 * iso_s["_prof"]["Q_m"].values[ii], 1e-12))
        out[f"z={zt:.1f}"] = {
            "DQ": float(DQ), "DQ_se": float(DQ_se), "DQ_tot": float(DQt), "DQ_masked": DQm,
            "DF": float(DF), "DF_se": float(DF_se),
            "c_ratio": float(cr), "c_ratio_se": float(cr_se),
        }
    return out


def main():
    runs_dir = sys.argv[1] if len(sys.argv) > 1 else "work/PC-009257/runs"
    out_dir = sys.argv[2] if len(sys.argv) > 2 else "work/PC-009257/analysis"
    os.makedirs(out_dir, exist_ok=True)

    runs = {}
    for d in sorted(os.listdir(runs_dir)):
        mp = os.path.join(runs_dir, d, "meta.json")
        if os.path.isfile(mp):
            runs[d] = summarize_run(os.path.join(runs_dir, d))
    if not runs:
        print("No completed runs found in", runs_dir)
        return

    rows = []
    for k, r in runs.items():
        rows.append({kk: vv for kk, vv in r.items() if not kk.startswith("_")})
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(out_dir, "run_summary.csv"), index=False)
    print(df[["name", "grid", "n_plumes", "sep", "heat_mode", "G_h", "F_gain",
              "alpha_mid", "alpha_hi", "z_t_c", "z_m_c", "Q15", "Q15_se",
              "vol_bal_err", "F_budg_err", "wall_s"]].to_string(index=False))

    # Pair-vs-isolated comparisons
    pairs_map = [
        ("pilot_dry_s2", "p_pair20_dry", "p_iso_dry"),
        ("pilot_g20_s2", "p_pair20_g20", "p_iso_g20"),
        ("prod_dry_s15", "m_pair15_dry", "m_iso_dry"),
        ("prod_g20_s15", "m_pair15_g20", "m_iso_g20"),
        ("prod_g55_s15", "m_pair15_g55", "m_iso_g55"),
        ("prod_abv_s15", "m_pair15_abv", "m_iso_mid"),
        ("prod_fix_s15", "m_pair15_fix", "m_iso_fix"),
        ("prod_dry_s20", "m_pair20_dry", "m_iso_dry"),
        ("prod_g20_s20", "m_pair20_g20", "m_iso_g20"),
        ("fine_dry_s15", "f_pair15_dry", "f_iso_dry"),
        ("fine_g20_s15", "f_pair15_g20", "f_iso_g20"),
        ("wide_g20_s15", "m_pair15_g20_wide", "m_iso_g20"),
        ("cv035_g20_s15", "m_pair15_g20_cv035", "m_iso_g20"),
    ]
    comps = {}
    print("\n=== PAIR VS ISOLATED COMPARISONS (z=15D) ===")
    for tag, pn, iname in pairs_map:
        if pn in runs and iname in runs:
            comps[tag] = pair_comparison(runs[pn], runs[iname])
            c15 = comps[tag].get("z=15.0", {})
            if c15:
                print(f"  {tag:14s}: DQ(15)={c15['DQ']:.4f}+/-{c15['DQ_se']:.4f} (mask={c15['DQ_masked']:.4f}) | "
                      f"F/(2Fi)={c15['DF']:.4f}+/-{c15['DF_se']:.4f} | cmax_r={c15['c_ratio']:.4f}+/-{c15['c_ratio_se']:.4f} | "
                      f"z_m={runs[pn]['z_m_c']}")

    with open(os.path.join(out_dir, "pair_comparisons.json"), "w") as f:
        json.dump(comps, f, indent=2)

    # Generate 4-panel summary plot for s=1.5D prod (primary) or pilot fallback
    if "m_pair15_g20" in runs and "m_iso_g20" in runs and "m_pair15_dry" in runs and "m_iso_dry" in runs:
        fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.5))
        idry, iht = runs["m_iso_dry"], runs["m_iso_g20"]
        pdry, pht = runs["m_pair15_dry"], runs["m_pair15_g20"]
        z = idry["_prof"]["z"].values
        ok = (z >= 0.5) & (z <= idry["_meta"]["lz"] - 1.5)

        # Overlay extended MTT-KL-CL ODE (s=1.5D, Ri0=0.5, calibrated alpha_p from dry iso LES)
        ap_fit = max(0.07, min(0.13, float(idry["alpha_hi"])))
        ode_id = am.solve_plume_ode(n_plumes=1, b0=0.5, G_h=0.0, z_max=18.0, n_out=361, alpha_p=ap_fit)
        ode_pd = am.solve_plume_ode(n_plumes=2, s=1.5, b0=0.5, G_h=0.0, z_max=18.0, n_out=361, alpha_p=ap_fit)
        ode_ih = am.solve_plume_ode(n_plumes=1, b0=0.5, G_h=0.20, z1=2.0, z2=10.0, z_max=18.0, n_out=361, alpha_p=ap_fit)
        ode_ph = am.solve_plume_ode(n_plumes=2, s=1.5, b0=0.5, G_h=0.20, z1=2.0, z2=10.0, z_max=18.0, n_out=361, alpha_p=ap_fit)

        ax = axes[0, 0]
        ax.plot(z[ok], pdry["_prof"]["Q_m"].values[ok] / (2 * idry["_prof"]["Q_m"].values[ok]), "k-", lw=2, label="LES Dry s=1.5D")
        ax.plot(z[ok], pht["_prof"]["Q_m"].values[ok] / (2 * iht["_prof"]["Q_m"].values[ok]), "r-", lw=2, label="LES Scalar Gh=0.20")
        ax.plot(ode_pd["z"], ode_pd["Q"] / (2 * ode_id["Q"]), "k--", lw=1.1, alpha=0.65, label=f"ODE Dry (a={ap_fit:.3f})")
        ax.plot(ode_ph["z"], ode_ph["Q"] / (2 * ode_ih["Q"]), "r--", lw=1.1, alpha=0.65, label="ODE Scalar Gh=0.20")
        if "m_pair15_fix" in runs and "m_iso_fix" in runs:
            ax.plot(z[ok], runs["m_pair15_fix"]["_prof"]["Q_m"].values[ok] / (2 * runs["m_iso_fix"]["_prof"]["Q_m"].values[ok]), "b-.", lw=1.8, label="LES Fixed-heat ctrl")
        if "m_pair15_abv" in runs and "m_iso_mid" in runs:
            ax.plot(z[ok], runs["m_pair15_abv"]["_prof"]["Q_m"].values[ok] / (2 * runs["m_iso_mid"]["_prof"]["Q_m"].values[ok]), "g-", lw=1.6, alpha=0.85, label="LES Above-merger HIZ")
        if "f_pair15_g20" in runs and "f_iso_g20" in runs:
            zf = runs["f_iso_g20"]["_prof"]["z"].values
            okf = (zf >= 0.5) & (zf <= runs["f_iso_g20"]["_meta"]["lz"] - 1.5)
            ax.plot(zf[okf], runs["f_pair15_g20"]["_prof"]["Q_m"].values[okf] / (2 * runs["f_iso_g20"]["_prof"]["Q_m"].values[okf]), "m:", lw=2.2, label="Fine 144x120x216")
        ax.axhline(2**(-2/3), color="gray", ls="--", lw=0.9, label=r"Dry $2^{-2/3}=0.630$")
        ax.axhline(2**(-3/4), color="purple", ls=":", lw=0.9, label=r"Sust. $2^{-3/4}=0.595$")
        ax.axvspan(2, 10, color="orange", alpha=0.10)
        ax.set_xlabel("z / D"); ax.set_ylabel(r"$D_Q = Q_{m,\mathrm{pair}}/(2 Q_{m,\mathrm{iso}})$")
        ax.set_ylim(0.50, 1.15); ax.set_title("(a) Dilution ratio (LES vs extended MTT-KL-CL ODE)")
        ax.legend(fontsize=7, ncol=2); ax.grid(alpha=0.3)

        ax = axes[0, 1]
        ax.plot(z[ok], pdry["_prof"]["F_tot"].values[ok] / (2 * idry["_prof"]["F_tot"].values[ok]), "k-", lw=2, label="Dry")
        ax.plot(z[ok], pht["_prof"]["F_tot"].values[ok] / (2 * iht["_prof"]["F_tot"].values[ok]), "r-", lw=2, label="Scalar Gh=0.20 [2,10]")
        ax.plot(ode_ph["z"], ode_ph["F"] / (2 * ode_ih["F"]), "r--", lw=1.1, alpha=0.65, label="ODE Scalar")
        if "m_pair15_abv" in runs and "m_iso_mid" in runs:
            ax.plot(z[ok], runs["m_pair15_abv"]["_prof"]["F_tot"].values[ok] / (2 * runs["m_iso_mid"]["_prof"]["F_tot"].values[ok]), "g-", lw=1.8, label="Above-merger [7,15]")
        if "m_pair15_fix" in runs and "m_iso_fix" in runs:
            ax.plot(z[ok], runs["m_pair15_fix"]["_prof"]["F_tot"].values[ok] / (2 * runs["m_iso_fix"]["_prof"]["F_tot"].values[ok]), "b-.", lw=1.6, label="Fixed-heat ctrl")
        if "f_pair15_g20" in runs and "f_iso_g20" in runs:
            zf = runs["f_iso_g20"]["_prof"]["z"].values
            okf = (zf >= 0.5) & (zf <= runs["f_iso_g20"]["_meta"]["lz"] - 1.5)
            ax.plot(zf[okf], runs["f_pair15_g20"]["_prof"]["F_tot"].values[okf] / (2 * runs["f_iso_g20"]["_prof"]["F_tot"].values[okf]), "m:", lw=2.2, label="Fine 144x120x216")
        ax.axhline(1.0, color="gray", ls="--", lw=0.9)
        ax.axhline(2**(-0.25), color="purple", ls=":", lw=0.9, label=r"Sust. $2^{-1/4}=0.841$")
        ax.axvspan(2, 10, color="orange", alpha=0.10)
        ax.set_xlabel("z / D"); ax.set_ylabel(r"$F_{\mathrm{pair}} / (2 F_{\mathrm{iso}})$")
        ax.set_ylim(0.75, 1.15); ax.set_title("(b) Residence-time buoyancy-flux feedback")
        ax.legend(fontsize=7.5); ax.grid(alpha=0.3)

        ax = axes[1, 0]
        ax.plot(z[ok], idry["_alpha_norm"][ok], "k--", lw=1.5, label="Iso dry")
        ax.plot(z[ok], iht["_alpha_norm"][ok], "r--", lw=1.5, label="Iso scalar Gh=0.20")
        ax.plot(z[ok], pdry["_alpha_norm"][ok], "k-", lw=2, label=r"Pair dry ($\alpha_Q/\sqrt{2}$)")
        ax.plot(z[ok], pht["_alpha_norm"][ok], "r-", lw=2, label=r"Pair scalar ($\alpha_Q/\sqrt{2}$)")
        if "m_pair15_abv" in runs:
            ax.plot(z[ok], runs["m_pair15_abv"]["_alpha_norm"][ok], "g-", lw=1.6, label="Pair above-merger")
        ax.axvspan(2, 10, color="orange", alpha=0.10, label="HIZ [2D,10D]")
        ax.set_xlabel("z / D"); ax.set_ylabel(r"$\alpha_{\mathrm{eff}}(z)$")
        ax.set_ylim(0.0, 0.22); ax.set_title("(c) Effective entrainment coefficient")
        ax.legend(fontsize=7.5); ax.grid(alpha=0.3)

        ax = axes[1, 1]
        ax.plot(z[ok], pdry["_xc"][ok], "k-", lw=2, label=f"Dry (zm={pdry['z_m_c']})")
        ax.plot(z[ok], pht["_xc"][ok], "r-", lw=2, label=f"Scalar Gh=0.20 (zm={pht['z_m_c']})")
        ax.plot(ode_pd["z"], ode_pd["xc"], "k--", lw=1.1, alpha=0.65, label=f"ODE Dry (zm={ode_pd['z_m']:.1f})")
        ax.plot(ode_ph["z"], ode_ph["xc"], "r--", lw=1.1, alpha=0.65, label=f"ODE Scalar (zm={ode_ph['z_m']:.1f})")
        if "m_pair15_fix" in runs:
            ax.plot(z[ok], runs["m_pair15_fix"]["_xc"][ok], "b-.", lw=1.6, label=f"Fixed-heat (zm={runs['m_pair15_fix']['z_m_c']})")
        if "f_pair15_g20" in runs:
            zf = runs["f_pair15_g20"]["_prof"]["z"].values
            okf = (zf >= 0.5) & (zf <= runs["f_pair15_g20"]["_meta"]["lz"] - 1.5)
            ax.plot(zf[okf], runs["f_pair15_g20"]["_xc"][okf], "m:", lw=2.2, label=f"Fine 144 (zm={runs['f_pair15_g20']['z_m_c']})")
        ax.axvspan(2, 10, color="orange", alpha=0.10)
        ax.set_xlabel("z / D"); ax.set_ylabel(r"$x_c(z) / D$")
        ax.set_title("(d) Scalar peak separation trajectory (s=1.5D)")
        ax.legend(fontsize=7.5); ax.grid(alpha=0.3)

        plt.tight_layout()
        fig.savefig(os.path.join(out_dir, "pc009257_summary.png"), dpi=160)
        plt.close(fig)
        print(f"Saved {out_dir}/pc009257_summary.png")
        return

    use_prefix = "p" if ("p_pair20_g20" in runs and "p_iso_g20" in runs) else None
    if use_prefix:
        fig, axes = plt.subplots(2, 2, figsize=(11, 8.2))
        idry, iht = runs[f"{use_prefix}_iso_dry"], runs[f"{use_prefix}_iso_g20"]
        pdry, pht = runs[f"{use_prefix}_pair20_dry"], runs[f"{use_prefix}_pair20_g20"]
        z = idry["_prof"]["z"].values
        ok = (z >= 0.5) & (z <= idry["_meta"]["lz"] - 1.5)

        # (a) Dilution ratio D_Q(z) using plume-masked mean-field Q_m (van Reeuwijk 2016)
        ax = axes[0, 0]
        ax.plot(z[ok], pdry["_prof"]["Q_m"].values[ok] / (2 * idry["_prof"]["Q_m"].values[ok]), "k-", lw=2, label="Dry pair s=2D")
        ax.plot(z[ok], pht["_prof"]["Q_m"].values[ok] / (2 * iht["_prof"]["Q_m"].values[ok]), "r-", lw=2, label="Heated scalar (G_h=0.20)")
        if "m_pair20_fix" in runs and "m_iso_fix" in runs:
            ax.plot(z[ok], runs["m_pair20_fix"]["_prof"]["Q_m"].values[ok] / (2 * runs["m_iso_fix"]["_prof"]["Q_m"].values[ok]), "b--", lw=1.7, label="Fixed-heat control")
        if "f_pair20_g20" in runs and "f_iso_g20" in runs:
            zf = runs["f_iso_g20"]["_prof"]["z"].values
            okf = (zf >= 0.5) & (zf <= runs["f_iso_g20"]["_meta"]["lz"] - 1.5)
            ax.plot(zf[okf], runs["f_pair20_g20"]["_prof"]["Q_m"].values[okf] / (2 * runs["f_iso_g20"]["_prof"]["Q_m"].values[okf]), "r:", lw=2, label="Fine 144x120x216")
        ax.axhline(2**(-2/3), color="gray", ls="--", lw=1, label=r"Dry $2^{-2/3}=0.630$")
        ax.axhline(2**(-3/4), color="purple", ls=":", lw=1, label=r"Sust. $2^{-3/4}=0.595$")
        ax.set_xlabel("z / D"); ax.set_ylabel(r"$D_Q = Q_{\mathrm{pair}}/(2 Q_{\mathrm{iso}})$")
        ax.set_title("(a) Dilution ratio"); ax.legend(fontsize=7.5); ax.grid(alpha=0.3)

        # (b) Buoyancy flux ratio F_pair / (2 F_iso)
        ax = axes[0, 1]
        ax.plot(z[ok], pdry["_prof"]["F_tot"].values[ok] / (2 * idry["_prof"]["F_tot"].values[ok]), "k-", lw=2, label="Dry")
        ax.plot(z[ok], pht["_prof"]["F_tot"].values[ok] / (2 * iht["_prof"]["F_tot"].values[ok]), "r-", lw=2, label="Heated scalar (G_h=0.20)")
        if "m_pair15_abv" in runs and "m_iso_mid" in runs:
            ax.plot(z[ok], runs["m_pair15_abv"]["_prof"]["F_tot"].values[ok] / (2 * runs["m_iso_mid"]["_prof"]["F_tot"].values[ok]), "g-.", lw=1.8, label="Above-merger s=1.5D")
        ax.axhline(1.0, color="gray", ls="--", lw=1)
        ax.axhline(2**(-0.25), color="purple", ls=":", lw=1, label=r"Sust. $2^{-1/4}=0.841$")
        ax.set_xlabel("z / D"); ax.set_ylabel(r"$F_{\mathrm{pair}} / (2 F_{\mathrm{iso}})$")
        ax.set_title("(b) Residence-time buoyancy-flux feedback"); ax.legend(fontsize=8); ax.grid(alpha=0.3)

        # (c) Effective entrainment alpha_norm(z)
        ax = axes[1, 0]
        ax.plot(z[ok], idry["_alpha_norm"][ok], "k--", lw=1.6, label="Iso dry")
        ax.plot(z[ok], iht["_alpha_norm"][ok], "r--", lw=1.6, label="Iso heated (G_h=0.20)")
        ax.plot(z[ok], pdry["_alpha_norm"][ok], "k-", lw=2, label=r"Pair dry ($\alpha_Q/\sqrt{2}$)")
        ax.plot(z[ok], pht["_alpha_norm"][ok], "r-", lw=2, label=r"Pair heated ($\alpha_Q/\sqrt{2}$)")
        ax.axvspan(2, 10, color="orange", alpha=0.12, label="HIZ [2D, 10D]")
        ax.set_xlabel("z / D"); ax.set_ylabel(r"$\alpha_{\mathrm{eff}}(z)$")
        ax.set_title("(c) Effective entrainment coefficient"); ax.legend(fontsize=7.5); ax.grid(alpha=0.3)

        # (d) Plume center separation x_c(z)
        ax = axes[1, 1]
        ax.plot(z[ok], pdry["_xc"][ok], "k-", lw=2, label="Pair dry s=2D")
        ax.plot(z[ok], pht["_xc"][ok], "r-", lw=2, label="Pair heated s=2D (G_h=0.20)")
        if "m_pair20_g55" in runs:
            ax.plot(z[ok], runs["m_pair20_g55"]["_xc"][ok], "m-.", lw=1.8, label="Pair heated s=2D (G_h=0.55)")
        ax.axvspan(2, 10, color="orange", alpha=0.12)
        ax.set_xlabel("z / D"); ax.set_ylabel(r"$x_c(z) / D$")
        ax.set_title("(d) Scalar peak separation trajectory"); ax.legend(fontsize=8); ax.grid(alpha=0.3)

        plt.tight_layout()
        fig.savefig(os.path.join(out_dir, "pc009257_summary.png"), dpi=160)
        plt.close(fig)
        print(f"Saved {out_dir}/pc009257_summary.png")


if __name__ == "__main__":
    main()
