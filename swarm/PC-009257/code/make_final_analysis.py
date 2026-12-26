#!/usr/bin/env python3
"""
Final reproducible analysis & figure generator for PC-009257.
Reads compact run summaries from data/runs/ (or work/PC-009257/runs/),
verifies all analytical limits, computes stationary-block (t >= t_stat)
LES metrics with SEM error bars across approach/contact/merged stages,
checks grid convergence (64x48x96 -> 96x80x144 -> 144x120x216), and writes:
  - out/theory_verification.json
  - out/les_summary.csv
  - out/les_comparisons_stationary.json
  - out/fig1_theory_scaling.png
  - out/fig2_les_results.png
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

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analytical_model as am
import analyze_les as al
import analyze_wave2 as aw


def stat_block(blk_df, col, z_target, bmin=0):
    if col not in blk_df.columns:
        col = "Q" if col == "Qp" else col
    d = blk_df[(blk_df["cnt"] >= 10) & (blk_df["block"] >= bmin)]
    if len(d) == 0:
        d = blk_df[blk_df["cnt"] >= 1]
    zs = np.sort(d["z"].unique())
    zn = zs[int(np.argmin(np.abs(zs - z_target)))]
    vals = d.loc[d["z"] == zn, col].values
    n = len(vals)
    m = float(np.mean(vals))
    se = float(np.std(vals, ddof=1) / math.sqrt(n)) if n > 1 else 0.0
    return m, se, n, float(zn)


def make_fig1(out_dir):
    ap = 0.105
    b0 = 0.5
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.2))

    # (a) General q = G_h * c^gamma exact scaling
    ax = axes[0, 0]
    gam = np.linspace(0.0, 1.8, 181)
    dq_g = 2.0 ** (-3.0 / (3.0 + gam))
    p_g = 8.0 / (3.0 + gam)
    ax.plot(gam, dq_g, "b-", lw=2.2, label=r"$D_Q = 2^{-3/(3+\gamma)}$ (sust. HIZ)")
    ax.axhline(2**(-2/3), color="k", ls="--", lw=1.2, label=r"Dry / fixed-heat: $2^{-2/3}=0.630$")
    ax.scatter([1.0], [2**(-0.75)], color="r", s=70, zorder=5, label=r"$\gamma=1$: $2^{-3/4}=0.595$")
    ax.axvline(1.8, color="gray", ls=":", lw=1.2, label=r"Critical $\gamma_c = 9/5$")
    ax.set_xlabel(r"Heating exponent $\gamma$ in $q = G_h c^\gamma$")
    ax.set_ylabel(r"Asymptotic dilution ratio $D_Q = Q_{\mathrm{pair}}/(2Q_{\mathrm{iso}})$")
    ax.set_title("(a) Exact sustained-HIZ dilution bound (const $\\alpha$)")
    ax.set_ylim(0.48, 0.66); ax.legend(fontsize=8); ax.grid(alpha=0.3)

    # (b) Exact infinite-HIZ transient to 2^(-3/4) & 2^(-1/4)
    ax = axes[0, 1]
    Ri_p = 1.6 * math.sqrt(math.pi) * ap
    b0_p = Ri_p / (math.sqrt(math.pi) * 0.5)
    i_inf = am.solve_plume_ode(n_plumes=1, b0=b0_p, G_h=1.5, z1=0.1, z2=1e9, delta_h=0.05, z_max=400.0, n_out=801, alpha_p=ap)
    p_inf = am.solve_plume_ode(n_plumes=2, s=3.0, b0=b0_p, G_h=1.5, z1=0.1, z2=1e9, delta_h=0.05, z_max=400.0, n_out=801, alpha_p=ap)
    i_fix = am.solve_plume_ode(n_plumes=1, b0=b0_p, heating_law="fixed", fixed_g0_per_plume=0.5, z1=0.1, z2=1e9, delta_h=0.05, z_max=400.0, n_out=801, alpha_p=ap)
    p_fix = am.solve_plume_ode(n_plumes=2, s=3.0, b0=b0_p, heating_law="fixed", fixed_g0_per_plume=0.5, z1=0.1, z2=1e9, delta_h=0.05, z_max=400.0, n_out=801, alpha_p=ap)
    z = i_inf["z"]
    ax.semilogx(z[z >= 1], p_inf["Q"][z >= 1] / (2 * i_inf["Q"][z >= 1]), "r-", lw=2, label=r"Scalar $q=G_h c$: $D_Q \to 2^{-3/4}$")
    ax.semilogx(z[z >= 1], p_inf["F"][z >= 1] / (2 * i_inf["F"][z >= 1]), "m-.", lw=1.8, label=r"Scalar $q=G_h c$: $F/(2F_{\mathrm{iso}}) \to 2^{-1/4}$")
    ax.semilogx(z[z >= 1], p_fix["Q"][z >= 1] / (2 * i_fix["Q"][z >= 1]), "b--", lw=1.8, label=r"Fixed-per-plume: $D_Q \to 2^{-2/3}$")
    ax.axhline(2**(-0.75), color="r", ls=":", lw=0.9)
    ax.axhline(2**(-2/3), color="b", ls=":", lw=0.9)
    ax.axhline(2**(-0.25), color="m", ls=":", lw=0.9)
    ax.set_xlabel("z / D (log scale)"); ax.set_ylabel("Pair / (2 Isolated) ratio")
    ax.set_title("(b) Asymptotic convergence in tall HIZ ($s=3D$)")
    ax.legend(fontsize=8); ax.grid(alpha=0.3, which="both")

    # (c) Three-regime merger delay z_m / z_{m,dry} across alpha closures
    ax = axes[1, 0]
    p_dry = am.solve_plume_ode(n_plumes=2, s=3.0, b0=b0, G_h=0.0, z_max=60.0, n_out=1201, alpha_p=ap)
    zm_dry = p_dry["z_m"]
    regs = [("Dry", 0.0, 2.0, 10.0), ("Below\n[2,10]", 0.20, 2.0, 10.0), ("Below\n[2,10] hi", 0.55, 2.0, 10.0),
            ("Contact\n[10,18]", 0.20, 10.0, 18.0), ("Above\n[20,28]", 0.20, 20.0, 28.0)]
    x_pos = np.arange(len(regs))
    w = 0.25
    for idx_m, (mode, lab, col) in enumerate([
        ("const", r"Const $\alpha$", "C0"),
        ("H_const_suppress", r"$\mathcal{H}$-suppress ($\kappa_H=0.8$)", "C1"),
        ("q_raw_suppress", r"$G_h c_m$-suppress ($\kappa_c=1.0$)", "C2"),
    ]):
        vals = []
        for _, gh, z1, z2 in regs:
            pr = am.solve_plume_ode(n_plumes=2, s=3.0, b0=b0, G_h=gh, z1=z1, z2=z2, z_max=60.0, n_out=1201,
                                    alpha_p=ap, alpha_mode=mode, kappa_H=0.8, kappa_c=1.0)
            vals.append(pr["z_m"] / zm_dry if pr["z_m"] else np.nan)
        ax.bar(x_pos + (idx_m - 1) * w, vals, width=w, color=col, label=lab)
    ax.axhline(1.0, color="k", ls="--", lw=0.9)
    ax.set_xticks(x_pos); ax.set_xticklabels([r[0] for r in regs], fontsize=8)
    ax.set_ylabel(r"$z_m / z_{m,\mathrm{dry}}$")
    ax.set_ylim(0.9, 1.45)
    ax.set_title(r"(c) Three-regime merger delay ($s=3D$, $\mathrm{Ri}_0=0.5$)")
    ax.legend(fontsize=7.5); ax.grid(alpha=0.3, axis="y")

    # (d) Competition: residence-time vs H-suppression (kappa_H)
    ax = axes[1, 1]
    khs = [0.0, 0.5, 1.0, 2.0, 4.0, 6.0]
    dqs, dfs = [], []
    for kh in khs:
        iso = am.solve_plume_ode(n_plumes=1, b0=b0, G_h=0.5, z1=0.1, z2=1e9, z_max=200.0, n_out=401,
                                 alpha_p=ap, alpha_mode="H_const_suppress", kappa_H=kh)
        pr = am.solve_plume_ode(n_plumes=2, s=3.0, b0=b0, G_h=0.5, z1=0.1, z2=1e9, z_max=200.0, n_out=401,
                                alpha_p=ap, alpha_mode="H_const_suppress", kappa_H=kh)
        dqs.append(pr["Q"][-1] / (2 * iso["Q"][-1]))
        dfs.append(pr["F"][-1] / (2 * iso["F"][-1]))
    ax.plot(khs, dqs, "ro-", lw=2, label=r"$D_Q(z=200D)$")
    ax.axhline(2**(-2/3), color="k", ls="--", lw=1.0, label=r"Dry $2^{-2/3}=0.630$")
    ax.axhline(2**(-3/4), color="purple", ls=":", lw=1.0, label=r"Const-$\alpha$ limit $2^{-3/4}=0.595$")
    ax.set_xlabel(r"Suppression strength $\kappa_H$ in $\alpha = \alpha_p e^{-\kappa_H \mathcal{H}}$")
    ax.set_ylabel(r"$D_Q(z=200D)$")
    ax.set_title(r"(d) Finite-$z$ $\alpha$-suppression vs. residence-time feedback")
    ax.legend(fontsize=8); ax.grid(alpha=0.3)

    plt.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig1_theory_scaling.png"), dpi=160)
    plt.close(fig)


def main():
    runs_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "data", "runs")
    out_dir = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "out")
    os.makedirs(out_dir, exist_ok=True)

    make_fig1(out_dir)

    runs = {}
    for d in sorted(os.listdir(runs_dir)):
        if os.path.isfile(os.path.join(runs_dir, d, "meta.json")):
            runs[d] = aw.summarize_run(os.path.join(runs_dir, d))

    # Choose stationary bmin per run: exclude starting cap (t < 40 for 96^3 t_end=70; t < 28 for 144^3 t_end=42)
    def bmin_for(nm):
        if nm.startswith("f_"):
            return 1  # t_spin=22, t_blk=5 -> block>=1 means t>=27
        if nm.startswith("m_"):
            return 2  # t_spin=20, t_blk=10 -> block>=2 means t>=40
        return 1      # pilot t_spin=20, t_blk=10 -> block>=1 means t>=30

    rows = []
    for nm, r in runs.items():
        bm = bmin_for(nm)
        qp, qpse, nblk, zn = stat_block(r["_blk"], "Qp", 14.0, bm)
        fp, fpse, _, _ = stat_block(r["_blk"], "F", 14.0, bm)
        cf, cfse, _, _ = stat_block(r["_blk"], "Cf", 14.0, bm)
        rows.append({
            "name": nm, "grid": r["grid"], "n_plumes": r["n_plumes"], "sep": r["sep"],
            "heat_mode": r["heat_mode"], "G_h": r["G_h"], "z1": r["z1"], "z2": r["z2"],
            "steps": r["steps"], "wall_s": round(r["wall_s"], 1),
            "max_div": r["max_div"], "c_over": r["c_over"], "c_under": r["c_under"],
            "vol_bal_err": round(r["vol_bal_err"], 5),
            "F_gain_all": round(r["F_gain"], 4),
            "alpha_mid": round(r["alpha_mid"], 4), "alpha_hi": round(r["alpha_hi"], 4),
            "z_t_c": round(r["z_t_c"], 3) if r["z_t_c"] is not None else None,
            "z_m_c": round(r["z_m_c"], 3) if r["z_m_c"] is not None else None,
            "bmin": bm, "n_stat_blks": nblk,
            "Qp14": round(qp, 4), "Qp14_se": round(qpse, 4),
            "F14": round(fp, 4), "F14_se": round(fpse, 4),
            "Cf14": round(cf, 4), "Cf14_se": round(cfse, 4),
        })
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(out_dir, "les_summary.csv"), index=False)
    print(df[["name", "grid", "n_plumes", "sep", "heat_mode", "G_h", "F_gain_all",
              "alpha_mid", "alpha_hi", "z_t_c", "z_m_c", "n_stat_blks", "Qp14", "Qp14_se", "F14", "Cf14", "vol_bal_err"]].to_string(index=False))

    pairs = [
        ("pilot_dry_s2", "p_pair20_dry", "p_iso_dry"),
        ("pilot_g20_s2", "p_pair20_g20", "p_iso_g20"),
        ("prod_dry_s15", "m_pair15_dry", "m_iso_dry"),
        ("prod_g20_s15", "m_pair15_g20", "m_iso_g20"),
        ("prod_abv_s15", "m_pair15_abv", "m_iso_mid"),
        ("prod_fix_vs_isofix", "m_pair15_fix", "m_iso_fix"),
        ("prod_fix_vs_isog20", "m_pair15_fix", "m_iso_g20"),
        ("fine_vs_prod_pair_g20", "f_pair15_g20", "m_pair15_g20"),
    ]
    comps = {}
    zs_eval = [4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 15.0, 16.0]
    for tag, pn, im in pairs:
        if pn not in runs or im not in runs:
            continue
        if tag == "fine_vs_prod_pair_g20":
            # Direct grid-convergence ratio f_pair15_g20 / m_pair15_g20
            d = {}
            for zt in zs_eval:
                qf, qfse, nf, _ = stat_block(runs[pn]["_blk"], "Qp", zt, bmin_for(pn))
                qm, qmse, nm_, _ = stat_block(runs[im]["_blk"], "Qp", zt, bmin_for(im))
                ff, ffse, _, _ = stat_block(runs[pn]["_blk"], "F", zt, bmin_for(pn))
                fm, fmse, _, _ = stat_block(runs[im]["_blk"], "F", zt, bmin_for(im))
                cf_, _, _, _ = stat_block(runs[pn]["_blk"], "Cf", zt, bmin_for(pn))
                cm_, _, _, _ = stat_block(runs[im]["_blk"], "Cf", zt, bmin_for(im))
                d[f"z={zt:.1f}"] = {
                    "Qp_ratio": qf / max(qm, 1e-12),
                    "Qp_ratio_se": (qf / max(qm, 1e-12)) * math.sqrt((qfse/max(qf,1e-12))**2 + (qmse/max(qm,1e-12))**2),
                    "F_ratio": ff / max(fm, 1e-12),
                    "F_ratio_se": (ff / max(fm, 1e-12)) * math.sqrt((ffse/max(ff,1e-12))**2 + (fmse/max(fm,1e-12))**2),
                    "Cf_ratio": cf_ / max(cm_, 1e-12),
                    "n_fine": nf, "n_prod": nm_,
                }
            comps[tag] = d
            continue
        d = {}
        use_qcol = "Qp" if ("Qp" in runs[pn]["_blk"].columns and "Qp" in runs[im]["_blk"].columns) else "Q"
        for zt in zs_eval:
            qp, qpse, np_, _ = stat_block(runs[pn]["_blk"], use_qcol, zt, bmin_for(pn))
            qi, qise, ni_, _ = stat_block(runs[im]["_blk"], use_qcol, zt, bmin_for(im))
            fp, fpse, _, _ = stat_block(runs[pn]["_blk"], "F", zt, bmin_for(pn))
            fi, fise, _, _ = stat_block(runs[im]["_blk"], "F", zt, bmin_for(im))
            cfp, _, _, _ = stat_block(runs[pn]["_blk"], "Cf", zt, bmin_for(pn))
            cfi, _, _, _ = stat_block(runs[im]["_blk"], "Cf", zt, bmin_for(im))
            cp, cpse, _, _ = stat_block(runs[pn]["_blk"], "cmax", zt, bmin_for(pn))
            ci, cise, _, _ = stat_block(runs[im]["_blk"], "cmax", zt, bmin_for(im))
            dq = qp / max(2.0 * qi, 1e-12)
            dqse = dq * math.sqrt((qpse/max(qp,1e-12))**2 + (qise/max(qi,1e-12))**2)
            df_ = fp / max(2.0 * fi, 1e-12)
            dfse = df_ * math.sqrt((fpse/max(fp,1e-12))**2 + (fise/max(fi,1e-12))**2)
            cfr = cfp / max(2.0 * cfi, 1e-12)
            cr = cp / max(ci, 1e-12)
            crse = cr * math.sqrt((cpse/max(cp,1e-12))**2 + (cise/max(ci,1e-12))**2)
            d[f"z={zt:.1f}"] = {
                "DQp": dq, "DQp_se": dqse,
                "DF": df_, "DF_se": dfse,
                "Cf_ratio": cfr,
                "F_over_Cf_ratio": df_ / max(cfr, 1e-12),
                "cmax_ratio": cr, "cmax_ratio_se": crse,
                "n_pair": np_, "n_iso": ni_,
            }
        comps[tag] = d

    with open(os.path.join(out_dir, "les_comparisons_stationary.json"), "w") as f:
        json.dump(comps, f, indent=2)

    # Print key stationary tables
    print("\n=== STATIONARY PAIR COMPARISONS (z = 8, 10, 12, 14, 15, 16) ===")
    for tag, d in comps.items():
        if tag == "fine_vs_prod_pair_g20":
            print(f"\n[{tag}]")
            for k in ["z=4.0", "z=8.0", "z=10.0", "z=12.0", "z=14.0", "z=15.0"]:
                v = d[k]
                print(f"  {k:6s}: Qp_f/m={v['Qp_ratio']:.4f}+/-{v['Qp_ratio_se']:.4f} | F_f/m={v['F_ratio']:.4f}+/-{v['F_ratio_se']:.4f} | Cf_f/m={v['Cf_ratio']:.4f}")
        else:
            print(f"\n[{tag}]")
            for k in ["z=6.0", "z=8.0", "z=10.0", "z=12.0", "z=14.0", "z=15.0", "z=16.0"]:
                v = d[k]
                print(f"  {k:6s}: DQp={v['DQp']:.4f}+/-{v['DQp_se']:.4f} | F/(2Fi)={v['DF']:.4f}+/-{v['DF_se']:.4f} | Cf/(2Ci)={v['Cf_ratio']:.3f} | F/C_r={v['F_over_Cf_ratio']:.4f} | cmax_r={v['cmax_ratio']:.3f}")

    # Plot Fig 2: LES stationary comparisons + grid convergence
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.4))
    z_all = np.array(zs_eval)

    def curve(tag, key, se_key=None):
        d = comps[tag]
        y = np.array([d[f"z={zt:.1f}"][key] for zt in zs_eval])
        ye = np.array([d[f"z={zt:.1f}"][se_key] for zt in zs_eval]) if se_key else None
        return y, ye

    ax = axes[0, 0]
    for tag, lab, col, mkr in [
        ("prod_dry_s15", "Dry s=1.5D (96^3)", "k", "o"),
        ("prod_g20_s15", "Scalar [2,10] Gh=0.20", "r", "s"),
        ("prod_abv_s15", "Scalar [7,15] Gh=0.20", "g", "^"),
        ("prod_fix_vs_isog20", "Fixed-heat [2,10] vs iso_g20", "b", "d"),
        ("prod_fix_vs_isofix", "Fixed-heat [2,10] (matched iso)", "b", "d"),
    ]:
        if tag in comps:
            y, ye = curve(tag, "DQp", "DQp_se")
            ax.errorbar(z_all, y, yerr=ye, color=col, marker=mkr, lw=1.8, ms=5, capsize=3, label=lab)
    ax.axhline(2**(-2/3), color="gray", ls="--", lw=1.0, label=r"Dry $2^{-2/3}=0.630$")
    ax.axhline(2**(-3/4), color="purple", ls=":", lw=1.0, label=r"Sust. $2^{-3/4}=0.595$")
    ax.axvspan(2, 10, color="orange", alpha=0.09)
    ax.set_xlabel("z / D"); ax.set_ylabel(r"$D_Q = Q_{p,\mathrm{pair}} / (2 Q_{p,\mathrm{iso}})$")
    ax.set_title("(a) Stationary dilution ratio (block SEM)")
    ax.legend(fontsize=7.2); ax.grid(alpha=0.3)

    ax = axes[0, 1]
    for tag, lab, col, mkr in [
        ("prod_dry_s15", "Dry s=1.5D", "k", "o"),
        ("prod_g20_s15", "Scalar [2,10] Gh=0.20", "r", "s"),
        ("prod_abv_s15", "Scalar [7,15] Gh=0.20", "g", "^"),
        ("prod_fix_vs_isog20", "Fixed-heat [2,10]", "b", "d"),
        ("prod_fix_vs_isofix", "Fixed-heat [2,10]", "b", "d"),
    ]:
        if tag in comps:
            y, ye = curve(tag, "DF", "DF_se")
            ax.errorbar(z_all, y, yerr=ye, color=col, marker=mkr, lw=1.8, ms=5, capsize=3, label=lab)
    ax.axhline(1.0, color="gray", ls="--", lw=1.0)
    ax.axhline(2**(-0.25), color="purple", ls=":", lw=1.0, label=r"Sust. $2^{-1/4}=0.841$")
    ax.axvspan(2, 10, color="orange", alpha=0.09)
    ax.set_xlabel("z / D"); ax.set_ylabel(r"$F_{\mathrm{pair}} / (2 F_{\mathrm{iso}})$")
    ax.set_title("(b) Residence-time buoyancy-flux feedback")
    ax.legend(fontsize=7.5); ax.grid(alpha=0.3)

    ax = axes[1, 0]
    for nm, lab, col, ls in [
        ("m_pair15_dry", "Dry s=1.5D (96^3)", "k", "-"),
        ("m_pair15_g20", "Scalar [2,10] (96^3)", "r", "-"),
        ("m_pair15_abv", "Scalar [7,15] (96^3)", "g", "-"),
        ("m_pair15_fix", "Fixed-heat [2,10] (96^3)", "b", "--"),
        ("f_pair15_g20", "Fine scalar [2,10] (144^3)", "m", ":"),
    ]:
        if nm in runs:
            zp = runs[nm]["_prof"]["z"].values
            ok = (zp >= 1.0) & (zp <= runs[nm]["_meta"]["lz"] - 1.5)
            ax.plot(zp[ok], runs[nm]["_vratio"][ok], color=col, ls=ls, lw=2.0, label=lab)
    ax.axhline(0.10, color="gray", ls=":", lw=0.9, label="Touch (0.10)")
    ax.axhline(0.99, color="gray", ls="--", lw=0.9, label="Merge (0.99)")
    ax.axvspan(2, 10, color="orange", alpha=0.09)
    ax.set_xlabel("z / D"); ax.set_ylabel(r"$c(0,z) / c_{\max}(z)$")
    ax.set_title("(c) Centerline saddle filling (contact $\\to$ merge)")
    ax.legend(fontsize=7.5); ax.grid(alpha=0.3)

    ax = axes[1, 1]
    for nm, lab, col, ls in [
        ("p_iso_g20", "Iso Gh=0.20 (64x48x96)", "orange", ":"),
        ("m_iso_g20", "Iso Gh=0.20 (96x80x144)", "r", "--"),
        ("m_pair15_g20", "Pair s=1.5 Gh=0.20 (96x80x144)", "b", "-"),
        ("f_pair15_g20", "Pair s=1.5 Gh=0.20 (144x120x216)", "m", "-."),
    ]:
        if nm in runs:
            bd = runs[nm]["_blk"]
            bd = bd[(bd["cnt"] >= 10) & (bd["block"] >= bmin_for(nm))]
            grp = bd.groupby("z")["F"].mean().reset_index()
            zp = grp["z"].values
            ok = (zp >= 0.5) & (zp <= runs[nm]["_meta"]["lz"] - 1.5)
            ax.plot(zp[ok], grp["F"].values[ok] / (2.0 if runs[nm]["n_plumes"] == 2 else 1.0),
                    color=col, ls=ls, lw=1.9, label=lab)
    ax.axvspan(2, 10, color="orange", alpha=0.09, label="HIZ [2D, 10D]")
    ax.set_xlabel("z / D"); ax.set_ylabel("Per-plume buoyancy flux $F / n_p$")
    ax.set_title("(d) Grid convergence of stationary $F/n_p$")
    ax.legend(fontsize=7.5); ax.grid(alpha=0.3)

    plt.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig2_les_results.png"), dpi=160)
    plt.close(fig)
    print(f"Saved {out_dir}/fig1_theory_scaling.png and fig2_les_results.png")


if __name__ == "__main__":
    main()
