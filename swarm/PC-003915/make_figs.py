#!/usr/bin/env python3
"""Generate publication-quality summary figures for PC-003915 (4-seed converged ensemble)."""
import glob
import os
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def parse_summaries(path):
    rows = []
    if not os.path.exists(path):
        return rows
    with open(path) as fp:
        for line in fp:
            if not line.startswith("# SUMMARY "):
                continue
            kv = dict(re.findall(r"(\w+)=([^\s]+)", line))
            if "mode" not in kv or "phi" not in kv:
                continue

            def pv(k):
                s = kv.get(k, "nan")
                return float(s.split("(")[0])

            def pse(k):
                s = kv.get(k, "")
                return float(s.split("(")[1].rstrip(")")) if "(" in s else np.nan

            rows.append({
                "mode": kv["mode"], "phi": float(kv["phi"]), "v0": float(kv["v0"]),
                "M": int(kv.get("M", "0")), "conv": int(kv.get("conv", "0")),
                "seed": kv.get("seed", "orig"),
                "c": pv("c"), "c_se": pse("c"), "p": pv("p"), "p_se": pse("p"),
                "e": pv("e"), "sig_dir": pv("sig_dir"), "sig_dir_se": pse("sig_dir"),
                "sig_MR": pv("sig_MR"), "sig_RF": pv("sig_RF"),
                "D_na_v": pv("D_na_v"), "zeta_eff": pv("zeta_eff"),
            })
    return rows


def load_ensemble(datadir):
    orig = {}
    for fn in ["block1.log", "block2.log", "block3.log"]:
        for r in parse_summaries(os.path.join(datadir, fn)):
            orig[(r["mode"], r["phi"], r["v0"])] = r
    cont = dict(orig)
    for r in parse_summaries(os.path.join(datadir, "continued.log")):
        cont[(r["mode"], r["phi"], r["v0"])] = r
    all_ds = {"cont": cont}
    for r in parse_summaries(os.path.join(datadir, "seeds.log")):
        all_ds.setdefault(r["seed"], {})[(r["mode"], r["phi"], r["v0"])] = r
    ds_names = sorted(all_ds.keys())
    # Build pooled mean & SD across available realizations
    pooled = {}
    for k in orig:
        avail = [all_ds[dn][k] for dn in ds_names if k in all_ds[dn]]
        rec = {"n": len(avail)}
        for fld in ["c", "p", "e", "sig_MR", "sig_dir", "D_na_v", "zeta_eff"]:
            vals = np.array([a[fld] for a in avail])
            rec[fld] = float(vals.mean())
            rec[fld + "_sd"] = float(vals.std(ddof=1)) if len(vals) > 1 else 0.0
        rec["sig_dir_se"] = float(np.sqrt(np.sum([a["sig_dir_se"] ** 2 for a in avail])) / len(avail))
        pooled[k] = rec
    return orig, cont, all_ds, ds_names, pooled


def fit_ols(vs, ys):
    lv, ly = np.log(vs), np.log(ys)
    coef, cov = np.polyfit(lv, ly, 1, cov=True)
    return float(coef[0]), float(np.sqrt(cov[0, 0]))


def main():
    outdir = os.environ.get("FIG_DIR", "figs")
    datadir = os.environ.get("DATA_DIR", "data_v2")
    os.makedirs(outdir, exist_ok=True)
    orig, cont, all_ds, ds_names, best = load_ensemble(datadir)
    if not best:
        print("No summary logs found in", datadir)
        return

    phis_plot = [p for p in [2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 14.0, 20.0]
                 if any(k[1] == p for k in best)]
    cmap = plt.cm.viridis(np.linspace(0.08, 0.92, max(len(phis_plot), 1)))

    K_ens = len(ds_names)
    # Fig 1: K-seed averaged flow curves sigma_MR(v0) RF (solid) vs SH (dashed/open)
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.5))
    ax = axes[0]
    for col, phi in zip(cmap, phis_plot):
        for mode, ls, mk, fc in [("RF", "-", "o", col), ("SH", "--", "s", "none")]:
            pts = sorted([(k[2], v["sig_MR"], v["sig_MR_sd"] / np.sqrt(v["n"]))
                          for k, v in best.items() if k[0] == mode and k[1] == phi])
            if not pts:
                continue
            vs, ss, se = zip(*pts)
            lbl = f"$\\hat\\varphi={phi:g}$" if mode == "RF" else None
            ax.errorbar(vs, ss, yerr=se, ls=ls, marker=mk, color=col, mfc=fc, ms=5.0, lw=1.4, capsize=2, label=lbl)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("Matched drive speed $v_0$ ($\\dot\\gamma$ for SH, $\\hat f_0/\\hat\\zeta_{\\rm eff}$ for RF)")
    ax.set_ylabel(f"Conjugate interaction stress $\\hat\\sigma_{{\\rm MR}}$ ({K_ens}-seed mean)")
    ax.set_title("Flow curves: RF (solid/filled) vs SH (dashed/open)")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=8, ncol=2, loc="lower right")

    ax = axes[1]
    for col, phi in zip(cmap, phis_plot):
        pts = []
        for v0 in sorted({k[2] for k in best if k[1] == phi}):
            r, s = best.get(("RF", phi, v0)), best.get(("SH", phi, v0))
            if r and s:
                rat = r["sig_MR"] / s["sig_MR"]
                rel = np.hypot(r["sig_MR_sd"] / (np.sqrt(r["n"]) * r["sig_MR"]),
                               s["sig_MR_sd"] / (np.sqrt(s["n"]) * s["sig_MR"]))
                pts.append((v0, rat, rat * rel))
        if pts:
            vs, rs, re_ = zip(*pts)
            ax.errorbar(vs, rs, yerr=re_, fmt="-o", color=col, ms=4.5, lw=1.3, capsize=2, label=f"$\\hat\\varphi={phi:g}$")
    ax.set_xscale("log")
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.set_xlabel("Matched drive speed $v_0$")
    ax.set_ylabel(f"Stress ratio $\\hat\\sigma_{{\\rm RF}} / \\hat\\sigma_{{\\rm SH}}$ ({K_ens}-seed mean)")
    ax.set_title("Drive-scale-matched stress ratio vs $v_0$")
    ax.set_ylim(0.80, 1.32)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=8, ncol=2)
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "fig1_flow_curves.png"), dpi=160)
    plt.close()

    # Fig 2: Pressure ratio p_SH / p_RF, coordination c(v0), and D_na/v0 (4-seed means)
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    for col, phi in zip(cmap, phis_plot):
        vs = sorted({k[2] for k in best if k[1] == phi})
        pts_pr, pts_c, pts_d = [], [], []
        for v0 in vs:
            r, s = best.get(("RF", phi, v0)), best.get(("SH", phi, v0))
            if r and s:
                pts_pr.append((v0, s["p"] / r["p"]))
            if r:
                pts_c.append((v0, r["c"]))
                pts_d.append((v0, r["D_na_v"]))
        if pts_pr:
            x, y = zip(*pts_pr)
            axes[0].semilogx(x, y, "-o", color=col, ms=4.5, label=f"${phi:g}$")
        if pts_c:
            x, y = zip(*pts_c)
            axes[1].semilogx(x, y, "-o", color=col, ms=4.5, label=f"${phi:g}$")
        if pts_d:
            x, y = zip(*pts_d)
            axes[2].loglog(x, y, "-o", color=col, ms=4.5, label=f"${phi:g}$")
    axes[0].axhline(np.sqrt(2.0 / np.pi), color="r", ls="--", lw=1.0, label="$\\sqrt{2/\\pi}$")
    axes[0].axhline(1.0, color="k", ls=":", lw=1.0)
    axes[0].set_xlabel("$v_0$"); axes[0].set_ylabel("$\\hat p_{\\rm SH} / \\hat p_{\\rm RF}$")
    axes[0].set_title("Pressure ratio: dilute $\\sqrt{2/\\pi}$ vs dense $\\to 1$")
    axes[0].legend(fontsize=7.5, ncol=2); axes[0].grid(True, alpha=0.25)

    axes[1].axhline(1.0, color="r", ls="--", lw=1.0, label="isostatic $c=1$")
    axes[1].set_xlabel("$v_0$"); axes[1].set_ylabel("$c = z/(2d)$ (RF)")
    axes[1].set_title("Coordination vs $v_0$")
    axes[1].legend(fontsize=7.5, ncol=2); axes[1].grid(True, alpha=0.25)

    axes[2].set_xlabel("$v_0$"); axes[2].set_ylabel("$\\tilde D = D_{\\rm na}/v_0$ (RF)")
    axes[2].set_title("Non-affine diffusivity per unit strain")
    axes[2].grid(True, which="both", alpha=0.25)
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "fig2_pressure_coord_diff.png"), dpi=160)
    plt.close()

    # Fig 3: Kernel scaling collapse & ballistic-to-diffusive crossover at phi=10
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    for v0, col in [(0.1, "C0"), (0.03, "C1"), (0.01, "C2"), (0.003, "C3"), (0.001, "C4")]:
        fn = os.path.join(datadir, f"rf_p10.0_v{v0}.dat")
        if os.path.exists(fn):
            d = np.loadtxt(fn)
            t, mc, ch, dna = d[:, 0], d[:, 1], d[:, 3], d[:, 6]
            m = t > 0
            axes[0].loglog(t[m], ch[m], "-", color=col, lw=1.5, label=f"$v_0={v0}$")
            axes[1].semilogx(t[m] * (v0 ** (2.0 / 3.0)), mc[m] / mc[0], "-", color=col, lw=1.5, label=f"$v_0={v0}$")
            axes[2].loglog(t[m], dna[m], "-", color=col, lw=1.5, label=f"$v_0={v0}$")
    tx = np.geomspace(0.5, 40.0, 20)
    axes[0].loglog(tx, 1.8 * tx ** (-0.30), "k--", lw=1.0, label="$\\tau^{-0.30}$")
    axes[2].loglog(tx, 2e-4 * tx ** 2.0, "k--", lw=1.0, label="$\\tau^2$")
    tx2 = np.geomspace(80.0, 1500.0, 20)
    axes[2].loglog(tx2, 4e-3 * tx2, "k:", lw=1.0, label="$\\tau^1$")
    axes[0].set_xlabel("$\\tau$"); axes[0].set_ylabel("$\\hat\\chi(\\tau)$")
    axes[0].set_title("RF $\\hat\\varphi=10$: $\\hat\\chi(\\tau)$ power-law window")
    axes[0].set_xlim(0.04, 3000); axes[0].set_ylim(1e-2, 4); axes[0].legend(fontsize=7.5); axes[0].grid(True, which="both", alpha=0.25)

    axes[1].set_xlabel("$\\tau\\, v_0^{2/3}$"); axes[1].set_ylabel("$\\mathcal{M}_C(\\tau)/\\mathcal{M}_C(0)$")
    axes[1].set_title("RF $\\hat\\varphi=10$: $\\tau_* \\sim v_0^{-2/3}$ collapse")
    axes[1].set_xlim(1e-2, 20); axes[1].legend(fontsize=7.5); axes[1].grid(True, which="both", alpha=0.25)

    axes[2].set_xlabel("$\\tau$"); axes[2].set_ylabel("$\\Delta_{\\rm na}(\\tau)$")
    axes[2].set_title("RF $\\hat\\varphi=10$: ballistic $\\tau^2 \\to$ diffusive $\\tau^1$")
    axes[2].set_xlim(0.1, 3000); axes[2].set_ylim(1e-5, 20); axes[2].legend(fontsize=7.5); axes[2].grid(True, which="both", alpha=0.25)
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "fig3_kernel_scaling_phi10.png"), dpi=160)
    plt.close()

    # Fig 4: Multi-estimator, non-convergence, and multi-seed exponent difference analysis
    if len(ds_names) >= 2:
        K = len(ds_names)
        x_idx = np.arange(len(phis_plot))
        d_orig_mr, d_orig_dr, d_cont_mr, d_cont_dr = [], [], [], []
        d_4_mr, d_4_dr, d_mid, sig_tot_arr, sd1_arr = [], [], [], [], []
        for phi in phis_plot:
            vs = sorted({k[2] for k in orig if k[0] == "RF" and k[1] == phi and k[2] <= 0.101} &
                        {k[2] for k in orig if k[0] == "SH" and k[1] == phi and k[2] <= 0.101})
            d_orig_mr.append(fit_ols(vs, [orig[("RF", phi, v)]["sig_MR"] for v in vs])[0] -
                             fit_ols(vs, [orig[("SH", phi, v)]["sig_MR"] for v in vs])[0])
            d_orig_dr.append(fit_ols(vs, [orig[("RF", phi, v)]["sig_dir"] for v in vs])[0] -
                             fit_ols(vs, [orig[("SH", phi, v)]["sig_dir"] for v in vs])[0])
            d_cont_mr.append(fit_ols(vs, [cont[("RF", phi, v)]["sig_MR"] for v in vs])[0] -
                             fit_ols(vs, [cont[("SH", phi, v)]["sig_MR"] for v in vs])[0])
            d_cont_dr.append(fit_ols(vs, [cont[("RF", phi, v)]["sig_dir"] for v in vs])[0] -
                             fit_ols(vs, [cont[("SH", phi, v)]["sig_dir"] for v in vs])[0])

            avg_mr_r = [best[("RF", phi, v)]["sig_MR"] for v in vs]
            avg_mr_s = [best[("SH", phi, v)]["sig_MR"] for v in vs]
            avg_dr_r = [best[("RF", phi, v)]["sig_dir"] for v in vs]
            avg_dr_s = [best[("SH", phi, v)]["sig_dir"] for v in vs]
            qmr_r, fmr_r = fit_ols(vs, avg_mr_r)
            qmr_s, fmr_s = fit_ols(vs, avg_mr_s)
            qdr_r, fdr_r = fit_ols(vs, avg_dr_r)
            qdr_s, fdr_s = fit_ols(vs, avg_dr_s)
            dmr = qmr_r - qmr_s
            ddr = qdr_r - qdr_s
            d_4_mr.append(dmr); d_4_dr.append(ddr)
            d_mid.append(0.5 * (dmr + ddr))

            lv = np.log(vs)
            w_ols = (lv - lv.mean()) / np.sum((lv - lv.mean()) ** 2)
            def sd1(m_name, key):
                qs = [fit_ols(vs, [all_ds[dn][(m_name, phi, v)][key] for v in vs])[0] for dn in ds_names]
                mat = np.array([[np.log(all_ds[dn][(m_name, phi, v)][key]) for dn in ds_names] for v in vs])
                return max(float(np.std(qs, ddof=1)), float(np.sqrt(np.sum((w_ols ** 2) * np.var(mat, axis=1, ddof=1)))))
            sd1_m = np.hypot(sd1("RF", "sig_MR"), sd1("SH", "sig_MR"))
            sd1_d = np.hypot(sd1("RF", "sig_dir"), sd1("SH", "sig_dir"))
            se_mc = np.hypot(np.sqrt(np.sum((w_ols * np.array([best[("RF", phi, v)]["sig_dir_se"] / best[("RF", phi, v)]["sig_dir"] for v in vs])) ** 2)),
                             np.sqrt(np.sum((w_ols * np.array([best[("SH", phi, v)]["sig_dir_se"] / best[("SH", phi, v)]["sig_dir"] for v in vs])) ** 2)))
            st = np.sqrt(max(np.hypot(fmr_r, fmr_s), np.hypot(fdr_r, fdr_s)) ** 2 +
                         max(sd1_m / np.sqrt(K), sd1_d / np.sqrt(K), se_mc) ** 2 +
                         (dmr - ddr) ** 2)
            sig_tot_arr.append(st)
            sd1_arr.append(max(sd1_m, sd1_d))

        # Read exact sig_tot from uncertainty_summary.txt if present so bars match Table 4 exactly
        st_map = {}
        us_path = os.path.join(datadir, "uncertainty_summary.txt")
        if os.path.exists(us_path):
            with open(us_path) as fp:
                for line in fp:
                    m = re.match(r"\s*([0-9.]+)\s*\|\s*[0-9.]+\.\.[0-9.]+\s*\(\d+\)\s*\|.*\|\s*[+-][0-9.]+\s*±\s*([0-9.]+)\s*\|", line)
                    if m:
                        st_map[float(m.group(1))] = float(m.group(2))
        for i_p, phi in enumerate(phis_plot):
            if phi in st_map:
                sig_tot_arr[i_p] = st_map[phi]

        fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.4))
        ax = axes[0]
        ax.axhline(0.0, color="k", ls=":", lw=1.0)
        ax.plot(x_idx - 0.12, d_orig_mr, "o", color="C0", mfc="none", ms=6, label="Orig $\\hat\\sigma_{\\rm MR}$ (48/82 conv=0)")
        ax.plot(x_idx + 0.12, d_orig_dr, "s", color="C3", mfc="none", ms=6, label="Orig $\\hat\\sigma_{\\rm dir}$ (48/82 conv=0)")
        ax.plot(x_idx - 0.06, d_cont_mr, "^", color="C0", ms=5.5, alpha=0.8, label="Continued $\\hat\\sigma_{\\rm MR}$ (77/82 conv=1)")
        ax.plot(x_idx + 0.06, d_cont_dr, "v", color="C3", ms=5.5, alpha=0.8, label="Continued $\\hat\\sigma_{\\rm dir}$ (77/82 conv=1)")
        ax.set_xticks(x_idx); ax.set_xticklabels([f"{p:g}" for p in phis_plot])
        ax.set_xlabel("Scaled density $\\hat\\varphi$")
        ax.set_ylabel("$\\Delta q_\\sigma = q_\\sigma^{\\rm RF} - q_\\sigma^{\\rm SH}$")
        ax.set_title("Single-seed estimator & non-convergence sensitivity")
        ax.set_ylim(-0.095, 0.125); ax.grid(True, alpha=0.25); ax.legend(fontsize=7.5, loc="upper left")

        ax = axes[1]
        ax.axhline(0.0, color="k", ls=":", lw=1.0)
        ax.errorbar(x_idx, d_mid, yerr=sig_tot_arr, fmt="none", ecolor="0.35", elinewidth=1.8, capsize=4, label=f"{K}-seed combined $\\pm\\sigma_{{\\rm tot}}$")
        ax.fill_between(x_idx, -np.array(sd1_arr), np.array(sd1_arr), color="C1", alpha=0.14, label="Single-seed $\\pm\\mathrm{SD}_1$ band")
        ax.plot(x_idx - 0.08, d_4_mr, "o", color="C0", ms=6, label=f"{K}-seed avg $\\hat\\sigma_{{\\rm MR}}$")
        ax.plot(x_idx + 0.08, d_4_dr, "s", color="C3", ms=5.5, label=f"{K}-seed avg $\\hat\\sigma_{{\\rm dir}}$")
        ax.set_xticks(x_idx); ax.set_xticklabels([f"{p:g}" for p in phis_plot])
        ax.set_xlabel("Scaled density $\\hat\\varphi$")
        ax.set_ylabel("$\\Delta q_\\sigma = q_\\sigma^{\\rm RF} - q_\\sigma^{\\rm SH}$")
        ax.set_title(f"{K}-realization ensemble ($M_{{\\rm eff}} = {8*K}\\mathrm{{k}}$–${10*K}\\mathrm{{k}}$) & error bars")
        ax.set_ylim(-0.095, 0.125); ax.grid(True, alpha=0.25); ax.legend(fontsize=7.5, loc="upper left")
        plt.tight_layout()
        plt.savefig(os.path.join(outdir, "fig4_exponents_uncertainty.png"), dpi=160)
        plt.close()
        print(f"Wrote 4 figures to {outdir}/")
    else:
        print(f"Wrote 3 figures to {outdir}/")


if __name__ == "__main__":
    main()
