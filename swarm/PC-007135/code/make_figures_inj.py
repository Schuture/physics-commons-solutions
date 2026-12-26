"""Generate publication-quality figures and master CSV summary for PC-007135."""
import json, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

plt.rcParams.update({
    "font.size": 9.5, "axes.titlesize": 10.5, "axes.labelsize": 9.5,
    "legend.fontsize": 8.0, "figure.dpi": 150, "savefig.bbox": "tight",
})

RUNS_DIR = ".tmp/pc007135/runs"
OUT_DIR = "submission/PC-007135"
os.makedirs(os.path.join(OUT_DIR, "data"), exist_ok=True)

def ratio_sem(num, den):
    n = len(num)
    if n < 2: return 0.0
    m = np.mean(num) / max(1e-30, np.mean(den))
    r = (num - m * den) / max(1e-30, np.mean(den))
    return float(np.std(r, ddof=1) / np.sqrt(n))

def load_thresh_stats(tag, thr=10.0, t_min=0.0, z_min=0.75, use_is_up=True):
    ht = pd.read_csv(f"{RUNS_DIR}/{tag}/tracers_thresh.csv")
    m = (ht.thr_Te == thr) & (ht.eps0_Te <= 2.0) & (ht.t_ci >= t_min)
    if "z0_di" in ht.columns:
        m = m & (ht.z0_di.abs() >= z_min)
    elif use_is_up:
        m = m & (ht.is_up == 1)
    s = ht[m].copy()
    if len(s) < 5:
        return None
    Wt = (s.Wid_Te + s.Wni_Te).values
    mW = float(np.mean(Wt))
    fni_p = s.Wni_Te.values / np.maximum(1e-12, Wt)
    fnie_p = s.Wnie_Te.values / np.maximum(1e-12, Wt)
    return {
        "n": int(len(s)),
        "t_med": float(s.t_ci.median()),
        "f_ni": float(np.mean(s.Wni_Te) / mW), "f_ni_se": ratio_sem(s.Wni_Te.values, Wt),
        "f_id": float(np.mean(s.Wid_Te) / mW), "f_id_se": ratio_sem(s.Wid_Te.values, Wt),
        "f_nie": float(np.mean(s.Wnie_Te) / mW), "f_nie_se": ratio_sem(s.Wnie_Te.values, Wt),
        "f_hall": float(np.mean(s.Whall_Te) / mW), "f_hall_se": ratio_sem(s.Whall_Te.values, Wt),
        "f_par": float(np.mean(s.Wpar_Te) / mW), "f_par_se": ratio_sem(s.Wpar_Te.values, Wt),
        "f_perp": float(np.mean(s.Wperp_Te) / mW), "f_perp_se": ratio_sem(s.Wperp_Te.values, Wt),
        "f_niperp": float(np.mean(s.Wniperp_Te) / mW),
        "f_nieperp": float((np.mean(s.Wnie_Te) - np.mean(s.Wpar_Te)) / mW),
        "med_f_ni": float(np.median(fni_p)),
        "p_ni_ge_09": float(np.mean(fni_p >= 0.9)),
        "p_ni_ge_05": float(np.mean(fni_p >= 0.5)),
        "p_nie_ge_09": float(np.mean(fnie_p >= 0.9)),
    }

def main():
    # Collect master summary across all completed runs
    all_tags = ["ff_bg00", "ff_bg02", "ff_bg05", "ff_bg10", "ff_bg20",
                "conv_bg02_ms0", "conv_bg02_beta08", "conv_bg02_Lx38", "gate_bg02"]
    all_tags = [t for t in all_tags if os.path.exists(f"{RUNS_DIR}/{t}/params.json")]
    master_rows = []
    for tag in all_tags:
        p = json.load(open(f"{RUNS_DIR}/{tag}/params.json"))
        ts = pd.read_csv(f"{RUNS_DIR}/{tag}/timeseries.csv")
        sp = pd.read_csv(f"{RUNS_DIR}/{tag}/spectra.csv")
        eb = np.array([float(c) for c in sp.columns[1:]])
        ff = sp.iloc[-1, 1:].values.astype(float)
        er = np.gradient(ts.psi_rec.values, ts.t_ci.values)
        # Match Zhang 0.2 mi vA^2 threshold = 0.4 / beta_e (10 Te for beta_e=0.04, 5 Te for beta_e=0.08)
        thr_z = round(0.4 / p["beta_e"], 1)
        thr_use = 5.0 if abs(thr_z - 5.0) < 0.5 else 10.0
        st_all = load_thresh_stats(tag, thr=thr_use, t_min=0.0, z_min=0.75)
        st_mat = load_thresh_stats(tag, thr=thr_use, t_min=25.0, z_min=0.75)
        row = {
            "run": tag, "bg": p["bg_ratio"], "beta_e": p["beta_e"], "Lx_di": p["Lx_di"],
            "delta_di": p["delta_di"], "dx": p["dx"], "ppc": p["ppc"], "mom_smooth": p["mom_smooth"],
            "thr_zhang_Te": thr_use, "ER_pk": float(er.max()), "psi_f": float(ts.psi_rec.iloc[-1]),
            "max_dE_E0": float(ts.rel_dE.abs().max()),
            "max_dE_Ke0": float((ts.E_tot - ts.E_tot.iloc[0]).abs().max() / ts.K_e.iloc[0]),
            "max_divE": float(ts.divE_err.max()), "max_divB": float(ts.divB_err.max()),
            "closure_Te": p["max_closure_err_Te"], "parperp_Te": p["max_parperp_err_Te"],
            "fN_thr": float(ff[eb >= thr_use].sum() / ff.sum()),
            "fE_thr": float((ff * eb)[eb >= thr_use].sum() / (ff * eb).sum()),
        }
        if st_all:
            for k, v in st_all.items(): row[f"all_{k}"] = v
        if st_mat:
            for k, v in st_mat.items(): row[f"mat_{k}"] = v
        master_rows.append(row)
    mdf = pd.DataFrame(master_rows)
    mdf.to_csv(f"{OUT_DIR}/data/master_summary.csv", index=False)
    print("Saved master_summary.csv with", len(mdf), "runs")

    # Copy compact spectra & timeseries for core bg sweep
    for tag in all_tags:
        pd.read_csv(f"{RUNS_DIR}/{tag}/timeseries.csv").to_csv(f"{OUT_DIR}/data/{tag}_ts.csv", index=False)
        pd.read_csv(f"{RUNS_DIR}/{tag}/spectra.csv").to_csv(f"{OUT_DIR}/data/{tag}_spectra.csv", index=False)

    # ---- Figure 1: Work fractions vs guide field b_g ----
    sweep_tags = [("ff_bg00", 0.0), ("ff_bg02", 0.2), ("ff_bg05", 0.5), ("ff_bg10", 1.0), ("ff_bg20", 2.0)]
    sweep_tags = [(t, b) for t, b in sweep_tags if os.path.exists(f"{RUNS_DIR}/{t}/params.json")]
    bgs = np.array([b for _, b in sweep_tags])
    s_mat = [load_thresh_stats(t, 10.0, t_min=25.0) for t, _ in sweep_tags]
    s_all = [load_thresh_stats(t, 10.0, t_min=0.0) for t, _ in sweep_tags]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))
    bg_sm = np.linspace(0, 2.5, 200)
    # Fit A/(1+bg^2) on mature f_id
    fid_m = np.array([s["f_id"] for s in s_mat])
    A_m = float(np.sum(fid_m / (1 + bgs**2)) / np.sum(1 / (1 + bgs**2)**2))
    ax1.errorbar(bgs, [s["f_ni"] for s in s_mat], yerr=[s["f_ni_se"] for s in s_mat], fmt="o-", lw=2, color="#d62728", label=r"$W_{\rm ni}/W_{\rm tot}$ ($\mathbf{E}+\mathbf{u}\times\mathbf{B}$)")
    ax1.errorbar(bgs, fid_m, yerr=[s["f_id_se"] for s in s_mat], fmt="s-", lw=2, color="#1f77b4", label=r"$W_{\rm id}/W_{\rm tot}$ ($-\mathbf{u}\times\mathbf{B}$)")
    ax1.plot(bg_sm, A_m / (1 + bg_sm**2), "--", color="#1f77b4", alpha=0.65, lw=1.6, label=rf"Dahlin+16: ${A_m:.3f}/(1+b_g^2)$")
    ax1.plot(bg_sm, 1 - A_m / (1 + bg_sm**2), "--", color="#d62728", alpha=0.55, lw=1.4)
    ax1.errorbar(bgs, [s["f_nie"] for s in s_mat], yerr=[s["f_nie_se"] for s in s_mat], fmt="^-", lw=1.6, color="#2ca02c", label=r"$W_{\rm ni,e}/W_{\rm tot}$ ($\mathbf{E}+\mathbf{u}_e\times\mathbf{B}$)")
    ax1.errorbar(bgs, [s["f_hall"] for s in s_mat], yerr=[s["f_hall_se"] for s in s_mat], fmt="v-", lw=1.6, color="#9467bd", label=r"$W_{\rm Hall}/W_{\rm tot}$ ($(\mathbf{u}-\mathbf{u}_e)\times\mathbf{B}$)")
    ax1.axhline(0, color="k", lw=0.7, ls=":")
    ax1.axhline(1, color="k", lw=0.7, ls=":")
    ax1.set_xlabel(r"Guide field $b_g = B_g / B_0$")
    ax1.set_ylabel(r"Mean work fraction up to $\varepsilon_{\rm inj}=10\,T_{e0}$")
    ax1.set_title(r"Ohm's-law decomposition (mature $t\Omega_{ci}\geq 25$, $|z_0|\geq 0.75\,d_i$)")
    ax1.set_xlim(-0.08, 2.25); ax1.set_ylim(-1.18, 1.85)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, frameon=True, framealpha=0.95, fontsize=7.3)
    ax1.grid(alpha=0.25)

    fpar_m = np.array([s["f_par"] for s in s_mat])
    fperp_m = np.array([s["f_perp"] for s in s_mat])
    p90_m = np.array([s["p_ni_ge_09"] for s in s_mat])
    fE10 = np.array([mdf.loc[mdf.run == t, "fE_thr"].values[0] for t, _ in sweep_tags])
    ax2.plot(bgs, fpar_m, "o-", lw=2, color="#ff7f0e", label=r"$W_\parallel / W_{\rm tot}$")
    ax2.plot(bgs, fperp_m, "s-", lw=2, color="#17becf", label=r"$W_\perp / W_{\rm tot}$")
    ax2.plot(bgs, p90_m, "D--", lw=1.8, color="#d62728", label=r"$P(W_{\rm ni}/W_{\rm tot} \geq 0.9)$")
    ax2.plot(bgs, fE10, "^:", lw=1.8, color="#444444", label=r"Electron energy frac. $\varepsilon \geq 10\,T_{e0}$")
    ax2.plot(bgs, [s["f_nieperp"] for s in s_mat], "P-.", lw=1.5, color="#2ca02c", label=r"$W_{\rm ni,e,\perp}/W_{\rm tot}$ (press.+inertia)")
    ax2.axhline(0.5, color="gray", lw=0.7, ls=":")
    ax2.set_xlabel(r"Guide field $b_g = B_g / B_0$")
    ax2.set_ylabel("Fraction")
    ax2.set_title(r"$E_\parallel$/$E_\perp$ partition, solo-$E_{\rm ni}$ probability & tail efficiency")
    ax2.set_xlim(-0.08, 2.25); ax2.set_ylim(-0.02, 1.02)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, frameon=True, framealpha=0.95, fontsize=7.3)
    ax2.grid(alpha=0.25)
    fig.subplots_adjust(bottom=0.26, wspace=0.24)
    fig.suptitle(r"PC-007135: Non-ideal vs. ideal electron injection across guide field ($\beta_e=0.04, m_i/m_e=25, L_x=25.6\,d_i$)", y=0.99, fontweight="bold")
    fig.savefig(f"{OUT_DIR}/fig1_work_vs_bg.png")
    plt.close(fig)

    # ---- Figure 2: Spectra & threshold scan ----
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))
    cols_bg = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd"]
    for (t, b), col in zip(sweep_tags, cols_bg):
        sp = pd.read_csv(f"{RUNS_DIR}/{t}/spectra.csv")
        eb = np.array([float(c) for c in sp.columns[1:]])
        if b == 0.0:
            f0 = sp.iloc[0, 1:].values.astype(float) / eb
            ax1.loglog(eb, f0 / f0.max(), "k--", lw=1.4, label="Initial Maxwellian ($t=0$)")
        ff = sp.iloc[-1, 1:].values.astype(float) / eb
        m = ff > 0
        ax1.loglog(eb[m], ff[m] / f0.max(), "-", lw=1.8, color=col, label=rf"$b_g={b:.1f}$ ($t\Omega_{{ci}}=35$)")
    eb_ref = np.linspace(12, 42, 30)
    ax1.loglog(eb_ref, 0.35 * (eb_ref / 12.0)**(-3.0), "k:", lw=1.4, label=r"$\propto \varepsilon^{-3}$ guide")
    ax1.axvline(10.0, color="gray", ls="--", lw=1.0, alpha=0.8)
    ax1.text(10.6, 2e-5, r"$0.2\,m_i v_A^2 = 10\,T_{e0}$", fontsize=7.5, color="#444444")
    ax1.set_xlim(0.5, 180); ax1.set_ylim(1e-6, 2.0)
    ax1.set_xlabel(r"Electron kinetic energy $\varepsilon / T_{e0}$")
    ax1.set_ylabel(r"Normalized $dN/d\varepsilon$")
    ax1.set_title("Final electron energy spectra")
    ax1.legend(loc="lower left", fontsize=7.5, frameon=True)
    ax1.grid(alpha=0.25, which="both")

    thrs = [3, 4, 5, 6, 8, 10, 12, 16, 20, 25]
    for tag, lab, ls in [("ff_bg02", r"$b_g=0.2$", "-"), ("ff_bg10", r"$b_g=1.0$", "--")]:
        sts = [(th, load_thresh_stats(tag, float(th), t_min=25.0)) for th in thrs]
        sts = [(th, s) for th, s in sts if s is not None]
        xs = [th for th, _ in sts]
        ax2.plot(xs, [s["f_ni"] for _, s in sts], ls+"o", color="#d62728", lw=1.8, ms=4.5, label=rf"$W_{{\rm ni}}/W_{{\rm tot}}$ ({lab})")
        ax2.plot(xs, [s["f_id"] for _, s in sts], ls+"s", color="#1f77b4", lw=1.8, ms=4.5, label=rf"$W_{{\rm id}}/W_{{\rm tot}}$ ({lab})")
        ax2.plot(xs, [s["f_par"] for _, s in sts], ls+"^", color="#ff7f0e", lw=1.4, ms=4.0, alpha=0.85, label=rf"$W_\parallel/W_{{\rm tot}}$ ({lab})")
    ax2.axvline(10.0, color="gray", ls=":", lw=1.0)
    ax2.set_xlabel(r"Injection threshold $\varepsilon_{\rm inj} / T_{e0}$")
    ax2.set_ylabel(r"Mean work fraction (mature $t\Omega_{ci}\geq 25$)")
    ax2.set_title(r"Threshold sensitivity: $b_g=0.2$ (solid) vs $b_g=1.0$ (dashed)")
    ax2.set_ylim(-0.02, 1.02)
    ax2.legend(loc="best", fontsize=7.0, ncol=2, frameon=True)
    ax2.grid(alpha=0.25)
    fig.savefig(f"{OUT_DIR}/fig2_spectra_and_thresh.png")
    plt.close(fig)

    # ---- Figure 3: Time evolution, histograms, and 2D exhaust structure (ff_bg02) ----
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14.5, 4.1))
    ht02 = pd.read_csv(f"{RUNS_DIR}/ff_bg02/tracers_thresh.csv")
    s02 = ht02[(ht02.thr_Te == 10) & (ht02.is_up == 1) & (ht02.eps0_Te <= 2.0)].copy()
    s02["Wt"] = s02.Wid_Te + s02.Wni_Te
    tbins = [(0,15),(15,20),(20,25),(25,30),(30,36)]
    tmid, fnis, fids, fnies, fhalls, fpars, fperps = ([] for _ in range(7))
    for a, b in tbins:
        sub = s02[(s02.t_ci >= a) & (s02.t_ci < b)]
        if len(sub) >= 10:
            wt = sub.Wt.mean()
            tmid.append(0.5*(a+b) if a>0 else 10.0)
            fnis.append(sub.Wni_Te.mean()/wt); fids.append(sub.Wid_Te.mean()/wt)
            fnies.append(sub.Wnie_Te.mean()/wt); fhalls.append(sub.Whall_Te.mean()/wt)
            fpars.append(sub.Wpar_Te.mean()/wt); fperps.append(sub.Wperp_Te.mean()/wt)
    ax1.plot(tmid, fnis, "o-", color="#d62728", lw=2, label=r"$W_{\rm ni}$")
    ax1.plot(tmid, fids, "s-", color="#1f77b4", lw=2, label=r"$W_{\rm id}$")
    ax1.plot(tmid, fnies, "^-", color="#2ca02c", lw=1.6, label=r"$W_{\rm ni,e}$")
    ax1.plot(tmid, fhalls, "v-", color="#9467bd", lw=1.6, label=r"$W_{\rm Hall}$")
    ax1.plot(tmid, fpars, "d--", color="#ff7f0e", lw=1.4, label=r"$W_\parallel$")
    ax1.plot(tmid, fperps, "P--", color="#17becf", lw=1.4, label=r"$W_\perp$")
    ax1.axhline(0, color="k", lw=0.6, ls=":")
    ax1.set_xlabel(r"Crossing time $t\Omega_{ci}$")
    ax1.set_ylabel("Mean work fraction")
    ax1.set_title(r"$b_g=0.2$: onset$\to$mature reversal ($\varepsilon_{\rm inj}=10\,T_{e0}$)")
    ax1.legend(loc="lower left", fontsize=7.0, ncol=2, frameon=True)
    ax1.grid(alpha=0.25)

    bins = np.linspace(-0.5, 1.4, 28)
    for (t, b), col in zip(sweep_tags, cols_bg):
        ht = pd.read_csv(f"{RUNS_DIR}/{t}/tracers_thresh.csv")
        sub = ht[(ht.thr_Te == 10) & (ht.is_up == 1) & (ht.eps0_Te <= 2.0) & (ht.t_ci >= 25.0)]
        fni_p = sub.Wni_Te.values / np.maximum(1e-12, (sub.Wid_Te + sub.Wni_Te).values)
        hist, ed = np.histogram(fni_p, bins=bins, density=True)
        ax2.plot(0.5*(ed[:-1]+ed[1:]), hist, lw=1.8, color=col, label=rf"$b_g={b:.1f}$")
    ax2.axvline(0.9, color="k", ls=":", lw=1.0)
    ax2.axvline(0.0, color="gray", ls="--", lw=0.8)
    ax2.set_xlabel(r"Per-electron $W_{\rm ni} / W_{\rm tot}$")
    ax2.set_ylabel("Probability density")
    ax2.set_title(r"Distribution at $\varepsilon_{\rm inj}=10\,T_{e0}$ ($t\Omega_{ci}\geq 25$)")
    ax2.legend(loc="upper left", fontsize=7.5, frameon=True)
    ax2.grid(alpha=0.25)

    fd = pd.read_csv(f"{RUNS_DIR}/ff_bg02/fields_end.csv")
    xs = np.sort(fd.x_di.unique()); zs = np.sort(fd.z_di.unique())
    piv_id = fd.pivot(index="z_di", columns="x_di", values="Eid_y").values
    piv_bx = fd.pivot(index="z_di", columns="x_di", values="Bx").values
    dx_f = xs[1] - xs[0]
    psi = np.cumsum(piv_bx, axis=0) * (zs[1] - zs[0])
    im = ax3.pcolormesh(xs, zs, piv_id, cmap="RdBu_r", vmin=-0.35, vmax=0.35, shading="auto")
    ax3.contour(xs, zs, psi, levels=12, colors="k", linewidths=0.5, alpha=0.65)
    plt.colorbar(im, ax=ax3, label=r"$E_{{\rm id},y} / (B_0 v_{A0})$", fraction=0.046, pad=0.03)
    ax3.set_xlabel(r"$x / d_i$"); ax3.set_ylabel(r"$z / d_i$")
    ax3.set_title(r"$b_g=0.2$: $E_{{\rm id},y}=(-\mathbf{u}\times\mathbf{B})_y$ at $t\Omega_{ci}=35$")
    fig.savefig(f"{OUT_DIR}/fig3_time_and_hist.png")
    plt.close(fig)

    # ---- Figure 4: Convergence & timeseries checks ----
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.2))
    conv_list = [t for t in ["ff_bg02", "conv_bg02_ms0", "conv_bg02_beta08", "conv_bg02_Lx38", "gate_bg02"] if os.path.exists(f"{RUNS_DIR}/{t}/params.json")]
    labels = {
        "ff_bg02": "base\nms=2, β=0.04\nL=25.6",
        "conv_bg02_ms0": "ms=0\nno vel.\nsmooth",
        "conv_bg02_beta08": "β=0.08\nthr=5 Te\ndx/λD=2.5",
        "conv_bg02_Lx38": "1.5× box\nL=38.4\nppc=16",
        "gate_bg02": "δ=1 d_i\nearly\nψ=0.45",
    }
    x = np.arange(len(conv_list)); w = 0.24
    vals_ni, vals_id, vals_par = [], [], []
    for t in conv_list:
        row = mdf[mdf.run == t].iloc[0]
        pref = "mat_" if pd.notna(row.get("mat_f_ni", np.nan)) and row.get("mat_n", 0) >= 20 else "all_"
        vals_ni.append(row[pref+"f_ni"]); vals_id.append(row[pref+"f_id"]); vals_par.append(row[pref+"f_par"])
    ax1.bar(x - w, vals_ni, width=w, color="#d62728", label=r"$W_{\rm ni}/W_{\rm tot}$")
    ax1.bar(x,     vals_id, width=w, color="#1f77b4", label=r"$W_{\rm id}/W_{\rm tot}$")
    ax1.bar(x + w, vals_par, width=w, color="#ff7f0e", label=r"$W_\parallel/W_{\rm tot}$")
    ax1.set_xticks(x); ax1.set_xticklabels([labels[t] for t in conv_list], fontsize=7.8)
    ax1.set_ylabel(r"Work fraction at $0.2\,m_i v_A^2$")
    ax1.set_title(r"Convergence & sensitivity checks ($b_g=0.2$)")
    ax1.set_ylim(0, 1.12); ax1.legend(loc="upper left", fontsize=7.5)
    ax1.grid(axis="y", alpha=0.25)

    for (t, b), col in zip(sweep_tags, cols_bg):
        ts = pd.read_csv(f"{RUNS_DIR}/{t}/timeseries.csv")
        ax2.plot(ts.t_ci, ts.psi_rec, "-", lw=1.8, color=col, label=rf"$b_g={b:.1f}$ ($\max|\Delta E|/E_0={ts.rel_dE.abs().max()*100:.2f}\%$)")
    if os.path.exists(f"{RUNS_DIR}/conv_bg02_Lx38/timeseries.csv"):
        ts = pd.read_csv(f"{RUNS_DIR}/conv_bg02_Lx38/timeseries.csv")
        ax2.plot(ts.t_ci, ts.psi_rec, "k--", lw=1.5, label=rf"$b_g=0.2, L_x=38.4$ ($\Delta E={ts.rel_dE.abs().max()*100:.2f}\%$)")
    ax2.set_xlabel(r"$t\Omega_{ci}$"); ax2.set_ylabel(r"Reconnected flux $\psi / (B_0 d_i)$")
    ax2.set_title("Reconnected flux & total energy conservation")
    ax2.legend(loc="upper left", fontsize=7.3, frameon=True)
    ax2.grid(alpha=0.25)
    fig.savefig(f"{OUT_DIR}/fig4_convergence_and_gate.png")
    plt.close(fig)
    print("Generated fig1..fig4 in", OUT_DIR)

if __name__ == "__main__":
    main()
