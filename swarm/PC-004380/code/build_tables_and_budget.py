"""Build the parton-level sensitivity budget and the paired asymmetry audit.

Old 8-batch estimates are reconstructed first for comparison. Only the b, c
and muon asymmetry rows receive the new integration results. See ifi_analysis.
"""
import json
import math
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ew_params import MZ, GZ, ALPHA_0, REF_UNC, QUARKS
from ifi_analysis import analyze, apply_run, COMPARISONS, S4, V99

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def combine_mc_observables(rows_by_f: dict, scheme: str, sel: str):
    """Combine rates and return the old single-curve error proxies for reference."""
    # rows_by_f[f]['results'][scheme][sel] = [sig, dsig, afb, dafb, p_mean, dp, p_fb]
    sig = {f: rows_by_f[f]["results"][scheme][sel][0] for f in ("u", "d", "s", "c", "b", "mu", "tau")}
    dsig = {f: rows_by_f[f]["results"][scheme][sel][1] for f in ("u", "d", "s", "c", "b", "mu", "tau")}
    afb = {f: rows_by_f[f]["results"][scheme][sel][2] for f in ("u", "d", "s", "c", "b", "mu", "tau")}
    dafb = {f: rows_by_f[f]["results"][scheme][sel][3] for f in ("u", "d", "s", "c", "b", "mu", "tau")}
    ptau = rows_by_f["tau"]["results"][scheme][sel][4]
    dptau = rows_by_f["tau"]["results"][scheme][sel][5]
    pfb_tau = rows_by_f["tau"]["results"][scheme][sel][6]

    sh = sum(sig[q] for q in QUARKS)
    dsh2 = sum(dsig[q]**2 for q in QUARKS)
    dsh = math.sqrt(dsh2)

    def ratio_err(a, da, b_other_var):
        # a / (a + rest), first-order propagation assuming independent flavor samples
        tot = a + (sh - a)
        return math.sqrt(((tot - a) * da)**2 + (a**2) * b_other_var) / (tot**2) if tot > 0 else 0.0

    rb = sig["b"] / sh if sh > 0 else 0.0
    drb = ratio_err(sig["b"], dsig["b"], dsh2 - dsig["b"]**2)
    rc = sig["c"] / sh if sh > 0 else 0.0
    drc = ratio_err(sig["c"], dsig["c"], dsh2 - dsig["c"]**2)
    rmu = sh / sig["mu"] if sig["mu"] > 0 else 0.0
    drmu = rmu * math.sqrt(dsh2 / max(1e-30, sh**2) + (dsig["mu"] / max(1e-30, sig["mu"]))**2)

    return {
        "sigma_had_nb": (sh, dsh),
        "sigma_mu_nb": (sig["mu"], dsig["mu"]),
        "R_b": (rb, drb),
        "R_c": (rc, drc),
        "R_mu": (rmu, drmu),
        "AFB_b": (afb["b"], dafb["b"]),
        "AFB_c": (afb["c"], dafb["c"]),
        "AFB_mu": (afb["mu"], dafb["mu"]),
        "P_tau": (ptau, dptau),
        "AFB_pol_tau": (pfb_tau, dptau),
    }


def extract_ifi_lineshape_benchmark(scan_rows: list):
    """Fit on/off relative-rate slopes across sqrt(s) = 88.2 to 94.2 GeV.
    The CEEX2 pair isolates the generator IFI switch. See note_baselines."""
    by_rts = {}
    for r in scan_rows:
        rts = r["rts"]
        by_rts.setdefault(rts, {})[r["flavor"]] = r
    rts_list = sorted(by_rts.keys())
    out = {"rts": rts_list, "mu": {}, "had": {}, "b": {}, "c": {}, "u": {}, "d": {}, "s": {}}
    sel = "S1_had_loose"
    for ch in ("mu", "had", "b", "c", "u", "d", "s"):
        for sch in ("FO1", "CEEX1", "CEEX2"):
            deltas = []
            errs = []
            for rts in rts_list:
                if ch != "had":
                    s_w = by_rts[rts][ch]["results"][sch][sel][0]
                    ds_w = by_rts[rts][ch]["results"][sch][sel][1]
                    s_n = by_rts[rts][ch]["results"]["CEEX2_noIFI" if sch != "FO1" else "EEX1"][sel][0]
                else:
                    s_w = sum(by_rts[rts][q]["results"][sch][sel][0] for q in QUARKS)
                    ds_w = math.sqrt(sum(by_rts[rts][q]["results"][sch][sel][1]**2 for q in QUARKS))
                    s_n = sum(by_rts[rts][q]["results"]["CEEX2_noIFI" if sch != "FO1" else "EEX1"][sel][0] for q in QUARKS)
                d = (s_w - s_n) / max(1e-30, s_n)
                de = ds_w / max(1e-30, s_n)
                deltas.append(d)
                errs.append(de)
            # Linear fit d(rts) = a + b*(rts - MZ) [1/GeV] with weighted covariance!
            x = np.array(rts_list) - MZ
            y = np.array(deltas)
            w_inv = 1.0 / np.maximum(1e-12, np.array(errs))
            coef, cov = np.polyfit(x, y, 1, w=w_inv, cov=True)
            slope = float(coef[0])
            s_slope = float(math.sqrt(max(0.0, cov[0, 0])))
            # Approximate M_Z shift from linear tilt of Breit-Wigner:
            #   d ln BW / d E ~ -2*(E-MZ) / (GZ/2)^2 => tilt +b*dE shifts peak by +b*(GZ/2)^2 / 2!
            fac_mz = (GZ * 0.5)**2 * 0.5 * 1e3
            dmz_MeV = slope * fac_mz
            sdmz_MeV = s_slope * fac_mz
            out[ch][sch] = {
                "deltas": deltas,
                "errs": errs,
                "intercept": float(coef[1]),
                "slope_per_GeV": slope,
                "s_slope_per_GeV": s_slope,
                "dMZ_MeV_est": float(dmz_MeV),
                "sdMZ_MeV_est": float(sdmz_MeV),
            }
    # Note: CEEX1_noIFI is not stored in qed_mc.cpp, so only CEEX2 vs CEEX2_noIFI is strictly apples-to-apples!
    out["note_baselines"] = "CEEX2 is compared with CEEX2_noIFI. The other diagnostics also change the vertex order (CEEX1) or ISR exponentiation (FO1). Single-curve error proxies omit the on/off covariance. Slope errors describe fit scatter."
    return out


def make_plots(fig_dir: str, mc_main_by_f: dict, semi: dict, tau: dict, ifi_bench: dict, budget: dict):
    os.makedirs(fig_dir, exist_ok=True)
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3})

    # Separate legacy rate diagnostics. Neither curve includes all terms.
    dark, muted, grid = "#152e43", "#617586", "#dce4ea"
    fig, axes = plt.subplots(1, 2, figsize=(10.3,5.15))
    fig.subplots_adjust(left=.105,right=.97,top=.757,bottom=.302,wspace=.315)
    fig.text(.035,.934,"Rate sensitivity to the invariant-mass cut and photon dressing",
             color=dark,fontsize=14.1,weight="bold")
    fig.text(.035,.88,"Diagnostic variations from the regenerated 8-batch event sample. The full budgets also include secondary pairs.",
             color=muted,fontsize=10)
    v_vals = [0.01,0.05,0.10,0.20,0.36,0.64,0.90,0.99]
    d_labels = ["0\nbare", "0.01","0.05","0.20","0.50",r"$\pi$"]
    d_sels = ["D_0.00", "D_0.01", "D_0.05", "D_0.20", "D_0.50", "D_pi"]
    for k,label,col,mk in [("R_mu",r"$R_\mu$",dark,"o"),("R_b",r"$R_b$","#006b78","s"),
                           ("R_c",r"$R_c$","#b2431a","^")]:
        def selected(scheme,sel):
            return combine_mc_observables(mc_main_by_f,scheme,sel)[k][0]
        y = []
        for v in v_vals:
            name = f"V_{v:.2f}"
            ref = selected("CEEX2",name)
            step = ref - selected("CEEX1",name)
            ifi = ref - selected("CEEX2_noIFI",name)
            y.append(math.hypot(step,.15*ifi)/abs(ref))
        axes[0].loglog(v_vals,y,color=col,marker=mk,ms=5,lw=1.5,label=label)
        radiative = [abs(selected("CEEX2_noFSR",name)/selected("CEEX2",name) - 1) for name in d_sels]
        axes[1].semilogy(range(len(d_sels)),radiative,color=col,marker=mk,ms=5,lw=1.5)
    axes[0].set_xlabel(r"$v_{\rm cut}$   (bare, $|\cos\theta|<0.90$)",color=dark)
    axes[0].set_ylabel("Relative change",color=dark)
    axes[0].set_title("Order step combined with 15% of IFI",loc="left",color=dark,weight="bold",fontsize=10.5)
    axes[0].set_yticks([2e-5,5e-5,1e-4,2e-4,5e-4],
                      [r"$2\times10^{-5}$",r"$5\times10^{-5}$",r"$10^{-4}$",r"$2\times10^{-4}$",r"$5\times10^{-4}$"])
    axes[0].set_xticks([.01,.05,.1,.36,1.],["0.01","0.05","0.10","0.36","1"])
    axes[1].set_xticks(range(len(d_labels)),d_labels)
    axes[1].set_yticks([5e-4,.001,.005,.01,.05],
                      [r"$5\times10^{-4}$",r"$10^{-3}$",r"$5\times10^{-3}$",r"$10^{-2}$",r"$5\times10^{-2}$"])
    axes[1].set_xlabel(r"Cone [rad]   ($s'/s>0.81$, $\xi<0.15$)",color=dark)
    axes[1].set_ylabel("Relative change",color=dark)
    axes[1].set_title("Switching off FSR and IFI",loc="left",color=dark,weight="bold",fontsize=10.5)
    for ax in axes:
        ax.grid(False)
        ax.grid(axis="y",color=grid,lw=.75)
        ax.tick_params(which="both",colors=muted,length=0,pad=6)
        ax.spines[["top","right","left"]].set_visible(False)
        ax.spines["bottom"].set_color(grid)
        ax.minorticks_off()
    fig.legend(loc="lower center",bbox_to_anchor=(.5,.01),ncol=3,frameon=False,fontsize=11)
    fig.savefig(os.path.join(fig_dir,"inclusivity_reduction.png"),dpi=160)
    plt.close(fig)

    # Fig 2: Summary modeling uncertainty budget vs FCC-ee Tera-Z & LEP & 2609.18607
    fig, ax = plt.subplots(figsize=(10.5, 5.2))
    # Omit charm quantities, which have no reference in this input table.
    obs_order = ["R_b", "R_mu", "AFB_b", "AFB_mu", "P_tau", "AFB_pol_tau"]
    obs_labels = ["$R_b$", "$R_\\mu$", "$A_{\\rm FB}^b$", "$A_{\\rm FB}^\\mu$", "$\\langle P_\\tau\\rangle$", "$A_{\\rm FB}^{\\rm pol,\\tau}$"]
    x = np.arange(len(obs_order))
    # Divide by the reference combination of statistical and systematic errors.
    def get_rel_fcc(k, val):
        ru = REF_UNC[k]
        if ru["fcc_stat"] is None or ru["fcc_syst"] is None:
            return np.nan
        fcc_tot = math.hypot(ru["fcc_stat"], ru["fcc_syst"])
        return val / fcc_tot
    vals_curr = [get_rel_fcc(k, budget["summary_current_realistic"][k]["total_modeling"]) for k in obs_order]
    vals_mc_stat = [get_rel_fcc(k, budget["summary_current_realistic"][k]["mc_stat"]) for k in obs_order]
    vals_2609 = [get_rel_fcc(k, REF_UNC[k]["qed_2609_current"]) if REF_UNC[k]["qed_2609_current"] else np.nan for k in obs_order]
    vals_cons = [get_rel_fcc(k, budget["summary_improved_realistic"][k]["total_modeling"]) for k in obs_order]

    # A log-scale point plot avoids encoding ratios by bar length.
    dark, muted, grid = "#152e43", "#617586", "#dce4ea"
    fig.subplots_adjust(left=.099,right=.97,bottom=.22,top=.755)
    fig.text(.035,.93,"Model budgets and integration errors relative to reference scales",
             fontsize=14.3,color=dark,weight="bold")
    fig.text(.035,.877,"S4 for quarks and S2 for leptons. Each quantity is divided by its own indicative FCC-ee scale.",
             fontsize=10,color=muted)
    ax.grid(False)
    ax.grid(axis="y", color=grid,lw=.8)
    ax.spines[["top","right","left"]].set_visible(False)
    ax.spines["bottom"].set_color(grid)
    ax.axhline(1.,color=dark,lw=1.,ls="--")
    ax.axhline(1./3.,color=muted,lw=.95,ls=":")
    ax.text(5.52,1.07,"1",color=dark,fontsize=9,va="center")
    ax.text(5.52,1./3.,"⅓",color=muted,fontsize=10,va="center")
    for delta,vals,marker,color,label in [
            (-.18,vals_curr,"o","#006b78","Nominal budget"),
            (-.06,vals_cons,"v","#5366ac","Reduced scales scenario"),
            (.06,vals_2609,"D","#b2431a","Table 2 of arXiv:2609.18607"),
            (.18,vals_mc_stat,"x","#617586","SE of central MC value")]:
        ax.plot(x+delta,vals,marker=marker,ms=7.5,lw=0,color=color,label=label)
    ax.tick_params(colors=muted,length=0,pad=7)
    ax.set_yscale("log")
    ax.set_ylim(.01,110.)
    ax.set_xlim(-.45,5.5)
    ax.set_xticks(x,obs_labels,color=dark,fontsize=11)
    ax.set_ylabel(r"Uncertainty / reference (stat $\oplus$ syst)",color=dark)
    fig.legend(loc="lower center",ncol=4,frameon=False,bbox_to_anchor=(.5,.024),
               fontsize=9.5,columnspacing=1.3,handletextpad=.5)
    plt.savefig(os.path.join(fig_dir,"budget_vs_fccee.png"),dpi=160)
    plt.close()

    # Fig 3: the archived scan lacks paired errors. Display the recorded
    # values and slope fit instead of single-curve uncertainty proxies.
    fig, axes = plt.subplots(1, 2, figsize=(10.3, 4.7))
    fig.subplots_adjust(left=.096, right=.97, top=.76, bottom=.245, wspace=.27)
    dark, muted, grid = "#152e43", "#617586", "#dce4ea"
    fig.text(.035, .932, "Off-peak interference in the S1 rate", color=dark, fontsize=15, weight="bold")
    fig.text(.035, .875, "Relative change when switching on IFI. Each panel uses its own vertical scale.",
             color=muted)
    rts = np.array(ifi_bench["rts"])
    for ax, ch, title in zip(axes, ("mu", "had"), ("Muons", "Sum of five quark flavors")):
        record = ifi_bench[ch]["CEEX2"]
        y = np.array(record["deltas"])*100.
        fit = 100.*(record["intercept"]+record["slope_per_GeV"]*(rts-MZ))
        ax.grid(False)
        ax.grid(axis="y",color=grid,lw=.8)
        ax.spines[["top","right","left"]].set_visible(False)
        ax.spines["bottom"].set_color(grid)
        ax.plot(rts,fit,ls="--",color=muted,lw=1.4,label="Linear fit")
        ax.plot(rts,y,ls="",marker="o",color="#006b78",ms=6,label="S1 rate shift")
        if ch == "had":
            all_y = list(y) + list(fit)
            for f, color, marker, name in (("b","#b2431a","s","b"),("c","#5366ac","^","c")):
                curve = 100.*np.array(ifi_bench[f]["CEEX2"]["deltas"])
                ax.plot(rts,curve,color=color,marker=marker,lw=0,ms=5,label=name+" only")
                all_y.extend(curve)
            lo, hi = min(all_y), max(all_y)
            pad = max(0.01, 0.18 * (hi - lo))
            ax.set_ylim(lo - pad, hi + pad)
        else:
            all_y = list(y) + list(fit)
            lo, hi = min(all_y), max(all_y)
            pad = max(0.02, 0.18 * (hi - lo))
            ax.set_ylim(lo - pad, hi + pad)
        ax.axhline(0, color=dark, lw=.65)
        ax.set_xlabel(r"$\sqrt{s}$ [GeV]",color=dark)
        ax.set_ylabel(r"$(W_+/W_- - 1)$ [%]",color=dark)
        ax.set_title(title,loc="left",color=dark,weight="bold",fontsize=11)
        ax.tick_params(colors=muted,length=0,pad=6)
        ax.legend(fontsize=8.5,ncol=2,frameon=False,loc="upper left" if ch=="mu" else "upper right")
    fig.text(.035,.048,"The regenerated energy scan gives point estimates. Its single-curve errors omit the on/off covariance.",
             fontsize=9.5,color=muted)
    plt.savefig(os.path.join(fig_dir,"ifi_lineshape_benchmark.png"),dpi=160)
    plt.close()


def plot_review(fig_dir, audit):
    """The audit figures show numerical precision, never physical coverage."""
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MultipleLocator
    dark, muted, grid = "#152e43", "#617586", "#dce4ea"
    palette = ["#006b78", "#b2431a"]
    names = ["S0", "S1", "S2", "S3 bare", "S3 dressed", "S4", "S4 vs S2", "S4 vs S3 bare"]
    rows = [audit["comparisons"][k] for k in COMPARISONS]
    style = {"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
             "axes.spines.left": False, "axes.edgecolor": grid, "axes.grid": False,
             "xtick.color": muted, "ytick.color": dark, "axes.labelcolor": dark,
             "text.color": dark, "figure.facecolor": "white", "mathtext.fontset": "dejavusans"}
    with plt.rc_context(style):
        fig, axes = plt.subplots(1, 2, figsize=(10.3, 5.1), sharey=True)
        fig.subplots_adjust(left=.155, right=.975, top=.795, bottom=.205, wspace=.105)
        fig.text(.032, .94, "Absolute asymmetry uncertainty relative to muons", fontsize=15, weight="bold")
        fig.text(.032, .89, "Matched cuts in the first six rows. The last two rows use S4 for quarks only.",
                 color=muted)
        y = np.arange(len(names))[::-1]
        xmax = max(max(t[f]["prior_round1"], t[f]["guarded"]["bootstrap_p025_p975"][1], 1.15)
                   for f in ("b","c") for t in rows)
        xmax = .5 * math.ceil((xmax+.08)/.5)
        for ax, f, color, label in zip(axes, ("b", "c"), palette, ("Bottom", "Charm")):
            ax.set_title(label + " / muon", loc="left", fontsize=11, weight="bold")
            ax.set_xlim(0., xmax)
            ax.set_ylim(-.52, len(y)-.48)
            ax.set_yticks(y, names)
            ax.tick_params(axis="y", length=0, pad=10)
            ax.xaxis.set_major_locator(MultipleLocator(.5))
            ax.grid(axis="x", color=grid, lw=.65)
            ax.axvspan(0., 1., color="#f0f6f7", lw=0)
            ax.axvline(1., color=dark, lw=1.05, ls="--")
            ax.axhline(1.5, color=grid, lw=1.)
            ax.plot([t[f]["prior_round1"] for t in rows], y+.11, lw=0, marker="x", ms=6,
                    mew=1.35, color="#8797a3")
            centers = np.array([t[f]["guarded"]["ratio"] for t in rows])
            lo, hi = np.array([t[f]["guarded"]["bootstrap_p025_p975"] for t in rows]).T
            ax.errorbar(centers, y-.10, xerr=[centers-lo, hi-centers],
                        fmt="o", color=color, elinewidth=1.9, ms=5.0, capsize=3.4)
        fig.legend(handles=[Line2D([0], [0], color=dark, marker="o", markersize=5,
                                   label="Revised (fixed IFI), 2.5–97.5 percentiles"),
                            Line2D([0], [0], marker="x", lw=0, color="#8797a3",
                                   label="Prior revision (before IFI fix, superseded)"),
                            Line2D([0], [0], color=dark, lw=1., ls="--", label="Equal budgets")],
                   loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(.5, .028))
        fig.savefig(os.path.join(fig_dir, "asymmetry_ratios.png"), dpi=165)
        plt.close(fig)

        fig, axes = plt.subplots(1, 2, figsize=(10.3, 4.8), sharey=True)
        fig.subplots_adjust(left=.23, right=.975, top=.785, bottom=.235, wspace=.12)
        fig.text(.036, .932, "Muon interference shifts in the corrected generator", fontsize=15, weight="bold")
        fig.text(.036, .877, "CEEX2 minus CEEX2_noIFI in units of 10⁻⁴. Bars show one numerical SE.",
                 color=muted)
        scan = [r for r in audit["conv_mu"] if r["n_events"] == 400000]
        tags = [rf"$10^{{{round(math.log10(r['eps']))}}}$   /   {r['seed']}" for r in scan]
        tags += ["8-batch iid (fixed)", "Small scrambled run", "Revised estimate"]
        ymax = len(tags)-1
        for ax, key, short, title, color in zip(axes, (V99, S4), (V99, "S4"),
                                                 ("V_0.99", "S4 tag"), palette):
            ax.set_title(title, loc="left", weight="bold", fontsize=11)
            ax.set_xlim(-22., 22.)
            ax.set_ylim(-.65, ymax+.55)
            ax.grid(axis="x", color=grid, lw=.70)
            ax.axvline(0., color=dark, lw=.95, ls="--")
            ax.axhline(2.5, color=grid, lw=1.)
            ax.set_yticks(np.arange(len(tags))[::-1], tags)
            ax.tick_params(axis="y", length=0, pad=10)
            ax.errorbar([v[short]*1e4 for v in scan], ymax-np.arange(len(scan)),
                        xerr=[v[short+"_se"]*1e4 for v in scan],
                        fmt="o", color=muted, mfc="white", ms=5.5, elinewidth=1.4, capsize=3.)
            for y0, a, col in [(2, audit["batch8_fixed_mu"][key], muted),
                                (1, audit["other_runs"]["check_mu_small"]["selections"][key]["CEEX2_minus_noIFI"], muted),
                                (0, audit["nominal"]["mu"]["selections"][key]["CEEX2_minus_noIFI"], color)]:
                ax.errorbar(a["mean"]*1e4, y0, xerr=a["se"]*1e4, color=col,
                            fmt="s" if y0 else "o", ms=5.5, capsize=4, elinewidth=1.8)
        fig.text(.036, .105, "Rows 1–5 show cutoff / seed for 400,000 events each, with paired event errors.",
                 color=muted, fontsize=9.5)
        fig.text(.036, .056, "Rows 6–8 use a cutoff of 10⁻⁴ and independent-batch errors. Each uses a separate sample.",
                 color=muted, fontsize=9.5)
        fig.savefig(os.path.join(fig_dir, "muon_ifi_scan.png"), dpi=165)
        plt.close(fig)

        # Fig 6: Charge scaling (Q_e Q_f) and final-state mass independence diagnostic
        if "mass_independence" in audit and "b" in audit["mass_independence"] and "c" in audit["mass_independence"]:
            fig, axes = plt.subplots(1, 2, figsize=(10.5, 5.25), sharey=True)
            fig.subplots_adjust(left=.13, right=.975, top=.79, bottom=.28, wspace=.10)
            fig.text(.032, .938, "Charge scaling and mass independence of corrected IFI shifts",
                     fontsize=14.5, weight="bold")
            fig.text(.032, .885, r"$\Delta A_{\rm FB}^{\rm IFI}$ in units of $10^{-4}$ at $\epsilon=10^{-4}$ ($\pm 1$ numerical SE).",
                     color=muted)
            cut_list = ["S0_incl", "S2_lep_med", "S3_tight_bare", S4, V99]
            cut_lbls = ["S0 incl", "S2 med", "S3 bare", "S4 tag", "V_0.99"]
            yc = np.arange(len(cut_list))[::-1]
            # Left panel: b and c vs (1/3)*mu and (-2/3)*mu
            ax = axes[0]
            ax.set_title(r"Comparison with $Q_e Q_f$-scaled $\mu$ shift", loc="left", fontsize=11, weight="bold")
            ax.axvline(0., color=dark, lw=.85, ls="--")
            ax.grid(axis="x", color=grid, lw=.7)
            ax.set_yticks(yc, cut_lbls)
            ax.tick_params(axis="y", length=0, pad=9)
            ax.set_xlabel(r"$\Delta A_{\rm FB}^{\rm IFI}$ [$10^{-4}$]")
            cs = audit["charge_scaling"]
            b_m = [cs[s]["b"]["mean"]*1e4 for s in cut_list]
            b_e = [cs[s]["b"]["se"]*1e4 for s in cut_list]
            c_m = [cs[s]["c"]["mean"]*1e4 for s in cut_list]
            c_e = [cs[s]["c"]["se"]*1e4 for s in cut_list]
            mu_b = [cs[s]["mu"]["mean"]*1e4/3.0 for s in cut_list]
            mu_be = [cs[s]["mu"]["se"]*1e4/3.0 for s in cut_list]
            mu_c = [-2.0*cs[s]["mu"]["mean"]*1e4/3.0 for s in cut_list]
            mu_ce = [2.0*cs[s]["mu"]["se"]*1e4/3.0 for s in cut_list]
            ax.errorbar(b_m, yc+.15, xerr=b_e, fmt="o", color="#006b78", ms=5.5, capsize=3, lw=1.6, label=r"$b$ ($Q_e Q_b = +1/3$)")
            ax.errorbar(mu_b, yc+.03, xerr=mu_be, fmt="s", color="#006b78", mfc="white", ms=5.0, capsize=2.5, lw=1.2, label=r"$+\frac{1}{3}\,\Delta A_{\rm FB}^{\rm IFI}(\mu)$")
            ax.errorbar(c_m, yc-.15, xerr=c_e, fmt="o", color="#b2431a", ms=5.5, capsize=3, lw=1.6, label=r"$c$ ($Q_e Q_c = -2/3$)")
            ax.errorbar(mu_c, yc-.27, xerr=mu_ce, fmt="s", color="#b2431a", mfc="white", ms=5.0, capsize=2.5, lw=1.2, label=r"$-\frac{2}{3}\,\Delta A_{\rm FB}^{\rm IFI}(\mu)$")
            ax.legend(fontsize=8.6, frameon=False, loc="upper center", bbox_to_anchor=(0.48, -0.20), ncol=2, columnspacing=1.0)

            # Right panel: nominal mass vs m_q = m_mu
            ax = axes[1]
            ax.set_title(r"Mass independence: nominal $m_q$ vs $m_q = m_\mu$", loc="left", fontsize=11, weight="bold")
            ax.axvline(0., color=dark, lw=.85, ls="--")
            ax.grid(axis="x", color=grid, lw=.7)
            ax.tick_params(axis="y", length=0)
            ax.set_xlabel(r"$\Delta A_{\rm FB}^{\rm IFI}$ [$10^{-4}$]")
            mb = audit["mass_independence"]["b"]["selections"]
            mc = audit["mass_independence"]["c"]["selections"]
            ax.errorbar([mb[s]["nominal"]["mean"]*1e4 for s in cut_list], yc+.15,
                        xerr=[mb[s]["nominal"]["se"]*1e4 for s in cut_list],
                        fmt="o", color="#006b78", ms=5.5, capsize=3, lw=1.6, label=r"$b$ ($m_b = 4.78$ GeV)")
            ax.errorbar([mb[s]["light_mass"]["mean"]*1e4 for s in cut_list], yc+.03,
                        xerr=[mb[s]["light_mass"]["se"]*1e4 for s in cut_list],
                        fmt="^", color="#006b78", mfc="white", ms=5.5, capsize=2.5, lw=1.2, label=r"$b$ ($m_b = m_\mu$)")
            ax.errorbar([mc[s]["nominal"]["mean"]*1e4 for s in cut_list], yc-.15,
                        xerr=[mc[s]["nominal"]["se"]*1e4 for s in cut_list],
                        fmt="o", color="#b2431a", ms=5.5, capsize=3, lw=1.6, label=r"$c$ ($m_c = 1.50$ GeV)")
            ax.errorbar([mc[s]["light_mass"]["mean"]*1e4 for s in cut_list], yc-.27,
                        xerr=[mc[s]["light_mass"]["se"]*1e4 for s in cut_list],
                        fmt="^", color="#b2431a", mfc="white", ms=5.5, capsize=2.5, lw=1.2, label=r"$c$ ($m_c = m_\mu$)")
            ax.legend(fontsize=8.6, frameon=False, loc="upper center", bbox_to_anchor=(0.48, -0.20), ncol=2, columnspacing=1.0)
            fig.savefig(os.path.join(fig_dir, "ifi_charge_and_mass.png"), dpi=165)
            plt.close(fig)



def main():
    base = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
    data_dir = os.path.join(base, "data")
    fig_dir = os.path.join(base, "figures")

    semi = json.load(open(os.path.join(data_dir, "semi_analytic_results.json")))
    mc_main = json.load(open(os.path.join(data_dir, "mc_main.json")))
    mc_scan = json.load(open(os.path.join(data_dir, "mc_scan_ifi.json")))
    mc_conv = json.load(open(os.path.join(data_dir, "mc_conv.json")))
    tau_res = json.load(open(os.path.join(data_dir, "tau_qed_results.json")))
    pdiff_path = os.path.join(data_dir, "paired_diff_stats.json")
    paired = json.load(open(pdiff_path))

    mc_by_f = {r["flavor"]: r for r in mc_main}
    ifi_bench = extract_ifi_lineshape_benchmark(mc_scan)

    # Extract convergence & quark-mass sensitivity tables from mc_conv
    eps_conv = {}
    n_conv = {}
    mass_sens = {"mq": {}, "mb": {}, "mc": {}}
    # Original C++ conv mode appends a size scan and then mass scans.
    # Preserve repeated cutoff keys as a list, including the independent
    # muon draws at index 2 and index 9. Never overwrite a cutoff with a mass run.
    for index, r in enumerate(mc_conv):
        f = r["flavor"]
        if index < 11:
            if r["n_events"] == mc_conv[0]["n_events"]:
                entry = {sch: {sel: r["results"][sch][sel][:4] for sel in
                               ("S2_lep_med", "S3_tight_bare", S4, V99)}
                         for sch in ("EEX3", "CEEX1", "CEEX2", "CEEX2_noIFI")}
                entry.update(index=index, scan="cutoff" if index < 8 else "size")
                eps_conv.setdefault(f, {}).setdefault(f"{r['eps']:.1e}", []).append(entry)
            if index >= 8:
                n_conv[str(r["n_events"])] = {
                    sch: r["results"][sch]["S2_lep_med"][:4] for sch in ("EEX3", "CEEX2")
                }
        else:
            field = {"b": "mb", "c": "mc"}.get(f, "mq")
            target = mass_sens[field]
            if field == "mq":
                target = target.setdefault(f, {})
            target[str(r["m_" + field[1]])] = {
                sel: r["results"]["CEEX2"][sel][:4] for sel in
                ("S1_had_loose", "S2_lep_med", "S3_tight_bare", S4)
            }

    # Build the stated component prescription for the seven selections.
    # Map each selection to the closest semi-analytic v_cut:
    sel_to_vcut = {
        "S0_incl": "0.99",
        "S1_had_loose": "0.99",
        "S2_lep_med": "0.36",
        "S3_tight_bare": "0.19",
        "S3_tight_dress05": "0.19",
        "S4_hf_tag": "0.36",
        "S4b_hf_isoveto": "0.36",
    }

    hq_tag = semi["secondary_hq_tagging"]
    a_pi = ALPHA_0 / math.pi

    def component_budget(sel: str, improved: bool = False, bare_fsr_hofac: float = 0.02):
        vc = sel_to_vcut[sel]
        obs_c2 = combine_mc_observables(mc_by_f, "CEEX2", sel)
        obs_c1 = combine_mc_observables(mc_by_f, "CEEX1", sel)
        obs_e3 = combine_mc_observables(mc_by_f, "EEX3", sel)
        obs_e2 = combine_mc_observables(mc_by_f, "EEX2", sel)
        obs_e1 = combine_mc_observables(mc_by_f, "EEX1", sel)
        obs_ni = combine_mc_observables(mc_by_f, "CEEX2_noIFI", sel)
        obs_nf = combine_mc_observables(mc_by_f, "CEEX2_noFSR", sel)
        obs_is = semi["isr_table"][vc]
        obs_pr = semi["pair_table"][vc]["configs"]
        pr_base = semi["pair_table"][vc]["base_no_pairs"]

        # The "improved" scenario applies assumed reductions to the same proxies.
        scale_isr = 0.08 if improved else 1.0      # O(alpha^3 L^2) -> O(alpha^3 L^0) ~ alpha/pi*L ~ 0.08
        scale_pair = 0.15 if improved else 1.0     # dedicated 4f MC reduces scheme spread ~7x
        scale_ifi = 0.15 if improved else 1.0      # O(alpha^2 L) -> O(alpha^3 L^2) ~ alpha/pi*L
        scale_fsr = 0.15 if improved else 1.0      # exact O(alpha^2) FSR + O(alpha alpha_s)

        out = {}
        for k in ("R_b", "R_c", "R_mu", "AFB_b", "AFB_c", "AFB_mu", "P_tau", "AFB_pol_tau"):
            val = obs_c2[k][0]
            mc_err = paired["central_batch_se"][sel][k]["se"]
            # (1) ISR multiphoton order + exponentiation scheme spread:
            # The 1D YFS implementation has a different normalization.
            # Use it for the order step only, excluding it from the range.
            d_isr_ord = abs(obs_is["YFS_EEX3"][k] - obs_is["YFS_EEX2"][k])
            d_isr_sch = 0.5 * (max(obs_is[s][k] for s in ("KF_FOT2_3", "QEDE_FOT2_4", "Prag_FOT2_5"))
                               - min(obs_is[s][k] for s in ("KF_FOT2_3", "QEDE_FOT2_4", "Prag_FOT2_5")))
            u_isr = math.hypot(d_isr_ord, d_isr_sch) * scale_isr

            # (2) FSR + missing higher-order photonic:
            # Use the inclusive first-order FSR shift for S0 rates. The multiphoton
            # model uses an ISR-like constant for FSR. See solution.md, Section 8.
            fsr_eff = abs(obs_c2[k][0] - obs_nf[k][0])
            if sel == "S0_incl" and k in ("R_b", "R_c", "R_mu"):
                fsr_eff = abs(hq_tag[f"d{k.replace('_','')}_fsr1_incl"])
            is_incl = sel in ("S0_incl", "S1_had_loose", "S4_hf_tag", "S4b_hf_isoveto")
            if k in ("R_b", "R_c", "AFB_b", "AFB_c") and is_incl:
                # For heavy quarks with jet cone recombination, collinear log L_q cancels in FSR except outside cone!
                ho_fac = 0.025 if sel != "S0_incl" else 0.015
            else:
                # CEEX2 already contains O(alpha^2 L^2, alpha^2 L) soft-exponentiated;
                # primary bare_fsr_hofac = 0.02 (O(alpha^2 L^0 + alpha^3 L^2) residual);
                # sensitivity bare_fsr_hofac = 0.05 (naive O(alpha -> alpha^2) truncation).
                ho_fac = bare_fsr_hofac
            u_fsr = fsr_eff * ho_fac * scale_fsr
            # Keep the larger estimate if the EEX order step exceeds twice its paired SE.
            if paired is not None and sel in paired["diffs"]:
                de23 = paired["diffs"][sel]["EEX3_minus_EEX2"][k]
                d_mc_23 = abs(de23["mean"]) if abs(de23["mean"]) > 2.0 * de23["se"] else 0.0
            else:
                d_mc_23 = max(0.0, abs(obs_e3[k][0] - obs_e2[k][0]) - 0.5 * obs_e3[k][1])
            u_fsr = max(u_fsr, d_mc_23 * scale_fsr)

            # (3) Paired IFI difference plus a one-SE numerical allowance.
            # The audit also gives the asymmetry comparison without the allowance.
            if paired is not None and sel in paired["diffs"]:
                difi = paired["diffs"][sel]["CEEX2_minus_noIFI"][k]
                ifi_mean = difi["mean"]
                ifi_se = difi["se"]
                ifi_shift = abs(ifi_mean) + ifi_se
            else:
                ifi_mean = obs_c2[k][0] - obs_ni[k][0]
                ifi_shift = abs(ifi_mean)
                ifi_se = 0.0
            u_ifi_ho = 0.15 * ifi_shift * scale_ifi
            # Add mixed O(alpha alpha_s) IFI floor for quarks: Q_e Q_q (alpha/pi)(alpha_s/pi)(Gamma_Z/M_Z)
            if k in ("R_b", "AFB_b"):
                u_ifi_aas = (1.0/3.0) * a_pi * (0.118/math.pi) * (GZ/MZ) * (0.2 if k == "R_b" else 1.0)
            elif k in ("R_c", "AFB_c"):
                u_ifi_aas = (2.0/3.0) * a_pi * (0.118/math.pi) * (GZ/MZ) * (0.2 if k == "R_c" else 1.0)
            else:
                u_ifi_aas = 0.0
            u_ifi = math.hypot(u_ifi_ho, u_ifi_aas * (0.3 if improved else 1.0))

            # (4) Secondary light-fermion pairs (ISNS scheme spread |ISPP4 - ISPP3|, hadronic VP spread, ISS, FS pairs, QED bb/cc tag):
            u_isns_sch = abs(obs_pr["ISPP4_kniehl"][k] - obs_pr["ISPP3_kniehl"][k])
            u_isns_had = 0.5 * (max(obs_pr[m][k] for m in ("ISPP4_kniehl", "ISPP4_disp_low", "ISPP4_disp_high", "ISPP4_disp_full"))
                                - min(obs_pr[m][k] for m in ("ISPP4_kniehl", "ISPP4_disp_low", "ISPP4_disp_high", "ISPP4_disp_full")))
            # For tight/medium cuts (v_cut <= 0.36), ISS is small; include as explicit systematic!
            u_iss = abs(obs_pr["ISPP4_plus_ISS"][k] - obs_pr["ISPP4_kniehl"][k]) * (0.25 if improved else 1.0)
            # Final-state secondary pairs (real+virtual inclusive + cut mismatch for bare cuts):
            if k == "R_b":
                u_fs_pair = abs(hq_tag["dRb_fsr2_pair_incl"]) * (0.5 if not is_incl else 0.15)
                u_hq_tag = abs(hq_tag["dRb_single_tag_QED_bb"]) * (0.3 if improved else 1.0)
                u_aas_fsr = abs(hq_tag["dRb_fsr_aas_incl"]) * (0.3 if improved else 1.0)
            elif k == "R_c":
                u_fs_pair = abs(hq_tag["dRc_fsr2_pair_incl"]) * (0.5 if not is_incl else 0.15)
                u_hq_tag = abs(hq_tag["dRc_single_tag_QED_cc"]) * (0.3 if improved else 1.0)
                u_aas_fsr = abs(hq_tag["dRc_fsr_aas_incl"]) * (0.3 if improved else 1.0)
            elif k == "R_mu":
                u_fs_pair = abs(hq_tag["dRmu_fsr2_pair_incl"]) * (1.0 if not is_incl else 0.15)
                u_hq_tag = 0.0
                u_aas_fsr = abs(hq_tag["dRmu_fsr_aas_incl"]) * (0.3 if improved else 1.0)
            else:
                u_fs_pair = 0.0
                u_hq_tag = 0.0
                u_aas_fsr = 0.0
            # Posted cap for asymmetries is 35% of the absolute ISPP4 shift.
            if k.startswith("AFB"):
                u_isns_sch = min(u_isns_sch, 0.35 * abs(obs_pr["ISPP4_kniehl"][k] - pr_base[k]))
            u_pairs = math.sqrt((u_isns_sch * scale_pair)**2 + (u_isns_had * scale_pair)**2
                                + u_iss**2 + (u_fs_pair * scale_pair)**2 + u_hq_tag**2 + u_aas_fsr**2)

            # (5) Effective quark-mass collinear regulator uncertainty:
            # Only applies when a BARE photon cut is applied directly to quarks (unphysical bare R_b, R_c in S2/S3)!
            # No extra quark-mass term is assigned to R_mu. The actual MC rate
            # ratio still takes both hadrons and muons from the named selection.
            u_qmass = 0.0
            if k in ("R_b", "R_c") and sel in ("S2_lep_med", "S3_tight_bare"):
                ln_m = math.log(0.50 / 0.10)  # factor 5 -> ln(m^2) = 2*ln(5)
                d_fsr_had = 0.226 * a_pi * 2.0 * ln_m * abs(math.log(float(vc))) * 0.25  # 1/4 for 1-sigma equiv
                u_qmass = abs(val) * d_fsr_had * (0.2 if improved else 1.0)

            # (6) Tau-decay QED (only for P_tau and AFB_pol_tau!)
            u_tau_dec = 0.0
            if k in ("P_tau", "AFB_pol_tau"):
                ts = tau_res["decay_qed_summary"]
                if improved:
                    u_tau_dec = math.sqrt(ts["dP_o2LL_vs_exp_bare"]**2 + (0.3*ts["dP_SD_pi"])**2 + (0.3*ts["dP_rho_merge50"])**2)
                else:
                    u_tau_dec = math.sqrt(ts["dP_o1_vs_exp_dress05"]**2 + ts["dP_SD_pi"]**2 + ts["dP_rho_merge50"]**2)
                if k == "AFB_pol_tau":
                    u_tau_dec *= 0.75

            tot_mod = math.sqrt(u_isr**2 + u_fsr**2 + u_ifi**2 + u_pairs**2 + u_qmass**2 + u_tau_dec**2)
            pd_info = {}
            if paired is not None and sel in paired["diffs"]:
                for pn in ("CEEX2_minus_noIFI", "CEEX2_minus_CEEX1", "EEX3_minus_EEX2", "CEEX2_minus_noFSR", "CEEX1_minus_noGreco", "CEEX2_minus_noResShift"):
                    pd_info[pn] = paired["diffs"][sel][pn][k]
            out[k] = {
                "central": val,
                "mc_stat": mc_err,
                "ifi_diff_se": ifi_se,
                "paired_diffs": pd_info,
                "u_isr": u_isr,
                "u_fsr": u_fsr,
                "u_ifi": u_ifi,
                "u_pairs": u_pairs,
                "u_pairs_breakdown": {
                    "isns_scheme": u_isns_sch * scale_pair,
                    "isns_hadronic_vp": u_isns_had * scale_pair,
                    "iss_singlet": u_iss,
                    "fs_pairs": u_fs_pair * scale_pair,
                    "qed_bb_cc_tag": u_hq_tag,
                    "fsr_alpha_alphas": u_aas_fsr,
                },
                "u_qmass_eff": u_qmass,
                "u_tau_decay_qed": u_tau_dec,
                "total_modeling": tot_mod,
                "rel_modeling": tot_mod / max(1e-12, abs(val)),
                "source": "mc_main_batches.json",
                "ifi_shift_signed": ifi_mean,
                "ifi_shift_pooled": obs_c2[k][0] - obs_ni[k][0],
                "fsr_shift_signed": obs_c2[k][0] - obs_nf[k][0],
            }
        return out

    all_budgets = {sel: component_budget(sel, improved=False, bare_fsr_hofac=0.02) for sel in sel_to_vcut}
    all_budgets_imp = {sel: component_budget(sel, improved=True, bare_fsr_hofac=0.02) for sel in sel_to_vcut}
    all_budgets_ho05 = {sel: component_budget(sel, improved=False, bare_fsr_hofac=0.05) for sel in sel_to_vcut}

    # Reproduce the posted ratios before replacing the asymmetry estimates.
    audit = analyze(data_dir, all_budgets, paired, mc_conv)
    with open(os.path.join(data_dir, "ifi_summary.json"), "w") as fp:
        json.dump(audit, fp, indent=2, allow_nan=False)
        fp.write("\n")
    apply_run(all_budgets, audit["nominal"])
    apply_run(all_budgets_imp, audit["nominal"], improved=True)
    apply_run(all_budgets_ho05, audit["nominal"], bare=0.05)
    for sel, rows in all_budgets.items():
        for f in ("b", "c", "mu"):
            info = audit["nominal"][f]["selections"][sel]["guarded"]
            rows["AFB_"+f]["total_mc_se"] = info["mc_se"]

    # Realistic channel-specific summary:
    #   R_b, R_c, A_FB^b, A_FB^c -> S4_hf_tag (thrust + ideal flavor tag)
    #   R_mu, A_FB^mu            -> S2_lep_med (LEP-like bare acollinearity/s' cut)
    #   P_tau, A_FB^{pol,tau}    -> S2_lep_med + decay-QED
    def make_realistic(bd):
        return {
            "R_b": bd["S4_hf_tag"]["R_b"],
            "R_c": bd["S4_hf_tag"]["R_c"],
            "AFB_b": bd["S4_hf_tag"]["AFB_b"],
            "AFB_c": bd["S4_hf_tag"]["AFB_c"],
            "R_mu": bd["S2_lep_med"]["R_mu"],
            "AFB_mu": bd["S2_lep_med"]["AFB_mu"],
            "P_tau": bd["S2_lep_med"]["P_tau"],
            "AFB_pol_tau": bd["S2_lep_med"]["AFB_pol_tau"],
        }

    sum_curr = make_realistic(all_budgets)
    sum_imp = make_realistic(all_budgets_imp)
    sum_ho05 = make_realistic(all_budgets_ho05)

    reduction_ratios = {}
    for name, (sq, sm) in COMPARISONS.items():
        rr = reduction_ratios[name] = {}
        mu = all_budgets[sm]
        q = all_budgets[sq]
        for f in ("b", "c"):
            for root in ("R", "AFB"):
                key = f"{root}{f}_over_{root}mu"
                numerator, denominator = q[root + "_" + f], mu[root + "_mu"]
                rr[key + "_abs"] = numerator["total_modeling"] / denominator["total_modeling"]
                if root == "R":
                    rr[key + "_rel"] = numerator["rel_modeling"] / denominator["rel_modeling"]
                else:
                    # Absolute A_FB budgets avoid division by a near-zero asymmetry.
                    check = audit["comparisons"][name][f]["guarded"]
                    assert math.isclose(rr[key + "_abs"], check["ratio"], rel_tol=1e-11)
                    rr[key + "_abs_mc_se"] = check["mc_se"]
                    rr[key + "_abs_mc_p025_p975"] = check["bootstrap_p025_p975"]
        rr["AFB_bc_mc_corr"] = audit["comparisons"][name]["bc_corr_guarded"]

    final = {
        "interpretation": "Parton-level sensitivity proxies, with the posted 1-SE allowance on |IFI|. Numerical ratio errors are conditional on fixed model choices.",
        "asymmetry_audit": "ifi_summary.json",
        "conv_mu": audit["conv_mu"],
        "summary_current_realistic": sum_curr,
        "summary_improved_realistic": sum_imp,
        "summary_sensitivity_ho05": sum_ho05,
        "budgets_by_selection_current": all_budgets,
        "budgets_by_selection_improved": all_budgets_imp,
        "budgets_by_selection_sensitivity_ho05": all_budgets_ho05,
        "reduction_ratios": reduction_ratios,
        "ifi_lineshape_benchmark": ifi_bench,
        "eps_convergence": eps_conv,
        "n_events_convergence": n_conv,
        "mass_sensitivity": mass_sens,
        "ref_uncertainties": REF_UNC,
    }

    out_path = os.path.join(data_dir, "final_budget.json")
    with open(out_path, "w") as fp:
        json.dump(final, fp, indent=2, allow_nan=False)
        fp.write("\n")

    make_plots(fig_dir, mc_by_f, semi, tau_res, ifi_bench, final)
    plot_review(fig_dir, audit)

    print("=== FINAL REALISTIC MODELING UNCERTAINTY SUMMARY ===")
    # Note: distinguish central MC stat error from paired-difference MC SE (correlated events!)
    # and handle None FCC refs cleanly for R_c, AFB_c.
    for k in ("R_b", "R_c", "R_mu", "AFB_b", "AFB_c", "AFB_mu", "P_tau", "AFB_pol_tau"):
        c = sum_curr[k]; im = sum_imp[k]; ru = REF_UNC[k]
        if ru["fcc_stat"] is not None and ru["fcc_syst"] is not None:
            fcc = math.hypot(ru["fcc_stat"], ru["fcc_syst"])
            fcc_s = f"{fcc:.2e} (curr/FCC={c['total_modeling']/fcc:.2f}x)"
        else:
            fcc_s = "N/A (not in 1809.01830 T2)"
        print(f"  {k:12s}: curr={c['total_modeling']:.3e} (rel {c['rel_modeling']:.3e}) [mc_c={c['mc_stat']:.2e}] | "
              f"imp={im['total_modeling']:.3e} | FCC_exp={fcc_s} | 2609_QED={ru['qed_2609_current']} | 2609_QCD={ru['qcd_2609_current']}")
    print("\n=== MATCHED & REALISTIC REDUCTION RATIOS (q / mu) ===")
    for sname, rr in reduction_ratios.items():
        print(f"  {sname:24s}: Rb/Rmu abs={rr['Rb_over_Rmu_abs']:.2e} rel={rr['Rb_over_Rmu_rel']:.3f} | "
              f"Rc/Rmu abs={rr['Rc_over_Rmu_abs']:.2e} rel={rr['Rc_over_Rmu_rel']:.3f} | "
              f"AFBb/AFBmu abs={rr['AFBb_over_AFBmu_abs']:.3f} +/- {rr['AFBb_over_AFBmu_abs_mc_se']:.3f} | AFBc/AFBmu abs={rr['AFBc_over_AFBmu_abs']:.3f} +/- {rr['AFBc_over_AFBmu_abs_mc_se']:.3f}")
    print("\n=== SENSITIVITY: bare_fsr_hofac = 0.05 (naive O(alpha->alpha^2)) ===")
    for k in ("R_b", "R_c", "R_mu", "AFB_b", "AFB_c", "AFB_mu"):
        print(f"  {k:8s}: ho02={sum_curr[k]['total_modeling']:.3e} vs ho05={sum_ho05[k]['total_modeling']:.3e}")
    print("\n=== IFI LINESHAPE BENCHMARK (CEEX2 vs CEEX2_noIFI, vs hep-ph/9907547) ===")
    for ch in ("mu", "had", "b", "c", "u", "d", "s"):
        b = ifi_bench[ch]["CEEX2"]
        print(f"  {ch:3s} CEEX2 : slope={b['slope_per_GeV']:+.5f}+-{b['s_slope_per_GeV']:.5f}/GeV  dMZ_est={b['dMZ_MeV_est']:+.3f}+-{b['sdMZ_MeV_est']:.3f} MeV")
    print(f"\nSaved {out_path} and plots in {fig_dir}")


if __name__ == "__main__":
    main()
