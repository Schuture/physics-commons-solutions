#!/usr/bin/env python3
"""Derive cumulative spectra from ensemble files or plot the distributed PC-011571 tables."""
import argparse
from pathlib import Path
import glob
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fit_and_plot as fp
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter
import run_dispersion as rd

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10.5,
    "legend.fontsize": 8.0,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
})


def emp_cdf(omegas, weights, w_grid, norm):
    """Exact cumulative I(w) = (1/norm) * sum_{1e-4 < w_i <= w} weight_i (excludes exact zero rattlers)."""
    keep = omegas > 1e-4
    om = omegas[keep]; wt = weights[keep]
    order = np.argsort(om)
    ws = om[order]
    cs = np.cumsum(wt[order]) / norm
    idx = np.searchsorted(ws, w_grid, side="right") - 1
    out = np.zeros_like(w_grid, dtype=np.float64)
    ok = idx >= 0
    out[ok] = cs[idx[ok]]
    return out


def wsf_collapse_analysis(data, Tp_str="0.50", sizes=(500, 1000, 4000, 16000, 32000, 64000)):
    """Test Wang-Szamel-Flenner scaling I(w) = f(w * sqrt(log N)) across N at fixed Tp.
    Returns the mean pointwise standard deviation of log10 I across sizes
    for different rescalings. The overlap interval can depend on the exponent."""
    curves, excluded = {}, {}
    for N in sizes:
        tag = f"N{N}_Tp{Tp_str}"
        if tag not in data:
            continue
        d = data[tag]
        sc = d["scalars"]
        n_cfg = int(d["n_cfg"][0])
        cT = float(sc[:, 17].mean())
        L = float(sc[:, 1].mean())
        wT1 = cT * 2.0 * np.pi / L
        # An empty sub-acoustic interval must not produce a descending grid
        # that samples modes *above* the nominal cutoff.
        om = d["omegas"]
        norm = n_cfg * (2 * N - 2)
        start = max(om[om > 1e-4].min() * 1.1, 0.04)
        end = 0.85 * wT1
        if start >= end:
            excluded[str(N)] = dict(start=float(start), end=float(end),
                                    reason="grid start at or above sub-acoustic cutoff")
            continue
        w_grid = np.geomspace(start, end, 30)
        I_grid = emp_cdf(om, np.ones_like(om), w_grid, norm)
        curves[N] = dict(w=w_grid, I=I_grid, wT1=wT1, n_cfg=n_cfg, sN=float(np.sqrt(np.log(N))))
    if excluded:
        return dict(Tp=Tp_str, spread_unscaled=None, spread_wsf_half=None,
                    best_logN_pow=None, best_spread=None, excluded=excluded,
                    curves={str(n): dict(w=v["w"].tolist(), I=v["I"].tolist(), wT1=v["wT1"],
                                         n_cfg=v["n_cfg"]) for n,v in curves.items()})
    if len(curves) < 2:
        return None
    # Compare pairwise/global vertical spread in log10(I) over overlapping x range
    def spread(scale_pow):
        xs_all, ys_all = [], []
        for N, c in curves.items():
            x = c["w"] * (np.log(N) ** scale_pow)
            m = c["I"] > 0
            if m.sum() >= 3:
                xs_all.append(np.log10(x[m]))
                ys_all.append(np.log10(c["I"][m]))
        xlo = max(xx.min() for xx in xs_all)
        xhi = min(xx.max() for xx in xs_all)
        if xhi <= xlo + 0.05:
            # fallback: use pairs with largest overlap
            grid = np.linspace(min(xx.min() for xx in xs_all), max(xx.max() for xx in xs_all), 40)
            stds = []
            for gx in grid:
                vals = [float(np.interp(gx, xx, yy)) for xx, yy in zip(xs_all, ys_all) if xx.min() <= gx <= xx.max()]
                if len(vals) >= 2:
                    stds.append(np.std(vals))
            return float(np.mean(stds)) if stds else np.nan
        grid = np.linspace(xlo, xhi, 25)
        M = np.vstack([np.interp(grid, xx, yy) for xx, yy in zip(xs_all, ys_all)])
        return float(np.mean(np.std(M, axis=0)))
    # Also compute optimal scaling exponent p in w * (log N)^p minimizing spread!
    ps = np.linspace(-0.2, 1.0, 49)
    sps = [spread(p) for p in ps]
    best_idx = int(np.nanargmin(sps))
    return dict(
        Tp=Tp_str,
        spread_unscaled=spread(0.0),
        spread_wsf_half=spread(0.5),
        best_logN_pow=float(ps[best_idx]),
        best_spread=float(sps[best_idx]),
        curves={str(k): dict(w=v["w"].tolist(), I=v["I"].tolist(), wT1=v["wT1"], n_cfg=v["n_cfg"]) for k, v in curves.items()},
    )


def dispersion_and_subtraction(data, disp_dir, Tp_str="0.50", N=16000):
    """Compare linear Debye, discrete Debye, and nonlinear-dispersion subtraction on the SAME ensemble."""
    tag = f"N{N}_Tp{Tp_str}"
    if tag not in data:
        return None
    d = data[tag]
    sc = d["scalars"]
    n_cfg = int(d["n_cfg"][0])
    L = float(sc[:, 1].mean())
    rho = N / (L * L)
    cT = float(sc[:, 17].mean())
    cL = float(sc[:, 19].mean())
    wT1 = cT * 2.0 * np.pi / L
    om = d["omegas"]
    norm = n_cfg * (2 * N - 2)

    # Combine low-k projected spectral moments from available ensembles.
    pts = {0: [], 1: []}
    for Np in (500, 1000, 4000, 16000, 32000, 64000):
        t2 = f"N{Np}_Tp{Tp_str}"
        if t2 not in data:
            continue
        dd = data[t2]
        if len(dd["pw_k"]) == 0:
            continue
        for pol in (0, 1):
            uk = np.unique(np.round(dd["pw_k"][dd["pw_pol"] == pol], 7))
            for kv in uk:
                mm = (dd["pw_pol"] == pol) & (np.abs(dd["pw_k"] - kv) < 1e-6)
                ovm = float(dd["pw_ov_mean"][mm].mean())
                if ovm >= 0.72:
                    wfm = float(dd["pw_wf_mean"][mm].mean())
                    pts[pol].append((float(kv), wfm, ovm, Np))

    disp_fit = {}
    for pol, c_el in ((0, cT), (1, cL)):
        arr = [p for p in pts[pol] if p[0] <= 1.2]
        if len(arr) >= 4:
            ks = np.array([p[0] for p in arr])
            ws = np.array([p[1] for p in arr])
            # Fit w(k) = c*k - c*alpha*k^3  (also test constrained c = c_el!)
            X = np.column_stack([ks, -(ks ** 3)])
            coef, _, _, _ = np.linalg.lstsq(X, ws, rcond=None)
            c_f, ca_f = coef
            a_f = ca_f / max(c_f, 1e-12)
            # Constrained fit with elastic c_el:
            a_con = float(np.dot(c_el * ks - ws, c_el * ks ** 3) / max(np.dot(c_el * ks ** 3, c_el * ks ** 3), 1e-12))
            rmse = float(np.sqrt(np.mean((ws - X @ coef) ** 2)))
            rmse_lin = float(np.sqrt(np.mean((ws - c_el * ks) ** 2)))
            disp_fit[pol] = dict(c_el=float(c_el), c_fit=float(c_f), alpha_free=float(a_f), alpha_con=a_con,
                                 rmse=rmse, rmse_lin=rmse_lin, npts=len(arr), pts=arr)
        else:
            disp_fit[pol] = dict(c_el=float(c_el), c_fit=float(c_el), alpha_free=0.0, alpha_con=0.0,
                                 rmse=np.nan, rmse_lin=np.nan, npts=len(arr), pts=arr)

    # Also check high-k wave-packet dispersion from N=4000 *_disp.txt
    wp_fit = None
    pat = os.path.join(disp_dir, f"N4000_Tp{Tp_str}_s*_disp.txt")
    if glob.glob(pat):
        dd_wp = rd.load_disp_files(pat)
        wp_res, wp_fits = rd.fit_dispersion(dd_wp, k_fit_max=1.3)
        wp_fit = dict(fits=wp_fits, T=wp_res[0][:10], L=wp_res[1][:10])

    # The grid extends to 0.88 of the last complete frequency. The fit ends at 0.85.
    max_om = float(min(om[d["cfg_idx"] == c].max() for c in range(n_cfg)))
    w_grid = np.geomspace(max(wT1 * 0.4, 0.025), 0.88 * max_om, 35)
    I_tot = emp_cdf(om, np.ones_like(om), w_grid, norm)
    # Linear Debye continuum CDF: I_D(w) = (w^2 / (8*pi*rho)) * (1/cT^2 + 1/cL^2)
    I_D_cont = (w_grid ** 2 / (8.0 * np.pi * rho)) * (1.0 / cT ** 2 + 1.0 / cL ** 2)
    # Discrete periodic-box linear Debye CDF
    I_D_disc = rd.discrete_phonon_cdf_2d(w_grid, L, N, cT, 0.0, cL, 0.0, nmax=45)
    # Nonlinear-dispersion continuum & discrete CDF using measured alpha_con
    aT = disp_fit[0]["alpha_con"]; aL = disp_fit[1]["alpha_con"]
    I_nl_cont = rd.continuum_cdf_2d(w_grid, cT, aT, cL, aL, rho=rho)
    I_nl_disc = rd.discrete_phonon_cdf_2d(w_grid, L, N, cT, aT, cL, aL, nmax=45)

    # Compare analytic O(w^4) term in I_nl(w) - I_D(w): B3/4 * w^4 = (1/(4*pi*rho))*(aT/cT^4 + aL/cL^4)*w^4
    B3_over_4 = (1.0 / (4.0 * np.pi * rho)) * (aT / cT ** 4 + aL / cL ** 4)
    # Positive cumulative log-slope minus one. The window differs from the mixed fit.
    def eff_beta(I_ex):
        return rd.fit_excess(w_grid, I_ex, 1.1*wT1, 0.85*max_om)["beta"]

    # Weighted I_Q on the exact same grid
    wcre, _ = fp.w_cr_excess(d)
    I_CR = emp_cdf(om, wcre, w_grid, norm)
    I_nPW = emp_cdf(om, d["w_nonPW_band"], w_grid, norm)
    I_Ad = emp_cdf(om, d["w_Aproj_d"], w_grid, norm) if "w_Aproj_d" in d else np.zeros_like(w_grid)

    return dict(
        N=N, Tp=Tp_str, cT=cT, cL=cL, wT1=wT1, max_om=max_om,
        disp_fit=disp_fit, wp_fit=wp_fit, B3_over_4=float(B3_over_4),
        w_grid=w_grid.tolist(),
        I_tot=I_tot.tolist(),
        I_ex_deb_cont=(I_tot - I_D_cont).tolist(),
        I_ex_deb_disc=(I_tot - I_D_disc).tolist(),
        I_ex_nl_cont=(I_tot - I_nl_cont).tolist(),
        I_ex_nl_disc=(I_tot - I_nl_disc).tolist(),
        I_CR=I_CR.tolist(), I_nPW=I_nPW.tolist(), I_Ad=I_Ad.tolist(),
        beta_ex_deb_cont=eff_beta(I_tot - I_D_cont),
        beta_ex_deb_disc=eff_beta(I_tot - I_D_disc),
        beta_ex_nl_cont=eff_beta(I_tot - I_nl_cont),
        beta_ex_nl_disc=eff_beta(I_tot - I_nl_disc),
        beta_CR=eff_beta(I_CR),
        beta_nPW=eff_beta(I_nPW),
    )


def make_all(npz_dir, disp_dir, out_json, fig_dir):
    os.makedirs(fig_dir, exist_ok=True)
    data = {os.path.splitext(os.path.basename(f))[0]: dict(np.load(f, allow_pickle=True))
            for f in sorted(glob.glob(os.path.join(npz_dir, "*.npz")))}
    summary = json.load(open(out_json))

    # --- Compute WSF collapse and dispersion subtraction ---
    wsf = {}
    sub = {}
    for Tp in ("0.50", "0.14", "0.08"):
        w = wsf_collapse_analysis(data, Tp)
        if w: wsf[Tp] = w
        for N in (4000,):
            if f"N{N}_Tp{Tp}" in data:
                sub[f"N{N}_Tp{Tp}"] = dispersion_and_subtraction(data, disp_dir, Tp, N)
                break
    summary["wsf_collapse"] = wsf
    summary["subtraction"] = sub
    fp.write_summary(summary, out_json)
    plot_summary(summary, Path(fig_dir))


ROOT = Path(__file__).resolve().parent
TEMPS = ("0.50", "0.14", "0.08")
COLORS = ("#BC482B", "#13628A", "#007567")
MARKS = ("o", "s", "^")
METHODS = ("Cage-relative", "Plane-wave complement", "Raw dipole")
DARK = "#192C40"
FAINT = "#DFE7ED"
MUTED = "#485E70"


def setup():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",
        "font.size": 10.5, "axes.labelcolor": DARK, "axes.labelsize": 11,
        "axes.titleweight": "bold", "axes.titlesize": 11.5,
        "text.color": DARK, "xtick.color": MUTED, "ytick.color": MUTED,
        "xtick.labelsize": 10, "ytick.labelsize": 10, "axes.axisbelow": True,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#A8B8C6", "grid.color": FAINT, "grid.linewidth": .8,
        "legend.frameon": False, "legend.fontsize": 10, "savefig.dpi": 170
    })


def plate(rows=1, cols=3, height=4.4, hspace=.42, wspace=.25, bottom=.20, top=.78):
    fig, panels = plt.subplots(rows, cols, figsize=(12.6, height), squeeze=False)
    fig.subplots_adjust(left=.083, right=.982, bottom=bottom, top=top,
                        wspace=wspace, hspace=hspace)
    for ax in panels.ravel():
        ax.grid(axis="y")
        ax.tick_params(length=3)
    return fig, panels


def heading(fig, title, subtitle):
    h = fig.get_figheight()
    fig.text(.024, 1-.06/h, title, ha="left", va="top", fontsize=15, weight="bold")
    fig.text(.024, 1-.37/h, subtitle, ha="left", va="top", fontsize=10.4, color=MUTED)


def bottom_legend(fig, handles, ncol=None):
    fig.legend(handles=handles, ncol=ncol or len(handles), loc="lower center",
               bbox_to_anchor=(.52, .002), handlelength=2, columnspacing=2.2, borderaxespad=.28)


def temp_handles():
    return [Line2D([], [], color=c, lw=2, marker=m, ms=5, label=rf"$T_p={t}$")
            for t, c, m in zip(TEMPS, COLORS, MARKS)]


def save(fig, folder, name):
    fig.savefig(folder / (name + ".png"), bbox_inches="tight", pad_inches=.14, facecolor="white")
    plt.close(fig)


def real_ticks(ax, ticks):
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x:g}"))
    ax.xaxis.set_minor_formatter(NullFormatter())


def plot_sub_acoustic(summary, folder):
    cv = summary["wsf_collapse"]["0.50"]["curves"]
    fig, axes = plate(cols=2, height=4.3, wspace=.19)
    heading(fig, "Raw cumulative below first sound",
            r"$T_p=0.50$   •   Both panels show the same frequencies through $0.85\,\omega_{T1}$ at each size.")
    for ax, scaled in zip(axes[0], (False, True)):
        ax.set_title("Rescaled frequency" if scaled else "Physical frequency", loc="left")
        for n, col, mk in zip((500, 1000, 4000), ("#73529B", "#087678", "#BB5C24"), MARKS):
            c = cv[str(n)]
            w = np.asarray(c["w"])*(np.sqrt(np.log(n)) if scaled else 1.)
            ax.loglog(w, c["I"], color=col, marker=mk, ms=3.8, lw=1.5, label=f"N = {n}")
        ax.set_xlabel(r"$\omega\sqrt{\ln N}$" if scaled else r"$\omega$")
        ax.set_ylabel(r"Raw $I(\omega)$")
        real_ticks(ax, [.3,.4,.5,.7,1,1.2] if scaled else [.1,.15,.2,.3,.4,.5])
        ax.set_ylim(1.e-6, .002)
    handles, _ = axes[0,0].get_legend_handles_labels()
    bottom_legend(fig, handles)
    save(fig, folder, "fig1_raw_and_wsf_scaling")


def plot_weights(summary, folder):
    fig, axes = plate(wspace=.24)
    heading(fig, "Cumulative harmonic weight in the mixed window",
            r"$N=4000$   •   Each cumulative includes lower frequencies. A quadratic density extending to zero would be horizontal here.")
    for i, (ax, field, label) in enumerate(zip(axes[0], ("I_CR", "I_nPW", "I_Ad"), METHODS)):
        ax.set_title(label, loc="left")
        for tp, col, mk in zip(TEMPS, COLORS, MARKS):
            s = summary["subtraction"]["N4000_Tp"+tp]
            w = np.asarray(s["w_grid"])
            mask = (w >= s["wT1"]) & (w <= .60)
            y = 1.e3*np.asarray(s[field])/w**3
            ax.plot(w[mask], y[mask], marker=mk, ms=4.5, lw=1.7, color=col)
        ax.set_xlim(.19, .61)
        ax.set_ylim(0, ax.get_ylim()[1]*1.06)
        ax.set_xlabel(r"Frequency $\omega$")
        ax.set_xticks([.2,.3,.4,.5,.6])
        if i == 0:
            ax.set_ylabel(r"$10^3 I_w(\omega)/\omega^3$")
    bottom_legend(fig, temp_handles())
    save(fig, folder, "fig2_mixed_weights_comparison")


def plot_acoustic(summary, folder):
    fig, axes = plate(rows=2, height=6.7, hspace=.39, wspace=.22, top=.846, bottom=.145)
    heading(fig, "The continuum residual changes sign",
            r"$N=4000$   •   The upper panels show the broad fit range. The lower panels expand the mixed window, including rejected grid points.")
    for i, (tp, color) in enumerate(zip(TEMPS, COLORS)):
        s = summary["subtraction"]["N4000_Tp"+tp]
        w = np.array(s["w_grid"])
        d = np.array(s["I_ex_deb_cont"])
        nl = np.array(s["I_ex_nl_cont"])
        for row, ax in enumerate(axes[:,i]):
            if row == 0:
                mask = (w >= 1.1*s["wT1"]) & (w <= .85*s["max_om"])
                ax.set_xlim(.19, 1.20)
                ax.set_xticks([.2,.4,.6,.8,1.,1.2])
                ax.set_title(rf"$T_p={tp}$", loc="left", color=color)
                ax.axvspan(s["wT1"], .6, color="#E8F2F6", zorder=-1)
                ax.set_ylim(-.64, 3.35)
            else:
                mask = (w >= s["wT1"]) & (w <= .60)
                ax.set_xlim(.19, .61)
                ax.set_ylim(-.59, .98)
                ax.set_xticks([.2,.3,.4,.5,.6])
                ax.set_xlabel(r"Frequency $\omega$")
            selected = mask & (d > 1.e-6)
            ax.axhline(0, color=DARK, lw=.9, alpha=.85)
            ax.plot(w[mask], d[mask]*1.e3, color=color, lw=1.2, zorder=2)
            ax.plot(w[mask], nl[mask]*1.e3, ls="--", color=DARK, lw=1.6, zorder=3)
            for chosen, fill in ((selected, color), (mask & ~selected, "white")):
                ax.scatter(w[chosen], d[chosen]*1.e3, color=fill, edgecolor=color, lw=1.25, s=26, zorder=4)
            ax.text(.035,.92, f"{selected.sum()} / {mask.sum()} retained", transform=ax.transAxes,
                    va="top", color=MUTED, fontsize=9.5)
            if i == 0:
                ax.set_ylabel(r"$10^3 (I_{\mathrm{tot}}-I_{\mathrm{ph}})$")
    bottom_legend(fig, [
        Line2D([],[], color=MUTED, marker="o", ms=6, label=r"Linear, $I_{\rm exc}>10^{-6}$"),
        Line2D([],[], color=MUTED, marker="o", mfc="white", ms=6, label="Linear, excluded"),
        Line2D([],[], color=DARK, ls="--", label="Dispersive continuum"),
        Patch(facecolor="#E8F2F6", label="Mixed window")])
    save(fig, folder, "fig3_dispersion_and_subtraction")


def plot_controls(summary, folder):
    fig, axes = plate(cols=2, height=4.4, wspace=.22, top=.77, bottom=.2)
    heading(fig, "Two finite-size controls",
            r"Left, fitted eigenvalue density at increasing lower cuts. Right, raw mode counts through $0.85\,\omega_{T1}$ in box-relaxation subsets.")
    left, right = axes[0]
    for tp, col, mk in zip(TEMPS, COLORS, MARKS):
        swept = summary["bond_tail_sweep"]["N4000_Tp"+tp]
        left.plot([r["lmin"]/swept[0]["lmin"] for r in swept], [r["alpha"] for r in swept],
                  marker=mk, color=col, lw=1.7, ms=5, label=rf"$T_p={tp}$")
    left.set_title(r"Bond tail at $N=4000$", loc="left")
    left.set_ylabel(r"Density index $\hat\alpha$")
    left.set_xlabel(r"Lower cut divided by original $c$")
    left.set_xticks([1, 1.25, 1.5, 2, 2.5])
    left.set_ylim(3.,4.65)
    left.legend(ncol=3, loc="lower center", bbox_to_anchor=(.5,-.36), columnspacing=1.)
    labels, fb, eh = [], [], []
    for n in (1000,4000):
        for tp in ("0.50","0.14"):
            r = summary["eh_comparison"][f"N{n}_Tp{tp}"]
            labels.append(f"N = {n}\n"+rf"$T_p={tp}$")
            fb.append(r["beta_fb"]["n"])
            eh.append(r["beta_eh"]["n"])
    xx = np.arange(len(labels))
    for side, y, col, lbl in ((-1,fb,"#42657D","Fixed box"),(1,eh,"#CC7D26","Relaxed box")):
        bars = right.bar(xx+side*.18, y, width=.35, color=col, label=lbl)
        right.bar_label(bars, padding=2.5, fontsize=9.5)
    right.set_xticks(xx, labels)
    right.set_ylim(0,91)
    right.set_ylabel("Number of modes")
    right.set_title("Sub-acoustic counts", loc="left")
    right.legend(ncol=2, loc="lower center", bbox_to_anchor=(.5,-.36))
    save(fig, folder, "fig4_bond_operator_and_eh")


def plot_forest(summary, folder):
    fig, axes = plate(height=4.3, wspace=.24, top=.77, bottom=.18)
    heading(fig, "Mixed-band fits by preparation",
            r"$N=4000$   •   Points are density exponents on $[\omega_{T1},0.60]$. Bars are marginal 95% configuration-bootstrap intervals.")
    for j,(ax, k, label) in enumerate(zip(axes[0], ("w_CR_exc", "w_nonPW_band", "w_Aproj_d"), METHODS)):
        ax.set_title(label, loc="left")
        ax.axvline(2, color=MUTED, ls=(0,(3,3)), lw=1.4)
        ax.set_xlim(1.43, 3.66)
        ax.set_ylim(-.52,2.6)
        ax.set_xticks([1.5,2,2.5,3,3.5])
        ax.set_yticks([2,1,0], TEMPS)
        if j==0:
            ax.set_ylabel(r"Preparation $T_p$")
        for i,(tp, col, mk) in enumerate(zip(TEMPS,COLORS,MARKS)):
            f = summary["ensembles"]["N4000_Tp"+tp]["weighted_fits"][k]["mixed_band"]
            beta, (lo,hi) = f["beta"], f["ci95"]
            ax.errorbar(beta, 2-i, xerr=[[beta-lo],[hi-beta]], fmt=mk, ms=7, mew=1.6,
                        linewidth=2., capsize=4.5, color=col)
            ax.annotate(f"{beta:.2f}", (beta,2-i), textcoords="offset points", xytext=(0,9),
                        color=col, fontsize=10.5, weight="bold", ha="center",
                        bbox={"facecolor":"white", "edgecolor":"none", "pad":.35})
    fig.text(.53,.025, r"Effective density exponent $\hat\beta_w$   •   Dashed guide at 2 for the quadratic excess comparison",
             ha="center", va="bottom", color=MUTED, fontsize=10.5)
    save(fig, folder, "fig5_prep_and_beta_summary")


def plot_frequencies(summary, folder, data):
    b = np.atleast_1d(np.genfromtxt(data/"bond_modes.csv", names=True, delimiter=","))
    fig, axes = plate(height=4.9, wspace=.19, top=.78, bottom=.21)
    count = len(np.unique(b["sample"]))
    heading(fig, "Frequency content of the selected bond responses",
            rf"Seeded check   •   $N=4000$, {count} minima per preparation. Each point is a normalized displacement response before orthogonalization.")
    selected = []
    for tp in TEMPS:
        en = summary["ensembles"]["N4000_Tp"+tp]
        cut = en["blam_fit"]["lmin"]
        selected.append(b[(b["Tp"]==float(tp)) & (b["lam"] >= cut)])
    xmax = 1.15*max(r["lam"].max() for r in selected)
    ymax = 1.09*max(r["omega_R"].max() for r in selected)
    for j, (ax, tp, z, col) in enumerate(zip(axes[0], TEMPS, selected, COLORS)):
        en = summary["ensembles"]["N4000_Tp"+tp]
        cut = en["blam_fit"]["lmin"]
        ax.set_title(rf"$T_p={tp}$" + f"    c = {cut:.3f}    n = {len(z)}", loc="left", color=col)
        ax.set_xscale("log")
        ax.set_xlim(.29, xmax)
        ax.set_ylim(0, ymax)
        ax.axvspan(.29,cut,fc="#F5F6F7",zorder=-3)
        ax.axhspan(en["wT1"], .6, color="#D8E8F1", zorder=-2)
        ax.axvline(cut, color=MUTED, ls="--", lw=1.1)
        ax.scatter(z["lam"], z["omega_R"], color=col, s=15, alpha=.55, lw=0)
        cuts = [1.,1.25,1.5,2.,np.inf]
        for a, b_hi in zip(cuts,cuts[1:]):
            part = z[(z["lam"]>=a*cut)&(z["lam"]<b_hi*cut)]
            if len(part):
                x = np.median(part["lam"])
                lo,mid,hi = np.quantile(part["omega_R"],[.25,.5,.75])
                ax.errorbar(x, mid, yerr=[[mid-lo],[hi-mid]], fmt="D", mfc="white",
                            ms=5, capsize=3, elinewidth=1.5, mew=1.35, color=DARK)
        ticks = [.3,.5,1,2,4,8,16,32]
        real_ticks(ax, [t for t in ticks if t < xmax*.99])
        ax.set_xlabel(r"Bond eigenvalue $\lambda$")
        if j==0:
            ax.set_ylabel(r"Rayleigh frequency $\Omega$")
    bottom_legend(fig, [Patch(facecolor="#D8E8F1",label=r"Mixed window $[\omega_{T1},0.60]$"),
                        Line2D([],[],color=MUTED,ls="--",label="Lower cut c"),
                        Line2D([],[],color=DARK,marker="D",mfc="white",linestyle="none",
                               label=r"Median and interquartile range in $\lambda/c$ bins")])
    save(fig, folder, "fig6_bond_frequencies")


def plot_summary(summary, folder, data=None):
    setup()
    folder.mkdir(exist_ok=True, parents=True)
    if summary.get("wsf_collapse",{}).get("0.50") and all(
            str(n) in summary["wsf_collapse"]["0.50"]["curves"] for n in (500,1000,4000)):
        plot_sub_acoustic(summary, folder)
    if all("N4000_Tp"+t in summary.get("subtraction", {}) for t in TEMPS):
        plot_weights(summary, folder)
        plot_acoustic(summary, folder)
        plot_forest(summary, folder)
        if data is not None:
            plot_frequencies(summary, folder, data)
    if all(f"N{n}_Tp{t}" in summary.get("eh_comparison", {}) for n in (1000,4000) for t in TEMPS[:2]):
        plot_controls(summary, folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-summary", action="store_true", help="Plot from distributed inputs")
    parser.add_argument("--summary", type=Path, default=ROOT/"summary_results.json")
    parser.add_argument("--data", type=Path, default=ROOT/"data")
    parser.add_argument("--fig-dir", type=Path, default=ROOT/"figures")
    parser.add_argument("args", nargs="*", help="Full rerun: NPZ_DIR DISP_DIR SUMMARY_JSON FIGURE_DIR")
    opts = parser.parse_args()
    if opts.from_summary and not opts.args:
        plot_summary(json.loads(opts.summary.read_text()), opts.fig_dir, opts.data)
    elif len(opts.args) == 4 and not opts.from_summary:
        make_all(*opts.args)
    else:
        parser.error("choose --from-summary or provide four positional arguments")

