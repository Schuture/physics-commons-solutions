#!/usr/bin/env python3
"""Generate publication-quality figures + WSF collapse + subtraction + EH comparison tables for PC-011571."""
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
    Returns collapse residual (RMS log10 spread across N) for unscaled vs sqrt(log N) scaling
    and fits master exponent beta below wT1(N)."""
    curves = {}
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
        # Modes strictly below 0.85 * wT1
        om = d["omegas"]
        norm = n_cfg * (2 * N - 2)
        w_grid = np.geomspace(max(om[om > 1e-4].min() * 1.1, 0.04), 0.85 * wT1, 30)
        I_grid = emp_cdf(om, np.ones_like(om), w_grid, norm)
        curves[N] = dict(w=w_grid, I=I_grid, wT1=wT1, n_cfg=n_cfg, sN=float(np.sqrt(np.log(N))))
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

    # Combine low-k exact eigenvector dispersion from ALL sizes at this Tp!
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

    # Evaluate cumulative I(w) and subtractions on log grid up to 0.85*max_om_complete
    max_om = float(min(om[d["cfg_idx"] == c].max() for c in range(n_cfg)))
    w_grid = np.geomspace(max(wT1 * 0.4, 0.025), 0.88 * max_om, 35)
    I_tot = emp_cdf(om, np.ones_like(om), w_grid, norm)
    # Linear Debye continuum CDF: I_D(w) = (w^2 / (8*pi*rho)) * (1/cT^2 + 1/cL^2)
    I_D_cont = (w_grid ** 2 / (8.0 * np.pi * rho)) * (1.0 / cT ** 2 + 1.0 / cL ** 2)
    # Discrete periodic-box linear Debye CDF
    I_D_disc = rd.discrete_phonon_cdf_2d(w_grid, L, N, cT, 0.0, cL, 0.0, nmax=45)
    # Nonlinear-dispersion continuum & discrete CDF using measured alpha_con
    aT = disp_fit[0]["alpha_con"]; aL = disp_fit[1]["alpha_con"]
    w_fine = np.linspace(0.0, w_grid[-1], 400)
    d_nl = rd.n_ph_nonlinear_2d(w_fine, cT, aT, cL, aL, rho=rho)
    I_nl_fine = np.cumsum(d_nl) * (w_fine[1] - w_fine[0])
    I_nl_cont = np.interp(w_grid, w_fine, I_nl_fine)
    I_nl_disc = rd.discrete_phonon_cdf_2d(w_grid, L, N, cT, aT, cL, aL, nmax=45)

    # Compare analytic O(w^4) term in I_D(w) - I_nl(w): B3/4 * w^4 = (1/(4*pi*rho))*(aT/cT^4 + aL/cL^4)*w^4
    B3_over_4 = (1.0 / (4.0 * np.pi * rho)) * (aT / cT ** 4 + aL / cL ** 4)
    # Fit effective slope d log(I_ex) / d log(w) - 1 on [wT1, 0.8*max_om]
    def eff_beta(I_ex):
        m = (w_grid >= 1.1 * wT1) & (w_grid <= 0.85 * max_om) & (I_ex > 1e-6)
        if m.sum() < 5:
            return np.nan
        slope = float(np.polyfit(np.log(w_grid[m]), np.log(I_ex[m]), 1)[0])
        return slope - 1.0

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
        for N in (16000, 4000):
            if f"N{N}_Tp{Tp}" in data:
                sub[f"N{N}_Tp{Tp}"] = dispersion_and_subtraction(data, disp_dir, Tp, N)
                break
    summary["wsf_collapse"] = wsf
    summary["subtraction"] = sub
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)

    # ===== FIGURE 1: Raw I(w)/w^5, WSF collapse, and beta(N) =====
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    colors_N = {500: "#1f77b4", 1000: "#ff7f0e", 4000: "#2ca02c", 16000: "#d62728", 32000: "#9467bd", 64000: "#111111"}
    Tp_show = "0.50"
    if Tp_str_ok := (Tp_show in wsf):
        ax = axes[0]
        for Ns, cv in sorted(wsf[Tp_show]["curves"].items(), key=lambda kv: int(kv[0])):
            w = np.array(cv["w"]); I = np.array(cv["I"])
            ax.loglog(w, I / (w ** 5), "-o", ms=3, color=colors_N.get(int(Ns), "gray"), label=f"N={Ns}")
        ax.set_xlabel(r"$\omega$")
        ax.set_ylabel(r"$I(\omega) / \omega^5$  (flat $\Leftrightarrow \beta=4$)")
        ax.set_title(rf"(a) Raw sub-$\omega_{{T1}}$ scaling ($T_p={Tp_show}$)")
        # reference slope for beta=3.5 -> I/w^5 ~ w^-0.5
        wr = np.array([0.08, 0.25])
        ax.loglog(wr, 0.12 * (wr / 0.1) ** (-0.5), "k--", lw=1.2, label=r"$\beta=3.5$ ($\omega^{-0.5}$)")
        ax.legend(frameon=False, ncol=2)

        ax = axes[1]
        for Ns, cv in sorted(wsf[Tp_show]["curves"].items(), key=lambda kv: int(kv[0])):
            N = int(Ns)
            x = np.array(cv["w"]) * np.sqrt(np.log(N))
            I = np.array(cv["I"])
            ax.loglog(x, I / (x ** 5), "-o", ms=3, color=colors_N.get(N, "gray"), label=f"N={N}")
        xr = np.array([0.2, 0.7])
        ax.loglog(xr, 1.5e-4 * (xr / 0.3) ** (-0.5), "k--", lw=1.2, label=r"$\beta=3.5$")
        ax.set_xlabel(r"$\omega \sqrt{\ln N}$")
        ax.set_ylabel(r"$I(\omega) / (\omega\sqrt{\ln N})^5$")
        ax.set_title(f"(b) WSF collapse (spread: {wsf[Tp_show]['spread_unscaled']:.3f}→{wsf[Tp_show]['spread_wsf_half']:.3f})")
        ax.legend(frameon=False, ncol=2)

    ax = axes[2]
    for Tp, mk, col in (("0.50", "o", "#d62728"), ("0.14", "s", "#1f77b4"), ("0.08", "^", "#2ca02c")):
        Ns, bs, lo, hi = [], [], [], []
        for N in (500, 1000, 4000, 16000, 32000, 64000):
            tag = f"N{N}_Tp{Tp}"
            if tag in summary["ensembles"]:
                f85 = summary["ensembles"][tag]["raw_sub_wT1"]["0.85wT1"]
                if f85["n"] >= 10 and np.isfinite(f85["beta"]):
                    Ns.append(N); bs.append(f85["beta"])
                    lo.append(f85["beta"] - f85["ci95"][0]); hi.append(f85["ci95"][1] - f85["beta"])
        if Ns:
            ax.errorbar(Ns, bs, yerr=[lo, hi], fmt=f"-{mk}", color=col, capsize=3, label=rf"$T_p={Tp}$")
    ax.axhline(4.0, color="k", ls="-", lw=1.0, alpha=0.7, label=r"$\beta=4.0$")
    ax.axhline(3.5, color="k", ls="--", lw=1.0, alpha=0.7, label=r"$\beta=3.5$")
    ax.set_xscale("log")
    ax.set_xlabel("N")
    ax.set_ylabel(r"$\hat{\beta}_{\rm MLE}$ ($\omega \leq 0.85\,\omega_{T1}$)")
    ax.set_title(r"(c) Sub-$\omega_{T1}$ exponent vs $N$ & $T_p$")
    ax.set_ylim(2.0, 9.0)
    ax.legend(frameon=False)
    fig.savefig(os.path.join(fig_dir, "fig1_raw_and_wsf_scaling.png"))
    plt.close(fig)

    # ===== FIGURE 2: Mixed-regime eigenvector-weighted D_Q(w) =====
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6))
    for ax, Tp in zip(axes, ("0.50", "0.14")):
        tag = f"N16000_Tp{Tp}" if f"N16000_Tp{Tp}" in data else f"N4000_Tp{Tp}"
        if tag not in data: continue
        d = data[tag]; sc = d["scalars"]
        N = int(round(sc[:, 0].mean())); n_cfg = int(d["n_cfg"][0])
        cT = float(sc[:, 17].mean()); cL = float(sc[:, 19].mean()); L = float(sc[:, 1].mean())
        wT1 = cT * 2.0 * np.pi / L; wL1 = cL * 2.0 * np.pi / L
        om = d["omegas"]; norm = n_cfg * (2 * N - 2)
        max_om = float(min(om[d["cfg_idx"] == c].max() for c in range(n_cfg)))
        wg = np.geomspace(max(0.06, om[om > 1e-4].min() * 1.1), 0.90 * max_om, 35)
        wcre, _ = fp.w_cr_excess(d)
        series = [
            ("raw all", np.ones_like(om), "gray", "-"),
            ("PR<0.02", (d["PR"] < 0.02).astype(float), "#9467bd", ":"),
            ("PR<0.05", (d["PR"] < 0.05).astype(float), "#8c564b", "--"),
            ("PR<0.10", (d["PR"] < 0.10).astype(float), "#e377c2", "-."),
            ("w_CR,exc", wcre, "#1f77b4", "-"),
            ("w_nonPW_band", d["w_nonPW_band"], "#ff7f0e", "-"),
            ("w_Aproj_d (raw dip)", d["w_Aproj_d"] if "w_Aproj_d" in d else np.zeros_like(om), "#d62728", "-"),
            ("w_Aproj_u (H^-1 dip)", d["w_Aproj"], "#2ca02c", "--"),
        ]
        if int(d["phm_n_cfg"][0]) > 0:
            pm = (d["cfg_idx"] < int(d["phm_n_cfg"][0]))
            norm_p = int(d["phm_n_cfg"][0]) * (2 * N - 2)
            Ic = emp_cdf(om[pm], d["w_PHM"][pm], wg, norm_p)
            ax.loglog(wg, np.maximum(Ic / wg ** 5, 1e-8), lw=2.0, color="#17becf", label="w_PHM_proj")
        for lbl, wt, col, ls in series:
            Ic = emp_cdf(om, wt, wg, norm)
            m = Ic > 0
            if m.sum() >= 3:
                ax.loglog(wg[m], Ic[m] / (wg[m] ** 5), ls=ls, lw=1.8 if lbl.startswith("w_") else 1.2, color=col, label=lbl)
        ax.axvline(wT1, color="k", ls=":", lw=1.1, label=r"$\omega_{T1}$")
        ax.axvline(wL1, color="k", ls="-.", lw=1.0, alpha=0.6, label=r"$\omega_{L1}$")
        ax.set_xlabel(r"$\omega$")
        ax.set_ylabel(r"$I_Q(\omega) / \omega^5$  (flat $\Leftrightarrow \beta=4$)")
        ax.set_title(rf"{tag}: original-eigenvector $I_Q(\omega)/\omega^5$")
        ax.legend(frameon=False, ncol=2, loc="best")
    fig.savefig(os.path.join(fig_dir, "fig2_mixed_weights_comparison.png"))
    plt.close(fig)

    # ===== FIGURE 3: Acoustic dispersion & subtraction =====
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.5))
    key_sub = "N4000_Tp0.50" if "N4000_Tp0.50" in sub else ("N16000_Tp0.50" if "N16000_Tp0.50" in sub else sorted(sub.keys())[0])
    sb = sub[key_sub]
    ax = axes[0]
    for pol, nm, col, mk in ((0, "T", "#1f77b4", "o"), (1, "L", "#d62728", "s")):
        pts = sb["disp_fit"][pol]["pts"]
        if pts:
            ks = np.array([p[0] for p in pts]); ws = np.array([p[1] for p in pts])
            ax.plot(ks, ws / ks, mk, color=col, label=f"{nm} S(k,ω) exact")
            kg = np.linspace(0, max(ks) * 1.05, 100)
            c_el = sb["disp_fit"][pol]["c_el"]; a_c = sb["disp_fit"][pol]["alpha_con"]
            ax.plot(kg, c_el * (1 - a_c * kg ** 2), "-", color=col, alpha=0.8, label=rf"{nm} fit ($\alpha={a_c:.3f}$)")
            ax.axhline(c_el, color=col, ls=":", alpha=0.5)
    ax.set_xlabel("k")
    ax.set_ylabel(r"$\omega(k) / k$")
    ax.set_title(f"(a) 2D phase velocity & dispersion ({key_sub})")
    ax.legend(frameon=False)

    ax = axes[1]
    wg = np.array(sb["w_grid"])
    for lbl, arr, col, ls in (
        ("Debye cont sub", sb["I_ex_deb_cont"], "#8c564b", "--"),
        ("Debye disc sub", sb["I_ex_deb_disc"], "#ff7f0e", ":"),
        ("NL-disp cont sub", sb["I_ex_nl_cont"], "#2ca02c", "-"),
        ("NL-disp disc sub", sb["I_ex_nl_disc"], "#d62728", "-"),
        ("w_CR,exc", sb["I_CR"], "#1f77b4", "-."),
        ("w_nonPW_band", sb["I_nPW"], "#9467bd", "-."),
    ):
        a = np.array(arr)
        m = (a > 0) & (wg >= 0.8 * sb["wT1"])
        if m.sum() >= 3:
            ax.loglog(wg[m], a[m] / wg[m] ** 5, ls=ls, lw=1.8, color=col, label=lbl)
    ax.axvline(sb["wT1"], color="k", ls=":", lw=1.0)
    ax.set_xlabel(r"$\omega$")
    ax.set_ylabel(r"$I_{\rm ex}(\omega) / \omega^5$")
    ax.set_title(f"(b) Linear Debye vs NL-dispersion sub ({key_sub})")
    ax.legend(frameon=False)
    fig.savefig(os.path.join(fig_dir, "fig3_dispersion_and_subtraction.png"))
    plt.close(fig)

    # ===== FIGURE 4: Bond-space operator A tail & EH shear-stability =====
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.5))
    ax = axes[0]
    for tag, col, ls in (("N1000_Tp0.50", "#1f77b4", ":"), ("N4000_Tp0.50", "#ff7f0e", "--"),
                         ("N16000_Tp0.50", "#d62728", "-"), ("N32000_Tp0.50", "#111111", "-"),
                         ("N16000_Tp0.14", "#2ca02c", "-"), ("N4000_Tp0.08", "#9467bd", "--")):
        if tag not in data: continue
        bl = data[tag]["blam"]
        n_cfg = int(data[tag]["n_cfg"][0])
        if len(bl) == 0: continue
        ls_sort = np.sort(bl)
        # Complementary count per config (scale-free N-normalized: count per particle!)
        N = int(round(data[tag]["scalars"][:, 0].mean()))
        ccdf = (np.arange(len(ls_sort), 0, -1)) / (n_cfg * N)
        # Restrict to safe region above median(min_cfg lambda_K)
        if len(bl) == n_cfg * 30:
            lmin = float(np.percentile(bl.reshape(n_cfg, 30).min(axis=1), 98))
        else:
            lmin = float(np.percentile(bl, 60))
        m = ls_sort >= lmin
        ax.loglog(ls_sort[m], ccdf[m], ls=ls, lw=1.7, color=col, label=tag)
    lr = np.array([1.2, 4.5])
    ax.loglog(lr, 8e-4 * (lr / 2.0) ** (-2.5), "k-", lw=1.1, alpha=0.7, label=r"$\lambda^{-2.5}$ ($\beta=4$)")
    ax.loglog(lr, 5e-4 * (lr / 2.0) ** (-2.25), "k--", lw=1.1, alpha=0.7, label=r"$\lambda^{-2.25}$ ($\beta=3.5$)")
    ax.set_xlabel(r"Bond-operator eigenvalue $\lambda$ of $\mathcal{A}$")
    ax.set_ylabel(r"$N(>\lambda) / (N N_{\rm cfg})$")
    ax.set_title(r"(a) Unpinned bond-space operator $\mathcal{A}$ tail")
    ax.legend(frameon=False, ncol=2)

    ax = axes[1]
    labels, b_fb, e_fb, b_eh, e_eh = [], [], [], [], []
    for N in (1000, 4000):
        for Tp in ("0.50", "0.14", "0.08"):
            t_fb = f"N{N}_Tp{Tp}"; t_eh = f"N{N}EH_Tp{Tp}"
            if t_fb in summary["ensembles"] and t_eh in summary["ensembles"]:
                r1 = summary["ensembles"][t_fb]["raw_sub_wT1"]["0.85wT1"]
                r2 = summary["ensembles"][t_eh]["raw_sub_wT1"]["0.85wT1"]
                labels.append(f"{N}\nTp={Tp}")
                b_fb.append(r1["beta"]); e_fb.append(r1["se_boot"])
                b_eh.append(r2["beta"]); e_eh.append(r2["se_boot"])
    if labels:
        xx = np.arange(len(labels))
        ax.errorbar(xx - 0.12, b_fb, yerr=e_fb, fmt="o", color="#1f77b4", capsize=4, label="Fixed-box IS")
        ax.errorbar(xx + 0.12, b_eh, yerr=e_eh, fmt="s", color="#d62728", capsize=4, label="EH shear-relaxed")
        ax.axhline(4.0, color="k", ls="-", lw=1.0, alpha=0.7)
        ax.axhline(3.5, color="k", ls="--", lw=1.0, alpha=0.7)
        ax.set_xticks(xx); ax.set_xticklabels(labels)
        ax.set_ylabel(r"$\hat{\beta}_{\rm MLE}$ ($\omega \leq 0.85\,\omega_{T1}$)")
        ax.set_title("(b) Fixed-box vs Extended-Hessian shear-relaxed")
        ax.legend(frameon=False)
    fig.savefig(os.path.join(fig_dir, "fig4_bond_operator_and_eh.png"))
    plt.close(fig)

    # ===== FIGURE 5: Master Forest Plot of beta across methods =====
    fig, ax = plt.subplots(figsize=(8.8, 5.8))
    rows = []
    for Tp in ("0.50", "0.14", "0.08"):
        tag = f"N16000_Tp{Tp}" if f"N16000_Tp{Tp}" in summary["ensembles"] else f"N4000_Tp{Tp}"
        if tag not in summary["ensembles"]: continue
        r = summary["ensembles"][tag]
        items = [
            (f"{tag} raw <.85wT1", r["raw_sub_wT1"]["0.85wT1"]),
            (f"{tag} PR<0.05 (mix)", r["weighted_fits"]["PR<0.05"]["mixed_band"] or r["weighted_fits"]["PR<0.05"]["upper"]),
            (f"{tag} w_CR_exc (mix)", r["weighted_fits"]["w_CR_exc"]["mixed_band"] or r["weighted_fits"]["w_CR_exc"]["upper"]),
            (f"{tag} w_nonPW (mix)", r["weighted_fits"]["w_nonPW_band"]["mixed_band"] or r["weighted_fits"]["w_nonPW_band"]["upper"]),
            (f"{tag} w_Aproj_d (mix)", r["weighted_fits"]["w_Aproj_d"]["mixed_band"] or r["weighted_fits"]["w_Aproj_d"]["upper"]),
            (f"{tag} w_Aproj_u (mix)", r["weighted_fits"]["w_Aproj"]["mixed_band"] or r["weighted_fits"]["w_Aproj"]["upper"]),
        ]
        if r["blam_fit"] and np.isfinite(r["blam_fit"]["beta"]):
            bf = r["blam_fit"]
            items.append((f"{tag} A_tail", dict(beta=bf["beta"], ci95=[bf["beta"] - 1.96 * bf["se_beta"], bf["beta"] + 1.96 * bf["se_beta"]])))
        if r.get("phm_fit") and np.isfinite(r["phm_fit"]["0.45"]["beta"]):
            pf = r["phm_fit"]["0.45"]
            items.append((f"{tag} PHM <.45", dict(beta=pf["beta"], ci95=[pf["beta"] - 1.96 * (pf["beta"] + 1) / np.sqrt(pf["n"]), pf["beta"] + 1.96 * (pf["beta"] + 1) / np.sqrt(pf["n"])])))
        for lbl, d_it in items:
            if d_it and np.isfinite(d_it["beta"]):
                rows.append((lbl, d_it["beta"], d_it["ci95"][0], d_it["ci95"][1], Tp))
    col_tp = {"0.50": "#d62728", "0.14": "#1f77b4", "0.08": "#2ca02c"}
    for i, (lbl, b, lo, hi, Tp) in enumerate(rows[::-1]):
        ax.errorbar([b], [i], xerr=[[max(0, b - lo)], [max(0, hi - b)]], fmt="o", color=col_tp[Tp], capsize=3)
    ax.axvline(4.0, color="k", ls="-", lw=1.2, label=r"$\beta = 4.0$")
    ax.axvline(3.5, color="k", ls="--", lw=1.2, label=r"$\beta = 3.5$")
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r[0] for r in rows[::-1]], fontsize=8)
    ax.set_xlabel(r"Estimated low-frequency exponent $\hat{\beta}$ (95% CI)")
    ax.set_title(r"PC-011571: Head-to-head $\hat{\beta}$ across methods & $T_p$ (unpinned 2D IPL-10)")
    ax.set_xlim(1.3, 6.4)
    ax.legend(frameon=False, loc="lower right")
    fig.savefig(os.path.join(fig_dir, "fig5_prep_and_beta_summary.png"))
    plt.close(fig)
    print(f"[figures saved] {fig_dir}")


if __name__ == "__main__":
    make_all(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4])
