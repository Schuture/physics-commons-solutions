"""
Generate numerical convergence tables, analytical Theorem 1 verification,
and summary figures for PC-003387.
"""
from __future__ import annotations
import os
import sys
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
import thrust_core as tc

FIG_DIR = os.path.join(_HERE, "figs")
os.makedirs(FIG_DIR, exist_ok=True)


def convergence_tables():
    fo = tc.FixedOrderThrust()
    a118 = 0.1180 / tc.PI
    out = {}

    # 1. Hankel contour convergence (n_quad, k_slope, t_max, c_x) + mpmath reference!
    tau_pts = [0.03, 0.10, 0.25, 0.32]
    ref_inv = tc.HankelInverter(n_quad=512, k_slope=1.0, t_max=80.0, c_x=1.5)
    configs = [
        ("n=32, k=1, tmax=40", dict(n_quad=32, k_slope=1.0, t_max=40.0, c_x=1.5)),
        ("n=64, k=1, tmax=40", dict(n_quad=64, k_slope=1.0, t_max=40.0, c_x=1.5)),
        ("n=128, k=1, tmax=40 (default)", dict(n_quad=128, k_slope=1.0, t_max=40.0, c_x=1.5)),
        ("n=256, k=1, tmax=60", dict(n_quad=256, k_slope=1.0, t_max=60.0, c_x=1.5)),
        ("n=128, k=0.5, tmax=40", dict(n_quad=128, k_slope=0.5, t_max=40.0, c_x=1.5)),
        ("n=128, k=2.0, tmax=40", dict(n_quad=128, k_slope=2.0, t_max=40.0, c_x=1.5)),
        ("n=128, k=1, tmax=40, cx=2.5", dict(n_quad=128, k_slope=1.0, t_max=40.0, c_x=2.5)),
    ]
    refs = {t: ref_inv.cum_and_diff(t, a118, 3) for t in tau_pts}
    hankel_rows = []
    for name, kw in configs:
        inv = tc.HankelInverter(**kw)
        max_rel_c, max_rel_d = 0.0, 0.0
        for t in tau_pts:
            c, d = inv.cum_and_diff(t, a118, 3)
            max_rel_c = max(max_rel_c, abs(c - refs[t][0]) / abs(refs[t][0]))
            max_rel_d = max(max_rel_d, abs(d - refs[t][1]) / abs(refs[t][1]))
        hankel_rows.append({"config": name, "max_rel_cum": max_rel_c, "max_rel_diff": max_rel_d})
    out["hankel_convergence"] = hankel_rows

    # 2. High-precision mpmath cross-check at NLL (tau=0.05, 0.25)
    mp.mp.dps = 40
    mp_rows = []
    def g1_mp(lam):
        return -(mp.mpf(4)/3 / ((33-10)/mp.mpf(12))) * ((1-2*lam)*mp.log(1-2*lam) - 2*(1-lam)*mp.log(1-lam))
    inv_def = tc.HankelInverter(n_quad=128, k_slope=1.0, t_max=40.0, c_x=1.5)
    for t in [0.05, 0.25]:
        # Compute pure LL cumulative via mpmath.quad along Hankel contour
        b0 = mp.mpf(23) / 12
        a_mp = mp.mpf("0.118") / mp.pi
        c_n = mp.mpf("1.5") / mp.mpf(str(t))
        def integrand_mp(u):
            N = c_n + (-1 + mp.j) * (u / mp.mpf(str(t)))
            lam = a_mp * b0 * mp.log(N)
            val = mp.exp(N * mp.mpf(str(t)) + g1_mp(lam) / (a_mp * b0)) * (-1 + mp.j) / (N * mp.mpf(str(t)))
            return val.imag / mp.pi
        ll_mp = float(mp.quad(integrand_mp, [0, 3, 12, 40]))
        # Compare with numpy Hankel at same LL formula
        N, dN = inv_def._safe_c_and_N(t, a118, N0=0.0)
        lam = a118 * tc.BETA0 * np.log(N)
        expo = N * t + tc._g1(lam) / (a118 * tc.BETA0)
        mask = expo.real > -700
        ll_np = float((1.0 / tc.PI) * np.sum(inv_def.w * np.where(mask, np.exp(np.where(mask, expo, -700)) * dN / N, 0.0).imag))
        mp_rows.append({"tau": t, "LL_mpmath": ll_mp, "LL_numpy": ll_np, "rel_diff": abs(ll_np - ll_mp) / abs(ll_mp)})
    out["mpmath_LL_check"] = mp_rows

    # 3. Direct-space finite-difference derivative step convergence
    fd_rows = []
    tau_fd = np.array([0.05, 0.15, 0.25, 0.32])
    ref_fd = tc.compute_matched_spectrum(tau_fd, fo, 3, as_Q=0.118, space="direct", matching="additive",
                                         switchoff="modlog", p=2, tau_max=tc.TAU_3, d_tau_fd=1e-6)["diff"]
    for h in [1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5]:
        cur = tc.compute_matched_spectrum(tau_fd, fo, 3, as_Q=0.118, space="direct", matching="additive",
                                          switchoff="modlog", p=2, tau_max=tc.TAU_3, d_tau_fd=h)["diff"]
        fd_rows.append({"d_tau_fd": h, "max_rel_diff": float(np.max(np.abs(cur - ref_fd) / np.abs(ref_fd)))})
    out["fd_step_convergence"] = fd_rows

    # 4. Raw Weinzierl PCHIP vs smooth f_3 polynomial at NNLO (d sigma_NNLO / d tau) on tau in [0.155, 0.325]
    t_chk = np.array([0.155, 0.165, 0.205, 0.255, 0.285, 0.295, 0.305, 0.315, 0.325])
    d_sm = fo.diff_FO(t_chk, 3, 0.118, use_raw_pchip=False)
    d_rw = fo.diff_FO(t_chk, 3, 0.118, use_raw_pchip=True)
    out["f3_smooth_vs_raw_max_rel"] = float(np.max(np.abs(d_sm - d_rw) / np.abs(d_sm)))
    out["f3_smooth_vs_raw_table"] = [
        {"tau": float(t), "smooth": float(s), "raw_pchip": float(r), "rel_diff": float((r - s) / s)}
        for t, s, r in zip(t_chk, d_sm, d_rw)
    ]

    # 5. Analytic Theorem 1 check: numerical scaling of p=1,2,3,4 differential residual at alpha_s = 0.02!
    # For N3LL+NNLO additive matching, Sigma_match - Sigma_unmod ~ O(b^4 * tau^p * L^7)
    # and d(Sigma_match - Sigma_unmod)/dtau ~ O(b^4 * tau^{p-1} * (p*L - 7)*L^6)!
    thm_rows = []
    a_t = 0.02
    ts = np.array([3e-3, 1e-2, 3e-2])
    L_t = np.log(1.0 / ts)
    ref_t = tc.compute_matched_spectrum(ts, fo, 3, as_Q=a_t, space="direct", matching="additive",
                                        switchoff="unmodified", tau_max=None)
    for p in [1, 2, 3, 4]:
        cur = tc.compute_matched_spectrum(ts, fo, 3, as_Q=a_t, space="direct", matching="additive",
                                          switchoff="modlog", p=p, tau_max=tc.TAU_3)
        dc = np.abs(cur["cum"] - ref_t["cum"])
        dd = np.abs(cur["diff"] - ref_t["diff"])
        p_cum = float(np.log(dc[2] / dc[0]) / np.log(ts[2] / ts[0]))
        p_diff = float(np.log(dd[2] / dd[0]) / np.log(ts[2] / ts[0]))
        pred_c = (ts**p) * (L_t**7)
        thm_rows.append({
            "p": p,
            "cum_slope_loglog": p_cum,
            "diff_slope_loglog": p_diff,
            "pred_cum_slope_with_L7": float(np.log(pred_c[2] / pred_c[0]) / np.log(ts[2] / ts[0])),
            "expected_cum_p": p,
            "expected_diff_p_minus_1": p - 1,
            "d_cum_3e3": float(dc[0]),
            "d_diff_3e3": float(dd[0]),
            "d_diff_rel_3e3": float(dd[0] / abs(ref_t["diff"][0])),
        })
    out["theorem1_scaling_n3ll"] = thm_rows

    # 6. Exact total cross-section / unitarity check at tau_max = 1/3, 0.42265, 0.445
    unit_rows = []
    for label, kw in [
        ("dirD_add_p2_tm0.333", dict(space="direct", matching="additive", switchoff="modlog", p=2, tau_max=tc.TAU_3)),
        ("dirD_logR_p2_tm0.333", dict(space="direct", matching="logR", switchoff="modlog", p=2, tau_max=tc.TAU_3)),
        ("dirD_mult_p2_tm0.333", dict(space="direct", matching="mult", switchoff="modlog", p=2, tau_max=tc.TAU_3)),
        ("dirD_add_vB_p2_tm0.400", dict(space="direct", matching="additive", switchoff="vanbeekveld", p=2, tau_max=0.40)),
        ("lap_add_p1_tm0.333", dict(space="laplace", matching="additive", switchoff="modlog", p=1, tau_max=tc.TAU_3)),
        ("lap_add_mpomega_tb0.333", dict(space="laplace", matching="additive", switchoff="mp_omega", p=0, tau_max=tc.TAU_3)),
        ("scet_add_t20.25_ts0.400", dict(space="scet", matching="additive", switchoff="scet_profile", t2=0.25, t_s=0.40, r_s=2.0)),
    ]:
        r = tc.compute_matched_spectrum(np.array([tc.TAU_3, tc.TAU_4, 0.445]), fo, 3, as_Q=0.118, inv=inv_def, **kw)
        unit_rows.append({"label": label, "cum_0333": float(r["cum"][0]), "cum_0423": float(r["cum"][1]), "cum_0445": float(r["cum"][2])})
    out["unitarity_check"] = unit_rows

    # 7. Exact bin-averaging vs midpoint check on Weinzierl LO/NLO/NNLO (safe lower bound for bin 0.005)
    bin_rows = []
    for tau_c in [0.015, 0.055, 0.155, 0.255, 0.305, 0.325]:
        lo, hi = tau_c - 0.005, tau_c + 0.005
        from scipy.integrate import quad
        avg1 = quad(lambda t: tc.dAbar_analytic(t), lo, hi, epsabs=1e-10, limit=150)[0] / 0.01
        mid1 = float(tc.dAbar_analytic(tau_c))
        avg2 = quad(lambda t: float(fo.d_coeffs(t)[1]), lo, hi, epsabs=1e-8, limit=150)[0] / 0.01
        mid2 = float(fo.d_coeffs(tau_c)[1])
        bin_rows.append({"tau": tau_c, "LO_rel": (mid1 - avg1) / avg1, "NLO_rel": (mid2 - avg2) / avg2})
    out["bin_avg_vs_midpoint"] = bin_rows

    # 8. Diagnostic: why "stays above NNLO by a nearly constant factor" (2603.06091 / PC-003387 statement!)
    t_diag = np.array([0.205, 0.255, 0.285, 0.305, 0.315, 0.325])
    diag_rows = []
    for ord_ in [1, 2, 3]:
        r_un = tc.compute_matched_spectrum(t_diag, fo, ord_, as_Q=0.118, space="direct", matching="additive", switchoff="unmodified", tau_max=None)
        r_nf = tc.compute_matched_spectrum(t_diag, fo, ord_, as_Q=0.118, space="direct", matching="additive", switchoff="modlog_noforce", p=2, tau_max=tc.TAU_3)
        r_lu = tc.compute_matched_spectrum(t_diag, fo, ord_, as_Q=0.118, space="laplace", matching="additive", switchoff="unmodified", tau_max=None, inv=inv_def)
        r_m2 = tc.compute_matched_spectrum(t_diag, fo, ord_, as_Q=0.118, space="direct", matching="additive", switchoff="modlog", p=2, tau_max=tc.TAU_3)
        r_sc = tc.compute_matched_spectrum(t_diag, fo, ord_, as_Q=0.118, space="scet", matching="additive", switchoff="scet_profile", t2=0.25, t_s=0.40, r_s=2.0)
        for i, tt in enumerate(t_diag):
            f0 = r_un["diff_FO"][i]
            diag_rows.append({
                "order": ord_, "tau": float(tt),
                "dir_unmod_R": float(r_un["diff"][i] / f0),
                "dir_noforce_p2_R": float(r_nf["diff"][i] / f0),
                "lap_unmod_R": float(r_lu["diff"][i] / f0),
                "dir_modlog_p2_tm333_R": float(r_m2["diff"][i] / f0),
                "scet_t2_025_ts_040_R": float(r_sc["diff"][i] / f0),
            })
    out["endpoint_offset_diagnostic"] = diag_rows

    # 9. Verify fixes from independent audit: CubicSpline vs 222-pt grid, vB continuity,
    #    Gaussian fine grid refinement, and SCET multi-Q spline vs exact Q!
    from scipy.interpolate import CubicSpline
    t28 = np.array([
        0.003, 0.006, 0.010, 0.015, 0.020, 0.030, 0.040, 0.050, 0.060, 0.070,
        0.080, 0.090, 0.100, 0.110, 0.120, 0.140, 0.160, 0.180, 0.200, 0.220,
        0.240, 0.260, 0.280, 0.300, 0.320, 0.350, 0.400, 0.445,
    ])
    t_fine_chk = np.linspace(0.05, 0.32, 222)
    c28 = tc.compute_matched_spectrum(t28, fo, 3, as_Q=0.118, space="direct", matching="additive",
                                      switchoff="modlog", p=2, tau_max=tc.TAU_3)["cum"]
    cf = tc.compute_matched_spectrum(t_fine_chk, fo, 3, as_Q=0.118, space="direct", matching="additive",
                                     switchoff="modlog", p=2, tau_max=tc.TAU_3)["cum"]
    cs28 = CubicSpline(t28, c28)(t_fine_chk)
    lin28 = np.interp(t_fine_chk, t28, c28)
    out["tau_spline_vs_222pt"] = {
        "CubicSpline_max_abs_err": float(np.max(np.abs(cs28 - cf))),
        "linear_np_interp_max_abs_err": float(np.max(np.abs(lin28 - cf))),
    }
    vb_chk = []
    for tm in [0.25, 0.40]:
        for m in ["additive", "mult", "logR"]:
            rr = tc.compute_matched_spectrum(np.array([tm - 1e-5, tm + 1e-5]), fo, 3, as_Q=0.118,
                                             space="direct", matching=m, switchoff="vanbeekveld", p=2, tau_max=tm)
            vb_chk.append({"tau_M": tm, "matching": m, "jump_cum": float(rr["cum"][1] - rr["cum"][0])})
    out["vanbeekveld_continuity_check"] = vb_chk

    # Gaussian grid check (320 vs 640 fine points for delta=0.009, sigma=0.005)
    from scipy.special import erf
    def _g_test(n_pts):
        tf = np.linspace(0.003, 0.22, n_pts)
        dS = np.diff(CubicSpline(t28, c28)(tf))
        tmid = 0.5 * (tf[:-1] + tf[1:])
        inv_s = 1.0 / (np.sqrt(2.0) * 0.005)
        tlo_g = np.arange(0.02, 0.14, 0.01)
        thi_g = tlo_g + 0.01
        clo = 0.5 * np.sum(dS[None, :] * (1.0 + erf((tlo_g[:, None] - tmid[None, :] - 0.009) * inv_s)), axis=1)
        chi = 0.5 * np.sum(dS[None, :] * (1.0 + erf((thi_g[:, None] - tmid[None, :] - 0.009) * inv_s)), axis=1)
        return (chi - clo) / 0.01
    g320, g640 = _g_test(320), _g_test(640)
    out["gaussian_grid_check"] = {"max_rel_320_vs_640": float(np.max(np.abs(g320 - g640) / np.abs(g640)))}

    # SCET multi-Q exactness check (Q=41.4, 91.2, 206.2 at tau=0.15, 0.25)
    mq_rows = []
    for qv in [41.4, 91.2, 206.2]:
        aq = tc.alpha_s_run(qv, mu0=tc.MZ, as0=0.118, nloops=4)
        c_q = tc.compute_matched_spectrum(np.array([0.15, 0.25]), fo, 3, as_Q=aq, space="scet",
                                          matching="additive", switchoff="scet_profile", t2=0.25, t_s=0.40, r_s=2.0, Q=qv)["cum"]
        c_mz = tc.compute_matched_spectrum(np.array([0.15, 0.25]), fo, 3, as_Q=aq, space="scet",
                                           matching="additive", switchoff="scet_profile", t2=0.25, t_s=0.40, r_s=2.0, Q=tc.MZ)["cum"]
        mq_rows.append({"Q": qv, "as_Q": float(aq), "cum_015_exactQ": float(c_q[0]),
                        "cum_015_wrongMZ": float(c_mz[0]), "diff_015": float(c_q[0] - c_mz[0]),
                        "cum_025_exactQ": float(c_q[1]), "diff_025": float(c_q[1] - c_mz[1])})
    out["scet_multiQ_check"] = mq_rows

    with open(os.path.join(_HERE, "data", "diagnostics.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("Saved submission/PC-003387/data/diagnostics.json")
    print("  Hankel max rel diff (n=128 vs 512):", hankel_rows[2]["max_rel_diff"])
    print("  mpmath LL check:", [(r["tau"], f"{r['rel_diff']:.2e}") for r in mp_rows])
    print("  f3 smooth vs raw max rel diff (tau in [0.155, 0.325]):", f"{out['f3_smooth_vs_raw_max_rel']:.4f}")
    print("  Theorem 1 N3LL slopes (p, cum_slope, pred_with_L7, diff_slope):")
    for r in thm_rows:
        print(f"    p={r['p']}: cum={r['cum_slope_loglog']:.3f} (pred {r['pred_cum_slope_with_L7']:.3f}, exp {r['expected_cum_p']}), "
              f"diff={r['diff_slope_loglog']:.3f} (exp {r['expected_diff_p_minus_1']}), "
              f"d_diff_rel(3e-3)={r['d_diff_rel_3e3']:.2e}")


def make_figures():
    bands = pd.read_csv(os.path.join(_HERE, "data", "fo_bands.csv"))
    scan = pd.read_csv(os.path.join(_HERE, "data", "scan_results.csv"))
    npz = np.load(os.path.join(_HERE, "data", "scan_spectra_n3ll.npz"))
    fits_p = os.path.join(_HERE, "data", "fit_results.csv")
    fits = pd.read_csv(fits_p) if os.path.exists(fits_p) else None

    # Figure 1: Endpoint ratio R(tau) = (dsigma_match/dtau) / (dsigma_NNLO/dtau) at N^3LL+NNLO
    fig, ax = plt.subplots(figsize=(8.2, 5.2))
    tau = npz["tau"]
    b3 = bands[bands.order == 3].sort_values("tau")
    ax.fill_between(b3["tau"], b3["fo_lo"] / b3["fo_c"], b3["fo_hi"] / b3["fo_c"],
                    color="lightgray", alpha=0.75, label=r"NNLO $\mu_R \in [Q/2, 2Q]$ band")
    ax.axhline(1.0, color="black", lw=0.8, ls="--")
    curves = [
        ("dirD_additive_unmod", "Direct add. unmodified", "#d62728", "-", 1.8),
        ("dirD_additive_noforce_p2", "Direct add. no-zero-force (p=2)", "#ff7f0e", "--", 1.7),
        ("lap_additive_unmod", "Laplace add. unmodified (N0=0)", "#9467bd", "-.", 1.7),
        ("dirD_additive_modlog_p2_tm0.333", r"Direct add. modlog (p=2, $\tau_{\max}=1/3$)", "#1f77b4", "-", 2.0),
        ("dirD_logR_modlog_p2_tm0.333", r"Direct log-R modlog (p=2, $\tau_{\max}=1/3$)", "#2ca02c", "--", 1.8),
        ("dirD_additive_vB_p2_tm0.400", r"Direct add. van Beekveld (p=2, $\mu_M/Q=0.40$)", "#17becf", ":", 2.0),
        ("lap_additive_mpomega_tb0.333", r"Laplace add. MP-$\omega$ ($\tau_b=1/3$)", "#8c564b", "-", 1.7),
        ("scet_additive_rs2_t20.25_ts0.400", r"SCET profile ($t_2=0.25, t_s=0.40$)", "#e377c2", "--", 1.9),
    ]
    for key, lbl, col, ls, lw in curves:
        k = key + "__R"
        if k in npz:
            ax.plot(tau, npz[k], color=col, ls=ls, lw=lw, label=lbl)
    ax.axvline(tc.TAU_3, color="k", lw=0.7, ls=":")
    ax.text(tc.TAU_3 - 0.004, 1.37, r"$\tau=1/3$", ha="right", fontsize=8.5)
    ax.set_xlim(0.08, 0.332)
    ax.set_ylim(0.55, 1.42)
    ax.set_xlabel(r"$\tau = 1 - T$")
    ax.set_ylabel(r"$R(\tau) = (d\sigma_{\mathrm{matched}}/d\tau) \,/\, (d\sigma_{\mathrm{NNLO}}(\mu_R=Q)/d\tau)$")
    ax.set_title(r"N$^3$LL+NNLO Matched Thrust Spectra Relative to NNLO ($Q=m_Z, \alpha_s(m_Z)=0.1180$)")
    ax.legend(fontsize=7.6, loc="upper left", ncol=2, frameon=True, framealpha=0.9)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_endpoint_ratios_n3ll.png"), dpi=160)
    plt.close(fig)

    # Figure 2: Pass/Fail phase map (tau_enter vs p, tau_max) for Direct modlog across 3 orders
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3), sharey=True)
    for ax, ord_, title in zip(axes, [1, 2, 3], ["NLL+LO", "NNLL+NLO", r"N$^3$LL+NNLO"]):
        sub = scan[(scan.order == ord_) & (scan.space == "direct") & (scan.variant == "D")
                   & (scan.switchoff == "modlog") & (scan.matching == "additive")
                   & (scan.sub_modlog == True) & (scan.xL == 1.0)]
        piv = sub.pivot(index="p", columns="tau_max", values="R_0325")
        piv_pass = sub.pivot(index="p", columns="tau_max", values="T2_pass_fixed")
        im = ax.imshow(piv.values, aspect="auto", origin="lower", cmap="coolwarm", vmin=0.75, vmax=1.25)
        ax.set_xticks(range(len(piv.columns)))
        ax.set_xticklabels([f"{c:.2f}" for c in piv.columns], rotation=40, fontsize=8)
        ax.set_yticks(range(len(piv.index)))
        ax.set_yticklabels([f"p={i}" for i in piv.index], fontsize=9)
        ax.set_xlabel(r"$\tau_{\max}$")
        ax.set_title(f"{title}: $R(0.325)$ (Direct add.)")
        for iy in range(len(piv.index)):
            for ix in range(len(piv.columns)):
                val = piv.values[iy, ix]
                ok = bool(piv_pass.values[iy, ix])
                txt = f"{val:.2f}\n{'OK' if ok else 'X'}"
                ax.text(ix, iy, txt, ha="center", va="center", fontsize=6.8,
                        fontweight=("bold" if ok else "normal"),
                        color=("black" if 0.85 < val < 1.15 else "white"))
    fig.subplots_adjust(left=0.06, right=0.89, bottom=0.18, top=0.84, wspace=0.10)
    cbar_ax = fig.add_axes([0.905, 0.18, 0.018, 0.66])
    fig.colorbar(im, cax=cbar_ax, label=r"$R(\tau=0.325)$")
    fig.suptitle(r"Endpoint Convergence Map: Direct-Space Additive Modified-Log Matching", y=0.96)
    fig.savefig(os.path.join(FIG_DIR, "fig2_phase_map_direct_add.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)

    # Figure 3: Surviving alpha_s(m_Z) distributions across passing prescriptions
    if fits is not None and len(fits) > 0:
        fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.5), sharey=True)
        w_cols = [("W2phys_as", r"W2 (phys. branch): $[0.10, 0.32]$ ($\Omega_1 \leq 0.45$)"),
                  ("W3_as", r"W3: $[6/Q, 0.15]$ ($\alpha_s, \Omega_1$)"),
                  ("W4_as", r"W4: $[6/Q, 0.32]$ ($\alpha_s, \Omega_1$)")]
        for ax, (col, wtitle) in zip(axes, w_cols):
            for ord_, offset, color, name in [(1, -0.22, "#7f7f7f", "NLL+LO"),
                                              (2, 0.0, "#1f77b4", "NNLL+NLO"),
                                              (3, 0.22, "#d62728", r"N$^3$LL+NNLO")]:
                p_sub = fits[(fits.order == ord_) & (fits.PASS_BOTH_NLP == True)]
                f_sub = fits[(fits.order == ord_) & (fits.T2_pass_fixed == False)]
                if len(p_sub):
                    y_pos = np.full(len(p_sub), ord_ + offset) + np.random.RandomState(42).uniform(-0.08, 0.08, len(p_sub))
                    ax.scatter(p_sub[col], y_pos, s=22, alpha=0.8, color=color, label=f"{name} pass (n={len(p_sub)})")
                    ax.plot([p_sub[col].min(), p_sub[col].max()], [ord_ + offset, ord_ + offset], color=color, lw=2.2)
                if len(f_sub):
                    ax.scatter(f_sub[col], np.full(len(f_sub), ord_ + offset + 0.12), s=18, marker="x", alpha=0.45, color="black")
            ax.axvline(0.1180, color="green", ls="--", lw=1.0, label=r"PDG $\approx 0.1180$" if col == "W2phys_as" else None)
            ax.set_xlabel(r"Fitted $\alpha_s(m_Z)$")
            ax.set_title(wtitle)
            ax.set_yticks([1, 2, 3])
            ax.set_yticklabels(["NLL+LO", "NNLL+NLO", r"N$^3$LL+NNLO"])
            ax.grid(alpha=0.25)
        axes[0].legend(fontsize=7.2, loc="lower left")
        fig.suptitle(r"Surviving $\alpha_s(m_Z)$ Spread: Passing Prescriptions (dots + bars) vs. Failing T2 (x)")
        fig.tight_layout()
        fig.savefig(os.path.join(FIG_DIR, "fig3_alphas_surviving_spread.png"), dpi=160)
        plt.close(fig)

    print(f"Saved figures to {FIG_DIR}")


if __name__ == "__main__":
    convergence_tables()
    make_figures()
