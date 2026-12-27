#!/usr/bin/env python3
"""
Coupled Spin-Soltan-Bellman Compatibility Synthesis + Fixed-A Ridge + Convergence + Figure.
"""

import json
import math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from theorem1_variational_bounds import eps_isco_kerr, solve_unconstrained_ceiling, solve_budget_constrained_bellman
from bhmf_catalog_and_benchmarks import build_all_bhmfs, compute_bhmf_moments, pz_pq_moments
from discrete_spectrum_cw_audit import (
    load_ng15_kde_dataset, compute_chirp_mass_function, build_redshift_grid,
    compute_luminosity_function_dNdlog10h2, invert_compound_poisson_fft,
    eval_free_spectrum_likelihood, compute_cw_expected_detections,
)

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"


def run():
    with open(BASE_DIR / "bhmf_audit_results.json") as f:
        bhmf_res = json.load(f)
    with open(BASE_DIR / "discrete_cw_audit_results.json") as f:
        disc_res = json.load(f)

    spins = [-0.998, 0.0, 0.5, 0.7, 0.9]
    dp_tables, unc_tables = {}, {}
    for chi in spins:
        Rg, Bg, _, _, _ = solve_budget_constrained_bellman(chi, chi, R_max=6.0, n_R=800, n_x=400, n_alpha=61, tol=1e-9, n_iter=300)
        dp_tables[chi] = (Rg, Bg)
        unc_tables[chi] = solve_unconstrained_ceiling(chi, chi)

    u_agn_med = 4.81e5 / 9.0
    u_agn_hi = (4.81e5 + 1.24e5) / 9.0
    moms = pz_pq_moments()

    print("=== 1. COUPLED SPIN-SOLTAN-BELLMAN MAXIMUM AMPLITUDE ACROSS ALL LOCAL BHMFs ===")
    print(f"{'Model':22s} | {'rho_BH':>7s} | {'A1(eq,z0)':>9s} | {'A_unc(0)':>8s} | {'A_Solt(0)':>9s} | {'A_Solt(.5)':>10s} | {'A_Solt(.7)':>10s} | {'A_Solt_hi(0)':>12s} | {'f_post_max':>10s}")
    print("-" * 118)
    coupled_summary = {}
    for name in [
        "LM24_Comb+MM13", "LM24_Dyn+MM13", "LM24_SPS+MM13",
        "B13+MM13", "DS15+MM13", "Leja20+MM13",
        "B10+MM13_sig", "B10+KH13_sig", "SZ25_sig_Re",
        "B10+Shankar16_sig", "LM24+Shankar16_Mstar",
    ]:
        st = bhmf_res[name]["LM24_kernel"]
        rho = st["rho_BH"]
        A1_ref = st["A1_1yr"] / math.sqrt((moms["LM24"]["eta_mom"] / 0.25) * moms["LM24"]["z_mom"])
        A_unc_0 = A1_ref * math.sqrt(unc_tables[0.0]["B_inf"])
        row = {"rho_BH": rho, "A1_eq_z0": A1_ref, "A_unc_chi0": A_unc_0}
        for chi_lbl, chi_v, u_val in [
            ("Solt_chi0", 0.0, u_agn_med), ("Solt_chi05", 0.5, u_agn_med),
            ("Solt_chi07", 0.7, u_agn_med), ("Solt_chiM1", -0.998, u_agn_med),
            ("Solt_hi_chi0", 0.0, u_agn_hi), ("Solt_hi_chi07", 0.7, u_agn_hi),
        ]:
            eps_nt = float(eps_isco_kerr(chi_v))
            R_max = (u_val * (1.0 - eps_nt) / eps_nt) / rho
            B_val = 0.0 if R_max <= 1.0 else float(np.interp(R_max, dp_tables[chi_v][0], dp_tables[chi_v][1], right=unc_tables[chi_v]["B_inf"]))
            row[f"R_{chi_lbl}"], row[f"B_{chi_lbl}"], row[f"A_{chi_lbl}"] = R_max, B_val, A1_ref * math.sqrt(B_val)
        A1_real_chi0 = st["A1_1yr_chi0_GR"]
        row["f_post_max_unc_cnm90"] = (1.0 - (1.60e-15 / A_unc_0)**1.2) if A_unc_0 >= 1.60e-15 else None
        row["f_post_max_K1_cnm90"] = (1.0 - (1.60e-15 / A1_real_chi0)**1.2) if A1_real_chi0 >= 1.60e-15 else None
        coupled_summary[name] = row
        fmt = lambda v: f"{v*1e15:6.3f}" if v > 0 else " INFEAS"
        fp_s = f"{row['f_post_max_K1_cnm90']:.3f}" if row["f_post_max_K1_cnm90"] is not None else "  N/A"
        print(f"{name:22s} | {rho/1e5:5.2f}e5 | {A1_ref*1e15:9.3f} | {A_unc_0*1e15:8.3f} | {fmt(row['A_Solt_chi0']):>9s} | {fmt(row['A_Solt_chi05']):>10s} | {fmt(row['A_Solt_chi07']):>10s} | {fmt(row['A_Solt_hi_chi0']):>12s} | {fp_s:>10s}")

    print("\n=== 2. EXACT M_peak^GW EXCLUSION THRESHOLD AT FIXED A_1yr = 2.10e-15 ===")
    log10_M, bhmfs = build_all_bhmfs(n_M=1800, log10_M_min=5.0, log10_M_max=12.5)
    f_pure, Tobs, rho_pure, pdf_pure = load_ng15_kde_dataset("ng15_hd_pure")
    f_hd, _, rho_hd, pdf_hd = load_ng15_kde_dataset("ng15_hd")
    f_dmgp, _, rho_dmgp, pdf_dmgp = load_ng15_kde_dataset("ng15_hd_dmgp")
    cw_data = np.load(DATA_DIR / "ng15_cw_curves.npz")
    f_cw, h_ul_dmx = cw_data["f_cw_hz"], cw_data["h_ul_dmx"]
    vr_at_fcw = np.interp(np.log10(f_cw), np.log10(cw_data["f_vol_hz"]), cw_data["vol_ratio_cnm_dmx"],
                          left=cw_data["vol_ratio_cnm_dmx"][0], right=cw_data["vol_ratio_cnm_dmx"][-1])
    h_ul_cnm = h_ul_dmx * (vr_at_fcw**(-1.0 / 3.0))
    h_ul_cnm_reff = h_ul_cnm / 1.5
    z_lm, wz_lm, pz_lm, chi_lm = build_redshift_grid("LM24", n_z=120)
    log10_h2_grid = np.linspace(-46.0, -22.0, 1200)
    base_phi = bhmfs["B10+MM13_sig"]
    base_lMpk = compute_bhmf_moments(log10_M, base_phi, moms["LM24"]["z_mom"], moms["LM24"]["eta_mom"])["log10_Mpeak_GW"]

    A_target = 2.10e-15
    Mpk_scan = np.linspace(9.0, 11.4, 25)
    ridge_rows = []
    ref_dm14 = disc_res["ref_power_law"]["NG15_HD_DMGP_14f"]["max_logL"]
    ref_mp14 = disc_res["ref_power_law"]["NG15_HD_MPDP_14f"]["max_logL"]
    for lMpk in Mpk_scan:
        phi_s = np.interp(log10_M - (lMpk - base_lMpk), log10_M, base_phi, left=0.0, right=0.0)
        st_s = compute_bhmf_moments(log10_M, phi_s, moms["LM24"]["z_mom"], moms["LM24"]["eta_mom"])
        scale = (A_target / st_s["A1_1yr"])**2
        phi_norm = phi_s * scale
        rho_req = st_s["rho_BH"] * scale
        eps_r_k1 = u_agn_med / (rho_req / (1.0 - 0.04827) + u_agn_med)
        lMc, phiMc = compute_chirp_mass_function(log10_M, phi_norm, q_kernel="LM24", n_q=48)
        bin_pdfs = [
            invert_compound_poisson_fft(
                log10_h2_grid,
                compute_luminosity_function_dNdlog10h2(f_pure[k], Tobs, lMc, phiMc, z_lm, wz_lm, pz_lm, chi_lm, log10_h2_grid),
                n_fft=32768, max_x_factor=80.0
            )
            for k in range(14)
        ]
        ll_dm14 = eval_free_spectrum_likelihood(f_dmgp, Tobs, rho_dmgp, pdf_dmgp, bin_pdfs, n_bins=14)["logL_disc"] - ref_dm14
        ll_mp14 = eval_free_spectrum_likelihood(f_hd, Tobs, rho_hd, pdf_hd, bin_pdfs, n_bins=14)["logL_disc"] - ref_mp14
        cw_c = compute_cw_expected_detections(lMc, phiMc, z_lm, wz_lm, pz_lm, chi_lm, f_cw, h_ul_cnm)
        cw_r = compute_cw_expected_detections(lMc, phiMc, z_lm, wz_lm, pz_lm, chi_lm, f_cw, h_ul_cnm_reff)
        ridge_rows.append({
            "log10_Mpeak_GW": float(lMpk), "rho_BH": rho_req, "eps_r_K1": eps_r_k1,
            "med_over_mean_4nHz": math.sqrt(bin_pdfs[1]["y_med"]),
            "dLL_DM14": ll_dm14, "dLL_MP14": ll_mp14,
            "Ncw_CNM": cw_c["N_det_fid"], "Ncw_CNM_Reff": cw_r["N_det_fid"], "Ncw_CNM_zmax": cw_c["N_det_zmax"],
        })

    # Template-shape sensitivity check for K=1 thin-disk Soltan (chi=0) + DMGP-14f (dLL >= -2) window
    template_windows = {}
    eps_nt0 = float(eps_isco_kerr(0.0))
    for tname in ["B10+MM13_sig", "LM24_Comb+MM13", "B10+KH13_sig"]:
        t_phi = bhmfs[tname]
        t_lMpk0 = compute_bhmf_moments(log10_M, t_phi, moms["LM24"]["z_mom"], moms["LM24"]["eta_mom"])["log10_Mpeak_GW"]
        lM_lo, lM_hi, rho_lo, rho_hi = None, None, None, None
        for lMpk in np.linspace(9.6, 10.2, 61):
            phi_s = np.interp(log10_M - (lMpk - t_lMpk0), log10_M, t_phi, left=0.0, right=0.0)
            st_s = compute_bhmf_moments(log10_M, phi_s, moms["LM24"]["z_mom"], moms["LM24"]["eta_mom"])
            scale = (A_target / st_s["A1_1yr"])**2
            rho_req = st_s["rho_BH"] * scale
            eps_req = u_agn_med / (rho_req / (1.0 - 0.04827) + u_agn_med)
            if eps_req >= eps_nt0:
                lMc_t, phiMc_t = compute_chirp_mass_function(log10_M, phi_s * scale, q_kernel="LM24", n_q=32)
                bps_t = [invert_compound_poisson_fft(log10_h2_grid, compute_luminosity_function_dNdlog10h2(f_pure[k], Tobs, lMc_t, phiMc_t, z_lm, wz_lm, pz_lm, chi_lm, log10_h2_grid), n_fft=16384, max_x_factor=60.0) for k in range(14)]
                dll_t = eval_free_spectrum_likelihood(f_dmgp, Tobs, rho_dmgp, pdf_dmgp, bps_t, n_bins=14)["logL_disc"] - ref_dm14
                if dll_t >= -2.0:
                    if lM_lo is None:
                        lM_lo, rho_hi = float(lMpk), float(rho_req)
                    lM_hi, rho_lo = float(lMpk), float(rho_req)
        template_windows[tname] = {"log10_Mpk_min": lM_lo, "log10_Mpk_max": lM_hi, "rho_min": rho_lo, "rho_max": rho_hi}
        print(f"  K=1 chi=0 Soltan+DM14 window ({tname:15s}): log10 M_pk in [{lM_lo:.2f}, {lM_hi:.2f}], rho in [{rho_lo/1e5:.2f}, {rho_hi/1e5:.2f}]e5")

    print("\n=== 3. FREE-SPECTRUM LIKELIHOOD CONVERGENCE CHECK ===")
    for mname, kern in [("LM24_Comb+MM13", "LM24"), ("B10+MM13_sig", "SZQ24")]:
        lMc, phiMc = compute_chirp_mass_function(log10_M, bhmfs[mname], q_kernel=kern)
        zg, wz, pz, chig = build_redshift_grid(kern, n_z=120)
        for nfft, ymax in [(16384, 60.0), (32768, 60.0), (65536, 60.0), (65536, 120.0)]:
            bps = [invert_compound_poisson_fft(log10_h2_grid, compute_luminosity_function_dNdlog10h2(f_pure[k], Tobs, lMc, phiMc, zg, wz, pz, chig, log10_h2_grid), n_fft=nfft, max_x_factor=ymax) for k in range(14)]
            print(f"  {mname:16s} N_FFT={nfft:5d} Ymax={ymax:5.1f}: logL_HD5={eval_free_spectrum_likelihood(f_pure, Tobs, rho_pure, pdf_pure, bps, n_bins=5)['logL_disc']:.6f}, logL_DM14={eval_free_spectrum_likelihood(f_dmgp, Tobs, rho_dmgp, pdf_dmgp, bps, n_bins=14)['logL_disc']:.6f}")

    # 4-panel publication-grade summary figure
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 10.0), dpi=160)

    ax = axes[0, 0]
    R_plot = np.linspace(1.0, 2.2, 300)
    colors_s = {-0.998: "#1f77b4", 0.0: "#2ca02c", 0.5: "#ff7f0e", 0.7: "#d62728", 0.9: "#9467bd"}
    for chi in spins:
        ax.plot(R_plot, np.interp(R_plot, dp_tables[chi][0], dp_tables[chi][1]),
                label=rf"$\chi={chi:+.2g}$ ($B_\infty={unc_tables[chi]['B_inf']:.2f}$)", color=colors_s[chi], lw=2.0)
    ax.axhline(1.0 / (1.0 - 2.0**(-2.0 / 3.0)), color="k", ls="--", lw=1.3, label=r"SZQ24 zero-loss $B_\infty=2.702$")
    ax.scatter([1.0 / (1.0 - 0.04827)], [(1.0 - 0.04827)**(-5.0 / 3.0)], color="#2ca02c", s=60, zorder=5, label=r"$K=1$ equal-mass ($\chi=0$)")
    ax.set_xlabel(r"Progenitor-to-remnant mass ratio $R = M_{\rm init}/M_0$", fontsize=11)
    ax.set_ylabel(r"Maximal GWB boost $\mathcal{B}(R; \chi)$ in $h_c^2$", fontsize=11)
    ax.set_title("(a) Theorem 1C: Mass-Budget-Constrained Merger Ceiling", fontsize=11.5, fontweight="bold")
    ax.set_xlim(1.0, 2.2); ax.set_ylim(0.0, 4.8); ax.grid(alpha=0.3); ax.legend(fontsize=8.5, loc="lower right")

    ax = axes[0, 1]
    chi_pts = np.array(spins)
    for mname, col, mk in [("B10+MM13_sig", "#1f77b4", "o"), ("B10+KH13_sig", "#ff7f0e", "s"),
                           ("SZ25_sig_Re", "#9467bd", "^"), ("DS15+MM13", "#2ca02c", "D")]:
        st = bhmf_res[mname]["LM24_kernel"]
        A1_ref = st["A1_1yr"] / math.sqrt((moms["LM24"]["eta_mom"] / 0.25) * moms["LM24"]["z_mom"])
        a_m, a_h = [], []
        for cv in chi_pts:
            eps_nt = float(eps_isco_kerr(cv))
            Rm = (u_agn_med * (1.0 - eps_nt) / eps_nt) / st["rho_BH"]
            Rh = (u_agn_hi * (1.0 - eps_nt) / eps_nt) / st["rho_BH"]
            Bm = 0.0 if Rm <= 1.0 else float(np.interp(Rm, dp_tables[cv][0], dp_tables[cv][1], right=unc_tables[cv]["B_inf"]))
            Bh = 0.0 if Rh <= 1.0 else float(np.interp(Rh, dp_tables[cv][0], dp_tables[cv][1], right=unc_tables[cv]["B_inf"]))
            a_m.append(A1_ref * math.sqrt(Bm) * 1e15); a_h.append(A1_ref * math.sqrt(Bh) * 1e15)
        ax.plot(chi_pts, a_m, marker=mk, color=col, lw=2.0, label=f"{mname} (med QLF)")
        ax.plot(chi_pts, a_h, marker=mk, color=col, lw=1.2, ls=":", alpha=0.7)
    ax.axhspan(1.6, 2.7, color="gray", alpha=0.22, label=r"NG15 CNM 90% CI ($2.1^{+0.6}_{-0.5}$)")
    ax.axhline(2.1, color="k", ls="--", lw=1.2)
    ax.set_xlabel(r"Aligned SMBH spin $\chi$", fontsize=11)
    ax.set_ylabel(r"Max Soltan-consistent $A(1\,{\rm yr}^{-1})\;[10^{-15}]$", fontsize=11)
    ax.set_title("(b) Theorem 1D: Spin-Coupled Soltan-PTA Ceiling", fontsize=11.5, fontweight="bold")
    ax.set_xlim(-1.05, 0.95); ax.set_ylim(0.0, 3.2); ax.grid(alpha=0.3); ax.legend(fontsize=8.2, loc="upper right")

    ax = axes[1, 0]
    m2d = np.load(BASE_DIR / "joint_2d_map.npz")
    lR, lMpk = m2d["log10_Rrho_grid"], m2d["log10_Mpk_grid"]
    dLL = (m2d["grid_ll_dm14"] - m2d["grid_Ncw_cnm"]) - np.max(m2d["grid_ll_dm14"] - m2d["grid_Ncw_cnm"])
    ax.contourf(lMpk, lR, dLL, levels=[-12, -5.91, -3.00, -1.15, 0.0], colors=["#f0f0f0", "#c6dbef", "#6baed6", "#2171b5"], extend="min")
    ax.contour(lMpk, lR, dLL, levels=[-5.91, -3.00, -1.15], colors=["#666666", "#08519c", "#08306b"], linewidths=[1.0, 1.5, 1.8])
    ax.contour(lMpk, lR, m2d["grid_Ncw_cnm"], levels=[0.1, 1.0, 3.0], colors="red", linestyles=["--", "-.", "-"], linewidths=1.3)
    ax.axhline(math.log10(4.81e5 / 4.532e5), color="darkorange", ls="-", lw=1.6, label=r"Soltan $\epsilon_r=0.10$")
    ax.axhline(math.log10(8.81e5 / 4.532e5), color="darkorange", ls="--", lw=1.5, label=r"Soltan NT $\chi=0$ ($\epsilon_r=0.057$)")
    ax.axhline(math.log10(13.61e5 / 4.532e5), color="darkorange", ls=":", lw=1.4, label=r"Soltan NT $\chi=-1$ ($\epsilon_r=0.038$)")
    pts_plot = [
        ("LM24_Comb+MM13", "LM24", "o", "gold", (0.04, 0.03)),
        ("B13+MM13", "B13", "s", "lime", (0.05, 0.02)),
        ("DS15+MM13", "DS15", "^", "cyan", (-0.26, -0.05)),
        ("B10+MM13_sig", "B10+MM13", "D", "magenta", (0.05, 0.02)),
        ("B10+KH13_sig", "B10+KH13", "v", "white", (0.05, 0.02)),
        ("SZ25_sig_Re", "SZ25($\\sigma_{R_e}$)", "P", "black", (0.05, -0.02)),
    ]
    for kname, lbl, mk, col, (dx, dy) in pts_plot:
        st = bhmf_res[kname]["LM24_kernel"]
        y_val = math.log10(st["rho_BH"] / 4.532e5)
        x_val = st["log10_Mpeak_GW"]
        ax.scatter([x_val], [y_val], marker=mk, s=75, facecolor=col, edgecolor="k", zorder=6)
        ax.annotate(lbl, (x_val + dx, y_val + dy), fontsize=8, fontweight="bold", color="black")
    ax.set_xlabel(r"GW-weighted peak BH mass $\log_{10}(M_{\rm peak}^{\rm GW}/M_\odot)$", fontsize=11)
    ax.set_ylabel(r"Local mass density $\log_{10}(\rho_\bullet / 4.53\times 10^5\,M_\odot\,{\rm Mpc}^{-3})$", fontsize=11)
    ax.set_title("(c) Joint NG15-DMGP + CNM-CW + Soltan Compatibility", fontsize=11.5, fontweight="bold")
    ax.set_xlim(8.7, 11.1); ax.set_ylim(-0.4, 1.2); ax.legend(fontsize=7.8, loc="upper right")

    ax = axes[1, 1]
    lM_r = [r["log10_Mpeak_GW"] for r in ridge_rows]
    ax.plot(lM_r, [r["dLL_DM14"] for r in ridge_rows], color="#1f77b4", lw=2.2, label=r"Free-spec $\Delta\ln\mathcal{L}$ (NG15-DMGP 14f)")
    ax.plot(lM_r, [r["dLL_MP14"] for r in ridge_rows], color="#1f77b4", lw=1.6, ls="--", label=r"Free-spec $\Delta\ln\mathcal{L}$ (NG15-MPDP 14f)")
    ax.plot(lM_r, [-r["Ncw_CNM"] for r in ridge_rows], color="#d62728", lw=2.0, label=r"CW $\ln P(0) = -\bar{N}_{\rm cw}$ (CNM all-sky)")
    ax.plot(lM_r, [-r["Ncw_CNM_Reff"] for r in ridge_rows], color="#d62728", lw=1.5, ls=":", label=r"CW $\ln P(0)$ (CNM $R_{\rm eff}$)")
    ax.axhline(-2.0, color="gray", ls="--", lw=1.0, label=r"$2\sigma$ single-param ($\Delta\ln\mathcal{L}=-2$)")
    ax.axvline(9.36, color="gold", lw=2.0, ls="-.", label=r"LM24 ($M_{\rm peak}^{\rm GW}=10^{9.36}M_\odot$)")
    ax.axvline(10.48, color="purple", lw=1.6, ls=":", label=r"SZQ24 ($3\times10^{10}M_\odot$)")
    ax.set_xlabel(r"$\log_{10}(M_{\rm peak}^{\rm GW}/M_\odot)$ at fixed $A_{1\,{\rm yr}}=2.1\times 10^{-15}$", fontsize=11)
    ax.set_ylabel(r"Log-likelihood penalty $\Delta\ln\mathcal{L}$", fontsize=11)
    ax.set_title("(d) Discreteness vs CNM-CW Penalty along $A=2.1\\times 10^{-15}$", fontsize=11.5, fontweight="bold")
    ax.set_xlim(9.0, 11.4); ax.set_ylim(-8.5, 0.5); ax.grid(alpha=0.3); ax.legend(fontsize=7.8, loc="lower left")

    plt.tight_layout()
    plt.savefig(BASE_DIR / "pc003179_summary.png", dpi=160)
    out = {"coupled_summary": coupled_summary, "fixed_A_ridge": ridge_rows, "template_windows": template_windows}
    with open(BASE_DIR / "coupled_synthesis_results.json", "w") as f:
        json.dump(out, f, indent=2)
    return out


if __name__ == "__main__":
    run()
