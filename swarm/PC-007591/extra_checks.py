#!/usr/bin/env python3
"""Targeted follow-up verification & robustness checks for PC-007591.

Runs strictly on 1 CPU core (<3 GB RAM). Writes extra_checks.json.
Checks:
  1. Direct 27-pt ACT+Planck DR6 C_L^{kk} multipole-dependent ratio R(L; Om, gamma)
     vs single scalar A_L^eff scaling (both a=1 and a_star=0.01 normalizations).
  2. Sensitivity of A_L^eff and 7D MCMC gamma to ell_eff in {50, 150, 500} and
     BBKS vs Eisenstein-Hu (1998) transfer function.
  3. Per-redshift exact RK45 GR ODE vs gamma=0.55 Linder approximation table.
  4. Per-point chi2 decomposition of NHW23/ACT 20-pt f*sigma_8 compilation at GR
     and gamma=0.63, plus 2M++ internal beta discrepancy.
  5. Binned P-ACT-LB chi2_CMB / chi2_lens / chi2_BAO diagnostic (if LAMBDA
     chain is present in cache; otherwise skipped cleanly).
  6. KiDS-Legacy Nz_covariance.txt photo-z shift MC sensitivity (20 draws).
  7. Savage-Dickey KDE bandwidth sensitivity (0.5x, 1.0x, 2.0x Silverman) and
     comparison of AL_a1 vs AL_astar physical ranges.
"""
import json
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
DATA = os.path.join(HERE, "data")
CACHE = os.environ.get("PC007591_CACHE") or (
    os.path.join(os.environ["TMPDIR"], "PC-007591")
    if os.environ.get("TMPDIR")
    else os.path.join(HERE, ".cache")
)
os.makedirs(CACHE, exist_ok=True)

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import RegularGridInterpolator
from scipy.stats import gaussian_kde, norm

from cosmo_lib import (
    C_KMS,
    DESIDR1ShapeFit,
    GaussianBAO,
    KiDSLegacyBandpowers,
    NHW23_PTS_20,
    OM_NU_H2,
    compute_AL_eff_grid,
    eh98_transfer,
    growth_gr_exact_ode,
    growth_lnD_and_f,
)
from analyze_gamma import (
    build_logpost,
    build_or_load_kids_spline,
    make_surrogates,
    run_mcmc_7d,
    weighted_stats,
)


def compute_clkk_ratio_L(L_arr, om0, ob0, h, ns, gamma, norm_name="a1", a_star=0.01, n_z=300):
    """Exact multipole-dependent Limber ratio R(L) = C_L^{kk}(gamma) / C_L^{kk}(GR)
    using EH98 linear matter power spectrum (no Halofit, testing linear lensing kernel).
    """
    z = np.linspace(0.0, 15.0, n_z)
    zm = z[1:]
    am = 1.0 / (1.0 + zm)
    z_hi = np.linspace(15.0, 1090.0, 150)
    E = np.sqrt(om0 * (1.0 + z) ** 3 + (1.0 - om0))
    chi = np.zeros_like(E)
    chi[1:] = cumulative_trapezoid(1.0 / E, z)
    chi_star = chi[-1] + np.trapezoid(1.0 / np.sqrt(om0 * (1.0 + z_hi) ** 3 + (1.0 - om0)), z_hi)
    chim = chi[1:] * (C_KMS / (100.0 * h))  # Mpc
    chi_star_mpc = chi_star * (C_KMS / (100.0 * h))
    Em = E[1:]

    dln_g, _ = growth_lnD_and_f(zm, om0, gamma, n_grid=800, norm=norm_name, a_star=a_star)
    dln_gr, _ = growth_lnD_and_f(zm, om0, 0.55, n_grid=800, norm="a1")
    dln_gr0, _ = growth_lnD_and_f([0.0], om0, 0.55, n_grid=800, norm="a1")
    D2_gr = np.exp(2.0 * (dln_gr - dln_gr0[0]))
    if norm_name == "a1":
        r2_z = np.exp(2.0 * (dln_g - dln_gr))
    else:
        r2_z = np.exp(2.0 * (dln_g - dln_gr))

    # Limber weight base (without P(k))
    base = (1.0 / Em) * ((1.0 + zm) * (chi_star_mpc - chim) / chi_star_mpc) ** 2
    out = np.empty(len(L_arr), dtype=np.float64)
    for i, L in enumerate(L_arr):
        k_h = (L + 0.5) / chim / h  # h/Mpc
        T = eh98_transfer(k_h, om0, ob0, h, nowiggle=False)
        pk = k_h ** ns * T ** 2
        w = base * pk * D2_gr
        out[i] = np.trapezoid(w * r2_z, zm) / np.trapezoid(w, zm)
    return out


def compute_AL_eff_eh98_grid(om_grid, g_grid, norm_name="a1", a_star=0.01, ell_eff=150.0,
                             obh2=0.02257, h=0.6828, ns=0.974, n_z=300, n_g=500):
    """Same as compute_AL_eff_grid but using EH98 transfer function at true obh2, h, ns."""
    AL = np.empty((len(om_grid), len(g_grid)), dtype=np.float64)
    for i, om in enumerate(om_grid):
        for j, g in enumerate(g_grid):
            AL[i, j] = compute_clkk_ratio_L([ell_eff], om, obh2 / h ** 2, h, ns, g,
                                            norm_name=norm_name, a_star=a_star, n_z=n_z)[0]
    return AL


def main():
    t0 = time.time()
    out = {}

    # 1. Direct 27-pt ACT+Planck DR6 C_L^{kk} multipole-dependent check
    print("1. Direct 27-pt ACT+Planck DR6 C_L^{kk} check...")
    zl = np.load(os.path.join(DATA, "act_lens_27pt.npz"))
    d_act, d_pl = zl["d_act"], zl["d_pl"]
    b_act, b_pl = zl["b_act"], zl["b_pl"]
    cov_cm = zl["cov_cmbmarg"]
    clkk_fid = zl["clkk_fid"]
    d_all = np.concatenate([d_act, d_pl])
    b_all = np.vstack([b_act, b_pl])
    th_fid = b_all @ clkk_fid
    L_eval = np.geomspace(2.0, 3000.0, 80)
    L_grid = np.arange(3000, dtype=np.float64)

    om_f, ob_f, h_f, ns_f = 0.30, 0.02257 / 0.6828 ** 2, 0.6828, 0.974
    # ACT[2:12] + Pl[0:9] (19 bins, L_eff ACT 53..701, Pl 28..377) and extended 27 bins
    idx_base = list(range(2, 12)) + list(range(18, 27))
    idx_ext = list(range(27))
    ic_base = np.linalg.inv(cov_cm[np.ix_(idx_base, idx_base)])
    ic_ext = np.linalg.inv(cov_cm[np.ix_(idx_ext, idx_ext)])

    # Fit best A_L on baseline & extended
    def al_fit(idx, ic):
        t = th_fid[idx]; dd = d_all[idx]
        num = float(t @ ic @ dd); den = float(t @ ic @ t)
        ab = num / den
        return dict(AL_best=ab, AL_err=float(1.0 / np.sqrt(den)),
                    chi2_AL1=float((dd - t) @ ic @ (dd - t)),
                    chi2_best=float((dd - ab * t) @ ic @ (dd - ab * t)))

    # Also save 18-bin (ACT[2:12] + Pl[1:9]) fiducial fit + note
    idx_base18 = list(range(2, 12)) + list(range(19, 27))
    ic_base18 = np.linalg.inv(cov_cm[np.ix_(idx_base18, idx_base18)])
    lens_check = {"baseline_19pt_fit": al_fit(idx_base, ic_base),
                  "baseline_18pt_fit": al_fit(idx_base18, ic_base18),
                  "extended_27pt_fit": al_fit(idx_ext, ic_ext), "profiles": {}}
    # Also compute R(L) across key gamma values under both norms
    for nm in ("a1", "astar"):
        rows = []
        for g in (0.30, 0.45, 0.55, 0.63, 0.68, 0.80, 1.00):
            rL_sub = compute_clkk_ratio_L(L_eval, om_f, ob_f, h_f, ns_f, g, norm_name=nm)
            rL = np.ones(3000)
            rL[2:] = np.interp(np.log(L_grid[2:]), np.log(L_eval), rL_sub)
            r150 = float(compute_clkk_ratio_L([150.0], om_f, ob_f, h_f, ns_f, g, norm_name=nm)[0])
            r50 = float(compute_clkk_ratio_L([50.0], om_f, ob_f, h_f, ns_f, g, norm_name=nm)[0])
            r500 = float(compute_clkk_ratio_L([500.0], om_f, ob_f, h_f, ns_f, g, norm_name=nm)[0])
            r1000 = float(compute_clkk_ratio_L([1000.0], om_f, ob_f, h_f, ns_f, g, norm_name=nm)[0])
            # Compare chi2 using exact R(L)*clkk_fid vs scalar r150*clkk_fid
            th_full = b_all @ (rL * clkk_fid)
            th_scal = r150 * th_fid
            c2_b_full = float((d_all[idx_base] - th_full[idx_base]) @ ic_base @ (d_all[idx_base] - th_full[idx_base]))
            c2_b_scal = float((d_all[idx_base] - th_scal[idx_base]) @ ic_base @ (d_all[idx_base] - th_scal[idx_base]))
            c2_e_full = float((d_all[idx_ext] - th_full[idx_ext]) @ ic_ext @ (d_all[idx_ext] - th_full[idx_ext]))
            c2_e_scal = float((d_all[idx_ext] - th_scal[idx_ext]) @ ic_ext @ (d_all[idx_ext] - th_scal[idx_ext]))
            rows.append(dict(gamma=g, R_50=r50, R_150=r150, R_500=r500, R_1000=r1000,
                             spread_50_1000=r1000 - r50,
                             chi2_19_RL=c2_b_full, chi2_19_scalar=c2_b_scal, dchi2_19_approx=c2_b_full - c2_b_scal,
                             chi2_27_RL=c2_e_full, chi2_27_scalar=c2_e_scal, dchi2_27_approx=c2_e_full - c2_e_scal))
            print(f"  [{nm:5s}] g={g:.2f}: R(50/150/500/1000)=({r50:.4f}/{r150:.4f}/{r500:.4f}/{r1000:.4f}), "
                  f"chi2_19(RL/sc)={c2_b_full:.3f}/{c2_b_scal:.3f} (diff={c2_b_full-c2_b_scal:+.3f}), "
                  f"chi2_27 diff={c2_e_full-c2_e_scal:+.3f}")
        lens_check["profiles"][nm] = rows

    # Physical range of AL_eff vs gamma in [0, 1.5]
    z_al = np.load(os.path.join(DATA, "AL_eff_tables.npz"))
    i_om30 = int(np.argmin(np.abs(z_al["om_g"] - 0.30)))
    g_arr = z_al["g_g"]
    m015 = (g_arr >= 0.0) & (g_arr <= 1.5)
    lens_check["AL_range_Om030_g0_15"] = {
        "a1_min": float(z_al["AL_a1"][i_om30, m015].min()),
        "a1_max": float(z_al["AL_a1"][i_om30, m015].max()),
        "astar_min": float(z_al["AL_astar"][i_om30, m015].min()),
        "astar_max": float(z_al["AL_astar"][i_om30, m015].max()),
        "a1_at_068": float(np.interp(0.68, g_arr, z_al["AL_a1"][i_om30])),
        "astar_at_068": float(np.interp(0.68, g_arr, z_al["AL_astar"][i_om30])),
        "astar_at_000": float(np.interp(0.00, g_arr, z_al["AL_astar"][i_om30])),
        "a1_at_000": float(np.interp(0.00, g_arr, z_al["AL_a1"][i_om30])),
    }
    out["direct_27pt_clkk"] = lens_check

    # 2. A_L^eff sensitivity to ell_eff in {50, 150, 500} and EH98 vs BBKS
    print("\n2. A_L^eff ell_eff and EH98 vs BBKS sensitivity...")
    rd_fn, s8_fn = make_surrogates()
    z_pl = np.load(os.path.join(DATA, "gauss_P_ACT_L.npz"))
    mu_init = np.append(z_pl["mu"][:6], 0.58)
    cov_init = np.zeros((7, 7))
    cov_init[:6, :6] = z_pl["cov"][:6, :6]
    cov_init[6, 6] = 0.05 ** 2
    p_act_l_npz = os.path.join(DATA, "gauss_P_ACT_L.npz")
    sf_all = DESIDR1ShapeFit(os.path.join(DATA, "desi_sf"), include_bgs=True, include_lya=True)
    desi_pv = [("DESI_PV", 0.070, 0.4497, 0.0548)]
    kl = KiDSLegacyBandpowers(os.path.join(DATA, "KiDS_Legacy_bandpowers.fits"), n_ell=800, n_theta=2400)
    sp_as = build_or_load_kids_spline(kl, "astar", 7, 7, 11, 60, ia_prior="broad")

    om_g = np.linspace(0.20, 0.45, 26)
    g_g = np.linspace(-0.5, 2.5, 61)
    al_sens = []
    # Reference BBKS ell_eff=150 vs BBKS 50/500 and EH98 150
    for tag, mode, leff in [("BBKS_L50", "bbks", 50.0), ("BBKS_L150", "bbks", 150.0),
                            ("BBKS_L500", "bbks", 500.0), ("EH98_L150", "eh98", 150.0)]:
        if mode == "bbks":
            tab_as = compute_AL_eff_grid(om_g, g_g, norm="astar", a_star=0.01, n_z=300, n_g=500, ell_eff=leff)
            tab_a1 = compute_AL_eff_grid(om_g, g_g, norm="a1", a_star=0.01, n_z=300, n_g=500, ell_eff=leff)
        else:
            # Coarse grid (11x21) interpolated with cubic spline for speed
            om_c = np.linspace(0.20, 0.45, 11)
            g_c = np.linspace(-0.5, 2.5, 25)
            tab_as_c = compute_AL_eff_eh98_grid(om_c, g_c, norm_name="astar", ell_eff=leff, n_z=220)
            tab_a1_c = compute_AL_eff_eh98_grid(om_c, g_c, norm_name="a1", ell_eff=leff, n_z=220)
            sp_asc = RegularGridInterpolator((om_c, g_c), tab_as_c, method="cubic")
            sp_a1c = RegularGridInterpolator((om_c, g_c), tab_a1_c, method="cubic")
            OO, GG = np.meshgrid(om_g, g_g, indexing="ij")
            pts = np.column_stack([OO.ravel(), GG.ravel()])
            tab_as = sp_asc(pts).reshape(OO.shape)
            tab_a1 = sp_a1c(pts).reshape(OO.shape)
        itp_as = RegularGridInterpolator((om_g, g_g), tab_as, method="cubic", bounds_error=False, fill_value=None)
        itp_a1 = RegularGridInterpolator((om_g, g_g), tab_a1, method="cubic", bounds_error=False, fill_value=None)
        lp_fl = build_logpost(p_act_l_npz, itp_as, rd_fn, s8_fn, norm_name="astar",
                              sf_likes=(sf_all,), fs8_pts=desi_pv, kids_spline=sp_as)
        ch_fl, acc_fl, rh_fl, ess_fl = run_mcmc_7d(lp_fl, mu_init, cov_init, n_chains=4, n_burn=6000, n_prod=25000, seed=600)
        st_fl = weighted_stats(ch_fl[:, :, 6].ravel(), np.ones(ch_fl.shape[0] * ch_fl.shape[1]), g0=0.55)
        lp_pl = build_logpost(p_act_l_npz, itp_a1, rd_fn, s8_fn, norm_name="a1")
        ch_pl, _, rh_pl, _ = run_mcmc_7d(lp_pl, mu_init, cov_init, n_chains=4, n_burn=6000, n_prod=25000, seed=601)
        st_pl = weighted_stats(ch_pl[:, :, 6].ravel(), np.ones(ch_pl.shape[0] * ch_pl.shape[1]), g0=0.55)
        row = dict(setting=tag,
                   flagship_astar_mean=st_fl["mean"], flagship_astar_std=st_fl["std"], flagship_rhat=rh_fl,
                   pactl_a1_mean=st_pl["mean"], pactl_a1_std=st_pl["std"], pactl_rhat=rh_pl,
                   AL_astar_Om030_g063=float(itp_as([[0.30, 0.63]])[0]),
                   AL_a1_Om030_g068=float(itp_a1([[0.30, 0.68]])[0]))
        al_sens.append(row)
        print(f"  {tag:10s}: Flagship[astar]={st_fl['mean']:.4f}+-{st_fl['std']:.4f} | P-ACT-L[a1]={st_pl['mean']:.4f}+-{st_pl['std']:.4f} | "
              f"AL*(0.3,0.63)={row['AL_astar_Om030_g063']:.5f} AL1(0.3,0.68)={row['AL_a1_Om030_g068']:.5f}")
    out["AL_eff_sensitivity"] = al_sens

    # 3. Per-redshift exact RK45 GR ODE vs gamma=0.55 approximation
    print("\n3. RK45 GR ODE vs gamma=0.55 table...")
    zs_ode = [0.0, 0.035, 0.07, 0.15, 0.30, 0.50, 0.70, 1.00, 1.50, 2.00]
    ode_tbl = {}
    for om_val in (0.30, 0.315):
        D_o, f_o = growth_gr_exact_ode(zs_ode, om_val)
        dln_a, f_a = growth_lnD_and_f(zs_ode, om_val, 0.55, om_r0=0.0, n_grid=2400, norm="a1")
        D_a = np.exp(dln_a)
        rows = []
        for k, zv in enumerate(zs_ode):
            rel_f = (f_a[k] - f_o[k]) / f_o[k]
            rel_D = (D_a[k] - D_o[k]) / D_o[k]
            rel_fD = (f_a[k] * D_a[k] - f_o[k] * D_o[k]) / (f_o[k] * D_o[k])
            rows.append(dict(z=zv, D_ode=float(D_o[k]), f_ode=float(f_o[k]),
                             rel_f_pct=float(100 * rel_f), rel_D_pct=float(100 * rel_D), rel_fD_pct=float(100 * rel_fD)))
        ode_tbl[f"Om_{om_val:.3f}"] = rows
        max_fd = max(abs(r["rel_fD_pct"]) for r in rows)
        print(f"  Om={om_val:.3f}: max|rel fD diff| = {max_fd:.4f}% (at z=0: f rel={rows[0]['rel_f_pct']:+.4f}%, z=2: fD rel={rows[-1]['rel_fD_pct']:+.4f}%)")
    out["rk45_vs_gamma055"] = ode_tbl

    # 4. Per-point chi2 decomposition of NHW23/ACT 20-pt compilation
    print("\n4. NHW23 20-pt chi2 decomposition (Om=0.311, sigma8=0.815)...")
    om_fid, s8_fid = 0.311, 0.815
    zs20 = [p[1] for p in NHW23_PTS_20]
    dln_gr, f_gr = growth_lnD_and_f(zs20, om_fid, 0.55, norm="a1")
    dln_63, f_63 = growth_lnD_and_f(zs20, om_fid, 0.63, norm="a1")
    p_gr = f_gr * s8_fid * np.exp(dln_gr)
    p_63 = f_63 * s8_fid * np.exp(dln_63)
    pt_rows = []
    tot_gr = 0.0; tot_63 = 0.0
    for k, (nm, zv, obs, err) in enumerate(NHW23_PTS_20):
        c_gr = float(((obs - p_gr[k]) / err) ** 2)
        c_63 = float(((obs - p_63[k]) / err) ** 2)
        tot_gr += c_gr; tot_63 += c_63
        pt_rows.append(dict(name=nm, z=zv, obs=obs, err=err, pred_GR=float(p_gr[k]),
                            pull_GR=float((obs - p_gr[k]) / err), chi2_GR=c_gr,
                            pred_063=float(p_63[k]), chi2_063=c_63, dchi2_063_minus_GR=c_63 - c_gr))
    # Also compute exact 2M++ internal beta tension
    beta_B, sb_B = 0.428, 0.012
    beta_S, sb_S = 0.341, 0.024
    beta_tens = (beta_B - beta_S) / np.sqrt(sb_B ** 2 + sb_S ** 2)
    rho_min = (0.04 / 0.99) ** 2 / ((0.017 / 0.400) * (0.027 / 0.338))
    b_var_frac_B = 1.0 - (0.04 / 0.99) ** 2 / (0.017 / 0.400) ** 2
    b_var_frac_S = 1.0 - (0.04 / 0.99) ** 2 / (0.027 / 0.338) ** 2
    print(f"  Total chi2: GR={tot_gr:.2f}/20, g=0.63={tot_63:.2f}/20, dchi2={tot_63-tot_gr:+.2f}")
    print(f"  2M++ beta tension: ({beta_B}-{beta_S})/sqrt({sb_B}^2+{sb_S}^2) = {beta_tens:.2f} sigma; "
          f"sigma8g frac of var: B={100*(1-b_var_frac_B):.1f}%, S={100*(1-b_var_frac_S):.1f}%; rho_min={rho_min:.3f}")
    out["nhw23_decomposition"] = {
        "fid_Om": om_fid, "fid_sigma8": s8_fid,
        "total_chi2_GR": tot_gr, "total_chi2_063": tot_63, "total_dchi2": tot_63 - tot_gr,
        "points": pt_rows,
        "twompp_beta_tension_sigma": float(beta_tens),
        "twompp_sigma8g_var_frac_Boruah": float(1.0 - b_var_frac_B),
        "twompp_sigma8g_var_frac_Said": float(1.0 - b_var_frac_S),
        "twompp_rho_min": float(rho_min),
    }

    # 5. Binned P-ACT-LB chi2 diagnostic from exact LAMBDA chain
    print("\n5. Binned P-ACT-LB chi2 diagnostic...")
    p_lb_npz = os.path.join(CACHE, "p_actbase_l_b.npz")
    if os.path.exists(p_lb_npz):
        z_lb = np.load(p_lb_npz, allow_pickle=True)
        cols, d = list(z_lb["cols"]), z_lb["data"]
        g = d[:, cols.index("gamma0")]
        w = d[:, cols.index("weight")]
        c_cmb = d[:, cols.index("chi2__CMB")]
        c_lens = d[:, cols.index("chi2__act_dr6_lenslike.ACTDR6LensLike")]
        c_bao = d[:, cols.index("chi2__BAO")]
        c_tot = d[:, cols.index("chi2")]
        om_c = d[:, cols.index("Omega_m")] if "Omega_m" in cols else (d[:, cols.index("ombh2")] + d[:, cols.index("omch2")] + OM_NU_H2) / (d[:, cols.index("H0")] / 100.0) ** 2
        la_c = d[:, cols.index("logA")]
        s8_c = d[:, cols.index("sigma8")]
        S8_c = s8_c * np.sqrt(om_c / 0.3)
        edges = [0.50, 0.57, 0.61, 0.65, 0.69, 0.73, 0.77, 0.85]
        bins = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = (g >= lo) & (g < hi)
            ww = w[m] / w[m].sum()
            row = dict(g_lo=lo, g_hi=hi, g_mean=float((ww * g[m]).sum()), ess=float(1.0 / np.sum(ww ** 2)),
                       chi2_CMB=float((ww * c_cmb[m]).sum()), chi2_lens=float((ww * c_lens[m]).sum()),
                       chi2_BAO=float((ww * c_bao[m]).sum()), chi2_tot=float((ww * c_tot[m]).sum()),
                       Om=float((ww * om_c[m]).sum()), logA=float((ww * la_c[m]).sum()),
                       sigma8=float((ww * s8_c[m]).sum()), S8=float((ww * S8_c[m]).sum()))
            bins.append(row)
            print(f"  g in [{lo:.2f},{hi:.2f}): CMB={row['chi2_CMB']:.2f}, lens={row['chi2_lens']:.2f}, "
                  f"BAO={row['chi2_BAO']:.2f}, tot={row['chi2_tot']:.2f}, Om={row['Om']:.4f}, logA={row['logA']:.4f}, S8={row['S8']:.4f}")
        out["binned_pactlb_chi2"] = bins
    else:
        print("  (skipped: p_actbase_l_b.npz not found in .tmp)")
        out["binned_pactlb_chi2"] = None

    # 6. KiDS-Legacy Nz_covariance.txt photo-z shift MC sensitivity
    print("\n6. KiDS-Legacy Nz_covariance photo-z shift check (20 correlated draws)...")
    nz_cov = np.loadtxt(os.path.join(DATA, "kids_nz_cov.txt"))
    nz_std = np.sqrt(np.diag(nz_cov))
    rng = np.random.default_rng(2026)
    dz_draws = rng.multivariate_normal(np.zeros(6), nz_cov, size=20)
    nz_orig = kl.nz_bins.copy()
    z_nz = kl.z_nz
    def kids_s8_and_dlogL():
        ll55 = kl.logL_marg(0.30, 0.048, 0.68, 0.97, 0.805, gamma=0.55, norm="astar", n_z_lim=60, ia_prior="broad")
        ll63 = kl.logL_marg(0.30, 0.048, 0.68, 0.97, 0.805, gamma=0.63, norm="astar", n_z_lim=60, ia_prior="broad")
        s8g = np.linspace(0.77, 0.86, 10)
        lls = np.array([kl.logL_marg(0.30, 0.048, 0.68, 0.97, x, gamma=0.55, norm="astar", n_z_lim=60, ia_prior="broad") for x in s8g])
        pr = np.exp(lls - lls.max()); pr /= np.trapezoid(pr, s8g)
        m = float(np.trapezoid(s8g * pr, s8g))
        return m, float(ll63 - ll55)
    s8_nom, dl_nom = kids_s8_and_dlogL()
    s8_mc, dl_mc = [], []
    for dz in dz_draws:
        for b in range(6):
            shifted = np.interp(z_nz - dz[b], z_nz, nz_orig[b], left=0.0, right=0.0)
            kl.nz_bins[b] = shifted / np.trapezoid(shifted, z_nz)
        m, dl = kids_s8_and_dlogL()
        s8_mc.append(m); dl_mc.append(dl)
    kl.nz_bins = nz_orig.copy()
    out["kids_photoz_mc"] = dict(
        nz_sigma=nz_std.tolist(),
        nominal_S8_Om030=s8_nom, nominal_dlogL_063_055=dl_nom,
        mc_S8_mean=float(np.mean(s8_mc)), mc_S8_std=float(np.std(s8_mc, ddof=1)),
        mc_dlogL_mean=float(np.mean(dl_mc)), mc_dlogL_std=float(np.std(dl_mc, ddof=1)),
    )
    print(f"  sigma(dz)={np.round(nz_std, 4)}; S8={s8_nom:.4f} (MC std={np.std(s8_mc, ddof=1):.4f}); "
          f"dlogL(0.63-0.55)={dl_nom:+.4f} (MC std={np.std(dl_mc, ddof=1):.4f})")

    # 7. Savage-Dickey KDE bandwidth sensitivity (0.5x, 1.0x, 2.0x Silverman)
    print("\n7. Savage-Dickey KDE bandwidth sensitivity...")
    al_itp_a1 = RegularGridInterpolator((z_al["om_g"], z_al["g_g"]), z_al["AL_a1"], method="cubic", bounds_error=False, fill_value=None)
    al_itp_as = RegularGridInterpolator((z_al["om_g"], z_al["g_g"]), z_al["AL_astar"], method="cubic", bounds_error=False, fill_value=None)
    sp_a1 = build_or_load_kids_spline(kl, "a1", 7, 7, 11, 60, ia_prior="broad")
    desi_dr1 = GaussianBAO(os.path.join(DATA, "bao_data/desi_2024_gaussian_bao_ALL_GCcomb_mean.txt"),
                           os.path.join(DATA, "bao_data/desi_2024_gaussian_bao_ALL_GCcomb_cov.txt"))
    bw_rows = []
    configs = [
        ("P-ACT-LB_DR1_20pts_a1", "a1", al_itp_a1, dict(bao_likes=(desi_dr1,), fs8_pts=NHW23_PTS_20)),
        ("FLAGSHIP_a1", "a1", al_itp_a1, dict(sf_likes=(sf_all,), fs8_pts=desi_pv, kids_spline=sp_a1)),
        ("FLAGSHIP_astar", "astar", al_itp_as, dict(sf_likes=(sf_all,), fs8_pts=desi_pv, kids_spline=sp_as)),
        ("FLAGSHIP_DESY6_astar", "astar", al_itp_as, dict(sf_likes=(sf_all,), fs8_pts=desi_pv, kids_spline=sp_as, ext_S8=((0.789, 0.012, 0.45),))),
    ]
    for nm, norm_nm, itp, kw in configs:
        lp = build_logpost(p_act_l_npz, itp, rd_fn, s8_fn, norm_name=norm_nm, **kw)
        ch, _, rh, _ = run_mcmc_7d(lp, mu_init, cov_init, n_chains=4, n_burn=8000, n_prod=40000, seed=700)
        xs = ch[:, :, 6].ravel()
        sub = np.random.default_rng(42).choice(xs, size=20000, replace=True)
        # Base Silverman factor
        h_s = gaussian_kde(sub, bw_method="silverman").factor
        bfs = {}
        for mult, key in [(0.5, "bw_0.5x"), (1.0, "bw_1.0x"), (2.0, "bw_2.0x")]:
            kde = gaussian_kde(sub, bw_method=mult * h_s)
            p_post = float(kde.evaluate([0.55])[0])
            bfs[key] = float(np.log10(0.5 / max(p_post, 1e-30)))
        bfs["name"] = nm
        bfs["rhat"] = rh
        bfs["gamma_mean"] = float(xs.mean())
        bfs["gamma_std"] = float(xs.std())
        bw_rows.append(bfs)
        print(f"  {nm:24s}: log10(BF10) = {bfs['bw_0.5x']:+.2f} / {bfs['bw_1.0x']:+.2f} / {bfs['bw_2.0x']:+.2f}")
    out["savage_dickey_bw"] = bw_rows

    out_path = os.path.join(HERE, "extra_checks.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
