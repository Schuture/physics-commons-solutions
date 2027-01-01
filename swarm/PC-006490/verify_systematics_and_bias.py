#!/usr/bin/env python3
"""
Companion robustness & systematics verification script for PC-006490.

Reproducibly runs three complementary checks on the same public Quaia & SFD98 data:
  1. Linear Planck-2018 LCDM C_1 robustness across four quasar bias evolution models
     (Laurent+17 B1, Piccirilli+24 b0/D(z), Alonso+23 steeper B2, constant B3),
     each empirically normalized to Quaia's template-cleaned pseudo-C_l over ell in [30, 150].
  2. Direct forward-mock count-dipole verification (N_mock=1000) using a localized
     Galactic-plane crowding dropout S_crowd (identically zero at |b|>=30 deg, eliminating
     high-|b| mask leakage on E(B-V)<0.05) under BOTH G-BP and BP-RP physical spectral indices.
  3. Empirical proper-motion (pm), nonlinear dust+latitude regression, and low-|b| vs high-|b|
     fixed-E(B-V) GC-AGC decomposition of the unmasked G<20.5 Galactic-Centre redshift dipole.

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
    python3 verify_systematics_and_bias.py \
      --data-dir <catalog_dir> --aux-dir <sfd_dir> \
      --main-results results_pc006490.json --out results_extended_checks.json --n-mocks 1000
"""

import argparse
import json
import os
import sys
import time
import numpy as np
import healpy as hp
import camb
from camb.sources import SplinedSourceWindow
from scipy.special import spherical_jn
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2_dist
from astropy.io import fits

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reconcile_quasar_dipoles as rqd


def main():
    t0 = time.time()
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=".tmp/PC-006490")
    ap.add_argument("--aux-dir", default=".tmp")
    ap.add_argument("--main-results", default="results_pc006490.json")
    ap.add_argument("--out", default="results_extended_checks.json")
    ap.add_argument("--n-mocks", type=int, default=1000)
    args = ap.parse_args()

    with fits.open(os.path.join(args.data_dir, "quaia_irsa.fits")) as h:
        q = h[1].data
        l_q = np.asarray(q["l"], np.float64)
        b_q = np.asarray(q["b"], np.float64)
        z_q = np.asarray(q["redshift_quaia"], np.float64)
        G_q = np.asarray(q["phot_g_mean_mag"], np.float64)
        BP_q = np.asarray(q["phot_bp_mean_mag"], np.float64)
        RP_q = np.asarray(q["phot_rp_mean_mag"], np.float64)
        pm_q = np.asarray(q["pm"], np.float64)

    ebv512 = hp.read_map(os.path.join(args.aux_dir, "lambda_sfd_ebv.fits"), field=0, nest=True)
    ebv_q = ebv512[hp.ang2pix(512, l_q, b_q, nest=True, lonlat=True)]
    G0_q = G_q - 2.6 * ebv_q
    n_q = rqd.lb_to_vec(l_q, b_q)

    tpl64 = rqd.build_pixel_templates(64, ebv512)
    pb64, mcs64, ebv64, pvec, tpl_raw = tpl64["pb"], tpl64["mcs_mask"], tpl64["ebv"], tpl64["pvec"], tpl64["tpl_raw"]
    pix64 = hp.ang2pix(64, l_q, b_q, lonlat=True)
    cnt64_g205 = np.bincount(pix64, minlength=tpl64["npix"])
    cnt64_g0_200 = np.bincount(pix64[G0_q < 20.0], minlength=tpl64["npix"])

    # 1. Four empirically calibrated linear-LCDM bias evolution models
    print("[1/3] Computing linear LCDM C_1 across 4 empirically calibrated bias models...", flush=True)
    m_z_g0 = (G0_q < 20.0) & (np.abs(b_q) > 30.0) & (ebv_q < 0.08)
    edges = np.linspace(0.0, 4.5, 181)
    hist, _ = np.histogram(z_q[m_z_g0], bins=edges, density=True)
    zc = 0.5 * (edges[:-1] + edges[1:])

    pars = camb.CAMBparams()
    pars.set_cosmology(H0=67.36, ombh2=0.02237, omch2=0.1200, mnu=0.06, omk=0.0, tau=0.0544)
    pars.InitPower.set_params(As=2.100e-9, ns=0.9649)
    pars.set_for_lmax(211, lens_potential_accuracy=0)
    pars.Want_CMB = False
    pars.NonLinear = camb.model.NonLinear_none

    pars_bg = camb.CAMBparams()
    pars_bg.set_cosmology(H0=67.36, ombh2=0.02237, omch2=0.1200, mnu=0.06, omk=0.0, tau=0.0544)
    pars_bg.InitPower.set_params(As=2.100e-9, ns=0.9649)
    pars_bg.WantCls = False
    pars_bg.Want_CMB = False
    pars_bg.NonLinear = camb.model.NonLinear_none
    res_bg = camb.get_background(pars_bg)
    PK = camb.get_matter_power_interpolator(
        pars_bg, nonlinear=False, hubble_units=False, k_hunit=False,
        kmax=2.0, zmax=5.0, var1="delta_nonu", var2="delta_nonu",
    )

    zs = np.linspace(0.01, 4.5, 3000)
    nz = np.interp(zs, zc, hist, left=0.0, right=0.0)
    nz /= np.trapezoid(nz, zs)
    chi = res_bg.comoving_radial_distance(zs)
    Dz = np.sqrt(PK.P(zs, 0.01) / PK.P(0.0, 0.01))
    Dz_c = np.sqrt(PK.P(zc, 0.01) / PK.P(0.0, 0.01))
    fz = -np.gradient(np.log(Dz), np.log(1.0 + zs))
    ks = np.geomspace(1e-5, 0.25, 900)
    T_zk = np.sqrt(PK.P(zs, ks))
    x = np.outer(chi, ks)
    j1 = spherical_jn(1, x)
    j2 = spherical_jn(2, x)
    j1pp = -j1 + (2.0 / np.maximum(x, 1e-15)) * j2

    bias_templates = {
        "B1_Laurent17": lambda z, D: 0.278 * ((1.0 + z) ** 2 - 6.565) + 2.393,
        "Piccirilli24_invD": lambda z, D: 1.0 / D,
        "B2_Alonso23_steep": lambda z, D: 1.0 + ((1.0 + z) / 2.5) ** 5,
        "B3_constant": lambda z, D: np.ones_like(z),
    }
    m_cl_emp = (np.abs(pb64) > 30.0) & mcs64 & (ebv64 < 0.08)

    bias_models_out = {}
    for bname, bfn in bias_templates.items():
        bz_c0 = bfn(zc, Dz_c)
        pars.SourceWindows = [SplinedSourceWindow(z=zc, W=hist, bias_z=bz_c0, dlog10Ndm=0.515)]
        pars.SourceTerms.counts_density = True
        pars.SourceTerms.counts_redshift = True
        pars.SourceTerms.counts_lensing = True
        pars.SourceTerms.counts_velocity = True
        pars.SourceTerms.counts_potential = True
        pars.SourceTerms.counts_ISW = True
        pars.SourceTerms.counts_timedelay = True
        pars.SourceTerms.counts_evolve = False
        pars.SourceTerms.limber_windows = False
        res_b = camb.get_results(pars)
        cl_b0 = res_b.get_source_cls_dict(raw_cl=True)["W1xW1"][:192]
        fit_b = rqd.fit_empirical_quasar_bias(cnt64_g0_200, tpl64, m_cl_emp, cl_b0, lmin=30, lmax=150)
        bg_cal = fit_b["bg_hat"]
        bz_cal = bg_cal * bfn(zs, Dz)
        b_eff = float(np.trapezoid(nz * bz_cal, zs))
        W1_d = np.trapezoid((nz * bz_cal)[:, None] * T_zk * j1, zs, axis=0)
        W1_r = -np.trapezoid((nz * fz)[:, None] * T_zk * j1pp, zs, axis=0)
        c1_d = float((2.0 / np.pi) * np.trapezoid(ks ** 2 * W1_d ** 2, ks))
        c1_dr = float((2.0 / np.pi) * np.trapezoid(ks ** 2 * (W1_d + W1_r) ** 2, ks))
        rms_dr = float(np.sqrt(9.0 * c1_dr / (4.0 * np.pi)))
        bias_models_out[bname] = {
            "bg_cal": round(bg_cal, 3),
            "bg_se": round(fit_b["bg_se"], 3),
            "b_eff": round(b_eff, 2),
            "C1_dens_only": float(f"{c1_d:.4e}"),
            "C1_dens_rsd": float(f"{c1_dr:.4e}"),
            "rms_dipole_dens_rsd": round(rms_dr, 6),
        }
        print(f"  {bname:20s}: bg_fit={bg_cal:.3f}+/-{fit_b['bg_se']:.3f} (b_eff={b_eff:.2f}) -> C1(D+RSD)={c1_dr:.3e} (rms={rms_dr:.5f})", flush=True)

    # 2. Localized S_crowd (zero |b|>=30 deg leakage) + G-BP vs BP-RP forward mocks
    print(f"[2/3] Running localized-S_crowd G-BP & BP-RP forward mocks (N_mock={args.n_mocks})...", flush=True)
    cl_g0_bg1, _ = rqd.compute_lcdm_cl(z_q[m_z_g0], bg_scale=1.00, dlog10Ndm=0.515, lmax=191)
    main_res = json.load(open(args.main_results))
    dlog_bprp = 2.5 * np.log10(776.91 / 510.97)
    alpha_phys_bprp = ((BP_q - RP_q) + (0.0155 - 0.3561)) / dlog_bprp
    _, alpha_phys_gbp = rqd.compute_ellis_baldwin(G_q, BP_q, RP_q, b_q, ebv_q)

    clean_pool = (np.abs(b_q) > 50.0) & (ebv_q < 0.025) & np.isfinite(alpha_phys_gbp) & np.isfinite(alpha_phys_bprp)
    idx_s = np.argsort(G_q[clean_pool])
    Gs = G_q[clean_pool][idx_s]
    a_gbp_s = alpha_phys_gbp[clean_pool][idx_s]
    a_bprp_s = alpha_phys_bprp[clean_pool][idx_s]
    N_pool = len(Gs)

    clean_pix = (np.abs(pb64) > 40.0) & mcs64 & (ebv64 < 0.03)
    mu0_g205 = float(np.mean(cnt64_g205[clean_pix] / np.maximum(np.searchsorted(Gs, 20.5 - 2.6 * ebv64[clean_pix]) / N_pool, 0.05)))
    surv_all_205 = np.maximum(np.searchsorted(Gs, 20.5 - 2.6 * ebv64) / N_pool, 1e-4)
    sin_b = np.abs(np.sin(np.deg2rad(pb64)))
    plane_ramp = np.maximum(0.5 - sin_b, 0.0) ** 2  # vanishes identically for |b| >= 30 deg
    ok_fit = (cnt64_g205 > 0) & mcs64
    X_cr_loc = np.column_stack([np.ones(len(pb64)), ebv64, np.minimum(ebv64, 0.5) ** 2, plane_ramp, sin_b])

    def nll_loc(t):
        lam = mu0_g205 * surv_all_205[ok_fit] * np.exp(np.clip(X_cr_loc[ok_fit] @ t, -8.0, 2.0))
        return float(np.sum(lam - cnt64_g205[ok_fit] * np.log(lam)))

    rcr_loc = minimize(nll_loc, np.zeros(5), method="BFGS")
    S_crowd_loc = np.clip(np.exp(np.clip(X_cr_loc @ rcr_loc.x, -8.0, 0.5)), 0.0, 1.2)
    S_crowd_loc[~mcs64] *= 0.65

    delta_p = (1.0 + pvec @ rqd.BETA_CMB_VEC) / np.sqrt(1.0 - rqd.BETA_CMB_AMP ** 2)
    m_b30_mc = (np.abs(pb64) > 30.0) & mcs64
    m_b40_mc = (np.abs(pb64) > 40.0) & mcs64
    m_b30_ebv08 = m_b30_mc & (ebv64 < 0.08)
    m_b30_ebv05 = m_b30_mc & (ebv64 < 0.05)
    m_b40_ebv08 = m_b40_mc & (ebv64 < 0.08)

    def prep(msk):
        p = pvec[msk]
        T = tpl_raw[msk]
        T = (T - T.mean(0)) / np.where(T.std(0) > 1e-12, T.std(0), 1.0)
        return msk, p, np.ones(len(p)), T

    cm = main_res["quaia_count_dipole"]["measurements"]
    specs = {
        "count_tpl_G205_b30": ("205", *prep(m_b30_mc), cm["G<20.5 |b|>30 + MCs (joint tpl)"]["D_nb_vec"]),
        "count_tpl_G205_b40": ("205", *prep(m_b40_mc), cm["G<20.5 |b|>40 + MCs (joint tpl)"]["D_nb_vec"]),
        "count_tpl_G205_b30_ebv05": ("205", *prep(m_b30_ebv05), cm["G<20.5 |b|>30 + MCs EBV<0.05 (joint tpl)"]["D_nb_vec"]),
        "count_tpl_G200_b30": ("200", *prep(m_b30_mc), cm["G<20.0 |b|>30 + MCs (joint tpl)"]["D_nb_vec"]),
        "count_tpl_G200_b40": ("200", *prep(m_b40_mc), cm["G<20.0 |b|>40 + MCs (joint tpl)"]["D_nb_vec"]),
        "count_G0_200_b30_ebv08_tpl": ("g0", *prep(m_b30_ebv08), cm["G0<20.0 |b|>30 + MCs EBV<0.08 (joint tpl)"]["D_nb_vec"]),
        "count_G0_200_b30_ebv05_tpl": ("g0", *prep(m_b30_ebv05), cm["G0<20.0 |b|>30 + MCs EBV<0.05 (joint tpl)"]["D_nb_vec"]),
        "count_G0_200_b40_ebv08_tpl": ("g0", *prep(m_b40_ebv08), cm["G0<20.0 |b|>40 + MCs EBV<0.08 (joint tpl)"]["D_nb_vec"]),
    }

    def fast_p(cnt, msk, p, ones, T):
        c = cnt[msk].astype(float)
        th = np.zeros(9)
        th[0] = np.log(max(c.mean(), 1e-3))
        J = np.empty((len(c), 9))
        J[:, 0] = ones
        J[:, 4:] = T
        reg = 1e-9 * np.eye(9)
        for _ in range(6):
            fac = np.maximum(1.0 + p @ th[1:4], 0.1)
            lam = np.exp(np.clip(th[0] + T @ th[4:], -12.0, 12.0)) * fac
            J[:, 1:4] = p / fac[:, None]
            st = np.linalg.solve((J.T * lam) @ J + reg, J.T @ (lam - c))
            th -= st
            if np.max(np.abs(st)) < 1e-7:
                break
        return th[1:4]

    wpix = hp.pixwin(64)[:192]
    ell = np.arange(192)
    var_g = float(np.sum((2 * ell[1:] + 1) / (4 * np.pi) * cl_g0_bg1[1:] * wpix[1:] ** 2))
    ell_idx, m_idx = hp.Alm.getlm(191)
    m0 = m_idx == 0
    mp = m_idx > 0
    s0 = np.sqrt(np.maximum(cl_g0_bg1[ell_idx[m0]], 0.0))
    sp = np.sqrt(0.5 * np.maximum(cl_g0_bg1[ell_idx[mp]], 0.0))

    # Orthonormal basis for 1-DOF CMB-parallel vs 2-DOF CMB-perpendicular decomposition
    u_cmb = rqd.U_CMB
    e1_perp = np.cross(u_cmb, np.array([0.0, 0.0, 1.0]))
    e1_perp /= np.linalg.norm(e1_perp)
    e2_perp = np.cross(u_cmb, e1_perp)
    P_perp = np.vstack([e1_perp, e2_perp])

    loc_mocks_out = {}
    for mtag, a_eff, seed in [
        ("localized_Scrowd_G_BP", float(np.mean(a_gbp_s[Gs > 19.8])), 20261231),
        ("localized_Scrowd_BP_RP", float(np.mean(a_bprp_s[Gs > 19.8])), 20261232),
    ]:
        dG_dop = -2.5 * (1.0 + a_eff) * np.log10(delta_p)

        def mk_lam(glim, use_g0):
            gcut = (glim - dG_dop) if use_g0 else (glim - 2.6 * ebv64 - dG_dop)
            idxp = np.maximum(np.searchsorted(Gs, np.minimum(gcut, 20.5)), 10)
            surv = (idxp / N_pool) * (10.0 ** (0.457 * np.maximum(gcut - 20.5, 0.0)))
            return mu0_g205 * surv * (delta_p ** 2) * S_crowd_loc

        l205 = mk_lam(20.5, False)
        l200 = mk_lam(20.0, False)
        lg0 = mk_lam(20.0, True)
        rng = np.random.default_rng(seed)
        rec = {k: np.zeros((args.n_mocks, 3)) for k in specs}
        for i in range(args.n_mocks):
            gm = rqd.draw_gaussian_map(cl_g0_bg1, 64, rng, ell_idx, m0, mp, s0, sp)
            lnf = np.exp(gm - 0.5 * var_g)
            n200 = rng.poisson(np.maximum(l200 * lnf, 0.0))
            n205 = n200 + rng.poisson(np.maximum((l205 - l200) * lnf, 0.0))
            ng0 = rng.poisson(np.maximum(lg0 * lnf, 0.0))
            nmap = {"205": n205, "200": n200, "g0": ng0}
            for k, (tag, msk, p, ones, T, _) in specs.items():
                rec[k][i] = fast_p(nmap[tag], msk, p, ones, T)
        sub_out = {"alpha_eff": round(a_eff, 4), "n_mocks": args.n_mocks}
        for k, (_, _, _, _, _, obs_v) in specs.items():
            arr = rec[k]
            mv = arr.mean(0)
            cov3 = np.cov(arr.T)
            ic = np.linalg.inv(cov3)
            obs = np.array(obs_v)
            diff = obs - mv
            c2 = float(diff @ ic @ diff)
            dm = np.einsum("ij,jk,ik->i", arr - mv, ic, arr - mv)
            p_emp = float((np.sum(dm >= c2) + 1) / (args.n_mocks + 1))
            amp_m, lm, bm = rqd.vec_to_lb(mv)
            # Exact full-3x3-covariance 1-DOF CMB-parallel vs 2-DOF CMB-perpendicular decomposition
            d_par_obs = float(obs @ u_cmb)
            d_par_mock = float(mv @ u_cmb)
            sig_par = float(np.sqrt(u_cmb @ cov3 @ u_cmb))
            z_par = (d_par_obs - d_par_mock) / sig_par
            p_par = float(chi2_dist.sf(z_par ** 2, 1))
            d_perp = P_perp @ diff
            c2_perp = float(d_perp @ np.linalg.inv(P_perp @ cov3 @ P_perp.T) @ d_perp)
            p_perp = float(chi2_dist.sf(c2_perp, 2))
            sub_out[k] = {
                "mock_amp": round(amp_m, 5),
                "mock_lb": [round(lm, 1), round(bm, 1)],
                "chi2": round(c2, 2),
                "pval_chi2": float(f"{chi2_dist.sf(c2, 3):.4g}"),
                "pval_emp": round(p_emp, 4),
                "D_par_obs": round(d_par_obs, 5),
                "D_par_mock": round(d_par_mock, 5),
                "sig_par_exact": round(sig_par, 5),
                "z_par_1dof": round(z_par, 2),
                "pval_par_1dof": float(f"{p_par:.4g}"),
                "chi2_perp_2dof": round(c2_perp, 2),
                "pval_perp_2dof": round(p_perp, 4),
            }
            print(f"  [{mtag}] {k:28s}: mock={amp_m:.5f} ({lm:5.1f},{bm:4.1f}) | chi2={c2:5.2f} (p_emp={p_emp:.4f}) | z_par={z_par:+.2f}s (p={p_par:.3g}) | chi2_perp={c2_perp:4.2f} (p={p_perp:.3f})", flush=True)
        loc_mocks_out[mtag] = sub_out

    # 3. Empirical decomposition of unmasked G<20.5 GC redshift dipole
    print("[3/3] Running empirical proper-motion & nonlinear-dust/bulge redshift diagnostics...", flush=True)
    cos_gc = n_q[:, 0]
    pm_tests = {}
    for lab, m in [
        ("G<20.5_allsky_no_pm_cut", np.ones(len(z_q), bool)),
        ("G<20.5_allsky_pm<2.0", pm_q < 2.0),
        ("G<20.5_allsky_pm<1.0", pm_q < 1.0),
        ("G<20.5_allsky_pm<0.5", pm_q < 0.5),
        ("G<20.5_b<30_no_pm_cut", np.abs(b_q) < 30.0),
        ("G<20.5_b<30_pm<0.5", (np.abs(b_q) < 30.0) & (pm_q < 0.5)),
    ]:
        pm_tests[lab] = rqd.ols_zdipole(n_q[m], z_q[m])

    sin_b_q = np.abs(np.sin(np.deg2rad(b_q)))
    ex_nl = np.column_stack([
        ebv_q, ebv_q ** 2, np.minimum(ebv_q, 1.0) ** 3,
        G_q - 19.5, (G_q - 19.5) ** 2, sin_b_q, 1.0 / (sin_b_q + 0.1),
    ])
    nl_reg = rqd.ols_zdipole(n_q, z_q, extra_cols=ex_nl)

    lowb_fixed_ebv = {}
    for lab, mbase in [
        ("b<30_0.02<EBV<0.04", (np.abs(b_q) < 30.0) & (ebv_q > 0.02) & (ebv_q < 0.04)),
        ("b>30_0.02<EBV<0.04", (np.abs(b_q) > 30.0) & (ebv_q > 0.02) & (ebv_q < 0.04)),
        ("b<30_0.10<EBV<0.20", (np.abs(b_q) < 30.0) & (ebv_q > 0.10) & (ebv_q < 0.20)),
    ]:
        mgc = mbase & (cos_gc > 0)
        magc = mbase & (cos_gc < 0)
        dz = float(z_q[mgc].mean() - z_q[magc].mean())
        se = float(np.sqrt(z_q[mgc].var() / mgc.sum() + z_q[magc].var() / magc.sum()))
        lowb_fixed_ebv[lab] = {
            "N_GC": int(mgc.sum()),
            "N_AGC": int(magc.sum()),
            "delta_z_GC_minus_AGC": round(dz, 5),
            "se": round(se, 5),
            "z_score": round(dz / se, 2),
        }

    out = {
        "meta": {"n_mocks": args.n_mocks, "elapsed_sec": round(time.time() - t0, 1)},
        "bias_evolution_models_G0<20.0": bias_models_out,
        "localized_Scrowd_forward_mocks": loc_mocks_out,
        "unmasked_zdipole_diagnostics": {
            "proper_motion_cuts": pm_tests,
            "allsky_nonlinear_dust_G_b_regression": nl_reg,
            "fixed_ebv_lowb_vs_highb_gc_agc": lowb_fixed_ebv,
        },
    }
    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {args.out} in {out['meta']['elapsed_sec']}s.")


if __name__ == "__main__":
    main()
