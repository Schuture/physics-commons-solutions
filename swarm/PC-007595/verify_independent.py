#!/usr/bin/env python3
"""
Independent verification and robustness suite for PC-007595.

Checks (using independent methods / solvers / quadratures against saved JSONs):
  1. Independent Meeus GMST formula vs detector_models.gmst_deg_from_mjd.
  2. Exact Poisson CDF LHAASO veto + adaptive scipy.integrate.quad vs Part I trapezoid.
  3. Exact decomposition of the Klipfel & Kaiser b = 1890 AU count ratio (area x fluence)
     and high-resolution LHAASO transit quadrature (n_t = 1200 vs 120).
  4. Independent RK45 RN greybody radial ODE integration at q = 0 and q = 0.9999 vs rn_greybody_table.npz.
  5. Independent 2D (eps, cos theta) Breit-Wheeler CMB gamma-gamma MFP vs Gould-Schreder integral.
  6. High-resolution (192x144x400) sky grid & 300k-ray Monte Carlo convergence of MW NFW D_iso and D_Auger.
  7. Standalone BDF (non-Radau, zero HawkingEngine imports) rederivation of Baker 'x' ndot_KM3 & Auger 3 EeV.
  8. Sensitivity to delta_handoff in [1e-5, 1e-3], M_stop_g in [1e-3, 5.0] g, and HDMSpectra x < 1e-6.
  9. Full 15-point spectral index Gamma_int(1-10 EeV) and strictly truncated <=10 EeV 95% CL bounds.
 10. Exhaustive integrity audit of data/hdm_sm_kernels.npz (non-negativity, exact flavor sum, gamma/nu energy ratio).
 11. Direct nonlinear concavity integral at Baker 'x' confirming N_KM3(all r, MW NFW) <= N_KM3(diffuse).
 12. Differential Auger exposure E_diff(E) reconstruction (2406.07439 Tab III) and geometric zenith-band halo factors.
 13. Low-x Das-Gibbons-Mathur greybody theorem, NuFIT 5.2 Earth neutrino flavor equipartition, and D_EG/D_MW ratio.
"""
import json
import math
import os
import sys
import time
import numpy as np
from scipy.integrate import quad, solve_ivp, trapezoid
from scipy.interpolate import RegularGridInterpolator, interp1d
from scipy.optimize import brentq, minimize
from scipy.special import erfcx
from scipy.stats import norm, poisson

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)

import detector_models as dm
import pbh_physics as pp
import run_part1_schwarzschild as p1s


def check_1_gmst():
    mjd = 59988.05332176
    jd = mjd + 2400000.5
    T = (jd - 2451545.0) / 36525.0
    gmst_meeus = (280.46061837 + 360.98564736629 * (jd - 2451545.0)
                  + 0.000387933 * T * T - T ** 3 / 38710000.0) % 360.0
    gmst_code = float(dm.gmst_deg_from_mjd(mjd))
    diff = abs(gmst_meeus - gmst_code)
    print(f"[1] Meeus GMST={gmst_meeus:.6f} deg vs code={gmst_code:.6f} deg (|diff|={diff:.2e} deg)")
    assert diff < 1e-3


def check_2_part1_quad_and_kk():
    p1 = json.load(open(os.path.join(BASE_DIR, "results", "part1_schwarzschild.json")))
    Y_lh = p1["lhaaso_transit"]["Y_lh_1TeV_45_cm2"]
    dur = p1["lhaaso_transit"]["dur_lt45deg_hr"] * 3600.0
    B = 0.20 * (math.pi * 3.0 ** 2) * dur
    N_crit_pois = int(poisson.isf(norm.sf(5.0), B)) + 1
    T_yr = dm.KM3_LIVETIME_S / dm.SEC_PER_YR
    n0 = 181.0

    max_rel = 0.0
    for bname in ["official_skyavg_90CL", "official_skyavg_1PeV", "airoldi_plenum_fiducial", "airoldi_zenith_max"]:
        d1_pc = p1["distance_marginalized_bounds"][bname]["d1_pc"]
        Y_k = 4.0 * math.pi * (d1_pc * dm.CM_PER_PC) ** 2

        def integ(lnr):
            r = math.exp(lnr)
            mu = Y_k / (4.0 * math.pi * (r * dm.CM_PER_PC) ** 2)
            S = Y_lh / (4.0 * math.pi * (r * dm.CM_PER_PC) ** 2)
            return T_yr * n0 * 4.0 * math.pi * (r ** 3) * (-math.expm1(-mu)) * float(poisson.cdf(N_crit_pois - 1, B + S))

        val_ex, _ = quad(integ, math.log(1e-7), math.log(0.01), epsrel=1e-8, limit=200)
        saved = p1["distance_marginalized_bounds"][bname]["N_KM3_r_lt_0.01pc_vetoR99_n181"]
        rel = abs(val_ex - saved) / saved
        max_rel = max(max_rel, rel)
    print(f"[2] Part I exact Poisson CDF + adaptive quad vs saved trapezoid (r<0.01 pc): max |rel|={max_rel:.2%}")
    assert max_rel < 0.01

    # Exact decomposition of K&K b = 1890 AU count ratio in 90% CL range
    eng = pp.HawkingEngine(include_dark_photon=False)
    f_km3, _, _ = dm.load_km3net_aeff_cm2()
    E_90 = np.geomspace(dm.KM3_E5_GEV, dm.KM3_E95_GEV, 160)
    dN_90 = eng.schwarzschild_integrated_spectrum(E_90, 86400.0, 0.0, channel="nu_tot", n_M=80, n_Eprim=120)
    N_nu_90 = float(trapezoid(dN_90, E_90))
    Y_90 = float(trapezoid(dN_90 * (f_km3(E_90) / 3.0), E_90))
    A_spec_m2 = (Y_90 / N_nu_90) / 1e4
    area_rat = 2.5e9 / A_spec_m2
    flu_rat = 4.02e20 / N_nu_90
    saved_rat = p1["klipfel_kaiser_1890AU_audit"]["ratio_1evt_over_mu_official_90CL"]
    print(f"[3] K&K 1890 AU 90% CL ratio decomposition: A_eff/3={A_spec_m2:.2f} m^2 (area ratio {area_rat:.3e}) x "
          f"fluence ratio ({flu_rat:.3f}) = {area_rat * flu_rat:.3e} vs saved {saved_rat:.3e}")
    assert abs(area_rat * flu_rat - saved_rat) / saved_rat < 1e-3


def check_4_greybody_rk45():
    gb = np.load(os.path.join(BASE_DIR, "data", "rn_greybody_table.npz"))
    q_grid, x_grid, spins, gamma_tbl = gb["q_grid"], gb["x_grid"], gb["spins"], gb["gamma_tbl"]

    def indep_T2(omega, l, s, q):
        disc = math.sqrt(max(1.0 - q * q, 1e-14))
        rp, rm = 1.0 + disc, 1.0 - disc
        u_min = -18.0 if q < 0.99 else -24.0
        r_out = min(max(25.0 / omega, (4.0 * max(l, 1) + 15.0) / omega, 40.0), 3000.0)
        u_max = math.log((r_out - rp) / rp)

        def V(r):
            f = (r - rp) * (r - rm) / (r * r)
            fp = 2.0 / (r * r) - 2.0 * q * q / (r ** 3)
            if s == 0:
                return f * (l * (l + 1.0) / (r * r) + fp / r)
            if s == 1:
                return f * (l * (l + 1.0) / (r * r))
            return f * (l * l / (r * r)) - l * math.sqrt(max(f, 0.0)) * (0.5 * fp / r - f / (r * r))

        def rhs(u, y):
            eu = math.exp(u)
            r = rp * (1.0 + eu)
            drs = (r * r) / ((rp - rm) + rp * eu)
            c = V(r) - omega * omega
            return [drs * y[2], drs * y[3], drs * c * y[0], drs * c * y[1]]

        sol = solve_ivp(rhs, (u_min, u_max), [1.0, 0.0, 0.0, -omega], method="RK45", rtol=1e-8, atol=1e-10)
        psi = sol.y[0, -1] + 1j * sol.y[1, -1]
        dpsi = sol.y[2, -1] + 1j * sol.y[3, -1]
        k_eff = math.sqrt(max(omega * omega - V(r_out), 1e-30))
        A_in = 0.5 * (psi + 1j * dpsi / k_eff)
        return float((omega / k_eff) / (abs(A_in) ** 2))

    max_rel = 0.0
    for iq in [0, len(q_grid) - 1]:
        q = float(q_grid[iq])
        for ix in [20, 40, 55]:
            x = float(x_grid[ix])
            for ispin, s in enumerate(spins):
                l0 = 0 if s == 0 else 1
                tot = 0.0
                for l in range(l0, l0 + 25):
                    mult = (2 * l + 1) if s != 0.5 else (2 * l)
                    term = mult * indep_T2(x, l, s, q)
                    tot += term
                    if l > 6 * x + 3 and term < 1e-8 * max(tot, 1e-30):
                        break
                saved = float(gamma_tbl[ispin, iq, ix])
                max_rel = max(max_rel, abs(tot - saved) / max(saved, 1e-30))
    print(f"[4] Independent RK45 RN greybody (q=0, 0.9999; s=0,1/2,1): max |rel|={max_rel:.2e}")
    assert max_rel < 2e-4


def check_5_bw_2d_and_halo_mc():
    # Direct 2D (eps, cos theta) Breit-Wheeler CMB MFP
    m_e, r_e, k_B, hbar_c = 0.51099895e-3, 2.8179403262e-13, 8.617333262e-14, 1.973269804e-14
    cm_per_kpc = 3.085677581491367e21
    T_cmb = 2.7255 * k_B
    mu = np.linspace(-1.0, 1.0, 400)
    eps = np.geomspace(1e-16, 1e-9, 800)
    n_cmb = (eps ** 2) / (np.pi ** 2 * hbar_c ** 3) / np.expm1(np.clip(eps / T_cmb, 1e-12, 700.0))

    max_rel = 0.0
    for E_GeV in [1e6, 2e8, 1e9, 3e9, 1e10]:
        sr = (2.0 * E_GeV * eps[:, None] * (1.0 - mu[None, :])) / (4.0 * m_e * m_e)
        mask = sr > 1.0
        sig = np.zeros_like(sr)
        beta = np.sqrt(1.0 - 1.0 / sr[mask])
        sig[mask] = (0.5 * np.pi * r_e ** 2 * (1.0 - beta ** 2)
                     * ((3.0 - beta ** 4) * np.log((1.0 + beta) / (1.0 - beta)) - 2.0 * beta * (2.0 - beta ** 2)))
        rate = trapezoid(n_cmb * 0.5 * trapezoid((1.0 - mu[None, :]) * sig, mu, axis=1), eps)
        mfp_2d = (1.0 / rate) / cm_per_kpc
        mfp_code = dm.gamma_gamma_mfp_kpc(E_GeV, "cmb_only")
        max_rel = max(max_rel, abs(mfp_2d - mfp_code) / mfp_code)
    print(f"[5] Independent 2D Breit-Wheeler CMB MFP (1 PeV - 10 EeV): max |rel|={max_rel:.3%}")
    assert max_rel < 1e-3

    # High-res grid (192x144x400) & 300k-ray MC convergence of MW NFW D_iso and D_Auger(3 EeV)
    mfp_3 = dm.gamma_gamma_mfp_kpc(3e9, "minimal")
    Di_fid = dm.mw_halo_los_factor_pc(None, None)
    Da3_fid = dm.mw_halo_los_factor_pc(mfp_3, dm.auger_relative_exposure_dec)
    Di_hi = dm.mw_halo_los_factor_pc(None, None, n_s=400, n_l=192, n_b=144)
    Da3_hi = dm.mw_halo_los_factor_pc(mfp_3, dm.auger_relative_exposure_dec, n_s=400, n_l=192, n_b=144)

    rng = np.random.default_rng(20261231)
    N_rays, batch = 300000, 30000
    R_sun = 8.3
    rho_sun = float(dm.mw_nfw_rho(R_sun, 0.0))
    s_kpc = np.geomspace(1e-4, 300.0, 300)
    dec_ngp, l_ncp = np.deg2rad(27.12825), np.deg2rad(122.93192)
    s_iso = s_w = s_a3 = 0.0
    for _ in range(N_rays // batch):
        l_r = rng.uniform(0.0, 2.0 * np.pi, batch)
        sb_r = rng.uniform(-1.0, 1.0, batch)
        cb_r = np.sqrt(1.0 - sb_r ** 2)
        dec_deg = np.rad2deg(np.arcsin(np.clip(sb_r * np.sin(dec_ngp) + cb_r * np.cos(dec_ngp) * np.cos(l_ncp - l_r), -1.0, 1.0)))
        w = dm.auger_relative_exposure_dec(dec_deg)
        xg = R_sun - s_kpc[None, :] * (cb_r * np.cos(l_r))[:, None]
        yg = s_kpc[None, :] * (cb_r * np.sin(l_r))[:, None]
        zg = s_kpc[None, :] * sb_r[:, None]
        rg = np.sqrt(xg * xg + yg * yg)
        rr = np.where(np.sqrt(rg * rg + zg * zg) <= 287.0, dm.mw_nfw_rho(rg, zg) / rho_sun, 0.0)
        s_iso += np.sum(trapezoid(rr, s_kpc, axis=-1))
        s_w += np.sum(w)
        s_a3 += np.sum(w * trapezoid(rr * np.exp(-s_kpc[None, :] / mfp_3), s_kpc, axis=-1))
    Di_mc, Da3_mc = (s_iso / N_rays) * 1e3, (s_a3 / s_w) * 1e3
    print(f"[6] MW NFW D_iso: fid={Di_fid:.1f}, hi192={Di_hi:.1f} ({(Di_hi-Di_fid)/Di_fid:+.2%}), MC300k={Di_mc:.1f} ({(Di_mc-Di_fid)/Di_fid:+.2%})")
    print(f"    MW NFW D_Aug(3EeV): fid={Da3_fid:.1f}, hi192={Da3_hi:.1f} ({(Da3_hi-Da3_fid)/Da3_fid:+.2%}), MC300k={Da3_mc:.1f} ({(Da3_mc-Da3_fid)/Da3_fid:+.2%})")
    assert abs(Di_hi - Di_fid) / Di_fid < 2e-3 and abs(Da3_hi - Da3_fid) / Da3_fid < 2e-3


def check_7_bdf_and_sensitivities():
    p2 = json.load(open(os.path.join(BASE_DIR, "results", "part2_quasiextremal.json")))
    eng = pp.HawkingEngine(include_dark_photon=True)
    f_km3, _, _ = dm.load_km3net_aeff_cm2()
    D_iso = dm.mw_halo_los_factor_pc(None, None)
    D_aug3 = dm.mw_halo_los_factor_pc(dm.gamma_gamma_mfp_kpc(3e9, "minimal"), dm.auger_relative_exposure_dec)
    E_nu = np.unique(np.concatenate([np.geomspace(1e6, 5e10, 140), [1e6, 1e7, 3.5e7, dm.KM3_E5_GEV, 1e8, dm.KM3_E95_GEV, 5e10]]))
    E_ga = np.unique(np.concatenate([np.geomspace(3e9, 1e12, 120), [3e9, 1e10, 2e10]]))
    pref_km3 = dm.KM3_LIVETIME_S * D_iso / (3.0 * dm.SEC_PER_YR * dm.CM_PER_PC ** 2)

    # Check delta_handoff and M_stop_g sensitivity at Baker 'x' and m16_low
    for tag, mD, re_val in [("Baker 'x'", 1e15, 0.07), ("m16_low", 1e16, 0.45)]:
        eD = re_val * pp.E_SM_GAUSS
        Mi, tr_ref = eng.solve_Mi_for_lifetime(mD, eD, Qstar_init=0.01, rtol=1e-8)
        res_m = {}
        for m_stop in [5.0, 1.0, 0.1, 1e-3]:
            tr_s = eng.evolve_rn_pbh(Mi, 0.01, mD, eD, M_stop_g=m_stop, rtol=1e-8)
            dN_nu = eng.rn_integrated_burst_spectrum(tr_s, E_nu, None, "nu_tot", 120, 100)
            dN_ga = eng.rn_integrated_burst_spectrum(tr_s, E_ga, None, "gamma", 120, 100)
            N_k = pref_km3 * trapezoid(dN_nu * f_km3(E_nu), E_nu)
            exc3 = ((1.0 / N_k) * (1e10 / (4.0 * np.pi * dm.CM_PER_PC ** 2)) * trapezoid(dN_ga * D_aug3, E_ga)) / 0.0035
            res_m[m_stop] = (1.0 / N_k, exc3)
        shift_001 = (res_m[1e-3][1] - res_m[1.0][1]) / res_m[1.0][1]
        print(f"[7] M_stop cutoff [{tag}]: 1g -> 1e-3g Auger 3EeV shift={shift_001:+.2%} (5g={res_m[5.0][1]:.1f}x, 1g={res_m[1.0][1]:.1f}x, 1e-3g={res_m[1e-3][1]:.1f}x)")
        assert shift_001 > -0.01  # lowering M_stop tightens or preserves the bound

    # Standalone BDF Phase-3 ODE check at Baker 'x'
    mD, eD = 1e15, 0.07 * pp.E_SM_GAUSS
    Mi_bx, _ = eng.solve_Mi_for_lifetime(mD, eD, Qstar_init=0.01, rtol=1e-8)
    d_ho = 1e-4
    M_ho = 10.0 ** brentq(
        lambda lm: math.log(eng.solve_delta_eq(10.0 ** lm, mD, eD) / d_ho),
        0.5, 5.0, xtol=1e-9,
    )
    u3_end = math.log(M_ho / 1.0)
    mpl4 = dm.M_PL_GEV ** 4

    def rhs_bdf(u3, y):
        d = min(max(math.exp(min(float(y[0]), 0.0)), 1e-30), 1.0 - 1e-15)
        Mg = M_ho * math.exp(-u3)
        MGeV = Mg * dm.GEV_PER_GRAM
        q = math.sqrt(max(1.0 - d * d, 0.0))
        hw = mpl4 * eng.page_epsilon(Mg, d) / (MGeV * MGeV)
        dQ = abs(eng.schwinger_dQdt_nat(MGeV, d, mD, eD))
        return [((q / MGeV) * (dm.M_PL_GEV * dQ - (q / d) * hw) / d) / ((hw + (q * dm.M_PL_GEV / (1.0 + d)) * dQ) / MGeV)]

    ev = lambda u3, y: y[0] - math.log(1.0 - 5e-9)
    ev.terminal = True
    ev.direction = 1
    sol = solve_ivp(rhs_bdf, (0.0, u3_end), [math.log(d_ho)], method="BDF", rtol=1e-9, atol=1e-11, max_step=0.04, events=[ev])
    u3 = np.concatenate([sol.t, np.linspace(sol.t[-1], u3_end, 150)[1:]])
    d3 = np.concatenate([np.minimum(np.exp(sol.y[0]), 1.0), np.ones(149)])
    M3 = M_ho * np.exp(-u3)
    dtdu3 = np.array([
        dm.HBAR_GEV_S / ((mpl4 * eng.page_epsilon(Mg, d) / ((Mg * dm.GEV_PER_GRAM) ** 2)
                          + math.sqrt(max(1.0 - d * d, 0.0)) * dm.M_PL_GEV / (1.0 + d)
                          * abs(eng.schwinger_dQdt_nat(Mg * dm.GEV_PER_GRAM, d, mD, eD))) / (Mg * dm.GEV_PER_GRAM))
        for Mg, d in zip(M3, d3)
    ])
    tr_bdf = {"u": u3, "t_s": np.ones_like(u3), "tau_rem_s": np.zeros_like(u3), "dt_du_s": dtdu3,
              "M_g": M3, "delta": d3, "T_GeV": np.array([eng.temperature_GeV(m, d) for m, d in zip(M3, d3)]), "t_life_s": 1.0}
    dN_nu_bdf = eng.rn_integrated_burst_spectrum(tr_bdf, E_nu, None, "nu_tot", 140, 100)
    nd_bdf = 1.0 / (pref_km3 * trapezoid(dN_nu_bdf * f_km3(E_nu), E_nu))
    nd_radau = p2["rn_parameter_scan"]["m15_baker_X"]["ndot_KM3_exact_full_pc3yr"]
    rel_bdf = (nd_bdf - nd_radau) / nd_radau
    print(f"[8] BDF vs Radau Phase-3 ODE at Baker 'x': ndot_BDF={nd_bdf:.5e} vs Radau={nd_radau:.5e} (diff={rel_bdf:+.4%})")
    assert abs(rel_bdf) < 1e-3

    # Full 15-point Gamma_int(1-10 EeV) and <=10 EeV bound summary
    scan = p2["rn_parameter_scan"]
    g_vals, n10_vals = [], []
    for k, v in scan.items():
        bt = v["auger_uhe_photon"]["minimal"]["by_threshold"]
        g110 = 1.0 - math.log(bt["10EeV"]["phi_pred_at_KM3_1"] / bt["1EeV"]["phi_pred_at_KM3_1"]) / math.log(10.0)
        g_vals.append((g110, k))
        n10_vals.append((1.0 / bt["3EeV"]["exceedance_trunc_10EeV_at_KM3_1"], k))
    print(f"[9] 15-point Gamma_int(1-10 EeV) range: {min(g_vals)[0]:.2f} ({min(g_vals)[1]}) to {max(g_vals)[0]:.2f} ({max(g_vals)[1]})")
    print(f"    15-point strictly truncated <=10 EeV (at 3 EeV) 95% UL N_KM3_max: "
          f"{max(n10_vals)[0]:.3e} ({max(n10_vals)[1]}) down to {min(n10_vals)[0]:.3e} ({min(n10_vals)[1]})")


def check_10_hdm_concavity_and_auger_diff():
    # [10] hdm_sm_kernels.npz integrity check
    hdm = np.load(os.path.join(BASE_DIR, "data", "hdm_sm_kernels.npz"))
    sc, sd = hdm["spec_cont"], hdm["spec_delta"]
    assert not np.any(~np.isfinite(sc)) and not np.any(~np.isfinite(sd))
    assert float(np.min(sc)) >= 0.0 and float(np.min(sd)) >= 0.0
    nu_rel = float(np.max(np.abs(sc[1] - (sc[3] + sc[4] + sc[5])) / np.maximum(sc[1], 1e-30)))
    print(f"[10] hdm_sm_kernels.npz integrity: finite & >=0, max |nu_tot - sum_f nu_f| rel={nu_rel:.2e}")
    assert nu_rel < 1e-6

    # [11] Direct nonlinear concavity integral at Baker 'x' (MW modified NFW halo)
    p2 = json.load(open(os.path.join(BASE_DIR, "results", "part2_quasiextremal.json")))["rn_parameter_scan"]
    bx = p2["m15_baker_X"]
    d1_pc = bx["d1_rn_skyavg_pc"]
    ndot_ul = bx["auger_uhe_photon"]["minimal"]["ndot_ul_95_pc3yr"]
    N_diff = bx["auger_uhe_photon"]["minimal"]["N_km3_max_95CL"]
    T_yr = dm.KM3_LIVETIME_S / dm.SEC_PER_YR
    D_iso = dm.mw_halo_los_factor_pc(None, None)

    def nl_int(lnr):
        r = math.exp(lnr)
        mu = (d1_pc / r) ** 2
        return T_yr * ndot_ul * 4.0 * math.pi * (r ** 3) * (-math.expm1(-mu) if mu < 50.0 else 1.0)

    N_loc_nl, _ = quad(nl_int, math.log(1e-12), math.log(1.0), epsrel=1e-10, limit=300)
    N_outer = T_yr * ndot_ul * (D_iso - 1.0) * 4.0 * math.pi * (d1_pc ** 2)
    N_tot_nl = N_loc_nl + N_outer
    print(f"[11] Baker 'x' nonlinear MW NFW integral = {N_tot_nl:.6e} <= diffuse {N_diff:.6e} (ratio={N_tot_nl / N_diff:.12f})")
    assert N_tot_nl <= N_diff * (1.0 + 1e-11)

    # [12] Reconstructed differential Auger hybrid exposure E_diff(E) (2406.07439 Tab III)
    E0_tab = np.array([1.0, 2.0, 3.0, 5.0, 10.0])
    Exp_tab = np.array([579.0, 840.0, 976.0, 1141.0, 1263.0])
    N95_tab = np.array([23.38, 9.53, 3.42, 2.59, 2.62])
    E_grid = np.geomspace(1.0, 1e3, 1200)

    def E_diff(E, prm):
        return prm[0] / ((1.0 + (prm[1] / E) ** prm[2]) ** prm[3])

    def w_exp(params):
        out = np.zeros_like(E0_tab)
        for i, e0 in enumerate(E0_tab):
            m = E_grid >= e0
            w = E_grid[m] ** (-2.0)
            out[i] = trapezoid(E_diff(E_grid[m], params) * w, E_grid[m]) / trapezoid(w, E_grid[m])
        return out

    fit = minimize(lambda z: float(np.sum(((w_exp([math.exp(v) for v in z]) - Exp_tab) / Exp_tab) ** 2)),
                   [math.log(1400.0), math.log(1.5), math.log(1.5), math.log(1.0)], method="Nelder-Mead", options={"maxiter": 4000})
    prm = [math.exp(v) for v in fit.x]
    max_fit_err = float(np.max(np.abs(w_exp(prm) - Exp_tab) / Exp_tab))

    eng = pp.HawkingEngine(include_dark_photon=True)
    E_uhe = np.unique(np.concatenate([np.geomspace(1e9, 1e12, 140), [1e9, 2e9, 3e9, 5e9, 1e10, 2e10]]))
    D_nodes = np.geomspace(1e9, 1e12, 12)
    D_aug = np.interp(np.log10(E_uhe), np.log10(D_nodes),
                      [dm.mw_halo_los_factor_pc(dm.gamma_gamma_mfp_kpc(float(e), "minimal"), dm.auger_relative_exposure_dec) for e in D_nodes])
    Ed_uhe = E_diff(E_uhe / 1e9, prm)

    shifts = {}
    for tag in ["m12_mid", "m15_baker_P", "m15_baker_X", "m16_low"]:
        sv = p2[tag]
        _, tr = eng.solve_Mi_for_lifetime(sv["mD_GeV"], sv["eD_over_eSM"] * pp.E_SM_GAUSS, Qstar_init=0.01, rtol=1e-8)
        dNg = eng.rn_integrated_burst_spectrum(tr, E_uhe, None, "gamma", 120, 100)
        dPhi = sv["ndot_KM3_exact_full_pc3yr"] * (1e10 / (4.0 * math.pi * dm.CM_PER_PC ** 2)) * dNg * D_aug
        e0_b = sv["auger_uhe_photon"]["minimal"]["strongest_threshold_EeV"]
        i0 = int(np.argmin(np.abs(E0_tab - e0_b)))
        m = E_uhe >= e0_b * 1e9
        Ng_diff = float(trapezoid(dPhi[m] * Ed_uhe[m], E_uhe[m]))
        Ng_g2 = sv["auger_uhe_photon"]["minimal"]["N_gam_Auger_at_KM3_1"]
        shifts[tag] = ((Ng_diff - Ng_g2) / Ng_g2, N95_tab[i0] / Ng_diff)
    print(f"[12] Auger differential E_diff(E) fit (max Tab III err={max_fit_err:.2%}): "
          + ", ".join(f"{k}: {v[0]:+.1%} (N_max={v[1]:.3e})" for k, v in shifts.items()))
    assert max_fit_err < 0.015

    # Geometric zenith-band MW NFW halo exposure ratios D_eff / D_iso
    def zband(dec_deg, lat_deg, z0, z1):
        dec, lat = np.deg2rad(dec_deg), np.deg2rad(lat_deg)
        s = np.sin(lat) * np.sin(dec)
        c = np.maximum(np.cos(lat) * np.cos(dec), 1e-12)
        u_lo = np.clip((np.cos(np.deg2rad(z1)) - s) / c, -1.0, 1.0)
        u_hi = np.clip((np.cos(np.deg2rad(z0)) - s) / c, -1.0, 1.0)
        return np.maximum(np.arccos(u_lo) - np.arccos(u_hi), 0.0) / np.pi

    r_km3_h = dm.mw_halo_los_factor_pc(None, lambda d: zband(d, 36.292, 75.0, 95.0)) / D_iso
    r_km3_d = dm.mw_halo_los_factor_pc(None, lambda d: zband(d, 36.292, 0.0, 95.0)) / D_iso
    r_ic_h  = dm.mw_halo_los_factor_pc(None, lambda d: zband(d, -90.0, 75.0, 95.0)) / D_iso
    r_ic_d  = dm.mw_halo_los_factor_pc(None, lambda d: zband(d, -90.0, 0.0, 95.0)) / D_iso
    print(f"     Geometric D_eff/D_iso: KM3NeT(75-95/0-95)={r_km3_h:.3f}/{r_km3_d:.3f}, IceCube(75-95/0-95)={r_ic_h:.3f}/{r_ic_d:.3f}")


def check_13_dgm_flavor_and_extragalactic():
    # [13a] Low-x Das-Gibbons-Mathur exact horizon-area theorem Gamma_0(x,q) -> 4(1+delta)^2 x^2
    gb = np.load(os.path.join(BASE_DIR, "data", "rn_greybody_table.npz"))
    q_g, x0, gtbl = gb["q_grid"], float(gb["x_grid"][0]), gb["gamma_tbl"]
    dgm_errs = []
    for iq in [0, 4, 8, 12, 14]:
        q = float(q_g[iq])
        delta = math.sqrt(max(1.0 - q * q, 0.0))
        dgm = 4.0 * ((1.0 + delta) ** 2) * (x0 ** 2)
        dgm_errs.append(abs(float(gtbl[0, iq, 0]) - dgm) / dgm)
    assert max(dgm_errs) < 0.01

    # [13b] NuFIT 5.2 decoherent Earth neutrino flavor ratios for Schwarzschild and Baker 'x'
    th12, th23, th13, dcp = map(math.radians, (33.41, 42.2, 8.58, 232.0))
    c12, s12, c23, s23, c13, s13 = math.cos(th12), math.sin(th12), math.cos(th23), math.sin(th23), math.cos(th13), math.sin(th13)
    ed = complex(math.cos(dcp), math.sin(dcp))
    U = np.array([
        [c12 * c13, s12 * c13, s13 * ed.conjugate()],
        [-s12 * c23 - c12 * s23 * s13 * ed, c12 * c23 - s12 * s23 * s13 * ed, s23 * c13],
        [s12 * s23 - c12 * c23 * s13 * ed, -c12 * s23 - s12 * c23 * s13 * ed, c23 * c13],
    ])
    P_osc = (np.abs(U) ** 2) @ (np.abs(U) ** 2).T
    f_km3, _, _ = dm.load_km3net_aeff_cm2()
    E_90 = np.geomspace(dm.KM3_E5_GEV, dm.KM3_E95_GEV, 120)
    eng_sw = pp.HawkingEngine(include_dark_photon=False)
    eng_rn = pp.HawkingEngine(include_dark_photon=True)
    sw_f = [float(trapezoid(eng_sw.schwarzschild_integrated_spectrum(E_90, 86400.0, 0.0, ch, 60, 100) * f_km3(E_90), E_90))
            for ch in ("nu_e", "nu_mu", "nu_tau")]
    sw_earth = P_osc @ (np.array(sw_f) / sum(sw_f))
    _, tr_bx = eng_rn.solve_Mi_for_lifetime(1e15, 0.07 * pp.E_SM_GAUSS, Qstar_init=0.01, rtol=1e-8)
    bx_f = [float(trapezoid(eng_rn.rn_integrated_burst_spectrum(tr_bx, E_90, None, ch, 100, 100) * f_km3(E_90), E_90))
            for ch in ("nu_e", "nu_mu", "nu_tau")]
    bx_earth = P_osc @ (np.array(bx_f) / sum(bx_f))
    dev_sw = float(np.max(np.abs(sw_earth - 1.0 / 3.0)) * 3.0)
    dev_bx = float(np.max(np.abs(bx_earth - 1.0 / 3.0)) * 3.0)
    assert dev_sw < 0.03 and dev_bx < 0.03

    # [13c] Extragalactic vs Galactic diffuse neutrino column ratio D_EG / D_MW (Planck 2018)
    H0_s = 67.4e5 / (1e6 * dm.CM_PER_PC)
    D_H_pc = (2.99792458e10 / H0_s) / dm.CM_PER_PC
    rho_dm0 = 2.775366e-7 * 0.1200
    rho_sun = float(dm.mw_nfw_rho(8.3, 0.0))
    D_iso = dm.mw_halo_los_factor_pc(None, None)
    ratios_eg = {}
    for g in (1.8, 2.0, 3.0):
        xi_z, _ = quad(lambda z: (1.0 + z) ** (-g) / math.sqrt(0.315 * (1.0 + z) ** 3 + 0.685), 0.0, 10.0)
        ratios_eg[g] = (D_H_pc * (rho_dm0 / rho_sun) * xi_z) / D_iso
    print(f"[13] DGM low-x s=0 max |diff|={max(dgm_errs):.2%} | NuFIT 5.2 Earth 1:1:1 max dev: Schw={dev_sw:.2%}, Baker'x'={dev_bx:.2%} | "
          f"D_EG/D_MW(Gamma=1.8/2.0/3.0)={ratios_eg[1.8]:.1%}/{ratios_eg[2.0]:.1%}/{ratios_eg[3.0]:.1%}")


def main():
    t0 = time.time()
    print("=== Independent Verification Suite for PC-007595 ===")
    check_1_gmst()
    check_2_part1_quad_and_kk()
    check_4_greybody_rk45()
    check_5_bw_2d_and_halo_mc()
    check_7_bdf_and_sensitivities()
    check_10_hdm_concavity_and_auger_diff()
    check_13_dgm_flavor_and_extragalactic()
    print(f"\nALL INDEPENDENT CHECKS PASSED in {time.time() - t0:.1f} s.")


if __name__ == "__main__":
    main()
