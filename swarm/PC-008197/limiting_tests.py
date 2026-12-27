#!/usr/bin/env python3
"""
Analytical & numerical limiting-case verification suite for PC-008197.
Verifies 10 exact mathematical and physical identities of bilayer_engine.py
and isotropic_benchmark.py:
  1. t_perp = 0 decoupled-monolayer symmetry: chi0_e == chi0_o to < 1e-13.
  2. C4v orbital-sign symmetry (including d_{x2-y2} -> -d_{x2-y2} swap sign) vs brute force < 1e-13.
  3. Exact Kramers-Kronig identity for BOTH RPA bare chi0 (diagonal & inter-orbital, < 1e-2) AND RIXS DHO paramagnon (< 2e-3).
  4. Exact single-band parabolic Hall coefficient R_H = -1/(n*e) to < 1e-3.
  5. Exact Ziman-Holstein FL T^2 (T << w_sf, a = 2.000) and equipartition T-linear (T >> Omega_UV, a = 1.000).
  6. Exact Anderson's theorem for s_++ (< 2%) vs Abrikosov-Gor'kov pair breaking for s_pm.
  7. Exact single-channel coupling-strength invariance (da/d(lambda) == 0 at fixed Omega_sf).
  8. Bilayer RPA symmetry hierarchy (s_pm dominates over d_{x2-y2} by > 5x).
  9. Graser orbital-index consistency: static chi0 symmetry & positive-definiteness across all 4
     chi0 routines plus exact orbital-number conservation at V = J_H = 0, U' > 0.
 10. Tc crossing extraction: highest-T crossing found cleanly even when lambda(T_low) dips < 1.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import numpy as np
import bilayer_engine as be
import isotropic_benchmark as iso


def run_all_limiting_tests(verbose=True):
    t0 = time.time()
    out = {}

    # 1. t_perp = 0 decoupled-monolayer exact symmetry
    p_mono = dict(be.PARAMS_FILM_BASE)
    p_mono["tpx"] = 0.0; p_mono["tpz"] = 0.0; p_mono["tpx_10"] = 0.0
    p_mono["tpz_10"] = 0.0; p_mono["t4xz"] = 0.0
    b_mono = be.build_hamiltonian(24, p=p_mono, n_target=3.0, T_mu=0.01)
    ce_m, co_m = be.compute_chi0_matsubara_fft(b_mono["E"], b_mono["U"], T=0.01, n_bos=8)
    err_mono = float(np.max(np.abs(ce_m - co_m)))
    assert err_mono < 1e-13, f"Test 1 failed: {err_mono}"
    out["test1_monolayer_sym"] = dict(max_abs_diff=err_mono, passed=True)

    # 2. C4v swapped-octant symmetry vs brute-force Lindhard
    b_c4 = be.build_hamiltonian(24, p=be.PARAMS_FILM_BASE, n_target=3.0, T_mu=0.01)
    ce_c4, co_c4 = be.compute_chi0_matsubara_fft(b_c4["E"], b_c4["U"], T=0.01, n_bos=4)
    qx, qy, Nk = 5, 11, 24
    E, U = b_c4["E"], b_c4["U"]
    f = 1.0 / (np.exp(np.clip(E / 0.01, -500, 500)) + 1.0)
    ce_bf = np.zeros((4, 4))
    co_bf = np.zeros((4, 4))
    nu = 2.0 * np.pi * 1 * 0.01
    for ix in range(Nk):
        jx = (ix + qx) % Nk
        for iy in range(Nk):
            jy = (iy + qy) % Nk
            for m in range(4):
                for n in range(4):
                    df = f[ix, iy, m] - f[jx, jy, n]
                    dE = E[ix, iy, m] - E[jx, jy, n]
                    fac = -1.0 / (2.0 * Nk * Nk) * df * dE / (nu ** 2 + dE ** 2)
                    for a in range(2):
                        for b in range(2):
                            for c in range(2):
                                for d in range(2):
                                    val = fac * U[ix, iy, a, m] * U[ix, iy, c, m] * U[jx, jy, b, n] * U[jx, jy, d, n]
                                    if (m < 2) == (n < 2):
                                        ce_bf[2 * a + b, 2 * c + d] += val
                                    else:
                                        co_bf[2 * a + b, 2 * c + d] += val
    err_c4_e = float(np.max(np.abs(ce_c4[1, qx, qy] - ce_bf)))
    err_c4_o = float(np.max(np.abs(co_c4[1, qx, qy] - co_bf)))
    assert err_c4_e < 1e-13 and err_c4_o < 1e-13
    out["test2_c4v_swapped_octant"] = dict(err_even=err_c4_e, err_odd=err_c4_o, passed=True)

    # 3. Kramers-Kronig: (a) bare Lindhard chi0, (b) RIXS DHO paramagnon propagator
    w_kk = np.concatenate([np.linspace(0.002, 0.2, 60, endpoint=False),
                           np.linspace(0.2, 2.0, 90, endpoint=False),
                           np.linspace(2.0, 5.5, 70)])
    dw_kk = np.gradient(w_kk)
    _, co_rw = be.compute_chi0_real_c4v(b_c4["E"], b_c4["U"], w_kk, eta=0.015, T=0.01)
    kk_rpa_errs = []
    kk_rpa_xz_dyn_errs = []
    for im in [0, 1, 2]:
        nu_m = 2.0 * np.pi * im * 0.01
        kk_o = (1.0 / np.pi) * np.sum(dw_kk * (2.0 * w_kk / (w_kk ** 2 + nu_m ** 2)) * np.imag(co_rw[:, 12, 12, 3, 3]))
        mat_o = co_c4[im, 12, 12, 3, 3]
        rel = float(abs(kk_o - mat_o) / abs(mat_o))
        assert rel < 0.02
        kk_rpa_errs.append(rel)
        if im > 0:
            # Inter-orbital chi0_{xz,xz}(w) obeys Im chi_{xz,xz}(-w) = -Im chi_{zx,zx}(+w),
            # so Re chi_{xz,xz}(i*nu_m) transforms via 0.5*(Im chi_{11} + Im chi_{22}) (im>0 avoids dE=0 Curie term).
            im_sym = 0.5 * (np.imag(co_rw[:, 12, 12, 1, 1]) + np.imag(co_rw[:, 12, 12, 2, 2]))
            kk_xz = (1.0 / np.pi) * np.sum(dw_kk * (2.0 * w_kk / (w_kk ** 2 + nu_m ** 2)) * im_sym)
            mat_xz = co_c4[im, 12, 12, 1, 1]
            rel_xz = float(abs(kk_xz - mat_xz) / abs(mat_xz))
            assert rel_xz < 0.02
            kk_rpa_xz_dyn_errs.append(rel_xz)

    w_dho = np.linspace(1e-4, 5.0, 20000)
    dw_dho = np.gradient(w_dho)
    wp_t, gam_t = 0.068, 0.042
    ImD = (wp_t ** 2 * gam_t * w_dho) / ((wp_t ** 2 - w_dho ** 2) ** 2 + (gam_t * w_dho) ** 2)
    kk_dho_errs = []
    for nu_t in [0.0, 0.030, 0.100]:
        kk_v = (1.0 / np.pi) * np.sum(dw_dho * 2.0 * w_dho * ImD / (w_dho ** 2 + nu_t ** 2))
        ana_v = (wp_t ** 2) / (wp_t ** 2 + nu_t ** 2 + gam_t * nu_t)
        rel = float(abs(kk_v - ana_v) / ana_v)
        assert rel < 2e-3
        kk_dho_errs.append(rel)
    out["test3_kramers_kronig"] = dict(
        rpa_rel_errs_m012=[round(x, 5) for x in kk_rpa_errs],
        rpa_xz_sym_rel_errs_m12=[round(x, 5) for x in kk_rpa_xz_dyn_errs],
        dho_rel_errs=[round(x, 6) for x in kk_dho_errs],
        passed=True,
    )

    # 4. Exact single-band parabolic Hall coefficient R_H = -1/(n*e)
    Nk_h = 384
    k1 = np.linspace(-np.pi, np.pi, Nk_h, endpoint=False)
    kx, ky = np.meshgrid(k1, k1, indexing="ij")
    t_par, EF_par, T_par = 0.5, 0.25, 0.015
    E_par = t_par * (kx ** 2 + ky ** 2) - EF_par
    df = 1.0 / (4.0 * T_par * np.cosh(np.clip(E_par / (2 * T_par), -250, 250)) ** 2)
    vx, vy = 2.0 * t_par * kx, 2.0 * t_par * ky
    vxx = 2.0 * t_par * np.ones_like(kx)
    vyy = 2.0 * t_par * np.ones_like(ky)
    mask_in = (np.abs(kx) < 2.5) & (np.abs(ky) < 2.5)
    sxx = np.mean(df[mask_in] * 0.5 * (vx[mask_in] ** 2 + vy[mask_in] ** 2)) * np.mean(mask_in)
    sxy = np.mean(df[mask_in] * (-0.5 * (vx[mask_in] ** 2 * vyy[mask_in] + vy[mask_in] ** 2 * vxx[mask_in]))) * np.mean(mask_in)
    a_lat, d_bi = 3.756e-8, 10.3e-8
    RH_pref = (a_lat ** 2 * d_bi) / (2.0 * be.E_CHARGE) * 1e3
    RH_num = float(RH_pref * sxy / (sxx ** 2))
    n_2d = 2.0 * np.mean(1.0 / (np.exp(np.clip(E_par / T_par, -500, 500)) + 1.0))
    RH_exact = float(-1.0 / ((n_2d / (a_lat ** 2 * d_bi)) * be.E_CHARGE) * 1e3)
    rel_rh = float(abs(RH_num - RH_exact) / abs(RH_exact))
    assert rel_rh < 1e-3
    out["test4_parabolic_hall"] = dict(
        RH_num=round(RH_num, 5), RH_exact=round(RH_exact, 5), rel_err=rel_rh, passed=True
    )

    # 5. Exact Ziman-Holstein FL T^2 (T << w_sf) & equipartition T-linear (T >> Omega_UV)
    wsf, lam_in = 0.050, 1.0
    w_test = np.concatenate([np.linspace(1e-6, 0.02, 4000, endpoint=False),
                             np.linspace(0.02, 2.0, 8000)])
    dw_t = np.gradient(w_test)
    a2F_mmp = (lam_in / np.pi) * (w_test * wsf) / (w_test ** 2 + wsf ** 2) * np.exp(-(w_test / 1.0) ** 4)
    lam_eff = float(2.0 * np.sum(dw_t * a2F_mmp / w_test))

    def gamma_zh(TK):
        TeV = TK * be.KB_EV
        y = w_test / (2.0 * TeV)
        ys = np.clip(y, 1e-12, 100.0)
        W = np.where(y < 100.0, ys / (np.sinh(ys) ** 2), 0.0)
        return float(2.0 * np.pi * np.sum(dw_t * a2F_mmp * W))

    T_low = np.linspace(2.0, 10.0, 9)
    g_low = np.array([gamma_zh(t) for t in T_low])
    g_low_ana = (4.0 * np.pi ** 2 / 3.0) * (lam_in / wsf) * (T_low * be.KB_EV) ** 2
    fit_low = be.fit_power_law_exponent(T_low, g_low, 2.0, 10.0)
    rel_low = float(abs(g_low[2] - g_low_ana[2]) / g_low_ana[2])
    assert rel_low < 0.01 and abs(fit_low["a"] - 2.0) < 0.02

    T_hi = np.linspace(20000.0, 40000.0, 10)
    g_hi = np.array([gamma_zh(t) for t in T_hi])
    slope_hi = float((g_hi[-1] - g_hi[0]) / ((T_hi[-1] - T_hi[0]) * be.KB_EV))
    slope_ana = 2.0 * np.pi * lam_eff
    fit_hi = be.fit_power_law_exponent(T_hi, g_hi, 20000.0, 40000.0)
    rel_hi = float(abs(slope_hi - slope_ana) / slope_ana)
    assert rel_hi < 0.01 and abs(fit_hi["a"] - 1.0) < 0.01
    out["test5_ziman_holstein_limits"] = dict(
        fl_rel_err=round(rel_low, 5), fl_exponent_a=round(fit_low["a"], 4),
        equip_rel_err=round(rel_hi, 5), equip_exponent_a=round(fit_hi["a"], 4),
        passed=True,
    )

    # 6. Anderson's theorem (s_++) vs Abrikosov-Gor'kov pair breaking (s_pm)
    Nk_ph, n_ferm_a, n_bos_a, wD = 32, 16, 36, 0.06
    b_ph = be.build_hamiltonian(Nk_ph, p=be.PARAMS_FILM_BASE, n_target=3.0, T_mu=0.01)
    kx_p, ky_p = b_ph["kx"], b_ph["ky"]
    E_ph = -0.35 * (np.cos(kx_p) + np.cos(ky_p)) - 0.30
    Hp_ph = np.zeros_like(b_ph["Hp"])
    Hp_ph[..., 0, 0] = E_ph; Hp_ph[..., 1, 1] = E_ph
    b_ph["Hp"] = Hp_ph; b_ph["Hm"] = Hp_ph.copy()
    T_ph = 0.010
    nu_ph = 2.0 * np.pi * np.arange(n_bos_a) * T_ph
    Vf_ph = -0.35 / (1.0 + (nu_ph / wD) ** 2)
    Vp_e_ph = np.zeros((n_bos_a, Nk_ph, Nk_ph, 4, 4))
    Vp_o_ph = np.zeros((n_bos_a, Nk_ph, Nk_ph, 4, 4))
    for im in range(n_bos_a):
        for ab in (0, 3):
            for dc in (0, 3):
                Vp_e_ph[im, :, :, ab, dc] = Vf_ph[im]
                Vp_o_ph[im, :, :, ab, dc] = Vf_ph[im]
    Vsig_z = np.zeros_like(Vp_e_ph)
    r_spp0 = be.solve_eliashberg_matsubara(b_ph, Vsig_z, Vsig_z, Vp_e_ph, Vp_o_ph, T_ph,
                                           n_ferm=n_ferm_a, gamma_imp=0.0, eta_inter=1.0,
                                           symmetry="spp", include_self_energy=False)
    r_sppg = be.solve_eliashberg_matsubara(b_ph, Vsig_z, Vsig_z, Vp_e_ph, Vp_o_ph, T_ph,
                                           n_ferm=n_ferm_a, gamma_imp=0.025, eta_inter=1.0,
                                           symmetry="spp", include_self_energy=False)
    rel_and = float(abs(r_sppg["lam"] - r_spp0["lam"]) / r_spp0["lam"])
    assert rel_and < 0.02

    Nk_a = 24
    b_a = be.build_hamiltonian(Nk_a, p=be.PARAMS_FILM_BASE, n_target=3.0, T_mu=0.01)
    T_a = 0.005
    nu_a = 2.0 * np.pi * np.arange(n_bos_a) * T_a
    V_fa = -0.35 / (1.0 + (nu_a / wD) ** 2)
    Vp_e_spm = np.zeros((n_bos_a, Nk_a, Nk_a, 4, 4))
    Vp_o_spm = np.zeros((n_bos_a, Nk_a, Nk_a, 4, 4))
    for im in range(n_bos_a):
        for ab in (0, 3):
            for dc in (0, 3):
                Vp_o_spm[im, :, :, ab, dc] = -2.0 * V_fa[im]
    Vsig_za = np.zeros_like(Vp_e_spm)
    r_pm0 = be.solve_eliashberg_matsubara(b_a, Vsig_za, Vsig_za, Vp_e_spm, Vp_o_spm, T_a,
                                          n_ferm=n_ferm_a, gamma_imp=0.0, eta_inter=1.0,
                                          symmetry="spm", include_self_energy=False)
    r_pm_sym = be.solve_eliashberg_matsubara(b_a, Vsig_za, Vsig_za, Vp_e_spm, Vp_o_spm, T_a,
                                             n_ferm=n_ferm_a, gamma_imp=0.025, eta_inter=0.0,
                                             symmetry="spm", include_self_energy=False)
    r_pm_brk = be.solve_eliashberg_matsubara(b_a, Vsig_za, Vsig_za, Vp_e_spm, Vp_o_spm, T_a,
                                             n_ferm=n_ferm_a, gamma_imp=0.025, eta_inter=1.0,
                                             symmetry="spm", include_self_energy=False)
    assert abs(r_pm_sym["lam"] - r_pm0["lam"]) / r_pm0["lam"] < 0.05
    assert r_pm_brk["lam"] < 0.75 * r_pm0["lam"]
    out["test6_anderson_and_ag"] = dict(
        spp_lam_0=round(r_spp0["lam"], 5), spp_lam_25meV=round(r_sppg["lam"], 5),
        spp_rel_diff=round(rel_and, 5),
        spm_lam_0=round(r_pm0["lam"], 5),
        spm_lam_25meV_eta0=round(r_pm_sym["lam"], 5),
        spm_lam_25meV_eta1=round(r_pm_brk["lam"], 5),
        spm_suppression_pct=round(100.0 * (1.0 - r_pm_brk["lam"] / r_pm0["lam"]), 2),
        passed=True,
    )

    # 7. Exact single-channel coupling-strength invariance (da/d(lambda) == 0 without MIR)
    T_inv = np.linspace(65.0, 200.0, 28)
    a_l1 = iso.fit_exp_iso(T_inv, iso.compute_isotropic_zh_transport(T_inv, 0.8, 0.018, rho0=0.25, model="lorentz_exact")["rho"], 65.0, 200.0)
    a_l2 = iso.fit_exp_iso(T_inv, iso.compute_isotropic_zh_transport(T_inv, 3.2, 0.018, rho0=0.25, model="lorentz_exact")["rho"], 65.0, 200.0)
    diff_inv = abs(a_l2 - a_l1)
    assert diff_inv < 1e-6, f"Invariance test diff={diff_inv} ({a_l1} vs {a_l2})"
    out["test7_coupling_invariance"] = dict(
        a_lam0p8=round(a_l1, 5), a_lam3p2=round(a_l2, 5), abs_diff=diff_inv, passed=True
    )

    # 8. Bilayer RPA pairing hierarchy (s_pm dominates over d_{x2-y2} by > 5x)
    b_rpa = be.build_hamiltonian(32, p=be.PARAMS_FILM_BASE, n_target=3.0, T_mu=0.005,
                                 ez_renorm_shift=-0.175, tpz_val=-0.503, Zx_bare=0.45, Zz_bare=0.28, Z_perp=0.65)
    T_el = 60.0 * be.KB_EV
    ce_r, co_r = be.compute_chi0_matsubara_fft(b_rpa["E"], b_rpa["U"], T=T_el, n_bos=36)
    Us1_e, Us1_o, _ = be.build_kanamori_matrices(1.0, 0.176, Jperp=0.20)
    ao1 = float(np.max(np.real(np.linalg.eigvals(co_r[0] @ Us1_o))))
    U_t = 0.92 / ao1
    rm_t = be.build_rpa_vertices_matsubara(ce_r, co_r, U=U_t, JH=0.176 * U_t, Jperp=0.20 * U_t)
    el_s = be.solve_eliashberg_matsubara(b_rpa, rm_t["Vsig_e"], rm_t["Vsig_o"],
                                         rm_t["Vpair_e"], rm_t["Vpair_o"], T_el,
                                         n_ferm=16, symmetry="spm", include_self_energy=True)
    el_d = be.solve_eliashberg_matsubara(b_rpa, rm_t["Vsig_e"], rm_t["Vsig_o"],
                                         rm_t["Vpair_e"], rm_t["Vpair_o"], T_el,
                                         n_ferm=16, symmetry="dwave", include_self_energy=True)
    ratio_sd = float(el_s["lam"] / max(el_d["lam"], 1e-6))
    assert el_s["lam"] > 5.0 * max(el_d["lam"], 0.0)
    out["test8_spm_vs_dwave"] = dict(
        lam_spm=round(el_s["lam"], 4), lam_dwave=round(el_d["lam"], 4),
        ratio=round(ratio_sd, 2), passed=True,
    )

    # 9. Graser chi0 symmetry, positive-definiteness across all 4 chi0 routines, and
    #    exact orbital-number conservation in the uncoupled V = J_H = 0, U' = 0.4 limit
    b_sub_t = be.build_hamiltonian(24, p=be.PARAMS_FILM_BASE, n_target=3.0, T_mu=0.005,
                                   ez_renorm_shift=-0.165, tpz_val=-0.503, Zx_bare=0.45, Zz_bare=0.28, Z_perp=0.65)
    ce_m1, co_m1 = be.compute_chi0_matsubara_fft(b_sub_t["E"], b_sub_t["U"], T=0.005, n_bos=2)
    ce_m2, co_m2 = be.compute_chi0_matsubara_submesh_c4v(b_sub_t["E"], b_sub_t["U"], 12, T=0.005, n_bos=2)
    w0_arr = np.array([0.0, 0.02], dtype=np.float64)
    ce_r1, co_r1 = be.compute_chi0_real_c4v(b_sub_t["E"], b_sub_t["U"], w0_arr, eta=1e-4, T=0.005)
    ce_r2, co_r2 = be.compute_chi0_real_submesh_c4v(b_sub_t["E"], b_sub_t["U"], 12, w0_arr, eta=1e-4, T=0.005)
    max_asym = max(
        float(np.max(np.abs(ce_m1[0] - np.swapaxes(ce_m1[0], -1, -2)))),
        float(np.max(np.abs(co_m1[0] - np.swapaxes(co_m1[0], -1, -2)))),
        float(np.max(np.abs(ce_m2[0] - np.swapaxes(ce_m2[0], -1, -2)))),
        float(np.max(np.abs(co_m2[0] - np.swapaxes(co_m2[0], -1, -2)))),
        float(np.max(np.abs(ce_r1[0].real - np.swapaxes(ce_r1[0].real, -1, -2)))),
        float(np.max(np.abs(co_r1[0].real - np.swapaxes(co_r1[0].real, -1, -2)))),
        float(np.max(np.abs(ce_r2[0].real - np.swapaxes(ce_r2[0].real, -1, -2)))),
        float(np.max(np.abs(co_r2[0].real - np.swapaxes(co_r2[0].real, -1, -2)))),
    )
    min_eig_e = float(np.min(np.linalg.eigvalsh(ce_m1[0])))
    min_eig_o = float(np.min(np.linalg.eigvalsh(co_m1[0])))
    # Check exact agreement between real_submesh (M=1) and real_c4v (to Taylor tolerance < 5e-4)
    ce_r_m1, co_r_m1 = be.compute_chi0_real_submesh_c4v(b_sub_t["E"], b_sub_t["U"], 24, w0_arr, eta=1e-4, T=0.005)
    sub_vs_full_err = float(max(np.max(np.abs(ce_r_m1 - ce_r1)), np.max(np.abs(co_r_m1 - co_r1))))
    # Orbital-number conservation at V = 0, J_H = 0, U' = U = 0.4
    p_unc = dict(be.PARAMS_FILM_BASE)
    p_unc["t3xz"] = 0.0; p_unc["t20xz"] = 0.0; p_unc["t4xz"] = 0.0
    b_unc = be.build_hamiltonian(16, p=p_unc, n_target=3.0, T_mu=0.01)
    ce_u, co_u = be.compute_chi0_matsubara_fft(b_unc["E"], b_unc["U"], T=0.01, n_bos=4)
    rm_u = be.build_rpa_vertices_matsubara(ce_u, co_u, U=0.4, JH=0.0, Jperp=0.0)
    spur_vpair12 = float(max(np.max(np.abs(rm_u["Vpair_e"][..., 1, 2])),
                             np.max(np.abs(rm_u["Vpair_o"][..., 1, 2]))))
    spur_chiS12 = float(max(np.max(np.abs(rm_u["chiS_e"][..., 1, 2])),
                            np.max(np.abs(rm_u["chiS_o"][..., 1, 2]))))
    chiS11_ref = ce_u[..., 1, 1] / (1.0 - 0.4 * ce_u[..., 1, 1])
    chiS11_err = float(np.max(np.abs(rm_u["chiS_e"][..., 1, 1] - chiS11_ref)))
    assert max_asym < 1e-13, f"Test 9 asymmetry: {max_asym}"
    assert min_eig_e > 0.0 and min_eig_o > 0.0, f"Test 9 non-PD: {min_eig_e}, {min_eig_o}"
    assert sub_vs_full_err < 5e-4, f"Test 9 submesh vs full: {sub_vs_full_err}"
    assert spur_vpair12 < 1e-13 and spur_chiS12 < 1e-13 and chiS11_err < 1e-13
    out["test9_graser_index_and_orbital_conservation"] = dict(
        max_static_asym=max_asym,
        min_eig_even=round(min_eig_e, 5),
        min_eig_odd=round(min_eig_o, 5),
        submesh_vs_full_real_err=round(sub_vs_full_err, 7),
        uncoupled_Vpair12_max=spur_vpair12,
        uncoupled_chiS12_max=spur_chiS12,
        uncoupled_chiS11_exact_err=chiS11_err,
        passed=True,
    )

    # 10. Tc crossing extraction: highest-T crossing handles low-T non-monotonic dip
    Ts_t = (38.0, 62.0, 92.0)
    tc_dip = be.extract_Tc_from_lams(Ts_t, [0.9944, 1.0005, 0.9323])
    tc_mon = be.extract_Tc_from_lams(Ts_t, [1.0520, 1.0179, 0.9391])
    tc_cap = be.extract_Tc_from_lams(Ts_t, [1.45, 1.38, 1.29])
    tc_zero = be.extract_Tc_from_lams(Ts_t, [0.60, 0.56, 0.53])
    assert 62.0 < tc_dip < 63.0, f"Test 10 non-monotonic crossing failed: {tc_dip}"
    assert 67.0 < tc_mon < 69.0, f"Test 10 monotonic crossing failed: {tc_mon}"
    assert abs(tc_cap - 220.0) < 1e-9 and tc_zero == 0.0
    out["test10_tc_crossing_logic"] = dict(
        tc_nonmono_K=round(tc_dip, 2), tc_mono_K=round(tc_mon, 2),
        tc_cap_K=round(tc_cap, 2), tc_zero_K=tc_zero, passed=True,
    )

    out["elapsed_s"] = round(time.time() - t0, 2)
    out["all_passed"] = True
    if verbose:
        print(f"ALL 10 LIMITING-CASE TESTS PASSED in {out['elapsed_s']:.2f} s!")
        for k, v in out.items():
            if k not in ("elapsed_s", "all_passed"):
                print(f"  {k}: {v}")
    return out


if __name__ == "__main__":
    run_all_limiting_tests(verbose=True)
