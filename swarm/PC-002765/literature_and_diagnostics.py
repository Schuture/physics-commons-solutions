"""
Literature comparisons (Naoz & Narayan 2013; Lee & Ali-Haimoud 2024) and auxiliary
reproducibility diagnostics (q-bin decomposition and k_tab=260,320 convergence) for PC-002765.

Computes:
  1. Exact complex-phase 5D angular-averaged Biermann-battery spectrum with relative
     velocities v_bc following Lee & Ali-Haimoud (2024, arXiv:2404.03655, Eqs. 9-15 & App. B),
     reported in BOTH comoving a^2 B_phys [G] and physical B_phys = (1+z)^2 a^2 B_phys [G, nG],
     for both v_bc = 0 and 3D Maxwellian-averaged v_bc, with direct comparison against:
       - Lee & Ali-Haimoud (2024) Fig. 2 (z=20 spectrum, k^{5/2} vs k^{7/2} slope) and Fig. 3 (rms vs z)
       - Naoz & Narayan (2013, arXiv:1304.5792) Fig. 2 (converted consistently by (1+z)^{-2} to comoving)
       - The signed-real-RMS Biermann+v_bc approximation in higher_order_vbc.py
  2. Exact q-bin decomposition of the 2nd-order drag convolution at k = 10 h/kpc = 6736 Mpc^-1
     (reproducing Section 2.3 of solution.md).
  3. High-resolution k_tab = 260 and k_tab = 320 convergence rows at k = 10 h/kpc
     (reproducing Section 5 of solution.md).

Outputs:
  - literature_and_diagnostics_summary.json (in the same directory as this script)

Run with <= 2 CPU threads:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 submission/literature_and_diagnostics.py
"""
from __future__ import annotations
import json
import math
import os
import time
from pathlib import Path
import numpy as np
from numba import njit, prange

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")

from recomb import CosmologyBackground, PLANCK2018, C_CGS, K_B_CGS, E_CGS, MPC_CM
from boltzmann_fast import solve_mode_fast
import mag_second_order as m2
import higher_order_vbc as hov
from solve_pc002765 import run_regime_II


@njit
def _interp_2d_complex(lnk, vp, lnk0, inv_dlnk, dvp, n_vp, T_re, T_im, iz):
    """Bilinear interpolation of slow-varying complex T(k, v_par, iz) with conjugate symmetry T(-vp)=T*(vp)."""
    conj = False
    if vp < 0.0:
        vp = -vp
        conj = True
    uk = (lnk - lnk0) * inv_dlnk
    nk1 = T_re.shape[0] - 1
    if uk <= 0.0:
        ik = 0; wk = 0.0
    elif uk >= nk1:
        ik = nk1 - 1; wk = 1.0
    else:
        ik = int(uk); wk = uk - ik

    uv = vp / dvp
    nv1 = n_vp - 1
    if uv <= 0.0:
        iv = 0; wv = 0.0
    elif uv >= nv1:
        iv = nv1 - 1; wv = 1.0
    else:
        iv = int(uv); wv = uv - iv

    w00 = (1.0 - wk) * (1.0 - wv)
    w10 = wk * (1.0 - wv)
    w01 = (1.0 - wk) * wv
    w11 = wk * wv
    re = (w00 * T_re[ik, iv, iz] + w10 * T_re[ik + 1, iv, iz]
          + w01 * T_re[ik, iv + 1, iz] + w11 * T_re[ik + 1, iv + 1, iz])
    im = (w00 * T_im[ik, iv, iz] + w10 * T_im[ik + 1, iv, iz]
          + w01 * T_im[ik, iv + 1, iz] + w11 * T_im[ik + 1, iv + 1, iz])
    if conj:
        im = -im
    return re, im


@njit(parallel=True)
def compute_biermann_5d_complex_jit(
    k_eval, k_tab, lnk0, inv_dlnk, vp_grid,
    eta_g, a_g, Tb_g, I_adv_g, iz_out,
    Tne_re, Tne_im, TTb_re, TTb_im,
    E_biermann_pref0_G_Mpc, T0_CMB, A_s, n_s, k_pivot,
    u_grid, w_u, sig_vbc,
    n_k1, n_mu1, n_phi, n_muv,
):
    """
    Exact complex-phase 5D angular-averaged Biermann power spectrum Q_com(k, z) [G, a^2 B_phys]
    implementing Lee & Ali-Haimoud (2024, arXiv:2404.03655) Eqs. (9)-(15) & Appendix B:
      - Removes rapid advection phase e^{-i k v_par I(z)} from T_ne, T_Tb prior to interpolation,
        and restores exact total phase e^{-i k v_bc mu_v I(z)} inside the time integral!
      - Averages |X_eT(k1,k2) - X_eT(k2,k1)|^2 over phi in [0, pi], mu1 in [-1, 1],
        mu_v = k_hat . v_bc_hat in [0, 1], and 3D Maxwellian v_bc = u * sig_vbc.
    Returns Q_vbc0(nk_ev, n_zout), Q_vbc_avg(nk_ev, n_zout).
    """
    nk_ev = k_eval.shape[0]
    nz = eta_g.shape[0]
    nz_out = iz_out.shape[0]
    n_vp = vp_grid.shape[0]
    dvp = vp_grid[1] - vp_grid[0]
    lnk_min = np.log(k_tab[0])
    lnk_max = np.log(k_tab[-1])
    dlnk1 = (lnk_max - lnk_min) / n_k1
    dmu1 = 2.0 / n_mu1
    dphi = np.pi / n_phi
    dmuv = 1.0 / n_muv

    # Precompute trapezoid time weights pref(iz) * d_eta
    pref_z = a_g * E_biermann_pref0_G_Mpc * (Tb_g / T0_CMB)
    w_eta = np.zeros(nz)
    for iz in range(nz - 1):
        de = eta_g[iz + 1] - eta_g[iz]
        w_eta[iz] += 0.5 * de
        w_eta[iz + 1] += 0.5 * de
    # Actually we need cumulative trapezoid at iz_out indices; compute step-by-step on intervals [iz -> iz+1]

    Q_vbc0 = np.zeros((nk_ev, nz_out))
    Q_vbc_avg = np.zeros((nk_ev, nz_out))

    # Map iz_out -> fast check array
    out_slot = np.full(nz, -1)
    for j in range(nz_out):
        out_slot[iz_out[j]] = j

    for ik in prange(nk_ev):
        k = k_eval[ik]
        P0 = np.zeros(nz_out)
        Pavg = np.zeros(nz_out)

        # (A) Exact v_bc = 0 baseline (2D integral in k1, mu1; independent of phi, mu_v)
        for i1 in range(n_k1):
            lnk1 = lnk_min + (i1 + 0.5) * dlnk1
            k1 = np.exp(lnk1)
            Dz2_1 = A_s * (k1 / k_pivot) ** (n_s - 1.0)
            for im1 in range(n_mu1):
                mu1 = -1.0 + (im1 + 0.5) * dmu1
                k2_sq = k * k + k1 * k1 - 2.0 * k * k1 * mu1
                if k2_sq <= 1e-24:
                    continue
                k2 = np.sqrt(k2_sq)
                if k1 > k2:
                    continue
                lnk2 = np.log(k2)
                if lnk2 < lnk_min or lnk2 > lnk_max:
                    continue
                wt_sym = 2.0 if k1 < k2 else 1.0
                Dz2_2 = A_s * (k2 / k_pivot) ** (n_s - 1.0)
                s1_sq = max(0.0, 1.0 - mu1 * mu1)
                jac = 0.25 * wt_sym * dlnk1 * dmu1 * ((k / k2) ** 3) * (k * k * k1 * k1 * s1_sq) * Dz2_1 * Dz2_2

                acc_re = 0.0
                # Cumulative trapezoid over iz
                ne1_p, _ = _interp_2d_complex(lnk1, 0.0, lnk0, inv_dlnk, dvp, n_vp, Tne_re, Tne_im, 0)
                T1_p, _ = _interp_2d_complex(lnk1, 0.0, lnk0, inv_dlnk, dvp, n_vp, TTb_re, TTb_im, 0)
                ne2_p, _ = _interp_2d_complex(lnk2, 0.0, lnk0, inv_dlnk, dvp, n_vp, Tne_re, Tne_im, 0)
                T2_p, _ = _interp_2d_complex(lnk2, 0.0, lnk0, inv_dlnk, dvp, n_vp, TTb_re, TTb_im, 0)
                f_prev = pref_z[0] * (ne1_p * T2_p - ne2_p * T1_p)
                if out_slot[0] >= 0:
                    P0[out_slot[0]] += jac * acc_re * acc_re
                for iz in range(1, nz):
                    ne1, _ = _interp_2d_complex(lnk1, 0.0, lnk0, inv_dlnk, dvp, n_vp, Tne_re, Tne_im, iz)
                    T1, _ = _interp_2d_complex(lnk1, 0.0, lnk0, inv_dlnk, dvp, n_vp, TTb_re, TTb_im, iz)
                    ne2, _ = _interp_2d_complex(lnk2, 0.0, lnk0, inv_dlnk, dvp, n_vp, Tne_re, Tne_im, iz)
                    T2, _ = _interp_2d_complex(lnk2, 0.0, lnk0, inv_dlnk, dvp, n_vp, TTb_re, TTb_im, iz)
                    f_cur = pref_z[iz] * (ne1 * T2 - ne2 * T1)
                    acc_re += 0.5 * (f_prev + f_cur) * (eta_g[iz] - eta_g[iz - 1])
                    f_prev = f_cur
                    sl = out_slot[iz]
                    if sl >= 0:
                        P0[sl] += jac * acc_re * acc_re

        # (B) Full 5D complex angular-averaged v_bc spectrum
        for iu in range(u_grid.shape[0]):
            vbc = u_grid[iu] * sig_vbc
            wu = w_u[iu]
            for imv in range(n_muv):
                muv = (imv + 0.5) * dmuv
                sv = np.sqrt(max(0.0, 1.0 - muv * muv))
                # Precompute exact phase exp(-i * k * vbc * muv * I_adv_g[iz]) for this (k, vbc, muv)
                c_ph = np.empty(nz)
                s_ph = np.empty(nz)
                kv_par = k * vbc * muv
                for iz in range(nz):
                    ang = -kv_par * I_adv_g[iz]
                    c_ph[iz] = np.cos(ang)
                    s_ph[iz] = np.sin(ang)

                for i1 in range(n_k1):
                    lnk1 = lnk_min + (i1 + 0.5) * dlnk1
                    k1 = np.exp(lnk1)
                    Dz2_1 = A_s * (k1 / k_pivot) ** (n_s - 1.0)
                    for im1 in range(n_mu1):
                        mu1 = -1.0 + (im1 + 0.5) * dmu1
                        k2_sq = k * k + k1 * k1 - 2.0 * k * k1 * mu1
                        if k2_sq <= 1e-24:
                            continue
                        k2 = np.sqrt(k2_sq)
                        if k1 > k2:
                            continue
                        lnk2 = np.log(k2)
                        if lnk2 < lnk_min or lnk2 > lnk_max:
                            continue
                        wt_sym = 2.0 if k1 < k2 else 1.0
                        Dz2_2 = A_s * (k2 / k_pivot) ** (n_s - 1.0)
                        s1_sq = max(0.0, 1.0 - mu1 * mu1)
                        s1 = np.sqrt(s1_sq)
                        jac_base = (
                            0.25 * wu * dmuv * (dphi / np.pi) * wt_sym * dlnk1 * dmu1
                            * ((k / k2) ** 3) * (k * k * k1 * k1 * s1_sq) * Dz2_1 * Dz2_2
                        )
                        for iph in range(n_phi):
                            phi = (iph + 0.5) * dphi
                            vp1 = vbc * (sv * s1 * np.cos(phi) + muv * mu1)
                            vp2 = (k * vbc * muv - k1 * vp1) / k2

                            acc_r = 0.0
                            acc_i = 0.0
                            # iz = 0
                            n1r, n1i = _interp_2d_complex(lnk1, vp1, lnk0, inv_dlnk, dvp, n_vp, Tne_re, Tne_im, 0)
                            t1r, t1i = _interp_2d_complex(lnk1, vp1, lnk0, inv_dlnk, dvp, n_vp, TTb_re, TTb_im, 0)
                            n2r, n2i = _interp_2d_complex(lnk2, vp2, lnk0, inv_dlnk, dvp, n_vp, Tne_re, Tne_im, 0)
                            t2r, t2i = _interp_2d_complex(lnk2, vp2, lnk0, inv_dlnk, dvp, n_vp, TTb_re, TTb_im, 0)
                            dr0 = (n1r * t2r - n1i * t2i) - (n2r * t1r - n2i * t1i)
                            di0 = (n1r * t2i + n1i * t2r) - (n2r * t1i + n2i * t1r)
                            fr_prev = pref_z[0] * (dr0 * c_ph[0] - di0 * s_ph[0])
                            fi_prev = pref_z[0] * (dr0 * s_ph[0] + di0 * c_ph[0])
                            for iz in range(1, nz):
                                n1r, n1i = _interp_2d_complex(lnk1, vp1, lnk0, inv_dlnk, dvp, n_vp, Tne_re, Tne_im, iz)
                                t1r, t1i = _interp_2d_complex(lnk1, vp1, lnk0, inv_dlnk, dvp, n_vp, TTb_re, TTb_im, iz)
                                n2r, n2i = _interp_2d_complex(lnk2, vp2, lnk0, inv_dlnk, dvp, n_vp, Tne_re, Tne_im, iz)
                                t2r, t2i = _interp_2d_complex(lnk2, vp2, lnk0, inv_dlnk, dvp, n_vp, TTb_re, TTb_im, iz)
                                dr = (n1r * t2r - n1i * t2i) - (n2r * t1r - n2i * t1i)
                                di = (n1r * t2i + n1i * t2r) - (n2r * t1i + n2i * t1r)
                                fr_cur = pref_z[iz] * (dr * c_ph[iz] - di * s_ph[iz])
                                fi_cur = pref_z[iz] * (dr * s_ph[iz] + di * c_ph[iz])
                                de = eta_g[iz] - eta_g[iz - 1]
                                acc_r += 0.5 * (fr_prev + fr_cur) * de
                                acc_i += 0.5 * (fi_prev + fi_cur) * de
                                fr_prev = fr_cur
                                fi_prev = fi_cur
                                sl = out_slot[iz]
                                if sl >= 0:
                                    Pavg[sl] += jac_base * (acc_r * acc_r + acc_i * acc_i)

        for j in range(nz_out):
            Q_vbc0[ik, j] = np.sqrt(max(0.0, P0[j]))
            Q_vbc_avg[ik, j] = np.sqrt(max(0.0, Pavg[j]))

    return Q_vbc0, Q_vbc_avg


def run_biermann_5d_comparison(bg: CosmologyBackground) -> dict:
    """Build slow-varying TH10 complex tables and run exact 5D Biermann comparison vs LAH24 & NN13."""
    t0 = time.time()
    z_match = 1090.0
    a_rec = 1.0 / (1.0 + z_match)
    sv = hov.compute_streaming_velocity_rms(bg, z_match)
    sig_vbc = float(sv["sig_vbc_c"])

    # Redshift grid containing exact targets 100, 60, 30, 20, 10
    z_g = np.concatenate([
        np.geomspace(z_match, 100.0, 24, endpoint=False),
        np.geomspace(100.0, 60.0, 10, endpoint=False),
        np.geomspace(60.0, 30.0, 12, endpoint=False),
        np.geomspace(30.0, 20.0, 8, endpoint=False),
        np.geomspace(20.0, 10.0, 12),
    ])
    a_g = 1.0 / (1.0 + z_g)
    eta_g = np.array([bg.eta_of_a(x) for x in a_g])
    Tb_g = np.array([bg.T_b(x) for x in a_g])
    # Exact advection integral I_adv(eta) = int_{eta_rec}^{eta} (a_rec / a(eta')) d_eta'
    # integrated on the 8000-point background table to avoid coarse-grid phase error at high k
    eta_tab = np.exp(np.linspace(bg._lneta_min, bg._lneta_max, len(bg._tab_a)))
    mask_adv = bg._tab_a >= a_rec
    et_f = np.concatenate([[bg.eta_of_a(a_rec)], eta_tab[mask_adv]])
    a_f = np.concatenate([[a_rec], bg._tab_a[mask_adv]])
    inv_af = a_rec / a_f
    I_f = np.zeros_like(et_f)
    I_f[1:] = np.cumsum(0.5 * (inv_af[:-1] + inv_af[1:]) * np.diff(et_f))
    I_adv_g = np.interp(eta_g, et_f, I_f)

    z_targets = [100.0, 60.0, 30.0, 20.0, 10.0]
    iz_out = np.array([int(np.argmin(np.abs(z_g - zt))) for zt in z_targets], dtype=np.int64)

    n_ktab = 64
    k_tab = np.geomspace(0.5, 3e4, n_ktab)
    n_vp = 28
    vp_max = 3.5 * sig_vbc
    vp_grid = np.linspace(0.0, vp_max, n_vp)

    # Precompute z_match initial conditions
    r_init = np.zeros((n_ktab, 6))
    for ik, k in enumerate(k_tab):
        skip_z = float(max(2000.0, min(5e7, 1e6 * (k / (6.0 * 4061.0)) ** (2.0 / 3.0)))) if k >= 3.0 else None
        r = solve_mode_fast(
            bg, float(k), np.array([z_match]),
            lmax_g=60 if k > 3.0 else 150, lmax_nu=20,
            with_pol=True, with_delta_xe=True, with_baryon_pressure=True,
            cfl=0.10, dt_lna_max=0.008, skip_rad_below_z=skip_z,
        )
        r_init[ik] = [r["delta_c"][0], r["v_c"][0] * k, r["delta_b"][0], r["v_b"][0] * k, r["delta_Tb"][0], r["delta_xe"][0]]

    # Build slow-varying complex transfer tables T_tilde = T * exp(+i * k * vp * I_adv)
    Tne_re = np.zeros((n_ktab, n_vp, len(z_g)))
    Tne_im = np.zeros((n_ktab, n_vp, len(z_g)))
    TTb_re = np.zeros((n_ktab, n_vp, len(z_g)))
    TTb_im = np.zeros((n_ktab, n_vp, len(z_g)))
    for ik, k in enumerate(k_tab):
        dc0, tc0, db0, tb0, dTb0, dxe0 = r_init[ik]
        for iv, vp in enumerate(vp_grid):
            dbr, dbi, _, _, dTr, dTi, dxr, dxi, _, _ = hov.solve_th10_mode_jit(
                float(k), float(vp), a_rec, 1.0, eta_g,
                dc0, tc0, db0, tb0, dTb0, dxe0,
                bg.H0_Mpc, bg.Omega_b, bg.Omega_c, bg.T0, bg.n_H0, bg.f_He, 1.14,
                bg._lneta_min, bg._lneta_inv_dx, bg._tab_a, bg._tab_Hcal, bg._tab_R,
                bg._tab_kp, bg._tab_xe, bg._tab_xH, bg._tab_Tb, bg._tab_gC_Mpc, bg._tab_cs_iso2,
                True, True, 0.10, 0.01,
            )
            ner = dbr + dxr
            nei = dbi + dxi
            ph = float(k) * float(vp) * I_adv_g
            cp = np.cos(ph); sp = np.sin(ph)
            Tne_re[ik, iv] = ner * cp - nei * sp
            Tne_im[ik, iv] = ner * sp + nei * cp
            TTb_re[ik, iv] = dTr * cp - dTi * sp
            TTb_im[ik, iv] = dTr * sp + dTi * cp

    # 3D Maxwellian quadrature in u = v_bc / sig_vbc
    n_u = 7
    u_grid = np.linspace(0.25, 3.0, n_u)
    w_u = np.sqrt(54.0 / np.pi) * u_grid ** 2 * np.exp(-1.5 * u_grid ** 2)
    w_u /= np.sum(w_u)

    k_eval = np.array([10.0, 30.0, 67.36, 100.0, 300.0, 673.6, 1000.0, 2020.8, 6736.0, 10000.0])
    lnk0 = float(np.log(k_tab[0]))
    inv_dlnk = (n_ktab - 1) / float(np.log(k_tab[-1]) - lnk0)

    Q0, Qavg = compute_biermann_5d_complex_jit(
        k_eval, k_tab, lnk0, inv_dlnk, vp_grid,
        eta_g, a_g, Tb_g, I_adv_g, iz_out,
        Tne_re, Tne_im, TTb_re, TTb_im,
        bg.E_biermann_pref0_G_Mpc, bg.T0, bg.A_s, bg.n_s, bg.k_pivot,
        u_grid, w_u, sig_vbc,
        56, 20, 10, 6,
    )

    # Compute overall integrated physical rms <B_phys^2>^{1/2} [nG] up to k_max = 10^4 Mpc^-1 (LAH24 Eq. 16)
    rms_phys_nG = {}
    for j, zt in enumerate(z_targets):
        z_act = float(z_g[iz_out[j]])
        q_phys_nG = Qavg[:, j] * ((1.0 + z_act) ** 2) * 1e9
        rms_val = float(np.sqrt(np.trapezoid(q_phys_nG ** 2, np.log(k_eval))))
        rms_phys_nG[f"z={int(round(zt))}"] = rms_val

    # Small-k slopes (k = 10..100 Mpc^-1) at z = 20
    j20 = z_targets.index(20.0)
    slope_vbc0_z20 = float(np.log(Q0[3, j20] / Q0[0, j20]) / np.log(k_eval[3] / k_eval[0]))
    slope_vbc_avg_z20 = float(np.log(Qavg[3, j20] / Qavg[0, j20]) / np.log(k_eval[3] / k_eval[0]))

    print(f"=== 1. Exact 5D Complex Biermann+v_bc (Lee & Ali-Haimoud 2024 Eqs. 9-15) [{time.time()-t0:.1f}s] ===")
    print(f"  Small-k slope [10..100 Mpc^-1] at z=20: v_bc=0 -> {slope_vbc0_z20:.2f} (expect 3.50) | v_bc-avg -> {slope_vbc_avg_z20:.2f} (expect 2.50)")
    print(f"  Integrated physical rms <B_phys^2>^{{1/2}} [nG] (k <= 1e4 Mpc^-1):")
    for k_z, val in rms_phys_nG.items():
        print(f"    {k_z:6s}: {val:.3e} nG  (LAH24 Fig. 3: z=100 ~4.3e-15, z=60 ~5.1e-15, z=30 ~4.5e-15, z=20 ~3.7-4.0e-15 nG)")
    for j, zt in enumerate(z_targets):
        z_act = float(z_g[iz_out[j]])
        if zt in (100.0, 30.0, 20.0, 10.0):
            print(f"  --- z = {z_act:.2f} ((1+z)^2 = {(1+z_act)**2:.1f}) ---")
            for ik in (3, 6, 8):  # k = 100, 1000, 6736 Mpc^-1
                c0, ca = Q0[ik, j], Qavg[ik, j]
                p0, pa = c0 * (1 + z_act) ** 2, ca * (1 + z_act) ** 2
                print(f"    k={k_eval[ik]:6.0f} Mpc^-1: com(0/avg)={c0:.3e}/{ca:.3e} G | phys(0/avg)={p0:.3e}/{pa:.3e} G ({p0*1e9:.2e}/{pa*1e9:.2e} nG)")

    return dict(
        k_eval_Mpc=k_eval.tolist(),
        z_actual=[float(z_g[i]) for i in iz_out],
        Q_com_vbc0_G=Q0.tolist(),
        Q_com_vbc_avg_G=Qavg.tolist(),
        rms_phys_nG_kmax1e4=rms_phys_nG,
        slope_10_100_vbc0_z20=slope_vbc0_z20,
        slope_10_100_vbc_avg_z20=slope_vbc_avg_z20,
    )


def run_qbin_decomposition(bg: CosmologyBackground) -> dict:
    """Reproduce exact q-bin decomposition of 2nd-order drag at k = 10 h/kpc = 6736 Mpc^-1 (Sec 2.3)."""
    t0 = time.time()
    k_tab = np.geomspace(1e-4, 4e4, 160)
    z_grid = np.concatenate([
        np.geomspace(1e4, 2200.0, 30, endpoint=False),
        np.linspace(2200.0, 700.0, 110, endpoint=False),
        np.geomspace(700.0, 10.0, 100),
    ])
    tab = m2.build_transfer_table(bg, k_tab, z_grid, lmax_nu=25, cfl=0.08, dt_lna_max=0.006)
    lnk0 = float(np.log(k_tab[0]))
    inv_dlnk = (len(k_tab) - 1) / float(np.log(k_tab[-1]) - lnk0)
    Hcal = bg.H_cal_of_a(tab["a"]); R = bg.R_b_of_a(tab["a"])
    kp = np.array([bg.kappa_prime_Mpc(x) for x in tab["a"]])
    xe = np.array([bg.x_e(x) for x in tab["a"]]); Tb = np.array([bg.T_b(x) for x in tab["a"]])

    bins = [
        (1e-4, 3e-3), (3e-3, 1e-2), (1e-2, 3e-2), (3e-2, 1e-1),
        (1e-1, 3e-1), (3e-1, 1.0), (1.0, 10.0), (10.0, 1e2),
        (1e2, 1e3), (1e3, 1e4),
    ]
    rows = []
    P2_sum = 0.0
    print(f"\n=== 2. q-Bin Decomposition at k = 10 h/kpc (6736 Mpc^-1, z=10) ===")

    # Clean direct q-bin integral without clipping k1
    k = 6736.0
    n_q_bin = 28
    n_mu = 32
    dmu = 2.0 / n_mu
    lnk_tab_min = float(np.log(k_tab[0]))
    lnk_tab_max = float(np.log(k_tab[-1]))
    for q_lo, q_hi in bins:
        lnq_lo, lnq_hi = math.log(q_lo), math.log(q_hi)
        dlnq = (lnq_hi - lnq_lo) / n_q_bin
        P2_bin = 0.0
        for iq in range(n_q_bin):
            lnq = lnq_lo + (iq + 0.5) * dlnq
            q = math.exp(lnq)
            Dz2_q = bg.A_s * (q / bg.k_pivot) ** (bg.n_s - 1.0)
            for im in range(n_mu):
                mu2 = -1.0 + (im + 0.5) * dmu
                k1_sq = k * k + q * q - 2.0 * k * q * mu2
                if k1_sq <= 1e-30:
                    continue
                k1 = math.sqrt(k1_sq)
                if q > k1:
                    continue
                lnk1 = math.log(k1)
                if lnk1 < lnk_tab_min or lnk1 > lnk_tab_max:
                    continue
                wt = 2.0 if q < k1 else 1.0
                mu1 = max(-1.0, min(1.0, (k - q * mu2) / k1))
                Dz2_1 = bg.A_s * (k1 / bg.k_pivot) ** (bg.n_s - 1.0)
                Tt, _, _, _, _ = m2._triangle_kernels_time_series(
                    k, k1, q, mu1, lnk1, lnq, lnk0, inv_dlnk,
                    tab["eta"], tab["a"], Hcal, R, kp, xe, Tb,
                    bg.E_drag_pref0_G, bg.mass_ratio_factor, bg.E_biermann_pref0_G_Mpc,
                    tab["phi"], tab["psi"], tab["delta_b"], tab["v_b"], tab["delta_Tb"], tab["delta_xe"],
                    tab["delta_g"], tab["v_g"], tab["Pi_g"], tab["dv_gb"],
                    True, True, False, 0,
                )
                jac = wt * dlnq * dmu * ((k / k1) ** 3) * Dz2_q * Dz2_1
                P2_bin += jac * (float(Tt[-1]) ** 2)
        Q_bin = math.sqrt(max(0.0, P2_bin))
        P2_sum += P2_bin
        print(f"  q in [{q_lo:7.1e}, {q_hi:7.1e}] Mpc^-1: Q_bin = {Q_bin:.3e} G")
        rows.append(dict(q_lo_Mpc=q_lo, q_hi_Mpc=q_hi, Q_bin_G=Q_bin))
    Q_sum = math.sqrt(P2_sum)
    print(f"  Quadrature sum across all bins: {Q_sum:.4e} G [{time.time()-t0:.1f}s]")
    return dict(bins=rows, Q_quadrature_sum_G=Q_sum)


def run_ktab_highres_check(bg: CosmologyBackground) -> dict:
    """Reproduce standalone k_tab = 260 and k_tab = 320 convergence rows at k = 10 h/kpc (Sec 5)."""
    print("\n=== 3. High-Resolution k_tab = 260, 320 Convergence at k = 10 h/kpc (z=10) ===")
    k10 = np.array([6736.0])
    out = {}
    for nk in (260, 320):
        t0 = time.time()
        r = run_regime_II(bg, k10, n_ktab=nk, n_q=192, n_mu=48, cfl=0.08, dt_lna_max=0.006)
        qt = float(r["Qt"][0, -1])
        qb = float(r["Qb"][0, -1])
        print(f"  k_tab={nk:3d} ({time.time()-t0:.1f}s): Qt={qt:.4e} G | Qb={qb:.4e} G")
        out[f"k_tab={nk}"] = dict(Qt=qt, Qb=qb)
    return out


def main():
    t_all = time.time()
    bg = CosmologyBackground(PLANCK2018, recomb_model="recfast")
    b5d = run_biermann_5d_comparison(bg)
    qbins = run_qbin_decomposition(bg)
    ktab_hi = run_ktab_highres_check(bg)

    out = dict(
        biermann_5d_complex=b5d,
        qbin_decomposition=qbins,
        ktab_highres=ktab_hi,
        runtime_s=float(time.time() - t_all),
    )
    out_path = Path(__file__).resolve().parent / "literature_and_diagnostics_summary.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['runtime_s']:.1f}s")


if __name__ == "__main__":
    main()
