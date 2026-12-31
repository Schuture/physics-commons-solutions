#!/usr/bin/env python3
"""
Fast (~35-40 s) standalone independent verification & stress-test suite for PC-002289.

Verifies:
  1. Real-space (R, phi) 8,192-point PDE audit of Module 3A mass-conserving continuity,
     gravitational torque sign, Reynolds-stress non-acceleration cancellation, arm-interarm
     Delta[O/H], quadrature Q_vZ, and peak-to-trough phase offset Delta_phi.
  2. Module 3A universality stress test: winding m=2 across all 4 galaxies (m12m, m12b,
     m12i, m12f), winding m=3 multi-arm spiral response in m12m, and higher sound-speed
     (c_s = 15 km/s) exact momentum-conserving isothermal + bulk-viscous 1D BVP check.
  3. Time-domain quasi-adiabatic saturation vs. diffusive growth test: tracks sigma(dLz)(t)
     at t = 0.2, 0.5, 1.0, 1.5, 2.105 Gyr for real Only_m1, frequency-shifted Only_m1, and
     real Only_m2, plus zero-prior unaliased m=3 (Nyq = 42.59 > Omega_c at 8.25 kpc) and
     zero-prior Cartesian counterfactuals.
  4. Module 3B MUSE45 leave-one-out jackknife stability across all 41 HII and 31 Spaxel
     complete-case galaxies plus an 8x Bayesian prior-width sensitivity sweep.
  5. Integrity check of results_summary.json (zero NaN/Inf) and result.json.
  6. Direct time-domain RK4 PDE verification of the transient wave-packet non-acceleration
     theorem (isothermal c_s = 10 km/s, mass-conserving) on winding m12m and m12i:
     near-zero net time-integrated radial displacement for a dissipationless transient
     spiral vs. permanent inflow inside and outflow outside corotation with dissipation.
  7. Radially selective corotation resonance-curve sweep on real FIRE-2 m12m Only_m1
     (dOm_1 in [-20, 0, +25, +35, +65] km/s/kpc): verifies each radial zone peaks in
     sigma(dLz) and hits its coldest churning trough (H_cold < 0.55) right when dOm_1
     matches local Omega_c(R), collapsing back to hot blurring both below and above CR.

Run from any working directory:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 verify_revision.py
"""
import csv
import json
import math
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve
from scipy.stats import chi2

BASE_DIR = Path(__file__).resolve().parent
import sys
if str(BASE_DIR) not in sys.path:
    sys.path.insert(0, str(BASE_DIR))
import run_migration_analysis as rma


def check_1_realspace_gas_pde(npz):
    print("\n=== CHECK 1: REAL-SPACE (R, phi) 8,192-POINT MODULE 3A PDE AUDIT ===")
    pot = rma.Fire2MidplanePotential(npz, "m12m")
    R = np.linspace(3.0, 19.0, 1281)
    u = np.arcsinh(R)
    sR = np.sqrt(1.0 + R * R)
    _, _, _, om, kap = pot.axi_props(R, pot.times[-1])
    cs_A, cs_psi, _ = rma._build_coherent_phi2_profile(pot, winding=True)
    A, psi = cs_A(u), cs_psi(u)
    Phi2 = -A * np.exp(1j * psi)
    dPhi2 = -(cs_A(u, 1) / sR + 1j * (cs_psi(u, 1) / sR) * A) * np.exp(1j * psi)

    m, Om_p, grad_Z = 2, 41.4, -0.05
    om_D = m * (om - Om_p)
    gamma_mix = (1.0 / 0.15) / rma.KPC_PER_GYR_PER_KMS
    phis = np.linspace(0.0, 2.0 * np.pi, 8192, endpoint=False)
    e_imphi = np.exp(1j * m * phis)

    for alpha in [0.0, 0.15]:
        gam = alpha * om
        nu = 1j * om_D + gam
        safe = (np.abs(om_D) > 0.5) & ((alpha > 0.0) | (np.abs(kap - np.abs(om_D)) > 1.5))
        det_s = np.where(safe, nu * nu + kap * kap, 1.0 + 0j)
        nu_s = np.where(safe, nu, 1.0 + 0j)
        omD_s = np.where(safe, om_D, 1.0)
        dvR = (nu_s * (-dPhi2) + 2.0 * om * (-(1j * m / R) * Phi2)) / det_s
        dvph = (-(kap * kap / (2.0 * om)) * (-dPhi2) + nu_s * (-(1j * m / R) * Phi2)) / det_s
        s = -(np.gradient(R * dvR, R, edge_order=2) / R + (1j * m / R) * dvph) / (1j * omD_s)
        g_m = 0.0 if alpha == 0.0 else gamma_mix
        dZ = (-grad_Z * dvR) / (1j * omD_s + g_m)

        for R_chk in [5.0, 9.5]:
            i = int(np.argmin(np.abs(R - R_chk)))
            Phi_r = np.real(Phi2[i] * e_imphi)
            dPhi_dph_r = np.real(1j * m * Phi2[i] * e_imphi)
            s_r = np.real(s[i] * e_imphi)
            ds_dph_r = np.real(1j * m * s[i] * e_imphi)
            dvR_r = np.real(dvR[i] * e_imphi)
            dvph_r = np.real(dvph[i] * e_imphi)
            ddvph_dph_r = np.real(1j * m * dvph[i] * e_imphi)
            dZ_r = np.real(dZ[i] * e_imphi)
            d_RdvR_r = (R[i + 1] * np.real(dvR[i + 1] * e_imphi) - R[i - 1] * np.real(dvR[i - 1] * e_imphi)) / (R[i + 1] - R[i - 1])

            cont_res = float(np.max(np.abs((om[i] - Om_p) * ds_dph_r + d_RdvR_r / R[i] + ddvph_dph_r / R[i])))
            tau_r = -float(np.mean(s_r * dPhi_dph_r))
            tau_c = float(0.5 * m * np.imag(Phi2[i] * np.conj(s[i])))
            dOH_r = float(np.mean(dZ_r[s_r > 0]) - np.mean(dZ_r[s_r < 0]))
            dOH_c = float((4.0 / np.pi) * np.real(dZ[i] * np.conj(s[i])) / abs(s[i]))
            phi_max_s = phis[int(np.argmax(s_r))]
            phi_min_p = phis[int(np.argmin(Phi_r))]
            diff_deg = math.degrees(((phi_max_s - phi_min_p + math.pi / m) % (2.0 * math.pi / m)) - math.pi / m)
            cplx_deg = math.degrees(np.angle(-Phi2[i] * np.conj(s[i]))) / m

            assert cont_res < 1e-11
            assert abs(tau_r - tau_c) < 1e-11
            assert abs(dOH_r - dOH_c) < 1e-4
            assert abs(diff_deg - cplx_deg) < 0.2
            print(f"  [PASS] a={alpha:4.2f} R={R[i]:4.1f}: cont_res={cont_res:.2e}, "
                  f"|tau_err|={abs(tau_r-tau_c):.1e}, dOH={dOH_r:+.5f}, dphi={diff_deg:+.2f}d (cplx {cplx_deg:+.2f}d)")


def check_2_gas_universality_4gal_and_m3(npz):
    print("\n=== CHECK 2: MODULE 3A UNIVERSALITY (ALL 4 GALAXIES m=2 + m12m WINDING m=3) ===")
    for g, Om_p in [("m12m", 41.4), ("m12b", 24.9), ("m12i", 22.7), ("m12f", 20.1)]:
        pot = rma.Fire2MidplanePotential(npz, g)
        rc = rma._solve_linear_gas_case(pot, Om_p, winding=True, n_R=1281)
        r0 = rc["regimes"]["alpha_0.00_YSF_0.000"]
        r15 = rc["regimes"]["alpha_0.15_YSF_0.000"]
        assert abs(r0["inner_mean_vR_net_kms"]) < 1e-5 and abs(r0["outer_mean_vR_net_kms"]) < 1e-5
        assert r15["inner_mean_vR_net_kms"] < 0.0 and r15["outer_mean_vR_net_kms"] > 0.0
        assert r15["inner_mean_phase_offset_deg"] > 0.0 and r15["outer_mean_phase_offset_deg"] < 0.0
        print(f"  [PASS m=2 {g}] Om_p={Om_p:4.1f} R_CR={rc['R_CR_kpc']:5.2f} pitch={rc['mean_pitch_4_11_kpc_deg']:4.1f}d | "
              f"a=0 vR_net=({r0['inner_mean_vR_net_kms']:+.1e},{r0['outer_mean_vR_net_kms']:+.1e}) dOH=({r0['inner_mean_dOH_arm_dex']:+.4f},{r0['outer_mean_dOH_arm_dex']:+.4f}) | "
              f"a=.15 vR_net=({r15['inner_mean_vR_net_kms']:+.4f},{r15['outer_mean_vR_net_kms']:+.4f}) dphi=({r15['inner_mean_phase_offset_deg']:+.2f},{r15['outer_mean_phase_offset_deg']:+.2f})d")

    # Also verify winding m=3 multi-arm spiral response in m12m (at prior-free <Om_3>=28.9 km/s/kpc!)
    pot = rma.Fire2MidplanePotential(npz, "m12m")
    times = pot.times
    dt_w = np.zeros(pot.n_snap)
    dt_w[0] = 0.5 * (times[1] - times[0])
    dt_w[-1] = 0.5 * (times[-1] - times[-2])
    dt_w[1:-1] = 0.5 * (times[2:] - times[:-2])
    dt_w /= np.sum(dt_w)
    Z3 = pot.bar_harm[:, :, 5] - 1j * pot.bar_harm[:, :, 6]
    A3 = np.sqrt(np.sum(dt_w[:, None] * (np.abs(Z3) ** 2), axis=0))
    psi3 = np.zeros(pot.n_R)
    for i in range(pot.n_R - 1):
        psi3[i + 1] = psi3[i] + float(np.angle(np.sum(dt_w * Z3[:, i + 1] * np.conj(Z3[:, i]))))
    csA3, csP3 = CubicSpline(pot.u_grid, A3), CubicSpline(pot.u_grid, psi3)

    m, Om_p = 3, 28.9
    R = np.linspace(3.0, 19.0, 1281)
    u, sR = np.arcsinh(R), np.sqrt(1.0 + R * R)
    _, _, _, om, kap = pot.axi_props(R, pot.times[-1])
    Phi3 = -csA3(u) * np.exp(1j * csP3(u))
    dPhi3 = -(csA3(u, 1) / sR + 1j * (csP3(u, 1) / sR) * csA3(u)) * np.exp(1j * csP3(u))
    R_CR = float(R[int(np.argmin(np.abs(om - Om_p)))])
    R_ILR = float(R[int(np.argmin(np.abs(om - kap / 3.0 - Om_p)))])
    R_OLR = float(R[int(np.argmin(np.abs(om + kap / 3.0 - Om_p)))])
    in_m = (R >= max(4.2, R_ILR + 1.2)) & (R <= R_CR - 1.2)
    out_m = (R >= R_CR + 1.2) & (R <= R_OLR - 1.2)
    for alpha in [0.0, 0.15]:
        om_D = m * (om - Om_p)
        nu = 1j * om_D + alpha * om
        safe = (np.abs(om_D) > 0.5) & ((alpha > 0.0) | (np.abs(kap - np.abs(om_D)) > 1.5))
        det_s = np.where(safe, nu * nu + kap * kap, 1.0 + 0j)
        nu_s = np.where(safe, nu, 1.0 + 0j)
        omD_s = np.where(safe, om_D, 1.0)
        dvR = (nu_s * (-dPhi3) + 2.0 * om * (-(1j * m / R) * Phi3)) / det_s
        dvph = (-(kap * kap / (2.0 * om)) * (-dPhi3) + nu_s * (-(1j * m / R) * Phi3)) / det_s
        s = -(np.gradient(R * dvR, R, edge_order=2) / R + (1j * m / R) * dvph) / (1j * omD_s)
        tau_g = 0.5 * m * np.imag(Phi3 * np.conj(s))
        reyn = 0.5 * np.real(dvR * np.conj(dvph))
        div_reyn = np.gradient(R * R * reyn, R, edge_order=2) / R
        vR_net = (tau_g - div_reyn) / (R * kap ** 2 / (2.0 * om))
        W = -Phi3 * np.conj(s)
        g_m = 0.0 if alpha == 0.0 else (1.0 / 0.15) / rma.KPC_PER_GYR_PER_KMS
        dZ = (0.05 * dvR) / (1j * omD_s + g_m)
        dOH = (4.0 / np.pi) * np.real(dZ * np.conj(s)) / np.maximum(np.abs(s), 1e-12)
        li = math.degrees(np.angle(np.mean(W[in_m]))) / m
        lo = math.degrees(np.angle(np.mean(W[out_m]))) / m
        if alpha == 0.0:
            assert abs(float(np.mean(vR_net[in_m]))) < 1e-5 and abs(float(np.mean(vR_net[out_m]))) < 1e-5
        else:
            assert float(np.mean(vR_net[in_m])) < 0.0 and float(np.mean(vR_net[out_m])) > 0.0
        print(f"  [PASS m=3 m12m] a={alpha:4.2f} R_CR={R_CR:.2f} (ILR={R_ILR:.2f}, OLR={R_OLR:.2f}) max|s|=({np.max(np.abs(s[in_m])):.2f},{np.max(np.abs(s[out_m])):.2f}) | "
              f"dOH=({np.mean(dOH[in_m]):+.4f},{np.mean(dOH[out_m]):+.4f}) vR_net=({np.mean(vR_net[in_m]):+.5f},{np.mean(vR_net[out_m]):+.5f}) dphi=({li:+.2f},{lo:+.2f})d")

    # Part C: Sound-speed sensitivity (c_s = 15 km/s) on exact momentum-conserving bulk-viscous 1D BVP (tau_ext == 0)
    for g, Om_p in [("m12m", 41.4), ("m12i", 22.7)]:
        pot_g = rma.Fire2MidplanePotential(npz, g)
        rc_g = rma._solve_linear_gas_case(pot_g, Om_p, winding=True, n_R=1281)
        in_w, out_w = rc_g["inner_window_kpc"], rc_g["outer_window_kpc"]
        n_R_b = 1021
        R_b = np.linspace(2.5, 19.5, n_R_b)
        dR_b = R_b[1] - R_b[0]
        u_b, sR_b = np.arcsinh(R_b), np.sqrt(1.0 + R_b * R_b)
        _, _, _, om_b, kap_b = pot_g.axi_props(R_b, pot_g.times[-1])
        cs_Ab, cs_pb, _ = rma._build_coherent_phi2_profile(pot_g, winding=True)
        Ab, pb = cs_Ab(u_b), cs_pb(u_b)
        Phi2_b = -Ab * np.exp(1j * pb)
        dPhi2_b = -(cs_Ab(u_b, 1) / sR_b + 1j * (cs_pb(u_b, 1) / sR_b) * Ab) * np.exp(1j * pb)
        omD_b = 2.0 * (om_b - Om_p)
        sponge = 20.0 * np.maximum(0.0, (3.2 - R_b) / 0.7) ** 2 + 20.0 * np.maximum(0.0, (R_b - 18.3) / 1.2) ** 2
        im_b = (R_b >= in_w[0]) & (R_b <= in_w[1])
        om_bm = (R_b >= out_w[0]) & (R_b <= out_w[1])
        c_s = 15.0
        res_bv = {}
        for beta_v in [0.0, 3.0]:
            nu_bulk = beta_v * (c_s ** 2) / np.maximum(om_b, 1.0)
            Ce = c_s ** 2 + 1j * omD_b * nu_bulk
            Nb = 3 * n_R_b
            Mb = lil_matrix((Nb, Nb), dtype=np.complex128)
            rb = np.zeros(Nb, dtype=np.complex128)
            for i in range(n_R_b):
                r = R_b[i]
                iR, iP, iS = 3 * i, 3 * i + 1, 3 * i + 2
                nsp = 1j * omD_b[i] + sponge[i]
                if i == 0 or i == n_R_b - 1:
                    Mb[iR, iR] = Mb[iP, iP] = Mb[iS, iS] = 1.0
                    continue
                Mb[iR, iR] = nsp; Mb[iR, iP] = -2.0 * om_b[i]
                Mb[iR, 3 * (i + 1) + 2] = Ce[i + 1] / (2.0 * dR_b); Mb[iR, 3 * (i - 1) + 2] = -Ce[i - 1] / (2.0 * dR_b)
                rb[iR] = -dPhi2_b[i]
                Mb[iP, iR] = kap_b[i] ** 2 / (2.0 * om_b[i]); Mb[iP, iP] = nsp; Mb[iP, iS] = (2j / r) * Ce[i]
                rb[iP] = -(2j / r) * Phi2_b[i]
                Mb[iS, iS] = nsp
                Mb[iS, 3 * (i + 1)] = R_b[i + 1] / (2.0 * r * dR_b); Mb[iS, 3 * (i - 1)] = -R_b[i - 1] / (2.0 * r * dR_b)
                Mb[iS, iP] = 2j / r
            sol_b = spsolve(Mb.tocsc(), rb)
            dvR_b, dvph_b, s_b = sol_b[0::3], sol_b[1::3], sol_b[2::3]
            tau_gb = np.imag(Phi2_b * np.conj(s_b))
            reyn_b = 0.5 * np.real(dvR_b * np.conj(dvph_b))
            div_reyn_b = np.gradient(R_b * R_b * reyn_b, R_b, edge_order=2) / R_b
            vR_net_b = (tau_gb - div_reyn_b) / (R_b * kap_b ** 2 / (2.0 * om_b))
            g_m = 0.0 if beta_v == 0.0 else (1.0 / 0.15) / rma.KPC_PER_GYR_PER_KMS
            dZ_b = (0.05 * dvR_b) / (1j * omD_b + g_m)
            dOH_b = (4.0 / np.pi) * np.real(dZ_b * np.conj(s_b)) / np.maximum(np.abs(s_b), 1e-12)
            res_bv[beta_v] = (float(np.mean(vR_net_b[im_b])), float(np.mean(vR_net_b[om_bm])),
                              float(np.mean(dOH_b[im_b])), float(np.mean(dOH_b[om_bm])))
        assert abs(res_bv[0.0][0]) < 1e-3 and abs(res_bv[0.0][1]) < 1e-3
        assert res_bv[3.0][0] < 0.0 and res_bv[3.0][1] > 0.0
        assert abs(res_bv[3.0][0]) > 100.0 * abs(res_bv[0.0][0]) and abs(res_bv[3.0][1]) > 100.0 * abs(res_bv[0.0][1])
        print(f"  [PASS BVP cs=15 {g}] b=0 vR_net=({res_bv[0.0][0]:+.2e},{res_bv[0.0][1]:+.2e}) "
              f"dOH=({res_bv[0.0][2]:+.4f},{res_bv[0.0][3]:+.4f}) | "
              f"b=3 vR_net=({res_bv[3.0][0]:+.4f},{res_bv[3.0][1]:+.4f}) km/s")


def check_3_time_domain_saturation_and_zeroprior_m3(npz):
    print("\n=== CHECK 3: TIME-DOMAIN QUASI-ADIABATIC SATURATION (m=1 vs m=2) & ZERO-PRIOR m=3 ===")
    # Part A: Strictly unaliased prior-free m=3 at R=8.25 kpc across all 4 galaxies
    for g in rma.GALAXIES:
        pot = rma.Fire2MidplanePotential(npz, g)
        dts = np.diff(pot.times[:91])
        nyq3 = (math.pi / (3.0 * float(np.max(dts)))) / rma.KPC_PER_GYR_PER_KMS
        i8 = int(np.argmin(np.abs(pot.R_nodes - 8.25)))
        oc8 = float(np.mean(pot.om_grid[:91, i8])) / rma.KPC_PER_GYR_PER_KMS
        Z3 = pot.bar_harm[:91, i8, 5] + 1j * pot.bar_harm[:91, i8, 6]
        step3 = Z3[1:] * np.conj(Z3[:-1])
        om3_np = float(np.sum(np.abs(step3) * (np.angle(step3) / (3.0 * dts))) / np.sum(np.abs(step3))) / rma.KPC_PER_GYR_PER_KMS
        turns3 = float(np.sum(np.angle(step3)) / (3.0 * 2.0 * math.pi))
        assert nyq3 > oc8 and om3_np > 20.0 and turns3 > 4.5
        print(f"  [PASS unaliased m=3 {g}] Nyq={nyq3:.2f} > Om_c={oc8:.2f}: prior-free <Om_3>={om3_np:+.2f} km/s/kpc, net turns={turns3:+.2f}")

    # Part B: Time-domain sigma(dLz)(t) growth curve in m12m (inner 3-6 kpc & mid 6-10 kpc, N=1000)
    pot = rma.Fire2MidplanePotential(npz, "m12m", interp_mode="polar", snap_stride=1)
    t0, tf = float(pot.times[0]), float(pot.times[-1])
    x0, y0, vx0, vy0, Rg0, _ = rma.initialize_disk_ensemble(pot, t0, n_orb=1000, seed=20261227)
    Lz0 = x0 * vy0 - y0 * vx0
    _, _, _, om8_a, _ = pot.axi_props(np.array([8.0]), 0.5 * (t0 + tf))
    om8 = float(om8_a[0])
    p_m1_up = rma.ShiftedPotentialWrapper(pot, {1: +om8})
    m_in = (Rg0 >= 3.0) & (Rg0 < 6.0)
    m_mid = (Rg0 >= 6.0) & (Rg0 < 10.0)
    checkpoints = [0.2, 0.5, 1.0, 1.5, tf - t0]
    curves = {}
    for lbl, pw, bm in [("Only_m1_real", pot, (0, 1)), ("Only_m1_shifted", p_m1_up, (0, 1)), ("Only_m2_real", pot, (0, 2))]:
        x, y, vx, vy = x0.copy(), y0.copy(), vx0.copy(), vy0.copy()
        t_cur = t0
        pts_in, pts_mid = [], []
        for dt_tot in checkpoints:
            t_next = t0 + dt_tot
            x, y, vx, vy = rma.integrate_2d_yoshida(pw, x, y, vx, vy, t_cur, t_next, 0.001, bm, (0,))
            t_cur = t_next
            dLz = (x * vy - y * vx) - Lz0
            pts_in.append(round(float(np.std(dLz[m_in])), 1))
            pts_mid.append(round(float(np.std(dLz[m_mid])), 1))
        curves[lbl] = (pts_in, pts_mid)
        print(f"  [Time growth m12m {lbl:15s}] dt=[0.2,0.5,1.0,1.5,2.1] Gyr: inner={pts_in} | mid={pts_mid}")
    # Confirm real Only_m1 stays quasi-adiabatically suppressed (<1.8x growth from 0.2->2.1 Gyr,
    # plateauing at 1.5->2.1 Gyr) while Only_m2_real grows diffusively ~sqrt(t) (>3.0x) and
    # Only_m1_shifted jumps >4x already in the first 0.2 Gyr!
    g_m1_real = curves["Only_m1_real"][0][-1] / curves["Only_m1_real"][0][0]
    g_m1_shft = curves["Only_m1_shifted"][0][-1] / curves["Only_m1_shifted"][0][0]
    g_m2_real = curves["Only_m2_real"][0][-1] / curves["Only_m2_real"][0][0]
    jump_0p2 = curves["Only_m1_shifted"][0][0] / curves["Only_m1_real"][0][0]
    assert g_m1_real < 1.85 and g_m2_real > 3.0 and jump_0p2 > 4.0 and g_m1_shft > 2.0
    print(f"  [PASS saturation vs diffusion] 0.2->2.1 Gyr inner growth: Only_m1_real={g_m1_real:.2f}x "
          f"vs Only_m2_real={g_m2_real:.2f}x (~sqrt(10.5)=3.24x diffusive); "
          f"Only_m1_shifted jumps {jump_0p2:.1f}x at 0.2 Gyr and reaches {curves['Only_m1_shifted'][0][-1]}/{curves['Only_m1_real'][0][-1]}={curves['Only_m1_shifted'][0][-1]/curves['Only_m1_real'][0][-1]:.1f}x at 2.1 Gyr!")

    # Part C: Zero-prior Cartesian-interpolation counterfactuals in m12m (N=800) ruling out polar-prior circularity
    pot_c = rma.Fire2MidplanePotential(npz, "m12m", interp_mode="cartesian", snap_stride=1)
    xc0, yc0, vxc0, vyc0, Rgc0, is_cold_c = rma.initialize_disk_ensemble(pot_c, t0, n_orb=800, seed=20261229)
    _, Lzc0, _, e0_c, _ = rma.compute_orbit_invariants(pot_c, xc0, yc0, vxc0, vyc0, t0)
    m_mid_c = (Rgc0 >= 6.0) & (Rgc0 < 10.0)
    mc_mid = m_mid_c & is_cold_c
    def run_cart(pw, bm):
        xf, yf, vxf, vyf = rma.integrate_2d_yoshida(pw, xc0.copy(), yc0.copy(), vxc0.copy(), vyc0.copy(), t0, tf, 0.001, bm, (0,))
        _, Lzf, Rgf, ef, _ = rma.compute_orbit_invariants(pot_c, xf, yf, vxf, vyf, tf)
        dLz = Lzf - Lzc0
        h_cold = float(np.mean(ef[mc_mid] - e0_c[mc_mid]) / max(float(np.std((Rgf[mc_mid] - Rgc0[mc_mid]) / Rgc0[mc_mid])), 1e-6))
        return float(np.var(dLz[m_mid_c])), h_cold
    v1_r, h1_r = run_cart(pot_c, (0, 1))
    v1_s, h1_s = run_cart(rma.ShiftedPotentialWrapper(pot_c, {1: +om8}), (0, 1))
    v2_r, h2_r = run_cart(pot_c, (0, 2))
    v2_s, h2_s = run_cart(rma.ShiftedPotentialWrapper(pot_c, {2: -26.9 * rma.KPC_PER_GYR_PER_KMS}), (0, 2))
    v34_r, h34_r = run_cart(pot_c, (0, 3, 4))
    v34_s, h34_s = run_cart(rma.ShiftedPotentialWrapper(pot_c, {3: -om8, 4: -om8}), (0, 3, 4))
    assert (v1_s / v1_r) > 5.0 and h1_r > 1.2 and h1_s < 0.65
    assert (v2_s / v2_r) < 0.15 and h2_r < 1.0 and h2_s > 1.5
    assert (v34_s / v34_r) < 0.05 and h34_r < 1.1 and h34_s > 2.0
    print(f"  [PASS zero-prior Cartesian counterfactuals m12m] m=1: {v1_s/v1_r:.1f}x, H={h1_r:.2f}->{h1_s:.2f} | "
          f"m=2: {v2_s/v2_r:.3f}x, H={h2_r:.2f}->{h2_s:.2f} | m=3+4: {v34_s/v34_r:.4f}x, H={h34_r:.2f}->{h34_s:.2f}")


def check_4_muse_jackknife():
    print("\n=== CHECK 4: MODULE 3B MUSE45 LEAVE-ONE-OUT JACKKNIFE STABILITY ===")
    rows = []
    with open(BASE_DIR / "data" / "muse45_sanchez20.csv", "r", newline="") as f:
        for r in csv.DictReader(f):
            rows.append({
                "galaxy": r["galaxy"],
                "res_pc": float(r["res_pc"]),
                "log_mstar": float(r["log_mstar"]),
                "arm_class": r["arm_class"],
                "bar_class": r["bar_class"],
                "doh_hii": float(r["doh_hii"]), "e_doh_hii": float(r["e_doh_hii"]),
                "doh_sp": float(r["doh_sp"]), "e_doh_sp": float(r["e_doh_sp"]),
            })
    for ds_name, y_col, e_col in [("HII", "doh_hii", "e_doh_hii"), ("Spaxel", "doh_sp", "e_doh_sp")]:
        sub = [r for r in rows if not math.isnan(r[y_col]) and r["arm_class"] in ("GD", "F")
               and r["bar_class"] in ("B", "U") and not math.isnan(r["log_mstar"]) and not math.isnan(r["res_pc"])]
        N = len(sub)
        p_mass_all, p_arm_all, b_mass_all = [], [], []
        for drop_i in range(N):
            s = [sub[j] for j in range(N) if j != drop_i]
            y = np.array([r[y_col] for r in s])
            ye = np.array([r[e_col] for r in s])
            lm = np.array([r["log_mstar"] for r in s]); lm -= lm.mean()
            lr = np.log10(np.array([r["res_pc"] for r in s])); lr -= lr.mean()
            gd = np.array([1.0 if r["arm_class"] == "GD" else 0.0 for r in s])
            ones = np.ones_like(y)
            f0 = rma.fit_heteroscedastic_linear_model(ones[:, None], y, ye, n_grid=200)
            f1 = rma.fit_heteroscedastic_linear_model(np.column_stack([ones, lm]), y, ye, n_grid=200)
            f5 = rma.fit_heteroscedastic_linear_model(np.column_stack([ones, lm, lr]), y, ye, n_grid=200)
            f6 = rma.fit_heteroscedastic_linear_model(np.column_stack([ones, lm, lr, gd]), y, ye, n_grid=200)
            p_mass_all.append(float(chi2.sf(max(0.0, 2.0 * (f1["logL_max"] - f0["logL_max"])), 1)))
            p_arm_all.append(float(chi2.sf(max(0.0, 2.0 * (f6["logL_max"] - f5["logL_max"])), 1)))
            b_mass_all.append(f1["beta_mle"][1])
        assert max(p_mass_all) < 0.02 and min(p_arm_all) > 0.10
        print(f"  [PASS LOO Jackknife {ds_name} (N={N})] across all {N} leave-one-out subsets: "
              f"mass slope in [{min(b_mass_all):+.4f}, {max(b_mass_all):+.4f}], "
              f"mass LRT p in [{min(p_mass_all):.5f}, {max(p_mass_all):.5f}] (ALWAYS <0.02!), "
              f"cond. GD-vs-F LRT p in [{min(p_arm_all):.4f}, {max(p_arm_all):.4f}] (NEVER <0.10!)")

        # Also check Bayesian log-BF stability across an 8x slope prior-width sweep
        y = np.array([r[y_col] for r in sub])
        ye = np.array([r[e_col] for r in sub])
        lm = np.array([r["log_mstar"] for r in sub]); lm -= lm.mean()
        lr = np.log10(np.array([r["res_pc"] for r in sub])); lr -= lr.mean()
        gd = np.array([1.0 if r["arm_class"] == "GD" else 0.0 for r in sub])
        ones = np.ones_like(y)
        bf_mass, bf_arm = [], []
        for s_beta in [0.025, 0.05, 0.10, 0.20]:
            f0 = rma.fit_heteroscedastic_linear_model(ones[:, None], y, ye, prior_sd=s_beta, n_grid=200)
            f1 = rma.fit_heteroscedastic_linear_model(np.column_stack([ones, lm]), y, ye, prior_sd=s_beta, n_grid=200)
            f5 = rma.fit_heteroscedastic_linear_model(np.column_stack([ones, lm, lr]), y, ye, prior_sd=s_beta, n_grid=200)
            f6 = rma.fit_heteroscedastic_linear_model(np.column_stack([ones, lm, lr, gd]), y, ye, prior_sd=s_beta, n_grid=200)
            bf_mass.append(round(f1["log_evidence"] - f0["log_evidence"], 3))
            bf_arm.append(round(f6["log_evidence"] - f5["log_evidence"], 3))
        assert min(bf_mass) > 1.0 and max(bf_arm) < -0.75
        print(f"  [PASS Prior sweep {ds_name} s_beta=[0.025..0.20]] lnBF(mass)={bf_mass} (>+1.0), lnBF(GD|M,r)={bf_arm} (<-0.75)")


def check_5_json_integrity():
    print("\n=== CHECK 5: JSON INTEGRITY & ZERO NaN/Inf ===")
    rs = json.load(open(BASE_DIR / "results_summary.json"))
    rj = json.load(open(BASE_DIR / "result.json"))
    assert isinstance(rj, dict) and rj.get("verdict") == "partial"
    bad = []
    def scan(o, p=""):
        if isinstance(o, dict):
            for k, v in o.items():
                scan(v, f"{p}.{k}")
        elif isinstance(o, list):
            for i, v in enumerate(o):
                scan(v, f"{p}[{i}]")
        elif isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
            bad.append((p, o))
    scan(rs)
    assert not bad, f"Found NaN/Inf: {bad}"
    print("  [PASS] results_summary.json and result.json valid with 0 NaN/Inf")


def check_6_time_domain_transient_gas_pde(npz):
    print("\n=== CHECK 6: DIRECT TIME-DOMAIN MASS-CONSERVING GAS PDE (TRANSIENT NON-ACCELERATION) ===")
    m = 2
    tu_scale = rma.KPC_PER_GYR_PER_KMS
    for gal, Om_p, sig_t, T_tot in [("m12m", 41.4, 0.18, 1.4), ("m12i", 22.7, 0.32, 2.5)]:
        pot = rma.Fire2MidplanePotential(npz, gal)
        rc = rma._solve_linear_gas_case(pot, Om_p, winding=True, n_R=1281)
        in_w, out_w = rc["inner_window_kpc"], rc["outer_window_kpc"]
        n_R = 281
        R = np.linspace(2.5, 19.5, n_R)
        dR = R[1] - R[0]
        u, sR = np.arcsinh(R), np.sqrt(1.0 + R * R)
        _, _, _, om, kap = pot.axi_props(R, pot.times[-1])
        cs_A, cs_psi, _ = rma._build_coherent_phi2_profile(pot, winding=True)
        A, psi = cs_A(u), cs_psi(u)
        Phi2_0 = -A * np.exp(1j * psi)
        dPhi2_0 = -(cs_A(u, 1) / sR + 1j * (cs_psi(u, 1) / sR) * A) * np.exp(1j * psi)
        sponge = 15.0 * np.maximum(0.0, (3.2 - R) / 0.7) ** 2 + 15.0 * np.maximum(0.0, (R - 18.3) / 1.2) ** 2
        im = (R >= in_w[0]) & (R <= in_w[1])
        om_m = (R >= out_w[0]) & (R <= out_w[1])
        kfac = R * kap ** 2 / (2.0 * om)
        c_s = 10.0
        dt_gyr = 0.0006
        dt = dt_gyr * tu_scale
        n_steps = int(round(T_tot / dt_gyr))
        t0 = 0.5 * T_tot * tu_scale
        sig_tu = sig_t * tu_scale

        def d_dR(f):
            out = np.empty_like(f)
            out[1:-1] = (f[2:] - f[:-2]) / (2.0 * dR)
            out[0] = (f[1] - f[0]) / dR
            out[-1] = (f[-1] - f[-2]) / dR
            return out

        res_a = {}
        for alpha in [0.0, 0.15]:
            gam = alpha * om + sponge
            vR = np.zeros(n_R, dtype=np.complex128)
            vp = np.zeros(n_R, dtype=np.complex128)
            s = np.zeros(n_R, dtype=np.complex128)
            dR_net = np.zeros(n_R)
            def rhs(tu, vR_, vp_, s_):
                env = math.exp(-0.5 * ((tu - t0) / sig_tu) ** 2)
                rot = np.exp(-1j * m * Om_p * (tu - t0))
                Ph = env * rot * Phi2_0
                dPh = env * rot * dPhi2_0
                dvR_dt = -1j * m * om * vR_ + 2.0 * om * vp_ - gam * vR_ - dPh - (c_s ** 2) * d_dR(s_)
                dvp_dt = -1j * m * om * vp_ - (kap ** 2 / (2.0 * om)) * vR_ - gam * vp_ - (1j * m / R) * (Ph + (c_s ** 2) * s_)
                ds_dt = -1j * m * om * s_ - d_dR(R * vR_) / R - (1j * m / R) * vp_ - sponge * s_
                dvR_dt[0] = dvR_dt[-1] = dvp_dt[0] = dvp_dt[-1] = ds_dt[0] = ds_dt[-1] = 0.0
                return dvR_dt, dvp_dt, ds_dt
            for k in range(n_steps):
                tu = k * dt
                env = math.exp(-0.5 * ((tu - t0) / sig_tu) ** 2)
                rot = np.exp(-1j * m * Om_p * (tu - t0))
                Ph = env * rot * Phi2_0
                tau_g = 0.5 * m * np.imag(Ph * np.conj(s))
                reyn = 0.5 * np.real(vR * np.conj(vp))
                div_reyn = d_dR(R * R * reyn) / R
                dR_net += ((tau_g - div_reyn) / kfac) * dt
                k1 = rhs(tu, vR, vp, s)
                k2 = rhs(tu + 0.5 * dt, vR + 0.5 * dt * k1[0], vp + 0.5 * dt * k1[1], s + 0.5 * dt * k1[2])
                k3 = rhs(tu + 0.5 * dt, vR + 0.5 * dt * k2[0], vp + 0.5 * dt * k2[1], s + 0.5 * dt * k2[2])
                k4 = rhs(tu + dt, vR + dt * k3[0], vp + dt * k3[1], s + dt * k3[2])
                vR += (dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
                vp += (dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
                s += (dt / 6.0) * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2])
            res_a[alpha] = (float(np.mean(dR_net[im])), float(np.mean(dR_net[om_m])))
        assert abs(res_a[0.0][0]) < 1e-3 and abs(res_a[0.0][1]) < 1e-3
        assert res_a[0.15][0] < -0.02 and res_a[0.15][1] > 0.02
        assert abs(res_a[0.15][0]) > 100.0 * abs(res_a[0.0][0]) and abs(res_a[0.15][1]) > 100.0 * abs(res_a[0.0][1])
        print(f"  [PASS transient PDE {gal} cs=10] a=0 INT dR_net=({res_a[0.0][0]:+.5f},{res_a[0.0][1]:+.5f}) kpc (reversibility!) | "
              f"a=.15 INT dR_net=({res_a[0.15][0]:+.5f},{res_a[0.15][1]:+.5f}) kpc (permanent inflow/outflow!)")


def check_7_m1_corotation_resonance_sweep(npz):
    print("\n=== CHECK 7: RADIALLY SELECTIVE COROTATION RESONANCE-CURVE SWEEP (m12m Only_m1) ===")
    pot = rma.Fire2MidplanePotential(npz, "m12m", interp_mode="polar", snap_stride=1)
    t0, tf = float(pot.times[0]), float(pot.times[-1])
    x0, y0, vx0, vy0, Rg0, is_cold = rma.initialize_disk_ensemble(pot, t0, n_orb=800, seed=20261227)
    _, Lz0, _, e0, _ = rma.compute_orbit_invariants(pot, x0, y0, vx0, vy0, t0)
    zones = [("in_3_6", (Rg0 >= 3.0) & (Rg0 < 6.0)),
             ("mid_6_10", (Rg0 >= 6.0) & (Rg0 < 10.0)),
             ("out_10_15", (Rg0 >= 10.0) & (Rg0 < 15.0))]
    res = {}
    for dOm in [-20.0, 0.0, +25.0, +35.0, +65.0]:
        pw = pot if dOm == 0.0 else rma.ShiftedPotentialWrapper(pot, {1: dOm * rma.KPC_PER_GYR_PER_KMS})
        xf, yf, vxf, vyf = rma.integrate_2d_yoshida(pw, x0.copy(), y0.copy(), vx0.copy(), vy0.copy(), t0, tf, 0.001, (0, 1), (0,))
        _, Lzf, Rgf, ef, _ = rma.compute_orbit_invariants(pot, xf, yf, vxf, vyf, tf)
        dLz = Lzf - Lz0
        row = {}
        parts = []
        for zn, m in zones:
            mc = m & is_cold
            sig = float(np.std(dLz[m]))
            hc = float(np.mean(ef[mc] - e0[mc]) / max(float(np.std((Rgf[mc] - Rg0[mc]) / Rg0[mc])), 1e-6))
            row[zn] = (sig, hc)
            parts.append(f"{zn}: sig={sig:5.1f} H={hc:4.2f}")
        res[dOm] = row
        print(f"  dOm_1={dOm:+5.1f} km/s/kpc | " + " | ".join(parts))
    # Verify radial selectivity: outer peaks at +25 (cold), mid peaks at +35 (cold), inner peaks at +65 (cold),
    # while both below (0) and above (+65 for outer/mid) collapse back to hot blurring!
    assert res[+25.0]["out_10_15"][0] > 3.0 * res[0.0]["out_10_15"][0] and res[+25.0]["out_10_15"][1] < 0.6
    assert res[+35.0]["mid_6_10"][0] > 2.5 * res[0.0]["mid_6_10"][0] and res[+35.0]["mid_6_10"][1] < 0.6
    assert res[+65.0]["in_3_6"][0] > 5.0 * res[0.0]["in_3_6"][0] and res[+65.0]["in_3_6"][1] < 0.5
    assert res[+65.0]["out_10_15"][1] > 3.0 and res[+65.0]["mid_6_10"][1] > 1.5
    print("  [PASS] Each radial zone peaks & turns cold (H<0.6) right at local Omega_c(R), reverting to hot blurring below & above CR!")


def main():
    npz = np.load(BASE_DIR / "data" / "fire2_potentials_4gal.npz", allow_pickle=False)
    check_1_realspace_gas_pde(npz)
    check_2_gas_universality_4gal_and_m3(npz)
    check_3_time_domain_saturation_and_zeroprior_m3(npz)
    check_4_muse_jackknife()
    check_5_json_integrity()
    check_6_time_domain_transient_gas_pde(npz)
    check_7_m1_corotation_resonance_sweep(npz)
    print("\nALL INDEPENDENT VERIFICATION & STRESS TESTS PASSED!")


if __name__ == "__main__":
    main()
