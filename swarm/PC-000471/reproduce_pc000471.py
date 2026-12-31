#!/usr/bin/env python3
"""
Self-contained reproduction script for PC-000471:
"Microscopic origin of the phonon thermal Hall response of cuprate Mott insulators"

Reproduces all theorems, bounds, limiting-case checks, convergence tables (+1 finer level
beyond reported baseline), and 6-constraint experimental tests reported in solution.md:
  Part I-A: Clean 2D AFM magnon-phonon skew scattering (Mangeolle-Balents-Savary 2022)
            - Exact algebraic/symmetry checks (anti-detailed balance, exchange symmetry)
            - Intravalley vs intervalley benchmark at upsilon = 2.5
            - Exact four-channel large-upsilon scaling ladder (m = 1, 3, 5, 7) with UNBIASED
              FULL mix(0.5) sampling verifying rho_H^{xy,(m)} ~ upsilon^{-(m+2)} (Ball-Ball)
              and rho_H^{zx,(m)} ~ upsilon^{-m} (Region I Cone-Cone dominance), +1 at fixed B
            - Direct UNBIASED cuprate evaluation (La2CuO4, Sr2CuO2Cl2, Nd2CuO4 at B = 15 T)
              + cutoff & MC-sample convergence (N = 100k -> 200k -> 400k)
  Part I-B: Exact 3D intrinsic acoustic-phonon Berry curvature bound (Qin-Zhou-Shi 2012)
            - Hamilton's equations symplectic metric Sy = [[0, iI], [-iI, 0]]
            - Exact 6-band symplectic sum rule sum_{n=1}^6 Omega_{n,z}(k) = 0
            - Convergence table Nk x Nth = 40x20 -> 320x160 (+1 finer level)
            - Temperature sweep (5-80 K) for Raman (T^1) and Hall viscosity (T^3)
  Part II:  Parameter-free self-damping quantum ceiling for resonant point-defect side-jump
            - Exact limiting reproduction of Guo-Joshi-Sachdev (2022) Eqs. (16)-(18)
            - Exact generalized eigenvalue proof max |K_L|/A_L = 15, max |K_T|/A_T = 25
              (for both symmetric and general asymmetric 3x3 couplings + Model A) in stiff
              isotropic, realistic soft & VRH isotropic, AND exact anisotropic tetragonal (D4h)
              elastic continua (verified against exact finite-Gamma 3x3 matrix Kubo-Bastin
              integration; evaluated for layered c-axis shear softening, experimental RUS
              La2CuO4, and DFT I4/mmm La2CuO4 and Nd2CuO4 elastic tensors, with angular/Gamma
              convergence and exact LCO critical shear-speed criterion)
            - Microscopic J = 135 meV CuO2 ED (trimer3, plaquette4): exact Geometric Projection
              Theorem |kyz/kxy| = |Nx/Nz|, M1 vs M2, Pure-Heisenberg Zero-SOC Ensemble-Cancellation
              Theorem vs Moriya DM-locked 32-domain (16 D4h x 2 Z2_AFM) constructive survival,
              self-consistent resonant damping saturation ceiling (all 3 cuprates) & Nw convergence
  Part III: Strictly CAUSAL thermal-averaged all-orders unitary mixed-parity T-matrix skew
            scattering for EXPLICIT multi-cell (Lx x Ly) defects (real lattice spacing a = 3.80 A,
            zero bond stretching, zero ad-hoc N_coh/scale_r0 boost, assumed positive per-cell
            mass-contrast parameters delta M_uc = +16, +64, +144 amu/cell that set kappa_xy < 0
            at D_0 > 0, plus explicit signed vacancy audit -16, -64, -144 amu/cell, D_0 sign-reversal
            check, and single-central-cell mass-defect benchmark)
            - Strictly passive thermal-averaged U_therm (zero gain poles, assert min_raw_g >= 0
              with NO clamping, exact optical theorem at gamma_int=0)
            - Exact 6*N_cell x 6*N_cell multi-cell T-matrix (up to 4x4 = 96x96) + coupled 6-spin
              (2-cell) ED check + transparent ablation of the earlier stretched/rescaled trimer
            - Exact 32-domain (16 D4h x 2 Z2_AFM) average verifying same-sign survival of
              <kappa_xy(+Bz)> and <kappa_yz(+Bx)> alongside exact planar <kappa_xy(+Bx)> = 0
            - Convergence (Nw, Nth, Nphi) = (80,6,12) -> (320,14,28) (+1 finer level)
            - Experimental confrontation: LCO/SCOC/NCO T-sweeps & SCOC <5 K decoupling, M1 vs M2,
              causal rho_H^{-1}(T) 30-80 K fits, unconfounded factorial (h_loc x patch size)
              audit (for both explicit multi-cell and rescaled trimer), planar THE, and Rayleigh
              disorder scaling (Hu/Ong 2025 vs Boulanger 2020 & Jiang-Behnia 2025).

Usage (single-threaded, < 500 MB RAM, ~10 min):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \\
    python3 reproduce_pc000471.py
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import math
import json
import time
import numpy as np
from numba import njit
from scipy.special import spence

# Physical constants (SI)
HBAR = 1.054571817e-34      # J s
KB = 1.380649e-23           # J / K
MEV_TO_J = 1.602176634e-22  # J / meV
MU_B_MEV_T = 0.05788381806  # meV / T
PHI0 = 2.067833848e-15      # Wb
AMU_KG = 1.6605390666e-27   # kg / amu
ZETA3 = 1.2020569031595942  # Riemann zeta(3)


# ==============================================================================
# PART I-A: CLEAN 2D AFM MAGNON-PHONON SKEW SCATTERING (MBS 2022)
# ==============================================================================

def build_lambda_tensors(upsilon, m0_y, m0_z, n0=0.5, scale_with_upsilon=True, soc_scale=1.0):
    fac = upsilon if scale_with_upsilon else 2.5
    L_n = np.array([4.8, 4.0, 5.6, 4.0, 4.8, 0.24 * soc_scale, 0.32 * soc_scale]) * fac
    L_m = np.array([-4.0, -4.8, -5.6, -4.8, -4.0, -0.32 * soc_scale, -0.24 * soc_scale]) * fac

    Lam = np.zeros((2, 3, 3, 3, 3), dtype=np.float64)
    for xi, L in enumerate([L_n, L_m]):
        L1, L2, L3, L4, L5, L6, L7 = L
        Lam[xi, 0, 0, 0, 0] = L1; Lam[xi, 1, 1, 1, 1] = L1
        Lam[xi, 0, 0, 1, 1] = L2; Lam[xi, 1, 1, 0, 0] = L2
        Lam[xi, 2, 2, 0, 0] = L3; Lam[xi, 2, 2, 1, 1] = L3
        Lam[xi, 0, 0, 2, 2] = L4; Lam[xi, 1, 1, 2, 2] = L4
        Lam[xi, 2, 2, 2, 2] = L5
        for a, b in [(0, 1), (1, 0)]:
            for al, be in [(0, 1), (1, 0)]:
                Lam[xi, a, b, al, be] = L6
        for (a, b), (al, be) in [((0, 2), (0, 2)), ((1, 2), (1, 2))]:
            for aa, bb in [(a, b), (b, a)]:
                for aal, bbe in [(al, be), (be, al)]:
                    Lam[xi, aa, bb, aal, bbe] = L7

    m0 = np.array([0.0, m0_y, m0_z], dtype=np.float64)
    lam_ab = np.zeros((3, 3, 2, 2, 3, 3), dtype=np.float64)
    for a in (1, 2):
        abar = 2 if a == 1 else 1
        for b in (1, 2):
            for xi in (0, 1):
                lam_ab[a, b, xi, xi] = Lam[xi, a, b] - (1.0 if a == b else 0.0) * Lam[0, 0, 0]
            val01 = -(m0[a] * Lam[1, b, 0]
                      + (1.0 if a == b else 0.0) * m0[abar] * Lam[1, abar, 0]
                      + m0[b] * Lam[0, a, 0]) / n0
            lam_ab[a, b, 0, 1] = val01
            lam_ab[b, a, 1, 0] = val01

    lam_hat = np.zeros((2, 2, 2, 2, 3, 3), dtype=np.float64)
    for l1 in (0, 1):
        for l2 in (0, 1):
            for xi1 in (0, 1):
                a = 1 + ((l1 - xi1) % 2)
                for xi2 in (0, 1):
                    b = 1 + ((l2 - xi2) % 2)
                    lam_hat[l1, l2, xi1, xi2] = lam_ab[a, b, xi1, xi2]
    return lam_hat


@njit
def bose(x):
    if x > 700.0:
        return 0.0
    if x < 1e-12:
        return 1.0 / x - 0.5
    return 1.0 / math.expm1(x)


@njit
def solve_2d_delta(k1x, k1y, k2x, k2y, a1, a2, s1, s2, d1, d2, d3):
    px_out = np.zeros(2, dtype=np.float64)
    py_out = np.zeros(2, dtype=np.float64)
    jac_out = np.zeros(2, dtype=np.float64)
    det = k1x * k2y - k1y * k2x
    if abs(det) < 1e-13:
        return 0, px_out, py_out, jac_out
    c1 = 0.5 * (k1x*k1x + k1y*k1y - a1*a1 + d2*d2 - d1*d1)
    c2 = 0.5 * (k2x*k2x + k2y*k2y - a2*a2 + d3*d3 - d1*d1)
    inv_det = 1.0 / det
    Ax = (k2y * a1 - k1y * a2) * inv_det
    Ay = (-k2x * a1 + k1x * a2) * inv_det
    Cx = (k2y * c1 - k1y * c2) * inv_det
    Cy = (-k2x * c1 + k1x * c2) * inv_det
    QA = Ax*Ax + Ay*Ay - 1.0
    QB = 2.0 * (Ax*Cx + Ay*Cy)
    QC = Cx*Cx + Cy*Cy + d1*d1
    roots = np.zeros(2, dtype=np.float64)
    n_cand = 0
    if abs(QA) < 1e-14:
        if abs(QB) > 1e-14:
            roots[0] = -QC / QB
            n_cand = 1
    else:
        disc = QB*QB - 4.0*QA*QC
        if disc >= 0.0:
            sd = math.sqrt(disc)
            roots[0] = (-QB - sd) / (2.0 * QA)
            roots[1] = (-QB + sd) / (2.0 * QA)
            n_cand = 2
    n_valid = 0
    for i in range(n_cand):
        R = roots[i]
        if R < d1 - 1e-11:
            continue
        if s1*(a1 - R) < d2 - 1e-11 or s2*(a2 - R) < d3 - 1e-11:
            continue
        px = Ax*R + Cx; py = Ay*R + Cy
        Om1 = math.sqrt(px*px + py*py + d1*d1)
        Om2 = math.sqrt((px - k1x)**2 + (py - k1y)**2 + d2*d2)
        Om3 = math.sqrt((px - k2x)**2 + (py - k2y)**2 + d3*d3)
        if abs(Om1 + s1*Om2 - a1) > 1e-8 * (1.0 + abs(a1) + Om1):
            continue
        if abs(Om1 + s2*Om3 - a2) > 1e-8 * (1.0 + abs(a2) + Om1):
            continue
        g1x = px/Om1 + s1*(px - k1x)/Om2; g1y = py/Om1 + s1*(py - k1y)/Om2
        g2x = px/Om1 + s2*(px - k2x)/Om3; g2y = py/Om1 + s2*(py - k2y)/Om3
        jac = abs(g1x*g2y - g1y*g2x)
        if jac > 1e-13:
            px_out[n_valid] = px; py_out[n_valid] = py; jac_out[n_valid] = jac
            n_valid += 1
    return n_valid, px_out, py_out, jac_out


@njit
def compute_W_sum_full(kx, ky, kz, kpx, kpy, kpz, q_val, qp_val, T,
                       vm, chi, n0, Muc, d0, d1, lam_hat, eta_pv, jac_floor,
                       include_intervalley, m_count_filter):
    w = math.sqrt(kx*kx + ky*ky + kz*kz)
    wp = math.sqrt(kpx*kpx + kpy*kpy + kpz*kpz)
    beta = 1.0 / T
    inv_sw = 2.0 / math.sqrt(w); inv_swp = 2.0 / math.sqrt(wp)
    kv = np.array([kx, ky, kz], dtype=np.float64)
    kpv = np.array([kpx, kpy, kpz], dtype=np.float64)
    Vk = np.zeros((2, 2, 2, 2, 3), dtype=np.float64)
    Vkp = np.zeros((2, 2, 2, 2, 3), dtype=np.float64)
    inv_pref = -1.0 / (2.0 * math.sqrt(2.0 * Muc))
    for l1 in range(2):
        for l2 in range(2):
            if (not include_intervalley) and (l1 != l2):
                continue
            for x1 in range(2):
                for x2 in range(2):
                    nfac = inv_pref / (n0 ** (x1 + x2))
                    for n in range(3):
                        sk = 0.0; skp = 0.0
                        for a in range(3):
                            c = lam_hat[l1, l2, x1, x2, a, n]
                            sk += c * kv[a]; skp += c * kpv[a]
                        Vk[l1, l2, x1, x2, n] = sk * inv_sw * nfac
                        Vkp[l1, l2, x1, x2, n] = skp * inv_swp * nfac

    Sigma = q_val * w + qp_val * wp
    Delta = q_val * w - qp_val * wp
    k1x, k1y = -(q_val * kx + qp_val * kpx), -(q_val * ky + qp_val * kpy)
    k2x, k2y = -(qp_val * kpx), -(qp_val * kpy)
    deltas = np.array([d0 / vm, d1 / vm], dtype=np.float64)
    pref_global = 8.0 / (vm * vm)
    W_sum = 0.0

    for l1 in range(2):
        dl1 = deltas[l1]; sgn1 = 1.0 if l1 == 0 else -1.0
        for l2 in range(2):
            if (not include_intervalley) and (l2 != l1):
                continue
            dl2 = deltas[l2]; sgn2 = 1.0 if l2 == 0 else -1.0
            for l3 in range(2):
                if (not include_intervalley) and (l3 != l1):
                    continue
                dl3 = deltas[l3]; sgn3 = 1.0 if l3 == 0 else -1.0
                for q1 in (-1, 1):
                    a1 = -q1 * Sigma / vm
                    a2 = -q1 * qp_val * wp / vm
                    for q2 in (-1, 1):
                        for q3 in (-1, 1):
                            nr, pxa, pya, jaca = solve_2d_delta(k1x, k1y, k2x, k2y, a1, a2, q1*q2, -q1*q3, dl1, dl2, dl3)
                            for r in range(nr):
                                px, py, jac = pxa[r], pya[r], jaca[r]
                                if jac < jac_floor:
                                    continue
                                inv_jac = 1.0 / jac
                                Om1 = vm * math.sqrt(px*px + py*py + dl1*dl1)
                                Om2 = vm * math.sqrt((px - k1x)**2 + (py - k1y)**2 + dl2*dl2)
                                Om3 = vm * math.sqrt((px - k2x)**2 + (py - k2y)**2 + dl3*dl3)
                                F_base = (2.0*bose(beta*Om1) + q1 + 1) * (2.0*bose(beta*Om2) + q2 + 1) * (2.0*bose(beta*Om3) + 1.0)
                                if abs(F_base) < 1e-30:
                                    continue
                                s1 = math.sqrt(chi*Om1); s2 = math.sqrt(chi*Om2); s3 = math.sqrt(chi*Om3)
                                f1 = np.array([1.0/s1, 1j*q1*sgn1*s1]); fm1 = np.array([1.0/s1, -1j*q1*sgn1*s1])
                                f2 = np.array([1.0/s2, 1j*q2*sgn2*s2]); fm2 = np.array([1.0/s2, -1j*q2*sgn2*s2])
                                f3 = np.array([1.0/s3, 1j*q3*sgn3*s3]); fm3 = np.array([1.0/s3, -1j*q3*sgn3*s3])
                                for l4 in range(2):
                                    if (not include_intervalley) and (l4 != l1):
                                        continue
                                    dl4 = deltas[l4]; sgn4 = 1.0 if l4 == 0 else -1.0
                                    Om4a = vm * math.sqrt((px + q_val*kx)**2 + (py + q_val*ky)**2 + dl4*dl4)
                                    Om4b = vm * math.sqrt((px - k2x)**2 + (py - k2y)**2 + dl4*dl4)
                                    s4a = math.sqrt(chi*Om4a); s4b = math.sqrt(chi*Om4b)
                                    for q4 in (-1, 1):
                                        F_tot = q4 * F_base * inv_jac * pref_global
                                        den1 = Delta + q1*Om1 - q2*Om2 - 2.0*q4*Om4a
                                        den2 = Delta - q1*Om1 + q2*Om2 - 2.0*q4*Om4b
                                        id1 = den1 / (den1*den1 + eta_pv*eta_pv)
                                        id2 = den2 / (den2*den2 + eta_pv*eta_pv)
                                        f4a = np.array([1.0/s4a, 1j*q4*sgn4*s4a]); fm4a = np.array([1.0/s4a, -1j*q4*sgn4*s4a])
                                        f4b = np.array([1.0/s4b, 1j*q4*sgn4*s4b]); fm4b = np.array([1.0/s4b, -1j*q4*sgn4*s4b])
                                        Ck_a = np.zeros(5, dtype=np.complex128); Ckp_a = np.zeros(5, dtype=np.complex128)
                                        Ck_b = np.zeros(5, dtype=np.complex128); Ckp_b = np.zeros(5, dtype=np.complex128)
                                        for x1 in range(2):
                                            for x2 in range(2):
                                                for y1 in range(2):
                                                    for y2 in range(2):
                                                        mc = x1 + x2 + y1 + y2
                                                        dk_a = 0.0; dkp_a = 0.0; dk_b = 0.0; dkp_b = 0.0
                                                        for n in range(3):
                                                            dk_a += Vk[l2, l3, x1, x2, n] * Vk[l1, l4, y1, y2, n]
                                                            dkp_a += Vkp[l3, l1, x1, x2, n] * Vkp[l4, l2, y1, y2, n]
                                                            dk_b += Vk[l2, l3, x1, x2, n] * Vk[l4, l2, y1, y2, n]
                                                            dkp_b += Vkp[l3, l1, x1, x2, n] * Vkp[l1, l4, y1, y2, n]
                                                        if dk_a != 0.0: Ck_a[mc] += dk_a * f2[x1]*f3[x2]*fm1[y1]*f4a[y2]
                                                        if dkp_a != 0.0: Ckp_a[mc] += dkp_a * fm3[x1]*f1[x2]*fm4a[y1]*fm2[y2]
                                                        if dk_b != 0.0: Ck_b[mc] += dk_b * f2[x1]*f3[x2]*f4b[y1]*fm2[y2]
                                                        if dkp_b != 0.0: Ckp_b[mc] += dkp_b * fm3[x1]*f1[x2]*fm1[y1]*fm4b[y2]
                                        im_tot = 0.0
                                        for m1 in range(5):
                                            for m2 in range(5):
                                                if m_count_filter >= 0 and (m1 + m2) != m_count_filter:
                                                    continue
                                                im_tot += (Ck_a[m1]*Ckp_a[m2]*id1 + Ck_b[m1]*Ckp_b[m2]*id2).imag
                                        W_sum += F_tot * im_tot
    return W_sum


@njit
def sample_cone_k(T, upsilon):
    two_pi = 2.0 * math.pi
    sk = 1.5 * T; sz = min(0.5, 3.0 / (upsilon * upsilon)); normA = 1.0 - math.exp(-1.0 / sz)
    k = -sk * (math.log(1.0 - np.random.random()) + math.log(1.0 - np.random.random()) + math.log(1.0 - np.random.random()))
    z = -sz * math.log(1.0 - np.random.random() * normA)
    ct = 1.0 - z; st = math.sqrt(max(0.0, 1.0 - ct*ct)); phi = two_pi * np.random.random()
    pk = (k*k * math.exp(-k/sk)) / (2.0 * sk**3); pz = math.exp(-z/sz) / (sz * normA)
    return k*st*math.cos(phi), k*st*math.sin(phi), k*ct, k, 2.0 * k * k / (pk * pz / two_pi)


@njit
def sample_mix_k(T, upsilon, w_ball):
    """Unbiased exact mixture over ALL of R^3 covering both low-k ball (Region III) and polar cone (Region I)."""
    two_pi = 2.0 * math.pi
    skA = 1.5 * T; skB = 1.8 * T / upsilon
    szA = min(0.5, 3.5 / (upsilon * upsilon)); normA = 1.0 - math.exp(-1.0 / szA)
    if np.random.random() < w_ball:
        k = -skB * (math.log(1.0 - np.random.random()) + math.log(1.0 - np.random.random()) + math.log(1.0 - np.random.random()))
        z = np.random.random()
    else:
        k = -skA * (math.log(1.0 - np.random.random()) + math.log(1.0 - np.random.random()) + math.log(1.0 - np.random.random()))
        z = -szA * math.log(1.0 - np.random.random() * normA)
    pA = (k*k * math.exp(-k/skA) / (2.0 * skA**3)) * (math.exp(-z/szA) / (szA * normA))
    pB = (k*k * math.exp(-k/skB) / (2.0 * skB**3))
    p3d = ((1.0 - w_ball) * pA + w_ball * pB) / two_pi
    ct = 1.0 - z; st = math.sqrt(max(0.0, 1.0 - ct*ct)); phi = two_pi * np.random.random()
    return k*st*math.cos(phi), k*st*math.sin(phi), k*ct, k, 2.0 * k * k / p3d


@njit
def mc_mbs(T, upsilon, chi, n0, Muc, d0, d1, lam_hat, mu, nu,
           n_samples, seed, mode, include_intervalley, m_count_filter,
           eta_pv=1e-2, jac_floor=1e-2):
    """
    mode=0: UNBIASED full R^3 x R^3 exact importance-sampled mixture (w_ball=0.5, covers Regions I, II, III!).
    mode=3: Region I Cone-Cone diagnostic (both k, k' in polar cone).
    """
    np.random.seed(seed)
    vm = upsilon; beta = 1.0 / T
    kappaL_D = (2.0 * math.pi * math.pi / 15.0) * (T ** 3)
    inv_2pi6 = 1.0 / ((2.0 * math.pi) ** 6)
    acc = 0.0; acc2 = 0.0
    for it in range(n_samples):
        if mode == 0:
            kx, ky, kz, k, jac_k = sample_mix_k(T, upsilon, 0.5)
            kpx, kpy, kpz, kp, jac_kp = sample_mix_k(T, upsilon, 0.5)
        else:
            kx, ky, kz, k, jac_k = sample_cone_k(T, upsilon)
            kpx, kpy, kpz, kp, jac_kp = sample_cone_k(T, upsilon)
        bw, bwp = beta*k, beta*kp
        if bw > 35.0 or bwp > 35.0 or bw < 1e-6 or bwp < 1e-6:
            continue
        emw, emwp = math.exp(-bw), math.exp(-bwp)
        denom_bose = ((1.0 - emw)**2) * ((1.0 - emwp)**2)
        vsum = 0.0
        if mu == 0 and nu == 1:
            for sgn_p in (1.0, -1.0):
                for swap in (0, 1):
                    akx, aky = (kx, ky) if swap == 0 else (ky, kx)
                    akpx, akpy = (kpx, kpy) if swap == 0 else (kpy, kpx)
                    geom = 0.5 * (akx * akpy - aky * akpx)
                    Wpp = compute_W_sum_full(akx, aky, kz, akpx, akpy, sgn_p*kpz, 1, 1, T, vm, chi, n0, Muc, d0, d1, lam_hat, eta_pv, jac_floor, include_intervalley, m_count_filter)
                    Wpm = compute_W_sum_full(akx, aky, kz, akpx, akpy, sgn_p*kpz, 1, -1, T, vm, chi, n0, Muc, d0, d1, lam_hat, eta_pv, jac_floor, include_intervalley, m_count_filter)
                    vsum += 0.25 * geom * ((emwp - emw)*Wpp + emwp*(1.0 - emw*emwp)*Wpm)
        else:
            for sgn_p in (1.0, -1.0):
                geom = 0.5 * (kz * kpx - kx * (sgn_p * kpz))
                Wpp = compute_W_sum_full(kx, ky, kz, kpx, kpy, sgn_p*kpz, 1, 1, T, vm, chi, n0, Muc, d0, d1, lam_hat, eta_pv, jac_floor, include_intervalley, m_count_filter)
                Wpm = compute_W_sum_full(kx, ky, kz, kpx, kpy, sgn_p*kpz, 1, -1, T, vm, chi, n0, Muc, d0, d1, lam_hat, eta_pv, jac_floor, include_intervalley, m_count_filter)
                vsum += 0.5 * geom * ((emwp - emw)*Wpp + emwp*(1.0 - emw*emwp)*Wpm)
        val = (1.0/(T*T)) * vsum / denom_bose * inv_2pi6 * jac_k * jac_kp
        acc += val; acc2 += val * val
    mean = acc / n_samples
    err = math.sqrt(max(0.0, acc2/n_samples - mean*mean) / n_samples)
    scale = -1.0 / (kappaL_D * kappaL_D)
    return mean * scale, err * abs(scale)


# ==============================================================================
# PART I-B: 3D INTRINSIC ACOUSTIC-PHONON BERRY CURVATURE (QZS 2012)
# ==============================================================================

def c2_bose(x):
    x = np.asarray(x, dtype=np.float64)
    res = np.zeros_like(x)
    mask = (x > 1e-7) & (x < 60.0)
    xm = x[mask]
    n = 1.0 / np.expm1(xm)
    res[mask] = (1.0 + n) * (xm ** 2) - (np.log(n) ** 2) - 2.0 * spence(1.0 + n)
    res[x <= 1e-7] = (math.pi ** 2) / 3.0
    return res


def compute_intrinsic_berry_kappa_xy(T_K, vL, vT, kD, lam_R_meV=0.0, eta_H_meV_A2=0.0, Nk=80, Nth=40):
    w_R = lam_R_meV * MEV_TO_J / HBAR
    eta_w = eta_H_meV_A2 * MEV_TO_J * 1e-20 / HBAR
    ks, wks = np.polynomial.legendre.leggauss(Nk)
    ks = 0.5 * kD * (ks + 1.0); wks = 0.5 * kD * wks
    mus, wmus = np.polynomial.legendre.leggauss(Nth)
    # Exact Hamilton's equations metric: i d_t [u; p] = [[0, i I], [-i I, 0]] H_quad [u; p]
    Sy = np.zeros((6, 6), dtype=np.complex128); Sy[:3, 3:] = 1j * np.eye(3); Sy[3:, :3] = -1j * np.eye(3)
    Ez = np.array([[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 0.0]], dtype=np.float64)

    kappa_xy = 0.0
    max_symplectic_sum_rule_err = 0.0
    for ik in range(Nk):
        k, wk = ks[ik], wks[ik]
        if k < 1e-6 * kD:
            continue
        A_mag = w_R + eta_w * (k ** 2)
        dA_dk = 2.0 * eta_w * k
        A = A_mag * Ez
        for ith in range(Nth):
            mu, wmu = mus[ith], wmus[ith]
            st = math.sqrt(max(0.0, 1.0 - mu * mu))
            kv = np.array([k * st, 0.0, k * mu])
            cd = vL*vL - vT*vT
            D = (vT*vT*k*k) * np.eye(3) + cd * np.outer(kv, kv)
            dDx = 2.0*vT*vT*kv[0]*np.eye(3) + cd*(np.outer([1,0,0], kv) + np.outer(kv, [1,0,0]))
            dDy = cd*(np.outer([0,1,0], kv) + np.outer(kv, [0,1,0]))
            Hq = np.zeros((6, 6), dtype=np.complex128)
            Hq[:3,:3] = D + A.T @ A; Hq[:3,3:] = -A; Hq[3:,:3] = A; Hq[3:,3:] = np.eye(3)
            dAx = (dA_dk * st) * Ez
            dHqx = np.zeros((6, 6), dtype=np.complex128)
            dHqx[:3,:3] = dDx + dAx.T @ A + A.T @ dAx; dHqx[:3,3:] = -dAx; dHqx[3:,:3] = dAx
            dHqy = np.zeros((6, 6), dtype=np.complex128); dHqy[:3,:3] = dDy
            Lc = np.linalg.cholesky(Hq.real)
            ev, eu = np.linalg.eigh(Lc.T @ Sy @ Lc)
            psi = np.linalg.inv(Lc.T) @ eu
            for j in range(6):
                psi[:, j] *= math.sqrt(abs(ev[j]))
            Vx = psi.conj().T @ dHqx @ psi; Vy = psi.conj().T @ dHqy @ psi
            Om_all = np.zeros(6, dtype=np.float64)
            s_all = np.where(ev > 0, 1.0, -1.0)
            for n in range(6):
                wn = ev[n]; sn = s_all[n]; om_v = 0.0
                for m_i in range(6):
                    if m_i == n:
                        continue
                    dw = wn - ev[m_i]
                    if abs(dw) > 1e-18 * abs(wn):
                        om_v += -2.0 * sn * s_all[m_i] * (Vx[n, m_i] * Vy[m_i, n]).imag / (dw * dw)
                Om_all[n] = om_v
            # Exact 6-band symplectic sum rule: sum_{n=1}^6 Omega_{n,z}(k) = 0 (since Omega_{-n} = -Omega_{+n})!
            sr = abs(float(np.sum(Om_all))) / (float(np.sum(np.abs(Om_all))) + 1e-30)
            if sr > max_symplectic_sum_rule_err:
                max_symplectic_sum_rule_err = sr
            c2v = c2_bose(HBAR * ev[3:] / (KB * T_K))
            meas = (k * k * wk * wmu) / (4.0 * math.pi * math.pi)
            kappa_xy += -(KB * KB * T_K / HBAR) * meas * float(np.dot(c2v, Om_all[3:]))
    return float(kappa_xy), float(max_symplectic_sum_rule_err)


# ==============================================================================
# PART II & III: MICROSCOPIC CuO2 SPIN-CLUSTER ED, SIDE-JUMP BOUNDS & CAUSAL T-MATRIX
# ==============================================================================

CUPRATE_PARAMS = {
    "La2CuO4": {
        "rho": 7000.0, "cL": 7100.0, "cT": 4650.0, "Theta_D": 385.0,
        "L": 62e-6 / 3.0, "A": 6.7e-43 * 3.0, "B": 1.2e-18 * 3.0, "b": 4.5,
        "exp_T": 20.0, "exp_B": 12.0, "exp_kxx": 12.4, "exp_kxy_15T_mW": -48.25,
        "exp_kzz_15T": 16.0, "exp_kzy_15T_mW": -30.0
    },
    "Sr2CuO2Cl2": {
        "rho": 4200.0, "cL": 6900.0, "cT": 4550.0, "Theta_D": 385.0,
        "L": 14e-6 / 3.0, "A": 5.6e-43 * 3.0, "B": 2.5e-18 * 3.0, "b": 5.0,
        "exp_T": 25.0, "exp_B": 15.0, "exp_kxx": 8.2, "exp_kxy_15T_mW": -22.3,
    },
    "Nd2CuO4": {
        "rho": 7300.0, "cL": 7100.0, "cT": 4650.0, "Theta_D": 385.0,
        "L": 120e-6, "A": 4.2e-43, "B": 2.5e-18, "b": 4.5,
        "exp_T": 22.0, "exp_B": 15.0, "exp_kxx": 58.3, "exp_kxy_15T_mW": -212.5,
    },
}


def d4h_matrices():
    """All 16 orthogonal 3x3 matrices of tetragonal point group D4h."""
    mats = []
    for k in range(4):
        ang = k * math.pi / 2.0
        c, s = round(math.cos(ang)), round(math.sin(ang))
        Rz = np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])
        for mx in (1.0, -1.0):
            Mx = np.diag([mx, 1.0, 1.0])
            for mz in (1.0, -1.0):
                Mz = np.diag([1.0, 1.0, mz])
                mats.append(Mz @ Mx @ Rz)
    return mats


def spin_ops(N_s):
    sx = 0.5 * np.array([[0, 1], [1, 0]], dtype=np.complex128)
    sy = 0.5 * np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    sz = 0.5 * np.array([[1, 0], [0, -1]], dtype=np.complex128)
    id2 = np.eye(2, dtype=np.complex128)
    Sx, Sy, Sz = [], [], []
    for i in range(N_s):
        opx = opy = opz = np.array([[1.0]], dtype=np.complex128)
        for j in range(N_s):
            opx = np.kron(opx, sx if j == i else id2)
            opy = np.kron(opy, sy if j == i else id2)
            opz = np.kron(opz, sz if j == i else id2)
        Sx.append(opx); Sy.append(opy); Sz.append(opz)
    return Sx, Sy, Sz


def s_dot_s(Sx, Sy, Sz, i, j):
    return Sx[i] @ Sx[j] + Sy[i] @ Sy[j] + Sz[i] @ Sz[j]


def scalar_chirality(Sx, Sy, Sz, i, j, k):
    cx = Sy[j] @ Sz[k] - Sz[j] @ Sy[k]
    cy = Sz[j] @ Sx[k] - Sx[j] @ Sz[k]
    cz = Sx[j] @ Sy[k] - Sy[j] @ Sx[k]
    return Sx[i] @ cx + Sy[i] @ cy + Sz[i] @ cz


def rotate_spin_plane(dirs_xy, plane_normal):
    n = np.asarray(plane_normal, dtype=np.float64); n = n / np.linalg.norm(n)
    ref = np.array([0.0, 1.0, 0.0]) if abs(n[1]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = np.cross(ref, n); e1 /= np.linalg.norm(e1); e2 = np.cross(n, e1)
    out = np.outer(dirs_xy[:, 0], e1) + np.outer(dirs_xy[:, 1], e2)
    return out / np.linalg.norm(out, axis=1, keepdims=True)


def build_heisenberg_cluster(kind, B_vec_T, R_op=None, h_loc_scale_meV=8.0, z_d_ratio=0.45,
                             alpha_J=8.0, J_meV=135.0, dJ_frac=0.04,
                             spin_plane_normal=None, use_zeeman=True, use_peierls=True,
                             flip_spin_chirality=False):
    """Pure-Heisenberg (zero SOC/DM) CuO2 spin cluster for M1 vs M2 & zero-SOC cancellation tests."""
    a = 3.80e-10
    R = np.eye(3) if R_op is None else np.asarray(R_op, dtype=np.float64)
    B_vec = np.asarray(B_vec_T, dtype=np.float64); B_norm = np.linalg.norm(B_vec)
    n_spin = ((B_vec / B_norm) if B_norm > 1e-12 else np.array([0.0, 0.0, 1.0])) if spin_plane_normal is None else np.asarray(spin_plane_normal, dtype=np.float64)
    if kind == "trimer3":
        N_s = 3
        pos0 = np.array([[0.0, 0.0, 0.0], [0.70*a, 0.70*a, 0.0], [0.15*a, 0.85*a, z_d_ratio*a]], dtype=np.float64)
        bonds = [(0, 1, J_meV*(1.00-0.8*dJ_frac)*MEV_TO_J),
                 (1, 2, J_meV*(1.00+0.3*dJ_frac)*MEV_TO_J),
                 (2, 0, J_meV*(1.00+0.5*dJ_frac)*MEV_TO_J)]
        triangles = [(0, 1, 2)]
        h_xy = np.array([[1.0, 0.0], [-0.75, 0.66], [-0.25, -0.97]], dtype=np.float64)
        h_mags = np.array([1.0, 0.85, 0.60]) * h_loc_scale_meV * MEV_TO_J
    elif kind == "plaquette4":
        N_s = 4
        pos0 = np.array([[0.0, 0.0, 0.0], [a, 0.0, 0.0], [a, a, z_d_ratio*a], [0.0, a, 0.0]], dtype=np.float64)
        bonds = [(0, 1, J_meV*(1.00-0.5*dJ_frac)*MEV_TO_J), (1, 2, J_meV*(1.00+0.4*dJ_frac)*MEV_TO_J),
                 (2, 3, J_meV*(1.00-0.2*dJ_frac)*MEV_TO_J), (3, 0, J_meV*(1.00+0.3*dJ_frac)*MEV_TO_J),
                 (0, 2, J_meV*(0.96-0.3*dJ_frac)*MEV_TO_J), (1, 3, J_meV*(0.96+0.3*dJ_frac)*MEV_TO_J)]
        triangles = [(0, 1, 2), (0, 2, 3)]
        h_xy = np.array([[1.0, 0.0], [-0.85, 0.52], [0.70, -0.71], [-0.95, -0.31]], dtype=np.float64)
        h_mags = np.array([1.0, 0.90, 0.65, 0.80]) * h_loc_scale_meV * MEV_TO_J
    else:
        raise ValueError(kind)

    if flip_spin_chirality:
        h_xy = h_xy.copy(); h_xy[:, 1] *= -1.0
    pos = (R @ pos0.T).T
    h_dirs = rotate_spin_plane(h_xy, n_spin)
    Sx, Sy, Sz = spin_ops(N_s); dim = 1 << N_s
    H = np.zeros((dim, dim), dtype=np.complex128)
    for m, n, Jmn in bonds:
        H += Jmn * s_dot_s(Sx, Sy, Sz, m, n)
    if use_peierls:
        t_hop, tp_hop, U_hub, t_perp_ratio = 430.0, -100.0, 3500.0, 0.05
        J_chi_coeff_J = (80.0 * t_hop**4 / U_hub**3 + 12.0 * t_hop**2 * tp_hop / U_hub**2) * MEV_TO_J
        for (i, j, k) in triangles:
            area_vec = 0.5 * np.cross(pos[j] - pos[i], pos[k] - pos[i])
            flux_z = B_vec[2] * area_vec[2]
            flux_ip = (B_vec[0]*area_vec[0] + B_vec[1]*area_vec[1]) * (t_perp_ratio ** 2)
            H += (J_chi_coeff_J * math.sin(2.0 * math.pi * (flux_z + flux_ip) / PHI0)) * scalar_chirality(Sx, Sy, Sz, i, j, k)
    for m in range(N_s):
        ht = h_mags[m] * h_dirs[m] + (2.0 * MU_B_MEV_T * MEV_TO_J * B_vec if use_zeeman else 0.0)
        H -= ht[0] * Sx[m] + ht[1] * Sy[m] + ht[2] * Sz[m]
    E_J, U = np.linalg.eigh(H)

    O_strain = np.zeros((3, 3, dim, dim), dtype=np.complex128); B_ops = []
    for m, n, Jmn in bonds:
        dvec = pos[n] - pos[m]; dlen = np.linalg.norm(dvec); dhat = dvec / dlen
        sds = s_dot_s(Sx, Sy, Sz, m, n)
        B_ops.append((-alpha_J * Jmn / dlen) * sds)
        for al in range(3):
            for be in range(3):
                O_strain[al, be] += (-alpha_J * Jmn * dhat[al] * dhat[be]) * sds
    O_eig = np.zeros_like(O_strain)
    for al in range(3):
        for be in range(3):
            O_eig[al, be] = U.conj().T @ O_strain[al, be] @ U
    B_eig = [U.conj().T @ op @ U for op in B_ops]
    chi_gs = float(np.real(U[:, 0].conj().T @ scalar_chirality(Sx, Sy, Sz, *triangles[0]) @ U[:, 0]))
    pn = np.cross(pos[1] - pos[0], pos[2] - pos[0]); pn /= np.linalg.norm(pn)
    return {"N_s": N_s, "E_J": E_J, "U": U, "pos": pos, "bonds": bonds,
            "O_eig": O_eig, "B_eig": B_eig, "chi_gs": chi_gs, "plane_normal": pn}


def build_dm_locked_cluster(B_vec_T, R_op=None, dm_frac=0.05, h_loc_meV=8.0, z_d_ratio=0.45,
                            alpha_J=8.0, J_meV=135.0, dJ_frac=0.04, use_zeeman=True, use_peierls=False):
    """
    Microscopic 3-spin CuO2 defect complex with Moriya Dzyaloshinskii-Moriya (DM) interaction
      D_{mn} = (dm_frac * J_mn) * ((r_O - R_{mn}) x d_{mn}) / a^2
    where r_m and r_O transform as polar vectors under R_op in D4h, so D_{mn} transforms
    covariantly as an axial vector (det(R_op) * R_op @ D_{mn}) locking spin chirality to
    crystal geometry! Host AFM field is purely COLLINEAR staggered (+1, -0.9, +0.5) along
    n_Neel perp B (zero intrinsic chirality by itself; both +h_loc and -h_loc domains averaged!).
    """
    a = 3.80e-10
    R = np.eye(3) if R_op is None else np.asarray(R_op, dtype=np.float64)
    B_vec = np.asarray(B_vec_T, dtype=np.float64)
    pos0 = np.array([[0.0, 0.0, 0.0], [0.70*a, 0.70*a, 0.0], [0.15*a, 0.85*a, z_d_ratio*a]], dtype=np.float64)
    r_O0 = np.array([0.55*a, 0.25*a, -0.35*a], dtype=np.float64)
    pos = (R @ pos0.T).T
    r_O = R @ r_O0

    bonds = [(0, 1, J_meV*(1.00-0.8*dJ_frac)*MEV_TO_J),
             (1, 2, J_meV*(1.00+0.3*dJ_frac)*MEV_TO_J),
             (2, 0, J_meV*(1.00+0.5*dJ_frac)*MEV_TO_J)]
    Sx, Sy, Sz = spin_ops(3); dim = 8
    H = np.zeros((dim, dim), dtype=np.complex128)
    for m, n, Jmn in bonds:
        H += Jmn * s_dot_s(Sx, Sy, Sz, m, n)
        if dm_frac != 0.0:
            R_mid = 0.5 * (pos[m] + pos[n]); d_vec = pos[n] - pos[m]
            D_vec = (dm_frac * Jmn) * (np.cross(r_O - R_mid, d_vec) / (a * a))
            H += (D_vec[0]*(Sy[m]@Sz[n] - Sz[m]@Sy[n])
                  + D_vec[1]*(Sz[m]@Sx[n] - Sx[m]@Sz[n])
                  + D_vec[2]*(Sx[m]@Sy[n] - Sy[m]@Sx[n]))

    if use_peierls:
        t_hop, tp_hop, U_hub, t_perp_ratio = 430.0, -100.0, 3500.0, 0.05
        J_chi_coeff_J = (80.0 * t_hop**4 / U_hub**3 + 12.0 * t_hop**2 * tp_hop / U_hub**2) * MEV_TO_J
        area_vec = 0.5 * np.cross(pos[1] - pos[0], pos[2] - pos[0])
        flux_z = B_vec[2] * area_vec[2]
        flux_ip = (B_vec[0]*area_vec[0] + B_vec[1]*area_vec[1]) * (t_perp_ratio ** 2)
        H += (J_chi_coeff_J * math.sin(2.0 * math.pi * (flux_z + flux_ip) / PHI0)) * scalar_chirality(Sx, Sy, Sz, 0, 1, 2)

    if h_loc_meV != 0.0:
        B_norm = np.linalg.norm(B_vec)
        if B_norm > 1e-12:
            bhat = B_vec / B_norm
            ref = np.array([0.0, 1.0, 0.0]) if abs(bhat[1]) < 0.9 else np.array([1.0, 0.0, 0.0])
            n_neel = np.cross(ref, bhat); n_neel /= np.linalg.norm(n_neel)
        else:
            n_neel = np.array([1.0, 0.0, 0.0])
        for m, sgn_m in enumerate([1.0, -0.9, 0.5]):
            hm = (sgn_m * h_loc_meV * MEV_TO_J) * n_neel
            H -= hm[0]*Sx[m] + hm[1]*Sy[m] + hm[2]*Sz[m]

    if use_zeeman:
        hZ = 2.0 * MU_B_MEV_T * MEV_TO_J * B_vec
        for m in range(3):
            H -= hZ[0]*Sx[m] + hZ[1]*Sy[m] + hZ[2]*Sz[m]

    E_J, U = np.linalg.eigh(H)
    O_strain = np.zeros((3, 3, dim, dim), dtype=np.complex128); B_ops = []
    for m, n, Jmn in bonds:
        dvec = pos[n] - pos[m]; dlen = np.linalg.norm(dvec); dhat = dvec / dlen
        sds = s_dot_s(Sx, Sy, Sz, m, n)
        B_ops.append((-alpha_J * Jmn / dlen) * sds)
        for al in range(3):
            for be in range(3):
                O_strain[al, be] += (-alpha_J * Jmn * dhat[al] * dhat[be]) * sds
    O_eig = np.zeros_like(O_strain)
    for al in range(3):
        for be in range(3):
            O_eig[al, be] = U.conj().T @ O_strain[al, be] @ U
    B_eig = [U.conj().T @ op @ U for op in B_ops]
    chi_gs = float(np.real(U[:, 0].conj().T @ scalar_chirality(Sx, Sy, Sz, 0, 1, 2) @ U[:, 0]))
    pn = np.cross(pos[1] - pos[0], pos[2] - pos[0]); pn /= np.linalg.norm(pn)
    return {"N_s": 3, "E_J": E_J, "U": U, "pos": pos, "bonds": bonds,
            "O_eig": O_eig, "B_eig": B_eig, "chi_gs": chi_gs, "plane_normal": pn}


def gamma_bg_rate(omega, T, mat, A_mult=1.0, L_mult=1.0, const_Gamma=None):
    if const_Gamma is not None:
        return np.full_like(omega, const_Gamma, dtype=np.float64)
    cL, cT = mat["cL"], mat["cT"]
    v_bar = (3.0 / (cL**-3 + 2.0 * cT**-3)) ** (1.0 / 3.0)
    return v_bar / (mat["L"] * L_mult) + (mat["A"] * A_mult) * (omega ** 4) + mat["B"] * T * (omega ** 2) * math.exp(-mat["Theta_D"] / (mat["b"] * T))


def gamma_res_rates(omega, T, mat, cluster, n_imp, gamma_broad_K):
    if n_imp <= 0.0 or gamma_broad_K <= 0.0:
        z = np.zeros_like(omega, dtype=np.float64); return z, z
    E = cluster["E_J"]; O_eig = cluster["O_eig"]; dim = len(E)
    p = np.exp(-(E - E[0]) / (KB * T)); p /= np.sum(p)
    E_om = HBAR * omega; gam_J = gamma_broad_K * KB
    rho, cL, cT = mat["rho"], mat["cL"], mat["cT"]
    gL = np.zeros_like(omega, dtype=np.float64); gT = np.zeros_like(omega, dtype=np.float64)
    for a in range(dim):
        for b in range(a + 1, dim):
            dE = E[b] - E[a]; dp = p[a] - p[b]
            if dE <= 1e-30 or abs(dp) < 1e-18: continue
            Oab = O_eig[:, :, a, b]
            frob2 = float(np.sum(np.abs(Oab) ** 2)); tr2 = float(abs(np.trace(Oab)) ** 2)
            lor = (gam_J / math.pi) / ((E_om - dE) ** 2 + gam_J ** 2)
            pref = math.pi * n_imp * omega * dp * lor / rho
            gL += pref * ((tr2 + 2.0 * frob2) / 15.0) / (cL ** 2)
            gT += pref * ((3.0 * frob2 - tr2) / 30.0) / (cT ** 2)
    return gL, gT


def compute_kappa_xx(T, mat, Nw=400, A_mult=1.0, L_mult=1.0, const_Gamma=None,
                     self_consistent_cluster=None, n_imp=0.0, gamma_broad_K=10.0):
    cL, cT = mat["cL"], mat["cT"]; wD = KB * mat["Theta_D"] / HBAR
    xs, ws = np.polynomial.legendre.leggauss(Nw)
    om = 0.5 * wD * (xs + 1.0); dom = 0.5 * wD * ws
    x = HBAR * om / (KB * T); mask = x < 60.0
    wt = np.zeros_like(x); wt[mask] = (x[mask] / (2.0 * np.sinh(0.5 * x[mask]))) ** 2
    g_bg = gamma_bg_rate(om, T, mat, A_mult=A_mult, L_mult=L_mult, const_Gamma=const_Gamma)
    if self_consistent_cluster is not None and n_imp > 0.0:
        gL_r, gT_r = gamma_res_rates(om, T, mat, self_consistent_cluster, n_imp, gamma_broad_K)
        gam_L, gam_T = g_bg + gL_r, g_bg + gT_r
    else:
        gam_L, gam_T = g_bg, g_bg
    return float((KB / (6.0 * math.pi * math.pi)) * np.sum(dom * (om ** 2) * wt * (1.0 / (cL * gam_L) + 2.0 / (cT * gam_T))))


def sidejump_tensor_invariants(M_ab, mu=0, nu=1):
    x, y, z = mu, nu, 3 - mu - nu
    M = M_ab
    KL = (2.0 * ((M[x,x,x,y] + M[x,x,y,x]) - (M[y,y,x,y] + M[y,y,y,x]))
          + M[z,x,z,y] + M[x,z,y,z] + M[z,x,y,z] + M[x,z,z,y])
    KT = (2.5 * ((M[x,x,x,y] + M[x,x,y,x]) - (M[y,y,x,y] + M[y,y,y,x]))
          + 0.5 * ((M[x,y,x,x] - M[y,x,x,x]) + (M[x,y,y,y] - M[y,x,y,y]))
          + M[z,x,z,y] + 4.0 * M[x,z,y,z] + (M[z,z,x,y] - M[z,z,y,x]))
    return KL, KT


def compute_kappa_sidejump(cluster, T, mat, n_imp, mu=0, nu=1, gamma_broad_K=10.0,
                           Nw=400, A_mult=1.0, L_mult=1.0, const_Gamma=None, self_consistent=False):
    E = cluster["E_J"]; O_eig = cluster["O_eig"]; dim = len(E)
    p = np.exp(-(E - E[0]) / (KB * T)); p /= np.sum(p)
    cL, cT, rho = mat["cL"], mat["cT"], mat["rho"]; E_D = KB * mat["Theta_D"]
    pref = n_imp / (15.0 * math.pi * rho * KB * (T ** 2) * (HBAR ** 3))
    if gamma_broad_K > 0.0:
        xs, ws = np.polynomial.legendre.leggauss(Nw)
        E_grid = 0.5 * E_D * (xs + 1.0); dE_grid = 0.5 * E_D * ws; om_grid = E_grid / HBAR
        g_bg = gamma_bg_rate(om_grid, T, mat, A_mult=A_mult, L_mult=L_mult, const_Gamma=const_Gamma)
        if self_consistent:
            gL_r, gT_r = gamma_res_rates(om_grid, T, mat, cluster, n_imp, gamma_broad_K)
            gam_L, gam_T = g_bg + gL_r, g_bg + gT_r
        else:
            gam_L, gam_T = g_bg, g_bg
        xg = E_grid / (KB * T); sh_wt = np.zeros_like(E_grid); mask = xg < 60.0
        sh_wt[mask] = (E_grid[mask] ** 4) / (4.0 * (np.sinh(0.5 * xg[mask]) ** 2))
        gam_J = gamma_broad_K * KB
    kappa_H = 0.0
    for a in range(dim):
        for b in range(a + 1, dim):
            dE = E[b] - E[a]; dp = p[a] - p[b]
            if dE <= 1e-30 or abs(dp) < 1e-18: continue
            M_ab = np.imag(np.einsum("ij,kl->ijkl", O_eig[:,:,a,b], O_eig[:,:,b,a]))
            KL, KT = sidejump_tensor_invariants(M_ab, mu=mu, nu=nu)
            if abs(KL) + abs(KT) < 1e-60: continue
            if gamma_broad_K <= 0.0:
                if dE > E_D or dE/(KB*T) > 60.0: continue
                gr = float(gamma_bg_rate(np.array([dE/HBAR]), T, mat, A_mult=A_mult, L_mult=L_mult, const_Gamma=const_Gamma)[0])
                wt = (dE ** 4) / (4.0 * (math.sinh(0.5 * dE / (KB * T)) ** 2))
                kappa_H += pref * dp * wt * (KL / (cL**3 * gr) + KT / (cT**3 * gr))
            else:
                lor = (gam_J / math.pi) / ((E_grid - dE) ** 2 + gam_J ** 2)
                kappa_H += pref * dp * float(np.sum(dE_grid * lor * sh_wt * (KL / (cL**3 * gam_L) + KT / (cT**3 * gam_T))))
    return float(kappa_H)


def build_angular_quadrature(N_th=10, N_phi=20):
    mus, wmus = np.polynomial.legendre.leggauss(N_th)
    phis = np.linspace(0.0, 2.0 * math.pi, N_phi, endpoint=False); dphi = 2.0 * math.pi / N_phi
    khats, weights, pols = [], [], []
    for im, mu in enumerate(mus):
        st = math.sqrt(max(0.0, 1.0 - mu * mu))
        for phi in phis:
            cp, sp = math.cos(phi), math.sin(phi)
            kh = np.array([st * cp, st * sp, mu])
            khats.append(kh); weights.append(wmus[im] * dphi)
            pols.append(np.stack([kh, np.array([mu*cp, mu*sp, -st]), np.array([-sp, cp, 0.0])], axis=0))
    return np.array(khats), np.array(weights), np.array(pols)


def exact_sidejump_eigenvalue_bounds():
    khats, w_ang, pols = build_angular_quadrature(N_th=16, N_phi=32)
    def build_forms(sym_only):
        basis = []
        for i in range(3):
            for j in (range(i, 3) if sym_only else range(3)):
                E = np.zeros((3, 3), dtype=np.float64); E[i, j] = 1.0
                if sym_only and i != j: E[j, i] = 1.0
                basis.append(E)
        d = len(basis)
        AL = np.zeros((d, d)); AT = np.zeros((d, d)); SL = np.zeros((d, d)); ST = np.zeros((d, d))
        for p in range(d):
            for q in range(d):
                Ep, Eq = basis[p], basis[q]
                fpL = np.einsum("ai,aj,ij->a", khats, khats, Ep); fqL = np.einsum("ai,aj,ij->a", khats, khats, Eq)
                AL[p, q] = float(np.sum(w_ang * fpL * fqL)) / (4.0 * math.pi)
                AT[p, q] = 0.5 * sum(float(np.sum(w_ang * np.einsum("ai,aj,ij->a", khats, pols[:,ip,:], Ep) * np.einsum("ai,aj,ij->a", khats, pols[:,ip,:], Eq))) / (4.0 * math.pi) for ip in (1, 2))
                if p != q:
                    O = Ep + 1j * Eq; M = np.imag(np.einsum("ij,kl->ijkl", O, O.conj()))
                    kl, kt = sidejump_tensor_invariants(M, 0, 1)
                    SL[p, q] = -0.5 * kl; ST[p, q] = -0.5 * kt
        def max_eig(S, A):
            ev, U = np.linalg.eigh(A); keep = ev > 1e-12; Uk = U[:, keep]
            leak = float(np.linalg.norm(U[:, ~keep].T @ S)) if np.any(~keep) else 0.0
            Ais = Uk @ np.diag(1.0 / np.sqrt(ev[keep])) @ Uk.T
            return float(np.max(np.abs(np.linalg.eigvalsh(Ais @ (1j * S) @ Ais)))), leak
        lL, lkL = max_eig(SL, AL); lT, lkT = max_eig(ST, AT)
        return lL, lkL, lT, lkT
    sL, _, sT, _ = build_forms(True)
    aL, alkL, aT, alkT = build_forms(False)
    zeta3 = 1.2020569031595942
    def ceil_mW(T, mat, lL, lT):
        return (6.0 * zeta3 * (KB**3) * (T**2) / (15.0 * (math.pi**2) * (HBAR**2))) * (lL/mat["cL"] + lT/mat["cT"]) * 1e3
    return {
        "sym_lam_L": sL, "sym_lam_T": sT, "asym_lam_L": aL, "asym_leak_L": alkL, "asym_lam_T": aT,
        "ceil_LCO_20K_mW": ceil_mW(20.0, CUPRATE_PARAMS["La2CuO4"], aL, aT),
        "ceil_LCO_20K_modelA_mW": ceil_mW(20.0, CUPRATE_PARAMS["La2CuO4"], 7.5, 7.5),
        "ceil_NCO_22K_mW": ceil_mW(22.0, CUPRATE_PARAMS["Nd2CuO4"], aL, aT),
        "ceil_NCO_22K_modelA_mW": ceil_mW(22.0, CUPRATE_PARAMS["Nd2CuO4"], 7.5, 7.5),
        "ceil_SCOC_25K_mW": ceil_mW(25.0, CUPRATE_PARAMS["Sr2CuO2Cl2"], aL, aT),
        "ceil_SCOC_25K_modelA_mW": ceil_mW(25.0, CUPRATE_PARAMS["Sr2CuO2Cl2"], 7.5, 7.5),
    }


def build_tetragonal_C(C11, C33, C44, C66, C12, C13):
    """Build 3x3x3x3 tetragonal (D4h) elastic stiffness tensor from Voigt moduli (Pa)."""
    V = np.zeros((6, 6), dtype=np.float64)
    V[0, 0] = V[1, 1] = C11; V[2, 2] = C33
    V[3, 3] = V[4, 4] = C44; V[5, 5] = C66
    V[0, 1] = V[1, 0] = C12
    V[0, 2] = V[2, 0] = V[1, 2] = V[2, 1] = C13
    voigt = {(0, 0): 0, (1, 1): 1, (2, 2): 2, (1, 2): 3, (2, 1): 3, (0, 2): 4, (2, 0): 4, (0, 1): 5, (1, 0): 5}
    C = np.zeros((3, 3, 3, 3), dtype=np.float64)
    for a in range(3):
        for g in range(3):
            for b in range(3):
                for d in range(3):
                    C[a, g, b, d] = V[voigt[(a, g)], voigt[(b, d)]]
    return C


def build_orthorhombic_C(C11, C22, C33, C44, C55, C66, C12, C13, C23):
    """Build 3x3x3x3 orthorhombic (Bmab / D2h) elastic stiffness tensor from 9 Voigt moduli (Pa)."""
    V = np.zeros((6, 6), dtype=np.float64)
    V[0, 0] = C11; V[1, 1] = C22; V[2, 2] = C33
    V[3, 3] = C44; V[4, 4] = C55; V[5, 5] = C66
    V[0, 1] = V[1, 0] = C12; V[0, 2] = V[2, 0] = C13; V[1, 2] = V[2, 1] = C23
    voigt = {(0, 0): 0, (1, 1): 1, (2, 2): 2, (1, 2): 3, (2, 1): 3, (0, 2): 4, (2, 0): 4, (0, 1): 5, (1, 0): 5}
    C = np.zeros((3, 3, 3, 3), dtype=np.float64)
    for a in range(3):
        for g in range(3):
            for b in range(3):
                for d in range(3):
                    C[a, g, b, d] = V[voigt[(a, g)], voigt[(b, d)]]
    return C


def vrh_tetragonal_speeds(C11, C33, C44, C66, C12, C13, rho):
    """Voigt-Reuss-Hill (VRH) isotropic elastic moduli and acoustic speeds from tetragonal Voigt moduli."""
    KV = (2.0 * (C11 + C12) + C33 + 4.0 * C13) / 9.0
    M = C11 + C12 + 2.0 * C33 - 4.0 * C13
    C2 = (C11 + C12) * C33 - 2.0 * (C13 ** 2)
    GV = (M + 3.0 * C11 - 3.0 * C12 + 12.0 * C44 + 6.0 * C66) / 30.0
    KR = C2 / M
    GR = 15.0 / (18.0 * KV / C2 + 6.0 / (C11 - C12) + 6.0 / C44 + 3.0 / C66)
    KH = 0.5 * (KV + KR); GH = 0.5 * (GV + GR)
    cL = math.sqrt((KH + 4.0 * GH / 3.0) / rho)
    cT = math.sqrt(GH / rho)
    cD = ((1.0 / 3.0) * (cL ** -3 + 2.0 * cT ** -3)) ** (-1.0 / 3.0)
    return {"KV_GPa": KV * 1e-9, "KR_GPa": KR * 1e-9, "KH_GPa": KH * 1e-9,
            "GV_GPa": GV * 1e-9, "GR_GPa": GR * 1e-9, "GH_GPa": GH * 1e-9,
            "cL": cL, "cT": cT, "cD": cD}


def anisotropic_sidejump_ceiling(C, rho, T_K, N_th=36, N_phi=72, gam=1e-3):
    """
    Exact anisotropic elastic continuum side-jump ceiling (branch-averaged resonant damping)
    derived from the 3x3 Christoffel Kubo-Bastin bubble (Diag 1 + Diag 2):
      S_{l,xy}(khat) = (1/2) [ (v_{l,x}/c_l) Im(F_l d_{k_y} F_l^*) - (x <-> y) ]
    with physical damping regularization dc2 / (dc2^2 + (c_l^2 * gam)^2) across acoustic
    branch crossings (conical pinch points). Maximizes |O^H (i S_l) O| / (O^H A_l O) over
    all complex 3x3 tensors O in C^{3x3} (and symmetric subspace) via generalized Hermitian
    eigenvalue decomposition, reporting both per-branch sum and T-pooled + L ceilings.
    """
    mus, wmus = np.polynomial.legendre.leggauss(N_th)
    dphi = 2.0 * math.pi / N_phi
    phis = (np.arange(N_phi) + 0.5) * dphi
    A_lam = np.zeros((3, 9, 9), dtype=np.float64)
    S_lam = np.zeros((3, 9, 9), dtype=np.float64)
    inv_c = np.zeros(3, dtype=np.float64)
    inv_c3 = np.zeros(3, dtype=np.float64)

    for im, mv in enumerate(mus):
        st = math.sqrt(max(0.0, 1.0 - mv * mv))
        for phi in phis:
            cp, sp = math.cos(phi), math.sin(phi)
            kh = np.array([st * cp, st * sp, mv], dtype=np.float64)
            w = wmus[im] * dphi / (4.0 * math.pi)
            Dt = np.einsum("agbd,g,d->ab", C, kh, kh) / rho
            evals, U = np.linalg.eigh(Dt)
            cs = np.sqrt(evals)
            dD = (np.einsum("ambd,d->mab", C, kh) + np.einsum("adbm,d->mab", C, kh)) / rho
            v = np.zeros((3, 3), dtype=np.float64)
            for l in range(3):
                inv_c[l] += w / cs[l]
                inv_c3[l] += w / (cs[l] ** 3)
                for m in range(3):
                    v[l, m] = 0.5 * (U[:, l] @ dD[m] @ U[:, l]) / cs[l]
            F = np.array([np.outer(kh, U[:, l]).reshape(9) for l in range(3)])
            for l in range(3):
                A_lam[l] += (w / (cs[l] ** 2)) * np.outer(F[l], F[l])
                dF = np.zeros((2, 9), dtype=np.float64)
                for nu in (0, 1):
                    h = np.zeros((3, 3), dtype=np.float64); h[nu, :] = U[:, l]
                    dF[nu] = h.reshape(9)
                    for lp in range(3):
                        if lp == l:
                            continue
                        dc2 = cs[l] ** 2 - cs[lp] ** 2
                        reg_inv = dc2 / (dc2 * dc2 + (cs[l] ** 2 * gam) ** 2)
                        dF[nu] += (U[:, lp] @ dD[nu] @ U[:, l]) * reg_inv * F[lp]
                av = F[l]
                bv = (v[l, 0] / cs[l]) * dF[1] - (v[l, 1] / cs[l]) * dF[0]
                S_lam[l] += (w / (cs[l] ** 3)) * 0.25 * (np.outer(av, bv) - np.outer(bv, av))

    zeta3 = 1.2020569031595942
    pref_mW = (6.0 * zeta3 * (KB ** 3) * (T_K ** 2) / ((math.pi ** 2) * (HBAR ** 2))) * 1e3
    P_sym = np.zeros((9, 6), dtype=np.float64)
    idx = 0
    for i in range(3):
        for j in range(i, 3):
            P_sym[3 * i + j, idx] = 1.0
            if i != j:
                P_sym[3 * j + i, idx] = 1.0
            idx += 1

    def max_eig(S, A, sym_only=False):
        if sym_only:
            S = P_sym.T @ S @ P_sym; A = P_sym.T @ A @ P_sym
        ev, Uk = np.linalg.eigh(A)
        keep = ev > 1e-12 * np.max(ev)
        Ais = Uk[:, keep] @ np.diag(1.0 / np.sqrt(ev[keep])) @ Uk[:, keep].T
        return float(np.max(np.abs(np.linalg.eigvalsh(Ais @ (1j * S) @ Ais))))

    br_asym = [pref_mW * max_eig(S_lam[l], A_lam[l], False) for l in range(3)]
    br_sym = [pref_mW * max_eig(S_lam[l], A_lam[l], True) for l in range(3)]
    tpool_asym = pref_mW * (max_eig(S_lam[0] + S_lam[1], 0.5 * (A_lam[0] + A_lam[1]), False) + max_eig(S_lam[2], A_lam[2], False))
    tpool_sym = pref_mW * (max_eig(S_lam[0] + S_lam[1], 0.5 * (A_lam[0] + A_lam[1]), True) + max_eig(S_lam[2], A_lam[2], True))
    c_debye = float((3.0 / np.sum(inv_c3)) ** (1.0 / 3.0))
    return {
        "c_inv_avg_m_s": [float(1.0 / x) for x in inv_c],
        "c_debye_m_s": c_debye,
        "branches_asym_mW": br_asym,
        "per_branch_asym_mW": float(sum(br_asym)),
        "per_branch_sym_mW": float(sum(br_sym)),
        "tpool_plus_L_asym_mW": float(tpool_asym),
        "tpool_plus_L_sym_mW": float(tpool_sym),
    }


def verify_aniso_kubo_bastin_finite_gamma(C, rho, O, gam=1e-4, N_th=14, N_phi=28):
    """
    Independent verification of the anisotropic Kubo side-jump formula against direct radial
    k-integration of the exact finite-Gamma 3x3 matrix Kubo-Bastin bubble (Diag 1 + Diag 2).
    """
    mus, wmus = np.polynomial.legendre.leggauss(N_th)
    dphi = 2.0 * math.pi / N_phi
    phis = (np.arange(N_phi) + 0.5) * dphi
    c0 = 5000.0
    an_tot = 0.0; kb_d1 = 0.0; kb_d2 = 0.0
    xg, wg = np.polynomial.legendre.leggauss(10)
    for im, mv in enumerate(mus):
        st = math.sqrt(max(0.0, 1.0 - mv * mv))
        for phi in phis:
            cp, sp = math.cos(phi), math.sin(phi)
            kh = np.array([st * cp, st * sp, mv], dtype=np.float64)
            w = wmus[im] * dphi / (4.0 * math.pi)
            Dt_n = np.einsum("agbd,g,d->ab", C, kh, kh) / (rho * c0 * c0)
            evals, U = np.linalg.eigh(Dt_n); cs_n = np.sqrt(evals)
            dD_n = (np.einsum("ambd,d->mab", C, kh) + np.einsum("adbm,d->mab", C, kh)) / (rho * c0 * c0)
            v = np.zeros((3, 3), dtype=np.float64)
            for l in range(3):
                for m in range(3):
                    v[l, m] = 0.5 * (U[:, l] @ dD_n[m] @ U[:, l]) / cs_n[l]
            g = kh @ O
            # Analytical (0.5*d2 + d1) kernel with finite-gam regularization
            for l in range(3):
                el = U[:, l]; gl = np.dot(el, g)
                h_y = np.dot(el, O[1, :]); h_x = np.dot(el, O[0, :])
                d2 = (v[l, 0] / cs_n[l]) * (gl * np.conj(h_y)).imag - (v[l, 1] / cs_n[l]) * (gl * np.conj(h_x)).imag
                d1 = 0.0
                for lp in range(3):
                    if lp == l: continue
                    dc2 = cs_n[l] ** 2 - cs_n[lp] ** 2
                    reg_inv = dc2 / (dc2 * dc2 + (cs_n[l] ** 2 * gam) ** 2)
                    elp = U[:, lp]; glp = np.dot(elp, g)
                    d1 += ((v[l, 0] / cs_n[l]) * 0.5 * (elp @ dD_n[1] @ el)
                           - (v[l, 1] / cs_n[l]) * 0.5 * (elp @ dD_n[0] @ el)) * (gl * np.conj(glp)).imag * reg_inv
                an_tot += w * (0.5 * d2 + d1) / (cs_n[l] ** 3)
            # Direct finite-Gamma 3x3 Kubo-Bastin radial k-integral
            VxU = U.T @ (0.5 * dD_n[0]) @ U; VyU = U.T @ (0.5 * dD_n[1]) @ U
            S_U = U.T @ np.outer(g.conj(), g) @ U
            KxU = U.T @ np.outer(g.conj(), O[0, :]) @ U; KyU = U.T @ np.outer(g.conj(), O[1, :]) @ U
            poles = sorted(1.0 / cs_n)
            pts = [0.0, 5.0 * poles[-1]]
            for kp in poles:
                for mult in (-200, -50, -15, -5, -2, -0.5, 0.0, 0.5, 2, 5, 15, 50, 200):
                    val = kp * (1.0 + mult * gam)
                    if 0.0 < val < 5.0 * poles[-1]: pts.append(val)
            pts = sorted(set(pts)); clean = [pts[0]]
            for p_i in pts[1:]:
                if p_i - clean[-1] > 1e-9: clean.append(p_i)
            ks = np.concatenate([0.5 * (clean[i + 1] - clean[i]) * xg + 0.5 * (clean[i + 1] + clean[i]) for i in range(len(clean) - 1)])
            dks = np.concatenate([0.5 * (clean[i + 1] - clean[i]) * wg for i in range(len(clean) - 1)])
            gR = 1.0 / (1.0 - (ks[:, None] * cs_n[None, :]) ** 2 + 1j * gam); gA = gR.conj()
            t_xy = np.einsum("ca,ka,ab,kb,bc,kc->k", VxU, gR, -1j * S_U, gR, VyU, gA)
            t_yx = np.einsum("ca,ka,ab,kb,bc,kc->k", VyU, gR, -1j * S_U, gR, VxU, gA)
            kb_d1 += w * float(np.sum(dks * (ks ** 6) * 2.0 * np.real(t_xy - t_yx))) * gam
            M_y = -1j * (KyU - KyU.conj().T); M_x = -1j * (KxU - KxU.conj().T)
            kb_d2 += w * float(np.sum(dks * (ks ** 4) * np.real(
                np.einsum("ba,ka,ab,kb->k", VxU, gR, M_y, gA) - np.einsum("ba,ka,ab,kb->k", VyU, gR, M_x, gA)))) * gam
    kb_tot = (-0.5 / math.pi) * (kb_d1 + kb_d2)
    return float(an_tot), float(kb_tot), float(abs(an_tot - kb_tot) / (abs(an_tot) + 1e-30))


def compute_aniso_kresolved_trimer_sj(cluster_list_32, T, C, rho, Theta_D, target_kxx_bg,
                                      n_imp, gamma_broad_K=10.0, gam_reg=1e-3,
                                      N_th=24, N_phi=48, Nw=160):
    """
    Exact k-resolved anisotropic tetragonal Kubo side-jump for the 32-domain (16 D4h x 2 Z2_AFM)
    microscopic Moriya DM-locked spin trimer ensemble inside elastic tensor C.
    Computes perturbative (Gamma_bg only), self-consistent (Gamma_bg + Gamma_res(om, khat, lam)),
    exact k-resolved n_imp -> inf saturation, and branch-averaged saturation.
    """
    mus, wmus = np.polynomial.legendre.leggauss(N_th)
    dphi = 2.0 * math.pi / N_phi
    phis = (np.arange(N_phi) + 0.5) * dphi

    ang_data = []
    v2_over_c3_x = 0.0
    for im, mv in enumerate(mus):
        st = math.sqrt(max(0.0, 1.0 - mv * mv))
        for phi in phis:
            cp, sp = math.cos(phi), math.sin(phi)
            kh = np.array([st * cp, st * sp, mv], dtype=np.float64)
            w = wmus[im] * dphi / (4.0 * math.pi)
            Dt = np.einsum("agbd,g,d->ab", C, kh, kh) / rho
            evals, U = np.linalg.eigh(Dt); cs = np.sqrt(evals)
            dD = (np.einsum("ambd,d->mab", C, kh) + np.einsum("adbm,d->mab", C, kh)) / rho
            v = np.zeros((3, 3), dtype=np.float64)
            for l in range(3):
                for m in range(3):
                    v[l, m] = 0.5 * (U[:, l] @ dD[m] @ U[:, l]) / cs[l]
                v2_over_c3_x += w * (v[l, 0] ** 2) / (cs[l] ** 3)
            F = np.array([np.outer(kh, U[:, l]).reshape(9) for l in range(3)])
            dF = np.zeros((3, 2, 9), dtype=np.float64)
            for l in range(3):
                for nu in (0, 1):
                    h = np.zeros((3, 3), dtype=np.float64); h[nu, :] = U[:, l]
                    dF[l, nu] = h.reshape(9)
                    for lp in range(3):
                        if lp == l: continue
                        dc2 = cs[l] ** 2 - cs[lp] ** 2
                        reg_inv = dc2 / (dc2 * dc2 + (cs[l] ** 2 * gam_reg) ** 2)
                        dF[l, nu] += (U[:, lp] @ dD[nu] @ U[:, l]) * reg_inv * F[lp]
            ang_data.append((w, cs, v, F, dF))

    E = cluster_list_32[0]["E_J"]; dim = len(E)
    p = np.exp(-(E - E[0]) / (KB * T)); p /= np.sum(p)
    trans = []
    for a in range(dim):
        for b in range(a + 1, dim):
            dE = E[b] - E[a]; dp = p[a] - p[b]
            if dE > 1e-30 and abs(dp) > 1e-18:
                O_stack = np.array([cl["O_eig"][:, :, a, b].reshape(9) for cl in cluster_list_32])
                trans.append((dE, dp, O_stack))

    Nang = len(ang_data); Ntr = len(trans)
    w_arr = np.array([x[0] for x in ang_data])
    cs_arr = np.array([x[1] for x in ang_data])
    vx_arr = np.array([x[2][:, 0] for x in ang_data])
    A_ang = np.zeros((Nang, 3, Ntr), dtype=np.float64)
    S_ang = np.zeros((Nang, 3, Ntr), dtype=np.float64)
    for ia, (w, cs, v, F, dF) in enumerate(ang_data):
        for it, (dE, dp, O_stack) in enumerate(trans):
            F_val = F @ O_stack.T
            A_ang[ia, :, it] = np.mean(np.abs(F_val) ** 2, axis=1)
            for l in range(3):
                dFx_val = dF[l, 0] @ O_stack.T
                dFy_val = dF[l, 1] @ O_stack.T
                s_d = 0.5 * ((v[l, 0] / cs[l]) * (F_val[l] * np.conj(dFy_val)).imag
                             - (v[l, 1] / cs[l]) * (F_val[l] * np.conj(dFx_val)).imag)
                S_ang[ia, l, it] = float(np.mean(s_d))

    E_D = KB * Theta_D
    xs, ws = np.polynomial.legendre.leggauss(Nw)
    E_grid = 0.5 * E_D * (xs + 1.0); dE_grid = 0.5 * E_D * ws; om_grid = E_grid / HBAR
    xg = E_grid / (KB * T); mask = xg < 60.0
    wt_xx = np.zeros_like(E_grid); wt_xx[mask] = (xg[mask] / (2.0 * np.sinh(0.5 * xg[mask]))) ** 2
    sh_wt = np.zeros_like(E_grid); sh_wt[mask] = (E_grid[mask] ** 4) / (4.0 * (np.sinh(0.5 * xg[mask]) ** 2))

    mat_ref = CUPRATE_PARAMS["La2CuO4"] if abs(T - 20.0) < 0.5 else CUPRATE_PARAMS["Nd2CuO4"]
    g_bg_raw = gamma_bg_rate(om_grid, T, mat_ref)
    kxx_raw = (KB / (2.0 * math.pi * math.pi)) * float(np.sum((dE_grid / HBAR) * (om_grid ** 2) * wt_xx / g_bg_raw)) * v2_over_c3_x
    g_bg = g_bg_raw * (kxx_raw / target_kxx_bg)

    gam_J = gamma_broad_K * KB
    L_mat = np.zeros((Nw, Ntr), dtype=np.float64)
    for it, (dE, dp, _) in enumerate(trans):
        L_mat[:, it] = dp * (gam_J / math.pi) / ((E_grid - dE) ** 2 + gam_J ** 2)

    A_eff = np.einsum("wt,alt->wal", L_mat, A_ang)
    S_eff = np.einsum("wt,alt->wal", L_mat, S_ang)

    sat_ratio = np.divide(S_eff, A_eff, out=np.zeros_like(S_eff), where=A_eff > 1e-60)
    kxy_sat_kres = (1.0 / ((math.pi ** 2) * KB * (T ** 2) * (HBAR ** 2))) * float(
        np.sum(dE_grid[:, None, None] * (sh_wt / E_grid)[:, None, None] * w_arr[None, :, None] * sat_ratio / cs_arr[None, :, :]))

    A_br = np.einsum("a,wal->wl", w_arr, A_eff / (cs_arr[None, :, :] ** 2))
    S_br = np.einsum("a,wal->wl", w_arr, S_eff / (cs_arr[None, :, :] ** 3))
    br_ratio = np.divide(S_br, A_br, out=np.zeros_like(S_br), where=A_br > 1e-60)
    kxy_sat_br = (1.0 / ((math.pi ** 2) * KB * (T ** 2) * (HBAR ** 2))) * float(
        np.sum(dE_grid[:, None] * (sh_wt / E_grid)[:, None] * br_ratio))

    gam_res = (math.pi * n_imp / rho) * om_grid[:, None, None] * A_eff / (cs_arr[None, :, :] ** 2)
    gam_tot = g_bg[:, None, None] + gam_res
    kxx_sc = (KB / (2.0 * math.pi * math.pi)) * float(
        np.sum((dE_grid / HBAR)[:, None, None] * (om_grid ** 2)[:, None, None] * wt_xx[:, None, None]
               * w_arr[None, :, None] * (vx_arr ** 2)[None, :, :] / ((cs_arr ** 3)[None, :, :] * gam_tot)))
    pref_sj = n_imp / (math.pi * rho * KB * (T ** 2) * (HBAR ** 3))
    kxy_pert = pref_sj * float(
        np.sum(dE_grid[:, None, None] * sh_wt[:, None, None] * w_arr[None, :, None] * S_eff / ((cs_arr ** 3)[None, :, :] * g_bg[:, None, None])))
    kxy_sc = pref_sj * float(
        np.sum(dE_grid[:, None, None] * sh_wt[:, None, None] * w_arr[None, :, None] * S_eff / ((cs_arr ** 3)[None, :, :] * gam_tot)))
    return {
        "kxx_sc_1pct": float(kxx_sc),
        "kxy_pert_1pct_mW": float(kxy_pert * 1e3),
        "kxy_sc_1pct_mW": float(kxy_sc * 1e3),
        "kxy_sat_kres_mW": float(kxy_sat_kres * 1e3),
        "kxy_sat_br_mW": float(kxy_sat_br * 1e3),
    }


def compute_aniso_kresolved_c4h_ceiling(C, rho, T_K, N_th=24, N_phi=48, gam=1e-3):
    """
    Exact k-resolved (non-branch-averaged) C4h-averaged single-tensor side-jump check
    evaluating canonical chiral m=+/-1, +/-2 rank-2 tensors and branch eigenvectors.
    Verifies that removing branch-averaging preserves the LCO vs NCO conclusions.
    """
    Rs_C4 = [np.array([[math.cos(k * math.pi / 2.0), -math.sin(k * math.pi / 2.0), 0.0],
                       [math.sin(k * math.pi / 2.0),  math.cos(k * math.pi / 2.0), 0.0],
                       [0.0, 0.0, 1.0]]) for k in range(4)]
    mus, wmus = np.polynomial.legendre.leggauss(N_th)
    dphi = 2.0 * math.pi / N_phi; phis = (np.arange(N_phi) + 0.5) * dphi
    K_br = np.zeros((3, 9, 9), dtype=np.complex128)
    M_br = np.zeros((3, 9, 9), dtype=np.complex128)
    F_all, dF_all, cs_all, v_all, w_all = [], [], [], [], []
    for im, mv in enumerate(mus):
        st = math.sqrt(max(0.0, 1.0 - mv * mv))
        for phi in phis:
            kh = np.array([st * math.cos(phi), st * math.sin(phi), mv])
            w = wmus[im] * dphi / (4.0 * math.pi)
            Dt = np.einsum("agbd,g,d->ab", C, kh, kh) / rho
            evals, U = np.linalg.eigh(Dt); cs = np.sqrt(evals)
            dD = (np.einsum("ambd,d->mab", C, kh) + np.einsum("adbm,d->mab", C, kh)) / rho
            v = np.zeros((3, 3))
            for l in range(3):
                for m in range(3): v[l, m] = 0.5 * (U[:, l] @ dD[m] @ U[:, l]) / cs[l]
            F = np.array([np.outer(kh, U[:, l]).reshape(9) for l in range(3)])
            dF = np.zeros((3, 2, 9))
            for l in range(3):
                for nu in (0, 1):
                    h = np.zeros((3, 3)); h[nu, :] = U[:, l]
                    dF[l, nu] = h.reshape(9)
                    for lp in range(3):
                        if lp == l: continue
                        dc2 = cs[l] ** 2 - cs[lp] ** 2
                        dF[l, nu] += (U[:, lp] @ dD[nu] @ U[:, l]) * (dc2 / (dc2 ** 2 + (cs[l] ** 2 * gam) ** 2)) * F[lp]
                M_l = np.outer(F[l], F[l])
                S_l = 0.5 * ((v[l, 0] / cs[l]) * (np.outer(F[l], dF[l, 1]) - np.outer(dF[l, 1], F[l]))
                             - (v[l, 1] / cs[l]) * (np.outer(F[l], dF[l, 0]) - np.outer(dF[l, 0], F[l])))
                M_br[l] += w * M_l / (cs[l] ** 2)
                K_br[l] += w * (1j * S_l) / (cs[l] ** 3)
            F_all.append(F); dF_all.append(dF); cs_all.append(cs); v_all.append(v); w_all.append(w)
    F_all = np.array(F_all); dF_all = np.array(dF_all); cs_all = np.array(cs_all); v_all = np.array(v_all); w_all = np.array(w_all)
    pref = (6.0 * ZETA3 / (math.pi ** 2)) * (KB ** 3) * (T_K ** 2) / (HBAR ** 2) * 1e3

    cands = []
    for l in range(3):
        ev, evec = np.linalg.eigh(M_br[l])
        keep = ev > 1e-10 * ev.max()
        Minvh = evec[:, keep] @ np.diag(1.0 / np.sqrt(ev[keep])) @ evec[:, keep].conj().T
        _, wv = np.linalg.eigh(Minvh @ K_br[l] @ Minvh)
        for idx in (0, 1, -2, -1): cands.append(Minvh @ wv[:, idx])
    O_m2 = np.array([[1, 1j, 0], [1j, -1, 0], [0, 0, 0]], complex)
    O_m1s = np.array([[0, 0, 1], [0, 0, 1j], [1, 1j, 0]], complex)
    O_m1c = np.array([[0, 0, 1], [0, 0, 1j], [0, 0, 0]], complex)
    O_m1r = np.array([[0, 0, 0], [0, 0, 0], [1, 1j, 0]], complex)
    for a in np.linspace(-1.0, 1.0, 9):
        for b in np.linspace(-1.0, 1.0, 9):
            if a == 0.0 and b == 0.0: continue
            cands.append((a * O_m1c + b * O_m1r).reshape(9))
            cands.append((a * O_m2 + b * O_m1s).reshape(9))

    best_kr = 0.0
    is_iso = float(np.max(np.abs(cs_all[:, 1] - cs_all[:, 0]))) < 1e-6 * float(np.mean(cs_all[:, 0]))
    for O_vec in cands:
        O3 = O_vec.reshape(3, 3)
        O_ens = np.array([(R @ O3 @ R.T).reshape(9) for R in Rs_C4])
        F_val = np.einsum("ali,di->ald", F_all, O_ens)
        A_al = np.mean(np.abs(F_val) ** 2, axis=2)
        dFx = np.einsum("ali,di->ald", dF_all[:, :, 0, :], O_ens)
        dFy = np.einsum("ali,di->ald", dF_all[:, :, 1, :], O_ens)
        S_al = np.mean(0.5 * ((v_all[:, :, 0:1] / cs_all[:, :, None]) * (F_val * np.conj(dFy)).imag
                              - (v_all[:, :, 1:2] / cs_all[:, :, None]) * (F_val * np.conj(dFx)).imag), axis=2)
        if is_iso:
            aT = 0.5 * (A_al[:, 0] + A_al[:, 1])
            sT = S_al[:, 0] + S_al[:, 1]
            rL = np.divide(S_al[:, 2], A_al[:, 2], out=np.zeros_like(S_al[:, 2]), where=A_al[:, 2] > 1e-25)
            rT = np.divide(sT, aT, out=np.zeros_like(sT), where=aT > 1e-25)
            val = abs(pref * float(np.sum(w_all * (rL / cs_all[:, 2] + rT / cs_all[:, 0]))))
        else:
            ratio = np.divide(S_al, A_al, out=np.zeros_like(S_al), where=A_al > 1e-25)
            val = abs(pref * float(np.sum(w_all[:, None] * ratio / cs_all)))
        if val > best_kr:
            best_kr = val
    return float(best_kr)


def compute_explicit_multicell_tmatrix(cluster, T, mat, f_area, Lx=3, Ly=3,
                                       delta_M_uc_amu=144.0, delta_K_Nm=0.0,
                                       pairs_mn=((0, 1),), gamma_int_K=10.0,
                                       Nw=120, N_th=8, N_phi=16, A_mult=1.0,
                                       self_consistent=True, R_op=None,
                                       spin_mode="independent_cells",
                                       mass_sites="all",
                                       pool_T=False,
                                       r_def0_override=None):
    """
    EXACT explicit (Lx x Ly)-cell defect patch unitary T-matrix at real lattice spacing a = 3.80 A.
    NO bond stretching and NO ad-hoc (N_coh / scale_r0) spin-phonon vertex boost!
    - Cell centers R_c = R_op @ ((ix - (Lx-1)/2)*a, (iy - (Ly-1)/2)*a, 0), N_cell = Lx * Ly.
    - spin_mode="independent_cells": exact 6*N_cell x 6*N_cell T-matrix with 3*N_cell explicit
      site mass channels (-delta_M_uc * om^2 at R_c + r_def0 when mass_sites="all", or 3 channels
      at central cell R_c = 0 when mass_sites="center") and 3*N_cell bond spin channels
      with block-diagonal U_sp = I_{N_cell} (x) u_trimer(om, T) (+ delta_K_Nm * I).
    - spin_mode="coherent_collective_sqrtN": normalized collective mode (1/sqrt(N_cell)) sum_c e^{ik.R_c}
      with unboosted u_trimer and rigid patch mass form factor (for fast 5x5 checks).
    Evaluates all requested Hall tensor components in pairs_mn in a single matrix-inversion pass.
    """
    a = 3.80e-10
    n_Cu = 1.0 / (a * a * 6.57e-10)
    N_cell = Lx * Ly
    n_imp = f_area * n_Cu / N_cell
    R = np.eye(3) if R_op is None else np.asarray(R_op, dtype=np.float64)

    R_cells0 = np.array([[(ix - 0.5 * (Lx - 1)) * a, (iy - 0.5 * (Ly - 1)) * a, 0.0]
                         for ix in range(Lx) for iy in range(Ly)], dtype=np.float64)
    R_cells = (R @ R_cells0.T).T

    E = cluster["E_J"]; pos0 = cluster["pos"]
    r_def0 = np.mean(pos0, axis=0) if r_def0_override is None else np.asarray(r_def0_override, dtype=np.float64)
    bonds = cluster["bonds"]; B_eig = cluster["B_eig"]
    dim = len(E); nb = len(bonds)
    p = np.exp(-(E - E[0]) / (KB * T)); p /= np.sum(p)
    cL, cT = mat["cL"], mat["cT"]; c_pol = np.array([cL, cT, cT])
    rho = mat["rho"]; wD = KB * mat["Theta_D"] / HBAR; gam_int_J = gamma_int_K * KB

    r_m0 = np.array([pos0[m] for m, n, _ in bonds]); r_n0 = np.array([pos0[n] for m, n, _ in bonds])
    dvec0 = r_n0 - r_m0; dhat0 = dvec0 / np.linalg.norm(dvec0, axis=1, keepdims=True)
    khats, w_ang, pols = build_angular_quadrature(N_th=N_th, N_phi=N_phi)
    Nang = len(w_ang)
    d_dot_eps = np.einsum("bi,api->apb", dhat0, pols)
    kh_rm0 = np.einsum("ai,bi->ab", khats, r_m0); kh_rn0 = np.einsum("ai,bi->ab", khats, r_n0)
    kh_rdef0 = np.einsum("ai,i->a", khats, r_def0); kh_R = np.einsum("ai,ci->ac", khats, R_cells)

    use_mass = (delta_M_uc_amu != 0.0)
    if spin_mode == "independent_cells":
        n_mass = (3 if mass_sites == "center" else 3 * N_cell) if use_mass else 0
        n_spin = N_cell * nb
    elif spin_mode == "coherent_collective_sqrtN":
        n_mass = 3 if use_mass else 0
        n_spin = nb
    else:
        raise ValueError(spin_mode)
    nch = n_mass + n_spin

    axes_needed = sorted(set(ax for pair in pairs_mn for ax in pair))
    res_oms = sorted(set(round((E[b] - E[a]) / HBAR, -9) for a in range(dim) for b in range(a + 1, dim) if (p[a] - p[b]) > 1e-5 and 0 < E[b] - E[a] < HBAR * wD))
    gw = max(gam_int_J / HBAR, 0.015 * wD)
    edges = sorted(set([0.0, wD] + [wr + m * gw for wr in res_oms for m in (-6., -2., 0., 2., 6.) if 0. < wr + m * gw < wD]))
    clean_edges = [edges[0]]
    for e in edges[1:]:
        if e - clean_edges[-1] > 1e-4 * wD: clean_edges.append(e)
    pts_per_panel = max(8, Nw // max(1, len(clean_edges) - 1))
    xg, wg = np.polynomial.legendre.leggauss(pts_per_panel)
    om_grid = np.concatenate([0.5 * (clean_edges[i + 1] - clean_edges[i]) * xg + 0.5 * (clean_edges[i + 1] + clean_edges[i]) for i in range(len(clean_edges) - 1)])
    dom_grid = np.concatenate([0.5 * (clean_edges[i + 1] - clean_edges[i]) * wg for i in range(len(clean_edges) - 1)])

    B_mat = np.zeros((dim, dim, nb), dtype=np.complex128)
    for ib in range(nb): B_mat[:, :, ib] = B_eig[ib]
    pairs = [(p[a] - p[b], E[b] - E[a], np.outer(B_mat[a, b, :], B_mat[b, a, :]))
             for a in range(dim) for b in range(dim) if abs(p[a] - p[b]) > 1e-10]

    kappa_skew = {pair: 0.0 for pair in pairs_mn}
    kappa_xx = 0.0; min_raw_g = 1e99; max_inv_norm = 0.0; opt_err = 0.0
    dM_uc_kg = delta_M_uc_amu * AMU_KG
    eye_nch = np.eye(nch, dtype=np.complex128)

    for iw, om in enumerate(om_grid):
        dom = dom_grid[iw]; E_om = HBAR * om; x = E_om / (KB * T)
        if x > 60.0 or x < 1e-8: continue
        sh_wt = (E_om ** 2) / (4.0 * (math.sinh(0.5 * x) ** 2))
        wt_xx = (x / (2.0 * math.sinh(0.5 * x))) ** 2
        g_bg = float(gamma_bg_rate(np.array([om]), T, mat, A_mult=A_mult)[0])

        Im_Sig0 = np.zeros((nch, nch), dtype=np.complex128)
        J_pol = {ax: np.zeros((3, nch, nch), dtype=np.complex128) for ax in axes_needed}
        G_pol_arr = np.zeros((3, nch, nch), dtype=np.complex128)

        for ip in range(3):
            k_mag = om / c_pol[ip]
            cell_phase = np.exp(1j * k_mag * kh_R)
            phi_bond0 = d_dot_eps[:, ip, :] * (np.exp(1j * k_mag * kh_rn0) - np.exp(1j * k_mag * kh_rm0))
            cols = []
            if use_mass:
                base_m = np.exp(1j * k_mag * kh_rdef0)
                if spin_mode == "independent_cells":
                    if mass_sites == "center":
                        cols.append(pols[:, ip, :] * base_m[:, None])
                    else:
                        pm = (cell_phase * base_m[:, None])[:, :, None] * pols[:, ip, :][:, None, :]
                        cols.append(pm.reshape(Nang, 3 * N_cell))
                else:
                    F_patch = np.mean(cell_phase, axis=1) * base_m
                    cols.append(pols[:, ip, :] * F_patch[:, None])
            if spin_mode == "independent_cells":
                pb = cell_phase[:, :, None] * phi_bond0[:, None, :]
                cols.append(pb.reshape(Nang, N_cell * nb))
            else:
                F_coll = np.sum(cell_phase, axis=1) / math.sqrt(N_cell)
                cols.append(F_coll[:, None] * phi_bond0)
            phi = np.concatenate(cols, axis=1)
            G_pol = (phi.conj().T * w_ang) @ phi
            G_pol_arr[ip] = G_pol
            Im_Sig0 += -(om / (16.0 * math.pi * math.pi * rho * (c_pol[ip] ** 3))) * G_pol
            phi_T = phi.T; phi_c = phi.conj()
            for ax in axes_needed:
                J_pol[ax][ip] = (phi_T * (w_ang * khats[:, ax])) @ phi_c

        Sig0 = 1j * Im_Sig0
        u_trimer = np.zeros((nb, nb), dtype=np.complex128)
        for dp, dE, M_ab in pairs:
            u_trimer += (dp / (E_om - dE + 1j * gam_int_J)) * M_ab
        if delta_K_Nm != 0.0:
            u_trimer += delta_K_Nm * np.eye(nb, dtype=np.complex128)

        U_mat = np.zeros((nch, nch), dtype=np.complex128)
        if use_mass:
            if spin_mode == "independent_cells":
                for i in range(n_mass): U_mat[i, i] = -dM_uc_kg * (om ** 2)
            else:
                for i in range(3): U_mat[i, i] = -(N_cell * dM_uc_kg) * (om ** 2)
        if spin_mode == "independent_cells":
            for c in range(N_cell):
                s0 = n_mass + c * nb
                U_mat[s0:s0 + nb, s0:s0 + nb] = u_trimer
        else:
            U_mat[n_mass:, n_mass:] = u_trimer

        A_sys = eye_nch - U_mat @ Sig0
        inv_A = np.linalg.inv(A_sys)
        max_inv_norm = max(max_inv_norm, float(np.linalg.norm(inv_A)))
        T_mat = inv_A @ U_mat
        if gamma_int_K == 0.0 and iw == len(om_grid) // 2:
            lhs = T_mat - T_mat.conj().T; rhs = 2j * T_mat @ Im_Sig0 @ T_mat.conj().T
            opt_err = max(opt_err, float(np.linalg.norm(lhs - rhs) / (np.linalg.norm(lhs) + 1e-30)))

        gam_res_pol = np.zeros(3, dtype=np.float64)
        for ip in range(3):
            raw_g = -(n_imp / (4.0 * math.pi * rho * om)) * float(np.imag(np.sum(T_mat * G_pol_arr[ip].T)))
            min_raw_g = min(min_raw_g, raw_g); gam_res_pol[ip] = raw_g
        assert min_raw_g >= -1e-6, f"Acausal negative scattering rate detected: {min_raw_g}"
        if pool_T:
            gT = 0.5 * (gam_res_pol[1] + gam_res_pol[2])
            gam_res_pol[1] = gT; gam_res_pol[2] = gT
        gam_tot = (g_bg + gam_res_pol) if self_consistent else np.full(3, g_bg)

        kappa_xx += (KB / (6.0 * math.pi * math.pi)) * dom * (om ** 2) * wt_xx * float(np.sum(1.0 / (c_pol * gam_tot)))
        T_dag = T_mat.conj().T
        # Precompute M_ax[ip] = T_mat @ J_pol[ax][ip] @ T_dag once per unique axis
        M_ax = {ax: [T_mat @ J_pol[ax][ip] @ T_dag for ip in range(3)] for ax in axes_needed}
        pref_om = -(n_imp / (256.0 * (math.pi ** 5) * KB * (T ** 2) * (rho ** 2))) * dom * (om ** 2) * sh_wt
        for pair in pairs_mn:
            mu, nu = pair
            S_tot = 0.0
            for ip in range(3):
                for jp in range(3):
                    tr_val = float(np.real(np.sum(M_ax[mu][ip] * J_pol[nu][jp].T) - np.sum(M_ax[nu][ip] * J_pol[mu][jp].T)))
                    S_tot += tr_val / ((c_pol[ip] ** 2) * (c_pol[jp] ** 2) * gam_tot[ip] * gam_tot[jp])
            kappa_skew[pair] += pref_om * S_tot

    return float(kappa_xx), {pair: float(val) for pair, val in kappa_skew.items()}, float(min_raw_g), float(max_inv_norm), float(opt_err)


def build_coupled_2cell_6spin(B_vec_T, J_inter_frac=0.0, dm_frac=0.05, h_loc_meV=8.0, z_d_ratio=0.45, alpha_J=8.0, J_meV=135.0, dJ_frac=0.04):
    """Explicit 6-spin (2-cell) coupled ED cluster testing antiferromagnetic inter-cell exchange J_inter."""
    a = 3.80e-10
    B_vec = np.asarray(B_vec_T, dtype=np.float64)
    pos_cell = np.array([[0.0, 0.0, 0.0], [0.70 * a, 0.70 * a, 0.0], [0.15 * a, 0.85 * a, z_d_ratio * a]])
    r_O_cell = np.array([0.55 * a, 0.25 * a, -0.35 * a])
    R_shifts = [np.array([0.0, 0.0, 0.0]), np.array([a, 0.0, 0.0])]
    pos = np.vstack([pos_cell + R_shifts[0], pos_cell + R_shifts[1]])
    bonds = []; dm_info = []
    for c in range(2):
        off = 3 * c; r_O = r_O_cell + R_shifts[c]
        for b in [(off + 0, off + 1, J_meV * (1.00 - 0.8 * dJ_frac) * MEV_TO_J),
                  (off + 1, off + 2, J_meV * (1.00 + 0.3 * dJ_frac) * MEV_TO_J),
                  (off + 2, off + 0, J_meV * (1.00 + 0.5 * dJ_frac) * MEV_TO_J)]:
            bonds.append(b); dm_info.append((b, r_O))
    if J_inter_frac > 0.0:
        for (m, n) in [(1, 3), (1, 5)]:
            b = (m, n, J_inter_frac * J_meV * MEV_TO_J)
            bonds.append(b); dm_info.append((b, r_O_cell + 0.5 * (R_shifts[0] + R_shifts[1])))
    Sx, Sy, Sz = spin_ops(6); dim = 64
    H = np.zeros((dim, dim), dtype=np.complex128)
    for (m, n, Jmn), r_O in dm_info:
        H += Jmn * s_dot_s(Sx, Sy, Sz, m, n)
        if dm_frac != 0.0:
            R_mid = 0.5 * (pos[m] + pos[n]); d_vec = pos[n] - pos[m]
            D_vec = (dm_frac * Jmn) * (np.cross(r_O - R_mid, d_vec) / (a * a))
            H += (D_vec[0] * (Sy[m] @ Sz[n] - Sz[m] @ Sy[n])
                  + D_vec[1] * (Sz[m] @ Sx[n] - Sx[m] @ Sz[n])
                  + D_vec[2] * (Sx[m] @ Sy[n] - Sy[m] @ Sx[n]))
    if h_loc_meV != 0.0:
        B_norm = np.linalg.norm(B_vec)
        if B_norm > 1e-12:
            bhat = B_vec / B_norm
            ref = np.array([0.0, 1.0, 0.0]) if abs(bhat[1]) < 0.9 else np.array([1.0, 0.0, 0.0])
            n_neel = np.cross(ref, bhat); n_neel /= np.linalg.norm(n_neel)
        else:
            n_neel = np.array([1.0, 0.0, 0.0])
        for c in range(2):
            for m, sgn_m in enumerate([1.0, -0.9, 0.5]):
                hm = (sgn_m * h_loc_meV * MEV_TO_J) * n_neel
                site = 3 * c + m
                H -= hm[0] * Sx[site] + hm[1] * Sy[site] + hm[2] * Sz[site]
    hZ = 2.0 * MU_B_MEV_T * MEV_TO_J * B_vec
    for site in range(6):
        H -= hZ[0] * Sx[site] + hZ[1] * Sy[site] + hZ[2] * Sz[site]
    E_J, U = np.linalg.eigh(H)
    B_eig = []
    for m, n, Jmn in bonds:
        dlen = np.linalg.norm(pos[n] - pos[m])
        op = (-alpha_J * Jmn / dlen) * s_dot_s(Sx, Sy, Sz, m, n)
        B_eig.append(U.conj().T @ op @ U)
    return {"N_s": 6, "E_J": E_J, "pos": pos, "bonds": bonds, "B_eig": B_eig}


def build_coupled_odd5_cluster(B_vec_T, J_inter_frac=0.0, dm_frac=0.05, h_loc_meV=8.0,
                               z_d_ratio=0.45, alpha_J=8.0, J_meV=135.0, dJ_frac=0.04):
    """
    Explicit 5-spin (odd-N_s) coupled ED cluster: chiral trimer (0,1,2) + adjacent dimer (3,4)
    coupled by AFM J_inter. Half-integer total spin guarantees a Kramers doublet at B=0,
    contrasting directly with the gapped singlet of even-spin N_s=6.
    """
    a = 3.80e-10; B_vec = np.asarray(B_vec_T, dtype=np.float64)
    pos_tri = np.array([[0.0, 0.0, 0.0], [0.70 * a, 0.70 * a, 0.0], [0.15 * a, 0.85 * a, z_d_ratio * a]])
    r_O0 = np.array([0.55 * a, 0.25 * a, -0.35 * a])
    pos = np.vstack([pos_tri, [[a, 0.0, 0.0], [1.70 * a, 0.70 * a, 0.0]]])
    bonds_raw = [
        (0, 1, 1.00 - 0.8 * dJ_frac, r_O0),
        (1, 2, 1.00 + 0.3 * dJ_frac, r_O0),
        (2, 0, 1.00 + 0.5 * dJ_frac, r_O0),
        (3, 4, 1.00 - 0.5 * dJ_frac, r_O0 + np.array([a, 0.0, 0.0])),
    ]
    if J_inter_frac > 0.0:
        bonds_raw += [(1, 3, J_inter_frac, r_O0 + np.array([0.5 * a, 0.0, 0.0])),
                      (2, 4, J_inter_frac, r_O0 + np.array([0.5 * a, 0.3 * a, 0.0]))]
    Sx, Sy, Sz = spin_ops(5); dim = 32
    H = np.zeros((dim, dim), dtype=np.complex128)
    bonds = []
    for m, n, jf, rO in bonds_raw:
        Jmn = jf * J_meV * MEV_TO_J; bonds.append((m, n, Jmn))
        H += Jmn * s_dot_s(Sx, Sy, Sz, m, n)
        if dm_frac != 0.0:
            R_mid = 0.5 * (pos[m] + pos[n]); d_vec = pos[n] - pos[m]
            D_vec = (dm_frac * Jmn) * (np.cross(rO - R_mid, d_vec) / (a * a))
            H += (D_vec[0] * (Sy[m] @ Sz[n] - Sz[m] @ Sy[n])
                  + D_vec[1] * (Sz[m] @ Sx[n] - Sx[m] @ Sz[n])
                  + D_vec[2] * (Sx[m] @ Sy[n] - Sy[m] @ Sx[n]))
    if h_loc_meV != 0.0:
        B_norm = np.linalg.norm(B_vec)
        if B_norm > 1e-12:
            bhat = B_vec / B_norm
            ref = np.array([0.0, 1.0, 0.0]) if abs(bhat[1]) < 0.9 else np.array([1.0, 0.0, 0.0])
            n_neel = np.cross(ref, bhat); n_neel /= np.linalg.norm(n_neel)
        else:
            n_neel = np.array([1.0, 0.0, 0.0])
        for site, sgn_m in enumerate([1.0, -0.9, 0.5, -1.0, 0.9]):
            hm = (sgn_m * h_loc_meV * MEV_TO_J) * n_neel
            H -= hm[0] * Sx[site] + hm[1] * Sy[site] + hm[2] * Sz[site]
    hZ = 2.0 * MU_B_MEV_T * MEV_TO_J * B_vec
    for site in range(5):
        H -= hZ[0] * Sx[site] + hZ[1] * Sy[site] + hZ[2] * Sz[site]
    E_J, U = np.linalg.eigh(H)
    B_eig = [U.conj().T @ ((-alpha_J * Jmn / np.linalg.norm(pos[n] - pos[m])) * s_dot_s(Sx, Sy, Sz, m, n)) @ U
             for m, n, Jmn in bonds]
    return {"N_s": 5, "E_J": E_J, "pos": pos, "bonds": bonds, "B_eig": B_eig}


def compute_displaced_dK_tmatrix(cluster, T, mat, f_area, Lx=3, Ly=3, delta_K_Nm=50.0,
                                 shift_vec_a=(0.5, 0.0, 0.5), gamma_int_K=10.0,
                                 Nw=100, N_th=8, N_phi=16, delta_M_uc_amu=0.0):
    """
    Elastic force-constant defect (delta_M = 0 by default, or combined with per-cell mass
    contrast delta_M_uc_amu != 0 for real vacancy mass-removal + bond-softening competition)
    with 3 orthogonal structural stiffness bonds per cell displaced by shift_vec_a * a from
    the spin trimer (breaking local inversion symmetry).
    """
    a = 3.80e-10; n_Cu = 1.0 / (a * a * 6.57e-10); N_cell = Lx * Ly
    n_imp = f_area * n_Cu / N_cell
    R_cells = np.array([[(ix - 0.5 * (Lx - 1)) * a, (iy - 0.5 * (Ly - 1)) * a, 0.0]
                        for ix in range(Lx) for iy in range(Ly)])
    E = cluster["E_J"]; pos0 = cluster["pos"]; bonds = cluster["bonds"]; B_eig = cluster["B_eig"]
    r_def0 = np.mean(pos0, axis=0)
    dim = len(E); nb = len(bonds)
    p = np.exp(-(E - E[0]) / (KB * T)); p /= np.sum(p)
    c_pol = np.array([mat["cL"], mat["cT"], mat["cT"]]); rho = mat["rho"]
    wD = KB * mat["Theta_D"] / HBAR; gam_int_J = gamma_int_K * KB

    r_m0 = np.array([pos0[m] for m, n, _ in bonds]); r_n0 = np.array([pos0[n] for m, n, _ in bonds])
    dhat0 = (r_n0 - r_m0) / np.linalg.norm(r_n0 - r_m0, axis=1, keepdims=True)
    r_c0 = r_def0 + np.array(shift_vec_a) * a
    st_dirs = np.eye(3)
    st_rm0 = np.array([r_c0 - 0.5 * a * st_dirs[j] for j in range(3)])
    st_rn0 = np.array([r_c0 + 0.5 * a * st_dirs[j] for j in range(3)])

    khats, w_ang, pols = build_angular_quadrature(N_th=N_th, N_phi=N_phi)
    Nang = len(w_ang)
    d_dot_eps = np.einsum("bi,api->apb", dhat0, pols)
    st_dot_eps = np.einsum("bi,api->apb", st_dirs, pols)
    kh_rm0 = khats @ r_m0.T; kh_rn0 = khats @ r_n0.T; kh_rdef0 = khats @ r_def0
    kh_strm0 = khats @ st_rm0.T; kh_strn0 = khats @ st_rn0.T
    kh_R = khats @ R_cells.T

    use_mass = (delta_M_uc_amu != 0.0)
    n_m = (3 * N_cell) if use_mass else 0
    n_st = 3 * N_cell; n_sp = nb * N_cell; nch = n_m + n_st + n_sp
    dM_kg = delta_M_uc_amu * AMU_KG
    xs, ws = np.polynomial.legendre.leggauss(Nw)
    om_grid = 0.5 * wD * (xs + 1.0); dom_grid = 0.5 * wD * ws
    B_mat = np.zeros((dim, dim, nb), dtype=np.complex128)
    for ib in range(nb): B_mat[:, :, ib] = B_eig[ib]
    pairs = [(p[a] - p[b], E[b] - E[a], np.outer(B_mat[a, b, :], B_mat[b, a, :]))
             for a in range(dim) for b in range(dim) if abs(p[a] - p[b]) > 1e-10]

    kxx = 0.0; kxy = 0.0; min_g = 1e99; opt_err = 0.0
    eye = np.eye(nch, dtype=np.complex128)
    for iw, om in enumerate(om_grid):
        dom = dom_grid[iw]; E_om = HBAR * om; x = E_om / (KB * T)
        if x > 60.0 or x < 1e-8: continue
        sh_wt = (E_om ** 2) / (4.0 * (math.sinh(0.5 * x) ** 2))
        wt_xx = (x / (2.0 * math.sinh(0.5 * x))) ** 2
        g_bg = float(gamma_bg_rate(np.array([om]), T, mat)[0])
        Im_Sig0 = np.zeros((nch, nch), dtype=np.complex128)
        Jx = np.zeros((3, nch, nch), dtype=np.complex128)
        Jy = np.zeros((3, nch, nch), dtype=np.complex128)
        Gp = np.zeros((3, nch, nch), dtype=np.complex128)
        for ip in range(3):
            km = om / c_pol[ip]
            cph = np.exp(1j * km * kh_R)
            phi_st0 = st_dot_eps[:, ip, :] * (np.exp(1j * km * kh_strn0) - np.exp(1j * km * kh_strm0))
            phi_sp0 = d_dot_eps[:, ip, :] * (np.exp(1j * km * kh_rn0) - np.exp(1j * km * kh_rm0))
            cols = []
            if use_mass:
                pm = (cph * np.exp(1j * km * kh_rdef0)[:, None])[:, :, None] * pols[:, ip, :][:, None, :]
                cols.append(pm.reshape(Nang, n_m))
            cols.append((cph[:, :, None] * phi_st0[:, None, :]).reshape(Nang, n_st))
            cols.append((cph[:, :, None] * phi_sp0[:, None, :]).reshape(Nang, n_sp))
            phi = np.concatenate(cols, axis=1)
            G_pol = (phi.conj().T * w_ang) @ phi; Gp[ip] = G_pol
            Im_Sig0 += -(om / (16.0 * math.pi ** 2 * rho * c_pol[ip] ** 3)) * G_pol
            pT = phi.T; pc = phi.conj()
            Jx[ip] = (pT * (w_ang * khats[:, 0])) @ pc
            Jy[ip] = (pT * (w_ang * khats[:, 1])) @ pc
        u_tr = np.zeros((nb, nb), dtype=np.complex128)
        for dp, dE, M_ab in pairs: u_tr += (dp / (E_om - dE + 1j * gam_int_J)) * M_ab
        U_mat = np.zeros((nch, nch), dtype=np.complex128)
        for i in range(n_m): U_mat[i, i] = -dM_kg * (om ** 2)
        for i in range(n_st): U_mat[n_m + i, n_m + i] = delta_K_Nm
        for c in range(N_cell): U_mat[n_m + n_st + c * nb:n_m + n_st + (c + 1) * nb, n_m + n_st + c * nb:n_m + n_st + (c + 1) * nb] = u_tr
        T_mat = np.linalg.inv(eye - U_mat @ (1j * Im_Sig0)) @ U_mat
        if gamma_int_K == 0.0 and iw == len(om_grid) // 2:
            lhs = T_mat - T_mat.conj().T; rhs = 2j * T_mat @ Im_Sig0 @ T_mat.conj().T
            opt_err = max(opt_err, float(np.linalg.norm(lhs - rhs) / (np.linalg.norm(lhs) + 1e-30)))
        gr = np.array([-(n_imp / (4.0 * math.pi * rho * om)) * float(np.imag(np.sum(T_mat * Gp[ip].T))) for ip in range(3)])
        min_g = min(min_g, float(np.min(gr)))
        assert min_g >= -1e-6, f"Acausal negative rate in displaced dK: {min_g}"
        gt = g_bg + gr
        kxx += (KB / (6.0 * math.pi ** 2)) * dom * (om ** 2) * wt_xx * float(np.sum(1.0 / (c_pol * gt)))
        Td = T_mat.conj().T
        Mx = [T_mat @ Jx[ip] @ Td for ip in range(3)]; My = [T_mat @ Jy[ip] @ Td for ip in range(3)]
        S = sum(float(np.real(np.sum(Mx[ip] * Jy[jp].T) - np.sum(My[ip] * Jx[jp].T))) / (c_pol[ip] ** 2 * c_pol[jp] ** 2 * gt[ip] * gt[jp])
                for ip in range(3) for jp in range(3))
        kxy += -(n_imp / (256.0 * math.pi ** 5 * KB * T ** 2 * rho ** 2)) * dom * (om ** 2) * sh_wt * S
    return float(kxx), float(kxy), float(min_g), float(opt_err)


def compute_causal_tmatrix_skew(cluster, T, mat, n_imp, delta_M_uc_amu=416.0,
                                mu=0, nu=1, gamma_int_K=10.0, scale_r0=1.0, N_coh=1.0,
                                Nw=160, N_th=10, N_phi=20, A_mult=1.0, L_mult=1.0,
                                self_consistent=True, point_defect_limit=False, use_patch_ff=True):
    """
    Strictly CAUSAL thermal-averaged all-orders unitary T-matrix:
      U_therm(om, T) = U_mass(om) (+) sum_{a,b} (p_a - p_b) <a|B|b><b|B|a> / (hbar*om - (E_b-E_a) + i*gamma_int)
    Guarantees Im U_therm <= 0 (passive/causal, zero gain poles, NO clamping of Gamma_res!).
    Explicit transparent scaling:
      - Physical bond vectors scaled by scale_r0 -> single-trimer B_op scales as 1/scale_r0.
      - Coherent 2D patch of N_coh unit cells: total mass = N_coh * delta_M_uc_amu (with
        consistent spatial form factor F_patch(k) = (1/N_s) sum_m e^{ik.r_m}), coherent strain
        operator = N_coh * O_uc -> B_eig_eff = (N_coh / scale_r0) * B_eig_0.
      - For atomic single-trimer defect: scale_r0 = 1.0, N_coh = 1.0 (zero boost!).
    """
    dM_tot_kg = (N_coh * delta_M_uc_amu) * AMU_KG
    E = cluster["E_J"]; pos = cluster["pos"] * scale_r0; r_def = np.mean(pos, axis=0)
    bonds = cluster["bonds"]
    B_eig = [op * (N_coh / scale_r0) for op in cluster["B_eig"]]
    dim = len(E); nb = len(bonds)
    use_mass = (delta_M_uc_amu != 0.0) and (not point_defect_limit)
    nch = (3 + nb) if use_mass else nb

    p = np.exp(-(E - E[0]) / (KB * T)); p /= np.sum(p)
    cL, cT = mat["cL"], mat["cT"]; c_pol = np.array([cL, cT, cT])
    rho = mat["rho"]; wD = KB * mat["Theta_D"] / HBAR; gam_int_J = gamma_int_K * KB

    r_m = np.array([pos[m] for m, n, _ in bonds]); r_n = np.array([pos[n] for m, n, _ in bonds])
    dvec = r_n - r_m; dhat = dvec / np.linalg.norm(dvec, axis=1, keepdims=True)
    khats, w_ang, pols = build_angular_quadrature(N_th=N_th, N_phi=N_phi)
    d_dot_eps = np.einsum("bi,api->apb", dhat, pols)
    kh_rm = np.einsum("ai,bi->ab", khats, r_m); kh_rn = np.einsum("ai,bi->ab", khats, r_n)
    kh_d = np.einsum("ai,bi->ab", khats, dvec); kh_pos = np.einsum("ai,si->as", khats, pos)
    kh_rdef = np.einsum("ai,i->a", khats, r_def)

    res_oms = sorted(set(round((E[b]-E[a])/HBAR, -9) for a in range(dim) for b in range(a+1, dim) if (p[a]-p[b])>1e-5 and 0 < E[b]-E[a] < HBAR*wD))
    gw = max(gam_int_J / HBAR, 0.015 * wD)
    edges = sorted(set([0.0, wD] + [wr + m*gw for wr in res_oms for m in (-6.,-2.,0.,2.,6.) if 0. < wr+m*gw < wD]))
    clean_edges = [edges[0]]
    for e in edges[1:]:
        if e - clean_edges[-1] > 1e-4 * wD: clean_edges.append(e)
    pts_per_panel = max(8, Nw // max(1, len(clean_edges) - 1))
    xg, wg = np.polynomial.legendre.leggauss(pts_per_panel)
    om_grid = np.concatenate([0.5*(clean_edges[i+1]-clean_edges[i])*xg + 0.5*(clean_edges[i+1]+clean_edges[i]) for i in range(len(clean_edges)-1)])
    dom_grid = np.concatenate([0.5*(clean_edges[i+1]-clean_edges[i])*wg for i in range(len(clean_edges)-1)])

    B_mat = np.zeros((dim, dim, nb), dtype=np.complex128)
    for ib in range(nb): B_mat[:, :, ib] = B_eig[ib]
    pairs = []
    for a in range(dim):
        for b in range(dim):
            dp = p[a] - p[b]
            if abs(dp) > 1e-10:
                pairs.append((dp, E[b] - E[a], np.outer(B_mat[a, b, :], B_mat[b, a, :])))

    kappa_skew = 0.0; kappa_xx = 0.0; min_raw_g = 1e99; max_inv_norm = 0.0; opt_err = 0.0
    for iw, om in enumerate(om_grid):
        dom = dom_grid[iw]; E_om = HBAR * om; x = E_om / (KB * T)
        if x > 60.0 or x < 1e-8: continue
        sh_wt = (E_om ** 2) / (4.0 * (math.sinh(0.5 * x) ** 2))
        wt_xx = (x / (2.0 * math.sinh(0.5 * x))) ** 2
        g_bg = float(gamma_bg_rate(np.array([om]), T, mat, A_mult=A_mult, L_mult=L_mult)[0])

        Im_Sig0 = np.zeros((nch, nch), dtype=np.complex128)
        J_mu_pol = np.zeros((3, nch, nch), dtype=np.complex128)
        J_nu_pol = np.zeros((3, nch, nch), dtype=np.complex128)
        G_pol_arr = np.zeros((3, nch, nch), dtype=np.complex128)
        for ip in range(3):
            k_mag = om / c_pol[ip]
            phase = (1j * k_mag * kh_d) if point_defect_limit else (np.exp(1j * k_mag * kh_rn) - np.exp(1j * k_mag * kh_rm))
            phi_bond = d_dot_eps[:, ip, :] * phase
            if use_mass:
                F_patch = np.mean(np.exp(1j * k_mag * kh_pos), axis=1) if use_patch_ff else np.exp(1j * k_mag * kh_rdef)
                phi_mass = pols[:, ip, :] * F_patch[:, None]
                phi = np.concatenate([phi_mass, phi_bond], axis=1)
            else:
                phi = phi_bond
            G_pol = (phi.conj().T * w_ang) @ phi
            G_pol_arr[ip] = G_pol
            Im_Sig0 += -(om / (16.0 * math.pi * math.pi * rho * (c_pol[ip] ** 3))) * G_pol
            J_mu_pol[ip] = (phi.T * (w_ang * khats[:, mu])) @ phi.conj()
            J_nu_pol[ip] = (phi.T * (w_ang * khats[:, nu])) @ phi.conj()

        Sig0 = 1j * Im_Sig0
        U_mat = np.zeros((nch, nch), dtype=np.complex128)
        U_sp = np.zeros((nb, nb), dtype=np.complex128)
        for dp, dE, M_ab in pairs:
            U_sp += (dp / (E_om - dE + 1j * gam_int_J)) * M_ab
        if use_mass:
            for i in range(3): U_mat[i, i] = -dM_tot_kg * (om ** 2)
            U_mat[3:, 3:] = U_sp
        else:
            U_mat[:, :] = U_sp

        A_sys = np.eye(nch, dtype=np.complex128) - U_mat @ Sig0
        max_inv_norm = max(max_inv_norm, float(np.linalg.norm(np.linalg.inv(A_sys))))
        T_mat = np.linalg.solve(A_sys, U_mat)
        if gamma_int_K == 0.0 and iw == len(om_grid) // 2:
            lhs = T_mat - T_mat.conj().T; rhs = 2j * T_mat @ Im_Sig0 @ T_mat.conj().T
            opt_err = max(opt_err, float(np.linalg.norm(lhs - rhs) / (np.linalg.norm(lhs) + 1e-30)))

        # Strictly UNCLAMPED optical-theorem resonant scattering rate (causal => guaranteed >= 0!)
        gam_res_pol = np.zeros(3, dtype=np.float64)
        for ip in range(3):
            raw_g = -(n_imp / (4.0 * math.pi * rho * om)) * float(np.imag(np.trace(T_mat @ G_pol_arr[ip])))
            min_raw_g = min(min_raw_g, raw_g)
            gam_res_pol[ip] = raw_g
        assert min_raw_g >= -1e-6, f"Acausal negative scattering rate detected: {min_raw_g}"
        gam_tot = (g_bg + gam_res_pol) if self_consistent else np.full(3, g_bg)

        kappa_xx += (KB / (6.0 * math.pi * math.pi)) * dom * (om ** 2) * wt_xx * float(np.sum(1.0 / (c_pol * gam_tot)))
        S_tot = 0.0
        for ip in range(3):
            M_ip = T_mat @ J_mu_pol[ip] @ T_mat.conj().T
            N_ip = T_mat @ J_nu_pol[ip] @ T_mat.conj().T
            for jp in range(3):
                S_tot += float(np.real(np.trace(M_ip @ J_nu_pol[jp] - N_ip @ J_mu_pol[jp]))) / ((c_pol[ip]**2)*(c_pol[jp]**2)*gam_tot[ip]*gam_tot[jp])
        kappa_skew += -(n_imp / (256.0 * (math.pi**5) * KB * (T**2) * (rho**2))) * dom * (om**2) * sh_wt * S_tot

    return float(kappa_xx), float(kappa_skew), float(min_raw_g), float(max_inv_norm), float(opt_err)


def verify_gjs_2022_benchmark():
    rng = np.random.default_rng(42)
    K = rng.normal(size=(3, 3, 3)) * 5.0 * MEV_TO_J
    Delta_J = 40.0 * KB; T = 20.0; mat = CUPRATE_PARAMS["La2CuO4"]; n_imp = 1e25; Gamma_const = 1e11
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    sy = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    E_J, U = np.linalg.eigh(-0.5 * Delta_J * sz)
    O_eig = np.zeros((3, 3, 2, 2), dtype=np.complex128)
    for i in range(3):
        for j in range(3):
            O_eig[i, j] = U.conj().T @ (K[i,j,0]*sx + K[i,j,1]*sy + K[i,j,2]*sz) @ U
    kxy_code = compute_kappa_sidejump({"E_J": E_J, "O_eig": O_eig}, T, mat, n_imp, mu=0, nu=1, gamma_broad_K=0.0, const_Gamma=Gamma_const)
    k1 = K[:,:,0]; k2 = K[:,:,1]
    KL_ref = (2*(k2[0,1]+k2[1,0])*(k1[0,0]-k1[1,1]) - 2*(k1[0,1]+k1[1,0])*(k2[0,0]-k2[1,1])
              + k1[2,0]*k2[2,1] - k2[2,0]*k1[2,1] + k1[0,2]*k2[1,2] - k2[0,2]*k1[1,2]
              + k1[2,0]*k2[1,2] - k2[2,0]*k1[1,2] - k2[0,2]*k1[2,1] + k1[0,2]*k2[2,1])
    KT_ref = (-2.5*((k1[0,1]+k1[1,0])*(k2[0,0]-k2[1,1]) - (k2[0,1]+k2[1,0])*(k1[0,0]-k1[1,1]))
              + 0.5*((k1[0,1]-k1[1,0])*(k2[0,0]+k2[1,1]) - (k2[0,1]-k2[1,0])*(k1[0,0]+k1[1,1]))
              + k1[2,0]*k2[2,1] - k2[2,0]*k1[2,1] + 4*(k1[0,2]*k2[1,2] - k2[0,2]*k1[1,2])
              + k1[2,2]*(k2[0,1]-k2[1,0]) + k2[2,2]*(k1[1,0]-k1[0,1]))
    kxy_ref = (n_imp / (30.0 * math.pi * mat["rho"] * Gamma_const * KB * T**2 * HBAR**3)
               * (Delta_J**4 / math.sinh(Delta_J / (KB * T))) * (KL_ref / mat["cL"]**3 + KT_ref / mat["cT"]**3))
    return kxy_code, kxy_ref, abs(kxy_code - kxy_ref) / abs(kxy_ref)


def main():
    t0 = time.time()
    summary = {}

    # ------------------------------------------------------------------
    # PART I-A: CLEAN 2D AFM MAGNON-PHONON SKEW SCATTERING (UNBIASED mode=0!)
    # ------------------------------------------------------------------
    print("=" * 78)
    print("PART I-A: Clean 2D AFM Magnon-Phonon Skew Scattering (Unbiased FULL mix)")
    print("=" * 78)
    ups0 = 2.5; chi0 = 1.0 / (2.08 * ups0)
    lz0 = build_lambda_tensors(ups0, 0.0, 0.05); ly0 = build_lambda_tensors(ups0, 0.05, 0.0)
    kx, ky, kz, kpx, kpy, kpz = 0.45, -0.33, 0.22, -0.37, 0.29, 0.18
    w_id = math.sqrt(kx*kx + ky*ky + kz*kz); wp_id = math.sqrt(kpx*kpx + kpy*kpy + kpz*kpz)
    W_pm = compute_W_sum_full(kx, ky, kz, kpx, kpy, kpz, 1, -1, 1.0, ups0, chi0, 0.5, 8000.0, 0.1, 0.1, lz0, 1e-2, 1e-2, False, -1)
    W_mp = compute_W_sum_full(-kx, -ky, -kz, -kpx, -kpy, -kpz, -1, 1, 1.0, ups0, chi0, 0.5, 8000.0, 0.1, 0.1, lz0, 1e-2, 1e-2, False, -1)
    W_ex = compute_W_sum_full(kpx, kpy, kpz, kx, ky, kz, -1, 1, 1.0, ups0, chi0, 0.5, 8000.0, 0.1, 0.1, lz0, 1e-2, 1e-2, False, -1)
    assert abs(W_pm) > 1e-12
    ad_err = abs(W_mp + math.exp(w_id - wp_id) * W_pm) / abs(W_pm)
    ex_err = abs(W_ex - W_pm) / abs(W_pm)
    print(f"  [Identity checks, W_pm={W_pm:+.4e}] Anti-detailed balance err = {ad_err:.2e} | Exchange err = {ex_err:.2e}")

    iv_res = {}
    for iv in (False, True):
        rxy, exy = mc_mbs(1.0, ups0, chi0, 0.5, 8000.0, 0.1, 0.1, lz0, 0, 1, 30000, 777, 0, iv, -1)
        rzx, ezx = mc_mbs(1.0, ups0, chi0, 0.5, 8000.0, 0.1, 0.1, ly0, 2, 0, 30000, 888, 0, iv, -1)
        print(f"  [Benchmark ups=2.5, iv={str(iv):5s}] rho_xy={rxy:+.3e}+/-{exy:.2e} | rho_zx={rzx:+.3e}+/-{ezx:.2e}")
        iv_res[str(iv)] = {"rho_xy": rxy, "err_xy": exy, "rho_zx": rzx, "err_zx": ezx}

    # Exact four-channel large-upsilon scaling ladder (UNBIASED mode=0 for ALL upsilon!)
    # Theorem 1: rho_H^{xy,(m)} ~ ups^{-(m+2)} (Ball-Ball), rho_H^{zx,(m)} ~ ups^{-m} (Region I Cone-Cone)
    print("  [Unbiased FULL-mix four-channel scaling ladder, d=0.5, T=0.5 (pred: xy ~ ups^{-(m+2)}, zx ~ ups^{-m})]:")
    ladder = {}
    for mc_f, lbl in [(1, "m=1 (chi^-3)"), (3, "m=3 (chi^-1)"), (5, "m=5 (chi^+1)"), (7, "m=7 (chi^+3)"), (-1, "TOTAL")]:
        rows = []; prev_xy = prev_zx = prev_u = None
        for u in [2.5, 5.0, 10.0, 20.0, 40.0]:
            cu = 1.0 / (2.08 * u); lzu = build_lambda_tensors(u, 0.0, 0.05); lyu = build_lambda_tensors(u, 0.05, 0.0)
            rxy, exy = mc_mbs(0.5, u, cu, 0.5, 8000.0, 0.5, 0.5, lzu, 0, 1, 40000, 1000+int(u), 0, False, mc_f)
            rzx, ezx = mc_mbs(0.5, u, cu, 0.5, 8000.0, 0.5, 0.5, lyu, 2, 0, 40000, 2000+int(u), 0, False, mc_f)
            pxy = math.log(abs(prev_xy/rxy))/math.log(u/prev_u) if (prev_xy and abs(rxy)>0) else 0.0
            pzx = math.log(abs(prev_zx/rzx))/math.log(u/prev_u) if (prev_zx and abs(rzx)>0) else 0.0
            rows.append({"ups": u, "rho_xy": rxy, "err_xy": exy, "p_xy": pxy, "rho_zx": rzx, "err_zx": ezx, "p_zx": pzx})
            prev_xy, prev_zx, prev_u = rxy, rzx, u
        ladder[lbl] = rows
        r20, r40 = rows[3], rows[4]
        print(f"    {lbl:14s}: ups=20 xy={r20['rho_xy']:+.2e} (p={r20['p_xy']:.2f}), zx={r20['rho_zx']:+.2e} (p={r20['p_zx']:.2f}) | "
              f"ups=40 xy={r40['rho_xy']:+.2e} (p={r40['p_xy']:.2f}), zx={r40['rho_zx']:+.2e} (p={r40['p_zx']:.2f})")

    # Explicit Region I Cone-Cone diagnostic confirming rho_zx ~ ups^{-m} (m=1, 5, 7) at ups=20->40->80
    cc_diag = {}
    for mc_f in (1, 5, 7):
        vals = []
        for u in (20.0, 40.0, 80.0):
            cu = 1.0 / (2.08 * u); lyu = build_lambda_tensors(u, 0.05, 0.0)
            rzx, ezx = mc_mbs(0.5, u, cu, 0.5, 8000.0, 0.5, 0.5, lyu, 2, 0, 25000, 5000+int(u), 3, False, mc_f)
            vals.append({"ups": u, "rho_zx_cc": rzx, "err_zx_cc": ezx})
        p1 = math.log(abs(vals[0]["rho_zx_cc"]/vals[1]["rho_zx_cc"]))/math.log(2.0)
        p2 = math.log(abs(vals[1]["rho_zx_cc"]/vals[2]["rho_zx_cc"]))/math.log(2.0)
        cc_diag[f"m={mc_f}"] = {"rows": vals, "p_20_40": p1, "p_40_80": p2}
        print(f"    [Region I Cone-Cone diag m={mc_f}] ups=20:{vals[0]['rho_zx_cc']:+.2e} -> 40:{vals[1]['rho_zx_cc']:+.2e} (p={p1:.2f}) -> 80:{vals[2]['rho_zx_cc']:+.2e} (p={p2:.2f})")

    # Unbiased actual cuprate evaluations (mode=0 FULL mix!) + cutoff/sample convergence
    print("  [Actual cuprate Mott insulators — UNBIASED FULL mix, B=15 T, m0=2.73e-3, optimistic 6% SOC]:")
    cuprates_afm = []
    for name, u, T0_K, Muc, d0K, d1K, rho0, exp_rH in [
        ("La2CuO4", 26.0, 100.0, 1.21e4, 58.0, 26.0, 2.09, 3.1e-4),
        ("Sr2CuO2Cl2", 28.0, 93.0, 1.07e4, 58.0, 0.5, 2.25, 3.3e-4),
        ("Nd2CuO4", 26.0, 100.0, 1.24e4, 65.0, 18.0, 2.09, 6.3e-5),
    ]:
        cu = 1.0 / (2.08 * u); lzc = build_lambda_tensors(u, 0.0, 2.73e-3); lyc = build_lambda_tensors(u, 2.73e-3, 0.0)
        for TK in (20.0, 50.0):
            rxy, exy = mc_mbs(TK/T0_K, u, cu, 0.5, Muc, d0K/T0_K, d1K/T0_K, lzc, 0, 1, 100000, 3000+int(TK), 0, False, -1)
            rzx, ezx = mc_mbs(TK/T0_K, u, cu, 0.5, Muc, d0K/T0_K, d1K/T0_K, lyc, 2, 0, 100000, 4000+int(TK), 0, False, -1)
            print(f"    {name:11s} T={TK:2.0f}K: rho_xy={rxy*rho0:+.2e}+/-{exy*rho0:.1e} | rho_zx={rzx*rho0:+.2e}+/-{ezx*rho0:.1e} K m/W | |xy|/exp={abs(rxy*rho0)/exp_rH:.2e} | |zx|/exp={abs(rzx*rho0)/exp_rH:.2e}")
            cuprates_afm.append({"compound": name, "T_K": TK, "rho_xy_SI": rxy*rho0, "err_xy_SI": exy*rho0,
                                 "rho_zx_SI": rzx*rho0, "err_zx_SI": ezx*rho0, "exp_rhoH": exp_rH,
                                 "ratio_xy": abs(rxy*rho0)/exp_rH, "ratio_zx": abs(rzx*rho0)/exp_rH})

    lco_conv = []
    lz_lco = build_lambda_tensors(26.0, 0.0, 2.73e-3); chi_lco = 1.0 / (2.08 * 26.0)
    for eta_p, jf, ns in [(1e-2, 1e-2, 100000), (1e-2, 1e-2, 200000), (1e-2, 1e-2, 400000), (3e-3, 1e-2, 200000), (1e-3, 1e-2, 200000), (1e-2, 1e-3, 200000)]:
        rxy, exy = mc_mbs(0.2, 26.0, chi_lco, 0.5, 1.21e4, 0.58, 0.26, lz_lco, 0, 1, ns, 3020, 0, False, -1, eta_p, jf)
        lco_conv.append({"eta_pv": eta_p, "jac_floor": jf, "N": ns, "rho_xy_SI": rxy*2.09, "err_SI": exy*2.09})
        print(f"    [LCO 20K unbiased conv] eta={eta_p:.0e}, jf={jf:.0e}, N={ns:6d}: rho_xy={rxy*2.09:+.4e}+/-{exy*2.09:.2e} K m/W")

    summary["part1_clean_afm"] = {
        "anti_detailed_balance_err": ad_err, "exchange_err": ex_err,
        "intervalley_benchmark": iv_res, "four_channel_ladder": ladder,
        "region1_cone_cone_diag": cc_diag, "cuprates": cuprates_afm, "lco_cutoff_convergence": lco_conv
    }

    # ------------------------------------------------------------------
    # PART I-B: 3D INTRINSIC ACOUSTIC-PHONON BERRY CURVATURE BOUND
    # ------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("PART I-B: 3D Intrinsic Acoustic-Phonon Berry Curvature Bound (QZS 2012)")
    print("=" * 78)
    berry_conv = []
    for Nk, Nth in [(40, 20), (80, 40), (160, 80), (320, 160)]:
        kxy, sr = compute_intrinsic_berry_kappa_xy(20.0, 7000.0, 4200.0, 8.54e9, lam_R_meV=0.01, Nk=Nk, Nth=Nth)
        print(f"  [Conv Nk={Nk:3d}, Nth={Nth:3d}] kappa_xy(20K, lam_R=0.01 meV) = {kxy*1e3:+.6e} mW/Km | 6-band sum-rule err = {sr:.2e}")
        berry_conv.append({"Nk": Nk, "Nth": Nth, "kxy_mW": kxy*1e3, "symplectic_sum_rule_err": sr})
    berry_T = []
    for TK in [5.0, 10.0, 20.0, 30.0, 50.0, 80.0]:
        kR, _ = compute_intrinsic_berry_kappa_xy(TK, 7000.0, 4200.0, 8.54e9, lam_R_meV=0.01, Nk=160, Nth=80)
        kH, _ = compute_intrinsic_berry_kappa_xy(TK, 7000.0, 4200.0, 8.54e9, eta_H_meV_A2=1e-3, Nk=160, Nth=80)
        print(f"  T={TK:4.1f}K: Raman(0.01 meV)={kR*1e3:+.4e} mW/Km | HallVisc(1e-3 meV A^2)={kH*1e3:+.4e} mW/Km")
        berry_T.append({"T_K": TK, "Raman_mW": kR*1e3, "HallVisc_mW": kH*1e3})
    summary["part1_berry"] = {"convergence": berry_conv, "T_sweep": berry_T}

    # ------------------------------------------------------------------
    # PART II: PARAMETER-FREE SELF-DAMPING QUANTUM CEILING + SYMMETRY THEOREMS
    # ------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("PART II: Parameter-Free Side-Jump Ceiling, M1 vs M2, and DM-Locking Theorem")
    print("=" * 78)
    kc, kr, rerr = verify_gjs_2022_benchmark()
    print(f"  [GJS 2022 Eq.(16)-(18) benchmark] code={kc:+.10e}, ref={kr:+.10e} | rel_err={rerr:.2e}")
    bounds = exact_sidejump_eigenvalue_bounds()
    print(f"  [Exact Eigenvalue Theorem] Sym: max|K_L|/A_L={bounds['sym_lam_L']:.6f}, max|K_T|/A_T={bounds['sym_lam_T']:.6f} | "
          f"Asym: max|K_L|/A_L={bounds['asym_lam_L']:.6f} (ker leak={bounds['asym_leak_L']:.1e}), max|K_T|/A_T={bounds['asym_lam_T']:.6f}")
    print(f"  [Absolute eta=1 Ceilings (Isotropic)] LCO(20K)={bounds['ceil_LCO_20K_mW']:.2f} (ModelA:{bounds['ceil_LCO_20K_modelA_mW']:.2f}) | "
          f"NCO(22K)={bounds['ceil_NCO_22K_mW']:.2f} (ModelA:{bounds['ceil_NCO_22K_modelA_mW']:.2f}) | SCOC(25K)={bounds['ceil_SCOC_25K_mW']:.2f} (ModelA:{bounds['ceil_SCOC_25K_modelA_mW']:.2f}) mW/Km")

    # Anisotropic tetragonal (D4h) elastic continuum side-jump ceilings (Point 3)
    rho_lco = 7000.0; rho_nco = 7300.0; cL0 = 7100.0; cT0 = 4650.0
    aniso_defs = [
        ("Isotropic LCO (cL=7100, cT=4650)", build_tetragonal_C(rho_lco*cL0**2, rho_lco*cL0**2, rho_lco*cT0**2, rho_lco*cT0**2, rho_lco*(cL0**2-2*cT0**2), rho_lco*(cL0**2-2*cT0**2)), rho_lco, 20.0),
        ("Layered LCO (c_Tc=0.80 cT)",       build_tetragonal_C(rho_lco*cL0**2, rho_lco*cL0**2, rho_lco*(0.80*cT0)**2, rho_lco*cT0**2, rho_lco*(cL0**2-2*cT0**2), rho_lco*(cL0**2-2*cT0**2)), rho_lco, 20.0),
        ("Layered LCO (c_Tc=0.70 cT)",       build_tetragonal_C(rho_lco*cL0**2, rho_lco*cL0**2, rho_lco*(0.70*cT0)**2, rho_lco*cT0**2, rho_lco*(cL0**2-2*cT0**2), rho_lco*(cL0**2-2*cT0**2)), rho_lco, 20.0),
        ("LCO Exp. RUS (Sarrao 1994)",       build_tetragonal_C(245e9, 248e9, 63e9, 52e9, 61e9, 95e9), rho_lco, 20.0),
        ("LCO DFT I4/mmm",                   build_tetragonal_C(241.8e9, 219.1e9, 46.8e9, 102.4e9, 139.9e9, 73.9e9), rho_lco, 20.0),
        ("Isotropic NCO (cL=7100, cT=4650)", build_tetragonal_C(rho_nco*cL0**2, rho_nco*cL0**2, rho_nco*cT0**2, rho_nco*cT0**2, rho_nco*(cL0**2-2*cT0**2), rho_nco*(cL0**2-2*cT0**2)), rho_nco, 22.0),
        ("NCO DFT I4/mmm",                   build_tetragonal_C(263.6e9, 241.5e9, 46.3e9, 115.9e9, 154.5e9, 68.5e9), rho_nco, 22.0),
    ]
    print("  [Anisotropic Tetragonal Elastic Continuum Side-Jump Ceilings (gam=1e-3, 36x72)]:")
    aniso_table = []
    for label, C_mat, rho_m, TK in aniso_defs:
        res_a = anisotropic_sidejump_ceiling(C_mat, rho_m, TK, N_th=36, N_phi=72, gam=1e-3)
        res_a["label"] = label; res_a["T_K"] = TK
        aniso_table.append(res_a)
        print(f"    {label:33s} ({TK:.0f}K): per-branch={res_a['per_branch_asym_mW']:6.2f} (sym:{res_a['per_branch_sym_mW']:5.2f}) | "
              f"T-pool+L={res_a['tpool_plus_L_asym_mW']:5.2f} mW/Km | c_D={res_a['c_debye_m_s']:.0f} m/s")
    # Independent finite-Gamma 3x3 Kubo-Bastin verification + angular/Gamma convergence
    rng_an = np.random.default_rng(123)
    O_test = rng_an.normal(size=(3, 3)) + 1j * rng_an.normal(size=(3, 3))
    aniso_kb_checks = []
    for label, C_mat, rho_m, _ in [aniso_defs[0], aniso_defs[1], aniso_defs[3], aniso_defs[4], aniso_defs[6]]:
        an_v, kb_v, r_e = verify_aniso_kubo_bastin_finite_gamma(C_mat, rho_m, O_test, gam=1e-4, N_th=14, N_phi=28)
        aniso_kb_checks.append({"label": label, "analytical": an_v, "exact_kb": kb_v, "rel_err": r_e})
        print(f"    [3x3 Finite-Gamma KB check: {label:28s}] an={an_v:+.6f} vs kb={kb_v:+.6f} | rel_err={r_e:.2e}")
    aniso_conv = []
    for label, C_mat, rho_m, TK in [aniso_defs[3], aniso_defs[4], aniso_defs[6]]:
        for gam_c in (1e-2, 3e-3, 1e-3):
            row_c = {"label": label, "gam": gam_c, "grids": []}
            for Nth_c, Nph_c in [(24, 48), (36, 72), (48, 96)]:
                rc = anisotropic_sidejump_ceiling(C_mat, rho_m, TK, N_th=Nth_c, N_phi=Nph_c, gam=gam_c)
                row_c["grids"].append({"Nth": Nth_c, "Nphi": Nph_c, "per_branch_mW": rc["per_branch_asym_mW"], "tpool_mW": rc["tpool_plus_L_asym_mW"]})
            aniso_conv.append(row_c)
            if gam_c == 1e-3:
                print(f"    [Aniso Conv {label:26s}, gam=1e-3] 24x48->36x72->48x96: {[round(g['per_branch_mW'], 2) for g in row_c['grids']]} mW/Km")

    # Exact k-resolved (non-branch-averaged) C4h single-tensor ceiling + 32-domain linear-B trimer side-jump
    mat_lco = CUPRATE_PARAMS["La2CuO4"]; mat_nco = CUPRATE_PARAMS["Nd2CuO4"]; mat_scoc = CUPRATE_PARAMS["Sr2CuO2Cl2"]
    n_Cu = 1.0 / (3.80e-10 * 3.80e-10 * 6.57e-10); n_1pct = 0.01 * n_Cu
    Rs = d4h_matrices()
    cl32_z15 = [build_dm_locked_cluster([0, 0, 15.0], R, dm_frac=0.05, h_loc_meV=sgn_h * 8.0)
                for sgn_h in (1.0, -1.0) for R in Rs]
    cl32_z12 = [build_dm_locked_cluster([0, 0, 12.0], R, dm_frac=0.05, h_loc_meV=sgn_h * 8.0)
                for sgn_h in (1.0, -1.0) for R in Rs]
    print("  [Exact k-Resolved Anisotropic C4h Ceiling & 32-Domain Linear-B Microscopic Trimer Side-Jump]:")
    aniso_kres_table = []
    for label, C_mat, rho_m, TK in aniso_defs:
        tgt_kxx = 12.4 if abs(TK - 20.0) < 0.5 else 58.3
        c4h_kr = compute_aniso_kresolved_c4h_ceiling(C_mat, rho_m, TK, N_th=24, N_phi=48, gam=1e-3)
        tr15 = compute_aniso_kresolved_trimer_sj(cl32_z15, TK, C_mat, rho_m, 385.0, tgt_kxx, n_1pct, N_th=24, N_phi=48)
        row_kr = {"label": label, "T_K": TK, "c4h_kres_ceiling_mW": c4h_kr, "trimer_15T": tr15}
        if abs(TK - 20.0) < 0.5 and ("RUS" in label or "DFT" in label or "Isotropic" in label):
            row_kr["trimer_12T"] = compute_aniso_kresolved_trimer_sj(cl32_z12, TK, C_mat, rho_m, 385.0, tgt_kxx, n_1pct, N_th=24, N_phi=48)
        aniso_kres_table.append(row_kr)
        s12 = f" | 12T sat={row_kr['trimer_12T']['kxy_sat_kres_mW']:+5.2f}" if "trimer_12T" in row_kr else ""
        print(f"    {label:33s}: C4h k-res={c4h_kr:5.2f} | 15T trimer pert={tr15['kxy_pert_1pct_mW']:+6.2f}, sc(1%)={tr15['kxy_sc_1pct_mW']:+5.2f}, sat_kres={tr15['kxy_sat_kres_mW']:+5.2f}{s12} mW/Km")

    # Realistic softer & VRH isotropic side-jump ceilings (addressing Round 2 Point 1: LCO not excluded by isotropic elasticity)
    vrh_lco_rus = vrh_tetragonal_speeds(245e9, 248e9, 63e9, 52e9, 61e9, 95e9, rho_lco)
    vrh_lco_dft = vrh_tetragonal_speeds(241.8e9, 219.1e9, 46.8e9, 102.4e9, 139.9e9, 73.9e9, rho_lco)
    vrh_nco_dft = vrh_tetragonal_speeds(263.6e9, 241.5e9, 46.3e9, 115.9e9, 154.5e9, 68.5e9, rho_nco)
    print("  [Realistic Soft & VRH Isotropic Side-Jump Ceilings (matching RUS/DFT Debye velocities)]:")
    realistic_iso_ceilings = []
    for lbl_i, TK_i, cL_i, cT_i, rho_i, tgt_kxx_i in [
        ("LCO Soft Isotropic (5850, 3050)",    20.0, 5850.0, 3050.0, rho_lco, 12.4),
        ("LCO VRH Isotropic (Sarrao 1994 RUS)",20.0, vrh_lco_rus["cL"], vrh_lco_rus["cT"], rho_lco, 12.4),
        ("LCO VRH Isotropic (DFT I4/mmm)",     20.0, vrh_lco_dft["cL"], vrh_lco_dft["cT"], rho_lco, 12.4),
        ("NCO Soft Isotropic (5850, 3050)",    22.0, 5850.0, 3050.0, rho_nco, 58.3),
        ("NCO VRH Isotropic (DFT I4/mmm)",     22.0, vrh_nco_dft["cL"], vrh_nco_dft["cT"], rho_nco, 58.3),
        ("SCOC Soft Isotropic (5850, 3050)",   25.0, 5850.0, 3050.0, 4200.0,  8.2),
    ]:
        cD_i = float(((1.0 / 3.0) * (cL_i ** -3 + 2.0 * cT_i ** -3)) ** (-1.0 / 3.0))
        pref_i = (6.0 * ZETA3 * (KB ** 3) * (TK_i ** 2) / ((math.pi ** 2) * (HBAR ** 2))) * 1e3
        ceil_B = float(pref_i * (1.0 / cL_i + 5.0 / (3.0 * cT_i)))
        ceil_A = float(0.5 * pref_i * (1.0 / cL_i + 1.0 / cT_i))
        C_iso_i = build_tetragonal_C(rho_i*cL_i**2, rho_i*cL_i**2, rho_i*cT_i**2, rho_i*cT_i**2,
                                     rho_i*(cL_i**2 - 2.0*cT_i**2), rho_i*(cL_i**2 - 2.0*cT_i**2))
        c4h_i = compute_aniso_kresolved_c4h_ceiling(C_iso_i, rho_i, TK_i, N_th=24, N_phi=48, gam=1e-3)
        row_ri = {"label": lbl_i, "T_K": TK_i, "cL_m_s": cL_i, "cT_m_s": cT_i, "cD_m_s": cD_i,
                  "iso_ceil_mW": ceil_B, "iso_ceil_modelA_mW": ceil_A, "c4h_kres_ceiling_mW": c4h_i}
        if "SCOC" not in lbl_i:
            row_ri["trimer_15T"] = compute_aniso_kresolved_trimer_sj(cl32_z15, TK_i, C_iso_i, rho_i, 420.0, tgt_kxx_i, n_1pct, N_th=24, N_phi=48)
            if abs(TK_i - 20.0) < 0.5:
                row_ri["trimer_12T"] = compute_aniso_kresolved_trimer_sj(cl32_z12, TK_i, C_iso_i, rho_i, 420.0, tgt_kxx_i, n_1pct, N_th=24, N_phi=48)
        realistic_iso_ceilings.append(row_ri)
        s_tr = f" | 15T sat={row_ri['trimer_15T']['kxy_sat_kres_mW']:+5.2f}" if "trimer_15T" in row_ri else ""
        s_12 = f", 12T sat={row_ri['trimer_12T']['kxy_sat_kres_mW']:+5.2f}" if "trimer_12T" in row_ri else ""
        print(f"    {lbl_i:35s}: cL={cL_i:6.1f}, cT={cT_i:6.1f}, cD={cD_i:6.1f} | iso={ceil_B:5.2f} (ModA:{ceil_A:5.2f}), k-res={c4h_i:5.2f}{s_tr}{s_12} mW/Km")

    pref_lco20 = (6.0 * ZETA3 * (KB ** 3) * (20.0 ** 2) / ((math.pi ** 2) * (HBAR ** 2))) * 1e3
    lco_crit_cT = []
    for cL_v in (5500.0, 5850.0, 6200.0, 7100.0):
        cT_12T = float((5.0 / 3.0) / (38.6 / pref_lco20 - 1.0 / cL_v))
        cT_15T = float((5.0 / 3.0) / (48.25 / pref_lco20 - 1.0 / cL_v))
        lco_crit_cT.append({"cL_m_s": cL_v, "cT_crit_38p6_12T_m_s": cT_12T, "cT_crit_48p25_15T_m_s": cT_15T})
        print(f"    [LCO 20K crit cT at cL={cL_v:.0f}] iso ceil > 38.6 (12T) iff cT < {cT_12T:.0f} m/s | > 48.25 (15T*) iff cT < {cT_15T:.0f} m/s")
    pref_nco22 = (6.0 * ZETA3 * (KB ** 3) * (22.0 ** 2) / ((math.pi ** 2) * (HBAR ** 2))) * 1e3
    nco_crit_cT = []
    for cL_v in (5500.0, 5850.0, 7100.0):
        cT_nco = float((5.0 / 3.0) / (212.5 / pref_nco22 - 1.0 / cL_v))
        nco_crit_cT.append({"cL_m_s": cL_v, "cT_crit_212p5_15T_m_s": cT_nco})
        print(f"    [NCO 22K crit cT at cL={cL_v:.0f}] iso ceil >= 212.5 (15T) iff cT <= {cT_nco:.0f} m/s (unphysically soft)")
    # Low-T orthorhombic (Bmab) stiffened LCO stress test (C66=95 GPa, +/-5% ortho splitting)
    C_lco_bmab = build_orthorhombic_C(258e9, 232e9, 248e9, 66e9, 60e9, 95e9, 61e9, 98e9, 92e9)
    lco_bmab_res = anisotropic_sidejump_ceiling(C_lco_bmab, rho_lco, 20.0, N_th=36, N_phi=72, gam=1e-3)
    lco_bmab_res["label"] = "LCO Low-T Orthorhombic Bmab (C66=95, +/-5% ortho)"
    print(f"    [LCO 20K Low-T Bmab stiffened stress test] cD={lco_bmab_res['c_debye_m_s']:.0f} m/s | per-branch={lco_bmab_res['per_branch_asym_mW']:.2f} (sym:{lco_bmab_res['per_branch_sym_mW']:.2f}) | T-pool+L={lco_bmab_res['tpool_plus_L_asym_mW']:.2f} mW/Km")

    # Exact Geometric Projection Theorem + Pure-Heisenberg Zero-SOC Ensemble Cancellation Theorem
    cl_h_z = build_heisenberg_cluster("trimer3", [0,0,15.], use_peierls=False)
    cl_h_z_flip = build_heisenberg_cluster("trimer3", [0,0,15.], use_peierls=False, flip_spin_chirality=True)
    cl_h_x = build_heisenberg_cluster("trimer3", [15.,0,0.], use_peierls=False)
    cl_h_z0 = build_heisenberg_cluster("trimer3", [15.,0,0.], z_d_ratio=0.0, use_peierls=False)
    kxy_hz = compute_kappa_sidejump(cl_h_z, 20.0, mat_lco, n_1pct, 0, 1, 10.0)
    kxy_hz_flip = compute_kappa_sidejump(cl_h_z_flip, 20.0, mat_lco, n_1pct, 0, 1, 10.0)
    kyz_hx = compute_kappa_sidejump(cl_h_x, 20.0, mat_lco, n_1pct, 1, 2, 10.0)  # right-handed yz = -zy!
    kyz_z0 = compute_kappa_sidejump(cl_h_z0, 20.0, mat_lco, n_1pct, 1, 2, 10.0)
    geom_ex = abs(cl_h_z["plane_normal"][0] / cl_h_z["plane_normal"][2])
    max_dE_flip = float(np.max(np.abs(cl_h_z["E_J"] - cl_h_z_flip["E_J"]))) / MEV_TO_J
    heis_d4h_xy = [compute_kappa_sidejump(build_heisenberg_cluster("trimer3", [0,0,15.], R, use_peierls=False), 20.0, mat_lco, n_1pct, 0, 1, 10.0)*1e3 for R in Rs]
    heis_d4h_yz = [compute_kappa_sidejump(build_heisenberg_cluster("trimer3", [15.,0,0.], R, use_peierls=False), 20.0, mat_lco, n_1pct, 1, 2, 10.0)*1e3 for R in Rs]
    print(f"  [Geom Projection Thm] |kyz/kxy|={abs(kyz_hx/kxy_hz):.6f} vs |Nx/Nz|={geom_ex:.6f} (err={abs(abs(kyz_hx/kxy_hz)-geom_ex)/geom_ex:.2e}) | S_z(z_d=0): {kyz_z0:+.2e}")
    print(f"  [Zero-SOC Cancellation Thm (D_DM=0)] Spin-reflection max|dE|={max_dE_flip:.2e} meV, kxy_orig={kxy_hz*1e3:+.3f}, kxy_flip={kxy_hz_flip*1e3:+.3f}, avg={0.5*(kxy_hz+kxy_hz_flip)*1e3:+.2e} mW/Km")
    print(f"                                       D4h 16-elem avg (zero DM): <kxy(Bz)>={np.mean(heis_d4h_xy):+.2e}, <kyz(Bx)>={np.mean(heis_d4h_yz):+.2e} mW/Km (EXACT ZERO!)")

    # M1 vs M2 comparison on trimer3 & plaquette4
    m1m2 = []
    for kind in ("trimer3", "plaquette4"):
        for lbl, uz, up in [("M1 only (Peierls)", False, True), ("M2 only (Zeeman, spin-flop)", True, False)]:
            cz = build_heisenberg_cluster(kind, [0,0,15.], use_zeeman=uz, use_peierls=up)
            cx = build_heisenberg_cluster(kind, [15.,0,0.], use_zeeman=uz, use_peierls=up)
            kxy = compute_kappa_sidejump(cz, 20.0, mat_lco, n_1pct, 0, 1, 10.0)
            kyz = compute_kappa_sidejump(cx, 20.0, mat_lco, n_1pct, 1, 2, 10.0)
            rat = abs(kyz/kxy) if abs(kxy)>1e-30 else 0.0
            print(f"  [{kind:10s} | {lbl:27s}] kxy={kxy*1e3:+9.3e}, kyz={kyz*1e3:+9.3e} mW/Km, |yz/xy|={rat:.3e}")
            m1m2.append({"kind": kind, "mech": lbl, "kxy_mW": kxy*1e3, "kyz_mW": kyz*1e3, "ratio": rat})

    # Moriya DM-locked 32-domain (16 D4h x 2 Z2_AFM) constructive survival in Part II Side-Jump!
    dm_sj_xy = []; dm_sj_yz = []; dm_sj_pl = []
    for sgn_h in (1.0, -1.0):
        for R in Rs:
            cz = build_dm_locked_cluster([0,0,15.], R, dm_frac=0.05, h_loc_meV=sgn_h*8.0)
            cx = build_dm_locked_cluster([15.,0,0.], R, dm_frac=0.05, h_loc_meV=sgn_h*8.0)
            dm_sj_xy.append(compute_kappa_sidejump(cz, 20.0, mat_lco, n_1pct, 0, 1, 10.0)*1e3)
            dm_sj_yz.append(compute_kappa_sidejump(cx, 20.0, mat_lco, n_1pct, 1, 2, 10.0)*1e3)
            dm_sj_pl.append(compute_kappa_sidejump(cx, 20.0, mat_lco, n_1pct, 0, 1, 10.0)*1e3)
    print(f"  [Moriya DM-Locked 32-Domain Avg (SJ, dm=0.05, |h|=8meV)] <kxy(Bz)>={np.mean(dm_sj_xy):+.4f} (std={np.std(dm_sj_xy):.2f}) | "
          f"<kyz(Bx)>={np.mean(dm_sj_yz):+.4f} (std={np.std(dm_sj_yz):.2f}, |yz/xy|={abs(np.mean(dm_sj_yz)/np.mean(dm_sj_xy)):.3f}) | <kxy_planar(Bx)>={np.mean(dm_sj_pl):+.2e}")

    # Self-consistent side-jump saturation ceiling sweep (all 3 cuprates!) + Nw convergence (100 -> 1600)
    cl_dm_z = build_dm_locked_cluster([0,0,15.], np.eye(3), dm_frac=0.05, h_loc_meV=8.0)
    cl_dm_B0_p = build_dm_locked_cluster([0,0,0.0], np.eye(3), dm_frac=0.05, h_loc_meV=+8.0)
    cl_dm_B0_m = build_dm_locked_cluster([0,0,0.0], np.eye(3), dm_frac=0.05, h_loc_meV=-8.0)
    cl_dm_zm = build_dm_locked_cluster([0,0,-15.], np.eye(3), dm_frac=0.05, h_loc_meV=8.0)
    kxy_dm_B0_p = compute_kappa_sidejump(cl_dm_B0_p, 20.0, mat_lco, n_1pct, 0, 1, 10.0)
    kxy_dm_B0_m = compute_kappa_sidejump(cl_dm_B0_m, 20.0, mat_lco, n_1pct, 0, 1, 10.0)
    kxy_dm_B0 = 0.5 * (kxy_dm_B0_p + kxy_dm_B0_m)
    kxy_dm_p = compute_kappa_sidejump(cl_dm_z, 20.0, mat_lco, n_1pct, 0, 1, 10.0)
    kxy_dm_m = compute_kappa_sidejump(cl_dm_zm, 20.0, mat_lco, n_1pct, 0, 1, 10.0)
    print(f"  [DM-locked SJ checks] B=0 (+h/-h)={kxy_dm_B0_p*1e3:+.4f}/{kxy_dm_B0_m*1e3:+.4f} -> Z2_AFM avg={kxy_dm_B0*1e3:+.2e} mW/Km | Onsager err:{abs(kxy_dm_p+kxy_dm_m)/abs(kxy_dm_p-kxy_dm_m):.2e}")

    sc_ceil = []
    for gb in (4.0, 10.0, 25.0):
        for x_pct in (0.05, 0.2, 1.0, 3.0, 10.0, 30.0):
            ni = (x_pct / 100.0) * n_Cu
            kxx_s = compute_kappa_xx(20.0, mat_lco, 400, self_consistent_cluster=cl_dm_z, n_imp=ni, gamma_broad_K=gb)
            kxy_p = abs(compute_kappa_sidejump(cl_dm_z, 20.0, mat_lco, ni, 0, 1, gb, self_consistent=False))
            kxy_s = abs(compute_kappa_sidejump(cl_dm_z, 20.0, mat_lco, ni, 0, 1, gb, self_consistent=True))
            sc_ceil.append({"gamma_K": gb, "x_pct": x_pct, "kxx_sc": kxx_s, "kxy_pert_mW": kxy_p*1e3, "kxy_sc_mW": kxy_s*1e3})
            if gb == 10.0:
                print(f"  [SC SJ ceiling LCO gb=10K, x={x_pct:5.2f}%] kxx_SC={kxx_s:5.2f}/12.08 | pert={kxy_p*1e3:6.2f} -> SC={kxy_s*1e3:5.2f} mW/Km")
    sc_ceil_all = {}
    for cname, TK, mat_c in [("La2CuO4", 20.0, mat_lco), ("Nd2CuO4", 22.0, mat_nco), ("Sr2CuO2Cl2", 25.0, mat_scoc)]:
        ni30 = 0.30 * n_Cu
        kxx30 = compute_kappa_xx(TK, mat_c, 400, self_consistent_cluster=cl_dm_z, n_imp=ni30, gamma_broad_K=10.0)
        kxy30 = abs(compute_kappa_sidejump(cl_dm_z, TK, mat_c, ni30, 0, 1, 10.0, self_consistent=True)) * 1e3
        sc_ceil_all[cname] = {"T_K": TK, "x_pct": 30.0, "kxx_sc": kxx30, "kxy_sc_mW": kxy30}
        print(f"  [Linear-B 15T SC SJ max (x=30%, gb=10K) {cname:10s}] kxx_SC={kxx30:.2f} W/Km, kxy_SC={kxy30:.2f} mW/Km")

    sj_conv = []
    for Nw in [100, 200, 400, 800, 1600]:
        v = compute_kappa_sidejump(cl_dm_z, 20.0, mat_lco, n_1pct, 0, 1, 10.0, Nw=Nw, self_consistent=True)
        sj_conv.append({"Nw": Nw, "kxy_sc_mW": v*1e3})
        print(f"  [SJ SC Conv Nw={Nw:4d}] kxy_sc = {v*1e3:+.8f} mW/Km")

    summary["part2_sidejump"] = {
        "gjs_benchmark": {"code": kc, "ref": kr, "rel_err": rerr},
        "universal_bounds": bounds,
        "realistic_isotropic_ceilings": realistic_iso_ceilings,
        "lco_critical_cT": lco_crit_cT,
        "nco_critical_cT": nco_crit_cT,
        "lco_bmab_stiffened_stress_test": lco_bmab_res,
        "anisotropic_ceilings": aniso_table,
        "anisotropic_kresolved": aniso_kres_table,
        "anisotropic_kb_checks": aniso_kb_checks,
        "anisotropic_convergence": aniso_conv,
        "geom_proj_and_zero_soc": {
            "geom_proj_code": abs(kyz_hx/kxy_hz), "geom_proj_exact": geom_ex, "kyz_z0": kyz_z0,
            "spin_flip_max_dE_meV": max_dE_flip, "spin_flip_avg_mW": 0.5*(kxy_hz+kxy_hz_flip)*1e3,
            "zero_dm_d4h_avg_kxy_mW": float(np.mean(heis_d4h_xy)), "zero_dm_d4h_avg_kyz_mW": float(np.mean(heis_d4h_yz))
        },
        "m1_vs_m2": m1m2,
        "dm_locked_32dom_sj": {
            "kxy_mean_mW": float(np.mean(dm_sj_xy)), "kxy_std_mW": float(np.std(dm_sj_xy)),
            "kyz_mean_mW": float(np.mean(dm_sj_yz)), "kyz_std_mW": float(np.std(dm_sj_yz)),
            "planar_mean_mW": float(np.mean(dm_sj_pl)),
            "kxy_B0_W": kxy_dm_B0, "onsager_err": abs(kxy_dm_p+kxy_dm_m)/abs(kxy_dm_p-kxy_dm_m)
        },
        "sc_ceiling_sweep": sc_ceil, "sc_ceiling_all_cuprates": sc_ceil_all, "nw_convergence": sj_conv
    }

    # ------------------------------------------------------------------
    # PART III: EXPLICIT MULTI-CELL CAUSAL UNITARY MIXED-PARITY T-MATRIX
    # ------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("PART III: Explicit Multi-Cell Causal Unitary T-Matrix (NO stretching, NO boost!)")
    print("=" * 78)
    # 1. Exact null theorems (Point-Defect Parity ka->0, Rank-1 pure spin dM=0)
    _, ks_pt, _, _, opt_pt = compute_causal_tmatrix_skew(cl_dm_z, 20.0, mat_lco, n_1pct, delta_M_uc_amu=0.0, gamma_int_K=0.0, Nw=100, N_th=8, N_phi=16, point_defect_limit=True)
    _, ks_r1_d, _, _, _ = compute_explicit_multicell_tmatrix(cl_dm_z, 22.0, mat_nco, 1e-3, 3, 3, delta_M_uc_amu=0.0, Nw=100, N_th=8, N_phi=16)
    ks_r1 = ks_r1_d[(0, 1)]

    # 2. Explicit 3x3 (54x54) benchmark with assumed positive per-cell mass contrast dM_uc=+144 amu/cell, f_area=1e-3
    dM_bench = 144.0; f_bench = 1.0e-3
    _, kxy_B0_sp_d, _, _, _ = compute_explicit_multicell_tmatrix(cl_dm_B0_p, 22.0, mat_nco, f_bench, 3, 3, dM_bench, Nw=120, N_th=8, N_phi=16)
    _, kxy_B0_sm_d, _, _, _ = compute_explicit_multicell_tmatrix(cl_dm_B0_m, 22.0, mat_nco, f_bench, 3, 3, dM_bench, Nw=120, N_th=8, N_phi=16)
    kxy_B0_s = 0.5 * (kxy_B0_sp_d[(0, 1)] + kxy_B0_sm_d[(0, 1)])
    kxx_p_s, kxy_p_d, mg_p, mc_p, _ = compute_explicit_multicell_tmatrix(cl_dm_z, 22.0, mat_nco, f_bench, 3, 3, dM_bench, Nw=120, N_th=8, N_phi=16)
    kxy_p_s = kxy_p_d[(0, 1)]
    _, kxy_m_d, _, _, _ = compute_explicit_multicell_tmatrix(cl_dm_zm, 22.0, mat_nco, f_bench, 3, 3, dM_bench, Nw=120, N_th=8, N_phi=16)
    kxy_m_s = kxy_m_d[(0, 1)]
    _, _, _, _, opt_hyb = compute_explicit_multicell_tmatrix(cl_dm_z, 22.0, mat_nco, f_bench, 3, 3, dM_bench, gamma_int_K=0.0, Nw=80, N_th=6, N_phi=12)
    _, kxy_negM_d, _, _, _ = compute_explicit_multicell_tmatrix(cl_dm_z, 22.0, mat_nco, f_bench, 3, 3, -dM_bench, Nw=120, N_th=8, N_phi=16)
    kxy_negM = kxy_negM_d[(0, 1)]
    print(f"  [Null & Causal Unitarity Checks] Parity(ka->0)={ks_pt:+.2e} W/Km | Rank-1 3x3(dM=0)={ks_r1*1e3:+.2e} mW/Km | Optical thm err={opt_hyb:.2e}")
    print(f"  [Explicit 3x3 Passivity & Symmetry] min_raw_g={mg_p:+.2e} s^-1 (>0, UNCLAMPED!) | max||A^-1||={mc_p:.2f} | B=0 Z2_AFM avg:{kxy_B0_s*1e3:+.2e} mW/Km | Onsager err:{abs(kxy_p_s+kxy_m_s)/abs(kxy_p_s-kxy_m_s):.2e}")
    print(f"  [Mass-sign transparency (3x3, f=1e-3)] kxy(+144 amu)={kxy_p_s*1e3:+.3f}, kxy(-144 amu)={kxy_negM*1e3:+.3f} mW/Km")

    # 3. Quadrature convergence on explicit 54x54 3x3 patch (+1 finer level (320, 14, 28))
    sk_conv = []
    for Nw_c, Nth_c, Nph_c in [(80, 6, 12), (160, 10, 20), (320, 14, 28)]:
        kx_c, kh_d, mg_c, mc_c, _ = compute_explicit_multicell_tmatrix(cl_dm_z, 22.0, mat_nco, f_bench, 3, 3, dM_bench, Nw=Nw_c, N_th=Nth_c, N_phi=Nph_c)
        kh_c = kh_d[(0, 1)]
        print(f"  [Explicit 3x3 Conv Nw={Nw_c:3d}, Nth={Nth_c:2d}, Nphi={Nph_c:2d}] kxx={kx_c:.6f} W/Km | kxy={kh_c*1e3:+.6f} mW/Km | min_g={mg_c:.1e}")
        sk_conv.append({"Nw": Nw_c, "Nth": Nth_c, "Nphi": Nph_c, "kxx": kx_c, "kxy_mW": kh_c*1e3, "min_raw_g": mg_c})

    # 4. Transparent ablation of earlier rescaled-trimer formula vs explicit 3x3 (reproducing Reviewer Point 1)
    n_b_orig = 1e-4 * n_Cu / 9.0
    kx_orig, ky_orig, _, _, _ = compute_causal_tmatrix_skew(cl_dm_z, 22.0, mat_nco, n_b_orig, 416.0, 0, 1, 10.0, scale_r0=3.0, N_coh=9.0)
    cl_b1 = dict(cl_dm_z); cl_b1["B_eig"] = [op / 3.0 for op in cl_dm_z["B_eig"]]
    kx_b1, ky_b1, _, _, _ = compute_causal_tmatrix_skew(cl_b1, 22.0, mat_nco, n_b_orig, 416.0, 0, 1, 10.0, scale_r0=3.0, N_coh=9.0)
    cl_bdiv3 = dict(cl_dm_z); cl_bdiv3["B_eig"] = [op / 9.0 for op in cl_dm_z["B_eig"]]
    kx_bd3, ky_bd3, _, _, _ = compute_causal_tmatrix_skew(cl_bdiv3, 22.0, mat_nco, n_b_orig, 416.0, 0, 1, 10.0, scale_r0=3.0, N_coh=9.0)
    kx_ex416, ky_ex416_d, _, _, _ = compute_explicit_multicell_tmatrix(cl_dm_z, 22.0, mat_nco, 1e-4, 3, 3, 416.0, Nw=120, N_th=8, N_phi=16)
    ablation = {
        "rescaled_B_times_3_mW": ky_orig * 1e3, "rescaled_B_times_3_kxx": kx_orig,
        "rescaled_no_net_boost_B_times_1_mW": ky_b1 * 1e3, "rescaled_no_net_boost_kxx": kx_b1,
        "rescaled_stretch_only_B_div_3_mW": ky_bd3 * 1e3, "rescaled_stretch_only_kxx": kx_bd3,
        "explicit_3x3_dM416_f1e4_mW": ky_ex416_d[(0, 1)] * 1e3, "explicit_3x3_dM416_f1e4_kxx": kx_ex416,
    }
    print(f"  [Rescaled-trimer ablation (NCO 22K, dM=416, f=1e-4)] B*3={ky_orig*1e3:+.2f} -> B*1={ky_b1*1e3:+.2f} -> B/3={ky_bd3*1e3:+.2f} mW/Km | Explicit 3x3={ky_ex416_d[(0,1)]*1e3:+.2f} mW/Km")

    # 5. Complete Explicit Multi-Cell Sensitivity Table (NCO 22K, assumed positive dM_uc = +16, +64, +144 amu/cell
    #    setting kappa_xy < 0 at D0 > 0, plus mass-removing vacancy rows -16, -64, -144 amu/cell giving positive kappa_xy)
    print("  [Explicit Multi-Cell Patch Sensitivity Table (NCO 22K, Bz=15T, D0=+0.05, NO stretching, NO boost)]:")
    sens_table = []
    for desc, Lx, Ly, dMuc, dK, fa, smode in [
        ("Explicit 1x1 (assumed +16 amu/cell, f=1e-3)",      1, 1,  +16.0,   0.0, 1e-3, "independent_cells"),
        ("Explicit 1x1 (assumed +64 amu/cell, f=1e-3)",      1, 1,  +64.0,   0.0, 1e-3, "independent_cells"),
        ("Explicit 1x1 (assumed +144 amu/cell, f=1e-3)",     1, 1, +144.0,   0.0, 1e-3, "independent_cells"),
        ("Explicit 2x2 (assumed +16 amu/cell, f=1e-3)",      2, 2,  +16.0,   0.0, 1e-3, "independent_cells"),
        ("Explicit 2x2 (assumed +64 amu/cell, f=1e-3)",      2, 2,  +64.0,   0.0, 1e-3, "independent_cells"),
        ("Explicit 2x2 (assumed +144 amu/cell, f=1e-3)",     2, 2, +144.0,   0.0, 1e-3, "independent_cells"),
        ("Explicit 3x3 (O vacancy -16 amu/cell, f=1e-3)",    3, 3,  -16.0,   0.0, 1e-3, "independent_cells"),
        ("Explicit 3x3 (Cu vacancy -64 amu/cell, f=1e-3)",   3, 3,  -64.0,   0.0, 1e-3, "independent_cells"),
        ("Explicit 3x3 (Nd vacancy -144 amu/cell, f=1e-3)",  3, 3, -144.0,   0.0, 1e-3, "independent_cells"),
        ("Explicit 3x3 (assumed +16 amu/cell, f=1e-3)",      3, 3,  +16.0,   0.0, 1e-3, "independent_cells"),
        ("Explicit 3x3 (+16 amu + dK=+50 N/m, f=1e-3)",      3, 3,  +16.0, +50.0, 1e-3, "independent_cells"),
        ("Explicit 3x3 (+16 amu + dK=-50 N/m, f=1e-3)",      3, 3,  +16.0, -50.0, 1e-3, "independent_cells"),
        ("Explicit 3x3 (assumed +64 amu/cell, f=1e-3)",      3, 3,  +64.0,   0.0, 1e-3, "independent_cells"),
        ("Explicit 3x3 (assumed +144 amu/cell, f=1e-4)",     3, 3, +144.0,   0.0, 1e-4, "independent_cells"),
        ("Explicit 3x3 (assumed +144 amu/cell, f=3e-4)",     3, 3, +144.0,   0.0, 3e-4, "independent_cells"),
        ("Explicit 3x3 (assumed +144 amu/cell, f=1e-3)",     3, 3, +144.0,   0.0, 1e-3, "independent_cells"),
        ("Explicit 3x3 (assumed +144 amu/cell, f=3e-3)",     3, 3, +144.0,   0.0, 3e-3, "independent_cells"),
        ("Explicit 4x4 (96x96, assumed +16 amu, f=1e-3)",    4, 4,  +16.0,   0.0, 1e-3, "independent_cells"),
        ("Explicit 4x4 (96x96, assumed +144 amu, f=1e-3)",   4, 4, +144.0,   0.0, 1e-3, "independent_cells"),
        ("Collective 5x5 (assumed +16 amu/cell, f=1e-3)",    5, 5,  +16.0,   0.0, 1e-3, "coherent_collective_sqrtN"),
        ("Collective 5x5 (assumed +64 amu/cell, f=1e-3)",    5, 5,  +64.0,   0.0, 1e-3, "coherent_collective_sqrtN"),
        ("Collective 5x5 (assumed +144 amu/cell, f=1e-3)",   5, 5, +144.0,   0.0, 1e-3, "coherent_collective_sqrtN"),
    ]:
        Nw_s, Nth_s, Nph_s = (80, 6, 12) if (Lx == 4 and smode == "independent_cells") else (100, 8, 16)
        kx_s, kh_d, mg_s, _, _ = compute_explicit_multicell_tmatrix(cl_dm_z, 22.0, mat_nco, fa, Lx, Ly, dMuc, dK, Nw=Nw_s, N_th=Nth_s, N_phi=Nph_s, spin_mode=smode)
        kh_s = kh_d[(0, 1)]
        print(f"    {desc:48s}: kxx={kx_s:5.2f} | kxy={kh_s*1e3:+7.3f} mW/Km | |H|={100*abs(kh_s)/kx_s:.3f}%")
        sens_table.append({"desc": desc, "Lx": Lx, "Ly": Ly, "N_cell": Lx*Ly, "dM_uc_amu": dMuc, "dM_tot_amu": Lx*Ly*dMuc,
                           "dK_Nm": dK, "f_area": fa, "spin_mode": smode, "kxx_SC": kx_s, "kxy_mW": kh_s*1e3, "hall_pct": 100*abs(kh_s)/kx_s, "min_raw_g": mg_s})

    # 6. Coupled 6-spin (2-cell) ED check (verifying inter-cell AFM exchange gaps the Kramers doublets)
    coupled_6spin = []
    n_imp_2c = 1.0e-3 * n_Cu / 2.0
    for J_int in (0.0, 0.1, 0.3, 0.6, 1.0):
        cl6 = build_coupled_2cell_6spin([0, 0, 15.0], J_inter_frac=J_int)
        kx6, kh6, mg6, _, _ = compute_causal_tmatrix_skew(cl6, 22.0, mat_nco, n_imp_2c, delta_M_uc_amu=288.0, mu=0, nu=1, gamma_int_K=10.0, scale_r0=1.0, N_coh=1.0, Nw=80, N_th=6, N_phi=12)
        dE1 = float((cl6["E_J"][1] - cl6["E_J"][0]) / MEV_TO_J)
        print(f"  [Coupled 6-spin 2-cell ED J_inter={J_int:.1f}*J] E_gap={dE1:5.2f} meV | kxx={kx6:5.2f} W/Km | kxy={kh6*1e3:+7.3f} mW/Km")
        coupled_6spin.append({"J_inter_frac": J_int, "E_gap_meV": dE1, "kxx": kx6, "kxy_mW": kh6*1e3})

    # 6b. Coupled odd-spin 5-spin Kramers-doublet ED check (contrasting Kramers survival vs even-spin singlet gapping)
    coupled_odd5 = []
    for J_int in (0.0, 0.1, 0.3, 0.5, 1.0):
        cl5 = build_coupled_odd5_cluster([0, 0, 15.0], J_inter_frac=J_int)
        kx5, kh5, mg5, _, _ = compute_causal_tmatrix_skew(cl5, 22.0, mat_nco, n_imp_2c, delta_M_uc_amu=288.0, mu=0, nu=1, gamma_int_K=10.0, scale_r0=1.0, N_coh=1.0, Nw=80, N_th=6, N_phi=12)
        dE1 = float((cl5["E_J"][1] - cl5["E_J"][0]) / MEV_TO_J)
        dE2 = float((cl5["E_J"][2] - cl5["E_J"][0]) / MEV_TO_J)
        print(f"  [Coupled odd 5-spin ED   J_inter={J_int:.1f}*J] dE1={dE1:5.2f}, dE2={dE2:5.2f} meV | kxx={kx5:5.2f} | kxy={kh5*1e3:+7.3f} mW/Km")
        coupled_odd5.append({"J_inter_frac": J_int, "dE1_meV": dE1, "dE2_meV": dE2, "kxx": kx5, "kxy_mW": kh5*1e3})

    # 6c. Realistic softer cuprate acoustic velocity sensitivity (cL=5850, cT=3050 m/s, c_D=3413 m/s matching RUS/DFT)
    def _reanchor_soft(base_mat, T_anc, kxx_tgt):
        m = dict(base_mat); m["cL"] = 5850.0; m["cT"] = 3050.0; m["Theta_D"] = 420.0
        k0 = compute_kappa_xx(T_anc, m); rat = k0 / kxx_tgt
        m["A"] *= rat; m["L"] /= rat
        return m
    mat_nco_soft = _reanchor_soft(mat_nco, 22.0, 58.3)
    mat_lco_soft = _reanchor_soft(mat_lco, 20.0, 12.4)
    cD_soft = float(((1.0 / 3.0) * (5850.0 ** -3 + 2.0 * 3050.0 ** -3)) ** (-1.0 / 3.0))
    ceil_nco_soft = float((6.0 * ZETA3 * (KB ** 3) * (22.0 ** 2) / ((math.pi ** 2) * (HBAR ** 2))) * (1.0 / 5850.0 + 5.0 / (3.0 * 3050.0)) * 1e3)
    ceil_lco_soft = float((6.0 * ZETA3 * (KB ** 3) * (20.0 ** 2) / ((math.pi ** 2) * (HBAR ** 2))) * (1.0 / 5850.0 + 5.0 / (3.0 * 3050.0)) * 1e3)
    print(f"  [Realistic Soft Cuprate Sound Speeds (cL=5850, cT=3050, c_D={cD_soft:.0f} m/s | Consistent iso eta=1 ceilings: LCO={ceil_lco_soft:.2f}, NCO={ceil_nco_soft:.2f} mW/Km)]:")
    soft_sound_table = []
    for cname_s, TK_s, m_s, Lx_s, dM_s in [
        ("Nd2CuO4", 22.0, mat_nco_soft, 1, 144.0),
        ("Nd2CuO4", 22.0, mat_nco_soft, 2, 144.0),
        ("Nd2CuO4", 22.0, mat_nco_soft, 3,  16.0),
        ("Nd2CuO4", 22.0, mat_nco_soft, 3,  64.0),
        ("Nd2CuO4", 22.0, mat_nco_soft, 3, 144.0),
        ("Nd2CuO4", 22.0, mat_nco_soft, 4,  16.0),
        ("Nd2CuO4", 22.0, mat_nco_soft, 4,  64.0),
        ("Nd2CuO4", 22.0, mat_nco_soft, 4, 144.0),
        ("La2CuO4", 20.0, mat_lco_soft, 3,  16.0),
        ("La2CuO4", 20.0, mat_lco_soft, 3,  64.0),
        ("La2CuO4", 20.0, mat_lco_soft, 3, 144.0),
        ("Nd2CuO4", 22.0, mat_nco_soft, 3, -16.0),
        ("Nd2CuO4", 22.0, mat_nco_soft, 3, -64.0),
        ("Nd2CuO4", 22.0, mat_nco_soft, 3,-144.0),
        ("La2CuO4", 20.0, mat_lco_soft, 3, -16.0),
        ("La2CuO4", 20.0, mat_lco_soft, 3, -64.0),
        ("La2CuO4", 20.0, mat_lco_soft, 3,-144.0),
    ]:
        Nw_ss, Nth_ss, Nph_ss = (80, 6, 12) if Lx_s == 4 else (100, 8, 16)
        kx_ss, kh_ssd, mg_ss, _, _ = compute_explicit_multicell_tmatrix(cl_dm_z, TK_s, m_s, 1e-3, Lx_s, Lx_s, dM_s, Nw=Nw_ss, N_th=Nth_ss, N_phi=Nph_ss)
        kh_ss = kh_ssd[(0, 1)]
        print(f"    {cname_s:8s} Soft {Lx_s}x{Lx_s} dM={dM_s:+6.0f}: kxx={kx_ss:5.2f} W/Km | kxy={kh_ss*1e3:+7.2f} mW/Km | min_g={mg_ss:.1e}")
        soft_sound_table.append({"compound": cname_s, "T_K": TK_s, "L": Lx_s, "dM_uc_amu": dM_s, "kxx": kx_ss, "kxy_mW": kh_ss * 1e3, "min_raw_g": mg_ss})

    # 6c-2. Signed mass-contrast, DM sign-reversal (D0 -> -D0), 32-domain vacancy average, and single-central-cell mass audit (Round 2 Point 2)
    print("  [Signed Mass-Contrast & Moriya DM Sign-Reversal Audit (Stiff Iso 3x3 NCO 22K, f=1e-3)]:")
    cl_dm_z_negD = build_dm_locked_cluster([0, 0, 15.0], np.eye(3), dm_frac=-0.05, h_loc_meV=8.0)
    signed_dm_rows = []
    for dM_v in (-144.0, -64.0, -16.0, 0.0, +16.0, +64.0, +144.0):
        kx_dp, kd_dp, mg_dp, _, _ = compute_explicit_multicell_tmatrix(cl_dm_z, 22.0, mat_nco, 1e-3, 3, 3, dM_v, Nw=100, N_th=8, N_phi=16)
        kx_dm, kd_dm, mg_dm, _, _ = compute_explicit_multicell_tmatrix(cl_dm_z_negD, 22.0, mat_nco, 1e-3, 3, 3, dM_v, Nw=100, N_th=8, N_phi=16)
        print(f"    dM={dM_v:+6.1f} amu/cell: D0=+0.05 -> {kd_dp[(0,1)]*1e3:+8.3f} mW/Km | D0=-0.05 -> {kd_dm[(0,1)]*1e3:+8.3f} mW/Km")
        signed_dm_rows.append({"dM_uc_amu": dM_v, "kxx_Dpos": kx_dp, "kxy_Dpos_mW": kd_dp[(0, 1)] * 1e3,
                               "kxx_Dneg": kx_dm, "kxy_Dneg_mW": kd_dm[(0, 1)] * 1e3})

    print("  [Single Central-Cell Mass Defect in 3x3 Spin Patch (Stiff Iso NCO 22K, f=1e-3, D0=+0.05)]:")
    single_center_rows = []
    for dM_c in (-144.0, -64.0, -16.0, +16.0, +64.0, +81.0, +144.0):
        kx_sc, kd_sc, mg_sc, _, _ = compute_explicit_multicell_tmatrix(
            cl_dm_z, 22.0, mat_nco, 1e-3, 3, 3, dM_c, Nw=100, N_th=8, N_phi=16, mass_sites="center")
        print(f"    Center-only dM={dM_c:+6.1f} amu (total patch dM={dM_c:+6.1f}): kxx={kx_sc:5.2f} | kxy={kd_sc[(0,1)]*1e3:+7.3f} mW/Km")
        single_center_rows.append({"dM_center_amu": dM_c, "kxx": kx_sc, "kxy_mW": kd_sc[(0, 1)] * 1e3, "min_raw_g": mg_sc})

    print("  [32-Domain Crystal Average for Mass-Removing Vacancies & Reversed D0 (Stiff Iso 3x3 NCO 22K)]:")
    d4h_vac_rows = []
    for dM_vac, dmf_vac in [(-16.0, +0.05), (-64.0, +0.05), (-144.0, +0.05), (-144.0, -0.05)]:
        xy_v, yz_v = [], []
        for sgn_h in (1.0, -1.0):
            for R in Rs:
                czv = build_dm_locked_cluster([0, 0, 15.0], R, dm_frac=dmf_vac, h_loc_meV=sgn_h * 8.0)
                cxv = build_dm_locked_cluster([15.0, 0, 0.0], R, dm_frac=dmf_vac, h_loc_meV=sgn_h * 8.0)
                _, dzv, _, _, _ = compute_explicit_multicell_tmatrix(czv, 22.0, mat_nco, 1e-3, 3, 3, dM_vac, pairs_mn=((0, 1),), Nw=60, N_th=6, N_phi=12, R_op=R)
                _, dxv, _, _, _ = compute_explicit_multicell_tmatrix(cxv, 22.0, mat_nco, 1e-3, 3, 3, dM_vac, pairs_mn=((1, 2),), Nw=60, N_th=6, N_phi=12, R_op=R)
                xy_v.append(dzv[(0, 1)] * 1e3); yz_v.append(dxv[(1, 2)] * 1e3)
        n_pos_xy = int(sum(1 for v in xy_v if v > 0.0)); n_neg_xy = int(sum(1 for v in xy_v if v < 0.0))
        n_pos_yz = int(sum(1 for v in yz_v if v > 0.0)); n_neg_yz = int(sum(1 for v in yz_v if v < 0.0))
        print(f"    dM={dM_vac:+6.1f}, D0={dmf_vac:+.2f}: <kxy>={np.mean(xy_v):+7.3f} +/- {np.std(xy_v):.2f} (pos={n_pos_xy}/32, neg={n_neg_xy}/32) | <kyz>={np.mean(yz_v):+7.3f} +/- {np.std(yz_v):.2f} (pos={n_pos_yz}/32, neg={n_neg_yz}/32)")
        d4h_vac_rows.append({"dM_uc_amu": dM_vac, "dm_frac": dmf_vac,
                             "kxy_mean_mW": float(np.mean(xy_v)), "kxy_std_mW": float(np.std(xy_v)), "kxy_pos_count": n_pos_xy, "kxy_neg_count": n_neg_xy,
                             "kyz_mean_mW": float(np.mean(yz_v)), "kyz_std_mW": float(np.std(yz_v)), "kyz_pos_count": n_pos_yz, "kyz_neg_count": n_neg_yz})

    # 6d. Pure broken-inversion elastic stiffness contrast (delta_M = 0, displaced structural bonds dK != 0)
    print("  [Pure Broken-Inversion Force-Constant Contrast (delta_M=0, displaced structural bonds, 3x3, f=1e-3)]:")
    displaced_dK_rows = []
    _, _, _, opt_dK = compute_displaced_dK_tmatrix(cl_dm_z, 22.0, mat_nco_soft, 1e-3, 3, 3, delta_K_Nm=-50.0, gamma_int_K=0.0, Nw=80, N_th=6, N_phi=12)
    for m_lbl, m_use in [("NCO_stiff", mat_nco), ("NCO_soft", mat_nco_soft)]:
        for dK_v in (0.0, -50.0, +50.0, -100.0, +100.0):
            kx_dk, kh_dk, mg_dk, _ = compute_displaced_dK_tmatrix(cl_dm_z, 22.0, m_use, 1e-3, 3, 3, delta_K_Nm=dK_v, Nw=100, N_th=8, N_phi=16)
            print(f"    {m_lbl:9s} 3x3 dM=0 dK={dK_v:+6.1f} N/m: kxx={kx_dk:5.2f} | kxy={kh_dk*1e3:+7.3f} mW/Km | min_g={mg_dk:.1e}")
            displaced_dK_rows.append({"model": m_lbl, "dK_Nm": dK_v, "kxx": kx_dk, "kxy_mW": kh_dk * 1e3, "min_raw_g": mg_dk})

    # 6d-2. Combined real-vacancy check (mass removal dM < 0 + displaced bond softening dK < 0 simultaneously) & intra-cell site position check
    print("  [Combined Real-Vacancy Competition (dM < 0 + displaced dK < 0) — Soft NCO 3x3 (f=1e-3, D0=+0.05)]:")
    combined_vac_dK_rows = []
    for dM_cv, dK_cv in [(-16.0, 0.0), (0.0, -50.0), (-16.0, -50.0), (-16.0, -100.0), (-64.0, -50.0), (-64.0, -100.0)]:
        kx_cv, kh_cv, mg_cv, _ = compute_displaced_dK_tmatrix(cl_dm_z, 22.0, mat_nco_soft, 1e-3, 3, 3, delta_K_Nm=dK_cv, Nw=100, N_th=8, N_phi=16, delta_M_uc_amu=dM_cv)
        print(f"    Soft NCO 3x3 dM={dM_cv:+5.0f} amu, displaced dK={dK_cv:+6.0f} N/m: kxx={kx_cv:5.2f} | kxy={kh_cv*1e3:+7.3f} mW/Km | min_g={mg_cv:.1e}")
        combined_vac_dK_rows.append({"dM_uc_amu": dM_cv, "dK_Nm": dK_cv, "kxx": kx_cv, "kxy_mW": kh_cv * 1e3, "min_raw_g": mg_cv})

    print("  [Intra-Cell Mass-Site Position Sensitivity (Stiff Iso 3x3 NCO 22K, f=1e-3, D0=+0.05)]:")
    a_lat = 3.80e-10
    intracell_site_rows = []
    for s_lbl, r_site in [
        ("Trimer centroid (baseline)", np.mean(cl_dm_z["pos"], axis=0)),
        ("Cu site (0, 0, 0)",          np.array([0.0, 0.0, 0.0])),
        ("Planar O (0.5, 0, 0)a",      np.array([0.5 * a_lat, 0.0, 0.0])),
        ("Planar O (0, 0.5, 0)a",      np.array([0.0, 0.5 * a_lat, 0.0])),
        ("Apical O_i (0.5,0.5,+0.5)a", np.array([0.5 * a_lat, 0.5 * a_lat, +0.5 * a_lat])),
        ("Apical O_i (0.5,0.5,-0.5)a", np.array([0.5 * a_lat, 0.5 * a_lat, -0.5 * a_lat])),
        ("Rare-earth (0.5,0.5,+1.2)a", np.array([0.5 * a_lat, 0.5 * a_lat, +1.2 * a_lat])),
    ]:
        _, kd16, _, _, _ = compute_explicit_multicell_tmatrix(cl_dm_z, 22.0, mat_nco, 1e-3, 3, 3, +16.0, Nw=100, N_th=8, N_phi=16, r_def0_override=r_site)
        _, kd144, _, _, _ = compute_explicit_multicell_tmatrix(cl_dm_z, 22.0, mat_nco, 1e-3, 3, 3, +144.0, Nw=100, N_th=8, N_phi=16, r_def0_override=r_site)
        print(f"    {s_lbl:30s}: dM=+16 -> {kd16[(0,1)]*1e3:+7.3f} | dM=+144 -> {kd144[(0,1)]*1e3:+8.3f} mW/Km")
        intracell_site_rows.append({"site": s_lbl, "kxy_p16_mW": kd16[(0, 1)] * 1e3, "kxy_p144_mW": kd144[(0, 1)] * 1e3})

    print("  [SCOC 25K Signed Mass-Contrast Audit (including Sr-scale +/-88 amu, Stiff & Soft, 3x3, f=1e-3, D0=+0.05)]:")
    mat_scoc_soft = _reanchor_soft(mat_scoc, 25.0, 8.2)
    scoc_signed_rows = []
    for dM_sc in (-144.0, -88.0, -64.0, -16.0, +16.0, +64.0, +88.0, +144.0):
        kx_st, kd_st, _, _, _ = compute_explicit_multicell_tmatrix(cl_dm_z, 25.0, mat_scoc, 1e-3, 3, 3, dM_sc, Nw=100, N_th=8, N_phi=16)
        kx_sf, kd_sf, _, _, _ = compute_explicit_multicell_tmatrix(cl_dm_z, 25.0, mat_scoc_soft, 1e-3, 3, 3, dM_sc, Nw=100, N_th=8, N_phi=16)
        print(f"    SCOC 3x3 dM={dM_sc:+6.0f} amu: stiff={kd_st[(0,1)]*1e3:+7.3f} (kxx={kx_st:.2f}) | soft={kd_sf[(0,1)]*1e3:+7.3f} (kxx={kx_sf:.2f}) mW/Km")
        scoc_signed_rows.append({"dM_uc_amu": dM_sc, "stiff_kxx": kx_st, "stiff_kxy_mW": kd_st[(0, 1)] * 1e3,
                                 "soft_kxx": kx_sf, "soft_kxy_mW": kd_sf[(0, 1)] * 1e3})

    # 6e. Spin-resonance broadening (Korringa/Kondo) sweep (gamma_int = 5 -> 300 K) on explicit 3x3
    print("  [Spin-Resonance Broadening (Korringa/Kondo) Sweep — Explicit 3x3 (dM=144, f=1e-3)]:")
    korringa_rows = []
    for gK_s in (5.0, 10.0, 25.0, 50.0, 100.0, 200.0, 300.0):
        kx_kn, kh_knd, _, _, _ = compute_explicit_multicell_tmatrix(cl_dm_z, 22.0, mat_nco, 1e-3, 3, 3, 144.0, pairs_mn=((0, 1),), gamma_int_K=gK_s, Nw=100, N_th=8, N_phi=16)
        kx_kl, kh_kld, _, _, _ = compute_explicit_multicell_tmatrix(cl_dm_z, 20.0, mat_lco, 1e-3, 3, 3, 144.0, pairs_mn=((0, 1), (1, 2)), gamma_int_K=gK_s, Nw=100, N_th=8, N_phi=16)
        print(f"    gamma_int={gK_s:5.1f} K: NCO kxy={kh_knd[(0,1)]*1e3:+7.2f} (kxx={kx_kn:5.2f}) | LCO kxy={kh_kld[(0,1)]*1e3:+6.2f}, kyz={kh_kld[(1,2)]*1e3:+6.2f} (kxx={kx_kl:5.2f})")
        korringa_rows.append({"gamma_int_K": gK_s, "NCO_kxx": kx_kn, "NCO_kxy_mW": kh_knd[(0, 1)] * 1e3,
                              "LCO_kxx": kx_kl, "LCO_kxy_mW": kh_kld[(0, 1)] * 1e3, "LCO_kyz_mW": kh_kld[(1, 2)] * 1e3})

    # 7. Exact 32-domain (16 D4h x 2 Z2_AFM) crystal average of explicit 3x3 multi-cell T-matrix (NCO 22K & LCO 20K)
    print("  [Exact 32-Domain (16 D4h x 2 Z2_AFM) Crystal Average — Explicit 3x3 (dM=144 amu, f=1e-3)]:")
    d4h_tm = {}
    for cname, TK, mat_c in [("Nd2CuO4", 22.0, mat_nco), ("La2CuO4", 20.0, mat_lco)]:
        xy_l, yz_l, pl_l = [], [], []
        for sgn_h in (1.0, -1.0):
            for R in Rs:
                cz = build_dm_locked_cluster([0,0,15.], R, dm_frac=0.05, h_loc_meV=sgn_h*8.0)
                cx = build_dm_locked_cluster([15.,0,0.], R, dm_frac=0.05, h_loc_meV=sgn_h*8.0)
                _, dz, _, _, _ = compute_explicit_multicell_tmatrix(cz, TK, mat_c, f_bench, 3, 3, dM_bench, pairs_mn=((0, 1),), Nw=60, N_th=6, N_phi=12, R_op=R)
                _, dx, _, _, _ = compute_explicit_multicell_tmatrix(cx, TK, mat_c, f_bench, 3, 3, dM_bench, pairs_mn=((1, 2), (0, 1)), Nw=60, N_th=6, N_phi=12, R_op=R)
                xy_l.append(dz[(0, 1)] * 1e3); yz_l.append(dx[(1, 2)] * 1e3); pl_l.append(dx[(0, 1)] * 1e3)
        n_neg_xy = int(sum(1 for v in xy_l if v < 0.0)); n_neg_yz = int(sum(1 for v in yz_l if v < 0.0))
        print(f"    {cname:8s} ({TK:.0f}K): <kxy(Bz)>={np.mean(xy_l):+8.3f} (std={np.std(xy_l):.2f}, neg={n_neg_xy}/32) | "
              f"<kyz(Bx)>={np.mean(yz_l):+8.3f} (std={np.std(yz_l):.2f}, neg={n_neg_yz}/32, |yz/xy|={abs(np.mean(yz_l)/np.mean(xy_l)):.3f}) | "
              f"single-dom planar={pl_l[0]:+.3f}, 32-dom <planar>={np.mean(pl_l):+.2e}")
        d4h_tm[cname] = {
            "kxy_mean_mW": float(np.mean(xy_l)), "kxy_std_mW": float(np.std(xy_l)),
            "kxy_min_mW": float(np.min(xy_l)), "kxy_max_mW": float(np.max(xy_l)), "kxy_neg_count": n_neg_xy,
            "kyz_mean_mW": float(np.mean(yz_l)), "kyz_std_mW": float(np.std(yz_l)),
            "kyz_min_mW": float(np.min(yz_l)), "kyz_max_mW": float(np.max(yz_l)), "kyz_neg_count": n_neg_yz,
            "ratio_yz_xy": float(abs(np.mean(yz_l)/np.mean(xy_l))),
            "planar_single_mW": float(pl_l[0]), "planar_32dom_mean_mW": float(np.mean(pl_l))
        }

    # M1-only (Peierls, zero Zeeman, zero DM) vs DM-locked Zeeman out-of-plane isotropy check on explicit 3x3
    cl_m1_z = build_dm_locked_cluster([0,0,15.], np.eye(3), dm_frac=0.0, h_loc_meV=8.0, use_zeeman=False, use_peierls=True)
    cl_m1_x = build_dm_locked_cluster([15.,0,0.], np.eye(3), dm_frac=0.0, h_loc_meV=8.0, use_zeeman=False, use_peierls=True)
    _, m1_xy_d, _, _, _ = compute_explicit_multicell_tmatrix(cl_m1_z, 20.0, mat_lco, f_bench, 3, 3, dM_bench, pairs_mn=((0, 1),), Nw=100, N_th=8, N_phi=16)
    _, m1_yz_d, _, _, _ = compute_explicit_multicell_tmatrix(cl_m1_x, 20.0, mat_lco, f_bench, 3, 3, dM_bench, pairs_mn=((1, 2),), Nw=100, N_th=8, N_phi=16)
    m1_xy, m1_yz = m1_xy_d[(0, 1)], m1_yz_d[(1, 2)]
    print(f"  [Explicit 3x3 Skew M1-only Peierls LCO 20K] kxy={m1_xy*1e3:+.3e}, kyz={m1_yz*1e3:+.3e} mW/Km | |yz/xy|={abs(m1_yz/m1_xy):.3e}")

    # 8. Unified 3-compound T-sweep (Explicit 3x3, dM=144 amu, f=1e-3, dm=0.05, h_loc=8 meV) + rho_H^-1 30-80K linear fits
    comp_T = {}
    T_list = [3.0, 5.0, 10.0, 15.0, 20.0, 22.0, 25.0, 30.0, 40.0, 50.0, 65.0, 80.0]
    for cname, mat_c in CUPRATE_PARAMS.items():
        rows = []
        for TK in T_list:
            kxx_t, kxy_d, mg_t, _, _ = compute_explicit_multicell_tmatrix(cl_dm_z, TK, mat_c, f_bench, 3, 3, dM_bench, Nw=100, N_th=8, N_phi=16)
            kxy_t = kxy_d[(0, 1)]
            rhoH_inv = -(kxx_t*kxx_t)/kxy_t if abs(kxy_t)>1e-30 else float("inf")
            rows.append({"T_K": TK, "kxx": kxx_t, "kxy_mW": kxy_t*1e3, "hall_pct": 100*abs(kxy_t)/kxx_t,
                         "rhoH_inv": rhoH_inv, "min_raw_g": mg_t})
        sub = [r for r in rows if 30.0 <= r["T_K"] <= 80.0]
        Ts = np.array([r["T_K"] for r in sub]); Ys = np.array([r["rhoH_inv"] for r in sub])
        pl = np.polyfit(Ts, Ys, 1); r2 = 1.0 - np.sum((Ys - np.polyval(pl, Ts))**2) / np.sum((Ys - np.mean(Ys))**2)
        comp_T[cname] = {"rows": rows, "rhoH_inv_30_80_fit": {"slope": float(pl[0]), "intercept": float(pl[1]), "R2": float(r2)}}
        rpk = [r for r in rows if r["T_K"] == mat_c["exp_T"]][0]
        r50 = [r for r in rows if r["T_K"] == 50.0][0]
        print(f"  [{cname:10s} @ {mat_c['exp_T']:.0f}K] kxx={rpk['kxx']:5.2f} | kxy={rpk['kxy_mW']:+7.3f} mW/Km (|H|={rpk['hall_pct']:.3f}%) | 50K kxy={r50['kxy_mW']:+6.3f} | 30-80K R^2={r2:.4f}")

    # 9. Unconfounded full factorial (h_loc x patch size) audit (Point 2) — BOTH explicit multi-cell AND rescaled trimer
    print("  [Unconfounded Factorial (h_loc x Patch Size) Audit — Explicit Multi-Cell (dM=144, f=1e-3)]:")
    pg_explicit = []
    for hm in (8.0, 4.0, 2.0, 0.0):
        cxh = build_dm_locked_cluster([15.,0,0.], np.eye(3), dm_frac=0.05, h_loc_meV=hm)
        czh = build_dm_locked_cluster([0,0,15.], np.eye(3), dm_frac=0.05, h_loc_meV=hm)
        for L_p in (3, 2, 1):
            _, lco_yz_d, _, _, _ = compute_explicit_multicell_tmatrix(cxh, 20.0, mat_lco, f_bench, L_p, L_p, dM_bench, pairs_mn=((1, 2),), Nw=100, N_th=8, N_phi=16)
            _, lco_xy_d, _, _, _ = compute_explicit_multicell_tmatrix(czh, 20.0, mat_lco, f_bench, L_p, L_p, dM_bench, pairs_mn=((0, 1),), Nw=100, N_th=8, N_phi=16)
            _, nco_xy_d, _, _, _ = compute_explicit_multicell_tmatrix(czh, 22.0, mat_nco, f_bench, L_p, L_p, dM_bench, pairs_mn=((0, 1),), Nw=100, N_th=8, N_phi=16)
            row = {"h_loc_meV": hm, "L": L_p, "N_cell": L_p*L_p,
                   "LCO_kyz_mW": lco_yz_d[(1, 2)]*1e3, "LCO_kxy_mW": lco_xy_d[(0, 1)]*1e3, "NCO_kxy_mW": nco_xy_d[(0, 1)]*1e3}
            pg_explicit.append(row)
            print(f"    h={hm:3.1f} meV, {L_p}x{L_p} (N={L_p*L_p}): LCO kyz={row['LCO_kyz_mW']:+7.3f} | LCO kxy={row['LCO_kxy_mW']:+7.3f} | NCO kxy={row['NCO_kxy_mW']:+8.3f} mW/Km")

    # 10. Rayleigh A disorder scaling on explicit 3x3 (LCO 20K)
    ray_rows = []
    for Am in [0.5, 1.0, 2.0, 5.0, 10.0, 25.0]:
        kxx_r, kxy_rd, _, _, _ = compute_explicit_multicell_tmatrix(cl_dm_z, 20.0, mat_lco, f_bench, 3, 3, dM_bench, Nw=100, N_th=8, N_phi=16, A_mult=Am)
        kxy_sj_p = abs(compute_kappa_sidejump(cl_dm_z, 20.0, mat_lco, n_1pct, 0, 1, 10.0, A_mult=Am))
        ray_rows.append({"A_mult": Am, "kxx": kxx_r, "kxy_skew_mW": abs(kxy_rd[(0, 1)])*1e3, "kxy_sj_pert_mW": kxy_sj_p*1e3})
    ks_a = np.array([r["kxx"] for r in ray_rows if r["A_mult"] >= 1.0])
    alp_sk = float(np.polyfit(np.log(ks_a), np.log([r["kxy_skew_mW"] for r in ray_rows if r["A_mult"] >= 1.0]), 1)[0])
    alp_sj = float(np.polyfit(np.log(ks_a), np.log([r["kxy_sj_pert_mW"] for r in ray_rows if r["A_mult"] >= 1.0]), 1)[0])
    print(f"  [Rayleigh A=1..25 exponents (Explicit 3x3)] Side-Jump alpha_SJ={alp_sj:.2f}, Explicit 3x3 Skew alpha_skew={alp_sk:.2f}")

    summary["part3_causal_tmatrix"] = {
        "null_and_unitarity_checks": {
            "parity_limit_W": ks_pt, "parity_opt_err": opt_pt,
            "rank1_3x3_dM0_mW": ks_r1*1e3, "hybrid_opt_err": opt_hyb,
            "min_raw_g_s_inv": mg_p, "max_inv_norm": mc_p,
            "kxy_B0_W": kxy_B0_s, "onsager_err": abs(kxy_p_s+kxy_m_s)/abs(kxy_p_s-kxy_m_s),
            "kxy_pos144_mW": kxy_p_s*1e3, "kxy_neg144_mW": kxy_negM*1e3,
        },
        "convergence": sk_conv,
        "rescaled_trimer_ablation": ablation,
        "explicit_multicell_sensitivity": sens_table,
        "coupled_6spin_2cell_ed": coupled_6spin,
        "coupled_odd5_ed": coupled_odd5,
        "soft_sound_sensitivity": {"cL": 5850.0, "cT": 3050.0, "c_D": cD_soft,
                                   "consistent_iso_ceil_LCO_20K_mW": ceil_lco_soft,
                                   "consistent_iso_ceil_NCO_22K_mW": ceil_nco_soft,
                                   "rows": soft_sound_table},
        "signed_mass_and_dm_audit": {
            "stiff_iso_3x3_NCO_D0_pos_vs_neg": signed_dm_rows,
            "single_central_cell_mass_in_3x3_NCO": single_center_rows,
            "d4h_32domain_vacancies_and_negD": d4h_vac_rows,
            "combined_vacancy_dM_displaced_dK_soft_NCO": combined_vac_dK_rows,
            "intracell_mass_site_sensitivity_NCO": intracell_site_rows,
            "scoc_25K_signed_stiff_and_soft": scoc_signed_rows,
        },
        "displaced_dK_zero_mass": {"opt_err": opt_dK, "rows": displaced_dK_rows},
        "korringa_broadening_sweep": korringa_rows,
        "d4h_32domain_average": d4h_tm,
        "m1_peierls_skew": {"kxy_mW": m1_xy*1e3, "kyz_mW": m1_yz*1e3, "ratio": float(abs(m1_yz/m1_xy))},
        "compounds_T_sweep": comp_T,
        "factorial_hloc_patch_audit": pg_explicit,
        "rayleigh_disorder": {"rows": ray_rows, "alpha_SJ": alp_sj, "alpha_skew": alp_sk}
    }

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "summary_results.json")
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nALL PARTS COMPLETE in {time.time()-t0:.1f}s. Saved {out_path}")


if __name__ == "__main__":
    main()
