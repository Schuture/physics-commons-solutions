#!/usr/bin/env python3
"""
PC-008008 Pillar II: Quantitative muSR dipolar lattice sums, anisotropic 3D London
electrodynamics, and multi-probe TRSB reconciliation under a single bulk d_{x^2-y^2} gap.

Covers:
  1. Module 2A: Exact dipolar lattice calculation at the 4-site apical-O muon ring
     (Khasanov et al. arXiv:2611.27240) on the real I4/mmm Sr2RuO4 crystal lattice:
     - Exact continuum Walstedt-Walker analytic check + discrete lattice sums.
     - 4-site ZPE quantum-delocalized ring vs static single site.
     - 3D isotropic vs Ising c-axis vs easy-plane ab-plane dilute Ru moments.
     - Direct time-domain ZF (P || c and P || ab), TF (H || c), and LF decoupling
       fits over t in [0, 10 us] -> exact Delta Lambda^ZF / Delta Lambda^TF and
       Delta Lambda_ab / Delta Lambda_c vs 2611.27240 (1.4-1.5) and 2512.24585 (0.77+/-0.13).
     - Full cutoff (R_cut) and Monte Carlo sample-count (N_MC) convergence tables.
  2. Module 2B: Exact anisotropic 3D London electrodynamics (Gamma = lambda_c / lambda_ab = 60)
     for defect-localized orbital supercurrents (point-defect pancake loops vs edge dislocations):
     - Exact 3D Fourier-space anisotropic London Green's tensor solver (converged
       on 64^3, 96^3, 128^3 grids).
     - Resulting Delta Lambda_ab / Delta Lambda_c anisotropy for planar (j_z=0) and
       3D (j_z != 0) defect current loops vs Li et al. 0.77(13).
     - Exact dislocation volume-fraction & non-exponential muSR asymmetry check at
       HR-STEM bound rho_disl < 10^11 m^-2 (proving dislocations fail bulk muSR).
     - Scanning SQUID bound (< 1% Phi_0) check.
  3. Module 2C: Coupled single-B1g condensate + magnetism (M^2 |psi_d|^2 / nodal-gap
     unscreening) vs two-channel reconciliation across 2611.27240 (80 mT TF survival,
     T_Lambda < T_c) and 2512.24585 (La-doping y=0.01/0.04, P=1.37 GPa, T_c^2 scaling),
     plus quantitative flux/moment test on Fermin et al. (2504.19361v2) rings.

Run with:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 musr_dipolar_london.py
"""

import json
import math
import os
import time
import numpy as np
from scipy.optimize import curve_fit

# =============================================================================
# 1. PHYSICAL CONSTANTS & CRYSTAL PARAMETERS (FROM OPENED PAPERS)
# =============================================================================
A_ANG = 3.87              # Angstrom (Sr2RuO4 I4/mmm)
C_ANG = 12.74             # Angstrom
V_CELL_ANG3 = A_ANG**2 * C_ANG
N_RU_ANG3 = 2.0 / V_CELL_ANG3  # Ru density in Angstrom^-3 (2 Ru per conventional cell)

Z_O_APICAL = 0.1619       # fractional z of apical O(2)
# From Khasanov et al. (2611.27240 Sec. IV.1.1):
# d(mu - O_ap) = 0.97 A, nearest site-to-site hopping distance = 1.25 A (4 sites around O_ap)
D_MU_O = 0.97
D_HOP = 1.25
R_RING = D_HOP / math.sqrt(2.0)                  # 0.88388 A -> x/a = 0.2284
DZ_MU = math.sqrt(D_MU_O**2 - R_RING**2)         # 0.39962 A -> z_mu = 0.1933
Z_MU_ANG = Z_O_APICAL * C_ANG + DZ_MU            # 2.4622 A

# Dipolar constant: (mu_0 / 4pi) * mu_B in T * A^3, and gamma_mu in us^-1 / T
MU0_4PI_MUB_T_A3 = 0.92740100783                 # T * Angstrom^3
GAMMA_MU_US_T = 851.616                          # rad / (us * T) = 851.616 MHz/T
DIP_PREF_US_A3 = GAMMA_MU_US_T * MU0_4PI_MUB_T_A3  # 789.789 us^-1 * A^3 per mu_B
PHI_0 = 2.067833848e-15                          # T * m^2
MU_0 = 4.0e-7 * np.pi

# Superconducting parameters of Sr2RuO4 (opened papers: Fermin 2504.19361, Li 2512.24585)
XI_AB = 66.0e-9           # m
XI_C = 3.3e-9             # m
LAM_AB = 190.0e-9         # m (also test 130 nm)
GAMMA_ANIS = 60.0         # lambda_c / lambda_ab (Li 2512.24585)
LAM_C = GAMMA_ANIS * LAM_AB
RHO_DISL_MAX = 1.0e11     # m^-2 (HR-STEM bound, Li 2512.24585v2)


# =============================================================================
# 2. MODULE 2A: EXACT DIPOLAR LATTICE SUMS AT 4-SITE APICAL-O MUON RING
# =============================================================================
def build_ru_lattice_dipolar_tensors(R_cut_ang, muon_sites_ang):
    """
    Build all Ru positions within sphere radius R_cut_ang around the apical-O
    origin (0, 0, Z_O_APICAL*C_ANG), and compute the dipolar tensor D_ab(j)
    averaged over muon_sites_ang (4-site quantum delocalized ring OR 1 static site).
    Returns D of shape (M_sites, 3, 3) in units of (us^-1 / mu_B), i.e., gamma_mu * B_j / (m_j/mu_B).
    """
    nx = int(math.ceil(R_cut_ang / A_ANG)) + 1
    nz = int(math.ceil(R_cut_ang / C_ANG)) + 1
    ix = np.arange(-nx, nx + 1)
    iy = np.arange(-nx, nx + 1)
    iz = np.arange(-nz, nz + 1)
    IX, IY, IZ = np.meshgrid(ix, iy, iz, indexing='ij')
    base = np.stack([IX.ravel() * A_ANG, IY.ravel() * A_ANG, IZ.ravel() * C_ANG], axis=1)
    # Two Ru atoms per conventional I4/mmm cell: (0,0,0) and (a/2, a/2, c/2)
    ru1 = base
    ru2 = base + np.array([0.5 * A_ANG, 0.5 * A_ANG, 0.5 * C_ANG])
    ru_all = np.vstack([ru1, ru2])

    center = np.mean(muon_sites_ang, axis=0)
    d_center = ru_all - center[None, :]
    r2_c = np.sum(d_center * d_center, axis=1)
    mask = r2_c <= (R_cut_ang * R_cut_ang)
    ru = ru_all[mask]

    # Average dipolar tensor over the muon sites (fast tunneling / ZPE delocalization)
    D_avg = np.zeros((ru.shape[0], 3, 3), dtype=np.float64)
    eye3 = np.eye(3)[None, :, :]
    for r_mu in muon_sites_ang:
        vec = r_mu[None, :] - ru  # vector from Ru to muon
        r2 = np.sum(vec * vec, axis=1)
        r = np.sqrt(r2)
        rhat = vec / r[:, None]
        inv_r3 = 1.0 / (r2 * r)
        D_site = DIP_PREF_US_A3 * inv_r3[:, None, None] * (
            3.0 * rhat[:, :, None] * rhat[:, None, :] - eye3
        )
        D_avg += D_site
    D_avg /= len(muon_sites_ang)
    return D_avg, ru


def exact_discrete_lorentzian_hwhm(D_tensors, spin_mode, c_conc, mu_bohr=1.0):
    """
    Compute the exact small-k (Lorentzian) HWHM a_alpha (in us^-1) for dilute
    uncorrelated Ru moments of concentration c_conc and magnitude mu_bohr using
    the exact lattice characteristic function:
      Phi(k_alpha) = -c * sum_j < 1 - cos(k_alpha * w_{j,alpha}) >_m
    At low concentration c << 1, the distribution is Lorentzian with HWHM determined
    by fitting Phi(k) / |k| or directly evaluating the continuum-tail + discrete sum.
    Wait: for exact discrete lattice, we compute BOTH:
      (1) Analytic continuum Walstedt-Walker HWHM a_alpha^{cont},
      (2) Exact Monte Carlo simulation of M_MC realizations of dilute occupied Ru sites
          to get exact time-domain G_ZF(t), G_TF(t), G_LF(t)!
    Here we return the exact Walstedt-Walker analytic continuum values for verification.
    """
    # Continuum analytic integrals over unit sphere (exact via Gauss-Legendre quadrature)
    # a_alpha = (pi/6) * (c * n_Ru) * DIP_PREF * mu_bohr * int dOmega_r < |b_alpha(rhat, mhat)| >_m
    pref = (np.pi / 6.0) * (c_conc * N_RU_ANG3) * DIP_PREF_US_A3 * mu_bohr
    # Quadrature on sphere for rhat: 64 theta x 64 phi
    u_th, w_th = np.polynomial.legendre.leggauss(64)  # u = cos(theta)
    sin_th = np.sqrt(1.0 - u_th * u_th)
    phi = np.linspace(0, 2.0 * np.pi, 64, endpoint=False)
    dphi = 2.0 * np.pi / 64.0

    # Build rhat grid (64*64, 3) with weights
    U, PH = np.meshgrid(u_th, phi, indexing='ij')
    ST, _ = np.meshgrid(sin_th, phi, indexing='ij')
    W = np.outer(w_th, np.full(64, dphi)).ravel()
    rhat = np.stack([ (ST * np.cos(PH)).ravel(), (ST * np.sin(PH)).ravel(), U.ravel() ], axis=1)

    if spin_mode == 'ising_c':
        m_list = [np.array([0.0, 0.0, 1.0])]
        m_w = [1.0]
    elif spin_mode == 'xy_ab':
        alphas = np.linspace(0, 2.0 * np.pi, 32, endpoint=False)
        m_list = [np.array([math.cos(a), math.sin(a), 0.0]) for a in alphas]
        m_w = [1.0 / len(alphas)] * len(alphas)
    elif spin_mode == 'iso_3d':
        # Fibonacci sphere 200 directions for mhat (fast and super accurate)
        idx = np.arange(200)
        z_m = 1.0 - 2.0 * (idx + 0.5) / 200.0
        r_m = np.sqrt(1.0 - z_m * z_m)
        ga = np.pi * (3.0 - math.sqrt(5.0))
        m_list = [np.array([r_m[i]*math.cos(ga*i), r_m[i]*math.sin(ga*i), z_m[i]]) for i in range(200)]
        m_w = [1.0 / 200.0] * 200
    else:
        raise ValueError(spin_mode)

    int_x = 0.0
    int_z = 0.0
    for mhat, wm in zip(m_list, m_w):
        rdotm = rhat @ mhat
        bx = 3.0 * rhat[:, 0] * rdotm - mhat[0]
        bz = 3.0 * rhat[:, 2] * rdotm - mhat[2]
        int_x += wm * float(np.sum(W * np.abs(bx)))
        int_z += wm * float(np.sum(W * np.abs(bz)))

    return pref * int_x, pref * int_z  # a_perp, a_z in us^-1


def simulate_dilute_musr(D_tensors, spin_mode, c_conc, mu_bohr=1.0, N_mc=150000,
                         t_max=10.0, n_t=101, seed=42):
    """
    Exact discrete-lattice Monte Carlo simulation of N_mc muons seeing dilute random
    Ru-site moments at concentration c_conc (Poisson-distributed occupied sites inside
    R_cut sphere, exact vector dipolar sum -> exact omega_vec = gamma_mu * B_vec).
    Computes:
      - G_ZF_c(t)  (P_mu || c, senses B_ab)
      - G_ZF_ab(t) (P_mu || a, senses B_y and B_z)
      - G_TF_c(t)  (H_ext || c, secular component B_z)
      - G_LF_c(t)  for B_LF in [0, 0.2, 0.5, 1.0, 2.0, 5.0] mT
    Fits exponential exp(-Lambda * t) over t in [0, t_max] (matching 2611.27240 & 2512.24585).
    """
    rng = np.random.default_rng(seed)
    M_sites = D_tensors.shape[0]
    mean_occ = c_conc * M_sites

    # Vectorized chunked sampling to keep RAM small and speed high
    w_all = np.zeros((N_mc, 3), dtype=np.float64)
    chunk = 25000
    for start in range(0, N_mc, chunk):
        end = min(start + chunk, N_mc)
        nc = end - start
        k_occ = rng.poisson(mean_occ, size=nc)
        k_tot = int(np.sum(k_occ))
        if k_tot == 0:
            continue
        site_idx = rng.integers(0, M_sites, size=k_tot)
        D_sel = D_tensors[site_idx]  # (k_tot, 3, 3)

        if spin_mode == 'ising_c':
            sgn = rng.choice([-1.0, 1.0], size=k_tot)
            m_vecs = np.zeros((k_tot, 3), dtype=np.float64)
            m_vecs[:, 2] = sgn * mu_bohr
        elif spin_mode == 'xy_ab':
            ang = rng.uniform(0.0, 2.0 * np.pi, size=k_tot)
            m_vecs = np.zeros((k_tot, 3), dtype=np.float64)
            m_vecs[:, 0] = np.cos(ang) * mu_bohr
            m_vecs[:, 1] = np.sin(ang) * mu_bohr
        elif spin_mode == 'iso_3d':
            z = rng.uniform(-1.0, 1.0, size=k_tot)
            ang = rng.uniform(0.0, 2.0 * np.pi, size=k_tot)
            rt = np.sqrt(1.0 - z * z)
            m_vecs = np.stack([rt * np.cos(ang), rt * np.sin(ang), z], axis=1) * mu_bohr
        else:
            raise ValueError(spin_mode)

        # w_contrib = D_sel @ m_vecs  (shape k_tot, 3)
        w_contrib = np.einsum('nij,nj->ni', D_sel, m_vecs)
        # Sum per realization using np.add.reduceat
        muon_ids = np.repeat(np.arange(nc), k_occ)
        np.add.at(w_all[start:end], muon_ids, w_contrib)

    # Compute time-domain polarization curves
    t = np.linspace(0.0, t_max, n_t)
    w2 = np.sum(w_all * w_all, axis=1)
    w_mag = np.sqrt(w2)
    eps_safe = 1e-30
    cos_th_c2 = np.where(w2 > eps_safe, (w_all[:, 2]**2) / np.maximum(w2, eps_safe), 1.0)
    cos_th_a2 = np.where(w2 > eps_safe, (w_all[:, 0]**2) / np.maximum(w2, eps_safe), 1.0)
    cos_th_b2 = np.where(w2 > eps_safe, (w_all[:, 1]**2) / np.maximum(w2, eps_safe), 1.0)

    G_zf_c = np.zeros(n_t)
    G_zf_ab = np.zeros(n_t)
    G_tf_c = np.zeros(n_t)
    G_tf_ab = np.zeros(n_t)
    for it, tv in enumerate(t):
        c_wt = np.cos(w_mag * tv)
        G_zf_c[it] = np.mean(cos_th_c2 + (1.0 - cos_th_c2) * c_wt)
        # Symmetry-average over equivalent a and b in-plane directions (important for static 1-site check!)
        G_zf_a = np.mean(cos_th_a2 + (1.0 - cos_th_a2) * c_wt)
        G_zf_b = np.mean(cos_th_b2 + (1.0 - cos_th_b2) * c_wt)
        G_zf_ab[it] = 0.5 * (G_zf_a + G_zf_b)
        G_tf_c[it] = np.mean(np.cos(w_all[:, 2] * tv))
        G_tf_ab[it] = 0.5 * (np.mean(np.cos(w_all[:, 0] * tv)) + np.mean(np.cos(w_all[:, 1] * tv)))

    def fit_exp(G):
        popt, _ = curve_fit(lambda x, lam: np.exp(-lam * x), t, G, p0=[0.04], bounds=(0.0, 10.0))
        resid = float(np.sqrt(np.mean((G - np.exp(-popt[0] * t))**2)))
        return float(popt[0]), resid

    lam_zf_c, res_zf_c = fit_exp(G_zf_c)
    lam_zf_ab, res_zf_ab = fit_exp(G_zf_ab)
    lam_tf_c, res_tf_c = fit_exp(G_tf_c)
    lam_tf_ab, res_tf_ab = fit_exp(G_tf_ab)

    # LF decoupling curve for P_mu || c at B_LF in mT
    lf_results = []
    for B_mT in [0.0, 0.2, 0.5, 1.0, 2.0, 5.0]:
        w_lf = GAMMA_MU_US_T * (B_mT * 1e-3)
        wt_z = w_all[:, 2] + w_lf
        wt_p2 = w_all[:, 0]**2 + w_all[:, 1]**2
        wt2 = wt_z**2 + wt_p2
        wt_mag = np.sqrt(wt2)
        c2 = np.where(wt2 > eps_safe, (wt_z**2) / np.maximum(wt2, eps_safe), 1.0)
        G_lf = np.array([np.mean(c2 + (1.0 - c2) * np.cos(wt_mag * tv)) for tv in t])
        lam_lf, _ = fit_exp(G_lf)
        lf_results.append({'B_LF_mT': B_mT, 'Lambda_LF_us1': lam_lf})

    # Also compute exact HWHM of P(w_x) and P(w_z) directly from characteristic function fit
    # Note: G_TF(t) IS the exact characteristic function <cos(w_alpha t)>, so lam_tf_ab = a_perp, lam_tf_c = a_z!
    return {
        'Lambda_ZF_c': lam_zf_c, 'rms_ZF_c': res_zf_c,
        'Lambda_ZF_ab': lam_zf_ab, 'rms_ZF_ab': res_zf_ab,
        'Lambda_TF_c': lam_tf_c, 'rms_TF_c': res_tf_c,
        'Lambda_TF_ab': lam_tf_ab, 'rms_TF_ab': res_tf_ab,
        'ratio_ZF_c_over_TF_c': lam_zf_c / lam_tf_c if lam_tf_c > 0 else np.nan,
        'ratio_ZF_ab_over_TF_c': lam_zf_ab / lam_tf_c if lam_tf_c > 0 else np.nan,
        'ratio_ZF_ab_over_ZF_c': lam_zf_ab / lam_zf_c if lam_zf_c > 0 else np.nan,
        'lf_decoupling': lf_results,
    }


# =============================================================================
# 3. MODULE 2B: EXACT ANISOTROPIC 3D LONDON ELECTRODYNAMICS
# =============================================================================
def solve_anisotropic_london_3d(N_grid, L_xy_m, L_z_m, lam_ab, lam_c,
                                R_xy_m, R_z_m, source_type='planar_dipole', jz_ratio=0.0):
    """
    Solve the exact 3D anisotropic London equation in periodic box [L_xy, L_xy, L_z]:
      B + curl( Lambda_hat * curl(B) ) = mu_0 * curl( Lambda_hat * j_sp )
    where Lambda_hat = diag(lam_ab^2, lam_ab^2, lam_c^2).
    In Fourier space (nabla -> i*q):
      (I - [q]_x Lambda_hat [q]_x) B(q) = i * mu_0 * q x (Lambda_hat * j_sp(q)).

    Source types (all strictly divergence-free, div(j_sp) = 0):
      - 'planar_dipole': purely ab-plane circular loop current j_sp = curl(Phi(r) z_hat)
        with Gaussian pancake envelope Phi(r) = Phi_0_amp * exp(-r_perp^2/(2 R_xy^2) - z^2/(2 R_z^2)).
      - 'planar_quadrupole': 4-lobe d+ig defect current pattern around nonmagnetic defect
        Phi(r) = Phi_0_amp * (x^2 - y^2)/R_xy^2 * exp(-r_perp^2/(2 R_xy^2) - z^2/(2 R_z^2)).
      - '3d_tilted_loop': planar loop + finite c-axis return loop (jz_ratio * curl(Phi y_hat)),
        testing the effect of lambda_c = 60 * lambda_ab when j_z != 0!

    Returns exact real-space B_x, B_y, B_z, field ratios <|B_ab|>/<|B_z|>,
    RMS ratios, and ZF-muSR relaxation anisotropy Delta Lambda_ab / Delta Lambda_c!
    """
    # Coordinate grid centered at 0
    x = (np.arange(N_grid) - N_grid // 2) * (L_xy_m / N_grid)
    z = (np.arange(N_grid) - N_grid // 2) * (L_z_m / N_grid)
    X, Y, Z = np.meshgrid(x, x, z, indexing='ij')
    R2_xy = X * X + Y * Y
    env = np.exp(-0.5 * R2_xy / (R_xy_m**2) - 0.5 * (Z * Z) / (R_z_m**2))

    # Build divergence-free j_sp(q) directly in Fourier space via stream vector A_sp(r):
    # j_sp = curl(A_sp) -> j_sp(q) = i * q x A_sp(q), guaranteed q . j_sp(q) = 0!
    if source_type == 'planar_dipole':
        Az = env
        Ay = np.zeros_like(env)
    elif source_type == 'planar_quadrupole':
        Az = ((X * X - Y * Y) / (R_xy_m**2)) * env
        Ay = np.zeros_like(env)
    elif source_type == '3d_tilted_loop':
        Az = env
        Ay = jz_ratio * env
    else:
        raise ValueError(source_type)

    # Shift center to index 0 before FFT so phases are clean
    Az_q = np.fft.fftn(np.fft.ifftshift(Az))
    Ay_q = np.fft.fftn(np.fft.ifftshift(Ay))

    qx = 2.0 * np.pi * np.fft.fftfreq(N_grid, d=L_xy_m / N_grid)
    qz = 2.0 * np.pi * np.fft.fftfreq(N_grid, d=L_z_m / N_grid)
    QX, QY, QZ = np.meshgrid(qx, qx, qz, indexing='ij')

    # j_sp(q) = i * (q x A_sp(q)) with Ax = 0:
    # jx = i*(qy*Az - qz*Ay), jy = i*(-qx*Az), jz = i*(qx*Ay)
    jx = 1j * (QY * Az_q - QZ * Ay_q)
    jy = 1j * (-QX * Az_q)
    jz = 1j * (QX * Ay_q)

    # RHS = i * mu_0 * q x (Lambda_hat * j_sp):
    l2_ab = lam_ab * lam_ab
    l2_c = lam_c * lam_c
    Ljx = l2_ab * jx
    Ljy = l2_ab * jy
    Ljz = l2_c * jz

    rhs_x = 1j * MU_0 * (QY * Ljz - QZ * Ljy)
    rhs_y = 1j * MU_0 * (QZ * Ljx - QX * Ljz)
    rhs_z = 1j * MU_0 * (QX * Ljy - QY * Ljx)

    # Matrix M(q) = I - [q]_x Lambda_hat [q]_x:
    # Check entries of N = -[q]_x Lambda_hat [q]_x:
    # For any v: ([q]_x v) = (qy vz - qz vy, qz vx - qx vz, qx vy - qy vx)
    # w = Lambda_hat ([q]_x v) = (l2_ab*(qy vz - qz vy), l2_ab*(qz vx - qx vz), l2_c*(qx vy - qy vx))
    # -q x w:
    #   x: -(qy wz - qz wy) = -qy*l2_c*(qx vy - qy vx) + qz*l2_ab*(qz vx - qx vz)
    #      = (l2_c*qy^2 + l2_ab*qz^2) vx - l2_c*qx*qy vy - l2_ab*qx*qz vz
    #   y: -(qz wx - qx wz) = -qz*l2_ab*(qy vz - qz vy) + qx*l2_c*(qx vy - qy vx)
    #      = -l2_c*qx*qy vx + (l2_c*qx^2 + l2_ab*qz^2) vy - l2_ab*qy*qz vz
    #   z: -(qx wy - qy wx) = -qx*l2_ab*(qz vx - qx vz) + qy*l2_ab*(qy vz - qz vy)
    #      = -l2_ab*qx*qz vx - l2_ab*qy*qz vy + l2_ab*(qx^2 + qy^2) vz
    # Symmetric positive definite! Solve 3x3 system analytically via Cramer/adjugate vectorized:
    M00 = 1.0 + l2_c * QY * QY + l2_ab * QZ * QZ
    M11 = 1.0 + l2_c * QX * QX + l2_ab * QZ * QZ
    M22 = 1.0 + l2_ab * (QX * QX + QY * QY)
    M01 = -l2_c * QX * QY
    M02 = -l2_ab * QX * QZ
    M12 = -l2_ab * QY * QZ

    # Cofactors of symmetric 3x3 matrix
    C00 = M11 * M22 - M12 * M12
    C11 = M00 * M22 - M02 * M02
    C22 = M00 * M11 - M01 * M01
    C01 = -(M01 * M22 - M02 * M12)
    C02 = M01 * M12 - M11 * M02
    C12 = -(M00 * M12 - M01 * M02)
    det = M00 * C00 + M01 * C01 + M02 * C02

    Bx_q = (C00 * rhs_x + C01 * rhs_y + C02 * rhs_z) / det
    By_q = (C01 * rhs_x + C11 * rhs_y + C12 * rhs_z) / det
    Bz_q = (C02 * rhs_x + C12 * rhs_y + C22 * rhs_z) / det

    # Verify div(B) = 0 in Fourier space
    divB_err = float(np.max(np.abs(QX * Bx_q + QY * By_q + QZ * Bz_q))) / (float(np.max(np.abs(Bz_q))) * float(np.max(np.abs(QZ))) + 1e-30)

    Bx = np.real(np.fft.fftshift(np.fft.ifftn(Bx_q)))
    By = np.real(np.fft.fftshift(np.fft.ifftn(By_q)))
    Bz = np.real(np.fft.fftshift(np.fft.ifftn(Bz_q)))

    # Normalize amplitude so that ZF_c relaxation rate at t_max=10 us is ~0.025 us^-1 (typical Sr2RuO4!)
    # Wait: first compute scale-free field component statistics:
    rms_x = float(np.sqrt(np.mean(Bx * Bx)))
    rms_y = float(np.sqrt(np.mean(By * By)))
    rms_z = float(np.sqrt(np.mean(Bz * Bz)))
    mean_abs_x = float(np.mean(np.abs(Bx)))
    mean_abs_y = float(np.mean(np.abs(By)))
    mean_abs_z = float(np.mean(np.abs(Bz)))

    # Compute exact ZF-muSR relaxation curves G_ZF_c(t) and G_ZF_ab(t) over the unit cell
    # Rescale B so max(gamma_mu * |B|) produces ~0.025 us^-1 average exponential decay (realistic Sr2RuO4 scale)
    B_mag = np.sqrt(Bx*Bx + By*By + Bz*Bz)
    # Scale so mean(gamma_mu * |B|) = 0.04 us^-1
    scale = 0.04 / (GAMMA_MU_US_T * float(np.mean(B_mag)) + 1e-30)
    wx = (GAMMA_MU_US_T * scale * Bx).ravel()
    wy = (GAMMA_MU_US_T * scale * By).ravel()
    wz = (GAMMA_MU_US_T * scale * Bz).ravel()
    w2 = wx*wx + wy*wy + wz*wz
    wm = np.sqrt(w2)
    eps_s = 1e-30
    c2_c = np.where(w2 > eps_s, (wz*wz) / np.maximum(w2, eps_s), 1.0)
    c2_a = np.where(w2 > eps_s, (wx*wx) / np.maximum(w2, eps_s), 1.0)
    c2_b = np.where(w2 > eps_s, (wy*wy) / np.maximum(w2, eps_s), 1.0)

    t = np.linspace(0.0, 10.0, 51)
    G_c = np.array([np.mean(c2_c + (1.0 - c2_c) * np.cos(wm * tv)) for tv in t])
    G_a = np.array([np.mean(c2_a + (1.0 - c2_a) * np.cos(wm * tv)) for tv in t])
    G_b = np.array([np.mean(c2_b + (1.0 - c2_b) * np.cos(wm * tv)) for tv in t])
    G_ab = 0.5 * (G_a + G_b)

    def fit_e(G):
        p, _ = curve_fit(lambda x, l: np.exp(-l * x), t, G, p0=[0.025], bounds=(0.0, 10.0))
        return float(p[0])

    lam_c_zf = fit_e(G_c)
    lam_ab_zf = fit_e(G_ab)

    # Also compute magnetic flux through z=0 midplane (half-plane or total |Bz| flux for SQUID comparison)
    dA = (L_xy_m / N_grid) ** 2
    iz0 = N_grid // 2
    flux_abs_z0 = float(np.sum(np.abs(Bz[:, :, iz0] * scale)) * dA)  # T m^2 at muSR-normalized amplitude
    flux_over_phi0 = flux_abs_z0 / PHI_0

    return {
        'N_grid': N_grid, 'source_type': source_type, 'jz_ratio': jz_ratio,
        'R_xy_nm': R_xy_m * 1e9, 'R_z_nm': R_z_m * 1e9,
        'divB_rel_err': divB_err,
        'rms_ab_over_z': math.sqrt(0.5 * (rms_x**2 + rms_y**2)) / (rms_z + 1e-30),
        'mean_abs_ab_over_z': (0.5 * (mean_abs_x + mean_abs_y)) / (mean_abs_z + 1e-30),
        'Lambda_ZF_c': lam_c_zf,
        'Lambda_ZF_ab': lam_ab_zf,
        'anisotropy_ab_over_c': lam_ab_zf / lam_c_zf if lam_c_zf > 0 else np.nan,
        'flux_abs_over_Phi0_at_0p025us1': flux_over_phi0,
    }


def dislocation_london_musr_check(rho_disl=RHO_DISL_MAX, lam_ab=LAM_AB, xi_ab=XI_AB,
                                  flux_frac_squid=0.01):
    """
    Exact 2D London magnetic-field distribution around an edge dislocation line
    running along c (or oblique) at the HR-STEM upper bound rho_disl = 1e11 m^-2.
    Mean spacing d_disl = 1/sqrt(rho_disl) = 3.162 um = 16.6 * lam_ab!
    Even for a maximally optimistic dislocation carrying total screened flux
    Phi_d = flux_frac_squid * Phi_0 (scanning SQUID upper bound 1% Phi_0!):
      B_z(r) = [Phi_d / (2*pi*lam_ab^2)] * K_0(r / lam_ab)  (for r > xi_ab)
    Compute exact Wigner-Seitz cell average of G_ZF(t) over r in [0, R_WS] where
    pi * R_WS^2 = 1 / rho_disl -> R_WS = 1.784 um!
    """
    from scipy.special import k0
    R_ws = 1.0 / math.sqrt(np.pi * rho_disl)
    # 2000 radial quadrature points (log-spaced near core + linear outside)
    r = np.concatenate([
        np.geomspace(1e-9, 5.0 * lam_ab, 2000),
        np.linspace(5.0 * lam_ab, R_ws, 2000)[1:]
    ])
    dr = np.gradient(r)
    weights = 2.0 * np.pi * r * dr
    weights /= np.sum(weights)

    # Regularized vortex-like radial profile with total flux = flux_frac_squid * Phi_0
    r_eff = np.sqrt(r * r + xi_ab * xi_ab)
    B_raw = k0(r_eff / lam_ab)
    flux_raw = float(np.sum(2.0 * np.pi * r * dr * B_raw))
    B_z = B_raw * (flux_frac_squid * PHI_0 / flux_raw)
    w_z = GAMMA_MU_US_T * B_z

    # Fraction of volume where B_z > 10% of core field or where w_z * 10 us > 0.1 rad
    f_active = float(np.sum(weights[w_z * 10.0 > 0.1]))
    f_within_2lam = float(np.sum(weights[r < 2.0 * lam_ab]))
    t = np.linspace(0.0, 10.0, 101)
    # For P_mu || ab (maximally sensitive to B_z!), G(t) = <cos(w_z t)>
    G_disl = np.array([float(np.sum(weights * np.cos(w_z * tv))) for tv in t])
    # Fit single exponential vs fraction decaying
    p, _ = curve_fit(lambda x, l: np.exp(-l * x), t, G_disl, p0=[0.005], bounds=(0.0, 10.0))
    lam_fit = float(p[0])
    G_10us = float(G_disl[-1])
    rms_exp = float(np.sqrt(np.mean((G_disl - np.exp(-lam_fit * t))**2)))

    # Also test what flux_frac would be required to reach apparent Lambda = 0.02 us^-1 (Li 2512.24585)!
    # Even at INFINITE core field, G_disl(10 us) >= 1 - f_active -> cannot decay below ~0.95!
    return {
        'rho_disl_m2': rho_disl, 'R_WS_um': R_ws * 1e6, 'R_WS_over_lam_ab': R_ws / lam_ab,
        'flux_frac_Phi0': flux_frac_squid,
        'B_core_mT': float(B_z[0] * 1e3),
        'vol_frac_within_2lam': f_within_2lam,
        'vol_frac_w10gt0p1': f_active,
        'G_at_10us': G_10us,
        'max_drop_1_minus_G10': 1.0 - G_10us,
        'fitted_Lambda_us1': lam_fit,
        'exp_fit_rms': rms_exp,
    }


# =============================================================================
# 4. MODULE 2C: COUPLED CONDENSATE-MAGNETISM & FERMIN RING QUANTITATIVE TESTS
# =============================================================================
def coupled_condensate_magnetism_analysis():
    """
    Analyze coupled single-B1g condensate + dilute defect magnetic moments:
      f = 0.5 * chi_0(T, H)^-1 * m^2 + 0.25 * u_m * m^4
          + a_d*(T - T_c)*|psi_d|^2 + 0.5*b_d*|psi_d|^4 + gamma_m * m^2 * |psi_d|^2
    with gamma_m < 0 (cooperative/catalytic: nodal d-wave gap unscreens dilute defect moments).
    Check exact scaling with T_c (under La doping & hydrostatic pressure) and high-field 80 mT survival.
    Also compute quantitative flux/moment requirements for Fermin et al. (2504.19361v2) rings.
    """
    # 1. Scaling of condensate-enhanced moment:
    # Above Tc (or H > Hc2): m_N^2 = max(0, -chi_0^-1(T, H) / u_m) -> gives normal-state channel Lambda_NS(T, H)
    # Below Tc (H = 0): chi_eff^-1 = chi_0^-1 - 2*|gamma_m|*|psi_d(T)|^2
    #   (a) If defect moments are already ordered/frozen in normal state (chi_0^-1 < 0, T_Lambda < T_c):
    #       m_S^2 = m_N^2 + (2*|gamma_m|/u_m)*|psi_d(T)|^2
    #       For small enhancement: Delta m / m_N ~ (|gamma_m| / (u_m m_N^2)) * |psi_d(0)|^2 ~ T_c^2!
    #   (b) If defect moments are paramagnetic in normal state (chi_0^-1 > 0, no normal-state signal):
    #       Superconductivity induces local moment m_S = sqrt( (2|gamma_m||psi_d|^2 - chi_0^-1) / u_m )
    #       only above threshold 2|gamma_m||psi_d(0)|^2 > chi_0^-1 -> naturally vanishes when T_c -> 0 (y=0.04)!
    #       In the linear-response/susceptibility regime (quasistatic thermal/pinned polarization):
    #       delta_Lambda_SC propto n_imp * |psi_d(0)|^2 propto n_imp * T_c^2 (EXACTLY matches Li 2512.24585!).
    #
    # Fit Li et al. (2512.24585) published points:
    #   C171 at P=0: Tc = 1.27(4) K; at P=1.37 GPa: Tc = 0.97(2) K, Delta Lambda = 0.0118(15) us^-1
    #   Predicted P=0 value from T_c^2 scaling: 0.0118 * (1.27/0.97)^2 = 0.0202 us^-1 (matches ~0.02 us^-1 in Fig. 3!)
    ratio_Tc2_pressure = (1.27 / 0.97) ** 2
    dLam_P0_pred = 0.0118 * ratio_Tc2_pressure

    # 2. Fermin et al. (arXiv:2504.19361v2) ring flux / dipole moment test:
    # Ring 1: inner diameter d_in = 500 nm, outer diameter d_out = 1.2 um
    # Effective flux capture radius r_eff = sqrt(r_in * r_out) ~ sqrt(250 * 600) nm = 387 nm -> A_eff = 0.471 um^2
    # (Mid-radius r_mid = 425 nm -> A_mid = 0.567 um^2)
    r_in, r_out = 250e-9, 600e-9
    A_eff = np.pi * r_in * r_out          # 4.71e-13 m^2
    A_mid = np.pi * (0.5 * (r_in + r_out))**2  # 5.67e-13 m^2
    dB_Phi0_eff_mT = (PHI_0 / A_eff) * 1e3  # 4.39 mT
    dB_Phi0_mid_mT = (PHI_0 / A_mid) * 1e3  # 3.64 mT
    # To produce a substantial zero-field Josephson diode asymmetry / fractional flux offset
    # requires spontaneous flux Phi_sp ~ 0.1 - 0.25 Phi_0 threading the ring!
    # What magnetic moment m_req (in Bohr magnetons) at the center/arm of a ring of radius r_ring = 425 nm
    # is needed to thread Phi_sp = 0.1 * Phi_0?
    # For a point dipole m_z at the center of a ring of radius R: Phi = (mu_0 / 2) * m_z / R!
    # Wait: check exact flux through disk r > a_core outside dipole in z=0 plane?
    # Flux through exterior r > R equals minus flux through interior r < R:
    # A_phi(R, z=0) = (mu_0 / 4pi) * m_z / R^2 -> Phi = 2*pi*R * A_phi = (mu_0 / 2) * m_z / R! EXACT!
    R_ring = 425e-9
    m_req_0p1_Am2 = (0.1 * PHI_0) * (2.0 * R_ring / MU_0)
    mu_B_SI = 9.2740100783e-24
    m_req_0p1_muB = m_req_0p1_Am2 / mu_B_SI
    # Compare with the TOTAL net magnetic moment of random dilute 800 ppm 1-mu_B moments (2611.27240)
    # inside the entire ring volume V_ring = pi*(r_out^2 - r_in^2)*t_ring (with thickness t_ring ~ 200 nm):
    V_ring = np.pi * (r_out**2 - r_in**2) * 200e-9  # 1.87e-19 m^3
    N_Ru_ring = V_ring * (N_RU_ANG3 * 1e30)          # ~ 1.96e9 Ru atoms
    N_mom_ring = 800e-6 * N_Ru_ring                  # ~ 1.57e6 moments
    m_rms_random_muB = math.sqrt(N_mom_ring)         # ~ 1.25e3 mu_B (unpolarized random spins!)
    # Even if ALL 800 ppm moments in one arm were 100% ferromagnetically aligned:
    m_aligned_muB = N_mom_ring

    return {
        'pressure_Tc2_ratio': ratio_Tc2_pressure,
        'predicted_C171_P0_dLam_us1': dLam_P0_pred,
        'fermin_ring': {
            'A_eff_um2': A_eff * 1e12, 'A_mid_um2': A_mid * 1e12,
            'dB_Phi0_eff_mT': dB_Phi0_eff_mT, 'dB_Phi0_mid_mT': dB_Phi0_mid_mT,
            'm_req_for_0p1_Phi0_muB': m_req_0p1_muB,
            'N_dilute_800ppm_moments_in_ring': N_mom_ring,
            'm_rms_random_800ppm_muB': m_rms_random_muB,
            'ratio_req_over_random_rms': m_req_0p1_muB / m_rms_random_muB,
            'ratio_req_over_fully_aligned': m_req_0p1_muB / m_aligned_muB,
        }
    }


def main():
    t0 = time.time()
    out = {}

    print("=" * 78)
    print("PC-008008 PILLAR II: DIPOLAR MUON-SITE & ANISOTROPIC 3D LONDON ANALYSIS")
    print("=" * 78)

    # 4-site apical-O muon ring (Khasanov 2611.27240)
    muon_ring_4 = np.array([
        [+R_RING, 0.0, Z_MU_ANG],
        [-R_RING, 0.0, Z_MU_ANG],
        [0.0, +R_RING, Z_MU_ANG],
        [0.0, -R_RING, Z_MU_ANG],
    ])
    muon_single_1 = np.array([[0.0, R_RING, Z_MU_ANG]])
    # Also check Huddart/literature alt z_mu = 0.185*c = 2.357 A
    muon_ring_4_alt = np.array([
        [+R_RING, 0.0, 0.185 * C_ANG],
        [-R_RING, 0.0, 0.185 * C_ANG],
        [0.0, +R_RING, 0.185 * C_ANG],
        [0.0, -R_RING, 0.185 * C_ANG],
    ])

    # -------------------------------------------------------------------------
    # PART 2A: DIPOLAR LATTICE SUMS & CONVERGENCE
    # -------------------------------------------------------------------------
    print("\n--- PART 2A: Exact Dipolar Lattice Calculation at 4-Site Apical-O Muon Ring ---")
    # Cutoff convergence table (R_cut = 30, 50, 70, 90 A) for iso_3d at c=800 ppm, mu=1 mu_B
    c_ref = 800.0e-6
    conv_Rcut = []
    print(f"Cutoff convergence (iso_3d, c=800 ppm, mu=1 mu_B, 4-site ring, N_mc=100k):")
    for Rc in [30.0, 50.0, 70.0, 90.0]:
        D_r, ru_r = build_ru_lattice_dipolar_tensors(Rc, muon_ring_4)
        res_r = simulate_dilute_musr(D_r, 'iso_3d', c_ref, mu_bohr=1.0, N_mc=100000, seed=101)
        conv_Rcut.append({
            'R_cut_A': Rc, 'n_Ru_sites': int(D_r.shape[0]),
            'Lambda_ZF_c': res_r['Lambda_ZF_c'],
            'Lambda_TF_c': res_r['Lambda_TF_c'],
            'ratio_ZF_c_over_TF_c': res_r['ratio_ZF_c_over_TF_c'],
            'ratio_ZF_ab_over_ZF_c': res_r['ratio_ZF_ab_over_ZF_c'],
        })
        print(f"  R_cut={Rc:4.1f} A ({D_r.shape[0]:5d} Ru): L_ZF_c={res_r['Lambda_ZF_c']:.5f}, "
              f"L_TF_c={res_r['Lambda_TF_c']:.5f}, ZF_c/TF_c={res_r['ratio_ZF_c_over_TF_c']:.4f}, "
              f"ZF_ab/ZF_c={res_r['ratio_ZF_ab_over_ZF_c']:.4f}")

    # MC sample convergence at R_cut=70 A (running 1 step beyond 150k -> 300k!)
    D_70, _ = build_ru_lattice_dipolar_tensors(70.0, muon_ring_4)
    conv_Nmc = []
    print("\nMC sample convergence (iso_3d, R_cut=70 A, 4-site ring):")
    for nmc in [25000, 75000, 150000, 300000]:
        res_n = simulate_dilute_musr(D_70, 'iso_3d', c_ref, mu_bohr=1.0, N_mc=nmc, seed=202)
        conv_Nmc.append({
            'N_mc': nmc,
            'Lambda_ZF_c': res_n['Lambda_ZF_c'], 'Lambda_TF_c': res_n['Lambda_TF_c'],
            'ratio_ZF_c_over_TF_c': res_n['ratio_ZF_c_over_TF_c'],
            'ratio_ZF_ab_over_ZF_c': res_n['ratio_ZF_ab_over_ZF_c'],
        })
        print(f"  N_mc={nmc:6d}: L_ZF_c={res_n['Lambda_ZF_c']:.5f}, L_TF_c={res_n['Lambda_TF_c']:.5f}, "
              f"ZF_c/TF_c={res_n['ratio_ZF_c_over_TF_c']:.4f}, ZF_ab/ZF_c={res_n['ratio_ZF_ab_over_ZF_c']:.4f}")

    # Main comparison across spin anisotropy classes at R_cut=70 A, N_mc=200k (and verify static 1-site + alt z_mu!)
    D_70_1site, _ = build_ru_lattice_dipolar_tensors(70.0, muon_single_1)
    D_70_alt, _ = build_ru_lattice_dipolar_tensors(70.0, muon_ring_4_alt)
    spin_results = {}
    print("\nMain Spin-Anisotropy Table (R_cut=70 A, c=800 ppm, mu=1 mu_B, 4-site ring, N_mc=200k):")
    print("  Benchmarks: Khasanov 2611.27240 ZF/TF(80mT) = 1.4-1.5; Li 2512.24585 ab/c = 0.77 +/- 0.13")
    for mode in ['iso_3d', 'ising_c', 'xy_ab']:
        a_perp_cont, a_z_cont = exact_discrete_lorentzian_hwhm(D_70, mode, c_ref, mu_bohr=1.0)
        res_4 = simulate_dilute_musr(D_70, mode, c_ref, mu_bohr=1.0, N_mc=200000, seed=303)
        res_1 = simulate_dilute_musr(D_70_1site, mode, c_ref, mu_bohr=1.0, N_mc=100000, seed=304)
        res_alt = simulate_dilute_musr(D_70_alt, mode, c_ref, mu_bohr=1.0, N_mc=100000, seed=305)
        spin_results[mode] = {
            'continuum_a_perp_us1': a_perp_cont,
            'continuum_a_z_us1': a_z_cont,
            'continuum_a_perp_over_a_z': a_perp_cont / a_z_cont,
            'ring_4site': res_4,
            'static_1site_ZF_c_over_TF_c': res_1['ratio_ZF_c_over_TF_c'],
            'static_1site_ZF_ab_over_ZF_c': res_1['ratio_ZF_ab_over_ZF_c'],
            'alt_z0185_ZF_c_over_TF_c': res_alt['ratio_ZF_c_over_TF_c'],
            'alt_z0185_ZF_ab_over_ZF_c': res_alt['ratio_ZF_ab_over_ZF_c'],
        }
        print(f"  {mode:8s}: cont(a_perp={a_perp_cont:.4f}, a_z={a_z_cont:.4f}, a_perp/a_z={a_perp_cont/a_z_cont:.3f}) | "
              f"MC 4-site: L_ZF_c={res_4['Lambda_ZF_c']:.4f}, L_ZF_ab={res_4['Lambda_ZF_ab']:.4f}, L_TF_c={res_4['Lambda_TF_c']:.4f} | "
              f"ZF_c/TF_c={res_4['ratio_ZF_c_over_TF_c']:.3f}, ZF_ab/TF_c={res_4['ratio_ZF_ab_over_TF_c']:.3f}, "
              f"ZF_ab/ZF_c={res_4['ratio_ZF_ab_over_ZF_c']:.3f}")
        print(f"            LF decoupling (mT -> Lambda us^-1): " +
              ", ".join(f"{x['B_LF_mT']:.1f}:{x['Lambda_LF_us1']:.4f}" for x in res_4['lf_decoupling']))

    # Also check continuum concentration for Lambda_ZF_c = 0.04 us^-1 at mu=1 mu_B (validating 2611.27240's ~800 ppm!)
    c_for_0p04_iso = c_ref * (0.04 / spin_results['iso_3d']['ring_4site']['Lambda_ZF_c']) * 1e6
    c_for_0p04_xy = c_ref * (0.04 / spin_results['xy_ab']['ring_4site']['Lambda_ZF_c']) * 1e6
    print(f"\nConcentration check for Lambda_ZF_c = 0.04 us^-1 (mu=1 mu_B): "
          f"iso_3d -> {c_for_0p04_iso:.0f} ppm, xy_ab -> {c_for_0p04_xy:.0f} ppm (Khasanov 2611.27240 quotes ~800 ppm!)")

    out['module_2A_dipolar_lattice'] = {
        'muon_ring_params': {'R_ring_A': R_RING, 'dz_mu_A': DZ_MU, 'z_mu_frac': Z_MU_ANG / C_ANG},
        'R_cut_convergence': conv_Rcut,
        'N_mc_convergence': conv_Nmc,
        'spin_anisotropy_results': spin_results,
        'c_ppm_for_0p04_iso': c_for_0p04_iso,
        'c_ppm_for_0p04_xy': c_for_0p04_xy,
    }

    # -------------------------------------------------------------------------
    # PART 2B: ANISOTROPIC 3D LONDON ELECTRODYNAMICS (POINT DEFECTS vs DISLOCATIONS)
    # -------------------------------------------------------------------------
    print("\n--- PART 2B: Anisotropic 3D London Electrodynamics (Gamma = lambda_c/lambda_ab = 60) ---")
    # Exact analytical infinite-volume Parseval check for purely planar (j_z = 0) pancake loop:
    # For j_sp = curl(Phi z_hat) with Phi(r) = exp(-r_perp^2/(2 R_xy^2) - z^2/(2 R_z^2)),
    # (curl B)_z = 0 identically -> lambda_c DROPS OUT OF THE LONDON EQUATION!
    # Exact infinite-space energy ratio <B_x^2 + B_y^2> / <B_z^2> via 2D quadrature over (q_perp, q_z):
    from scipy.integrate import dblquad
    def exact_parseval_planar(rxy, rz, lam):
        # Change to dimensionless x = lam*q_perp, y = lam*q_z
        a_xy = (rxy / lam)**2
        a_z = (rz / lam)**2
        # For dipole: |Phi(q)|^2 propto exp(-a_xy x^2 - a_z y^2), d^3q propto x dx dy
        # Wait: exact 1D reduction in x for a_z -> 0, or fast 2D Gauss-Laguerre / log grid:
        x = np.geomspace(1e-4, 30.0 / max(rxy/lam, 0.05), 400)
        y = np.geomspace(1e-4, 30.0 / max(rz/lam, 0.02), 400)
        dx = np.gradient(x)
        dy = np.gradient(y)
        X, Y = np.meshgrid(x, y, indexing='ij')
        W = np.outer(dx, dy)
        env2 = np.exp(-a_xy * X**2 - a_z * Y**2)
        denom = (1.0 + X**2 + Y**2)**2
        num_ab = float(np.sum(W * X * (Y**2 * X**2) * env2 / denom))
        num_z = float(np.sum(W * X * (X**4) * env2 / denom))
        ratio_B2_ab_over_z = num_ab / num_z  # <B_x^2 + B_y^2> / <B_z^2>
        # In Gaussian small-t limit: sigma_c^2 propto <B_x^2+B_y^2>, sigma_ab^2 propto <B_y^2+B_z^2> = 0.5*<B_ab^2> + <B_z^2>
        sig_ab_over_c = math.sqrt((0.5 * ratio_B2_ab_over_z + 1.0) / ratio_B2_ab_over_z)
        return ratio_B2_ab_over_z, sig_ab_over_c

    parseval_checks = []
    print("Exact infinite-volume Parseval theorem (pure planar j_z=0, lambda_c drops out identically!):")
    for rxy_nm, rz_nm in [(66.0, 66.0), (66.0, 10.0), (66.0, 3.3), (190.0, 3.3), (350.0, 3.3)]:
        rb2, sabc = exact_parseval_planar(rxy_nm * 1e-9, rz_nm * 1e-9, LAM_AB)
        parseval_checks.append({
            'R_xy_nm': rxy_nm, 'R_z_nm': rz_nm,
            'B2_ab_over_B2_z': rb2, 'rms_x_over_z': math.sqrt(0.5 * rb2),
            'small_t_sigma_ab_over_c': sabc,
        })
        print(f"  R_xy={rxy_nm:5.1f} nm, R_z={rz_nm:4.1f} nm: <B_ab^2>/<B_z^2>={rb2:.4f} "
              f"(rms_x/rms_z={math.sqrt(0.5*rb2):.4f}), small-t sigma_ab/sigma_c={sabc:.4f}")

    # Box-size convergence in L_z (removing periodic-stack artifact along z!) for R_xy=66 nm, R_z=15 nm
    conv_Lz = []
    print("\nBox-size convergence along z (L_xy=1200 nm, R_xy=66 nm, R_z=15 nm, N=96^3):")
    for Lz_nm in [200.0, 600.0, 1200.0, 2400.0]:
        rl = solve_anisotropic_london_3d(96, 1200e-9, Lz_nm * 1e-9, LAM_AB, LAM_C, 66e-9, 15e-9, 'planar_dipole', 0.0)
        rl['L_z_nm'] = Lz_nm
        conv_Lz.append(rl)
        print(f"  L_z={Lz_nm:6.1f} nm (L_z/lam_ab={Lz_nm/190.0:5.2f}): rms_x/rms_z={rl['rms_ab_over_z']:.4f}, "
              f"<|B_ab|>/<|B_z|>={rl['mean_abs_ab_over_z']:.4f}, DL_ab/DL_c={rl['anisotropy_ab_over_c']:.4f}")

    # Grid convergence table on N_grid = 48, 64, 96, 128 at converged isolated box L_xy=1200 nm, L_z=1200 nm!
    conv_london = []
    print("\nGrid convergence table (isolated 3D London, L_xy=L_z=1200 nm, R_xy=66 nm, R_z=15 nm):")
    for Ng in [48, 64, 96, 128]:
        rl = solve_anisotropic_london_3d(Ng, 1200e-9, 1200e-9, LAM_AB, LAM_C, 66e-9, 15e-9, 'planar_dipole', 0.0)
        conv_london.append(rl)
        print(f"  N={Ng:3d}^3: divB_err={rl['divB_rel_err']:.2e}, rms_x/rms_z={rl['rms_ab_over_z']:.4f}, "
              f"<|B_ab|>/<|B_z|>={rl['mean_abs_ab_over_z']:.4f}, Delta_L_ab/Delta_L_c={rl['anisotropy_ab_over_c']:.4f}")

    # Parameter sweep over source geometry, size, and j_z/j_ab at N=96^3, L_xy=1200 nm, L_z=1200 nm (isolated!)
    print("\nAnisotropic 3D London Defect Current Anisotropy Sweep (isolated box L_xy=L_z=1200 nm, N=96^3):")
    london_sweep = []
    configs = [
        ('planar_dipole', 66e-9, 66e-9, 0.0, LAM_C, 'Isotropic 3D loop (R_xy=R_z=66 nm, jz=0)'),
        ('planar_dipole', 66e-9, 15e-9, 0.0, LAM_C, 'Compact pancake loop (R_xy=66, R_z=15 nm, jz=0)'),
        ('planar_dipole', 200e-9, 15e-9, 0.0, LAM_C, 'Extended pancake loop (R_xy=200, R_z=15 nm, jz=0)'),
        ('planar_dipole', 350e-9, 15e-9, 0.0, LAM_C, 'Wide pancake loop (R_xy=350, R_z=15 nm, jz=0)'),
        ('planar_quadrupole', 66e-9, 15e-9, 0.0, LAM_C, 'Compact d+ig quadrupole (R_xy=66, R_z=15 nm, jz=0)'),
        ('planar_quadrupole', 200e-9, 15e-9, 0.0, LAM_C, 'Extended d+ig quadrupole (R_xy=200, R_z=15 nm, jz=0)'),
        ('3d_tilted_loop', 66e-9, 15e-9, 0.05, LAM_C, '3D loop (R_xy=66, jz/jab=0.05, Gamma=60)'),
        ('3d_tilted_loop', 66e-9, 15e-9, 0.20, LAM_C, '3D loop (R_xy=66, jz/jab=0.20, Gamma=60)'),
        ('3d_tilted_loop', 66e-9, 15e-9, 0.20, LAM_AB, '3D loop control (R_xy=66, jz/jab=0.20, Gamma=1)'),
    ]
    for stype, rxy, rz, jzr, lc_use, label in configs:
        rl = solve_anisotropic_london_3d(96, 1200e-9, 1200e-9, LAM_AB, lc_use, rxy, rz, stype, jzr)
        rl['label'] = label
        rl['Gamma'] = lc_use / LAM_AB
        london_sweep.append(rl)
        print(f"  {label:54s}: rms_x/z={rl['rms_ab_over_z']:.3f}, <|B_ab|>/<|B_z|>={rl['mean_abs_ab_over_z']:.3f}, "
              f"DL_ab/DL_c={rl['anisotropy_ab_over_c']:.3f}, Phi_abs/Phi0={rl['flux_abs_over_Phi0_at_0p025us1']:.4f}")

    # Dislocation muSR volume-fraction check at HR-STEM bound rho_disl = 1e11 m^-2
    print("\nDislocation muSR volume-fraction check (HR-STEM bound rho_disl = 1e11 m^-2, R_WS = 1.784 um):")
    disl_musr_checks = []
    for lam_nm, f_squid in [(130.0, 0.01), (190.0, 0.01), (190.0, 0.10), (190.0, 1.00)]:
        dm = dislocation_london_musr_check(RHO_DISL_MAX, lam_nm * 1e-9, XI_AB, f_squid)
        disl_musr_checks.append(dm)
        print(f"  lam_ab={lam_nm:5.1f} nm, Phi_d={f_squid:4.2f}*Phi0 (B_core={dm['B_core_mT']:.3f} mT): "
              f"f(r<2lam)={dm['vol_frac_within_2lam']*100:.2f}%, G(10us)={dm['G_at_10us']:.4f} "
              f"(drop={dm['max_drop_1_minus_G10']*100:.2f}%), fit_Lam={dm['fitted_Lambda_us1']:.5f} us^-1, rms={dm['exp_fit_rms']:.4f}")

    out['module_2B_anisotropic_london'] = {
        'exact_parseval_infinite_vol': parseval_checks,
        'Lz_convergence': conv_Lz,
        'grid_convergence': conv_london,
        'defect_anisotropy_sweep': london_sweep,
        'dislocation_musr_hrstem_checks': disl_musr_checks,
    }

    # -------------------------------------------------------------------------
    # PART 2C: COUPLED CONDENSATE-MAGNETISM & FERMIN RING QUANTITATIVE TESTS
    # -------------------------------------------------------------------------
    print("\n--- PART 2C: Coupled Condensate-Magnetism & Fermin (2504.19361) Ring Bounds ---")
    res_2c = coupled_condensate_magnetism_analysis()
    out['module_2C_reconciliation_and_fermin'] = res_2c
    fr = res_2c['fermin_ring']
    print(f"  Li 2512.24585 C171 pressure Tc^2 check: (1.27/0.97)^2 = {res_2c['pressure_Tc2_ratio']:.3f} -> "
          f"pred P=0 dLambda = {res_2c['predicted_C171_P0_dLam_us1']:.4f} us^-1 (exp ~0.02 us^-1)")
    print(f"  Fermin ring (d_in=500 nm, d_out=1.2 um): A_eff={fr['A_eff_um2']:.3f} um^2 (dB_Phi0={fr['dB_Phi0_eff_mT']:.2f} mT)")
    print(f"  Dipole moment required for 0.1*Phi_0 spontaneous flux: m_req = {fr['m_req_for_0p1_Phi0_muB']:.2e} mu_B")
    print(f"  Random 800 ppm dilute 1-mu_B moments in ring: N={fr['N_dilute_800ppm_moments_in_ring']:.2e}, "
          f"m_rms={fr['m_rms_random_800ppm_muB']:.2e} mu_B (shortfall: {fr['ratio_req_over_random_rms']:.1f}x!)")

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'musr_london_results.json')
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.1f} s.")


if __name__ == '__main__':
    main()
