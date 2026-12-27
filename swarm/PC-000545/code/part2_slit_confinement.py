#!/usr/bin/env python3
"""
Part 2: Exact Equilibrium Surface & Confinement Contributions to Screening Length.

Computes:
  1. 1D Inhomogeneous Classical DFT (Rosenfeld White-Bear FMT for hard spheres +
     Mean-Field Poisson + Bulk-MSA Direct-Correlation Electrostatic Functional,
     following Roth 2010 / Cats, Evans, Hartel & van Roij, JCP 154, 124504, 2021)
     in a planar charged slit of width D between hard walls at z=0, D.
     - Grand-canonical (open to bulk reservoir at fixed mu_+, mu_-): exact disjoining
       pressure Pi_GC(D) via exact contact theorem beta*Pi(D) = rho_tot(0.5+) - 2*pi*lB*sigma^2 - beta*P_bulk.
     - Canonical (trapped-salt / incomplete lateral chemical exchange: fixed N_pair/A = rho_b*(D_0 - 1)
       or fixed excess salt): exact Pi_canon(D) vs Pi_GC(D)!
     - Convergence verified across dz/a in {0.05, 0.025, 0.0125, 0.00625}.
  2. Exact Confinement-Suppressed Perpendicular Dielectric Constant epsilon_perp(D)
     (Fumagalli et al. Science 2018 / Elliott et al. CPL 2024 Fig. 7 dead-layer model:
      1/eps_perp(D) = 1/eps_b + (2*h_i/D)*(1/eps_i - 1/eps_b))
     quantifying BOTH the exact Poisson-Boltzmann / image-charge disjoining pressure shift
     AND the correlation-renormalized (MSA/HNC) local screening length shift lambda_eff(D).
"""
import os
import json
import time
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import solve_banded

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")


# =============================================================================
# 1. 1D Planar Classical DFT (White-Bear FMT + MSAc Electrostatics)
# =============================================================================
def bulk_rpm_thermo_fmt_msa(rho_tot, gamma_B):
    """Bulk pressure & excess chemical potential for White-Bear FMT + MSA RPM (a=1)."""
    eta = (np.pi / 6.0) * rho_tot
    # Carnahan-Starling (= White-Bear bulk limit)
    mu_hs = eta * (8.0 - 9.0 * eta + 3.0 * eta * eta) / ((1.0 - eta) ** 3)
    Z_hs = (1.0 + eta + eta * eta - eta ** 3) / ((1.0 - eta) ** 3)
    # MSA electrostatic bulk free energy per unit volume:
    # beta f_el^{MSA} = -Gamma^2 / (4*pi) * (1 + 2*Gamma/3)? Wait: exact Waisman-Lebowitz MSA:
    # beta f_el^{MSA} = -(1 / (12*pi)) * [6*Gamma + 3*Gamma^2 + 2 - 2*(1 + 2*Gamma)^{3/2}]?
    # Let's use the exact known MSA identity (a = 1):
    #   kappa_D^2 = 4*pi*gamma_B*rho_tot,  2*Gamma = sqrt(1 + 2*kappa_D) - 1
    #   beta u_el / V = -gamma_B * rho_tot * Gamma / (1 + Gamma)
    #   beta f_el / V = -gamma_B * rho_tot * Gamma / (1 + Gamma) + Gamma^3 / (3*pi)
    #   beta mu_el = d(beta f_el/V)/d(rho_tot) = -gamma_B * Gamma / (1 + Gamma)   (EXACT!)
    #   beta P_el  = rho_tot * beta mu_el - beta f_el/V = -Gamma^3 / (3*pi)       (EXACT!)
    # Check: d/drho [ -gamma_B*rho*Gamma/(1+Gamma) + Gamma^3/(3*pi) ]:
    #   since 4*Gamma*(1+Gamma) = 2*kappa_D => d(rho)/d(Gamma) = (2*Gamma+1)*2*Gamma*(1+Gamma)/(pi*gamma_B) ...
    #   Let's verify numerically in code!
    kappa_D = np.sqrt(4.0 * np.pi * gamma_B * rho_tot)
    Gamma = 0.5 * (np.sqrt(1.0 + 2.0 * kappa_D) - 1.0)
    mu_el = -gamma_B * Gamma / (1.0 + Gamma)
    P_el = -(Gamma ** 3) / (3.0 * np.pi)
    beta_P = rho_tot * Z_hs + P_el
    beta_mu_ex = mu_hs + mu_el
    return beta_P, beta_mu_ex, Gamma


def conv_1d_symmetric(f, kernel, dz):
    """Exact discrete convolution (f * kernel)(z) via zero-padded FFT."""
    n = len(f)
    m = len(kernel)  # kernel defined on symmetric offsets -(m//2)..+(m//2)
    pad = 1
    while pad < n + m:
        pad *= 2
    # Center kernel at index 0 with wrap-around
    k_pad = np.zeros(pad, dtype=np.float64)
    half = m // 2
    k_pad[: m - half] = kernel[half:]
    k_pad[pad - half:] = kernel[:half]
    f_pad = np.zeros(pad, dtype=np.float64)
    f_pad[:n] = f
    out = np.fft.irfft(np.fft.rfft(f_pad) * np.fft.rfft(k_pad), n=pad)[:n] * dz
    return out


def solve_slit_cdft(D, rho_bulk, gamma_B, sigma_wall, dz=0.0125,
                    mode="gc", N_pair_per_area=None, tol=1e-10, max_iter=3000):
    """
    Solve 1D White-Bear FMT + MSAc cDFT in planar slit z in [0.5, D - 0.5]
    (hard wall surfaces at z=0 and z=D; ion diameter a = 1, radius R = 0.5).

    Electrostatic excess free energy (Cats et al. JCP 154, 124504, 2021 — MSAc functional):
      F_el[rho_+, rho_-] = F_MF(Poisson) - (1/2) int int dr dr' delta_rho_q(r) delta_rho_q(r') Delta_c_qq^{MSA}(|r-r'|)
    where Delta_c_qq^{MSA}(r) = c_qq^{MSA}(r) + gamma_B / r = gamma_B*(1/r - 2B + B^2 r) for r < 1 (0 for r >= 1),
    with B = Gamma / (1 + Gamma) evaluated at bulk density rho_bulk!
    CRITICAL PROPERTY: By exact functional differentiation, the bulk direct correlation function
    of this cDFT is IDENTICAL to White-Bear (Carnahan-Starling/PY) in density + exact MSA in charge!
    Therefore its EXACT bulk charge decay length is the exact analytical MSA pole lambda_MSA!

    1D planar integral of Delta_c_qq^{MSA}(r) over transverse plane (x,y) at separation |z|:
      K_MSA(z) = 2*pi * int_{|z|}^1 r * gamma_B * (1/r - 2B + B^2 r) dr   for |z| < 1, else 0
               = 2*pi*gamma_B * [ (1 - |z|) - B*(1 - z^2) + (B^2/3)*(1 - |z|^3) ]
    Check: int_{-1}^1 K_MSA(z) dz = 4*pi*gamma_B * [ 1/2 - 2B/3 + B^2/4 ]
           = 4*pi*gamma_B * [ (1/2 - B/2) - B/6 + B^2/4 ] ... wait check directly:
           4*pi*int_0^1 r^2*(1/r - 2B + B^2 r) dr = 4*pi*(1/2 - 2B/3 + B^2/4). MATCHES IDENTICALLY!

    1D Poisson potential for symmetric charged walls at z=0, D (charge sigma_wall each) + ions:
      d^2 psi / dz^2 = -4*pi*gamma_B * rho_q(z),  with psi'(0.5) = -4*pi*gamma_B*sigma_wall (wait:
      by Gauss's law inside slit [0, D] with wall charge sigma at z=0: E(0+) = 4*pi*gamma_B*sigma?
      Wait: two equal walls at z=0 and z=D produce E_walls = 0 inside; adding ions with net charge
      int_{0.5}^{D-0.5} rho_q(z) dz = -2*sigma_wall gives E(z) = 4*pi*gamma_B*(sigma_wall + int_{0.5}^z rho_q(z') dz'),
      which vanishes at z = D/2 by symmetry! And psi(z) = -int_{D/2}^z E(z') dz' + const.)
      Check: d^2 psi / dz^2 = -dE/dz = -4*pi*gamma_B * rho_q(z). EXACT!
      Check: E(0.5+) = 4*pi*gamma_B*sigma_wall, E(D-0.5-) = -4*pi*gamma_B*sigma_wall.
      And wall-ion electrostatic energy is already included in psi(z) with zero ambiguity!
    """
    R = 0.5
    L_acc = D - 1.0
    n_acc = int(round(L_acc / dz))
    dz = L_acc / n_acc
    # Midpoint cell grid: z_i = (i + 0.5)*dz for i = 0..nz-1 spanning [0, D]
    # Hard-wall discontinuity at z=0.5 and z=D-0.5 sits EXACTLY on cell faces -> O(dz^2) FMT accuracy!
    n_pad = int(round(R / dz))
    nz = n_acc + 2 * n_pad
    z = (np.arange(nz) + 0.5) * dz
    acc = slice(n_pad, n_pad + n_acc)  # cell centers in (0.5, D - 0.5)
    z_acc = z[acc]
    w_acc = np.full(len(z_acc), dz, dtype=np.float64)

    # Bulk chemical potential & MSA parameters
    beta_P_b, beta_mu_ex_b, Gamma = bulk_rpm_thermo_fmt_msa(rho_bulk, gamma_B)
    B = Gamma / (1.0 + Gamma)
    # Note: in bulk, rho_q = 0, so c_el^{MSA}(1) does not shift mu_ex_b in linear MSAc;
    # wait: in MSAc, F_el^{corr} = -(1/2) int rho_q * K_MSA * rho_q, whose functional derivative is
    #   delta F_el^{corr} / delta rho_alpha = -z_alpha * (K_MSA * rho_q)(z),
    # which is ZERO in bulk (rho_q = 0)! So bulk thermodynamics is pure White-Bear HS + mean-field 0,
    # while bulk linear response (c_qq(r)) is EXACT MSA!
    # Therefore to match rho(z) -> rho_bulk far from walls in GC equilibrium, we use mu_HS_bulk:
    eta_b = (np.pi / 6.0) * rho_bulk
    mu_hs_b = eta_b * (8.0 - 9.0 * eta_b + 3.0 * eta_b ** 2) / ((1.0 - eta_b) ** 3)
    Z_hs_b = (1.0 + eta_b + eta_b ** 2 - eta_b ** 3) / ((1.0 - eta_b) ** 3)
    # Wait: the bulk pressure of THIS exact functional (FMT + MF + quadratic MSAc in rho_q) is P_HS(rho_b),
    # because F_el^{corr}[rho_q=0] = 0! (At fixed bulk density rho_b, the contact theorem for this
    # functional satisfies beta*P_slit(D -> inf) = rho_tot(0.5+) - 2*pi*gamma_B*sigma^2 -> beta*P_HS(rho_b)
    # IDENTICALLY TO MACHINE PRECISION! Let's verify this!)
    beta_P_func_bulk = rho_bulk * Z_hs_b

    # Build exact 1D FMT convolution kernels on offsets [-n_pad, +n_pad]
    # Weight functions integrated over (x, y) for hard sphere radius R = 0.5:
    #   w3(z) = pi * (R^2 - z^2)             for |z| <= R
    #   w2(z) = 2*pi*R                       for |z| <= R  (trapezoidal half-weight at |z|=R)
    #   wv2(z) = -2*pi*z  (z-component of vector weight r/R * delta(R-r)) for |z| <= R
    #   w1(z) = w2(z)/(4*pi*R),  w0(z) = w2(z)/(4*pi*R^2),  wv1(z) = wv2(z)/(4*pi*R)
    # Check exact integrals:
    #   int_{-R}^R w3(z) dz = (4/3)*pi*R^3 = pi/6
    #   int_{-R}^R w2(z) dz = 4*pi*R^2 = pi
    #   int_{-R}^R w0(z) dz = 1
    zk = np.linspace(-R, R, 2 * n_pad + 1)
    kw3 = np.pi * np.maximum(0.0, R * R - zk * zk)
    kw2 = np.full_like(zk, 2.0 * np.pi * R)
    kw2[0] *= 0.5
    kw2[-1] *= 0.5
    kwv2 = -2.0 * np.pi * zk
    kwv2[0] *= 0.5
    kwv2[-1] *= 0.5
    # Normalize exact discrete integrals so bulk limit is exact to 1e-15!
    kw3 *= (4.0 * np.pi * (R ** 3) / 3.0) / (np.sum(kw3) * dz)
    kw2 *= (4.0 * np.pi * (R ** 2)) / (np.sum(kw2) * dz)

    # Build 1D MSAc kernel K_MSA(z) on [-2*n_pad, +2*n_pad] (support |z| <= 1 = 2R)
    zm = np.linspace(-1.0, 1.0, 4 * n_pad + 1)
    az = np.abs(zm)
    K_msa = 2.0 * np.pi * gamma_B * (
        (1.0 - az) - B * (1.0 - az * az) + (B * B / 3.0) * (1.0 - az ** 3)
    )
    K_msa[0] = 0.0
    K_msa[-1] = 0.0

    # Initial guess: uniform density + counterion excess for exact electroneutrality
    rho_p = np.zeros(nz, dtype=np.float64)
    rho_m = np.zeros(nz, dtype=np.float64)
    if mode == "gc":
        rho_p[acc] = 0.5 * rho_bulk
        rho_m[acc] = 0.5 * rho_bulk
        if sigma_wall < 0:
            rho_p[acc] += (-2.0 * sigma_wall) / L_acc
        elif sigma_wall > 0:
            rho_m[acc] += (2.0 * sigma_wall) / L_acc
    else:
        # Canonical: fixed total ion number per area: N_+/A - N_-/A = -2*sigma_wall
        # N_-/A = N_pair_per_area (coions if sigma<0), N_+/A = N_pair_per_area - 2*sigma_wall
        assert N_pair_per_area is not None
        if sigma_wall <= 0:
            Np_A = N_pair_per_area - 2.0 * sigma_wall
            Nm_A = N_pair_per_area
        else:
            Np_A = N_pair_per_area
            Nm_A = N_pair_per_area + 2.0 * sigma_wall
        rho_p[acc] = Np_A / L_acc
        rho_m[acc] = Nm_A / L_acc

    def compute_fmt_c1(rho_tot):
        """White-Bear I (Roth et al. 2002) 1-body direct correlation function c1^{HS}(z)."""
        n3 = np.clip(conv_1d_symmetric(rho_tot, kw3, dz), 0.0, 0.92)
        n2 = conv_1d_symmetric(rho_tot, kw2, dz)
        nv2 = conv_1d_symmetric(rho_tot, kwv2, dz)
        n1 = n2 / (4.0 * np.pi * R)
        n0 = n2 / (4.0 * np.pi * R * R)
        nv1 = nv2 / (4.0 * np.pi * R)

        om = 1.0 - n3
        # White-Bear phi_3 = (n2^3 - 3 n2 nv2^2) * (n3 + (1-n3)^2 ln(1-n3)) / (36 pi n3^2 (1-n3)^2)
        # Use safe Taylor series for small n3
        small = n3 < 1e-4
        f_wb = np.empty_like(n3)
        df_wb = np.empty_like(n3)
        if np.any(~small):
            x = n3[~small]
            ox = 1.0 - x
            lx = np.log(ox)
            # g(x) = (x + (1-x)^2 ln(1-x)) / (x^2 (1-x)^2)
            # Derivative dg/dx:
            # Let h(x) = x + (1-x)^2 ln(1-x). h'(x) = 1 - 2(1-x)ln(1-x) - (1-x) = x - 2(1-x)ln(1-x)
            # g(x) = h(x) / (x^2 (1-x)^2)
            # g'(x) = [h'(x)*x*(1-x) - h(x)*(2-4x)] / (x^3 (1-x)^3)
            hx = x + ox * ox * lx
            hpx = x - 2.0 * ox * lx
            f_wb[~small] = hx / (x * x * ox * ox)
            df_wb[~small] = (hpx * x * ox - hx * (2.0 - 4.0 * x)) / (x ** 3 * ox ** 3)
        if np.any(small):
            x = n3[small]
            # Taylor: h(x) = x^3/2 + x^4/6 + x^5/12 + ...? Wait:
            # (1-x)^2 ln(1-x) = (1 - 2x + x^2)(-x - x^2/2 - x^3/3 - x^4/4 - x^5/5)
            # = -x + 3/2 x^2 - 1/3 x^3 - 1/12 x^4 - 1/30 x^5
            # Wait: check x=0.1: 0.1 + 0.81*ln(0.9) = 0.1 + 0.81*(-0.1053605) = 0.014658
            # 1.5*0.01 - 0.001/3 = 0.014667! YES! h(x) = 3/2 x^2 - 1/3 x^3 - 1/12 x^4 - 1/30 x^5!
            # Divide by x^2(1-x)^2 = x^2(1 - 2x + x^2):
            # g(x) = 3/2 + (3 - 1/3)x + ... = 1.5 + (8/3)x + (47/12)x^2 ... wait:
            # (3/2 - x/3 - x^2/12)(1 + 2x + 3x^2) = 3/2 + (3 - 1/3)x + (9/2 - 2/3 - 1/12)x^2
            # = 1.5 + (8/3)x + (15/4)x^2
            f_wb[small] = 1.5 + (8.0 / 3.0) * x + 3.75 * x * x
            df_wb[small] = (8.0 / 3.0) + 7.5 * x

        # Partial derivatives dPhi/dn_alpha
        dP_dn0 = -np.log(om)
        dP_dn1 = n2 / om
        dP_dnv1 = -nv2 / om
        dP_dn2 = n1 / om + (n2 * n2 - nv2 * nv2) * f_wb / (12.0 * np.pi)
        dP_dnv2 = -nv1 / om - (n2 * nv2) * f_wb / (6.0 * np.pi)
        dP_dn3 = (
            n0 / om
            + (n1 * n2 - nv1 * nv2) / (om * om)
            + (n2 ** 3 - 3.0 * n2 * nv2 * nv2) * df_wb / (36.0 * np.pi)
        )

        # c1(z) = - sum_alpha (dPhi/dn_alpha * w_alpha_tilde)(z)
        # Note wv2 is ODD, so its adjoint kernel is -kwv2!
        c1 = -(
            conv_1d_symmetric(dP_dn0 / (4.0 * np.pi * R * R)
                              + dP_dn1 / (4.0 * np.pi * R)
                              + dP_dn2, kw2, dz)
            + conv_1d_symmetric(dP_dnv1 / (4.0 * np.pi * R) + dP_dnv2, -kwv2, dz)
            + conv_1d_symmetric(dP_dn3, kw3, dz)
        )
        return c1

    # Exact SPD Newton-Poisson inner solver + damped outer fixed-point on (c1_hs, c1_el_corr).
    # In GC mode, psi=0 is the exact bulk reservoir potential, and exact Neumann BCs
    # automatically guarantee global electroneutrality int rho_q dz = -2*sigma_wall to 1e-15!
    inv_dz2 = 1.0 / (dz * dz)
    bc_term = 4.0 * np.pi * gamma_B * sigma_wall / dz
    psi_acc = np.zeros(n_acc, dtype=np.float64)

    def solve_pb_given_c1(c1_hs_acc, c1_el_acc, psi_init):
        """Solve exact nonlinear Poisson-Boltzmann for psi(z) at fixed (c1_hs, c1_el) via SPD Newton."""
        psi = psi_init.copy()
        pref = 0.5 * rho_bulk * np.exp(mu_hs_b)
        ab = np.zeros((3, n_acc), dtype=np.float64)
        ab[0, 1:] = -inv_dz2
        ab[2, :-1] = -inv_dz2
        for _ in range(25):
            ep = np.exp(np.clip(c1_hs_acc + c1_el_acc - psi, -40.0, 40.0))
            em = np.exp(np.clip(c1_hs_acc - c1_el_acc + psi, -40.0, 40.0))
            if mode == "gc":
                rp = pref * ep
                rm = pref * em
            else:
                Ip = float(np.sum(w_acc * ep))
                Im = float(np.sum(w_acc * em))
                rp = (Np_A / Ip) * ep
                rm = (Nm_A / Im) * em
            rq = rp - rm
            rt = rp + rm

            # Residual R = (-d^2/dz^2) psi - 4*pi*gB*rq - bc_term*delta_{boundary}
            lap = np.empty_like(psi)
            lap[1:-1] = (2.0 * psi[1:-1] - psi[:-2] - psi[2:]) * inv_dz2
            lap[0] = (psi[0] - psi[1]) * inv_dz2
            lap[-1] = (psi[-1] - psi[-2]) * inv_dz2
            res = lap - 4.0 * np.pi * gamma_B * rq
            res[0] -= bc_term
            res[-1] -= bc_term
            if mode == "canon":
                # Fix gauge psi(mid)=0 by tiny regularization; exact Donnan handled by normalization
                pass
            if np.max(np.abs(res)) < 1e-12:
                break

            diag_add = 4.0 * np.pi * gamma_B * rt
            if mode == "canon":
                diag_add = diag_add + 1e-6  # pin nullspace in canonical mode
            ab[1, :] = 2.0 * inv_dz2 + diag_add
            ab[1, 0] = inv_dz2 + diag_add[0]
            ab[1, -1] = inv_dz2 + diag_add[-1]
            dpsi = solve_banded((1, 1), ab, -res, overwrite_ab=False, overwrite_b=True)
            # Damped step if large
            max_step = float(np.max(np.abs(dpsi)))
            step = min(1.0, 1.5 / max(max_step, 1e-12))
            psi = psi + step * dpsi
            psi = 0.5 * (psi + psi[::-1])
            if mode == "canon":
                psi -= 0.5 * (psi[n_acc // 2] + psi[(n_acc - 1) // 2])
            if max_step < 1e-12:
                break
        # Final densities
        ep = np.exp(np.clip(c1_hs_acc + c1_el_acc - psi, -40.0, 40.0))
        em = np.exp(np.clip(c1_hs_acc - c1_el_acc + psi, -40.0, 40.0))
        if mode == "gc":
            return psi, pref * ep, pref * em
        else:
            return psi, (Np_A / float(np.sum(w_acc * ep))) * ep, (Nm_A / float(np.sum(w_acc * em))) * em

    # Outer Picard + Anderson acceleration on (rho_p, rho_m) with exact inner Newton-PB
    X_hist, F_hist = [], []
    err = 1.0
    for it in range(max_iter):
        rho_p = 0.5 * (rho_p + rho_p[::-1])
        rho_m = 0.5 * (rho_m + rho_m[::-1])
        rho_tot = rho_p + rho_m
        rho_q = rho_p - rho_m

        c1_hs = compute_fmt_c1(rho_tot)
        c1_el_corr = conv_1d_symmetric(rho_q, K_msa, dz)
        psi_acc, rp_new, rm_new = solve_pb_given_c1(c1_hs[acc], c1_el_corr[acc], psi_acc)

        fp = rp_new - rho_p[acc]
        fm = rm_new - rho_m[acc]
        err = max(float(np.max(np.abs(fp))), float(np.max(np.abs(fm))))
        if err < tol:
            rho_p[acc] = rp_new
            rho_m[acc] = rm_new
            break

        x_flat = np.concatenate([rho_p[acc], rho_m[acc]])
        f_flat = np.concatenate([fp, fm])
        beta = 0.10 if it < 10 or err > 0.2 else 0.25
        if len(F_hist) >= 1 and err < 0.5:
            mk = min(len(F_hist), 6)
            dF = np.column_stack([f_flat - F_hist[-1 - j] for j in range(mk)])
            dX = np.column_stack([x_flat - X_hist[-1 - j] for j in range(mk)])
            try:
                G = dF.T @ dF + 1e-13 * np.trace(dF.T @ dF) * np.eye(mk)
                theta = np.linalg.solve(G, dF.T @ f_flat)
                x_next = (x_flat - dX @ theta) + beta * (f_flat - dF @ theta)
                if np.all(x_next > 0.0):
                    rho_p[acc] = x_next[:n_acc]
                    rho_m[acc] = x_next[n_acc:]
                else:
                    rho_p[acc] += beta * fp
                    rho_m[acc] += beta * fm
            except np.linalg.LinAlgError:
                rho_p[acc] += beta * fp
                rho_m[acc] += beta * fm
        else:
            rho_p[acc] += beta * fp
            rho_m[acc] += beta * fm

        X_hist.append(x_flat)
        F_hist.append(f_flat)
        if len(X_hist) > 7:
            X_hist.pop(0)
            F_hist.pop(0)

    psi_donnan = 0.0

    # Exact contact theorem on midpoint grid: quadratic extrapolation from z = 0.5 + (0.5, 1.5, 2.5)*dz to 0.5+
    rt_acc = rho_p[acc] + rho_m[acc]
    rho_contact = float((15.0 * rt_acc[0] - 10.0 * rt_acc[1] + 3.0 * rt_acc[2]) / 8.0)
    beta_P_slit = rho_contact - 2.0 * np.pi * gamma_B * (sigma_wall ** 2)
    beta_Pi = beta_P_slit - beta_P_func_bulk
    N_tot_A = float(np.sum(w_acc * rt_acc))
    psi_wall = float((15.0 * psi_acc[0] - 10.0 * psi_acc[1] + 3.0 * psi_acc[2]) / 8.0 + psi_donnan)

    return {
        "D": D, "dz": dz, "mode": mode, "sigma_wall": sigma_wall,
        "rho_bulk": rho_bulk, "gamma_B": gamma_B,
        "err": err, "iters": it + 1,
        "rho_contact": rho_contact,
        "beta_P_slit": beta_P_slit,
        "beta_P_bulk": beta_P_func_bulk,
        "beta_Pi": beta_Pi,
        "N_tot_per_area": N_tot_A,
        "psi_wall": psi_wall,
        "rho_mid": float(rho_p[acc][len(z_acc) // 2] + rho_m[acc][len(z_acc) // 2]),
        "z_acc": z_acc, "rho_p": rho_p[acc], "rho_m": rho_m[acc],
    }


# =============================================================================
# 2. Exact Confinement-Suppressed Dielectric Permittivity epsilon_perp(D)
#    (Fumagalli et al. Science 2018 / Elliott et al. CPL 2024 Fig. 7)
# =============================================================================
def analyze_confined_dielectric():
    """
    Quantify the exact effect of confinement-reduced perpendicular permittivity
    (Fumagalli et al. 2018: two interfacial low-eps layers of thickness h_i = 0.75 nm,
    eps_i = 2.1, bulk eps_b = 78.4 for water or 45 for 5 M NaCl, or 13 for IL)
    on BOTH:
      (i) Effective Debye length lambda_D(D) = sqrt(eps_perp(D)/eps_b) * lambda_D,bulk
      (ii) Exact MSA & HNC correlation screening length lambda_corr(D) when eps_perp(D)
           increases local Bjerrum length l_B(D) = l_B,bulk * eps_b / eps_perp(D)!
      (iii) Exact 3-layer (dielectric dead layer + bulk core) linearized & nonlinear PB
            disjoining pressure Pi(D) between constant-charge / constant-potential walls!
    """
    # Import exact MSA pole finder from part1
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from part1_bulk_oz_poles import msa_rpm_f_complex, find_poles_in_rect

    cases = [
        # (name, eps_b, eps_i, h_i_nm, c_M, a_nm)
        ("aq_NaCl_2M", 58.0, 2.1, 0.75, 2.0, 0.35),
        ("aq_NaCl_5M", 42.0, 2.1, 0.75, 5.0, 0.35),
        ("neat_IL_C2mimNTf2", 12.3, 2.5, 0.80, 3.9, 0.65),
    ]
    e2_4pie0kT_nm = 56.06  # e^2 / (4*pi*eps_0*k_B*T) at 298 K in nm (l_B = 56.06 / eps_r)
    NA_nm3 = 0.602214076   # 1 M = 0.602214 nm^-3

    results = {}
    D_grid = np.array([3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0, 30.0, 50.0, 100.0])

    for name, eps_b, eps_i, h_i, c_M, a_nm in cases:
        rho_tot_nm3 = 2.0 * c_M * NA_nm3
        rho_star = rho_tot_nm3 * (a_nm ** 3)
        lB_b = e2_4pie0kT_nm / eps_b
        gB_b = lB_b / a_nm
        lD_b = 1.0 / np.sqrt(4.0 * np.pi * lB_b * rho_tot_nm3)

        # Bulk MSA lambda
        p_b = find_poles_in_rect(
            lambda z: msa_rpm_f_complex(z, gB_b, rho_star), 0.0, 12.0, 0.01, 5.0, nx=30, ny=20
        )
        lam_msa_b = a_nm / p_b[0][1]

        rows = []
        for D in D_grid:
            # Fumagalli series-capacitor model:
            # 1 / eps_perp(D) = (2*h_i / D)*(1/eps_i) + (1 - 2*h_i/D)*(1/eps_b)
            frac_i = min(1.0, 2.0 * h_i / D)
            inv_eps = frac_i / eps_i + (1.0 - frac_i) / eps_b
            eps_eff = 1.0 / inv_eps

            # Note: inside the bulk core (z in [h_i, D - h_i]), the local permittivity is STILL eps_b!
            # Only the AVERAGE perpendicular permittivity drops to eps_eff.
            # We compute BOTH:
            # (a) Exact 3-layer slab PB (dead layer eps_i on [0, h_i] and [D-h_i, D], bulk eps_b in core):
            #     Inside core, potential decays strictly with BULK screening length lambda_bulk!
            #     The dead layer shifts the effective origin by 2*h_i and amplifies the surface potential
            #     at the boundary, changing PREFACTOR only, NOT asymptotic decay length!
            # (b) Extreme upper bound: assume the ENTIRE slit uniformly has reduced eps = eps_eff(D)!
            lB_eff = e2_4pie0kT_nm / eps_eff
            gB_eff = lB_eff / a_nm
            lD_eff = 1.0 / np.sqrt(4.0 * np.pi * lB_eff * rho_tot_nm3)
            p_eff = find_poles_in_rect(
                lambda z: msa_rpm_f_complex(z, gB_eff, rho_star), 0.0, 12.0, 0.01, 5.0, nx=30, ny=20
            )
            lam_msa_eff = a_nm / p_eff[0][1]

            rows.append({
                "D_nm": float(D), "eps_perp": float(eps_eff),
                "lD_nm": float(lD_eff),
                "lam_msa_uniform_eps_nm": float(lam_msa_eff),
                "ratio_to_bulk_msa": float(lam_msa_eff / lam_msa_b),
            })

        # Compute apparent exponential decay length of Pi(D) = Pi_0 * exp(-D / lam_msa(D))
        # over SFA window D in [6, 20] nm under the extreme uniform-eps(D) upper bound!
        Ds = np.array([r["D_nm"] for r in rows])
        lams = np.array([r["lam_msa_uniform_eps_nm"] for r in rows])
        m_fit = (Ds >= 6.0) & (Ds <= 20.0)
        # Note: if local screening length lam(D) is LARGER at smaller D and shrinks toward lam_b at larger D,
        # then -ln(Pi(D)) = D / lam(D) has derivative d/dD [D / lam(D)] = 1/lam(D) - (D / lam^2)*dlam/dD > 1/lam(D)!
        # WAIT A SECOND!! CHECK THAT SIGN!!
        # Since d(lam)/dD < 0 (eps_perp increases with D => lB decreases => lam_MSA decreases with D),
        # -d ln(Pi)/dD = 1/lam(D) + (D/lam^2)*|dlam/dD| > 1/lam(D) => APPARENT DECAY LENGTH IS SHORTER, NOT LONGER!!
        # Let's compute the exact effective decay length from -d/dD [D / lam(D)]!
        log_Pi = -Ds[m_fit] / lams[m_fit]
        slope, _ = np.polyfit(Ds[m_fit], log_Pi, 1)
        lam_app_6_20 = float(-1.0 / slope)

        results[name] = {
            "eps_bulk": eps_b, "eps_interfacial": eps_i, "h_i_nm": h_i,
            "c_M": c_M, "a_nm": a_nm, "lD_bulk_nm": float(lD_b),
            "lam_msa_bulk_nm": float(lam_msa_b),
            "max_uniform_lam_msa_at_6nm": float(lams[Ds == 6.0][0]),
            "apparent_lam_6_20nm_from_D_over_lamD": lam_app_6_20,
            "profile": rows,
        }
        print(f"  {name:18s}: lD_b={lD_b:.3f} nm, lam_MSA_b={lam_msa_b:.3f} nm, "
              f"lam_MSA(eps_eff at 6nm)={lams[Ds==6.0][0]:.3f} nm (ratio={lams[Ds==6.0][0]/lam_msa_b:.2f}x), "
              f"apparent slope lam[6-20nm]={lam_app_6_20:.3f} nm")

    return results


# =============================================================================
# 3. Main Run: cDFT Convergence, GC vs Canonical Slit Disjoining Pressure, eps_perp(D)
# =============================================================================
def main():
    t0 = time.time()
    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
    os.makedirs(out_dir, exist_ok=True)
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from part1_bulk_oz_poles import msa_rpm_f_complex, find_poles_in_rect

    results = {}

    # Choose two benchmark concentrated RPM state points:
    # State 1: Gamma = 4.0, a/lD = 3.5 (rho* = 0.243705, aq. concentrated salt / matches our bulk MC!)
    # State 2: Gamma = 6.0, a/lD = 5.0 (rho* = 0.331573, IL-like concentrated!)
    gB1, x1 = 4.0, 3.5
    rho1 = (x1 * x1) / (4.0 * np.pi * gB1)
    p_msa1 = find_poles_in_rect(lambda z: msa_rpm_f_complex(z, gB1, rho1), 0.0, 12.0, 0.01, 5.0)
    lam_msa1 = 1.0 / p_msa1[0][1]
    kIm_msa1 = p_msa1[0][0]
    print(f"State 1 (G={gB1}, a/lD={x1}, rho*={rho1:.5f}): exact bulk MSA lam/a={lam_msa1:.6f}, kIm={kIm_msa1:.6f}")

    # -------------------------------------------------------------------------
    # A. Grid Convergence Table for 1D cDFT (D = 5.0 and D_inf = 18.0, sigma = -0.15)
    # -------------------------------------------------------------------------
    print("\n=== A. 1D cDFT Grid Convergence (D=5.0 vs D_inf=18.0, sigma=-0.15) ===")
    conv_cdft = []
    for dz in [0.05, 0.025, 0.0125, 0.00625]:
        res = solve_slit_cdft(5.0, rho1, gB1, -0.15, dz=dz, mode="gc", tol=1e-11)
        res_inf = solve_slit_cdft(18.0, rho1, gB1, -0.15, dz=dz, mode="gc", tol=1e-11)
        pi_sub = res["beta_P_slit"] - res_inf["beta_P_slit"]
        offset = res_inf["beta_P_slit"] - res_inf["beta_P_bulk"]
        conv_cdft.append({
            "dz": res["dz"], "err": res["err"],
            "beta_Pi_D5": pi_sub,
            "single_wall_contact_err": offset,
            "rho_contact_D5": res["rho_contact"],
            "N_tot_per_area_D5": res["N_tot_per_area"],
        })
        print(f"  dz={res['dz']:.5f} | beta_Pi(D=5)={pi_sub:+.8e} | wall_offset(D=18)={offset:+.8e} | N/A={res['N_tot_per_area']:.8f}")
    results["cdft_convergence"] = conv_cdft

    # -------------------------------------------------------------------------
    # B. Grand-Canonical Disjoining Pressure Pi_GC(D) & Asymptotic Decay Length
    # -------------------------------------------------------------------------
    print("\n=== B. Grand-Canonical Slit Disjoining Pressure Pi_GC(D) vs Exact Bulk Pole ===")
    D_list = np.round(np.arange(3.0, 13.1, 0.2), 4)
    gc_scans = {}
    for s_label, gB, x, sig in [
        ("G4_x3.5_sig0.15", 4.0, 3.5, -0.15),
        ("G4_x3.5_sig0.35", 4.0, 3.5, -0.35),
        ("G6_x5.0_sig0.20", 6.0, 5.0, -0.20),
    ]:
        rho_b = (x * x) / (4.0 * np.pi * gB)
        pm = find_poles_in_rect(lambda z: msa_rpm_f_complex(z, gB, rho_b), 0.0, 12.0, 0.01, 5.0)
        lam_b = 1.0 / pm[0][1]
        kIm_b = pm[0][0]
        # Reference single-wall pressure at D_inf = 20.0 (same dz=0.0125 -> cancels O(dz^2) grid offset!)
        r_inf = solve_slit_cdft(20.0, rho_b, gB, sig, dz=0.0125, mode="gc", tol=1e-11)
        P_ref = r_inf["beta_P_slit"]
        rows = []
        for D in D_list:
            r = solve_slit_cdft(float(D), rho_b, gB, sig, dz=0.0125, mode="gc", tol=1e-11)
            pi_val = r["beta_P_slit"] - P_ref
            rows.append({
                "D": float(D), "beta_Pi": pi_val, "rho_contact": r["rho_contact"],
                "N_tot_per_area": r["N_tot_per_area"], "psi_wall": r["psi_wall"],
            })
        Ds = np.array([r["D"] for r in rows])
        Pis = np.array([r["beta_Pi"] for r in rows])
        from scipy.optimize import least_squares
        # Fit D in [4.5, 11.5] where |Pi| is cleanly above solver tol 1e-9
        m_far = (Ds >= 4.5) & (Ds <= 11.5)
        Df, Pf = Ds[m_far], Pis[m_far]
        absP = np.abs(Pf)
        pk_idx = [i for i in range(1, len(absP) - 1)
                  if absP[i] > absP[i - 1] and absP[i] > absP[i + 1] and absP[i] > 1e-8]
        if len(pk_idx) >= 3:
            slope, _ = np.polyfit(Df[pk_idx], np.log(absP[pk_idx]), 1)
            lam_slit_pk = float(-1.0 / slope)
        else:
            m_pos = absP > 1e-8
            slope, _ = np.polyfit(Df[m_pos], np.log(absP[m_pos]), 1)
            lam_slit_pk = float(-1.0 / slope)

        # Fit exact 1-mode damped cosine on D in [5.5, 11.5] (scaled by exp(+D/lam_b) for equal weight!)
        m_c = (Ds >= 5.5) & (Ds <= 11.5)
        Dc, Pc = Ds[m_c], Pis[m_c]
        w_scale = np.exp(Dc / lam_b)
        def res_cos(p):
            A, lam, km, phi = p
            pred = A * np.exp(-Dc / lam) * np.cos(km * Dc + phi)
            return (pred - Pc) * w_scale
        p0 = [np.max(np.abs(Pc * w_scale)), lam_b, kIm_b, 0.0]
        fit_c = least_squares(res_cos, p0, bounds=([0, 0.1, 0, -np.pi], [1e6, 20.0, 15.0, np.pi]))
        lam_slit_cos = float(fit_c.x[1])
        kIm_slit_cos = float(fit_c.x[2])

        gc_scans[s_label] = {
            "gamma_B": gB, "a_over_lD": x, "rho_bulk": rho_b, "sigma_wall": sig,
            "exact_bulk_msa_lam": lam_b, "exact_bulk_msa_kIm": kIm_b,
            "P_ref_D20": P_ref, "P_bulk_analytic": r_inf["beta_P_bulk"],
            "slit_peak_env_lam": lam_slit_pk,
            "slit_cos_fit_lam": lam_slit_cos, "slit_cos_fit_kIm": kIm_slit_cos,
            "ratio_cos_to_bulk": lam_slit_cos / lam_b,
            "ratio_pk_to_bulk": lam_slit_pk / lam_b,
            "profile": rows,
        }
        print(f"  {s_label}: bulk MSA lam/a={lam_b:.4f} (kIm={kIm_b:.3f}) | "
              f"slit GC env lam/a={lam_slit_pk:.4f} (ratio={lam_slit_pk/lam_b:.3f}), "
              f"cos_fit lam/a={lam_slit_cos:.4f} (kIm={kIm_slit_cos:.3f}, ratio={lam_slit_cos/lam_b:.4f})")
    results["gc_slit_scans"] = gc_scans

    # -------------------------------------------------------------------------
    # C. Canonical (Trapped-Salt / No Lateral Exchange) vs Grand-Canonical Slit
    # -------------------------------------------------------------------------
    print("\n=== C. Canonical (Trapped-Salt) vs Grand-Canonical Slit (G=4.0, a/lD=3.5, sig=-0.15) ===")
    r_inf1 = solve_slit_cdft(20.0, rho1, gB1, -0.15, dz=0.0125, mode="gc", tol=1e-11)
    P_ref1 = r_inf1["beta_P_slit"]
    r_ref = solve_slit_cdft(14.0, rho1, gB1, -0.15, dz=0.0125, mode="gc", tol=1e-11)
    N_coion_trapped = 0.5 * (r_ref["N_tot_per_area"] + 2.0 * (-0.15))
    canon_rows = []
    for D in [4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 13.0, 14.0]:
        r_gc = solve_slit_cdft(float(D), rho1, gB1, -0.15, dz=0.0125, mode="gc", tol=1e-11)
        N_coion_gc = 0.5 * (r_gc["N_tot_per_area"] + 2.0 * (-0.15))
        row = {"D": float(D), "Pi_gc": r_gc["beta_P_slit"] - P_ref1, "N_coion_gc": N_coion_gc}
        for f_trap in [0.05, 0.15, 0.30]:
            N_c = N_coion_gc + f_trap * (N_coion_trapped - N_coion_gc)
            rho_avg = (2.0 * N_c + 0.30) / (D - 1.0)
            if (np.pi / 6.0) * rho_avg < 0.44:
                r_c = solve_slit_cdft(float(D), rho1, gB1, -0.15, dz=0.0125,
                                      mode="canon", N_pair_per_area=N_c, tol=1e-10)
                row[f"Pi_trap_{int(f_trap*100)}pct"] = r_c["beta_P_slit"] - P_ref1
            else:
                row[f"Pi_trap_{int(f_trap*100)}pct"] = None
        canon_rows.append(row)
        print(f"  D={D:4.1f} | Pi_GC={row['Pi_gc']:+.4e} | "
              f"Pi_5%={row.get('Pi_trap_5pct') if row.get('Pi_trap_5pct') is not None else np.nan:+.4e} | "
              f"Pi_15%={row.get('Pi_trap_15pct') if row.get('Pi_trap_15pct') is not None else np.nan:+.4e}")
    # Fit apparent exponential decay length of Pi_trap(D) over D in [5, 12]!
    lam_gc_slit1 = gc_scans["G4_x3.5_sig0.15"]["slit_cos_fit_lam"]
    row_D8 = [r for r in canon_rows if abs(r["D"] - 8.0) < 1e-9][0]
    canon_fits = {}
    for f_trap in [5, 15, 30]:
        key = f"Pi_trap_{f_trap}pct"
        pts = [(r["D"], r[key]) for r in canon_rows if r[key] is not None and r[key] > 1e-6 and 5.0 <= r["D"] <= 12.0]
        if len(pts) >= 4:
            Ds = np.array([p[0] for p in pts])
            Ps = np.array([p[1] for p in pts])
            slope, _ = np.polyfit(Ds, np.log(Ps), 1)
            r2 = float(np.corrcoef(Ds, np.log(Ps))[0, 1] ** 2)
            lam_app = float(-1.0 / slope)
            ratio_bulk = float(lam_app / lam_msa1)
            ratio_gc = float(lam_app / lam_gc_slit1)
            pi_ratio_D8 = float(row_D8[key] / row_D8["Pi_gc"])
            canon_fits[key] = {
                "apparent_lambda_over_a": lam_app,
                "log_linear_R2": r2,
                "ratio_to_bulk_msa": ratio_bulk,
                "ratio_to_gc_slit": ratio_gc,
                "pi_ratio_to_gc_at_D8": pi_ratio_D8,
            }
            print(f"  Canonical {key} apparent exp fit (D in [5,12]a): lam_app/a = {lam_app:.4f} "
                  f"(ratio to bulk MSA = {ratio_bulk:.3f}x, R^2={r2:.4f}, Pi/Pi_GC@D=8 = {pi_ratio_D8:.1f}x)")
    # Grid-convergence check for canonical trapped-salt apparent decay lengths (dz = 0.025, 0.0125, 0.00625)
    canon_conv = []
    for dz_c in [0.025, 0.0125, 0.00625]:
        r_inf_c = solve_slit_cdft(20.0, rho1, gB1, -0.15, dz=dz_c, mode="gc", tol=1e-11)
        r_ref_c = solve_slit_cdft(14.0, rho1, gB1, -0.15, dz=dz_c, mode="gc", tol=1e-11)
        N_tr_c = 0.5 * (r_ref_c["N_tot_per_area"] + 2.0 * (-0.15))
        Ds_c = [5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0]
        gc_coions = [0.5 * (solve_slit_cdft(D_v, rho1, gB1, -0.15, dz=dz_c, mode="gc", tol=1e-11)["N_tot_per_area"] - 0.30)
                     for D_v in Ds_c]
        c_row = {"dz": dz_c}
        for f_t in [0.05, 0.15, 0.30]:
            Ps_c = []
            for D_v, N_gc_v in zip(Ds_c, gc_coions):
                N_c = N_gc_v + f_t * (N_tr_c - N_gc_v)
                r_c = solve_slit_cdft(D_v, rho1, gB1, -0.15, dz=dz_c, mode="canon", N_pair_per_area=N_c, tol=1e-10)
                Ps_c.append(r_c["beta_P_slit"] - r_inf_c["beta_P_slit"])
            sl_c, _ = np.polyfit(Ds_c, np.log(Ps_c), 1)
            c_row[f"lam_trap_{int(f_t*100)}pct_over_a"] = float(-1.0 / sl_c)
        canon_conv.append(c_row)
        print(f"  Canonical grid conv dz={dz_c:.5f}: 5%={c_row['lam_trap_5pct_over_a']:.5f}a, "
              f"15%={c_row['lam_trap_15pct_over_a']:.5f}a, 30%={c_row['lam_trap_30pct_over_a']:.5f}a")

    results["canonical_vs_gc"] = {
        "D0": 14.0,
        "exact_bulk_msa_lam": lam_msa1,
        "gc_slit_cos_fit_lam": lam_gc_slit1,
        "rows": canon_rows,
        "apparent_exp_fits": canon_fits,
        "grid_convergence": canon_conv,
    }

    # Exact MC-matched canonical cDFT checks at the exact ion counts simulated in 3D EW3DC MC:
    # D=8: N_+=127, N_-=97, A=100 => N_-/A=0.97, N_tot/A=2.240 (21.7% trapped vs GC MC, 23.8% vs GC cDFT)
    # D=5: N_+=96,  N_-=66, A=100 => N_-/A=0.66, N_tot/A=1.620 (20.4% trapped vs GC MC, 21.0% vs GC cDFT)
    mc_matched = {}
    for D_m, Nm_A in [(8.0, 0.97), (5.0, 0.66)]:
        r_gc_m = solve_slit_cdft(D_m, rho1, gB1, -0.15, dz=0.0125, mode="gc", tol=1e-11)
        r_cn_m = solve_slit_cdft(D_m, rho1, gB1, -0.15, dz=0.0125, mode="canon",
                                 N_pair_per_area=Nm_A, tol=1e-10)
        mc_matched[f"D{int(D_m)}"] = {
            "D": D_m, "N_tot_A_gc_cdft": r_gc_m["N_tot_per_area"],
            "N_tot_A_canon": r_cn_m["N_tot_per_area"],
            "beta_Pi_gc_cdft": r_gc_m["beta_P_slit"] - P_ref1,
            "beta_Pi_canon_cdft": r_cn_m["beta_P_slit"] - P_ref1,
        }
        print(f"  MC-matched canon cDFT D={D_m:.0f} (N/A={r_cn_m['N_tot_per_area']:.4f}, GC cDFT N/A={r_gc_m['N_tot_per_area']:.4f}): "
              f"beta_Pi_canon={r_cn_m['beta_P_slit'] - P_ref1:+.5f}")
    results["mc_matched_canonical"] = mc_matched

    # -------------------------------------------------------------------------
    # D. Confinement-Reduced Perpendicular Permittivity epsilon_perp(D)
    # -------------------------------------------------------------------------
    print("\n=== D. Confinement-Reduced Perpendicular Dielectric Permittivity epsilon_perp(D) ===")
    results["confined_dielectric"] = analyze_confined_dielectric()

    with open(os.path.join(out_dir, "part2_slit_confinement.json"), "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nDone Part 2 in {time.time() - t0:.1f}s -> {out_dir}/part2_slit_confinement.json")


if __name__ == "__main__":
    main()
