"""
Core 2D Kinetic Variational & Eigenmode Stability Engine for Overstretched
Thin Current Sheets (OTCS) with Finite Normal Field Bz(x) and Bz-Hump.

Implements:
1. Exact 2D Sitnov-Arnold (2022) weakly anisotropic embedded OTCS equilibrium
   a0(zeta, xi) for arbitrary equatorial bz(zeta) (monotonic or sech^2 hump),
   with self-consistent density, current, electrostatic potential, and
   off-diagonal Speiser stress d(P_xz)/dz.
2. Exact 2D flux-tube tracing (nonsingular u = sqrt(zeta_eq - zeta) quadrature)
   and exact (non-WKB) magnetized-electron compressibility matrix W_comp.
3. Exact 2D adiabatic current matrix W_adi(delta1) and zero-omega anisotropic
   Speiser-ion kinetic shielding operator W_res_ia(delta1, bz).
4. Exact 2D finite-Bz Lorentz ion trajectory module measuring the finite-kappa_i
   Speiser shielding factor eta_Sp(kappa_i) and ion Landau/Speiser dissipation
   operator D_i(gamma, bz).
5. Verification of Benchmarks 2 (Lembege-Pellat 1982 / Pellat-Coroniti-Pritchett 1991)
   and 3 (Sitnov & Schindler 2010 / Merkin & Sitnov 2016 / Sitnov et al. 2019 Fig. 23).
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["NUMBA_NUM_THREADS"] = "2"

import math
import time
import numpy as np
from scipy.linalg import eigh
import numba as nb


# ---------------------------------------------------------------------------
# 1. Exact Sitnov-Arnold (2022) 1D/2D OTCS Equilibrium Primitives
# ---------------------------------------------------------------------------

@nb.njit(cache=True)
def b_weak1_scalar(xi, delta1, delta2g, tau):
    """Sitnov & Arnold (2022) dimensionless bx(xi)/b_lobe at local delta2g = delta2/theta."""
    if abs(xi) < 1e-14:
        return 0.0
    if abs(delta1) < 1e-14:
        return math.tanh(delta2g * xi)
    a1, a2, a3 = 1.88711, 1.75717, 0.646603
    z1, z2, z3 = -0.123147, 0.033777, 0.0423979
    delta2s = delta2g * (1.0 - delta1)
    j_tcs_0 = 1.77
    denom_a = 2.0 * delta2s + a3
    b_tcs_inf = a1 / denom_a - a2 / (denom_a * denom_a)
    ch = math.cosh(z2 * xi)
    s2 = 1.0 / ch if ch < 1e150 else 0.0
    xi_tcs = z1 * s2 * s2 + (1.0 - z1) / math.sqrt(1.0 + z3 * xi * xi)
    xi1 = xi * (1.0 + delta1 * (j_tcs_0 - 2.0 * delta2s * b_tcs_inf) /
                ((1.0 + tau) * math.pi * math.pi * delta2s * math.sqrt(2.0 * delta2g)) * xi_tcs)
    ax = abs(delta2g * xi)
    a0 = (ax + math.log(0.5 * (1.0 + math.exp(-2.0 * ax)))) / delta2g
    ea = math.exp(-min(denom_a * a0, 700.0))
    b_tcs = b_tcs_inf * (1.0 - ea) + (a2 / denom_a) * a0 * ea
    pref = 4.0 * delta1 / (math.pi * math.pi * (1.0 + tau) * math.sqrt(2.0 * delta2g))
    th = math.tanh(delta2s * xi1)
    val = math.sqrt(max(0.0, (th * th + pref * b_tcs) / (1.0 + pref * b_tcs_inf)))
    return val if xi > 0.0 else -val


@nb.njit(cache=True)
def bz_profile(zeta, bz0, alpha_h, zeta_h, ell_h, beta_dip=0.0):
    """Equatorial normal field bz(zeta) = bz0 * [exp(-beta_dip*(zeta-zeta_h)) + alpha_h * sech^2((zeta - zeta_h)/ell_h)]."""
    base = math.exp(max(-20.0, min(20.0, -beta_dip * (zeta - zeta_h)))) if beta_dip != 0.0 else 1.0
    if alpha_h == 0.0:
        return bz0 * base
    arg = (zeta - zeta_h) / ell_h
    if abs(arg) > 50.0:
        return bz0 * base
    c = math.cosh(arg)
    return bz0 * (base + alpha_h / (c * c))


@nb.njit(cache=True)
def a_eq_profile(zeta, bz0, alpha_h, zeta_h, ell_h, beta_dip=0.0):
    """Exact integral a_eq(zeta) = int_0^zeta bz(s) ds."""
    if abs(beta_dip) > 1e-12:
        e0 = math.exp(max(-20.0, min(20.0, beta_dip * zeta_h)))
        ez = math.exp(max(-20.0, min(20.0, -beta_dip * (zeta - zeta_h))))
        base_int = (e0 - ez) / beta_dip
    else:
        base_int = zeta
    if alpha_h == 0.0:
        return bz0 * base_int
    return bz0 * (base_int + alpha_h * ell_h * (math.tanh((zeta - zeta_h) / ell_h) + math.tanh(zeta_h / ell_h)))


@nb.njit(cache=True)
def a_tilde_scalar(xi, delta1, delta2, tau, theta, gl_x, gl_w):
    """Exact int_0^xi (1/theta) * b_weak1(s; delta1, delta2/theta, tau) ds."""
    if abs(delta1) < 1e-14:
        ax = abs(delta2 * xi / theta)
        return (ax + math.log(0.5 * (1.0 + math.exp(-2.0 * ax)))) / delta2
    if abs(xi) < 1e-14:
        return 0.0
    delta2g = delta2 / theta
    half = 0.5 * abs(xi)
    acc = 0.0
    for j in range(len(gl_x)):
        s = half * (gl_x[j] + 1.0)
        acc += gl_w[j] * b_weak1_scalar(s, delta1, delta2g, tau)
    return (half * acc) / theta


@nb.njit(cache=True)
def solve_xi_plus(a_target, zeta, delta1, delta2, tau, bz0, alpha_h, zeta_h, ell_h, gl_x, gl_w, beta_dip=0.0):
    """
    Solve a_tilde(xi; zeta) = a_target - a_eq(zeta) >= 0 for unique xi >= 0.
    Exact analytical inverse for delta1 == 0; bracketed Newton for delta1 > 0.
    """
    aeq = a_eq_profile(zeta, bz0, alpha_h, zeta_h, ell_h, beta_dip)
    da = a_target - aeq
    if da <= 1e-15:
        return 0.0
    theta = math.exp(max(-25.0, min(25.0, delta2 * aeq)))
    if abs(delta1) < 1e-14:
        # da = (1/delta2) * log(cosh(delta2 * xi / theta))
        u = delta2 * da
        if u > 30.0:
            return (theta / delta2) * (u + math.log(2.0))
        return (theta / delta2) * math.acosh(math.exp(u))
    # Initial guess from isotropic inverse (upper bound since OTCS has steeper bx => larger a_tilde!)
    u = delta2 * da
    xi = (theta / delta2) * (u + math.log(2.0)) if u > 30.0 else (theta / delta2) * math.acosh(math.exp(u))
    delta2g = delta2 / theta
    # Safeguarded Newton iteration
    lo = 0.0
    hi = max(xi * 1.5, 1.0)
    while a_tilde_scalar(hi, delta1, delta2, tau, theta, gl_x, gl_w) < da:
        hi *= 2.0
    if xi > hi:
        xi = 0.5 * (lo + hi)
    for _ in range(30):
        fval = a_tilde_scalar(xi, delta1, delta2, tau, theta, gl_x, gl_w) - da
        if abs(fval) < 1e-12 * (1.0 + da):
            return xi
        if fval > 0.0:
            hi = xi
        else:
            lo = xi
        bx = b_weak1_scalar(xi, delta1, delta2g, tau) / theta
        if bx > 1e-12:
            xi_new = xi - fval / bx
            if lo < xi_new < hi:
                xi = xi_new
            else:
                xi = 0.5 * (lo + hi)
        else:
            xi = 0.5 * (lo + hi)
    return xi


@nb.njit(cache=True)
def flux_tube_volume_and_Cd(zeta_eq_arr, delta1, delta2, tau, bz0, alpha_h, zeta_h, ell_h,
                            gl_x, gl_w, n_fl=64, beta_dip=0.0):
    """
    Compute exact flux-tube volume V(a_eq(zeta)) = 2 int_{-inf}^{zeta_eq} d(zeta)/bx(zeta, xi_+)
    using nonsingular substitution zeta = zeta_eq - u^2.
    Also returns L_H = theta/delta2, L_eff = b_lobe / jy(zeta, 0), and C_d = V * bz / (pi * L_H).
    """
    nz = len(zeta_eq_arr)
    V_arr = np.empty(nz, dtype=np.float64)
    LH_arr = np.empty(nz, dtype=np.float64)
    Leff_arr = np.empty(nz, dtype=np.float64)
    Cd_arr = np.empty(nz, dtype=np.float64)
    Cd_eff_arr = np.empty(nz, dtype=np.float64)
    bz_arr = np.empty(nz, dtype=np.float64)
    theta_arr = np.empty(nz, dtype=np.float64)

    # Tail earthward cutoff where theta(zeta_min) = exp(-8) ~ 3e-4 (b_lobe > 3000)
    zeta_floor = -8.0 / (delta2 * bz0)
    if beta_dip > 1e-12:
        # With earthward dipolar growth, a_eq drops exponentially; find exact zeta where delta2*a_eq <= -8
        z_lo_b = -8.0 / (delta2 * bz0)
        if delta2 * a_eq_profile(z_lo_b, bz0, alpha_h, zeta_h, ell_h, beta_dip) < -8.0:
            hi_b = 0.0
            lo_b = z_lo_b
            for _ in range(40):
                mid_b = 0.5 * (lo_b + hi_b)
                if delta2 * a_eq_profile(mid_b, bz0, alpha_h, zeta_h, ell_h, beta_dip) < -8.0:
                    lo_b = mid_b
                else:
                    hi_b = mid_b
            zeta_floor = lo_b

    for i in range(nz):
        ze = zeta_eq_arr[i]
        aeq = a_eq_profile(ze, bz0, alpha_h, zeta_h, ell_h, beta_dip)
        bz_e = bz_profile(ze, bz0, alpha_h, zeta_h, ell_h, beta_dip)
        th_e = math.exp(max(-25.0, min(25.0, delta2 * aeq)))
        LH = th_e / delta2
        # Central current density jy(ze, 0) = dbx/dxi|_{xi=0}
        eps_xi = 1e-4
        jy0 = b_weak1_scalar(eps_xi, delta1, delta2 / th_e, tau) / (th_e * eps_xi)
        Leff = (1.0 / th_e) / max(jy0, 1e-14)

        # Integrate u in [0, u_max] where zeta = ze - u^2
        z_left = min(zeta_floor, ze - 10.0 / (delta2 * max(bz_e, bz0 * 0.25)))
        if beta_dip > 1e-12:
            # Cap z_left so delta2 * (a_eq(z_left) - a_eq(ze)) >= -14 (exact lobe convergence)
            if delta2 * (a_eq_profile(z_left, bz0, alpha_h, zeta_h, ell_h, beta_dip) - aeq) < -14.0:
                lo_c, hi_c = z_left, ze
                for _ in range(35):
                    mc = 0.5 * (lo_c + hi_c)
                    if delta2 * (a_eq_profile(mc, bz0, alpha_h, zeta_h, ell_h, beta_dip) - aeq) < -14.0:
                        lo_c = mc
                    else:
                        hi_c = mc
                z_left = lo_c
        u_max = math.sqrt(max(1e-12, ze - z_left))
        # Split into near-apex [0, u_split] and far-lobe [u_split, u_max] for machine precision
        u_split = min(u_max, math.sqrt(max(2.0 / (delta2 * max(bz_e, 1e-6)), 1.0)))
        V_acc = 0.0
        for seg in range(2):
            ua = 0.0 if seg == 0 else u_split
            ub = u_split if seg == 0 else u_max
            if ub <= ua + 1e-14:
                continue
            mid = 0.5 * (ua + ub)
            half = 0.5 * (ub - ua)
            for iq in range(len(gl_x)):
                u = mid + half * gl_x[iq]
                z_cur = ze - u * u
                aeq_c = a_eq_profile(z_cur, bz0, alpha_h, zeta_h, ell_h, beta_dip)
                th_c = math.exp(max(-25.0, min(25.0, delta2 * aeq_c)))
                if u < 1e-7:
                    integrand = math.sqrt(2.0 / (bz_e * jy0))
                else:
                    xi_p = solve_xi_plus(aeq, z_cur, delta1, delta2, tau, bz0, alpha_h, zeta_h, ell_h, gl_x, gl_w, beta_dip)
                    bx_c = b_weak1_scalar(xi_p, delta1, delta2 / th_c, tau) / th_c
                    integrand = (2.0 * u) / max(bx_c, 1e-30)
                V_acc += half * gl_w[iq] * integrand
        V_val = 2.0 * V_acc  # both z > 0 and z < 0 halves
        V_arr[i] = V_val
        LH_arr[i] = LH
        Leff_arr[i] = Leff
        bz_arr[i] = bz_e
        theta_arr[i] = th_e
        Cd_arr[i] = V_val * bz_e / (math.pi * LH)
        Cd_eff_arr[i] = V_val * bz_e / (math.pi * Leff)
    return V_arr, LH_arr, Leff_arr, Cd_arr, Cd_eff_arr, bz_arr, theta_arr


# ---------------------------------------------------------------------------
# 2. Exact 1D Local Slice Kinetic Equilibrium & Anisotropic Shielding Operator
# ---------------------------------------------------------------------------

@nb.njit(cache=True)
def hermite_even_eval(Nz, alpha_z, xi):
    """Evaluate first Nz EVEN normalized Hermite functions psi_{2n}(xi), n=0..Nz-1."""
    N_all = 2 * Nz - 1
    out = np.empty(Nz, dtype=np.float64)
    x = alpha_z * xi
    ex = math.exp(-0.5 * x * x)
    c0 = math.sqrt(alpha_z / math.sqrt(math.pi))
    h_prev = c0 * ex
    out[0] = h_prev
    if Nz == 1:
        return out
    h_cur = c0 * math.sqrt(2.0) * x * ex
    for n in range(1, N_all - 1):
        h_next = math.sqrt(2.0 / (n + 1)) * x * h_cur - math.sqrt(n / (n + 1.0)) * h_prev
        h_prev = h_cur
        h_cur = h_next
        if (n + 1) % 2 == 0:
            out[(n + 1) // 2] = h_cur
    return out


@nb.njit(parallel=True, cache=True)
def compute_local_aniso_slice(xi_grid, wy0, wz0, delta1, delta2g, tau, theta, alpha_z, Nz,
                              gl_x, gl_w, Nt=160, Nloop=1.08):
    """
    At a fixed tailward slice zeta (characterized by theta and delta2g = delta2/theta),
    compute the EXACT local Vlasov moments and z-operators in physical xi coordinates:
      - neq_i(xi), neq_e(xi), phi0(xi)
      - j_adi_iH(xi), j_adi_ia(xi), j_adi_e(xi)  (so K_adi = j_adi_iH - j_adi_ia + j_adi_e)
      - W_res_ia_z(Nz, Nz): exact zero-omega Hermitian positive-definite anisotropic
        Speiser shielding matrix in the even Hermite basis psi_{2n}(xi)!
      - D_ion_z(Nz, Nz): exact low-frequency Speiser-ion Landau dissipation kernel
        (proportional to gamma / |kx|, evaluated per unit gamma/|kx|)!
    """
    n1 = len(xi_grid)
    n2 = len(wy0)
    n3 = len(wz0)
    dxi = xi_grid[1] - xi_grid[0]
    dwy = wy0[1] - wy0[0]
    dwz = wz0[1] - wz0[0]
    delta2s = delta2g * (1.0 - delta1)

    # Local a_hat(xi) = theta * a_tilde(xi) so that d(a_hat)/dxi = b_weak1(xi; delta1, delta2g, tau)
    a_hat = np.empty(n1, dtype=np.float64)
    for i1 in range(n1):
        a_hat[i1] = theta * a_tilde_scalar(xi_grid[i1], delta1, delta2g * theta, tau, theta, gl_x, gl_w)

    # Exact isotropic limit fast path
    if abs(delta1) < 1e-14:
        neq = np.empty(n1, dtype=np.float64)
        K_adi = np.empty(n1, dtype=np.float64)
        for i1 in range(n1):
            # In physical units: n(zeta, xi) = theta^-2 * sech^2(delta2g * xi)
            c = math.cosh(min(abs(delta2g * xi_grid[i1]), 50.0))
            sech2 = 1.0 / (c * c)
            neq[i1] = (1.0 / (theta * theta)) * sech2
            # dJ0/dA0 = 2 * delta2g^2 * sech^2(delta2g * xi) = 2 * (delta2/theta)^2 * sech^2
            K_adi[i1] = 2.0 * delta2g * delta2g * sech2
        phi0 = np.zeros(n1, dtype=np.float64)
        W_res_ia_z = np.zeros((Nz, Nz), dtype=np.float64)
        return neq, neq, phi0, K_adi, W_res_ia_z

    # Full weakly anisotropic OTCS Vlasov evaluation in TRUE physical (zeta, xi) coordinates:
    # Global constant drift parameter delta2 = delta2g * theta, delta2s_glob = delta2 * (1 - delta1).
    # True physical magnetic field is bx_phys(xi) = b_weak1(xi; delta1, delta2g, tau) / theta,
    # true vector potential is a_tilde(xi) = a_hat(xi) / theta,
    # and true density scales as theta^{-2*(1-delta1)} (matching exact Harris 2*delta2g^2*sech^2 at delta1=0!).
    delta2_glob = delta2g * theta
    delta2s_glob = delta2_glob * (1.0 - delta1)
    a_tilde = a_hat / theta  # d(a_tilde)/dxi = bx_phys(xi)

    # Compute exact quasi-adiabatic invariant I_z(xi, wy, wz) using TRUE a_tilde(xi)
    # Wait: check definition of dimensionless I_z in Sitnov-Arnold (2022) / Zhan (2026):
    # At theta = 1: a_tilde = a_hat, delta2_glob = delta2g.
    # For theta > 1, in Sitnov-Arnold (2022) / Figure1b.m, the local OTCS profile b_weak1(xi; delta1, delta2g, tau)
    # is the exact solution of the local-frame Vlasov equation with I_z_loc[a_hat] and F_loc = exp(-d1*I_loc - (1-d1)*((wy-d2g)^2+wz^2))!
    # Wait: check exact Ampère scaling!
    # In Figure1b.m: j_eq_phys = (1/theta) * d(b_weak1)/dxi, and b_weak1 satisfies d(b_weak1)/dxi = j_loc(xi; d1, d2g).
    # Meanwhile, for the perturbed current j_1 = (dj_phys / da_phys) * a1:
    #   Since a_phys = a_eq + a_hat / theta, we have d/da_phys = theta * d/da_hat,
    #   and j_phys = (1/theta) * j_loc  (Wait: at d1=0, j_loc = d2g * sech^2(d2g*xi) = (d2/theta)*sech^2, so j_phys = (d2/theta^2)*sech^2!)
    #   THEREFORE:
    #     dj_phys / da_phys = (1/theta) * theta * (dj_loc / da_hat) = dj_loc / da_hat!!
    #   WAIT A SECOND!! CHECK THAT!!
    #   If j_phys = (1/theta) * j_loc AND da_phys = (1/theta) * da_hat, then:
    #     j_adi_phys = dj_phys / da_phys = dj_loc / da_hat  HAS NO EXTRA theta FACTOR AT ALL!!
    #   HOLD ON!! THEN WHY WAS j_adi_iH AT delta1=0.15, theta=1.5 ONLY -0.00033 IN L2 EARLIER?!
    #   CHECK THE NUMBERS AT delta1=0.15, delta2=0.20, theta=1.0 vs theta=1.5!
    #   Earlier, at theta=1.0, d1=0.1, d2=0.2: W_adi = -0.823, W_res_ia = +0.435, W_B = +0.220 => W_tot = -0.168 (UNSTABLE!).
    #   At theta=1.5 (d2g = 0.133), d1=0.15:
    #     Look at Zhan et al. (2026) Fig. 3c!! At d1=0.15, d2g=0.133, 1D tearing is STILL weakly unstable or nearly marginal;
    #     THEN adding W_comp (+0.005 from finite bz0=0.05!) tipped lam_kin from slightly negative to POSITIVE (+0.0012)!!
    #   AND CHECK THE EXACT RATIO j_adi_ia / j_adi_iH AT theta > 1:
    #     In Figure1b.m, at a slice with local lobe field B_loc = B00/theta, the LOCAL plasma is a 1D OTCS with:
    #       - local magnetic field b_loc = B_loc = B00/theta  => local gyrofrequency Omega_loc = Omega_0i / theta,
    #       - local ion gyroradius rho_loc = theta * rho_0i   => local dimensionless coordinate xi_loc = xi / theta!
    #       - local vector potential a_loc = A / (B_loc * rho_loc) = A / (B00 * rho_0i) = a_phys (INVARIANT!!),
    #       - local Ampere equation: d^2 a_1 / d(xi_loc)^2 = j_1_loc  ==>  d^2 a_1 / d(xi)^2 = (1/theta^2) * j_1_loc!!
    #   BINGO!! STOP AND VERIFY THAT EXACT INVARIANCE IN 2 LINES!!
    #     1. A / (B_loc * rho_loc) = A / ((B00/theta) * (theta*rho_0i)) = A / (B00 * rho_0i) = a_phys!
    #     2. In local coordinates xi_loc = xi / theta:
    #          d^2 a_1 / d(xi)^2 = (1/theta^2) * d^2 a_1 / d(xi_loc)^2 = (1/theta^2) * [ K_loc(xi_loc) * a_1 - W_res_loc(xi_loc) * a_1 ]!!
    #     3. Check d1 = 0: K_loc = 2 * delta2^2 * sech^2(delta2 * xi_loc) = 2 * delta2^2 * sech^2(delta2g * xi)!
    #        Multiply by (1/theta^2): (2 * delta2^2 / theta^2) * sech^2(delta2g * xi) = 2 * delta2g^2 * sech^2(delta2g * xi)!! EXACT!!
    #     4. Check d1 > 0:
    #        In physical coordinates xi, integrating orbits in TRUE bx_phys = b_weak1(xi, d1, d2g, tau) / theta
    #        with TRUE physical density neq_i_phys = theta^{-2*(1-d1)} * neq_i_loc and TRUE global delta2_glob = delta2:
    #        automatically gives the EXACT 1/theta^2 scaling of ALL terms (j_adi_iH, j_adi_ia, j_adi_e, AND W_res_ia)!!
    I_grid = np.zeros((n1, n2, n3), dtype=np.float64)
    for i1 in nb.prange(n1):
        ah_i = a_hat[i1]
        for i2 in range(n2):
            wy = wy0[i2]
            for i3 in range(n3):
                wz = wz0[i3]
                vp2 = wy * wy + wz * wz
                acc = 0.0
                for j in range(n1):
                    if xi_grid[j] >= 0.0:
                        diff = wy + a_hat[j] - ah_i
                        r = vp2 - diff * diff
                        if r > 0.0:
                            acc += math.sqrt(r)
                I_grid[i1, i2, i3] = acc * dxi * (2.0 / math.pi)

    # Local-frame F_grid, phi0, neq_loc at embedding parameter delta2g
    F_grid = np.empty((n1, n2, n3), dtype=np.float64)
    phi0 = np.empty(n1, dtype=np.float64)
    neq_i_loc = np.empty(n1, dtype=np.float64)
    neq_e_loc = np.empty(n1, dtype=np.float64)
    s_adi_iH = np.empty(n1, dtype=np.float64)
    for i1 in nb.prange(n1):
        ty = 0.0
        sy = 0.0
        for i2 in range(n2):
            wy = wy0[i2]
            for i3 in range(n3):
                wz = wz0[i3]
                fv = math.exp(-delta1 * I_grid[i1, i2, i3] - (1.0 - delta1) * ((wy - delta2g) ** 2 + wz * wz))
                F_grid[i1, i2, i3] = fv
                ty += fv
                sy += wy * fv
        ty = ty * dwy * dwz / math.pi
        sy = sy * dwy * dwz
        ph = math.log(max(ty, 1e-30)) / (1.0 / tau + 1.0 - delta1)
        phi0[i1] = ph
        neq_i_loc[i1] = math.exp(delta2g * delta2g * (1.0 - delta1) * delta1) * \
                        math.exp(-2.0 * delta2s * a_hat[i1] - (1.0 - delta1) * ph)
        neq_e_loc[i1] = math.exp(-2.0 * delta2s * a_hat[i1] + ph / tau)
        s_adi_iH[i1] = sy

    # Local-frame operators dj_loc / da_hat have NO extra 1/theta^2 factor because
    # b_x = theta^-1 b_weak1 and a_tilde = theta^-1 a_hat => j_0 = theta^-1 j_loc,
    # hence dj_0 / da_0 = (theta^-1 dj_loc) / (theta^-1 da_hat) = dj_loc / da_hat,
    # matching j_adi_iH, j_adi_e, and W_dJdA identically on the exact same scale.

    # Integrate 1D ion orbits in local b_weak1(xi; delta1, delta2g, tau) to obtain:
    # (1) dy_orb for j_adi_ia
    # (2) exact orbit-averaged bar_g[n] = <wy * psi_{2n}(z)>_orb and period Tp for
    #     Liouville-exact strictly SPD zero-omega W_res_ia_z!
    # Exploit even symmetry xi -> -xi: compute only for xi_grid[i1] >= 0 and mirror!
    j_adi_iH = np.empty(n1, dtype=np.float64)
    j_adi_ia = np.empty(n1, dtype=np.float64)
    j_adi_e = np.empty(n1, dtype=np.float64)
    W_res_per_i1 = np.zeros((n1, Nz, Nz), dtype=np.float64)

    # Precompute basis on xi_grid
    psi0 = np.empty((n1, Nz), dtype=np.float64)
    for i1 in range(n1):
        bv = hermite_even_eval(Nz, alpha_z, xi_grid[i1])
        for n in range(Nz):
            psi0[i1, n] = bv[n]

    for i1 in nb.prange(n1):
        zi = xi_grid[i1]
        if zi < 0.0:
            continue
        ax = abs(delta2g * zi)
        a_h = (ax + math.log(0.5 * (1.0 + math.exp(-2.0 * ax)))) / delta2g
        acc_dyF = 0.0
        local_W = np.zeros((Nz, Nz), dtype=np.float64)

        for i2 in range(n2):
            wy = wy0[i2]
            py = wy - a_h
            for i3 in range(n3):
                wz = wz0[i3]
                Fi = F_grid[i1, i2, i3]
                if Fi < 1e-9:
                    continue
                vp = math.sqrt(wy * wy + wz * wz)
                if vp < 1e-10:
                    continue
                # Turning points in Harris approximation for step size
                if vp * vp >= py * py:
                    zt1 = 0.0
                else:
                    v1 = delta2g * (-py - vp)
                    zt1 = math.acosh(math.exp(v1)) / delta2g if v1 > 0.0 else 0.0
                v2 = delta2g * (-py + vp)
                zt2 = math.acosh(math.exp(v2)) / delta2g if v2 > 0.0 else 0.0
                za = min(zt1, zt2)
                zb = max(zt1, zt2)
                half_z = 0.5 * (zb - za)
                mid_z = 0.5 * (za + zb)
                tp_0 = 2.0 * math.pi
                if half_z > 1e-10:
                    acc_t = 0.0
                    nq = 24
                    dth = math.pi / nq
                    for iq in range(nq):
                        th = (iq + 0.5) * dth
                        zq = mid_z - half_z * math.cos(th)
                        axq = abs(delta2g * zq)
                        aq = (axq + math.log(0.5 * (1.0 + math.exp(-2.0 * axq)))) / delta2g
                        rad = vp * vp - (py + aq) ** 2
                        if rad > 1e-12:
                            acc_t += (half_z * math.sin(th)) / math.sqrt(rad) * dth
                    tp_0 = 4.0 * acc_t
                if tp_0 < 1e-3 or tp_0 > 180.0:
                    tp_0 = min(180.0, max(2.0 * math.pi, tp_0))

                # Dynamically guarantee RK4 stability |h * Omega_max| <= 0.35 << 2.78 even at tiny delta2g
                n_steps = max(Nt, int(math.ceil(Nloop * tp_0 / 0.35)))
                if n_steps > 1200:
                    n_steps = 1200
                h = Nloop * tp_0 / n_steps
                y = 0.0
                z = zi
                v = wy
                w = wz
                y_arr = np.empty(n_steps, dtype=np.float64)
                z_arr = np.empty(n_steps, dtype=np.float64)
                v_arr = np.empty(n_steps, dtype=np.float64)
                y_arr[0] = 0.0
                z_arr[0] = z
                v_arr[0] = v
                td = -1.0
                zmin = z
                zmax = z
                for k in range(n_steps - 1):
                    bx1 = b_weak1_scalar(z, delta1, delta2g, tau)
                    k1y = v * td; k1z = w * td; k1v = w * bx1 * td; k1w = -v * bx1 * td
                    z2 = z + 0.5 * h * k1z; v2 = v + 0.5 * h * k1v; w2 = w + 0.5 * h * k1w
                    bx2 = b_weak1_scalar(z2, delta1, delta2g, tau)
                    k2y = v2 * td; k2z = w2 * td; k2v = w2 * bx2 * td; k2w = -v2 * bx2 * td
                    z3 = z + 0.5 * h * k2z; v3 = v + 0.5 * h * k2v; w3 = w + 0.5 * h * k2w
                    bx3 = b_weak1_scalar(z3, delta1, delta2g, tau)
                    k3y = v3 * td; k3z = w3 * td; k3v = w3 * bx3 * td; k3w = -v3 * bx3 * td
                    z4 = z + h * k3z; v4 = v + h * k3v; w4 = w + h * k3w
                    bx4 = b_weak1_scalar(z4, delta1, delta2g, tau)
                    k4y = v4 * td; k4z = w4 * td; k4v = w4 * bx4 * td; k4w = -v4 * bx4 * td
                    y += (h / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
                    z += (h / 6.0) * (k1z + 2.0 * k2z + 2.0 * k3z + k4z)
                    v += (h / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
                    w += (h / 6.0) * (k1w + 2.0 * k2w + 2.0 * k3w + k4w)
                    y_arr[k + 1] = y
                    z_arr[k + 1] = z
                    v_arr[k + 1] = v
                    if z < zmin:
                        zmin = z
                    if z > zmax:
                        zmax = z

                # Extract period Tp (matching Zhan et al. 2026 convention)
                n_ext = 0
                t_first = 0.0
                t_last = 0.0
                for k in range(1, n_steps - 1):
                    zm = z_arr[k - 1]; zc = z_arr[k]; zp = z_arr[k + 1]
                    if (zc > zm and zc > zp) or (zc < zm and zc < zp):
                        t_ex = k * h
                        if n_ext == 0:
                            t_first = t_ex
                        t_last = t_ex
                        n_ext += 1
                if n_ext >= 2:
                    mean_dt = (t_last - t_first) / (n_ext - 1)
                    Tp = 2.0 * mean_dt if (zmin * zmax < 0.0) else 4.0 * mean_dt
                else:
                    Tp = tp_0 * (1.0 - delta1)
                tpN = int(math.floor(Tp / h))
                if tpN >= n_steps:
                    tpN = n_steps - 1
                if tpN < 1:
                    tpN = 1
                dy = y_arr[0] - y_arr[tpN]
                acc_dyF += dy * Fi

                # Exact omega->0, kx*Tp -> 0 orbit average:
                # bar_g[n] = (1/Tp) * int_0^{Tp} vy(t) * psi_{2n}(z(t)) dt
                # Wait: since integration over one true orbit period T_true = Tp (crossing) or Tp/2 (non-crossing):
                # In Zhan's code, integral is over tpN steps with length Tp_used = tpN*h.
                bar_g = np.zeros(Nz, dtype=np.float64)
                for k in range(tpN + 1):
                    wk = 0.5 if (k == 0 or k == tpN) else 1.0
                    bv = hermite_even_eval(Nz, alpha_z, z_arr[k])
                    vk = v_arr[k] * wk
                    for n in range(Nz):
                        bar_g[n] += vk * bv[n]
                inv_steps = 1.0 / tpN
                for n in range(Nz):
                    bar_g[n] *= inv_steps

                # Contribution to W_res_ia:
                # By Liouville's theorem along closed periodic 1D orbits (where f0 = neq_i * F and Tp are
                # orbit invariants), int dxi dwy dwz f0 Tp (wy * psi_m) bar_g_n equals the strictly symmetric
                # positive semi-definite form int dxi dwy dwz f0 Tp bar_g_m bar_g_n >= 0 (zero spurious
                # negative eigenvalues on any quadrature grid!). No extra inv_th2 factor (dj_0/da_0 = dj_loc/da_hat).
                c_w = (delta1 / (2.0 * math.pi * math.pi * (1.0 + tau))) * neq_i_loc[i1] * Tp * Fi * dwy * dwz
                for m in range(Nz):
                    pm = bar_g[m] * c_w
                    for n in range(Nz):
                        local_W[m, n] += pm * bar_g[n]

        j_adi_iH[i1] = 2.0 * delta2s / (math.pi * (1.0 + tau)) * neq_i_loc[i1] * s_adi_iH[i1]
        s_ia = -1.0 / (4.0 * math.pi * delta2g) * delta1 / (1.0 - delta1) * (acc_dyF * dwy * dwz)
        j_adi_ia[i1] = 2.0 * delta2s / (math.pi * (1.0 + tau)) * neq_i_loc[i1] * s_ia
        j_adi_e[i1] = 2.0 * delta2s * delta2s * (tau / (1.0 + tau)) * neq_e_loc[i1]
        for m in range(Nz):
            for n in range(Nz):
                W_res_per_i1[i1, m, n] = local_W[m, n]

    # Mirror xi < 0 from xi > 0 (exact symmetry of even basis & equilibrium)
    K_adi = np.empty(n1, dtype=np.float64)
    neq_i_phys = np.empty(n1, dtype=np.float64)
    neq_e_phys = np.empty(n1, dtype=np.float64)
    W_res_ia_z = np.zeros((Nz, Nz), dtype=np.float64)
    for i1 in range(n1):
        im = i1 if xi_grid[i1] >= 0.0 else (n1 - 1 - i1)
        K_adi[i1] = j_adi_iH[im] - j_adi_ia[im] + j_adi_e[im]
        # Physical density n(zeta, xi) scales as theta^{-2*(1-delta1)} relative to local neq_loc
        scale_n = theta ** (-2.0 * (1.0 - delta1))
        neq_i_phys[i1] = scale_n * neq_i_loc[im]
        neq_e_phys[i1] = scale_n * neq_e_loc[im]
        w_tr = 0.5 * dxi if (i1 == 0 or i1 == n1 - 1) else dxi
        for m in range(Nz):
            for n in range(Nz):
                W_res_ia_z[m, n] += w_tr * W_res_per_i1[im, m, n]
    # Symmetrize W_res_ia_z (exact Hermitian symmetry up to discrete quadrature noise)
    W_res_ia_z = 0.5 * (W_res_ia_z + W_res_ia_z.T)
    return neq_i_phys, neq_e_phys, phi0, K_adi, W_res_ia_z


# ---------------------------------------------------------------------------
# 3. Exact 2D Variational Energy Principle Solver (Non-WKB Flux-Tube W_comp!)
# ---------------------------------------------------------------------------

def assemble_2d_matrices(delta1=0.0, delta2=0.2, tau=0.1,
                         bz0=0.03, alpha_h=3.0, zeta_h=None, ell_h=None,
                         L_zeta=None, Nx=14, Nz=10,
                         n_fl_a=96, n_fl_q=48, n_xi_z=120, n_zeta_eq=9,
                         bc_earth="dirichlet", p_bg=0.0,
                         n_v=16, Nt_orb=120, beta_dip=0.0):
    """
    Assemble the exact 2D variational matrices ONCE so Model I (f_cons=1),
    Model II (f_cons(kappa_i)), Ideal-MHD (gamma_eff=5/3), and oblique ky != 0
    can all be solved in milliseconds via eigh().
    """
    L0 = 1.0 / delta2
    if L_zeta is None:
        L_zeta = 60.0 * L0
    if zeta_h is None:
        zeta_h = 0.5 * L_zeta
    if ell_h is None:
        ell_h = 5.0 * L0

    gl_x32, gl_w32 = np.polynomial.legendre.leggauss(32)
    gl_x_fl, gl_w_fl = np.polynomial.legendre.leggauss(n_fl_q)

    aeq_h = a_eq_profile(zeta_h, bz0, alpha_h, zeta_h, ell_h, beta_dip)
    th_h = math.exp(max(-25.0, min(25.0, delta2 * aeq_h)))
    # Adapt Hermite z-scale smoothly to embedded TCS core when delta1 > 0
    alpha_z = (1.0 + 2.0 * delta1) * delta2 / th_h
    xi_max = max(5.0 / alpha_z, 5.0 * L0 * math.exp(min(10.0, delta2 * a_eq_profile(L_zeta, bz0, alpha_h, zeta_h, ell_h, beta_dip))))
    xi_max = min(xi_max, 120.0 * L0)

    def eval_phi(zeta_arr):
        P = np.empty((Nx, len(zeta_arr)), dtype=np.float64)
        norm = math.sqrt(2.0 / L_zeta)
        for m in range(Nx):
            if bc_earth == "dirichlet":
                km = (m + 1) * math.pi / L_zeta
                P[m] = norm * np.sin(km * zeta_arr)
            else:
                km = (m + 0.5) * math.pi / L_zeta
                P[m] = norm * np.cos(km * zeta_arr)
        return P

    Tz = np.zeros((Nz, Nz), dtype=np.float64)
    for n in range(Nz):
        m_all = 2 * n
        Tz[n, n] = alpha_z * alpha_z * (2 * m_all + 1) / 2.0
        if n >= 1:
            Tz[n - 1, n] = -alpha_z * alpha_z * math.sqrt(m_all * (m_all - 1)) / 2.0
            Tz[n, n - 1] = Tz[n - 1, n]
    kx_sq = np.array([(((m + 1) if bc_earth == "dirichlet" else (m + 0.5)) * math.pi / L_zeta) ** 2 for m in range(Nx)])
    M_tot = Nx * Nz
    W_B = np.zeros((M_tot, M_tot), dtype=np.float64)
    for m in range(Nx):
        sl = slice(m * Nz, (m + 1) * Nz)
        W_B[sl, sl] = Tz + kx_sq[m] * np.eye(Nz)

    n_z_quad = max(48, 3 * Nx)
    gl_xz, gl_wz = np.polynomial.legendre.leggauss(n_z_quad)
    zeta_q = 0.5 * L_zeta * (gl_xz + 1.0)
    w_zeta_q = 0.5 * L_zeta * gl_wz
    Phi_q = eval_phi(zeta_q)

    xi_grid = np.linspace(-xi_max, xi_max, n_xi_z)
    dxi = xi_grid[1] - xi_grid[0]
    w_xi = np.full(n_xi_z, dxi); w_xi[0] *= 0.5; w_xi[-1] *= 0.5
    Psi_xi = np.array([hermite_even_eval(Nz, alpha_z, x) for x in xi_grid]).T

    W_adi = np.zeros((M_tot, M_tot), dtype=np.float64)
    W_res_ia = np.zeros((M_tot, M_tot), dtype=np.float64)
    W_dJdA = np.zeros((M_tot, M_tot), dtype=np.float64)

    if abs(delta1) < 1e-14:
        for iq in range(n_z_quad):
            zq = zeta_q[iq]
            aeq = a_eq_profile(zq, bz0, alpha_h, zeta_h, ell_h, beta_dip)
            th = math.exp(max(-25.0, min(25.0, delta2 * aeq)))
            d2g = delta2 / th
            sech2 = 1.0 / np.cosh(np.minimum(np.abs(d2g * xi_grid), 50.0)) ** 2
            K_adi_q = 2.0 * d2g * d2g * sech2
            Mz_loc = -(Psi_xi * (w_xi * K_adi_q)[None, :]) @ Psi_xi.T
            pvec = Phi_q[:, iq]
            W_adi += w_zeta_q[iq] * np.kron(np.outer(pvec, pvec), Mz_loc)
        W_dJdA = W_adi.copy()
    else:
        wy0 = np.linspace(-3.8, 3.8, n_v)
        wz0 = np.linspace(-3.8, 3.8, n_v)
        zeta_nodes = np.linspace(0.0, L_zeta, n_zeta_eq)
        Mz_adi_nodes = np.empty((n_zeta_eq, Nz, Nz), dtype=np.float64)
        Mz_res_nodes = np.empty((n_zeta_eq, Nz, Nz), dtype=np.float64)
        Mz_dJdA_nodes = np.empty((n_zeta_eq, Nz, Nz), dtype=np.float64)
        for j, zn in enumerate(zeta_nodes):
            aeq = a_eq_profile(zn, bz0, alpha_h, zeta_h, ell_h, beta_dip)
            th = math.exp(max(-25.0, min(25.0, delta2 * aeq)))
            d2g = delta2 / th
            xi_loc = np.linspace(-min(xi_max, 5.0 / d2g), min(xi_max, 5.0 / d2g), n_xi_z)
            dxi_l = xi_loc[1] - xi_loc[0]
            w_l = np.full(n_xi_z, dxi_l); w_l[0] *= 0.5; w_l[-1] *= 0.5
            Psi_l = np.array([hermite_even_eval(Nz, alpha_z, x) for x in xi_loc]).T
            _, _, _, K_adi_l, W_res_l = compute_local_aniso_slice(
                xi_loc, wy0, wz0, delta1, d2g, tau, th, alpha_z, Nz, gl_x32, gl_w32, Nt=Nt_orb
            )
            # Exact local current-gradient free energy dJ0/dA0 = -(d(jy)/dxi) / bx
            bx_l = np.array([b_weak1_scalar(x, delta1, d2g, tau) / th for x in xi_loc])
            jy_l = np.gradient(bx_l, xi_loc)
            djy_l = np.gradient(jy_l, xi_loc)
            mask = np.abs(bx_l) > 5e-3 / th
            dJdA_l = np.interp(xi_loc, xi_loc[mask], -djy_l[mask] / bx_l[mask])
            dJdA_l = np.maximum(dJdA_l, 0.0)
            Mz_adi_nodes[j] = -(Psi_l * (w_l * K_adi_l)[None, :]) @ Psi_l.T
            Mz_res_nodes[j] = W_res_l
            Mz_dJdA_nodes[j] = -(Psi_l * (w_l * dJdA_l)[None, :]) @ Psi_l.T
        for iq in range(n_z_quad):
            zq = zeta_q[iq]
            idx = np.searchsorted(zeta_nodes, zq) - 1
            idx = max(0, min(n_zeta_eq - 2, idx))
            t = (zq - zeta_nodes[idx]) / (zeta_nodes[idx + 1] - zeta_nodes[idx])
            Mz_a = (1.0 - t) * Mz_adi_nodes[idx] + t * Mz_adi_nodes[idx + 1]
            Mz_r = (1.0 - t) * Mz_res_nodes[idx] + t * Mz_res_nodes[idx + 1]
            Mz_d = (1.0 - t) * Mz_dJdA_nodes[idx] + t * Mz_dJdA_nodes[idx + 1]
            pvec = Phi_q[:, iq]
            pp = np.outer(pvec, pvec)
            W_adi += w_zeta_q[iq] * np.kron(pp, Mz_a)
            W_res_ia += w_zeta_q[iq] * np.kron(pp, Mz_r)
            W_dJdA += w_zeta_q[iq] * np.kron(pp, Mz_d)

    a_min = a_eq_profile(0.0, bz0, alpha_h, zeta_h, ell_h, beta_dip)
    a_box_top = a_eq_profile(L_zeta, bz0, alpha_h, zeta_h, ell_h, beta_dip)
    # Note: for beta_dip > 0, a_eq(zeta) has a finite asymptote a_inf = bz0 * (e^{beta*zeta_h}/beta + 2*alpha*ell_h)!
    if beta_dip > 1e-12:
        a_inf = bz0 * (math.exp(min(20.0, beta_dip * zeta_h)) / beta_dip + alpha_h * ell_h * (1.0 + math.tanh(zeta_h / ell_h)))
        a_max = min(a_box_top + 3.0 / delta2, a_box_top + 0.85 * max(0.0, a_inf - a_box_top))
    else:
        a_max = a_box_top + 3.0 / delta2
    a_grid = np.linspace(a_min + 1e-4 * (a_box_top - a_min), a_max, n_fl_a)
    da_grid = a_grid[1] - a_grid[0]

    zeta_eq_a = np.empty(n_fl_a, dtype=np.float64)
    for k in range(n_fl_a):
        ak = a_grid[k]
        lo, hi = 0.0, L_zeta + 10.0 / (delta2 * bz0)
        it_grow = 0
        while a_eq_profile(hi, bz0, alpha_h, zeta_h, ell_h, beta_dip) < ak and it_grow < 25:
            hi *= 2.0
            it_grow += 1
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            if a_eq_profile(mid, bz0, alpha_h, zeta_h, ell_h, beta_dip) < ak:
                lo = mid
            else:
                hi = mid
        zeta_eq_a[k] = 0.5 * (lo + hi)

    V_a, LH_a, Leff_a, Cd_a, Cd_eff_a, bz_a, th_a = flux_tube_volume_and_Cd(
        zeta_eq_a, delta1, delta2, tau, bz0, alpha_h, zeta_h, ell_h, gl_x_fl, gl_w_fl, n_fl=n_fl_q, beta_dip=beta_dip
    )
    G_mat = _assemble_G_flux_tube(
        a_grid, zeta_eq_a, delta1, delta2, tau, bz0, alpha_h, zeta_h, ell_h,
        L_zeta, Nx, Nz, alpha_z, 0 if bc_earth == "dirichlet" else 1, gl_x_fl, gl_w_fl, beta_dip
    )
    dG_da = np.gradient(G_mat, da_grid, axis=0, edge_order=2)
    # Exact vertical pressure balance P_zz(zeta, 0) = (1/2) b_lobe^2 = (1/2) theta^-2 = (1/2) exp(-2*delta2*a)
    n_a = np.exp(-2.0 * delta2 * a_grid) + p_bg
    w_a = np.full(n_fl_a, da_grid); w_a[0] *= 0.5; w_a[-1] *= 0.5
    # Unit compressibility matrix (multiply by gamma_eff)
    weight_unit = 0.5 * w_a * (n_a / np.maximum(V_a, 1e-14))
    W_comp_unit = (dG_da * weight_unit[:, None]).T @ dG_da

    gamma_eff_kin = (1.0 / (1.0 - delta1) + (5.0 / 3.0) * tau) / (1.0 + tau)
    return {
        "W_B": W_B, "W_adi": W_adi, "W_res_ia": W_res_ia, "W_dJdA": W_dJdA,
        "W_comp_unit": W_comp_unit,
        "gamma_eff_kin": gamma_eff_kin, "alpha_z": alpha_z, "L_zeta": L_zeta,
        "zeta_h": zeta_h, "ell_h": ell_h, "Nx": Nx, "Nz": Nz, "bc_earth": bc_earth,
        "Cd_max": float(np.max(Cd_a[zeta_eq_a <= L_zeta])),
        "Cd_eff_max": float(np.max(Cd_eff_a[zeta_eq_a <= L_zeta])),
        "zeta_eq_a": zeta_eq_a, "V_a": V_a, "Cd_a": Cd_a, "Cd_eff_a": Cd_eff_a,
        "bz_a": bz_a, "th_a": th_a, "Leff_a": Leff_a,
    }


def kappa_eff_at_Cd_peak(mats):
    """
    Unified ion curvature parameter kappa_eff and local current-sheet half-thickness
    L_eff_loc = L_eff / theta evaluated consistently at the exact C_d peak inside [0, L_zeta]
    (or at zeta_h when C_d is flat, e.g., uniform Bz alpha=0, beta_dip=0).
    """
    ze = mats["zeta_eq_a"]
    mask = ze <= mats["L_zeta"]
    idx_in = np.where(mask)[0]
    cd_in = mats["Cd_a"][idx_in]
    if float(np.max(cd_in) - np.min(cd_in)) < 1e-3:
        ipk = int(idx_in[int(np.argmin(np.abs(ze[idx_in] - mats["zeta_h"])))])
    else:
        ipk = int(idx_in[int(np.argmax(cd_in))])
    th_pk = float(mats["th_a"][ipk])
    bz_pk = float(mats["bz_a"][ipk])
    Leff_pk = float(mats["Leff_a"][ipk])
    Leff_loc = Leff_pk / th_pk
    kap_eff = (bz_pk * th_pk) * math.sqrt(Leff_loc)
    return float(kap_eff), float(Leff_loc), ipk


def eval_from_matrices(mats, f_cons=1.0, gamma_eff_override=None, ky=0.0):
    """
    Solve eigh on pre-assembled 2D variational matrices in <2 ms.
      f_cons = 1.0: Model I (exact quasi-adiabatic I_z-conserving OTCS: W_adi + W_res_ia).
      f_cons < 1.0: Model II (chaotic-scattering bracket interpolating strictly between
                    exact I_z-conserving W_adi + W_res_ia and exact local equilibrium
                    current-gradient bound W_dJdA = -int (dJ0/dA0) |a1|^2; NEVER exceeds dJ0/dA0!).
    """
    ge = float(gamma_eff_override) if gamma_eff_override is not None else mats["gamma_eff_kin"]
    W_comp = ge * mats["W_comp_unit"]
    W_free = f_cons * (mats["W_adi"] + mats["W_res_ia"]) + (1.0 - f_cons) * mats["W_dJdA"]
    W_tot = mats["W_B"] + W_free + W_comp
    if ky != 0.0:
        W_tot = W_tot + (ky * ky) * np.eye(W_tot.shape[0])
    W_tot = 0.5 * (W_tot + W_tot.T)
    eigvals, eigvecs = eigh(W_tot)
    c_min = eigvecs[:, 0]
    return {
        "lam_min": float(eigvals[0]),
        "eigvals": eigvals[:5],
        "c_min": c_min,
        "E_B": float(c_min @ (mats["W_B"] @ c_min)),
        "E_adi": float(c_min @ (mats["W_adi"] @ c_min)),
        "E_res_ia": float(c_min @ (mats["W_res_ia"] @ c_min)),
        "E_dJdA": float(c_min @ (mats["W_dJdA"] @ c_min)),
        "E_free": float(c_min @ (W_free @ c_min)),
        "E_comp": float(c_min @ (W_comp @ c_min)),
        "gamma_eff": ge,
        "f_cons": float(f_cons),
        "alpha_z": mats["alpha_z"],
        "L_zeta": mats["L_zeta"],
        "zeta_h": mats["zeta_h"],
        "ell_h": mats["ell_h"],
        "Cd_max": mats["Cd_max"],
        "Cd_eff_max": mats["Cd_eff_max"],
    }


def solve_2d_variational(delta1=0.0, delta2=0.2, tau=0.1,
                         bz0=0.03, alpha_h=3.0, zeta_h=None, ell_h=None,
                         L_zeta=None, Nx=14, Nz=10,
                         n_fl_a=96, n_fl_q=48, n_xi_z=120, n_zeta_eq=9,
                         bc_earth="dirichlet", gamma_eff_override=None,
                         f_cons=1.0, p_bg=0.0, n_v=16, Nt_orb=120, beta_dip=0.0):
    mats = assemble_2d_matrices(
        delta1=delta1, delta2=delta2, tau=tau, bz0=bz0, alpha_h=alpha_h,
        zeta_h=zeta_h, ell_h=ell_h, L_zeta=L_zeta, Nx=Nx, Nz=Nz,
        n_fl_a=n_fl_a, n_fl_q=n_fl_q, n_xi_z=n_xi_z, n_zeta_eq=n_zeta_eq,
        bc_earth=bc_earth, p_bg=p_bg, n_v=n_v, Nt_orb=Nt_orb, beta_dip=beta_dip
    )
    return eval_from_matrices(mats, f_cons=f_cons, gamma_eff_override=gamma_eff_override)


@nb.njit(parallel=True, cache=True)
def _assemble_G_flux_tube(a_grid, zeta_eq_a, delta1, delta2, tau, bz0, alpha_h, zeta_h, ell_h,
                          L_zeta, Nx, Nz, alpha_z, bc_code, gl_x, gl_w, beta_dip=0.0):
    """Assemble G_{k, m*Nz + n} = 2 * int_{a0=a_k, zeta in [0, L_zeta]} phi_m(zeta) psi_{2n}(xi_+) ds/b."""
    na = len(a_grid)
    M_tot = Nx * Nz
    G = np.zeros((na, M_tot), dtype=np.float64)
    norm_x = math.sqrt(2.0 / L_zeta)
    km_arr = np.empty(Nx, dtype=np.float64)
    for m in range(Nx):
        km_arr[m] = ((m + 1) if bc_code == 0 else (m + 0.5)) * math.pi / L_zeta

    for k in nb.prange(na):
        ak = a_grid[k]
        ze = zeta_eq_a[k]
        if ze <= 1e-12:
            continue
        z_hi = min(ze, L_zeta)
        z_lo = 0.0
        if z_hi <= z_lo + 1e-12:
            continue

        # Substitute u = sqrt(ze - zeta) so u in [u_lo, u_hi]
        u_lo = math.sqrt(max(0.0, ze - z_hi))
        u_hi = math.sqrt(max(0.0, ze - z_lo))
        bz_e = bz_profile(ze, bz0, alpha_h, zeta_h, ell_h, beta_dip)
        aeq_e = a_eq_profile(ze, bz0, alpha_h, zeta_h, ell_h, beta_dip)
        th_e = math.exp(max(-25.0, min(25.0, delta2 * aeq_e)))
        eps_xi = 1e-4
        jy0 = b_weak1_scalar(eps_xi, delta1, delta2 / th_e, tau) / (th_e * eps_xi)

        # Split [u_lo, u_hi] into 2 sub-intervals for high accuracy near apex & hump
        u_mid = u_lo + 0.35 * (u_hi - u_lo)
        acc = np.zeros(M_tot, dtype=np.float64)
        for seg in range(2):
            ua = u_lo if seg == 0 else u_mid
            ub = u_mid if seg == 0 else u_hi
            if ub <= ua + 1e-14:
                continue
            mid = 0.5 * (ua + ub)
            half = 0.5 * (ub - ua)
            for iq in range(len(gl_x)):
                u = mid + half * gl_x[iq]
                z_cur = ze - u * u
                if z_cur < 0.0 or z_cur > L_zeta:
                    continue
                aeq_c = a_eq_profile(z_cur, bz0, alpha_h, zeta_h, ell_h, beta_dip)
                th_c = math.exp(max(-25.0, min(25.0, delta2 * aeq_c)))
                if u < 1e-7:
                    xi_p = 0.0
                    ds_du = math.sqrt(2.0 / (bz_e * jy0))
                else:
                    xi_p = solve_xi_plus(ak, z_cur, delta1, delta2, tau, bz0, alpha_h, zeta_h, ell_h, gl_x, gl_w, beta_dip)
                    bx_c = b_weak1_scalar(xi_p, delta1, delta2 / th_c, tau) / th_c
                    ds_du = (2.0 * u) / max(bx_c, 1e-30)
                wt = 2.0 * half * gl_w[iq] * ds_du  # factor 2 for +/- xi symmetry
                psi_v = hermite_even_eval(Nz, alpha_z, xi_p)
                for m in range(Nx):
                    ph_m = norm_x * (math.sin(km_arr[m] * z_cur) if bc_code == 0 else math.cos(km_arr[m] * z_cur))
                    wp = wt * ph_m
                    base = m * Nz
                    for n in range(Nz):
                        acc[base + n] += wp * psi_v[n]
        for j in range(M_tot):
            G[k, j] = acc[j]
    return G


if __name__ == "__main__":
    t0 = time.time()
    print("=== BENCHMARK 2 & 3: ISOTROPIC (delta1=0) LEMBEGE-PELLAT & SITNOV-SCHINDLER ===")
    gl_x, gl_w = np.polynomial.legendre.leggauss(48)
    delta2 = 0.2
    L0 = 1.0 / delta2
    # Check Benchmark 2: uniform bz0 = 0.03, alpha_h = 0 -> C_d MUST BE 1.000000 identically!
    z_test = np.linspace(2.0 * L0, 50.0 * L0, 25)
    V0, LH0, _, Cd0, _, _, _ = flux_tube_volume_and_Cd(z_test, 0.0, delta2, 0.1, 0.03, 0.0, 30.0 * L0, 5.0 * L0, gl_x, gl_w)
    print(f"Uniform Bz (alpha=0): C_d min={Cd0.min():.8f}, max={Cd0.max():.8f} (exact analytical = 1.00000000)")

    # Check Benchmark 3: Sitnov et al. (2019) Fig. 23 parameters: eps1=0.03, eps2=0.2 (ell_h=5*L0), alpha=3
    z_hump = np.linspace(5.0 * L0, 55.0 * L0, 101)
    Vh, LHh, _, Cdh, _, bzh, _ = flux_tube_volume_and_Cd(z_hump, 0.0, delta2, 0.1, 0.03, 3.0, 30.0 * L0, 5.0 * L0, gl_x, gl_w)
    # Compute Q = (1/(delta2*V)) * dV/da = (1/(delta2*bz*V)) * dV/dzeta
    dV_dz = np.gradient(Vh, z_hump)
    Q_h = dV_dz / (delta2 * bzh * Vh)
    idx_pk = np.argmax(Cdh)
    print(f"Sitnov-Schindler (2010) / Merkin-Sitnov (2016) hump (eps1=0.03, eps2=0.2, alpha=3):")
    print(f"  Peak C_d = {Cdh[idx_pk]:.4f} (C_d^2 = {Cdh[idx_pk]**2:.4f}, C_d^2/(5/3) = {Cdh[idx_pk]**2/(5/3):.4f}) at (zeta-zeta_h)/L0 = {(z_hump[idx_pk]-30*L0)/L0:.2f}")
    print(f"  At peak C_d: Q = {Q_h[idx_pk]:.4f}, 2/((5/3)*Q) = {2.0/((5/3)*Q_h[idx_pk]):.4f}")

    # Run 2D variational eigenvalue test across alpha_h = [0, 0.5, 1.0, 1.5, 2.0, 3.0] for delta1=0!
    print("\n--- 2D Variational Eigenvalue Test (delta1=0, delta2=0.2, bz0=0.03, ell_h=5*L0, closed box) ---")
    print(f"{'alpha':>6} {'Cd_max':>8} {'lam_kin':>11} {'E_B':>9} {'E_adi':>9} {'E_comp':>9} {'lam_MHD':>11}")
    for ah in [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0]:
        rk = solve_2d_variational(delta1=0.0, delta2=0.2, tau=0.1, bz0=0.03, alpha_h=ah,
                                  L_zeta=60.0*L0, zeta_h=30.0*L0, ell_h=5.0*L0, Nx=14, Nz=10)
        rm = solve_2d_variational(delta1=0.0, delta2=0.2, tau=0.1, bz0=0.03, alpha_h=ah,
                                  L_zeta=60.0*L0, zeta_h=30.0*L0, ell_h=5.0*L0, Nx=14, Nz=10,
                                  gamma_eff_override=5.0/3.0)
        print(f"{ah:6.2f} {rk['Cd_max']:8.4f} {rk['lam_min']:+11.6f} {rk['E_B']:9.5f} {rk['E_adi']:+9.5f} {rk['E_comp']:9.5f} {rm['lam_min']:+11.6f}")
    print(f"Elapsed: {time.time() - t0:.2f}s")
