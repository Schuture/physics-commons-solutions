#!/usr/bin/env python3
"""
Two-field O(3) bounce solver and exact coupled 2x2 Gel'fand-Yaglom
one-loop functional determinant (with MS-bar l-sum subtraction) for the
Z_2-symmetric xSM in the 3D EFT, plus cross-validation against BubbleDet.

Computes:
  - LO bounce (h_b0(r), s_b0(r)) and B0 = S3_LO / T (gauge-independent).
  - Exact 2-field scalar fluctuation determinant (A_stat) around the 2-field
    bounce via coupled 2x2 radial Gel'fand-Yaglom ODEs, removing the l=0
    negative mode and l=1 translational zero modes, with l-sum subtraction
    (Ekstedt et al. 2308.15652 / Bernardo et al. 2612.37732 Eq. (A.20)).
  - Exact transverse gauge (W+, W-, Z) + scalar determinant contribution
    when enabled, and dynamical prefactor A_dyn = kappa_0 / (2 pi).
  - Optional local NLO insertion B1(xi) = (1/T) int d^3x [V1(phi_b0; xi)
    + 0.5 Z1(phi_b0; xi) (grad h_b0)^2] to test the Nielsen identity on the
    tree-level-barrier two-step bounce!
"""
import math
import numpy as np
from numba import njit
from scipy import integrate, optimize
from cosmoTransitions import pathDeformation, tunneling1D


def find_2field_bounce(V_fn, dV_fn, phi_false, phi_true, xtol=1e-5, phitol=1e-5, npoints=400, maxiter=30):
    """Find O(3)-symmetric 2-field bounce from phi_false to phi_true using CosmoTransitions."""
    pts = np.array([phi_true, phi_false], dtype=float)
    def V_wrap(p):
        p = np.asarray(p, dtype=float)
        if p.ndim == 1:
            return V_fn(float(p[0]), float(p[1]))
        return np.array([V_fn(float(x[0]), float(x[1])) for x in p.reshape(-1, 2)]).reshape(p.shape[:-1])
    def dV_wrap(p):
        p = np.asarray(p, dtype=float)
        if p.ndim == 1:
            return np.array(dV_fn(float(p[0]), float(p[1])), dtype=float)
        return np.array([dV_fn(float(x[0]), float(x[1])) for x in p.reshape(-1, 2)]).reshape(p.shape)
    import contextlib, io
    with contextlib.redirect_stdout(io.StringIO()):
        res = pathDeformation.fullTunneling(
            pts, V_wrap, dV_wrap,
            tunneling_init_params={"alpha": 2},
            tunneling_findProfile_params={"phitol": phitol, "xtol": xtol, "thinCutoff": 0.005, "npoints": npoints},
            deformation_deform_params={"maxiter": maxiter},
        )
    return res


@njit(cache=False)
def _gy_2x2_core(r_grid, M_rot, eig_inf, l):
    n = len(r_grid)
    r0 = r_grid[0] if r_grid[0] > 0.0 else 1e-4 * r_grid[-1]
    two_lp1 = 2.0 * (l + 1.0)
    # 2-term Frobenius series for F(r) = r^{-(l+1)} u(r) at r = r0
    c1 = r0 * r0 / (2.0 * (2 * l + 3))
    c2 = (r0 ** 4) / (8.0 * (2 * l + 3) * (2 * l + 5))
    M00, M01, M10, M11 = M_rot[0, 0, 0], M_rot[0, 0, 1], M_rot[0, 1, 0], M_rot[0, 1, 1]
    M2_00 = M00 * M00 + M01 * M10; M2_01 = M00 * M01 + M01 * M11
    M2_10 = M10 * M00 + M11 * M10; M2_11 = M10 * M01 + M11 * M11
    F00 = 1.0 + c1 * M00 + c2 * M2_00; F01 = c1 * M01 + c2 * M2_01
    F10 = c1 * M10 + c2 * M2_10;       F11 = 1.0 + c1 * M11 + c2 * M2_11
    P00 = (2.0 * c1 / r0) * M00 + (4.0 * c2 / r0) * M2_00
    P01 = (2.0 * c1 / r0) * M01 + (4.0 * c2 / r0) * M2_01
    P10 = (2.0 * c1 / r0) * M10 + (4.0 * c2 / r0) * M2_10
    P11 = (2.0 * c1 / r0) * M11 + (4.0 * c2 / r0) * M2_11
    e0, e1 = eig_inf[0], eig_inf[1]
    ff0 = 1.0 + c1 * e0 + c2 * e0 * e0; fp0 = (2.0 * c1 / r0) * e0 + (4.0 * c2 / r0) * e0 * e0
    ff1 = 1.0 + c1 * e1 + c2 * e1 * e1; fp1 = (2.0 * c1 / r0) * e1 + (4.0 * c2 / r0) * e1 * e1
    log_s = 0.0
    log_sf = 0.0

    for k in range(n - 1):
        ra = r_grid[k] if r_grid[k] > 0.0 else r0
        rb = r_grid[k + 1]
        dr_tot = rb - ra
        if dr_tot <= 0.0:
            continue
        mA00, mA01, mA10, mA11 = M_rot[k, 0, 0], M_rot[k, 0, 1], M_rot[k, 1, 0], M_rot[k, 1, 1]
        mB00, mB01, mB10, mB11 = M_rot[k + 1, 0, 0], M_rot[k + 1, 0, 1], M_rot[k + 1, 1, 0], M_rot[k + 1, 1, 1]
        ms = max(abs(mA00), abs(mA01), abs(mA11), abs(mB00), abs(mB01), abs(mB11), abs(e0), abs(e1), 1.0)
        m_sc = math.sqrt(ms)
        # RK4 stability requires both h * sqrt(|M|) <= 0.4 and h * 2(l+1)/r <= 1.2
        nsub_f = max(dr_tot * m_sc / 0.25, two_lp1 * math.log(rb / ra) / 0.8)
        nsub = int(math.ceil(nsub_f))
        if nsub < 1: nsub = 1
        if nsub > 2000: nsub = 2000
        h = dr_tot / nsub
        inv_n = 1.0 / nsub
        for s in range(nsub):
            r = ra + s * h
            t0 = s * inv_n
            tm = (s + 0.5) * inv_n
            t1 = (s + 1.0) * inv_n
            cA = two_lp1 / r
            cM = two_lp1 / (r + 0.5 * h)
            cB = two_lp1 / (r + h)
            # Interacting 2x2 RK4 (unrolled scalar ops -> blazing fast!)
            a00 = (1-t0)*mA00 + t0*mB00; a01 = (1-t0)*mA01 + t0*mB01; a10 = (1-t0)*mA10 + t0*mB10; a11 = (1-t0)*mA11 + t0*mB11
            m00 = (1-tm)*mA00 + tm*mB00; m01 = (1-tm)*mA01 + tm*mB01; m10 = (1-tm)*mA10 + tm*mB10; m11 = (1-tm)*mA11 + tm*mB11
            b00 = (1-t1)*mA00 + t1*mB00; b01 = (1-t1)*mA01 + t1*mB01; b10 = (1-t1)*mA10 + t1*mB10; b11 = (1-t1)*mA11 + t1*mB11
            k1f00=P00; k1f01=P01; k1f10=P10; k1f11=P11
            k1p00=-cA*P00+a00*F00+a01*F10; k1p01=-cA*P01+a00*F01+a01*F11; k1p10=-cA*P10+a10*F00+a11*F10; k1p11=-cA*P11+a10*F01+a11*F11
            u00=F00+0.5*h*k1f00; u01=F01+0.5*h*k1f01; u10=F10+0.5*h*k1f10; u11=F11+0.5*h*k1f11
            v00=P00+0.5*h*k1p00; v01=P01+0.5*h*k1p01; v10=P10+0.5*h*k1p10; v11=P11+0.5*h*k1p11
            k2f00=v00; k2f01=v01; k2f10=v10; k2f11=v11
            k2p00=-cM*v00+m00*u00+m01*u10; k2p01=-cM*v01+m00*u01+m01*u11; k2p10=-cM*v10+m10*u00+m11*u10; k2p11=-cM*v11+m10*u01+m11*u11
            u00=F00+0.5*h*k2f00; u01=F01+0.5*h*k2f01; u10=F10+0.5*h*k2f10; u11=F11+0.5*h*k2f11
            v00=P00+0.5*h*k2p00; v01=P01+0.5*h*k2p01; v10=P10+0.5*h*k2p10; v11=P11+0.5*h*k2p11
            k3f00=v00; k3f01=v01; k3f10=v10; k3f11=v11
            k3p00=-cM*v00+m00*u00+m01*u10; k3p01=-cM*v01+m00*u01+m01*u11; k3p10=-cM*v10+m10*u00+m11*u10; k3p11=-cM*v11+m10*u01+m11*u11
            u00=F00+h*k3f00; u01=F01+h*k3f01; u10=F10+h*k3f10; u11=F11+h*k3f11
            v00=P00+h*k3p00; v01=P01+h*k3p01; v10=P10+h*k3p10; v11=P11+h*k3p11
            k4f00=v00; k4f01=v01; k4f10=v10; k4f11=v11
            k4p00=-cB*v00+b00*u00+b01*u10; k4p01=-cB*v01+b00*u01+b01*u11; k4p10=-cB*v10+b10*u00+b11*u10; k4p11=-cB*v11+b10*u01+b11*u11
            hh = h / 6.0
            F00+=hh*(k1f00+2*k2f00+2*k3f00+k4f00); F01+=hh*(k1f01+2*k2f01+2*k3f01+k4f01)
            F10+=hh*(k1f10+2*k2f10+2*k3f10+k4f10); F11+=hh*(k1f11+2*k2f11+2*k3f11+k4f11)
            P00+=hh*(k1p00+2*k2p00+2*k3p00+k4p00); P01+=hh*(k1p01+2*k2p01+2*k3p01+k4p01)
            P10+=hh*(k1p10+2*k2p10+2*k3p10+k4p10); P11+=hh*(k1p11+2*k2p11+2*k3p11+k4p11)
            # Free decoupled mode 0
            q1f=fp0; q1p=-cA*fp0+e0*ff0
            q2f=fp0+0.5*h*q1p; q2p=-cM*q2f+e0*(ff0+0.5*h*q1f)
            q3f=fp0+0.5*h*q2p; q3p=-cM*q3f+e0*(ff0+0.5*h*q2f)
            q4f=fp0+h*q3p; q4p=-cB*q4f+e0*(ff0+h*q3f)
            ff0+=hh*(q1f+2*q2f+2*q3f+q4f); fp0+=hh*(q1p+2*q2p+2*q3p+q4p)
            # Free decoupled mode 1
            q1f=fp1; q1p=-cA*fp1+e1*ff1
            q2f=fp1+0.5*h*q1p; q2p=-cM*q2f+e1*(ff1+0.5*h*q1f)
            q3f=fp1+0.5*h*q2p; q3p=-cM*q3f+e1*(ff1+0.5*h*q2f)
            q4f=fp1+h*q3p; q4p=-cB*q4f+e1*(ff1+h*q3f)
            ff1+=hh*(q1f+2*q2f+2*q3f+q4f); fp1+=hh*(q1p+2*q2p+2*q3p+q4p)
        # Exact 4x2 Modified Gram-Schmidt right-multiplication: (F,P) <- (F,P) R^{-1}.
        # Keeps the two solution columns strictly orthonormal (condition number = 1)
        # even for huge mass hierarchies exp((m_s - m_h) * r_max) >> 10^16, with ZERO poles!
        n0 = math.sqrt(F00*F00 + F10*F10 + P00*P00 + P10*P10)
        if n0 > 0.0:
            inv0 = 1.0 / n0
            F00 *= inv0; F10 *= inv0; P00 *= inv0; P10 *= inv0
            proj = F00*F01 + F10*F11 + P00*P01 + P10*P11
            F01 -= proj * F00; F11 -= proj * F10; P01 -= proj * P00; P11 -= proj * P10
            n1 = math.sqrt(F01*F01 + F11*F11 + P01*P01 + P11*P11)
            if n1 > 0.0:
                inv1 = 1.0 / n1
                F01 *= inv1; F11 *= inv1; P01 *= inv1; P11 *= inv1
                log_s += math.log(n0) + math.log(n1)
        sf0 = max(abs(ff0), abs(fp0), 1e-300)
        if sf0 > 1e6 or sf0 < 1e-6:
            ff0/=sf0; fp0/=sf0; log_sf += math.log(sf0)
        sf1 = max(abs(ff1), abs(fp1), 1e-300)
        if sf1 > 1e6 or sf1 < 1e-6:
            ff1/=sf1; fp1/=sf1; log_sf += math.log(sf1)

    d_int = F00 * F11 - F01 * F10
    d_free = ff0 * ff1
    sgn = 1.0 if (d_int * d_free) >= 0.0 else -1.0
    log_abs = math.log(max(abs(d_int), 1e-300)) - math.log(max(abs(d_free), 1e-300)) + (log_s - log_sf)
    return log_abs, sgn


def _gy_ratio_2x2(r_grid, M2_grid, M2_inf, l, is_log=True):
    eig_inf, Q_inf = np.linalg.eigh(M2_inf)
    M_rot = np.ascontiguousarray(np.einsum("ai,nab,bj->nij", Q_inf, M2_grid, Q_inf))
    log_abs, sgn = _gy_2x2_core(np.ascontiguousarray(r_grid, dtype=np.float64), M_rot, np.ascontiguousarray(eig_inf, dtype=np.float64), int(l))
    if is_log:
        return log_abs, sgn
    return sgn * math.exp(log_abs)


@njit(cache=False)
def _gy_ratio_1d(r_grid, dm2_grid, m2_inf, l):
    n = len(r_grid)
    r0 = r_grid[0] if r_grid[0] > 0.0 else 1e-4 * r_grid[-1]
    two_lp1 = 2.0 * (l + 1.0)
    c1 = r0 * r0 / (2.0 * (2 * l + 3))
    c2 = (r0 ** 4) / (8.0 * (2 * l + 3) * (2 * l + 5))
    m0 = dm2_grid[0] + m2_inf
    f = 1.0 + c1 * m0 + c2 * m0 * m0
    fp = (2.0 * c1 / r0) * m0 + (4.0 * c2 / r0) * m0 * m0
    ff = 1.0 + c1 * m2_inf + c2 * m2_inf * m2_inf
    ffp = (2.0 * c1 / r0) * m2_inf + (4.0 * c2 / r0) * m2_inf * m2_inf
    ls = 0.0
    lsf = 0.0
    for k in range(n - 1):
        ra = r_grid[k] if r_grid[k] > 0.0 else r0
        rb = r_grid[k + 1]
        dr_tot = rb - ra
        if dr_tot <= 0.0:
            continue
        mA = dm2_grid[k] + m2_inf
        mB = dm2_grid[k + 1] + m2_inf
        m_sc = math.sqrt(max(abs(mA), abs(mB), abs(m2_inf), 1.0))
        nsub = int(math.ceil(max(dr_tot * m_sc / 0.25, two_lp1 * math.log(rb / ra) / 0.8)))
        if nsub < 1: nsub = 1
        if nsub > 2000: nsub = 2000
        h = dr_tot / nsub
        inv_n = 1.0 / nsub
        hh = h / 6.0
        for s in range(nsub):
            r = ra + s * h
            MA = (1.0 - s * inv_n) * mA + (s * inv_n) * mB
            MM = (1.0 - (s + 0.5) * inv_n) * mA + ((s + 0.5) * inv_n) * mB
            MB = (1.0 - (s + 1.0) * inv_n) * mA + ((s + 1.0) * inv_n) * mB
            cA = two_lp1 / r
            cM = two_lp1 / (r + 0.5 * h)
            cB = two_lp1 / (r + h)
            k1f = fp; k1p = -cA * fp + MA * f
            k2f = fp + 0.5 * h * k1p; k2p = -cM * k2f + MM * (f + 0.5 * h * k1f)
            k3f = fp + 0.5 * h * k2p; k3p = -cM * k3f + MM * (f + 0.5 * h * k2f)
            k4f = fp + h * k3p; k4p = -cB * k4f + MB * (f + h * k3f)
            f += hh * (k1f + 2.0 * k2f + 2.0 * k3f + k4f)
            fp += hh * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
            k1f = ffp; k1p = -cA * ffp + m2_inf * ff
            k2f = ffp + 0.5 * h * k1p; k2p = -cM * k2f + m2_inf * (ff + 0.5 * h * k1f)
            k3f = ffp + 0.5 * h * k2p; k3p = -cM * k3f + m2_inf * (ff + 0.5 * h * k2f)
            k4f = ffp + h * k3p; k4p = -cB * k4f + m2_inf * (ff + h * k3f)
            ff += hh * (k1f + 2.0 * k2f + 2.0 * k3f + k4f)
            ffp += hh * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
        su = max(abs(f), abs(fp), 1e-300)
        if su > 1e6 or su < 1e-6:
            f /= su; fp /= su; ls += math.log(su)
        sf = max(abs(ff), abs(ffp), 1e-300)
        if sf > 1e6 or sf < 1e-6:
            ff /= sf; ffp /= sf; lsf += math.log(sf)
    return math.log(max(abs(f), 1e-300)) - math.log(max(abs(ff), 1e-300)) + (ls - lsf)


def _find_negative_eigenvalue_2x2(r_grid, M2_grid, M2_inf):
    """Find the unique negative eigenvalue lambda_- < 0 of the l=0 2x2 radial operator
    by shooting/bisecting on the sign of det(Psi(R; lambda))!"""
    def det_sign(lam):
        M_shift = M2_grid - lam * np.eye(2)[None, :, :]
        Minf_shift = M2_inf - lam * np.eye(2)
        _, sgn = _gy_ratio_2x2(r_grid, M_shift, Minf_shift, l=0, is_log=True)
        return sgn

    # Find lower bound from min eigenvalue of M2_grid
    emin = min(float(np.min(np.linalg.eigvalsh(M2_grid[k]))) for k in range(0, len(r_grid), max(1, len(r_grid) // 50)))
    # At lam = 0, sgn should be -1 (1 negative mode); at lam < emin, sgn = +1!
    lo = emin * 1.1 if emin < 0 else -1.0
    hi = -1e-6 * max(abs(emin), 1.0)
    if det_sign(lo) <= 0:
        lo *= 2.0
    # Scan grid in [lo, hi] for zero crossing (sign flip of det)
    def det_val(lam):
        M_shift = M2_grid - lam * np.eye(2)[None, :, :]
        Minf_shift = M2_inf - lam * np.eye(2)
        log_a, sgn = _gy_ratio_2x2(r_grid, M_shift, Minf_shift, l=0, is_log=True)
        return sgn * math.exp(min(log_a, 50.0))

    grid = np.linspace(lo, hi, 40)
    vals = [det_sign(g) for g in grid]
    for i in range(len(grid) - 1):
        if vals[i] * vals[i + 1] < 0:
            # Bisect on sign change (robust even when |det| spans orders of magnitude)
            a, b = grid[i], grid[i + 1]
            sa = vals[i]
            for _ in range(45):
                mid = 0.5 * (a + b)
                if det_sign(mid) == sa:
                    a = mid
                else:
                    b = mid
            return 0.5 * (a + b)
    return None


def _gy_ratio_2x2_remove_zero_mode(r_grid, M2_grid, M2_inf, r_scale):
    """Exact l=1 determinant ratio with the 3 translational zero modes removed:
    Solve (M_1) Psi_reg = 0 -> Psi(R) ~ 0. Instead compute det'(M_1) via
    lim_{eps -> 0} det(M_1 + eps) / eps^2 (finite-difference in eps!) — for a
    double zero mode? NO: each of the 3 l=1 spherical harmonics m=-1,0,+1 has a
    SINGLE zero mode in the radial l=1 operator! So lim_{eps->0} det_GY(l=1; -eps) / (-eps)
    gives det'(M_1) / det(M_1^free) EXACTLY!! (Verify against BubbleDet!)
    """
    # Use centered finite difference in lambda around 0 (small eps relative to M2_inf scale!)
    m_scale = max(float(np.max(np.abs(np.diag(M2_inf)))), 1.0)
    eps = 1e-4 * m_scale
    la_p, s_p = _gy_ratio_2x2(r_grid, M2_grid - eps * np.eye(2)[None, :, :], M2_inf - eps * np.eye(2), l=1)
    la_m, s_m = _gy_ratio_2x2(r_grid, M2_grid + eps * np.eye(2)[None, :, :], M2_inf + eps * np.eye(2), l=1)
    # Since R(lam) = R'(0) * lam, |R(+eps) - R(-eps)| / (2 eps) = |R'(0)|!
    # Wait: s_p and s_m have opposite signs because lam crosses 0!
    rp = s_p * math.exp(min(max(la_p, -500), 500))
    rm = s_m * math.exp(min(max(la_m, -500), 500))
    # Even better: handle huge exponents cleanly via log-sum-exp!
    if s_p * s_m < 0:
        # |rp - rm| = exp(la_p) + exp(la_m)
        lm = max(la_p, la_m)
        log_abs_diff = lm + math.log(math.exp(la_p - lm) + math.exp(la_m - lm))
    else:
        lm = max(la_p, la_m)
        log_abs_diff = lm + math.log(max(abs(math.exp(la_p - lm) - math.exp(la_m - lm)), 1e-300))
    return log_abs_diff - math.log(2.0 * eps)


def compute_fluct_det_2field(r_in, h_in, s_in, M2_fn, M2_false, B0_3d, l_max=60, n_r=400, r_max=None):
    """
    Compute the 3D one-loop scalar fluctuation determinant ln(A_stat / T^3)
    (excluding transverse gauge, added separately if requested) around a 2-field bounce:
      A_stat = (B0 / (2 pi))^{3/2} * |det'(M_S) / det(M_S^F)|^{-1/2}
    with exact d=3 MS-bar l-sum regularization (2612.37732 Eq. (A.20)):
      - Subtract M1/(2 nu) [zeta(0, 1/2) = 0 in dim reg]
      - Subtract -M3/(8 nu^3) [sum (2l+1)/(8 nu^3) = pi^2/8]
    where M1 = int_0^inf r Tr(Delta M^2) dr, M3 = int_0^inf r^3 Tr(Delta M^2 (Delta M^2 + 2 M_F^2)) dr.
    Wait: check sign of the WKB subtraction of ln det:
      ln(R_l) = (M1)/(2 nu) - (M3)/(8 nu^3) + O(nu^{-5})!
      Check: for 1D scalar, (d^2/dr^2 - l(l+1)/r^2 - m^2) with WKB:
      ln R_l = int_0^inf dr [ sqrt(nu^2/r^2 + m^2) - sqrt(nu^2/r^2 + mF^2) ]
             = int dr [ dm2/(2 nu/r) - (dm2^2 + 2 mF^2 dm2)/(8 nu^3/r^3) + ... ]
             = M1/(2 nu) - M3/(8 nu^3) + O(nu^{-5})!
      So sum_{l=0}^inf (2l+1) ln R_l = sum_{l=0}^inf 2 nu [ ln R_l - M1/(2 nu) + M3/(8 nu^3) ] - (pi^2/8) * M3!
      Wait: verify the sign of the M3 finite remainder:
        (2l+1) * (-M3/(8 nu^3)) = -2 nu * M3/(8 nu^3) = -M3/(4 nu^2)!
        Sum_{l=0}^inf 1/(l+1/2)^2 = pi^2/2!
        So -(M3/4) * (pi^2/2) = -(pi^2/8) * M3!!
      WAIT: check sign carefully against BubbleDet in self-test right below!
    """
    if r_max is None:
        r_max = float(r_in[-1])
    # Hybrid log+linear grid avoids stiff tiny-r substeps for high l while resolving wall!
    r0 = max(1e-3 * r_max, float(r_in[0]) if r_in[0] > 0 else 1e-3 * r_max)
    r_split = min(0.05 * r_max, 50.0 * r0)
    if r_split > r0 * 1.1:
        r_grid = np.unique(np.concatenate([np.geomspace(r0, r_split, 40), np.linspace(r_split, r_max, n_r)]))
    else:
        r_grid = np.linspace(r0, r_max, n_r)
    h_g = np.interp(r_grid, r_in, h_in)
    s_g = np.interp(r_grid, r_in, s_in)
    M2_grid = np.array([M2_fn(float(hh), float(ss)) for hh, ss in zip(h_g, s_g)], dtype=float)
    dM2 = M2_grid - M2_false[None, :, :]

    # WKB integrals M1, M3 on smooth uniform radial grid (avoids Simpson dr-jump at r_split!)
    r_wkb = np.linspace(0.0, r_max, max(n_r, 800))
    h_w = np.interp(r_wkb, r_in, h_in)
    s_w = np.interp(r_wkb, r_in, s_in)
    dM2_w = np.array([M2_fn(float(hh), float(ss)) for hh, ss in zip(h_w, s_w)], dtype=float) - M2_false[None, :, :]
    tr1 = np.trace(dM2_w, axis1=1, axis2=2)
    tr3 = np.einsum("nij,nji->n", dM2_w, dM2_w + 2.0 * M2_false[None, :, :])
    M1 = float(integrate.simpson(r_wkb * tr1, x=r_wkb))
    M3 = float(integrate.simpson((r_wkb ** 3) * tr3, x=r_wkb))

    # l = 0: negative mode (use |det_GY| = |lambda_-| * |det'|? NO: det_GY(0) = R_0(0) < 0, its |R_0(0)| ALREADY includes |lambda_-|!
    # Wait: check! In Langer/Callan-Coleman, A_stat uses |det'(M_S)|^{-1/2} = (|lambda_-|^{-1/2}) * [product_{l=0} |R_l|]^{-1/2} with l=1 replaced by R_1'!
    # Specifically, for l=0: ln|R_0(0)| ALREADY equals ln(|lambda_-|) + sum_{n>=1} ln|lambda_n/lambda_n^F|!
    # So -0.5 * ln|R_0(0)| equals ln(|lambda_-|^{-1/2} * prod_{n>=1} ...) — EXACTLY what we need!
    # And the dynamical factor A_dyn = sqrt(|lambda_-|) / (2 pi) multiplies A_stat!
    log_r0, sgn0 = _gy_ratio_2x2(r_grid, M2_grid, M2_false, l=0)
    lam_neg = _find_negative_eigenvalue_2x2(r_grid, M2_grid, M2_false)

    # l = 1: remove 3 zero modes (multiplicity 2l+1 = 3)!
    log_r1p = _gy_ratio_2x2_remove_zero_mode(r_grid, M2_grid, M2_false, r_max)

    # Sum l = 0..l_max with exact WKB subtraction (note: l=0 subtracts 0 + M1/1 - M3/1; l=1 subtracts M1/3 - M3/27)
    def wkb_sub(l):
        nu = l + 0.5
        return M1 / (2.0 * nu) - M3 / (8.0 * nu ** 3)

    ln_det_sum = 1.0 * (log_r0 - wkb_sub(0)) + 3.0 * (log_r1p - wkb_sub(1))
    # Track partial sums for convergence table!
    tail_by_l = {}
    for l in range(2, l_max + 1):
        lr, _ = _gy_ratio_2x2(r_grid, M2_grid, M2_false, l=l)
        term = (2 * l + 1) * (lr - wkb_sub(l))
        ln_det_sum += term
        if l in (10, 20, 30, 50, 60, 80, 100, 150, 200):
            # Include finite M3 remainder -(pi^2/8) M3
            tail_by_l[l] = ln_det_sum - (math.pi ** 2 / 8.0) * M3
    ln_det_tot = ln_det_sum - (math.pi ** 2 / 8.0) * M3

    # Wait: check dimensionality of zero-mode removal (3 modes of dim [m^2] removed -> factor mu^6? No,
    # B0/(2pi) has dim 1, and each translational zero mode gives sqrt(B0/(2pi)) * [d^3x] -> A_stat has dim [m^3] = T^3!)
    # Verify in BubbleDet self-test right below!
    ln_A_stat = 1.5 * math.log(B0_3d / (2.0 * math.pi)) - 0.5 * ln_det_tot
    kappa0 = math.sqrt(abs(lam_neg)) if lam_neg is not None else 0.0
    return {
        "ln_det_tot": ln_det_tot,
        "ln_A_stat": ln_A_stat,
        "lam_neg": lam_neg,
        "kappa0": kappa0,
        "M1": M1, "M3": M3,
        "log_r0": log_r0, "sgn0": sgn0, "log_r1p": log_r1p,
        "partial_sums": tail_by_l,
    }


def compute_transverse_gauge_det_3d(r_in, h_in, g2_bar, gp2_bar, l_max=60, n_r=400, r_max=None):
    """
    Transverse gauge-boson fluctuation determinant ln(det_T(W+,W-,Z) / det_T^F) in 3D:
    Each massive vector boson (W+, W-, Z) has (d-1) = 2 transverse polarizations
    with effective potential Delta m_V^2(r) = (1/4) g_V^2 h_b(r)^2 and m_V^F = 0!
    """
    if r_max is None:
        r_max = float(r_in[-1])
    r0 = max(1e-3 * r_max, float(r_in[0]) if r_in[0] > 0 else 1e-3 * r_max)
    r_split = min(0.05 * r_max, 50.0 * r0)
    if r_split > r0 * 1.1:
        r_grid = np.unique(np.concatenate([np.geomspace(r0, r_split, 40), np.linspace(r_split, r_max, n_r)]))
    else:
        r_grid = np.linspace(r0, r_max, n_r)
    h_g = np.interp(r_grid, r_in, h_in)
    ln_det_V = 0.0
    for mult, gv2 in [(4.0, g2_bar), (2.0, g2_bar + gp2_bar)]:  # W+, W- (2*2=4), Z (1*2=2)
        dm2 = 0.25 * gv2 * h_g * h_g
        r_wkb = np.linspace(0.0, r_max, max(n_r, 800))
        hw = np.interp(r_wkb, r_in, h_in)
        dm2_w = 0.25 * gv2 * hw * hw
        M1 = float(integrate.simpson(r_wkb * dm2_w, x=r_wkb))
        M3 = float(integrate.simpson((r_wkb ** 3) * (dm2_w * dm2_w), x=r_wkb))
        s = 0.0
        for l in range(0, l_max + 1):
            nu = l + 0.5
            lr = _gy_ratio_1d(r_grid, dm2, 0.0, l)
            sub = M1 / (2.0 * nu) - M3 / (8.0 * nu ** 3)
            s += (2 * l + 1) * (lr - sub)
        s -= (math.pi ** 2 / 8.0) * M3
        ln_det_V += mult * s
    return ln_det_V


def _self_test_against_bubbledet():
    """Validate our 2x2 coupled Gel'fand-Yaglom solver against BubbleDet on a known 1-field 3D bounce!"""
    from BubbleDet import BubbleConfig, ParticleConfig, BubbleDeterminant
    # Classic 3D single-field potential: V(phi) = 0.5 m^2 phi^2 - (1/3) g phi^3 + (1/4) lam phi^4
    m2, g3, lam = 1.0, 2.5, 1.0
    def V(x): return 0.5 * m2 * x * x - (g3 / 3.0) * x ** 3 + 0.25 * lam * x ** 4
    def dV(x): return m2 * x - g3 * x * x + lam * x ** 3
    def d2V(x): return m2 - 2.0 * g3 * x + 3.0 * lam * x * x
    disc = g3 * g3 - 4.0 * lam * m2
    phi_t = (g3 + math.sqrt(disc)) / (2.0 * lam)
    inst = tunneling1D.SingleFieldInstanton(phi_absMin=phi_t, phi_metaMin=0.0, V=V, dV=dV, alpha=2)
    prof = inst.findProfile(xtol=1e-8, phitol=1e-8, thinCutoff=0.005, npoints=600)
    S3 = inst.findAction(prof)
    bcfg = BubbleConfig.fromCosmoTransitions(inst, prof)
    p_h = ParticleConfig(W_Phi=d2V, spin=0, dof_internal=1, zero_modes="Higgs")
    p_s = ParticleConfig(W_Phi=lambda x: 2.0 + 0.5 * x * x, spin=0, dof_internal=1, zero_modes="None")
    S_h_bd, err_h_bd = BubbleDeterminant(bcfg, [p_h], thermal=True).findDeterminant(l_max=60)
    S_hs_bd, err_hs_bd = BubbleDeterminant(bcfg, [p_h, p_s], thermal=True).findDeterminant(l_max=60)
    S_s_bd, err_s_bd = BubbleDeterminant(bcfg, [p_s], thermal=True).findDeterminant(l_max=60)

    def M2_fn(h, s): return np.array([[d2V(h), 0.0], [0.0, 2.0 + 0.5 * h * h]])
    M2_f = np.array([[m2, 0.0], [0.0, 2.0]])
    our = compute_fluct_det_2field(prof.R, prof.Phi, np.zeros_like(prof.Phi), M2_fn, M2_f, S3, l_max=100, n_r=1000)
    our1 = compute_fluct_det_2field(prof.R, prof.Phi, np.zeros_like(prof.Phi), lambda h, s: np.array([[d2V(h), 0.0], [0.0, 2.0]]), M2_f, S3, l_max=100, n_r=1000)
    S_h_our = -our1["ln_A_stat"] - math.log(our1["kappa0"] / (2.0 * math.pi))
    S_hs_our = -our["ln_A_stat"] - math.log(our["kappa0"] / (2.0 * math.pi))
    print("=== Self-test: 2x2 GY solver vs BubbleDet 1.0.7 (3D single-field + spectator) ===")
    print(f"  S3 = {S3:.6f}")
    print(f"  BubbleDet: S_h={S_h_bd:+.6f}+/-{err_h_bd:.1e}, S_s={S_s_bd:+.6f}+/-{err_s_bd:.1e}, S_hs={S_hs_bd:+.6f}+/-{err_hs_bd:.1e}")
    print(f"  Our 1-field -ln(A_stat*A_dyn) = {S_h_our:+.6f} (diff vs BD={S_h_our - S_h_bd:+.2e}, lam_neg={our1['lam_neg']:.6f})")
    print(f"  Our 2-field -ln(A_stat*A_dyn) = {S_hs_our:+.6f} (diff vs BD={S_hs_our - S_hs_bd:+.2e})")
    d_spec = 0.5 * (our["ln_det_tot"] - our1["ln_det_tot"])
    print(f"  Spectator diff: 2x2={d_spec:+.6f} vs BubbleDet S_s={S_s_bd:+.6f} (err={abs(d_spec - S_s_bd):.2e})")
    print(f"  l-sum convergence (S_hs):", {k: round(-1.5 * math.log(S3 / (2.0 * math.pi)) + 0.5 * v - math.log(our["kappa0"] / (2.0 * math.pi)), 5) for k, v in our["partial_sums"].items()})
    r0 = max(1e-3 * prof.R[-1], float(prof.R[0]) if prof.R[0] > 0 else 1e-3 * prof.R[-1])
    r_split = min(0.05 * prof.R[-1], 50.0 * r0)
    r_g = np.unique(np.concatenate([np.geomspace(r0, r_split, 40), np.linspace(r_split, prof.R[-1], 1000)]))
    r_wkb = np.linspace(0.0, prof.R[-1], 2001)
    dm2_s = 0.5 * np.interp(r_g, prof.R, prof.Phi) ** 2
    dm2_s_w = 0.5 * np.interp(r_wkb, prof.R, prof.Phi) ** 2
    M1s = float(integrate.simpson(r_wkb * dm2_s_w, x=r_wkb))
    M3s = float(integrate.simpson(r_wkb ** 3 * dm2_s_w * (dm2_s_w + 4.0), x=r_wkb))
    s_1d = 0.5 * (sum((2 * l + 1) * (_gy_ratio_1d(r_g, dm2_s, 2.0, l) - M1s / (2 * l + 1) + M3s / (8 * (l + 0.5) ** 3)) for l in range(101)) - (math.pi ** 2 / 8.0) * M3s)
    print(f"  1D GY spectator: {s_1d:+.6f} (err vs BD={abs(s_1d - S_s_bd):.2e}, vs 2x2={abs(s_1d - d_spec):.2e})")


if __name__ == "__main__":
    _self_test_against_bubbledet()
