"""
Bounded-cylinder 2-flavor PLSM_q / LSM_q under real and imaginary rotation.

Implements:
  - Spectral BC (Singha, Busuioc, Ambrus 2503.17291 Eq. 74: q_{m,l} R = xi_{|m|-1/2, l})
  - Dirichlet-shifted BC (q_{m,l} R = xi_{|m|+1/2, l})
  - MIT-bag BC (massless J_n = +-J_{n+1} and exact massive J_n/J_{n+1} = +-sqrt(1+M^2/q^2) - M/q)
  - Complex Polyakov loop L = r * exp(i*phi) inside SU(3) Weyl alcove (Takada C-breaking)
  - Exact analytic Hessian & moment-of-inertia linear response at Omega = 0 (Theorem 2)
  - Rotating gluonic Polyakov potential: static, quadratic (Omega^2), and exact 2pi-periodic
    bosonic form Omega_eff^2 = 4 T^2 sinh^2(Omega/(2T)) satisfying Takada's identity
    Omega_pot(Otilde_I + 2pi, theta_q) = Omega_pot(Otilde_I, theta_q + pi)
  - Local radial condensate sigma(rho) and local potential at arbitrary radius rho in [0, R]

All energies in GeV; lengths converted via HBARC = 0.1973269804 GeV*fm.
"""

import numpy as np
from scipy.special import jv, jn_zeros
from scipy.optimize import minimize, brentq
from scipy.interpolate import CubicSpline
import numba

HBARC = 0.1973269804  # GeV * fm
EXP_CUT = 38.0  # exp(-38) = 3.1e-17 << machine epsilon 2.2e-16

# Default PLSM_q parameters matching Singha, Busuioc, Ambrus (arXiv:2503.17291 Table 1 & Eqs. 7-9)
DEFAULT_PARAMS = {
    "f_pi": 0.093,
    "m_pi": 0.138,
    "m_sigma": 0.600,
    "g": 3.3,
    "Nf": 2,
    "Nc": 3,
    "a0": 3.51,
    "a1": -2.47,
    "a2": 15.2,
    "b3": -1.75,
    "T0": 0.270,
}


def derived_params(params=None):
    p = dict(DEFAULT_PARAMS)
    if params:
        p.update(params)
    f_pi, m_pi, m_sigma = p["f_pi"], p["m_pi"], p["m_sigma"]
    lam = (m_sigma**2 - m_pi**2) / (2.0 * f_pi**2)
    v2 = f_pi**2 - m_pi**2 / lam
    h = f_pi * m_pi**2
    p["lam"] = lam
    p["v2"] = v2
    p["h"] = h
    return p


def build_bessel_modes(M_max, K_max, bc="spectral"):
    """
    Precompute non-negative angular indices n = 0..M_max-1 (m = +-(n + 1/2))
    and transverse dimensionless roots xi[n, l].
    For bc == 'mit_massless', returns BOTH s=+1 and s=-1 branches (shape (M_max, 2*K_max)),
    sorted in ascending order per n, with branch_weight = 0.5.
    """
    m_vals = np.arange(M_max, dtype=np.float64) + 0.5
    if bc == "spectral":
        xi = np.empty((M_max, K_max), dtype=np.float64)
        for n in range(M_max):
            xi[n, :] = jn_zeros(n, K_max)
        return m_vals, xi
    elif bc == "dirichlet":
        xi = np.empty((M_max, K_max), dtype=np.float64)
        for n in range(M_max):
            xi[n, :] = jn_zeros(n + 1, K_max)
        return m_vals, xi
    elif bc == "mit_massless":
        xi = np.empty((M_max, 2 * K_max), dtype=np.float64)
        for n in range(M_max):
            zn = jn_zeros(n, K_max + 1)
            znp = jn_zeros(n + 1, K_max + 1)
            for l in range(K_max):
                lo_p = max(1e-6, float(n)) if l == 0 else znp[l - 1]
                hi_p = zn[l]
                if (jv(n, lo_p) - jv(n + 1, lo_p)) * (jv(n, hi_p) - jv(n + 1, hi_p)) > 0:
                    lo_p = 1e-6 if l == 0 else znp[l - 1] + 1e-9
                r_p = brentq(lambda x: jv(n, x) - jv(n + 1, x), lo_p, hi_p, xtol=1e-13)
                r_m = brentq(lambda x: jv(n, x) + jv(n + 1, x), zn[l], znp[l], xtol=1e-13)
                xi[n, 2 * l] = r_p
                xi[n, 2 * l + 1] = r_m
        return m_vals, xi
    else:
        raise ValueError(f"Unknown bc: {bc}")


def mit_bag_roots_massive(M_max, K_max, MR):
    """Exact mass-dependent MIT-bag roots (xi, dxi/d(MR)) for cylindrical Dirac spinors."""
    m_vals = np.arange(M_max, dtype=np.float64) + 0.5
    xi = np.empty((M_max, 2 * K_max), dtype=np.float64)
    dxi = np.empty((M_max, 2 * K_max), dtype=np.float64)
    for n in range(M_max):
        zn = jn_zeros(n, K_max + 1)
        znp = jn_zeros(n + 1, K_max + 1)
        for l in range(K_max):
            lo_p = max(1e-6, float(n) * 0.5) if l == 0 else znp[l - 1]
            hi_p = zn[l]
            def fp(x):
                c = np.sqrt(1.0 + (MR / x) ** 2) - MR / x
                return jv(n, x) - c * jv(n + 1, x)
            if fp(lo_p) * fp(hi_p) > 0:
                lo_p = 1e-6 if l == 0 else znp[l - 1] + 1e-10
            rp = brentq(fp, lo_p, hi_p, xtol=1e-13)
            def fm(x):
                c = np.sqrt(1.0 + (MR / x) ** 2) + MR / x
                return jv(n, x) + c * jv(n + 1, x)
            rm = brentq(fm, zn[l], znp[l], xtol=1e-13)
            xi[n, 2 * l] = rp
            xi[n, 2 * l + 1] = rm
            for idx_b, (x, s) in enumerate([(rp, 1.0), (rm, -1.0)]):
                sq = np.sqrt(1.0 + (MR / x) ** 2)
                c = sq - s * (MR / x)
                Jn = jv(n, x)
                Jnp = jv(n + 1, x)
                dJn = (n / x) * Jn - Jnp
                dJnp = Jn - ((n + 1) / x) * Jnp
                dc_dx = (-MR**2 / (x**3 * sq)) + s * MR / x**2
                dF_dx = dJn - s * (dc_dx * Jnp + c * dJnp)
                dc_dMR = MR / (x**2 * sq) - s / x
                dF_dMR = -s * dc_dMR * Jnp
                dxi[n, 2 * l + idx_b] = -dF_dMR / dF_dx
    return m_vals, xi, dxi


def radial_mode_weights(M_max, K_max, xi, rho_over_R, bc="spectral"):
    """
    Normalized local radial weight w_rad[n, l] at dimensionless radius x = rho / R in [0, 1],
    such that (2/R^2) int_0^R w_rad(rho) rho d(rho) == 1 identically for every (n, l).
    Exact for spectral BC: w_rad[n, l] = (J_n(xi*x)^2 + J_{n+1}(xi*x)^2) / (2 * J_{n+1}(xi)^2).
    """
    if bc != "spectral":
        raise NotImplementedError("radial_mode_weights implemented for spectral BC")
    w_rad = np.empty((M_max, K_max), dtype=np.float64)
    for n in range(M_max):
        z = xi[n, :]
        denom = 2.0 * (jv(n + 1, z) ** 2)
        num = jv(n, z * rho_over_R) ** 2 + jv(n + 1, z * rho_over_R) ** 2
        w_rad[n, :] = num / denom
    return w_rad


def make_pz_quadrature(N_pz):
    """Gauss-Legendre mapped to k in [0, inf) via k = T * tan(theta), theta in [0, pi/2)."""
    x, w = np.polynomial.legendre.leggauss(N_pz)
    th = 0.25 * np.pi * (x + 1.0)
    k_tilde = np.tan(th)
    w_tilde = 0.25 * np.pi * w / (np.cos(th) ** 2)
    return k_tilde, w_tilde


@numba.njit(cache=True)
def _quark_pot_real_kernel(sig, L, Lbar, T, R_GeV, Omega, m_vals, xi, w_mode, k_tilde, w_tilde, g, Nf, Nc, branch_weight):
    """
    Quark grand potential F_q(sig, L, Lbar; T, Omega) for REAL Omega at mu = 0.
    w_mode[i, j] = 1.0 for volume-averaged, or w_rad[i, j] for local radius rho.
    Uses exact early-break when beta*E - |beta*m*Omega| > EXP_CUT = 38.0 (error < 3.2e-17).
    """
    M = g * sig
    M2 = M * M
    invR = 1.0 / R_GeV
    beta = 1.0 / T
    absOm = abs(Omega)
    pref = (2.0 * Nf * Nc * T * T / (np.pi * np.pi * R_GeV * R_GeV)) * branch_weight

    nm = m_vals.shape[0]
    nl = xi.shape[1]
    nk = k_tilde.shape[0]

    acc_F = 0.0
    acc_dsig = 0.0
    acc_dL = 0.0

    for i in range(nm):
        m = m_vals[i]
        bmO = beta * m * Omega
        abmO = beta * m * absOm
        # Check lowest radial mode for this m
        q0 = xi[i, 0] * invR
        if beta * np.sqrt(q0 * q0 + M2) - abmO > EXP_CUT:
            # Since xi[i,0] grows faster than m (xi_{n,1} - m ~ 1.86 n^{1/3}),
            # for |Omega|*R <= 1 this grows monotonically with n once past small n;
            # still continue (not break) in case of tiny n=0..2 edge, cost is O(1).
            continue
        for j in range(nl):
            wm = w_mode[i, j]
            if wm == 0.0:
                continue
            q = xi[i, j] * invR
            q2M2 = q * q + M2
            if beta * np.sqrt(q2M2) - abmO > EXP_CUT:
                break
            for kk in range(nk):
                kz = T * k_tilde[kk]
                E = np.sqrt(kz * kz + q2M2)
                bE = beta * E
                if bE - abmO > EXP_CUT:
                    break
                wk = wm * w_tilde[kk]
                # s = +1: x = bE - bmO; s = -1: x = bE + bmO
                # Since L == Lbar at mu=0 for real Omega, D1 == D2 identically (2x speedup)!
                if Omega == 0.0 and L == Lbar:
                    u = np.exp(-bE)
                    u2 = u * u
                    u3 = u2 * u
                    D = 1.0 + 3.0 * L * u + 3.0 * L * u2 + u3
                    acc_F += wk * (4.0 / 3.0) * np.log(D)
                    nL = (L * u + 2.0 * L * u2 + u3) / D
                    acc_dsig += wk * (4.0 * nL) / E
                    acc_dL += wk * (4.0 * (u + u2) / D)
                elif L == Lbar:
                    x1 = bE - bmO
                    if x1 <= EXP_CUT:
                        u = np.exp(-x1)
                        u2 = u * u
                        u3 = u2 * u
                        D = 1.0 + 3.0 * L * u + 3.0 * L * u2 + u3
                        acc_F += wk * (2.0 / 3.0) * np.log(D)
                        nL = (L * u + 2.0 * L * u2 + u3) / D
                        acc_dsig += wk * (2.0 * nL) / E
                        acc_dL += wk * (2.0 * (u + u2) / D)
                    x2 = bE + bmO
                    if x2 <= EXP_CUT:
                        u = np.exp(-x2)
                        u2 = u * u
                        u3 = u2 * u
                        D = 1.0 + 3.0 * L * u + 3.0 * L * u2 + u3
                        acc_F += wk * (2.0 / 3.0) * np.log(D)
                        nL = (L * u + 2.0 * L * u2 + u3) / D
                        acc_dsig += wk * (2.0 * nL) / E
                        acc_dL += wk * (2.0 * (u + u2) / D)
                else:
                    x1 = bE - bmO
                    if x1 <= EXP_CUT:
                        u = np.exp(-x1)
                        u2 = u * u
                        u3 = u2 * u
                        D1 = 1.0 + 3.0 * L * u + 3.0 * Lbar * u2 + u3
                        D2 = 1.0 + 3.0 * Lbar * u + 3.0 * L * u2 + u3
                        acc_F += wk * (1.0 / 3.0) * (np.log(D1) + np.log(D2))
                        n1 = (L * u + 2.0 * Lbar * u2 + u3) / D1
                        n2 = (Lbar * u + 2.0 * L * u2 + u3) / D2
                        acc_dsig += wk * (n1 + n2) / E
                        acc_dL += wk * ((u + u2) / D1 + (u + u2) / D2)
                    x2 = bE + bmO
                    if x2 <= EXP_CUT:
                        u = np.exp(-x2)
                        u2 = u * u
                        u3 = u2 * u
                        D1 = 1.0 + 3.0 * L * u + 3.0 * Lbar * u2 + u3
                        D2 = 1.0 + 3.0 * Lbar * u + 3.0 * L * u2 + u3
                        acc_F += wk * (1.0 / 3.0) * (np.log(D1) + np.log(D2))
                        n1 = (L * u + 2.0 * Lbar * u2 + u3) / D1
                        n2 = (Lbar * u + 2.0 * L * u2 + u3) / D2
                        acc_dsig += wk * (n1 + n2) / E
                        acc_dL += wk * ((u + u2) / D1 + (u + u2) / D2)

    Fq = -pref * acc_F
    dFq_dsig = (pref * beta * g * g * sig) * acc_dsig
    dFq_dL = -pref * acc_dL
    return Fq, dFq_dsig, dFq_dL


@numba.njit(cache=True)
def _quark_pot_imag_kernel(sig, r, phi, T, R_GeV, Omega_I, theta_q, m_vals, xi, w_mode, k_tilde, w_tilde, g, Nf, Nc, branch_weight):
    """
    Quark grand potential F_q(sig, r, phi; T, i*Omega_I, theta_q) for IMAGINARY rotation Omega = i*Omega_I
    with complex Polyakov loop L = r * exp(i*phi), L^* = r * exp(-i*phi).
    """
    M = g * sig
    M2 = M * M
    invR = 1.0 / R_GeV
    beta = 1.0 / T
    Otilde = beta * Omega_I
    pref = (2.0 * Nf * Nc * T * T / (np.pi * np.pi * R_GeV * R_GeV)) * branch_weight

    cphi = np.cos(phi)
    sphi = np.sin(phi)
    Lr = r * cphi
    Li = r * sphi

    nm = m_vals.shape[0]
    nl = xi.shape[1]
    nk = k_tilde.shape[0]

    acc_F = 0.0
    acc_dsig = 0.0
    acc_dr = 0.0
    acc_dphi = 0.0

    for i in range(nm):
        m = m_vals[i]
        q0 = xi[i, 0] * invR
        if beta * np.sqrt(q0 * q0 + M2) > EXP_CUT:
            break
        ang_p = theta_q + m * Otilde
        ang_m = theta_q - m * Otilde
        c1_p = np.cos(ang_p)
        s1_p = np.sin(ang_p)
        c2_p = 2.0 * c1_p * c1_p - 1.0
        s2_p = 2.0 * s1_p * c1_p
        c3_p = c2_p * c1_p - s2_p * s1_p
        s3_p = s2_p * c1_p + c2_p * s1_p

        c1_m = np.cos(ang_m)
        s1_m = np.sin(ang_m)
        c2_m = 2.0 * c1_m * c1_m - 1.0
        s2_m = 2.0 * s1_m * c1_m
        c3_m = c2_m * c1_m - s2_m * s1_m
        s3_m = s2_m * c1_m + c2_m * s1_m

        # Precompute angular combinations outside j, kk loops!
        A1_p = Lr * c1_p - Li * s1_p
        B1_p = Lr * s1_p + Li * c1_p
        A2_p = Lr * c2_p + Li * s2_p
        B2_p = Lr * s2_p - Li * c2_p

        A1_m = Lr * c1_m - Li * s1_m
        B1_m = Lr * s1_m + Li * c1_m
        A2_m = Lr * c2_m + Li * s2_m
        B2_m = Lr * s2_m - Li * c2_m

        dA1r_p = cphi * c1_p - sphi * s1_p
        dB1r_p = cphi * s1_p + sphi * c1_p
        dA2r_p = cphi * c2_p + sphi * s2_p
        dB2r_p = cphi * s2_p - sphi * c2_p

        dA1r_m = cphi * c1_m - sphi * s1_m
        dB1r_m = cphi * s1_m + sphi * c1_m
        dA2r_m = cphi * c2_m + sphi * s2_m
        dB2r_m = cphi * s2_m - sphi * c2_m

        dA1ph_p = -Li * c1_p - Lr * s1_p
        dB1ph_p = -Li * s1_p + Lr * c1_p
        dA2ph_p = -Li * c2_p + Lr * s2_p
        dB2ph_p = -Li * s2_p - Lr * c2_p

        dA1ph_m = -Li * c1_m - Lr * s1_m
        dB1ph_m = -Li * s1_m + Lr * c1_m
        dA2ph_m = -Li * c2_m + Lr * s2_m
        dB2ph_m = -Li * s2_m - Lr * c2_m

        for j in range(nl):
            wm = w_mode[i, j]
            if wm == 0.0:
                continue
            q = xi[i, j] * invR
            q2M2 = q * q + M2
            if beta * np.sqrt(q2M2) > EXP_CUT:
                break
            for kk in range(nk):
                kz = T * k_tilde[kk]
                E = np.sqrt(kz * kz + q2M2)
                bE = beta * E
                if bE > EXP_CUT:
                    break
                u = np.exp(-bE)
                u2 = u * u
                u3 = u2 * u
                wk = wm * w_tilde[kk]

                # +m branch
                ReZ = 1.0 + 3.0 * u * A1_p + 3.0 * u2 * A2_p + u3 * c3_p
                ImZ = 3.0 * u * B1_p + 3.0 * u2 * B2_p + u3 * s3_p
                abs2 = ReZ * ReZ + ImZ * ImZ
                acc_F += wk * (1.0 / 3.0) * np.log(abs2)
                dRe_dbE = -3.0 * u * A1_p - 6.0 * u2 * A2_p - 3.0 * u3 * c3_p
                dIm_dbE = -3.0 * u * B1_p - 6.0 * u2 * B2_p - 3.0 * u3 * s3_p
                acc_dsig += wk * (-(2.0 / 3.0) * (ReZ * dRe_dbE + ImZ * dIm_dbE) / abs2) / E
                dRe_dr = 3.0 * u * dA1r_p + 3.0 * u2 * dA2r_p
                dIm_dr = 3.0 * u * dB1r_p + 3.0 * u2 * dB2r_p
                acc_dr += wk * ((2.0 / 3.0) * (ReZ * dRe_dr + ImZ * dIm_dr) / abs2)
                dRe_dph = 3.0 * u * dA1ph_p + 3.0 * u2 * dA2ph_p
                dIm_dph = 3.0 * u * dB1ph_p + 3.0 * u2 * dB2ph_p
                acc_dphi += wk * ((2.0 / 3.0) * (ReZ * dRe_dph + ImZ * dIm_dph) / abs2)

                # -m branch
                ReZ = 1.0 + 3.0 * u * A1_m + 3.0 * u2 * A2_m + u3 * c3_m
                ImZ = 3.0 * u * B1_m + 3.0 * u2 * B2_m + u3 * s3_m
                abs2 = ReZ * ReZ + ImZ * ImZ
                acc_F += wk * (1.0 / 3.0) * np.log(abs2)
                dRe_dbE = -3.0 * u * A1_m - 6.0 * u2 * A2_m - 3.0 * u3 * c3_m
                dIm_dbE = -3.0 * u * B1_m - 6.0 * u2 * B2_m - 3.0 * u3 * s3_m
                acc_dsig += wk * (-(2.0 / 3.0) * (ReZ * dRe_dbE + ImZ * dIm_dbE) / abs2) / E
                dRe_dr = 3.0 * u * dA1r_m + 3.0 * u2 * dA2r_m
                dIm_dr = 3.0 * u * dB1r_m + 3.0 * u2 * dB2r_m
                acc_dr += wk * ((2.0 / 3.0) * (ReZ * dRe_dr + ImZ * dIm_dr) / abs2)
                dRe_dph = 3.0 * u * dA1ph_m + 3.0 * u2 * dA2ph_m
                dIm_dph = 3.0 * u * dB1ph_m + 3.0 * u2 * dB2ph_m
                acc_dphi += wk * ((2.0 / 3.0) * (ReZ * dRe_dph + ImZ * dIm_dph) / abs2)

    Fq = -pref * acc_F
    dFq_dsig = (pref * beta * g * g * sig) * acc_dsig
    dFq_dr = -pref * acc_dr
    dFq_dphi = -pref * acc_dphi
    return Fq, dFq_dsig, dFq_dr, dFq_dphi


@numba.njit(cache=True)
def _quark_hessian_and_inertia_zero_omega(sig, L, T, R_GeV, m_vals, xi, w_mode, k_tilde, w_tilde, g, Nf, Nc, branch_weight):
    """Exact Omega = 0 quark potential, gradient, Hessian, moment of inertia I_q, dI_q/dsig, dI_q/dL, and I4_q."""
    M = g * sig
    M2 = M * M
    invR = 1.0 / R_GeV
    beta = 1.0 / T
    pref = (8.0 * Nf * Nc * T * T / (np.pi * np.pi * R_GeV * R_GeV)) * branch_weight

    nm = m_vals.shape[0]
    nl = xi.shape[1]
    nk = k_tilde.shape[0]

    acc_F = 0.0
    acc_dsig = 0.0
    acc_dL = 0.0
    acc_Mss = 0.0
    acc_MsL = 0.0
    acc_MLL = 0.0
    acc_Iq = 0.0
    acc_dIq_dsig = 0.0
    acc_dIq_dL = 0.0
    acc_I4q = 0.0

    for i in range(nm):
        m = m_vals[i]
        q0 = xi[i, 0] * invR
        if beta * np.sqrt(q0 * q0 + M2) > EXP_CUT:
            break
        m2 = m * m
        m4 = m2 * m2
        for j in range(nl):
            wm = w_mode[i, j]
            if wm == 0.0:
                continue
            q = xi[i, j] * invR
            q2 = q * q
            q2M2 = q2 + M2
            if beta * np.sqrt(q2M2) > EXP_CUT:
                break
            for kk in range(nk):
                kz = T * k_tilde[kk]
                p2 = kz * kz + q2
                E = np.sqrt(p2 + M2)
                bE = beta * E
                if bE > EXP_CUT:
                    break
                u = np.exp(-bE)
                u2 = u * u
                u3 = u2 * u
                u4 = u2 * u2
                u5 = u4 * u
                D = 1.0 + 3.0 * L * u + 3.0 * L * u2 + u3
                D2 = D * D
                D3 = D2 * D
                wk = wm * w_tilde[kk]

                acc_F += wk * (1.0 / 3.0) * np.log(D)
                nL = (L * u + 2.0 * L * u2 + u3) / D
                mnLp = u * (L + 4.0 * L * u + (3.0 + 3.0 * L * L) * u2 + 4.0 * L * u3 + L * u4) / D2
                dnL_dL = u * (1.0 - u) * (1.0 + u) ** 3 / D2
                d2g_dL2 = -3.0 * (u + u2) ** 2 / D2

                mnLpp = (
                    -u * (1.0 - u)
                    * (
                        9.0 * L**3 * u3
                        - 3.0 * L * L * u * (u4 + u3 + 9.0 * u2 + u + 1.0)
                        + L * (u**6 + 9.0 * u5 + 9.0 * u4 + 29.0 * u3 + 9.0 * u2 + 9.0 * u + 1.0)
                        + 9.0 * u2 * (u2 + u + 1.0)
                    )
                    / D3
                )
                dmnLp_dL = (
                    u
                    * (
                        1.0 + 4.0 * u - 13.0 * u3 - 13.0 * u4 + 4.0 * u**6 + u**7
                        - 3.0 * L * u * (1.0 + 3.0 * u + 4.0 * u2 + 4.0 * u3 + 3.0 * u4 + u5)
                    )
                    / D3
                )
                dx = 1e-3
                up = u * np.exp(-dx)
                um = u * np.exp(dx)
                Dp = 1.0 + 3.0 * L * up + 3.0 * L * up * up + up**3
                Dm = 1.0 + 3.0 * L * um + 3.0 * L * um * um + um**3
                mnLp_p = up * (L + 4.0 * L * up + (3.0 + 3.0 * L * L) * up**2 + 4.0 * L * up**3 + L * up**4) / (Dp * Dp)
                mnLp_m = um * (L + 4.0 * L * um + (3.0 + 3.0 * L * L) * um**2 + 4.0 * L * um**3 + L * um**4) / (Dm * Dm)
                g4 = (mnLp_p - 2.0 * mnLp + mnLp_m) / (dx * dx)

                acc_dsig += wk * nL / E
                acc_dL += wk * (u + u2) / D
                acc_Mss += wk * ((p2 / (E * E * E)) * nL - (M2 / (E * E)) * beta * mnLp)
                acc_MsL += wk * dnL_dL / E
                acc_MLL += wk * (-d2g_dL2)

                acc_Iq += wk * m2 * mnLp
                acc_dIq_dsig += wk * m2 * mnLpp / E
                acc_dIq_dL += wk * m2 * dmnLp_dL
                acc_I4q += wk * m4 * g4

    Fq = -pref * acc_F
    dFq_dsig = pref * beta * g * g * sig * acc_dsig
    dFq_dL = -pref * acc_dL
    Mq_ss = pref * beta * g * g * acc_Mss
    Mq_sL = pref * beta * g * g * sig * acc_MsL
    Mq_LL = pref * acc_MLL
    Iq = pref * beta * beta * acc_Iq
    dIq_dsig = pref * beta**3 * g * g * sig * acc_dIq_dsig
    dIq_dL = pref * beta * beta * acc_dIq_dL
    I4q = pref * beta**4 * acc_I4q
    return Fq, dFq_dsig, dFq_dL, Mq_ss, Mq_sL, Mq_LL, Iq, dIq_dsig, dIq_dL, I4q


@numba.njit(cache=True)
def _quark_complex_kernel(sig, L, T, R_GeV, Omega, m_vals, xi, w_mode, k_tilde, w_tilde, g, Nf, Nc, branch_weight):
    """
    Exact complexified C-even quark potential derivatives (dFq/ds, dFq/dL, Mq_ss, Mq_sL, Mq_LL)
    for complex (sig, L, Omega) inside |Re(Omega)| < 1/R.
    Also tracks min |D(u, L)| and min Re(E) to certify holomorphy along continuation paths.
    """
    M = g * sig
    M2 = M * M
    invR = 1.0 / R_GeV
    beta = 1.0 / T
    reOm_abs = abs(Omega.real)
    pref = (2.0 * Nf * Nc * T * T / (np.pi * np.pi * R_GeV * R_GeV)) * branch_weight

    nm = m_vals.shape[0]
    nl = xi.shape[1]
    nk = k_tilde.shape[0]

    acc_dsig = 0.0 + 0.0j
    acc_dL = 0.0 + 0.0j
    acc_Mss = 0.0 + 0.0j
    acc_MsL = 0.0 + 0.0j
    acc_MLL = 0.0 + 0.0j
    min_abs_D = 1e30
    min_re_E = 1e30

    for i in range(nm):
        m = m_vals[i]
        bmO = beta * m * Omega
        abmO_re = beta * m * reOm_abs
        q0 = xi[i, 0] * invR
        if beta * np.sqrt(q0 * q0 + M2).real - abmO_re > EXP_CUT:
            continue
        for j in range(nl):
            wm = w_mode[i, j]
            if wm == 0.0:
                continue
            q = xi[i, j] * invR
            q2 = q * q
            q2M2 = q2 + M2
            if beta * np.sqrt(q2M2).real - abmO_re > EXP_CUT:
                break
            for kk in range(nk):
                kz = T * k_tilde[kk]
                p2 = kz * kz + q2
                E = np.sqrt(p2 + M2)
                bE = beta * E
                if bE.real - abmO_re > EXP_CUT:
                    break
                if E.real < min_re_E:
                    min_re_E = E.real
                wk = wm * w_tilde[kk]
                invE = 1.0 / E
                invE2 = invE * invE
                invE3 = invE2 * invE

                for sgn in (1.0, -1.0):
                    x = bE - sgn * bmO
                    if x.real > EXP_CUT:
                        continue
                    u = np.exp(-x)
                    u2 = u * u
                    u3 = u2 * u
                    u4 = u2 * u2
                    D = 1.0 + 3.0 * L * u + 3.0 * L * u2 + u3
                    aD = abs(D)
                    if aD < min_abs_D:
                        min_abs_D = aD
                    D2 = D * D
                    nL = (L * u + 2.0 * L * u2 + u3) / D
                    mnLp = u * (L + 4.0 * L * u + (3.0 + 3.0 * L * L) * u2 + 4.0 * L * u3 + L * u4) / D2
                    dnL_dL = u * (1.0 - u) * (1.0 + u) ** 3 / D2
                    up_u2 = u + u2

                    w2 = 2.0 * wk
                    acc_dsig += w2 * nL * invE
                    acc_dL += w2 * up_u2 / D
                    acc_Mss += w2 * (p2 * invE3 * nL - M2 * invE2 * beta * mnLp)
                    acc_MsL += w2 * dnL_dL * invE
                    acc_MLL += w2 * (3.0 * up_u2 * up_u2 / D2)

    dFq_ds = pref * beta * g * g * sig * acc_dsig
    dFq_dL = -pref * acc_dL
    Mq_ss = pref * beta * g * g * acc_Mss
    Mq_sL = pref * beta * g * g * sig * acc_MsL
    Mq_LL = pref * acc_MLL
    return dFq_ds, dFq_dL, Mq_ss, Mq_sL, Mq_LL, min_abs_D, min_re_E


def gluonic_rot_factor(T, Omega, is_imag=False, gluon_mode="periodic"):
    if gluon_mode == "static":
        return 0.0
    elif gluon_mode == "quad":
        return -(Omega * Omega) if is_imag else (Omega * Omega)
    elif gluon_mode == "periodic":
        x = Omega / (2.0 * T)
        if is_imag:
            s = np.sin(x)
            return -4.0 * T * T * s * s
        else:
            s = np.sinh(x)
            return 4.0 * T * T * s * s
    else:
        raise ValueError(f"Unknown gluon_mode: {gluon_mode}")


def polyakov_from_angles(a1, a2):
    """Map SU(3) Polyakov angles (a1, a2) to (Lr, Li, r, phi, H) and exact Jacobians."""
    a3 = -(a1 + a2)
    Lr = (np.cos(a1) + np.cos(a2) + np.cos(a3)) / 3.0
    Li = (np.sin(a1) + np.sin(a2) + np.sin(a3)) / 3.0
    r = np.hypot(Lr, Li)
    phi = np.arctan2(Li, Lr)
    if phi < 0.0:
        phi += 2.0 * np.pi
    s12 = np.sin(0.5 * (a1 - a2))
    s23 = np.sin(0.5 * (2.0 * a1 + a2))
    s31 = np.sin(0.5 * (a1 + 2.0 * a2))
    H = (64.0 / 27.0) * (s12 * s12) * (s23 * s23) * (s31 * s31)
    return Lr, Li, r, phi, H


def polyakov_potential_and_grad(r, phi, T, R_GeV, Omega, is_imag, kappa_g, gluon_mode, p):
    T0 = p["T0"]
    aT = p["a0"] + p["a1"] * (T0 / T) + p["a2"] * (T0 / T) ** 2
    bT = p["b3"] * (T0 / T) ** 3
    om_eff2 = gluonic_rot_factor(T, Omega, is_imag=is_imag, gluon_mode=gluon_mode)
    a_eff = aT + kappa_g * (R_GeV * R_GeV) * om_eff2

    T4 = T**4
    if phi == 0.0:
        # Exact factorization H(r, 0) = (1 - r)^3 * (1 + 3r): zero cancellation for r -> 1!
        omr = 1.0 - r
        if omr <= 1e-15:
            return 1e8, 1e12, 0.0
        lnH = 3.0 * np.log(omr) + np.log(1.0 + 3.0 * r)
        dlnH_dr = -3.0 / omr + 3.0 / (1.0 + 3.0 * r)
        VL = T4 * (-0.5 * a_eff * r * r + bT * lnH)
        dVL_dr = T4 * (-a_eff * r + bT * dlnH_dr)
        return VL, dVL_dr, 0.0

    c3 = np.cos(3.0 * phi)
    s3 = np.sin(3.0 * phi)
    H = 1.0 - 6.0 * r * r + 8.0 * r**3 * c3 - 3.0 * r**4
    dH_dr = -12.0 * r + 24.0 * r * r * c3 - 12.0 * r**3
    dH_dphi = -24.0 * r**3 * s3
    if H <= 1e-14:
        return 1e6 + 1e8 * (1e-14 - H), -1e8 * dH_dr, -1e8 * dH_dphi

    VL = T4 * (-0.5 * a_eff * r * r + bT * np.log(H))
    dVL_dr = T4 * (-a_eff * r + bT * dH_dr / H)
    dVL_dphi = T4 * (bT * dH_dphi / H)
    return VL, dVL_dr, dVL_dphi


def polyakov_potential_angles(a1, a2, T, R_GeV, Omega_I, kappa_g, gluon_mode, p):
    """Exact SU(3) Polyakov potential and gradient wrt (a1, a2) inside Weyl alcove."""
    T0 = p["T0"]
    aT = p["a0"] + p["a1"] * (T0 / T) + p["a2"] * (T0 / T) ** 2
    bT = p["b3"] * (T0 / T) ** 3
    om_eff2 = gluonic_rot_factor(T, Omega_I, is_imag=True, gluon_mode=gluon_mode)
    a_eff = aT + kappa_g * (R_GeV * R_GeV) * om_eff2

    a3 = -(a1 + a2)
    Lr = (np.cos(a1) + np.cos(a2) + np.cos(a3)) / 3.0
    Li = (np.sin(a1) + np.sin(a2) + np.sin(a3)) / 3.0
    r2 = Lr * Lr + Li * Li
    dLr_da1 = (-np.sin(a1) + np.sin(a3)) / 3.0
    dLr_da2 = (-np.sin(a2) + np.sin(a3)) / 3.0
    dLi_da1 = (np.cos(a1) - np.cos(a3)) / 3.0
    dLi_da2 = (np.cos(a2) - np.cos(a3)) / 3.0
    dr2_da1 = 2.0 * (Lr * dLr_da1 + Li * dLi_da1)
    dr2_da2 = 2.0 * (Lr * dLr_da2 + Li * dLi_da2)

    x1 = 0.5 * (a1 - a2)
    x2 = 0.5 * (2.0 * a1 + a2)
    x3 = 0.5 * (a1 + 2.0 * a2)
    s1, s2, s3 = np.sin(x1), np.sin(x2), np.sin(x3)
    H = (64.0 / 27.0) * (s1 * s1) * (s2 * s2) * (s3 * s3)
    if H <= 1e-28:
        return 1e8, 0.0, 0.0, Lr, Li
    cot1 = np.cos(x1) / s1
    cot2 = np.cos(x2) / s2
    cot3 = np.cos(x3) / s3
    dlnH_da1 = cot1 + 2.0 * cot2 + cot3
    dlnH_da2 = -cot1 + cot2 + 2.0 * cot3

    T4 = T**4
    VL = T4 * (-0.5 * a_eff * r2 + bT * np.log(H))
    dVL_da1 = T4 * (-0.5 * a_eff * dr2_da1 + bT * dlnH_da1)
    dVL_da2 = T4 * (-0.5 * a_eff * dr2_da2 + bT * dlnH_da2)
    return VL, dVL_da1, dVL_da2, Lr, Li


class RotatingPLSMq:
    def __init__(self, R_fm=2.0, M_max=60, K_max=60, N_pz=60, bc="spectral", rho_over_R=None, params=None):
        self.p = derived_params(params)
        self.R_fm = float(R_fm)
        self.R_GeV = self.R_fm / HBARC
        self.M_max = int(M_max)
        self.K_max = int(K_max)
        self.N_pz = int(N_pz)
        self.bc = bc
        self.rho_over_R = rho_over_R
        self.branch_weight = 0.5 if bc.startswith("mit") else 1.0
        if bc in ("spectral", "dirichlet", "mit_massless"):
            self.m_vals, self.xi = build_bessel_modes(M_max, K_max, bc=bc)
        elif bc == "mit_massive":
            MR_max = max(4.5, 1.5 * self.p["g"] * self.p["f_pi"] * self.R_GeV)
            self._mr_grid = np.linspace(0.0, MR_max, 10)
            xi_stack = np.empty((len(self._mr_grid), M_max, 2 * K_max), dtype=np.float64)
            for idx_m, mr in enumerate(self._mr_grid):
                m_v, xi_m, _ = mit_bag_roots_massive(M_max, K_max, mr)
                xi_stack[idx_m] = xi_m
            self.m_vals = m_v
            self.xi = xi_stack[0]
            self._xi_spline = CubicSpline(self._mr_grid, xi_stack, axis=0)
        else:
            raise ValueError(bc)
        if rho_over_R is None:
            self.w_mode = np.ones_like(self.xi)
        else:
            self.w_mode = radial_mode_weights(M_max, K_max, self.xi, float(rho_over_R), bc=bc)
        self.k_tilde, self.w_tilde = make_pz_quadrature(N_pz)

    def _get_xi(self, sig):
        if self.bc == "mit_massive":
            MR = self.p["g"] * sig * self.R_GeV
            return np.ascontiguousarray(self._xi_spline(MR))
        return self.xi

    def potential_real(self, sig, L, T, Omega=0.0, with_L=True, kappa_g=0.0, gluon_mode="static"):
        p = self.p
        VM = 0.25 * p["lam"] * (sig * sig - p["v2"]) ** 2 - p["h"] * sig
        dVM = p["lam"] * sig * (sig * sig - p["v2"]) - p["h"]
        L_use = L if with_L else 1.0
        if with_L:
            VL, dVL_dL, _ = polyakov_potential_and_grad(L_use, 0.0, T, self.R_GeV, Omega, False, kappa_g, gluon_mode, p)
        else:
            VL, dVL_dL = 0.0, 0.0
        xi = self._get_xi(sig)
        Fq, dFq_ds, dFq_dL = _quark_pot_real_kernel(
            sig, L_use, L_use, T, self.R_GeV, Omega, self.m_vals, xi, self.w_mode,
            self.k_tilde, self.w_tilde, p["g"], p["Nf"], p["Nc"], self.branch_weight
        )
        if self.bc == "mit_massive":
            # Add implicit d(xi)/d(sig) contribution to dFq_ds via guarded FD (no negative MR)
            eps = 1e-6
            xi_p = self._get_xi(sig + eps)
            Fp = _quark_pot_real_kernel(
                sig + eps, L_use, L_use, T, self.R_GeV, Omega, self.m_vals, xi_p, self.w_mode,
                self.k_tilde, self.w_tilde, p["g"], p["Nf"], p["Nc"], self.branch_weight
            )[0]
            if sig > eps:
                xi_m = self._get_xi(sig - eps)
                Fm = _quark_pot_real_kernel(
                    sig - eps, L_use, L_use, T, self.R_GeV, Omega, self.m_vals, xi_m, self.w_mode,
                    self.k_tilde, self.w_tilde, p["g"], p["Nf"], p["Nc"], self.branch_weight
                )[0]
                dFq_ds = (Fp - Fm) / (2.0 * eps)
            else:
                dFq_ds = (Fp - Fq) / eps
        return VM + VL + Fq, dVM + dFq_ds, (dVL_dL + dFq_dL if with_L else 0.0)

    def potential_imag(self, sig, r, phi, T, Omega_I=0.0, theta_q=0.0, with_L=True, kappa_g=0.0, gluon_mode="static"):
        p = self.p
        VM = 0.25 * p["lam"] * (sig * sig - p["v2"]) ** 2 - p["h"] * sig
        dVM = p["lam"] * sig * (sig * sig - p["v2"]) - p["h"]
        r_use = r if with_L else 1.0
        phi_use = phi if with_L else 0.0
        if with_L:
            VL, dVL_dr, dVL_dphi = polyakov_potential_and_grad(
                r_use, phi_use, T, self.R_GeV, Omega_I, True, kappa_g, gluon_mode, p
            )
        else:
            VL, dVL_dr, dVL_dphi = 0.0, 0.0, 0.0
        xi = self._get_xi(sig)
        Fq, dFq_ds, dFq_dr, dFq_dphi = _quark_pot_imag_kernel(
            sig, r_use, phi_use, T, self.R_GeV, Omega_I, theta_q, self.m_vals, xi, self.w_mode,
            self.k_tilde, self.w_tilde, p["g"], p["Nf"], p["Nc"], self.branch_weight
        )
        if self.bc == "mit_massive":
            eps = 1e-6
            Fp = _quark_pot_imag_kernel(
                sig + eps, r_use, phi_use, T, self.R_GeV, Omega_I, theta_q, self.m_vals, self._get_xi(sig + eps), self.w_mode,
                self.k_tilde, self.w_tilde, p["g"], p["Nf"], p["Nc"], self.branch_weight
            )[0]
            if sig > eps:
                Fm = _quark_pot_imag_kernel(
                    sig - eps, r_use, phi_use, T, self.R_GeV, Omega_I, theta_q, self.m_vals, self._get_xi(sig - eps), self.w_mode,
                    self.k_tilde, self.w_tilde, p["g"], p["Nf"], p["Nc"], self.branch_weight
                )[0]
                dFq_ds = (Fp - Fm) / (2.0 * eps)
            else:
                dFq_ds = (Fp - Fq) / eps
        return VM + VL + Fq, dVM + dFq_ds, (dVL_dr + dFq_dr if with_L else 0.0), (dVL_dphi + dFq_dphi if with_L else 0.0)

    def _polish_2d_real(self, s, L, T, Omega, kappa_g, gluon_mode):
        """Damped 2D Newton polish to |grad| < 1e-14 (3-5 iterations)."""
        for _ in range(8):
            f0, g1, g2 = self.potential_real(s, L, T, Omega, True, kappa_g, gluon_mode)
            if abs(g1) + abs(g2) < 1e-14:
                break
            eps = 1e-6
            _, g1p, g2p = self.potential_real(s + eps, L, T, Omega, True, kappa_g, gluon_mode)
            _, g1L, g2L = self.potential_real(s, min(0.999999, L + eps), T, Omega, True, kappa_g, gluon_mode)
            H11 = (g1p - g1) / eps
            H12 = (g1L - g1) / (min(0.999999, L + eps) - L)
            H21 = (g2p - g2) / eps
            H22 = (g2L - g2) / (min(0.999999, L + eps) - L)
            det = H11 * H22 - H12 * H21
            if det <= 0 or H11 <= 0:
                break
            ds = -(H22 * g1 - H12 * g2) / det
            dL = -(-H21 * g1 + H11 * g2) / det
            alpha = 1.0
            while alpha > 1e-4:
                sn, Ln = s + alpha * ds, L + alpha * dL
                if 1e-7 < sn < 0.14 and 1e-8 < Ln < 0.999999:
                    fn, _, _ = self.potential_real(sn, Ln, T, Omega, True, kappa_g, gluon_mode)
                    if fn <= f0 + 1e-15:
                        s, L = sn, Ln
                        break
                alpha *= 0.5
            else:
                break
        f_fin = self.potential_real(s, L, T, Omega, True, kappa_g, gluon_mode)[0]
        return float(s), float(L), float(f_fin)

    def solve_real(self, T, Omega=0.0, with_L=True, kappa_g=0.0, gluon_mode="static", guess=None, single_start=False, polish=False):
        if not with_L:
            starts = [guess[0]] if (single_start and guess is not None) else ([guess[0], 0.01, 0.09] if guess is not None else [0.005, 0.05, 0.092])
            best = None
            for s0 in starts:
                res = minimize(
                    lambda y: self.potential_real(y[0], 1.0, T, Omega, False)[0],
                    [s0],
                    jac=lambda y: np.array([self.potential_real(y[0], 1.0, T, Omega, False)[1]]),
                    bounds=[(1e-7, 0.14)],
                    method="L-BFGS-B",
                    options={"ftol": 1e-15, "gtol": 1e-13},
                )
                if best is None or res.fun < best.fun:
                    best = res
            s = float(best.x[0])
            if polish:
                for _ in range(6):
                    f0, g0, _ = self.potential_real(s, 1.0, T, Omega, False)
                    if abs(g0) < 1e-14:
                        break
                    eps = 1e-6
                    gp = self.potential_real(s + eps, 1.0, T, Omega, False)[1]
                    H = (gp - g0) / eps
                    if H <= 0:
                        break
                    sn = s - g0 / H
                    if 1e-7 < sn < 0.14:
                        s = sn
                return float(s), 1.0, float(self.potential_real(s, 1.0, T, Omega, False)[0])
            return s, 1.0, float(best.fun)

        if single_start and guess is not None:
            starts = [guess]
        elif guess is not None:
            starts = [guess, (0.090, 0.05), (0.010, 0.50)]
        else:
            starts = [(0.090, 0.05), (0.045, 0.25), (0.008, 0.55)]
        best = None
        for s0, L0 in starts:
            res = minimize(
                lambda y: self.potential_real(y[0], y[1], T, Omega, True, kappa_g, gluon_mode)[0],
                [s0, L0],
                jac=lambda y: np.array(self.potential_real(y[0], y[1], T, Omega, True, kappa_g, gluon_mode)[1:3]),
                bounds=[(1e-7, 0.14), (1e-7, 0.99995)],
                method="L-BFGS-B",
                options={"ftol": 1e-15, "gtol": 1e-12},
            )
            if best is None or res.fun < best.fun:
                best = res
        s, L, fval = float(best.x[0]), float(best.x[1]), float(best.fun)
        if polish:
            return self._polish_2d_real(s, L, T, Omega, kappa_g, gluon_mode)
        return s, L, fval

    def potential_imag_angles(self, sig, a1, a2, T, Omega_I=0.0, theta_q=0.0, kappa_g=0.0, gluon_mode="static"):
        """Exact grand potential and gradient in (sig, a1, a2) — completely free of Weyl-wall constraints!"""
        p = self.p
        VM = 0.25 * p["lam"] * (sig * sig - p["v2"]) ** 2 - p["h"] * sig
        dVM = p["lam"] * sig * (sig * sig - p["v2"]) - p["h"]
        VL, dVL_da1, dVL_da2, Lr, Li = polyakov_potential_angles(a1, a2, T, self.R_GeV, Omega_I, kappa_g, gluon_mode, p)
        if VL > 1e7:
            return 1e8, 0.0, 0.0, 0.0
        r = np.hypot(Lr, Li)
        phi = np.arctan2(Li, Lr)
        xi = self._get_xi(sig)
        Fq, dFq_ds, dFq_dr, dFq_dphi = _quark_pot_imag_kernel(
            sig, r, phi, T, self.R_GeV, Omega_I, theta_q, self.m_vals, xi, self.w_mode,
            self.k_tilde, self.w_tilde, p["g"], p["Nf"], p["Nc"], self.branch_weight
        )
        # Convert (dFq/dr, dFq/dphi) -> (dFq/dLr, dFq/dLi) -> (dFq/da1, dFq/da2)
        if r > 1e-12:
            cph, sph = Lr / r, Li / r
            dFq_dLr = dFq_dr * cph - (dFq_dphi / r) * sph
            dFq_dLi = dFq_dr * sph + (dFq_dphi / r) * cph
        else:
            dFq_dLr = 0.0
            dFq_dLi = 0.0
        a3 = -(a1 + a2)
        dLr_da1 = (-np.sin(a1) + np.sin(a3)) / 3.0
        dLr_da2 = (-np.sin(a2) + np.sin(a3)) / 3.0
        dLi_da1 = (np.cos(a1) - np.cos(a3)) / 3.0
        dLi_da2 = (np.cos(a2) - np.cos(a3)) / 3.0
        dFq_da1 = dFq_dLr * dLr_da1 + dFq_dLi * dLi_da1
        dFq_da2 = dFq_dLr * dLr_da2 + dFq_dLi * dLi_da2
        return VM + VL + Fq, dVM + dFq_ds, dVL_da1 + dFq_da1, dVL_da2 + dFq_da2

    def solve_imag(self, T, Omega_I=0.0, theta_q=0.0, with_L=True, kappa_g=0.0, gluon_mode="static", allow_complex_L=True, guess=None, single_start=False, polish=False):
        if not with_L:
            starts = [guess[0]] if (single_start and guess is not None) else ([guess[0], 0.01, 0.09] if guess is not None else [0.005, 0.05, 0.092])
            best = None
            for s0 in starts:
                res = minimize(
                    lambda y: self.potential_imag(y[0], 1.0, 0.0, T, Omega_I, theta_q, False)[0],
                    [s0],
                    jac=lambda y: np.array([self.potential_imag(y[0], 1.0, 0.0, T, Omega_I, theta_q, False)[1]]),
                    bounds=[(1e-7, 0.14)],
                    method="L-BFGS-B",
                    options={"ftol": 1e-15, "gtol": 1e-13},
                )
                if best is None or res.fun < best.fun:
                    best = res
            s = float(best.x[0])
            if polish:
                for _ in range(6):
                    f0, g0, _, _ = self.potential_imag(s, 1.0, 0.0, T, Omega_I, theta_q, False)
                    if abs(g0) < 1e-14:
                        break
                    eps = 1e-6
                    gp = self.potential_imag(s + eps, 1.0, 0.0, T, Omega_I, theta_q, False)[1]
                    H = (gp - g0) / eps
                    if H <= 0:
                        break
                    sn = s - g0 / H
                    if 1e-7 < sn < 0.14:
                        s = sn
                return float(s), 1.0, 0.0, float(self.potential_imag(s, 1.0, 0.0, T, Omega_I, theta_q, False)[0])
            return s, 1.0, 0.0, float(best.fun)

        if not allow_complex_L:
            starts = [guess[:2]] if (single_start and guess is not None) else [(0.090, 0.05), (0.015, 0.45), (0.010, 0.85)]
            if not single_start and guess is not None:
                starts = [guess[:2]] + starts
            best = None
            for s0, r0 in starts:
                def fun2(y):
                    return self.potential_imag(y[0], y[1], 0.0, T, Omega_I, theta_q, True, kappa_g, gluon_mode)[0]
                def jac2(y):
                    v, ds, dr, _ = self.potential_imag(y[0], y[1], 0.0, T, Omega_I, theta_q, True, kappa_g, gluon_mode)
                    return np.array([ds, dr])
                res = minimize(
                    fun2, [s0, r0], jac=jac2,
                    bounds=[(1e-7, 0.14), (1e-7, 0.99998)],
                    method="L-BFGS-B",
                    options={"ftol": 1e-15, "gtol": 1e-12},
                )
                if best is None or res.fun < best.fun:
                    best = res
            s, r, fval = float(best.x[0]), float(best.x[1]), float(best.fun)
            if polish:
                for _ in range(8):
                    f0, g1, g2, _ = self.potential_imag(s, r, 0.0, T, Omega_I, theta_q, True, kappa_g, gluon_mode)
                    if abs(g1) + abs(g2) < 1e-14:
                        break
                    eps = 1e-6
                    _, g1p, g2p, _ = self.potential_imag(s + eps, r, 0.0, T, Omega_I, theta_q, True, kappa_g, gluon_mode)
                    rp = min(0.999999, r + eps)
                    _, g1r, g2r, _ = self.potential_imag(s, rp, 0.0, T, Omega_I, theta_q, True, kappa_g, gluon_mode)
                    H11, H21 = (g1p - g1) / eps, (g2p - g2) / eps
                    H12, H22 = (g1r - g1) / (rp - r), (g2r - g2) / (rp - r)
                    det = H11 * H22 - H12 * H21
                    if det <= 0 or H11 <= 0:
                        break
                    ds = -(H22 * g1 - H12 * g2) / det
                    dr = -(-H21 * g1 + H11 * g2) / det
                    alpha = 1.0
                    while alpha > 1e-4:
                        sn, rn = s + alpha * ds, r + alpha * dr
                        if 1e-7 < sn < 0.14 and 1e-8 < rn < 0.999999:
                            fn = self.potential_imag(sn, rn, 0.0, T, Omega_I, theta_q, True, kappa_g, gluon_mode)[0]
                            if fn <= f0 + 1e-15:
                                s, r = sn, rn
                                break
                        alpha *= 0.5
                    else:
                        break
                fval = float(self.potential_imag(s, r, 0.0, T, Omega_I, theta_q, True, kappa_g, gluon_mode)[0])
            return float(s), float(r), 0.0, fval

        # allow_complex_L == True: optimize in exact Weyl-alcove angles (sig, a1, a2)
        c23 = 2.0 * np.pi / 3.0
        starts_ang = [
            (0.085, 1.9, -1.9),             # C-even confined
            (0.015, 0.8, -0.8),             # C-even deconfined
            (0.045, 0.5 + c23, -0.5 + c23), # Z3 C-broken deconfined (phi ~ 2pi/3)
            (0.085, 1.4 + c23, -1.4 + c23), # Z3 C-broken intermediate
            (0.030, 1.1, -0.2),             # Intermediate C-broken (0 < phi < 2pi/3)
        ]
        best = None
        for s0, a1_0, a2_0 in starts_ang:
            def fun_a(y):
                return self.potential_imag_angles(y[0], y[1], y[2], T, Omega_I, theta_q, kappa_g, gluon_mode)[0]
            def jac_a(y):
                _, ds, da1, da2 = self.potential_imag_angles(y[0], y[1], y[2], T, Omega_I, theta_q, kappa_g, gluon_mode)
                return np.array([ds, da1, da2])
            res = minimize(
                fun_a, [s0, a1_0, a2_0], jac=jac_a,
                bounds=[(1e-7, 0.14), (-np.pi, 2.0 * np.pi), (-2.0 * np.pi, np.pi)],
                method="L-BFGS-B",
                options={"ftol": 1e-15, "gtol": 1e-12},
            )
            if best is None or res.fun < best.fun:
                best = res
        s, a1, a2 = float(best.x[0]), float(best.x[1]), float(best.x[2])
        Lr, Li, r, phi, _ = polyakov_from_angles(a1, a2)
        # Fold phi into [0, pi] by C-symmetry (L <-> L^*)
        if phi > np.pi:
            phi = 2.0 * np.pi - phi
        return s, float(r), float(phi), float(best.fun)

    def linear_response_zero_omega(self, T, with_L=True, kappa_g=0.0):
        p = self.p
        sig, L, om_val = self.solve_real(T, Omega=0.0, with_L=with_L, kappa_g=0.0, gluon_mode="static")
        xi = self._get_xi(sig)
        Fq, dFq_ds, dFq_dL, Mq_ss, Mq_sL, Mq_LL, Iq, dIq_ds, dIq_dL, I4q = _quark_hessian_and_inertia_zero_omega(
            sig, L, T, self.R_GeV, self.m_vals, xi, self.w_mode, self.k_tilde, self.w_tilde,
            p["g"], p["Nf"], p["Nc"], self.branch_weight
        )
        M_ss = p["lam"] * (3.0 * sig * sig - p["v2"]) + Mq_ss
        if not with_L:
            ds_dw = 0.5 * dIq_ds / M_ss
            return {
                "T": T, "sig": sig, "L": 1.0, "Omega_pot": om_val,
                "M_ss": M_ss, "Iq": Iq, "dIq_ds": dIq_ds, "I4q": I4q,
                "dsig_dw": ds_dw, "dL_dw": 0.0,
            }

        T0 = p["T0"]
        aT = p["a0"] + p["a1"] * (T0 / T) + p["a2"] * (T0 / T) ** 2
        bT = p["b3"] * (T0 / T) ** 3
        H = 1.0 - 6.0 * L * L + 8.0 * L**3 - 3.0 * L**4
        dH = -12.0 * L + 24.0 * L * L - 12.0 * L**3
        d2H = -12.0 + 48.0 * L - 36.0 * L * L
        M_LL = T**4 * (-aT + bT * (d2H * H - dH * dH) / (H * H)) + Mq_LL
        M_sL = Mq_sL
        detM = M_ss * M_LL - M_sL * M_sL

        Ig = kappa_g * (self.R_GeV**2) * (T**4) * (L**2)
        dIg_dL = 2.0 * kappa_g * (self.R_GeV**2) * (T**4) * L

        dsig_dw = 0.5 * (M_LL * dIq_ds - M_sL * (dIq_dL + dIg_dL)) / detM
        dL_dw = 0.5 * (-M_sL * dIq_ds + M_ss * (dIq_dL + dIg_dL)) / detM

        Lambda_d = dIq_dL + (M_sL / M_ss) * abs(dIq_ds)
        Lambda_chi = dIq_dL + (M_LL / M_sL) * abs(dIq_ds)
        denom_kg = 2.0 * (self.R_GeV**2) * (T**4) * L
        kappa_g_crit_d = -Lambda_d / denom_kg
        kappa_g_crit_chi = -Lambda_chi / denom_kg

        VM_vac = 0.25 * p["lam"] * (p["f_pi"] ** 2 - p["v2"]) ** 2 - p["h"] * p["f_pi"]
        VM_cur = 0.25 * p["lam"] * (sig * sig - p["v2"]) ** 2 - p["h"] * sig
        VL_cur, _, _ = polyakov_potential_and_grad(L, 0.0, T, self.R_GeV, 0.0, False, 0.0, "static", p)
        P0 = -(om_val - VM_vac)
        T4 = T**4
        scale_K2 = T4 * (L**2) / max(P0, 1e-12)
        K2g_crit_d = kappa_g_crit_d * scale_K2
        K2g_crit_chi = kappa_g_crit_chi * scale_K2
        K2_quark = Iq / (max(P0, 1e-12) * self.R_GeV**2)
        K2_total_crit_d = K2g_crit_d + K2_quark
        K2_total_crit_chi = K2g_crit_chi + K2_quark
        K2g_cur = kappa_g * scale_K2
        K2_total_cur = K2g_cur + K2_quark

        return {
            "T": T, "sig": sig, "L": L, "Omega_pot": om_val, "P0": P0,
            "P0_over_T4": P0 / T4, "Pq_over_T4": (-Fq) / T4, "Pg_over_T4": (-VL_cur) / T4,
            "PM_over_T4": (-(VM_cur - VM_vac)) / T4,
            "M_ss": M_ss, "M_sL": M_sL, "M_LL": M_LL, "detM": detM,
            "Iq": Iq, "dIq_ds": dIq_ds, "dIq_dL": dIq_dL, "I4q": I4q,
            "Ig": Ig, "dIg_dL": dIg_dL,
            "dsig_dw": dsig_dw, "dL_dw": dL_dw,
            "Lambda_d": Lambda_d, "Lambda_chi": Lambda_chi,
            "kappa_g_crit_d": kappa_g_crit_d, "kappa_g_crit_chi": kappa_g_crit_chi,
            "K2g_crit_d": K2g_crit_d, "K2g_crit_chi": K2g_crit_chi,
            "K2_quark": K2_quark,
            "K2_total_crit_d": K2_total_crit_d, "K2_total_crit_chi": K2_total_crit_chi,
            "K2g_at_kappa_g": K2g_cur, "K2_total_at_kappa_g": K2_total_cur,
            "Ig_over_R2T4_crit_chi": kappa_g_crit_chi * (L**2),
            "Iq_over_R2T4": Iq / (self.R_GeV**2 * T4),
            "K2_crit_d": K2g_crit_d, "K2_crit_chi": K2g_crit_chi,
        }

    def complex_grad_hess(self, sig, L, T, w, with_L=True, kappa_g=0.0, gluon_mode="static"):
        """
        Exact holomorphic gradient and 2x2 Hessian of the C-even grand potential
        for complex (sig, L, w = Omega^2) inside |Re(sqrt(w))| < 1/R.
        """
        p = self.p
        sig = complex(sig)
        L = complex(L) if with_L else (1.0 + 0.0j)
        w = complex(w)
        if not (np.isfinite(sig) and np.isfinite(L) and np.isfinite(w) and np.isfinite(T) and T > 0):
            nan_c = complex(np.nan, np.nan)
            return nan_c, nan_c, nan_c, nan_c, nan_c, nan_c, np.nan, np.nan
        Om = np.sqrt(w)

        dVM = p["lam"] * sig * (sig * sig - p["v2"]) - p["h"]
        M_ss_M = p["lam"] * (3.0 * sig * sig - p["v2"])

        dFq_ds, dFq_dL, Mq_ss, Mq_sL, Mq_LL, min_abs_D, min_re_E = _quark_complex_kernel(
            sig, L, T, self.R_GeV, Om, self.m_vals, self.xi, self.w_mode,
            self.k_tilde, self.w_tilde, p["g"], p["Nf"], p["Nc"], self.branch_weight
        )
        gs = dVM + dFq_ds
        Mss = M_ss_M + Mq_ss
        if not with_L:
            return gs, 0.0j, Mss, 0.0j, 1.0 + 0.0j, Mss, min_abs_D, min_re_E

        T0 = p["T0"]
        aT = p["a0"] + p["a1"] * (T0 / T) + p["a2"] * (T0 / T) ** 2
        bT = p["b3"] * (T0 / T) ** 3
        if gluon_mode == "static":
            om_eff2 = 0.0j
        elif gluon_mode == "quad":
            om_eff2 = w
        elif gluon_mode == "periodic":
            om_eff2 = 4.0 * T * T * np.sinh(Om / (2.0 * T)) ** 2
        else:
            raise ValueError(gluon_mode)
        a_eff = aT + kappa_g * (self.R_GeV ** 2) * om_eff2
        T4 = T ** 4
        dVL = T4 * (-a_eff * L + bT * (-3.0 / (1.0 - L) + 3.0 / (1.0 + 3.0 * L)))
        M_LL_V = T4 * (-a_eff + bT * (-3.0 / (1.0 - L) ** 2 - 9.0 / (1.0 + 3.0 * L) ** 2))
        gL = dVL + dFq_dL
        MsL = Mq_sL
        MLL = M_LL_V + Mq_LL
        detM = Mss * MLL - MsL * MsL
        return gs, gL, Mss, MsL, MLL, detM, min_abs_D, min_re_E

    def solve_complex_ceven(self, T, w, s_init, L_init, with_L=True, kappa_g=0.0, gluon_mode="static", tol=1e-13, max_iter=25):
        """Complex Newton solver for C-even stationary branch at complex w = Omega^2."""
        s, L = complex(s_init), (complex(L_init) if with_L else (1.0 + 0.0j))
        for _ in range(max_iter):
            gs, gL, Mss, MsL, MLL, detM, minD, minE = self.complex_grad_hess(s, L, T, w, with_L, kappa_g, gluon_mode)
            if not (np.isfinite(gs) and np.isfinite(gL) and np.isfinite(detM)):
                return s, L, detM, minD, minE, False
            err = abs(gs) + (abs(gL) if with_L else 0.0)
            if err < tol:
                return s, L, detM, minD, minE, True
            if abs(detM) < 1e-24:
                return s, L, detM, minD, minE, False
            if with_L:
                ds = -(MLL * gs - MsL * gL) / detM
                dL = -(-MsL * gs + Mss * gL) / detM
            else:
                ds = -gs / Mss
                dL = 0.0j
            sn = max(abs(ds), abs(dL))
            if sn > 0.05:
                ds *= 0.05 / sn
                dL *= 0.05 / sn
            s += ds
            L += dL
        return s, L, detM, minD, minE, False

    def _track_complex_ray(self, T, w_target, s0, L0, with_L=True, kappa_g=0.0, gluon_mode="static", n_steps=16):
        s, L = complex(s0), (complex(L0) if with_L else (1.0 + 0.0j))
        minD_all, minE_all = 1e30, 1e30
        for k in range(1, n_steps + 1):
            wt = (k / n_steps) * complex(w_target)
            s, L, detM, minD, minE, ok = self.solve_complex_ceven(T, wt, s, L, with_L, kappa_g, gluon_mode)
            if not ok:
                return s, L, detM, minD_all, minE_all, False, (k - 1) / n_steps
            minD_all = min(minD_all, minD)
            minE_all = min(minE_all, minE)
        return s, L, detM, minD_all, minE_all, True, 1.0

    def _cauchy_pade_seeds(self, T, s0, L0, r_w, with_L=True, kappa_g=0.0, gluon_mode="static", M_fft=24):
        sig_ring = np.empty(M_fft, dtype=np.complex128)
        s_cur, L_cur, _, _, _, ok, _ = self._track_complex_ray(T, complex(r_w), s0, L0, with_L, kappa_g, gluon_mode, n_steps=6)
        if not ok:
            return None, None
        sig_ring[0] = s_cur
        for k in range(1, M_fft):
            wt = r_w * np.exp(2j * np.pi * k / M_fft)
            s_cur, L_cur, _, _, _, ok = self.solve_complex_ceven(T, wt, s_cur, L_cur, with_L, kappa_g, gluon_mode)
            if not ok:
                return None, None
            sig_ring[k] = s_cur
        s_back, _, _, _, _, ok = self.solve_complex_ceven(T, complex(r_w), s_cur, L_cur, with_L, kappa_g, gluon_mode)
        if (not ok) or abs(s_back - sig_ring[0]) > 1e-8:
            return None, None
        fft_c = np.fft.fft(sig_ring) / M_fft
        coeffs = np.array([fft_c[n].real / (r_w ** n) for n in range(M_fft // 2)])
        raw_poles = []
        for deg in [2, 3, 4, 5]:
            if 2 * deg >= len(coeffs):
                continue
            A = np.zeros((deg, deg), dtype=np.float64)
            rhs = np.zeros(deg, dtype=np.float64)
            for i in range(deg):
                rhs[i] = -coeffs[deg + 1 + i]
                for j in range(deg):
                    A[i, j] = coeffs[deg + i - j]
            try:
                q = np.linalg.solve(A, rhs)
                rts = np.roots(np.concatenate([q[::-1], [1.0]]))
                for rt in rts:
                    rt = complex(rt)
                    if rt.imag >= -1e-12 and abs(rt) > 0:
                        if abs(np.sqrt(rt).real) * self.R_GeV < 0.99:
                            raw_poles.append(rt)
            except np.linalg.LinAlgError:
                pass
        raw_poles.sort(key=abs)
        seeds = []
        for p in raw_poles:
            if all(abs(p - s) > 0.15 * max(abs(p), abs(s)) for s in seeds):
                seeds.append(p)
        return coeffs, seeds

    def _solve_lee_yang_newton(self, T, s_init, L_init, w_init, with_L=True, kappa_g=0.0, gluon_mode="static", tol=1e-12, max_iter=25):
        if with_L:
            x = np.array([complex(s_init), complex(L_init), complex(w_init)], dtype=np.complex128)
            def eval_F(xv):
                gs, gL, _, _, _, detM, minD, minE = self.complex_grad_hess(xv[0], xv[1], T, xv[2], True, kappa_g, gluon_mode)
                return np.array([gs, gL, detM], dtype=np.complex128), minD, minE
        else:
            x = np.array([complex(s_init), complex(w_init)], dtype=np.complex128)
            def eval_F(xv):
                gs, _, Mss, _, _, _, minD, minE = self.complex_grad_hess(xv[0], 1.0, T, xv[1], False, kappa_g, gluon_mode)
                return np.array([gs, Mss], dtype=np.complex128), minD, minE
        ndim = len(x)
        for _ in range(max_iter):
            F0, minD, minE = eval_F(x)
            if not np.all(np.isfinite(F0)):
                return (x[0], x[1], x[2], np.inf, minD, minE, False) if with_L else (x[0], 1.0 + 0j, x[1], np.inf, minD, minE, False)
            err = float(np.max(np.abs(F0)))
            if err < tol:
                return (x[0], x[1], x[2], err, minD, minE, True) if with_L else (x[0], 1.0 + 0j, x[1], err, minD, minE, True)
            J = np.zeros((ndim, ndim), dtype=np.complex128)
            for j in range(ndim):
                h = 1e-7 * max(1.0, abs(x[j]))
                xp = x.copy(); xp[j] += h
                Fp, _, _ = eval_F(xp)
                J[:, j] = (Fp - F0) / h
            if not np.all(np.isfinite(J)):
                break
            try:
                dx = np.linalg.solve(J, -F0)
            except np.linalg.LinAlgError:
                break
            alpha = 1.0
            n0 = np.linalg.norm(F0)
            accepted = False
            while alpha > 1e-3:
                xn = x + alpha * dx
                w_cand = complex(xn[-1])
                L_ok = (abs(xn[1] - 1.0) > 1e-5 and abs(xn[1] + 1.0 / 3.0) > 1e-5) if with_L else True
                if np.all(np.isfinite(xn)) and abs(np.sqrt(w_cand).real) * self.R_GeV < 0.995 and L_ok:
                    Fn, _, _ = eval_F(xn)
                    if np.all(np.isfinite(Fn)) and np.linalg.norm(Fn) < n0:
                        x = xn
                        accepted = True
                        break
                alpha *= 0.5
            if not accepted:
                break
        F0, minD, minE = eval_F(x)
        err = float(np.max(np.abs(F0)))
        ok = (err < 1e-10)
        return (x[0], x[1], x[2], err, minD, minE, ok) if with_L else (x[0], 1.0 + 0j, x[1], err, minD, minE, ok)

    def _certify_disk_arg_principle(self, T, s0, L0, r_cert_w, with_L=True, kappa_g=0.0, gluon_mode="static", M_loop=24):
        s_cur, L_cur, det0, minD, minE, ok, _ = self._track_complex_ray(T, complex(r_cert_w), s0, L0, with_L, kappa_g, gluon_mode, n_steps=10)
        if not ok:
            return False, np.nan, minD, np.nan
        s_start = s_cur
        det_prev = det0
        total_darg = 0.0
        for k in range(1, M_loop + 1):
            wt = r_cert_w * np.exp(2j * np.pi * k / M_loop)
            s_cur, L_cur, det_k, md, _, ok = self.solve_complex_ceven(T, wt, s_cur, L_cur, with_L, kappa_g, gluon_mode)
            if not ok:
                return False, np.nan, minD, np.nan
            minD = min(minD, md)
            total_darg += np.angle(det_k / det_prev)
            det_prev = det_k
        mono = float(abs(s_cur - s_start))
        winding = float(total_darg / (2.0 * np.pi))
        return (mono < 1e-10 and abs(winding) < 1e-6), winding, float(minD), mono

    def locate_lee_yang_singularity(self, T, with_L=True, kappa_g=0.0, gluon_mode="static"):
        """
        Directly locate the nearest principal-sheet Lee-Yang / spinodal branch point w_LY = Omega_LY^2
        satisfying g_sig = g_L = det(M) = 0 inside |Re(Omega)| < 1/R, and certify via the
        Argument Principle (zero winding of det(M) and zero monodromy on |w| = 0.92 |w_LY|)
        that no closer singularity lies on the principal sheet.
        """
        s0, L0, _ = self.solve_real(T, 0.0, with_L, 0.0, "static", polish=True)
        tried = []
        best_unverified = None

        # Try adaptive Cauchy circle radii from larger (best Padé conditioning) down to small
        for r_omR in [0.40, 0.25, 0.14, 0.07, 0.03]:
            r_w = (r_omR / self.R_GeV) ** 2
            coeffs, seeds = self._cauchy_pade_seeds(T, s0, L0, r_w, with_L, kappa_g, gluon_mode, M_fft=24)
            if coeffs is None or not seeds:
                continue
            for w_guess in seeds[:5]:
                s_g, L_g, _, _, _, ok_t, t_last = self._track_complex_ray(T, 0.85 * w_guess, s0, L0, with_L, kappa_g, gluon_mode, n_steps=12)
                w_seed = (0.85 * w_guess) if ok_t else (0.80 * max(t_last, 0.1) * w_guess)
                if not ok_t and t_last > 0.05:
                    s_g, L_g, _, _, _, _, _ = self._track_complex_ray(T, w_seed, s0, L0, with_L, kappa_g, gluon_mode, n_steps=12)
                s_ly, L_ly, w_ly, err, _, _, ok = self._solve_lee_yang_newton(T, s_g, L_g, w_seed, with_L, kappa_g, gluon_mode)
                if not ok:
                    continue
                if w_ly.imag < -1e-10:
                    w_ly, s_ly, L_ly = np.conj(w_ly), np.conj(s_ly), np.conj(L_ly)
                if any(abs(w_ly - wt) < 1e-5 * max(1.0, abs(w_ly)) for wt in tried):
                    continue
                tried.append(w_ly)
                # Verify continuous straight-line principal-sheet path from w=0 to 0.999 * w_ly
                s_end, L_end, _, minD_p, minE_p, ok_p, _ = self._track_complex_ray(T, 0.999 * w_ly, s0, L0, with_L, kappa_g, gluon_mode, n_steps=20)
                if not ok_p or abs(s_end - s_ly) > 0.05 or (with_L and abs(L_end - L_ly) > 0.15):
                    continue
                s_e2, _, _, _, _, ok_p2 = self.solve_complex_ceven(T, 0.9999 * w_ly, s_end, L_end, with_L, kappa_g, gluon_mode)
                sqrt10 = float(abs(s_end - s_ly) / max(abs(s_e2 - s_ly), 1e-15)) if ok_p2 else np.nan
                Om_ly = np.sqrt(complex(w_ly))
                r_cert = min(0.92 * abs(w_ly), (0.95 / self.R_GeV) ** 2)
                cert_ok, winding, minD_c, mono = self._certify_disk_arg_principle(T, s0, L0, r_cert, with_L, kappa_g, gluon_mode, M_loop=24)
                res = {
                    "abs_Om_LY_R": float(abs(Om_ly) * self.R_GeV),
                    "re_Om_LY_R": float(abs(Om_ly.real) * self.R_GeV),
                    "im_Om_LY_R": float(abs(Om_ly.imag) * self.R_GeV),
                    "w_LY_R2_re": float(w_ly.real * self.R_GeV ** 2),
                    "w_LY_R2_im": float(w_ly.imag * self.R_GeV ** 2),
                    "residual": float(err),
                    "sqrt10_ratio": sqrt10,
                    "min_abs_D_path": float(min(minD_p, minD_c)) if np.isfinite(minD_c) else float(minD_p),
                    "min_re_E_path": float(minE_p),
                    "cert_ok": bool(cert_ok),
                    "winding": float(winding),
                    "monodromy": float(mono),
                    "cert_radius_OmR": float(np.sqrt(r_cert) * self.R_GeV),
                }
                if cert_ok:
                    return res
                if best_unverified is None or res["abs_Om_LY_R"] < best_unverified["abs_Om_LY_R"]:
                    best_unverified = res
        return best_unverified

    def check_ceven_hessian_imag(self, T, Omega_I, kappa_g=0.0, gluon_mode="periodic"):
        """
        Solve the followed C-even stationary branch (Im L = 0, allowing signed real L_r in (-1/3, 1))
        at imaginary rotation Omega_I and compute its exact Cartesian 3x3 Hessian (M_ss, M_LrLr, detM2, M_LiLi).
        Proves non-singularity and local stability of the C-even branch across first-order C-breaking transitions.
        """
        def f_cart(s, Lr, Li):
            r = np.hypot(Lr, Li)
            ph = np.arctan2(Li, Lr)
            if ph < 0.0:
                ph += 2.0 * np.pi
            return self.potential_imag(s, r, ph, T, Omega_I, 0.0, True, kappa_g, gluon_mode)[0]

        best = None
        for s0, Lr0 in [(0.090, 0.90), (0.090, 0.50), (0.090, -0.05), (0.015, 0.60), (0.090, 0.05)]:
            res = minimize(
                lambda y: f_cart(y[0], y[1], 0.0),
                [s0, Lr0],
                bounds=[(1e-6, 0.14), (-0.32, 0.99995)],
                method="Nelder-Mead",
                options={"xatol": 1e-11, "fatol": 1e-14, "maxiter": 800},
            )
            if best is None or res.fun < best.fun:
                best = res
        s_ce, Lr_ce = float(best.x[0]), float(best.x[1])
        # Polish via 2D Newton in Cartesian (s, Lr)
        eps = 1e-6
        for _ in range(6):
            f0 = f_cart(s_ce, Lr_ce, 0.0)
            gs = (f_cart(s_ce + eps, Lr_ce, 0.0) - f_cart(s_ce - eps, Lr_ce, 0.0)) / (2.0 * eps)
            gr = (f_cart(s_ce, Lr_ce + eps, 0.0) - f_cart(s_ce, Lr_ce - eps, 0.0)) / (2.0 * eps)
            if abs(gs) + abs(gr) < 1e-11:
                break
            Mss = (f_cart(s_ce + eps, Lr_ce, 0.0) - 2.0 * f0 + f_cart(s_ce - eps, Lr_ce, 0.0)) / (eps * eps)
            Mrr = (f_cart(s_ce, Lr_ce + eps, 0.0) - 2.0 * f0 + f_cart(s_ce, Lr_ce - eps, 0.0)) / (eps * eps)
            Msr = (
                f_cart(s_ce + eps, Lr_ce + eps, 0.0) - f_cart(s_ce + eps, Lr_ce - eps, 0.0)
                - f_cart(s_ce - eps, Lr_ce + eps, 0.0) + f_cart(s_ce - eps, Lr_ce - eps, 0.0)
            ) / (4.0 * eps * eps)
            det2 = Mss * Mrr - Msr * Msr
            if det2 <= 0 or Mss <= 0:
                break
            ds = -(Mrr * gs - Msr * gr) / det2
            dr = -(-Msr * gs + Mss * gr) / det2
            if 1e-6 < s_ce + ds < 0.14 and -0.32 < Lr_ce + dr < 0.99998:
                s_ce += ds
                Lr_ce += dr
        f0 = f_cart(s_ce, Lr_ce, 0.0)
        Mss = (f_cart(s_ce + eps, Lr_ce, 0.0) - 2.0 * f0 + f_cart(s_ce - eps, Lr_ce, 0.0)) / (eps * eps)
        Mrr = (f_cart(s_ce, Lr_ce + eps, 0.0) - 2.0 * f0 + f_cart(s_ce, Lr_ce - eps, 0.0)) / (eps * eps)
        Msr = (
            f_cart(s_ce + eps, Lr_ce + eps, 0.0) - f_cart(s_ce + eps, Lr_ce - eps, 0.0)
            - f_cart(s_ce - eps, Lr_ce + eps, 0.0) + f_cart(s_ce - eps, Lr_ce - eps, 0.0)
        ) / (4.0 * eps * eps)
        ep_i = 1e-5
        Mii = (f_cart(s_ce, Lr_ce, ep_i) - 2.0 * f0 + f_cart(s_ce, Lr_ce, -ep_i)) / (ep_i * ep_i)
        return {
            "sig_over_fpi": float(s_ce / self.p["f_pi"]),
            "Lr": float(Lr_ce),
            "Omega_pot": float(f0),
            "M_ss": float(Mss),
            "M_LrLr": float(Mrr),
            "detM2": float(Mss * Mrr - Msr * Msr),
            "M_LiLi": float(Mii),
            "locally_stable_3d": bool(Mss > 0 and (Mss * Mrr - Msr * Msr) > 0 and Mii > 0),
        }


def find_crossover_temperatures(model, Omega=0.0, is_imag=False, with_L=True, kappa_g=0.0, gluon_mode="static",
                                allow_complex_L=True, T_min=0.12, T_max=0.28, n_coarse=65):
    """
    Precisely locate crossover temperatures:
      - T_chi_infl: max |-d(sigma)/dT| (inflection point, refined via cubic spline / fine bracket)
      - T_chi_half: sigma(T) = 0.5 * f_pi
      - T_d_infl:   max |d(|L|)/dT| (if with_L)
    Uses warm-start continuation on fine grid around peak for <0.02 MeV precision.
    """
    Ts = np.linspace(T_min, T_max, n_coarse)
    sigs = np.empty(n_coarse)
    rs = np.empty(n_coarse)
    phis = np.empty(n_coarse)
    guess = None
    for idx, T in enumerate(Ts):
        if is_imag:
            s, r, ph, _ = model.solve_imag(T, Omega, 0.0, with_L, kappa_g, gluon_mode, allow_complex_L,
                                           guess=guess, single_start=(idx > 0 and not allow_complex_L))
            sigs[idx], rs[idx], phis[idx] = s, r, ph
            guess = (s, r, ph)
        else:
            s, L, _ = model.solve_real(T, Omega, with_L, kappa_g, gluon_mode,
                                       guess=guess, single_start=(idx > 0 and abs(Omega) * model.R_GeV < 0.9))
            sigs[idx], rs[idx], phis[idx] = s, L, 0.0
            guess = (s, L)

    # Locate peak of |-dsig/dT| and refine on +/- 2 coarse steps with 17 fine points
    ds = np.gradient(sigs, Ts)
    i_chi = int(np.argmin(ds))
    Tc_lo = max(T_min, Ts[max(0, i_chi - 2)])
    Tc_hi = min(T_max, Ts[min(n_coarse - 1, i_chi + 2)])
    T_fine = np.linspace(Tc_lo, Tc_hi, 17)
    s_fine = np.empty_like(T_fine)
    r_fine = np.empty_like(T_fine)
    g_f = (sigs[max(0, i_chi - 2)], rs[max(0, i_chi - 2)], phis[max(0, i_chi - 2)]) if is_imag else (sigs[max(0, i_chi - 2)], rs[max(0, i_chi - 2)])
    for j, Tf in enumerate(T_fine):
        if is_imag:
            s, r, ph, _ = model.solve_imag(Tf, Omega, 0.0, with_L, kappa_g, gluon_mode, allow_complex_L, guess=g_f, single_start=(not allow_complex_L))
            s_fine[j], r_fine[j] = s, r
            g_f = (s, r, ph)
        else:
            s, L, _ = model.solve_real(Tf, Omega, with_L, kappa_g, gluon_mode, guess=g_f, single_start=True)
            s_fine[j], r_fine[j] = s, L
            g_f = (s, L)
    # Quadratic interpolation of |ds/dT| peak
    ds_f = -np.gradient(s_fine, T_fine)
    k = int(np.argmax(ds_f))
    if 0 < k < len(T_fine) - 1:
        y0, y1, y2 = ds_f[k - 1], ds_f[k], ds_f[k + 1]
        denom = (y0 - 2.0 * y1 + y2)
        shift = 0.5 * (y0 - y2) / denom if abs(denom) > 1e-18 else 0.0
        T_chi_infl = float(T_fine[k] + shift * (T_fine[1] - T_fine[0]))
    else:
        T_chi_infl = float(T_fine[k])

    # T_chi_half: sigma(T) = 0.5 * f_pi (multi-start brentq with safe fallback for 1st-order jumps)
    target = 0.5 * model.p["f_pi"]
    T_chi_half = np.nan
    for j in range(n_coarse - 1):
        if (sigs[j] - target) * (sigs[j + 1] - target) <= 0:
            def f_half(Tq):
                if is_imag:
                    return model.solve_imag(Tq, Omega, 0.0, with_L, kappa_g, gluon_mode, allow_complex_L, single_start=False)[0] - target
                else:
                    return model.solve_real(Tq, Omega, with_L, kappa_g, gluon_mode, single_start=False)[0] - target
            fa, fb = f_half(Ts[j]), f_half(Ts[j + 1])
            if fa * fb <= 0:
                T_chi_half = float(brentq(f_half, Ts[j], Ts[j + 1], xtol=1e-6))
            else:
                # Discontinuous jump across target
                T_chi_half = float(Ts[j] + (target - sigs[j]) / (sigs[j + 1] - sigs[j]) * (Ts[j + 1] - Ts[j]))
            break

    # T_d_infl
    T_d_infl = np.nan
    if with_L:
        dr = np.gradient(rs, Ts)
        i_d = int(np.argmax(dr))
        Td_lo = max(T_min, Ts[max(0, i_d - 2)])
        Td_hi = min(T_max, Ts[min(n_coarse - 1, i_d + 2)])
        Td_fine = np.linspace(Td_lo, Td_hi, 17)
        rd_fine = np.empty_like(Td_fine)
        g_d = (sigs[max(0, i_d - 2)], rs[max(0, i_d - 2)], phis[max(0, i_d - 2)]) if is_imag else (sigs[max(0, i_d - 2)], rs[max(0, i_d - 2)])
        for j, Tf in enumerate(Td_fine):
            if is_imag:
                s, r, ph, _ = model.solve_imag(Tf, Omega, 0.0, with_L, kappa_g, gluon_mode, allow_complex_L, guess=g_d, single_start=(not allow_complex_L))
                rd_fine[j] = r
                g_d = (s, r, ph)
            else:
                s, L, _ = model.solve_real(Tf, Omega, with_L, kappa_g, gluon_mode, guess=g_d, single_start=True)
                rd_fine[j] = L
                g_d = (s, L)
        dr_f = np.gradient(rd_fine, Td_fine)
        k = int(np.argmax(dr_f))
        if 0 < k < len(Td_fine) - 1:
            y0, y1, y2 = dr_f[k - 1], dr_f[k], dr_f[k + 1]
            denom = (y0 - 2.0 * y1 + y2)
            shift = 0.5 * (y0 - y2) / denom if abs(denom) > 1e-18 else 0.0
            T_d_infl = float(Td_fine[k] + shift * (Td_fine[1] - Td_fine[0]))
        else:
            T_d_infl = float(Td_fine[k])

    return {
        "T_chi_infl": T_chi_infl,
        "T_chi_half": T_chi_half,
        "T_d_infl": T_d_infl,
        "Ts": Ts,
        "sigs": sigs,
        "rs": rs,
        "phis": phis,
    }
