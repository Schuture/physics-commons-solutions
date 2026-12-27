#!/usr/bin/env python3
"""
Dual-gated 2DEG phase boundary, elastic moduli, Spivak-Kivelson inputs,
and Matus-Holder (2026) defect parameters along BOTH the high-density and
reentrant low-density edges of the Wigner crystal dome.

Implements (Hartree atomic units: e^2/(4*pi*eps_0) = a_B = Ha = m = hbar = 1):
1. Valenti et al. (2025, arXiv:2501.16430) App. B: exact classical + harmonic
   triangular WC energy delta E_Cl + E_SemiCl/N, Lindemann parameter gamma(r_s,d),
   and elastic moduli C_s(r_s,d), C_b(r_s,d) cross-checked between the q->0
   dynamical matrix and homogeneous strain derivatives.
2. Attaccalite et al. (2002, cond-mat/0109492) Coulomb energy functional
   epsilon^Coul(r_s, zeta) and Gori-Giorgi et al. (2004, cond-mat/0403050)
   spin-summed pair-distribution function g(x; r_s, zeta), verified against
   S(0)=0 and the virial theorem.
3. Skinner-Fogler variational fluid energy (Valenti et al. App. A) and
   Hansen-Verlet criterion calibrated at r_s=30.1, plus Yang et al. (2024,
   arXiv:2410.07445) global Pade correlation functional for r_s <= 30.
4. Lindemann boundary points along both edges and the Hansen-Verlet estimate.
   See refine_boundary_and_defects.py for the linearized density contrasts.
5. Small-cell classical defect estimates. For the finite-size extrapolation
   and matched-density protocol see defect_scaling.py.
"""

import json
import math
from functools import lru_cache
from pathlib import Path
import mpmath as mp
import numpy as np
from scipy import integrate, optimize, special

I0_EXACT = float(7 * mp.zeta(3) / (mp.pi ** 2))


# ---------------------------------------------------------------------------
# 1. Dual-gated potential V_sc(r) and derivatives (real-space Bessel K_m series)
# ---------------------------------------------------------------------------
def v_sc_and_derivs(r, d):
    """
    Exact V(r), V'(r), V''(r) for V_sc(r) = (2/d) sum_{k>=0} K_0((2k+1)*pi*r/(2d)).
    Uses exact Bessel identities: K_0'(z) = -K_1(z), K_0''(z) = K_0(z) + K_1(z)/z.
    Vectorized over numpy array r (all r > 0).
    """
    r = np.asarray(r, dtype=np.float64)
    if np.isinf(d):
        return 1.0 / r, -1.0 / (r ** 2), 2.0 / (r ** 3)
    c = math.pi / (2.0 * d)
    V = np.zeros_like(r)
    Vp = np.zeros_like(r)
    Vpp = np.zeros_like(r)
    # Note: for very small c*r, K_0 series needs many terms; caller uses Ewald for large d/r_s.
    for k in range(2000):
        fac = (2 * k + 1) * c
        arg = fac * r
        # Keep the leading term even at very weak interaction.
        mask = arg < (700.0 if k == 0 else 70.0)
        if not np.any(mask):
            break
        am = arg[mask]
        k0 = special.k0(am)
        k1 = special.k1(am)
        V[mask] += k0
        Vp[mask] -= fac * k1
        Vpp[mask] += (fac ** 2) * (k0 + k1 / am)
    pref = 2.0 / d
    return pref * V, pref * Vp, pref * Vpp


# ---------------------------------------------------------------------------
# 2. Triangular Wigner crystal: classical energy, dynamical matrix, moduli
# ---------------------------------------------------------------------------
def tri_basis(r_s):
    """Basis vectors a1, a2, reciprocal b1, b2, lattice constant a, density n."""
    n = 1.0 / (math.pi * r_s ** 2)
    a = ((4.0 / 3.0) ** 0.25) / math.sqrt(n)
    a1 = np.array([a, 0.0])
    a2 = np.array([0.5 * a, 0.5 * math.sqrt(3.0) * a])
    b1 = (2.0 * math.pi / a) * np.array([1.0, -1.0 / math.sqrt(3.0)])
    b2 = (2.0 * math.pi / a) * np.array([0.0, 2.0 / math.sqrt(3.0)])
    return n, a, a1, a2, b1, b2


def _sr_coulomb_derivs(r, sqrt_eta):
    """f(r)=erfc(s*r)/r, f'(r), f''(r) where s = sqrt_eta."""
    sr = sqrt_eta * r
    er = special.erfc(sr)
    ex = np.exp(-(sr ** 2))
    c = 2.0 * sqrt_eta / math.sqrt(math.pi)
    f = er / r
    fp = -(er / (r ** 2) + c * ex / r)
    fpp = 2.0 * er / (r ** 3) + 2.0 * c * ex / (r ** 2) + 2.0 * c * (sqrt_eta ** 2) * ex
    return f, fp, fpp


def _lattice_vectors(a1, a2, nmax, exclude_zero=True):
    m = np.arange(-nmax, nmax + 1)
    m1, m2 = np.meshgrid(m, m, indexing="ij")
    m1, m2 = m1.ravel(), m2.ravel()
    if exclude_zero:
        nz = (m1 != 0) | (m2 != 0)
        m1, m2 = m1[nz], m2[nz]
    vecs = m1[:, None] * a1[None, :] + m2[:, None] * a2[None, :]
    norms = np.linalg.norm(vecs, axis=1)
    return vecs, norms


def wc_classical_energy(r_s, d):
    """Exact classical energy per electron delta E_Cl(r_s, d) in Ha."""
    rd = d / r_s
    n, a, a1, a2, b1, b2 = tri_basis(r_s)
    if rd <= 0.75:
        n_R = max(5, int(math.ceil(22.0 * d / a)) + 2)
        _, norms = _lattice_vectors(a1, a2, n_R)
        # Keep only r where pi*r/(2d) < 40
        keep = norms < (40.0 * 2.0 * d / math.pi)
        V, _, _ = v_sc_and_derivs(norms[keep], d)
        return -math.pi * n * d + 0.5 * float(np.sum(V))
    # Ewald separation for rd > 0.75 (or d = inf)
    eta = math.pi * n
    sqrt_eta = math.sqrt(eta)
    _, r_norms = _lattice_vectors(a1, a2, 7)
    _, g_norms = _lattice_vectors(b1, b2, 9)
    u_sr = -2.0 * sqrt_eta / math.sqrt(math.pi) + (0.0 if np.isinf(d) else math.log(2.0) / d)
    u_sr += float(np.sum(special.erfc(sqrt_eta * r_norms) / r_norms))
    u_lr = -n * 2.0 * math.sqrt(math.pi / eta)
    if np.isinf(d):
        img = 0.0
    else:
        arg = 2.0 * g_norms * d
        img = np.where(arg < 700.0, 2.0 / (np.exp(np.minimum(arg, 700.0)) + 1.0), 0.0)
    v_lr = (2.0 * math.pi / g_norms) * (special.erfc(g_norms / (2.0 * sqrt_eta)) - img)
    u_lr += n * float(np.sum(v_lr))
    return 0.5 * (u_sr + u_lr)


class WCDynamicalMatrix:
    """Precomputed lattice sums for fast phonon spectrum & Lindemann evaluation."""

    def __init__(self, r_s, d):
        self.r_s = r_s
        self.d = d
        self.rd = d / r_s
        self.n, self.a, self.a1, self.a2, self.b1, self.b2 = tri_basis(r_s)
        if self.rd <= 0.75:
            self.mode = "real"
            n_R = max(5, int(math.ceil(22.0 * d / self.a)) + 2)
            R, rnorm = _lattice_vectors(self.a1, self.a2, n_R)
            keep = rnorm < (38.0 * 2.0 * d / math.pi)
            self.R = R[keep]
            rnorm = rnorm[keep]
            _, Vp, Vpp = v_sc_and_derivs(rnorm, d)
            rhat = self.R / rnorm[:, None]
            # kappa_{ab}(R) = d_a d_b V(R) = (Vp/r)*(delta - rhat rhat) + Vpp * rhat rhat
            self.c_perp = Vp / rnorm
            self.c_par = Vpp
            self.rhat = rhat
        else:
            self.mode = "ewald"
            eta = math.pi * self.n
            self.sqrt_eta = math.sqrt(eta)
            R, rnorm = _lattice_vectors(self.a1, self.a2, 6)
            self.R = R
            _, fp, fpp = _sr_coulomb_derivs(rnorm, self.sqrt_eta)
            self.c_perp = fp / rnorm
            self.c_par = fpp
            self.rhat = R / rnorm[:, None]
            G, gnorm = _lattice_vectors(self.b1, self.b2, 8)
            self.G = G
            self.gnorm = gnorm
            self.v_lr_G = self._v_lr(gnorm)
            # Precompute q=0 LR sum: n sum_{G!=0} G_a G_b v_lr(G)
            self.lr0 = self.n * np.einsum("gi,gj,g->ij", G, G, self.v_lr_G)
            # Include G=0 in shifting array
            self.G_with0 = np.vstack([np.zeros((1, 2)), G])

    def _v_lr(self, q):
        q = np.asarray(q, dtype=np.float64)
        out = np.empty_like(q)
        small = q < 1e-12
        if np.any(small):
            out[small] = 0.0 if np.isinf(self.d) else 2.0 * math.pi * self.d
        nz = ~small
        qm = q[nz]
        if np.isinf(self.d):
            img = 0.0
        else:
            arg = 2.0 * qm * self.d
            img = np.where(arg < 700.0, 2.0 / (np.exp(np.minimum(arg, 700.0)) + 1.0), 0.0)
        out[nz] = (2.0 * math.pi / qm) * (special.erfc(qm / (2.0 * self.sqrt_eta)) - img)
        return out

    def K_matrix(self, q):
        """Return 2x2 dynamical matrix K_ab(q) (m = 1 in Ha units)."""
        q = np.asarray(q, dtype=np.float64)
        # Real-space part: sum_{R!=0} (1 - cos(q.R)) kappa_{ab}(R)
        w = 1.0 - np.cos(self.R @ q)
        cp = np.sum(w * self.c_perp)
        wd = w * (self.c_par - self.c_perp)
        K = cp * np.eye(2) + np.einsum("ri,rj,r->ij", self.rhat, self.rhat, wd)
        if self.mode == "ewald":
            Gp = self.G_with0 + q[None, :]
            gn = np.linalg.norm(Gp, axis=1)
            vlr = self._v_lr(gn)
            K += self.n * np.einsum("gi,gj,g->ij", Gp, Gp, vlr) - self.lr0
        return K


@lru_cache(maxsize=512)
def wc_phonons_and_lindemann(r_s, d, N_bz=16):
    """
    Compute harmonic zero-point energy E_SemiCl/N, Lindemann gamma, Upsilon(d/a),
    and elastic moduli C_s, C_b (from small-q dynamical matrix!).
    BZ grid: q = (j1/M) b1 + (j2/M) b2 with M = 2*N_bz (omitting q=0 for Lindemann).
    """
    dm = WCDynamicalMatrix(r_s, d)
    M = 2 * N_bz
    j = np.arange(-N_bz + 1, N_bz + 1)
    j1, j2 = np.meshgrid(j, j, indexing="ij")
    j1, j2 = j1.ravel(), j2.ravel()
    nz = (j1 != 0) | (j2 != 0)
    j1, j2 = j1[nz], j2[nz]
    qs = (j1[:, None] / M) * dm.b1[None, :] + (j2[:, None] / M) * dm.b2[None, :]
    tot_w = 0.0
    tot_inv_w = 0.0
    # Compute in chunks or loop (fast: M=32 => 1023 points, takes ~0.05 s)
    for q in qs:
        K = dm.K_matrix(q)
        ev = np.linalg.eigvalsh(K)
        ev = np.maximum(ev, 0.0)
        w = np.sqrt(ev)
        tot_w += 0.5 * (w[0] + w[1])
        if w[0] > 0:
            tot_inv_w += 1.0 / w[0] + 1.0 / w[1]
    norm = float(M * M)
    e_zpe = tot_w / norm
    gamma2 = (1.0 / (2.0 * dm.a ** 2)) * (tot_inv_w / norm)
    upsilon = gamma2 * math.sqrt(r_s)

    # Extract C_s (and C_b if finite d) from q -> 0 along x-axis!
    # For finite d, need q*d << 1 AND q*a << 1.
    q_small = 1e-4 / max(dm.a, 1.0 if np.isinf(d) else d)
    K_q = dm.K_matrix(np.array([q_small, 0.0]))
    # Transverse: K_yy = (C_s / (2*n)) * q^2  => C_s = 2*n * K_yy / q^2
    C_s_dyn = 2.0 * dm.n * K_q[1, 1] / (q_small ** 2)
    if np.isinf(d):
        # For Coulomb, K_xx = 2*pi*n*q + (C_s + C_b_eff)/(2*n)*q^2
        C_b_dyn = None
    else:
        # K_xx = (C_s + C_b + 4*pi*n^2*d)/(2*n) * q^2
        C_b_dyn = 2.0 * dm.n * K_q[0, 0] / (q_small ** 2) - C_s_dyn - 4.0 * math.pi * (dm.n ** 2) * d

    return {
        "e_cl": wc_classical_energy(r_s, d),
        "e_zpe": e_zpe,
        "e_wc": wc_classical_energy(r_s, d) + e_zpe,
        "gamma": math.sqrt(gamma2),
        "upsilon": upsilon,
        "C_s": float(C_s_dyn),
        "C_b_dyn": None if C_b_dyn is None else float(C_b_dyn),
    }


def wc_elastic_moduli_strain(r_s, d):
    """Classical C_s=2*mu and B_Cl from area-preserving shear and dilation.

    Under dilation by sqrt(1+eps), differentiate energy per original
    area. Use the neutral-cell background. The explicit Hartree term
    must subsequently be restored for the total compressional response.
    """
    n, a, a1, a2, b1, b2 = tri_basis(r_s)

    def e_cl_strained(eps_vol, gamma_sh):
        # F = diag((1+gamma)*sqrt(1+eps), sqrt(1+eps)/(1+gamma))
        sx = math.sqrt(1.0 + eps_vol) * (1.0 + gamma_sh)
        sy = math.sqrt(1.0 + eps_vol) / (1.0 + gamma_sh)
        n_s = n / (1.0 + eps_vol)
        a1s = np.array([a1[0] * sx, a1[1] * sy])
        a2s = np.array([a2[0] * sx, a2[1] * sy])
        # Reciprocal lattice for strained cell:
        det = a1s[0] * a2s[1] - a1s[1] * a2s[0]
        b1s = (2.0 * math.pi / det) * np.array([a2s[1], -a2s[0]])
        b2s = (2.0 * math.pi / det) * np.array([-a1s[1], a1s[0]])
        rd = d * math.sqrt(math.pi * n_s)
        if rd <= 0.75:
            n_R = max(5, int(math.ceil(22.0 * d / a)) + 2)
            _, rn = _lattice_vectors(a1s, a2s, n_R)
            keep = rn < (38.0 * 2.0 * d / math.pi)
            V, _, _ = v_sc_and_derivs(rn[keep], d)
            return n_s * (-math.pi * n_s * d + 0.5 * float(np.sum(V)))
        eta = math.pi * n_s
        sqrt_eta = math.sqrt(eta)
        _, rn = _lattice_vectors(a1s, a2s, 7)
        _, gn = _lattice_vectors(b1s, b2s, 9)
        u_sr = -2.0 * sqrt_eta / math.sqrt(math.pi) + (0.0 if np.isinf(d) else math.log(2.0) / d)
        u_sr += float(np.sum(special.erfc(sqrt_eta * rn) / rn))
        u_lr = -n_s * 2.0 * math.sqrt(math.pi / eta)
        if np.isinf(d):
            img = 0.0
        else:
            arg = 2.0 * gn * d
            img = np.where(arg < 700.0, 2.0 / (np.exp(np.minimum(arg, 700.0)) + 1.0), 0.0)
        u_lr += n_s * float(np.sum((2.0 * math.pi / gn) * (special.erfc(gn / (2.0 * sqrt_eta)) - img)))
        return n_s * 0.5 * (u_sr + u_lr)

    # Central finite difference for C_s (area-preserving) and C_b (bulk modulus at fixed N)
    h = 1e-4
    # Shear: e_Cl(0, gamma) = e_0 + C_s * gamma^2
    e0 = e_cl_strained(0.0, 0.0)
    C_s_st = (e_cl_strained(0.0, h) - 2.0 * e0 + e_cl_strained(0.0, -h)) / (2.0 * h ** 2)
    # Bulk: E/A_0 = (1+eps)*e_Cl(eps, 0) = e_0 + ... + (1/2)*C_b*eps^2
    f_p = (1.0 + h) * e_cl_strained(h, 0.0)
    f_m = (1.0 - h) * e_cl_strained(-h, 0.0)
    C_b_st = (f_p - 2.0 * e0 + f_m) / (h ** 2)
    return float(C_s_st), float(C_b_st)


def classical_moduli(r_s, d):
    """Return C_s, 2*B_Cl and C_b,total, keeping the small total resolved.

    For strong screening take the strain derivatives of the *pair* sum
    analytically. This avoids cancellation between large background
    terms. The angular averages are exact on each sixfold shell.
    """
    n, a, a1, a2, _, _ = tri_basis(r_s)
    if d / r_s <= .75:
        cutoff = 1. + 46. * (2*d)/(math.pi*a)
        _, R = _lattice_vectors(a1, a2, math.ceil(cutoff/math.sqrt(.75))+1)
        R = R[R <= cutoff*a]
        _, vp, vpp = v_sc_and_derivs(R, d)
        Cs = n/8 * float(np.sum(R**2*vpp + 3*R*vp))
        total = n/4 * float(np.sum(R**2*vpp - R*vp))
        return Cs, total - 4*math.pi*n*n*d, total
    Cs, B = wc_elastic_moduli_strain(r_s, d)
    return Cs, 2*B, (None if math.isinf(d) else 2*B + 4*math.pi*n*n*d)


# ---------------------------------------------------------------------------
# 3. Attaccalite (2002) & Gori-Giorgi (2004) Coulomb fluid parametrizations
# ---------------------------------------------------------------------------
_AMGB_PARAMS = {
    0: dict(A=-0.1925, B=0.0863136, C=0.0572384, E=1.0022, F=-0.02069, G=0.33997, H=1.747e-2),
    1: dict(A=0.117331, B=-3.394e-2, C=-7.66765e-3, E=0.4133, F=0.0, G=6.68467e-2, H=7.799e-4),
    2: dict(A=0.0234188, B=-0.037093, C=0.0163618, E=1.424301, F=0.0, G=0.0, H=1.163099),
}
_AMGB_BETA = 1.3386


def amgb_eps_x(r_s, zeta):
    return -2.0 * math.sqrt(2.0) * ((1.0 + zeta) ** 1.5 + (1.0 - zeta) ** 1.5) / (3.0 * math.pi * r_s)


def amgb_eps_c(r_s, zeta):
    def alpha(i, rs):
        p = _AMGB_PARAMS[i]
        D = -p["A"] * p["H"]
        num = p["B"] * rs + p["C"] * rs ** 2 + D * rs ** 3
        den = p["E"] * rs + p["F"] * rs ** 1.5 + p["G"] * rs ** 2 + p["H"] * rs ** 3
        return p["A"] + num * math.log(1.0 + 1.0 / den)

    ex0 = amgb_eps_x(r_s, 0.0)
    ex6 = amgb_eps_x(r_s, zeta) - (1.0 + 0.375 * zeta ** 2 + (3.0 / 128.0) * zeta ** 4) * ex0
    return (math.exp(-_AMGB_BETA * r_s) - 1.0) * ex6 + alpha(0, r_s) + alpha(1, r_s) * zeta ** 2 + alpha(2, r_s) * zeta ** 4


def amgb_eps_tot(r_s, zeta):
    ts = (1.0 + zeta ** 2) / (2.0 * r_s ** 2)
    return ts + amgb_eps_x(r_s, zeta) + amgb_eps_c(r_s, zeta)


def amgb_vc(r_s, zeta):
    """Exact virial correlation potential energy v_c = (1/r_s) d(r_s^2 e_c)/dr_s."""
    h = 1e-5 * r_s
    def f(rs):
        return (rs ** 2) * amgb_eps_c(rs, zeta)
    return (f(r_s + h) - f(r_s - h)) / (2.0 * h * r_s)


def amgb_vtot_and_t(r_s, zeta):
    """Exact Coulomb potential and kinetic energy per electron from virial theorem."""
    h = 1e-5 * r_s
    def f(rs):
        return (rs ** 2) * amgb_eps_tot(rs, zeta)
    v = (f(r_s + h) - f(r_s - h)) / (2.0 * h * r_s)
    e = amgb_eps_tot(r_s, zeta)
    t = e - v
    return v, t, e


# Gori-Giorgi et al. (2004, cond-mat/0403050) Table I parameters
_GG_B0 = 3.46
_GG_B1 = -64.0
_GG_B2 = 61.0
_GG_B3 = -22.0
_GG_B5 = -(9.0 / (4.0 * math.pi * math.sqrt(2.0))) * (math.gamma(0.75) ** 2)
_GG_B6 = 2.0 / math.pi
_GG_B4 = -3.0 * _GG_B0 * (
    (_GG_B1 / (2.0 * _GG_B0 ** 2.5)) * special.beta(0.75, 1.75)
    + _GG_B2 / (3.0 * _GG_B0 ** 2)
    + (_GG_B3 / (2.0 * _GG_B0 ** 1.5)) * special.beta(1.25, 1.25)
    + (_GG_B5 / (2.0 * _GG_B0 ** 0.5)) * special.beta(0.75, 1.75)
    + (2.0 / 3.0) * _GG_B6
)


def _gg_f1(v):
    num = _GG_B1 * v ** 0.5 + _GG_B2 * v + _GG_B3 * v ** 1.5 + _GG_B4 * v ** 2 + _GG_B5 * v ** 2.5 + _GG_B6 * v ** 3
    den = (v ** 2 + _GG_B0 ** 2) ** 2.5
    return num / den


def _gg_fcut(x, dpar):
    dx2 = dpar * x * x
    ex = math.exp(-dx2) if np.isscalar(dx2) else np.exp(-dx2)
    return 1.0 - ex * (1.0 + dx2 + 0.5 * dx2 ** 2 + (dx2 ** 3) / 6.0)


def gg_build_gc(rs, zeta):
    """Build callable g(x; rs, zeta) = g^x(x, zeta) + g^c(x, rs, zeta) with x = k_F*r, k_F = sqrt(2)/rs."""
    kf = math.sqrt(2.0) / rs
    phi = 0.5 * (math.sqrt(1.0 + zeta) + math.sqrt(1.0 - zeta))
    dpar = (0.293 + 0.136 * rs ** 2) / (1.0 + 0.136 * rs ** 2)
    # on-top g_ud^c(0)
    a0, b0, c0_p = 1.46, 0.258, 0.00037
    gc_ud0 = (1.0 + (a0 - 1.372) * rs + b0 * rs ** 2 + c0_p * rs ** 3) * math.exp(-a0 * rs) - 1.0
    a2_ud = (-0.0586 * rs + 0.153 * rs ** 2) * math.exp(-0.476 * rs)
    a3_ud = (-0.0457 * rs + 0.0427 * rs ** 2) * math.exp(-0.229 * rs)
    ap = (1.0 - 0.0377 * rs + 0.123 * rs ** 2) * math.exp(-0.68 * rs)
    a2_uu = 0.25 * (1.0 + zeta) * ap
    a2_dd = 0.25 * (1.0 - zeta) * ap
    a3_uu = (2.0 / (3.0 * kf)) * a2_uu
    a3_dd = (2.0 / (3.0 * kf)) * a2_dd

    c0 = 0.5 * (1.0 - zeta ** 2) * gc_ud0
    c1 = (2.0 / kf) * 0.5 * (1.0 - zeta ** 2) * (gc_ud0 + 1.0)
    c2 = dpar * c0 + 0.5 * (1.0 - zeta ** 2) * a2_ud + ((1.0 + zeta) / 2.0) ** 2 * a2_uu + ((1.0 - zeta) / 2.0) ** 2 * a2_dd - 0.125 * (1.0 + 3.0 * zeta ** 2)
    c3 = dpar * c1 + 0.5 * (1.0 - zeta ** 2) * a3_ud + ((1.0 + zeta) / 2.0) ** 2 * a3_uu + ((1.0 - zeta) / 2.0) ** 2 * a3_dd

    g6_1 = 0.828 + 0.11 * zeta ** 2
    g6_2 = 445.0 - 82.0 * zeta ** 2
    c6 = g6_1 * math.exp(-g6_2 / (rs ** 2))

    z2 = zeta ** 2
    m1 = (3.69 - 0.987 * z2) * math.exp(-(4.74 + 2.83 * z2) / rs)
    m2 = (0.92 - 0.443 * z2) / (1.0 + (0.044 - 0.0151 * z2) * rs)
    mu2_3 = 0.045 - 0.0299 * z2
    m3 = (2.14 + 0.394 * z2 + 2.7 * mu2_3 * rs) / (1.0 + mu2_3 * rs)
    mu2_4 = 2.7e-4 - 1.8e-4 * z2
    m4 = (6.39 - 0.592 * z2 + 5.36 * mu2_4 * rs ** 2) / (1.0 + mu2_4 * rs ** 2)

    s_scale = math.sqrt(2.0) * rs * phi ** 2

    def g_osc(x):
        if np.isscalar(x):
            return (m1 / (x + 1.0)) * math.exp(-m2 * x) * math.cos(m3 * x + m4)
        return (m1 / (x + 1.0)) * np.exp(-m2 * x) * np.cos(m3 * x + m4)

    # Evaluate sum-rule integrals with quad (split to handle oscillations cleanly)
    s_lr, _ = integrate.quad(lambda x: float(_gg_f1(s_scale * x)) * (1.0 - float(_gg_fcut(x, dpar))), 0.0, 20.0, epsabs=1e-12, epsrel=1e-12, limit=200)
    e_lr, _ = integrate.quad(lambda x: float(_gg_f1(s_scale * x)) * float(_gg_fcut(x, dpar)) / x, 0.0, np.inf, epsabs=1e-11, epsrel=1e-11, limit=400)
    x_cut_osc = max(30.0, 35.0 / max(m2, 0.05))
    s_osc, _ = integrate.quad(lambda x: float(g_osc(x)) * x * float(_gg_fcut(x, dpar)), 0.0, x_cut_osc, epsabs=1e-10, epsrel=1e-10, limit=400)
    e_osc, _ = integrate.quad(lambda x: float(g_osc(x)) * float(_gg_fcut(x, dpar)), 0.0, x_cut_osc, epsabs=1e-10, epsrel=1e-10, limit=400)

    vc = amgb_vc(rs, zeta)
    pref_lr = 2.0 * (phi ** 5) * (rs ** 2)
    Cs = -c0 / (2.0 * dpar) - c1 * math.sqrt(math.pi) / (4.0 * dpar ** 1.5) - c2 / (2.0 * dpar ** 2) - c3 * 3.0 * math.sqrt(math.pi) / (8.0 * dpar ** 2.5) - 3.0 * c6 / (dpar ** 4) + pref_lr * s_lr - s_osc
    Ce = -c0 * math.sqrt(math.pi) / (2.0 * math.sqrt(dpar)) - c1 / (2.0 * dpar) - c2 * math.sqrt(math.pi) / (4.0 * dpar ** 1.5) - c3 / (2.0 * dpar ** 2) - c6 * (15.0 / 16.0) * math.sqrt(math.pi) / (dpar ** 3.5) - pref_lr * e_lr - e_osc + math.sqrt(2.0) * rs * vc

    denom = 45.0 * math.pi - 128.0
    c4 = 8.0 * dpar ** 2 * (15.0 * math.sqrt(dpar * math.pi) * Ce - 16.0 * dpar * Cs) / denom
    c5 = 16.0 * dpar ** 3 * (3.0 * math.sqrt(dpar * math.pi) * Cs - 8.0 * Ce) / denom

    def g_tot(x):
        x = np.asarray(x, dtype=np.float64)
        scalar = x.ndim == 0
        x = np.atleast_1d(x)
        # exchange part g^x
        su = math.sqrt(1.0 + zeta) * x
        sd = math.sqrt(1.0 - zeta) * x
        def j1_x(t):
            return np.where(t < 1e-6, 0.5 - t ** 2 / 16.0, special.j1(t) / np.where(t < 1e-6, 1.0, t))
        guu_x = 1.0 - (2.0 * j1_x(su)) ** 2
        gdd_x = 1.0 - (2.0 * j1_x(sd)) ** 2
        gx = ((1.0 + zeta) / 2.0) ** 2 * guu_x + ((1.0 - zeta) / 2.0) ** 2 * gdd_x + 0.5 * (1.0 - zeta ** 2)

        # correlation part g^c
        fcut = _gg_fcut(x, dpar)
        glr = np.where(x > 0, pref_lr * _gg_f1(s_scale * x) / np.where(x > 0, x, 1.0), 0.0)
        poly = c0 + x * (c1 + x * (c2 + x * (c3 + x * (c4 + x * (c5 + x * c6)))))
        dx2 = dpar * x * x
        sr = np.where(dx2 < 700.0, np.exp(-np.minimum(dx2, 700.0)) * poly, 0.0)
        gc = (glr + g_osc(x)) * fcut + sr
        res = gx + gc
        return float(res[0]) if scalar else res

    return g_tot, {"c4": c4, "c5": c5, "c6": c6, "vc": vc, "m2": m2, "s_scale": s_scale, "dpar": dpar}


# Precompute quadrature table for g(x; rs_var, zeta) to make Skinner-Fogler super fast!
_GL_NODES, _GL_WEIGHTS = None, None


def _build_x_quadrature():
    # Composite Gauss-Legendre on [0, 3], [3, 15], [15, 60], [60, 200]
    segs = [(0.0, 3.0, 60), (3.0, 15.0, 120), (15.0, 60.0, 180), (60.0, 200.0, 160)]
    xs, ws = [], []
    for a, b, n in segs:
        t, w = np.polynomial.legendre.leggauss(n)
        xs.append(0.5 * (b - a) * t + 0.5 * (b + a))
        ws.append(0.5 * (b - a) * w)
    return np.concatenate(xs), np.concatenate(ws)


_X_QUAD, _W_QUAD = _build_x_quadrature()
_G_CACHE = {}


def get_g_on_quad(rs_var, zeta=0.0):
    key = (rs_var, zeta)  # exact keys avoid dependence on evaluation order
    if key not in _G_CACHE:
        g_fn, info = gg_build_gc(rs_var, zeta)
        g_vals = g_fn(_X_QUAD)
        _G_CACHE[key] = (g_vals, info)
    return _G_CACHE[key]


@lru_cache(maxsize=64)
def physical_potential(r_s, d):
    """Kernel on fixed quadrature nodes, independent of trial density."""
    r_phys = r_s * _X_QUAD / math.sqrt(2.0)
    if np.isinf(d):
        V = 1.0 / r_phys
    else:
        # Accurate evaluation of V_sc(r_phys, d): Bessel K0 series converges fast for pi*r/(2d) >= 0.05
        # For smaller pi*r/(2d), compute via V_sc(r) = 1/r - ln(2)/d + ... (image correction integral!)
        V = np.empty_like(r_phys)
        u = math.pi * r_phys / (2.0 * d)
        large = u >= 0.15
        if np.any(large):
            V[large], _, _ = v_sc_and_derivs(r_phys[large], d)
        if np.any(~large):
            # V_sc(r) = 1/r - (1/d) int_0^inf (2/(e^{2t}+1)) J0(t*r/d) dt
            # For r/d <= 0.1, expand J0(t*r/d) = 1 - (t*r/d)^2/4 + (t*r/d)^4/64!
            # int_0^inf 2/(e^{2t}+1) dt = ln(2).
            # int_0^inf 2 t^2/(e^{2t}+1) dt = (1/4) int_0^inf s^2/(e^s+1) ds = (1/4)*(3/2)*zeta(3) = (3/8)*zeta(3).
            # int_0^inf 2 t^4/(e^{2t}+1) dt = (1/16)*(15/16)*24*zeta(5) = (45/32)*zeta(5).
            rd_s = r_phys[~large] / d
            V[~large] = (1.0 / r_phys[~large]) - (1.0 / d) * (
                math.log(2.0) - (3.0 / 32.0) * 1.202056903159594 * (rd_s ** 2)
                + (45.0 / 2048.0) * 1.03692775514337 * (rd_s ** 4)
            )
    return V


def fl_var_energy(r_s, d, rs_var, zeta=0.0):
    """Skinner-Fogler variational energy per electron for physical (r_s, d) using Coulomb psi(rs_var)."""
    _, t_coul, _ = amgb_vtot_and_t(rs_var, zeta)
    t_var = ((rs_var / r_s) ** 2) * t_coul
    g_vals, _ = get_g_on_quad(rs_var, zeta)
    V = physical_potential(r_s, d)
    v_var = 0.5 * float(np.sum(_W_QUAD * _X_QUAD * (g_vals - 1.0) * V))
    # Tail correction for x > 200 (only matters for large d/r_s, where V ~ 1/r): negligible for g-1 ~ r^{-7/2}
    return t_var + v_var


def fl_var_minimize(r_s, d, zeta=0.0):
    """Minimize Skinner-Fogler variational fluid energy over rs_var in [1.0, 40.0]."""
    # Coarse scan first (note Gori-Giorgi fit is validated on [1, 40]; note if boundary hit!)
    hi_lim = min(40.0, r_s) if not np.isinf(d) else min(40.0, r_s)
    lo_lim = 1.0
    if hi_lim <= lo_lim + 0.05:
        rs_opt = lo_lim
        return fl_var_energy(r_s, d, rs_opt, zeta), rs_opt
    grid = np.geomspace(lo_lim, hi_lim, 21)
    vals = [fl_var_energy(r_s, d, rv, zeta) for rv in grid]
    i = int(np.argmin(vals))
    lo = grid[max(0, i - 1)]
    hi = grid[min(len(grid) - 1, i + 1)]
    res = optimize.minimize_scalar(lambda rv: fl_var_energy(r_s, d, rv, zeta), bounds=(lo, hi), method="bounded", options={"xatol": 2e-2})
    return float(res.fun), float(res.x)


def structure_factor_peak(rs_var, zeta=0.0):
    """Compute S(q) peak height and position (q = k/k_F) from Gori-Giorgi g(x; rs_var, zeta)."""
    g_vals, _ = get_g_on_quad(rs_var, zeta)
    gm1_x = _W_QUAD * _X_QUAD * (g_vals - 1.0)
    # Peak is around q = k/k_F ~ 2.0 - 2.6 for 2D fluid (a_tri ~ 2.69*r_s => G_1/k_F ~ 2.33)
    qs = np.linspace(1.6, 3.0, 141)
    sk = np.array([1.0 + float(np.sum(gm1_x * special.j0(q * _X_QUAD))) for q in qs])
    im = int(np.argmax(sk))
    return float(sk[im]), float(qs[im])


# ---------------------------------------------------------------------------
# 4. Yang et al. (2024, arXiv:2410.07445) global Pade functional (r_s <= 30)
# ---------------------------------------------------------------------------
_YY_BC = {
    0: {
        0: (-0.1912, 0.0863136, 0.0387, 0.9308, -0.093, 0.2948, 0.0367),
        1: (0.117331, -0.03051, -7.66765e-3, 0.383, 0.0, 0.08363, 0.00927),
        2: (0.0234188, -0.037093, 0.0163618, 1.3825, 0.0, 0.0, 2.236),
    }
}
_YY_BETA = 1.2409
_YY_P0 = {
    "C": 245.0,
    "A": {1: 87.0, 2: 106.0, "2a": 0.11, 3: 40.6, "3a": 0.0, 4: 0.0, 5: 0.0},
    "B": {1: 0.494, 2: 0.69, "2a": -0.089, 3: 0.355, "3a": -0.5 * 4e-5, 4: 0.0575, 5: 4e-5},
}


def yy_ec_coul_p0(rs):
    A, B, C, E, F, G, H = _YY_BC[0][0]
    D = -A * H
    return A + (B * rs + C * rs ** 2 + D * rs ** 3) * math.log(1.0 + 1.0 / (E * rs + F * rs ** 1.5 + G * rs ** 2 + H * rs ** 3))


def yy_eps_tot_p0(rs, d):
    mu = rs / d if not np.isinf(d) else 0.0
    t = 1.0 / (2.0 * rs ** 2)
    # Exact exchange integral (Yang et al. Eq. 40)
    def f_ex(x):
        return math.tanh(2.0 * math.sqrt(2.0) * x / mu) * (math.acos(x) - x * math.sqrt(1.0 - x ** 2)) if mu > 0 else (math.acos(x) - x * math.sqrt(1.0 - x ** 2))
    ex_int, _ = integrate.quad(f_ex, 0.0, 1.0, epsabs=1e-13, epsrel=1e-13)
    ex = (-2.0 * math.sqrt(2.0) / (math.pi * rs)) * ex_int
    ec0 = yy_ec_coul_p0(rs)
    if mu == 0.0:
        return t + ex + ec0
    C = _YY_P0["C"]
    def g(i):
        return _YY_P0["A"][i] / (rs + C) + _YY_P0["B"][i] / rs
    num = ec0 * (1.0 + g(1) * mu) + g("2a") * mu ** 2 + g("3a") * math.log(mu + 1.0) * mu ** 3
    den = 1.0 + sum(g(n) * mu ** n for n in range(1, 6))
    return t + ex + num / den


# ---------------------------------------------------------------------------
# 5. Classical relaxed vacancy and interstitial energies in triangular WC
# ---------------------------------------------------------------------------
def relaxed_defect_ewald(d_over_a, defect="vacancy", M=8, force_ewald=True):
    """Finite-cell relaxation by direct or Ewald summation.

    E_relaxed subtracts the bulk chemical potential times the number
    change at fixed area with a neutralizing background in each cell.
    For finite d the common capacitor correction is applied separately
    in check_defect_crossover.py. This routine never rescales the cell.
    """
    a = 1.0
    n = 2.0 / (math.sqrt(3.0) * a * a)
    r_s = 1.0 / math.sqrt(math.pi * n)
    d = d_over_a * a
    a1 = np.array([a, 0.0])
    a2 = np.array([0.5 * a, 0.5 * math.sqrt(3.0) * a])
    L1 = M * a1
    L2 = M * a2
    A_cell = M * M * (0.5 * math.sqrt(3.0) * a * a)
    B1 = (2.0 * math.pi / A_cell) * np.array([L2[1], -L2[0]])
    B2 = (2.0 * math.pi / A_cell) * np.array([-L1[1], L1[0]])

    sites = np.array([i * a1 + j * a2 for i in range(M) for j in range(M)], dtype=np.float64)
    if defect == "vacancy":
        pos0 = sites[1:].copy()
        N_def = M * M - 1
    elif defect == "interstitial_tri":
        pos0 = np.vstack([sites, ((a1 + a2) / 3.0)[None, :]])
        N_def = M * M + 1
    elif defect == "interstitial_cen":
        # Centered (2-fold bridge) interstitial; tiny kick breaks symmetry if unstable
        pos0 = np.vstack([sites, (0.5 * a1 + np.array([0.001, 0.002]))[None, :]])
        N_def = M * M + 1
    else:
        raise ValueError(defect)

    # Finite-radius legacy sum at small d. Check the cutoff separately.
    use_real = (not force_ewald) or ((not np.isinf(d)) and d <= 0.35)
    if use_real:
        shifts = np.array([s1 * L1 + s2 * L2 for s1 in (-1, 0, 1) for s2 in (-1, 0, 1)])
        r_cut = min(0.49 * M * math.sqrt(3.0) / 2.0, 34.0 * 2.0 * d / math.pi)
        def energy_and_grad(x_flat):
            P = x_flat.reshape(-1, 2)
            N = P.shape[0]
            diff = P[:, None, :] - P[None, :, :]
            E = 0.0
            grad = np.zeros_like(P)
            for sh in shifts:
                dsh = diff + sh[None, None, :]
                r2 = dsh[..., 0] ** 2 + dsh[..., 1] ** 2
                mask = (r2 > 1e-18) & (r2 < r_cut ** 2)
                if not np.any(mask):
                    continue
                rm = np.sqrt(r2[mask])
                V, Vp, _ = v_sc_and_derivs(rm, d)
                E += 0.5 * float(np.sum(V))
                f_vec = (Vp / rm)[:, None] * dsh[mask]
                ii, _ = np.nonzero(mask)
                np.add.at(grad, ii, f_vec)
            # Subtract uniform neutralizing background for N particles in area A_cell
            return E - 0.5 * (N * N / A_cell) * (2.0 * math.pi * d), grad.ravel()
    else:
        eta = 5.0 / (A_cell / (M * M))
        sqrt_eta = math.sqrt(eta)
        shifts = np.array([s1 * L1 + s2 * L2 for s1 in (-1, 0, 1) for s2 in (-1, 0, 1)])
        # Need 2*G*d up to ~32 => G_max >= 16/d
        G_need = max(6.0 * 2.0 * sqrt_eta, 0.0 if np.isinf(d) else 18.0 / d)
        b_min = min(np.linalg.norm(B1), np.linalg.norm(B2)) * math.sqrt(3.0) / 2.0
        nG = min(65, max(12, int(math.ceil(G_need / b_min)) + 2))
        m = np.arange(-nG, nG + 1)
        m1, m2 = np.meshgrid(m, m, indexing="ij")
        m1, m2 = m1.ravel(), m2.ravel()
        nz = (m1 != 0) | (m2 != 0)
        Gvecs = m1[nz, None] * B1[None, :] + m2[nz, None] * B2[None, :]
        gn = np.linalg.norm(Gvecs, axis=1)
        if np.isinf(d):
            keep = (gn / (2.0 * sqrt_eta)) < 6.0
        else:
            keep = ((gn / (2.0 * sqrt_eta)) < 6.0) | ((2.0 * gn * d) < 34.0)
        Gvecs = Gvecs[keep]
        gn = gn[keep]
        if np.isinf(d):
            img = 0.0
        else:
            arg = 2.0 * gn * d
            img = np.where(arg < 700.0, 2.0 / (np.exp(np.minimum(arg, 700.0)) + 1.0), 0.0)
        v_lr_G = (2.0 * math.pi / gn) * (special.erfc(gn / (2.0 * sqrt_eta)) - img)
        v_lr_0 = -2.0 * sqrt_eta / math.sqrt(math.pi) + (0.0 if np.isinf(d) else math.log(2.0) / d)
        v_sr_0 = 2.0 * math.sqrt(math.pi / eta)

        def energy_and_grad(x_flat):
            P = x_flat.reshape(-1, 2)
            N = P.shape[0]
            diff = P[:, None, :] - P[None, :, :]
            E_sr = 0.0
            grad = np.zeros_like(P)
            r_cut = 6.0 / sqrt_eta
            for sh in shifts:
                dsh = diff + sh[None, None, :]
                r2 = dsh[..., 0] ** 2 + dsh[..., 1] ** 2
                mask = (r2 > 1e-18) & (r2 < r_cut ** 2)
                if not np.any(mask):
                    continue
                rm = np.sqrt(r2[mask])
                f, fp, _ = _sr_coulomb_derivs(rm, sqrt_eta)
                E_sr += 0.5 * float(np.sum(f))
                f_vec = (fp / rm)[:, None] * dsh[mask]
                ii, _ = np.nonzero(mask)
                np.add.at(grad, ii, f_vec)
            phase = P @ Gvecs.T
            cp = np.cos(phase)
            sp = np.sin(phase)
            CG = cp.sum(axis=0)
            SG = sp.sum(axis=0)
            E_lr = (0.5 / A_cell) * float(np.sum(v_lr_G * (CG ** 2 + SG ** 2)))
            w_G = v_lr_G / A_cell
            coeff = cp * (w_G * SG)[None, :] - sp * (w_G * CG)[None, :]
            grad += coeff @ Gvecs
            E_const = 0.5 * N * v_lr_0 - 0.5 * (N * N / A_cell) * v_sr_0
            return E_sr + E_lr + E_const, grad.ravel()

    E_perf, _ = energy_and_grad(sites.ravel())
    e_ref = wc_classical_energy(r_s, d)
    res = optimize.minimize(energy_and_grad, pos0.ravel(), jac=True, method="L-BFGS-B", options={"gtol": 1e-10, "ftol": 1e-15, "maxiter": 1000})
    E_def = float(res.fun)
    # Formation energy at fixed area, with the neutral background
    # appropriate to each particle count. mu_cl includes -2*pi*n*d.
    # The field E_relaxed below preserves the original convention.
    dn_eps = 1e-4 * n
    rs_p = 1.0 / math.sqrt(math.pi * (n + dn_eps))
    rs_m = 1.0 / math.sqrt(math.pi * (n - dn_eps))
    mu_cl = ((n + dn_eps) * wc_classical_energy(rs_p, d) - (n - dn_eps) * wc_classical_energy(rs_m, d)) / (2.0 * dn_eps)
    E_neutral = E_def - E_perf + (M * M - N_def) * mu_cl
    # Energy of the initial geometry in the same convention.
    E_unrel, _ = energy_and_grad(pos0.ravel())
    E_unrel_fn = E_unrel - E_perf + (M * M - N_def) * mu_cl
    return {
        "defect": defect, "d_over_a": None if np.isinf(d) else float(d_over_a), "M": M,
        "method": "real" if use_real else "ewald",
        "cell_energy": E_def, "bulk_cell_energy": E_perf,
        "perf_err": float(E_perf / (M * M) - e_ref),
        "E_unrel": float(E_unrel_fn),
        "E_relaxed": float(E_neutral),
        "relax_gain": float(E_unrel_fn - E_neutral),
        "grad_inf": float(np.max(np.abs(res.jac))),
        "converged": bool(res.success),
    }


def relaxed_defect_energy(d_over_a, defect="vacancy", N_shell=5):
    """Legacy small-cell output. E_fixedn is used only at d=infinity.

    For Coulomb interactions rescaling all distances by b rescales
    the energy by 1/b. See defect_scaling.py for the finite-d protocol.
    """
    M = N_shell
    row = relaxed_defect_ewald(d_over_a, defect, M)
    N = M*M + (-1 if defect == "vacancy" else 1)
    b = math.sqrt(N/(M*M))
    e = row['cell_energy']
    ref = N*row['bulk_cell_energy']/(M*M)
    return dict(defect=defect, d_over_a=row['d_over_a'], M=M, N_def=N,
                e_perf_err=row['perf_err'], E_fixedA=e-ref,
                E_fixedn=e/b-ref if math.isinf(d_over_a) else None,
                converged=row['converged'], grad_inf=row['grad_inf'])


def main():
    out = {}

    print("=== 1. Benchmark WC classical energy & elastic moduli vs literature ===")
    # Pure Coulomb (d = inf) at r_s = 1
    e_coul = wc_classical_energy(1.0, float("inf"))
    wc_inf = wc_phonons_and_lindemann(1.0, float("inf"), N_bz=20)
    Cs_st, Cb_st = wc_elastic_moduli_strain(1.0, float("inf"))
    n1 = 1.0 / math.pi
    a1 = ((4.0 / 3.0) ** 0.25) / math.sqrt(n1)
    # Bonsall-Maradudin (1977) mu_shear = 0.245065 * n^(3/2) => C_s = 2*mu = 0.49013 * n^(3/2)
    out['coulomb_reference'] = dict(classical=e_coul,
        Cs_over_n32=wc_inf['C_s']/n1**1.5, B_over_n32=Cb_st/n1**1.5)
    print(f"Coulomb r_s=1: e_Cl={e_coul:.10f}, e_ZPE={wc_inf['e_zpe']:.8f}")
    print(f"  C_s dyn={wc_inf['C_s']:.8f}, strain={Cs_st:.8f}, C_s/n^1.5={wc_inf['C_s']/n1**1.5:.8f}, C_s/(n^2*a)={wc_inf['C_s']/(n1**2*a1):.8f}")
    print(f"  C_b strain={Cb_st:.8f}, C_b/n^1.5={Cb_st/n1**1.5:.8f} (expect 3/4*sqrt(pi)*C0={0.75*math.sqrt(math.pi)*e_coul:.8f})")
    print(f"  Upsilon(inf)={wc_inf['upsilon']:.8f}, gamma(rs=30.1)={wc_inf['gamma']/30.1**0.25:.6f}")

    # Cross-check C_s and C_b (dyn vs strain) at finite d!
    mod_chk = []
    for rd in [0.5, 1.0, 2.0, 5.0]:
        wc_d = wc_phonons_and_lindemann(1.0, rd, N_bz=16)
        cs_s, cb_s = wc_elastic_moduli_strain(1.0, rd)
        mod_chk.append({
            "rd": rd, "Cs_dyn": wc_d["C_s"], "Cs_strain": cs_s,
            "Cb_dyn": wc_d["C_b_dyn"], "Cb_strain": cb_s,
        })
        print(f"  rd={rd:.1f}: Cs dyn={wc_d['C_s']:.8f} vs str={cs_s:.8f} (diff={wc_d['C_s']-cs_s:+.2e}); "
              f"Cb dyn={wc_d['C_b_dyn']:.8f} vs 2B={2*cb_s:.8f} (diff={wc_d['C_b_dyn']-2*cb_s:+.2e})")
    out["moduli_crosscheck"] = mod_chk

    # Example dynamical matrices on either side of the method switch.
    dm_r = WCDynamicalMatrix(1.0, 0.74)
    dm_e = WCDynamicalMatrix(1.0, 0.76)
    print(f"  dm cross-check K(0.5,0.3): real(0.74)={dm_r.K_matrix([0.5,0.3]).ravel().round(6)}, ewald(0.76)={dm_e.K_matrix([0.5,0.3]).ravel().round(6)}")

    # BZ mesh convergence check for Upsilon(d/a) and e_zpe
    bz_conv = []
    for N_bz in [8, 12, 16, 24]:
        w_inf = wc_phonons_and_lindemann(1.0, float("inf"), N_bz=N_bz)
        w_1 = wc_phonons_and_lindemann(1.0, 1.0, N_bz=N_bz)
        bz_conv.append({"N_bz": N_bz, "e_zpe_inf": w_inf["e_zpe"], "upsilon_inf": w_inf["upsilon"], "e_zpe_rd1": w_1["e_zpe"], "upsilon_rd1": w_1["upsilon"]})
        print(f"  BZ N={N_bz:2d}: inf zpe={w_inf['e_zpe']:.7f}, Ups={w_inf['upsilon']:.7f}; rd=1 zpe={w_1['e_zpe']:.7f}, Ups={w_1['upsilon']:.7f}")
    out["bz_convergence"] = bz_conv

    # Match Lindemann gamma_c at r_s*(inf) = 30.1 (Valenti et al. App. B.5)
    ups_inf = wc_phonons_and_lindemann(1.0, float("inf"), N_bz=20)["upsilon"]
    gamma_c = math.sqrt(ups_inf / math.sqrt(30.1))
    print(f"  Matched Lindemann gamma_c = {gamma_c:.6f} (at r_s*(inf) = 30.1, Valenti quote ~0.3)")
    out["gamma_c"] = gamma_c
    out["upsilon_inf"] = ups_inf

    print("\n=== 2. Verify Gori-Giorgi g(x) sum rules & Yang et al. (2024) fluid benchmark ===")
    gg_chk = []
    for rs_test in [1.0, 5.0, 10.0, 20.0, 30.0, 40.0]:
        g_fn, info = gg_build_gc(rs_test, 0.0)
        gv = g_fn(_X_QUAD)
        s0 = 1.0 + float(np.sum(_W_QUAD * _X_QUAD * (gv - 1.0)))
        v_num = (math.sqrt(2.0) / (2.0 * rs_test)) * float(np.sum(_W_QUAD * (gv - 1.0)))
        v_ex_real, _, _ = amgb_vtot_and_t(rs_test, 0.0)
        sk_pk, qk_pk = structure_factor_peak(rs_test, 0.0)
        gg_chk.append({"rs": rs_test, "S0": s0, "v_num": v_num, "v_amgb": v_ex_real, "v_err": v_num - v_ex_real, "Sk_max": sk_pk, "qk_max": qk_pk})
        print(f"  GG rs={rs_test:4.1f}: S(0)={s0:+.2e}, v_err={v_num-v_ex_real:+.2e}, S(k_max)={sk_pk:.4f} at q={qk_pk:.3f}")
    out["gg_sum_rules"] = gg_chk

    # Match HV S_c at r_s = 30.1
    sk_c, qk_c = structure_factor_peak(30.1, 0.0)
    print(f"  Matched HV S_c = {sk_c:.4f} (at r_s=30.1, Valenti quote ~1.5)")
    out["hv_Sc"] = sk_c

    # Check Yang et al. Table II unscreened p=0 correlation energy
    yy_chk = []
    for rs_t, ec_ref in [(1.0, -0.1096), (5.0, -0.04958), (10.0, -0.03036), (20.0, -0.01754), (30.0, -0.01247)]:
        ec_yy = yy_ec_coul_p0(rs_t)
        ec_amgb = amgb_eps_c(rs_t, 0.0)
        yy_chk.append({"rs": rs_t, "yy_table2_qmc": ec_ref, "yy_fit": ec_yy, "amgb_fit": ec_amgb})
        print(f"  ec(p=0) rs={rs_t:4.1f}: YY_QMC={ec_ref:.5f}, YY_fit={ec_yy:.5f}, AMGB={ec_amgb:.5f}")
    out["ec_coul_benchmark"] = yy_chk

    print("\n=== 3. Lindemann & Hansen-Verlet critical gate distance d_c ===")
    # Lindemann: r_s*(d) = 30.1 * (Upsilon(d/a) / Upsilon(inf))^2
    # Since d/a = (d/r_s) * (r_s/a) = rd / sqrt(pi*(4/3)^{1/2}) = rd / 1.9046...
    da_to_rd = math.sqrt(math.pi) * ((4.0 / 3.0) ** 0.25)
    lind_curve = []
    for d_a in np.geomspace(0.4, 3.0, 27):
        rd = float(d_a * da_to_rd)
        w = wc_phonons_and_lindemann(1.0, rd, N_bz=16)
        rs_star = 30.1 * (w["upsilon"] / ups_inf) ** 2
        d_star = rd * rs_star
        lind_curve.append({"d_over_a": float(d_a), "rd": rd, "upsilon": w["upsilon"], "rs_star": rs_star, "d_star": d_star})
    min_lind = min(lind_curve, key=lambda r: r["d_star"])
    print(f"  Lindemann d_c = {min_lind['d_star']:.2f} a_B at r_s = {min_lind['rs_star']:.2f} (d/a = {min_lind['d_over_a']:.3f}, rd = {min_lind['rd']:.3f})")
    out["lindemann_dc"] = min_lind
    out["lindemann_curve"] = lind_curve

    # Hansen-Verlet: S(k_max; rs_var*(r_s, d)) = sk_c => find rs_var_c where S(k_max) = sk_c
    # Then for fixed r_s, d*(r_s) is where optimal rs_var = rs_var_c!
    hv_curve = []
    for d_val in [30.0, 32.0, 34.0, 35.0, 36.0, 38.0, 40.0, 45.0, 50.0, 60.0, 80.0, 100.0]:
        # Scan r_s to find where rs_var*(r_s, d) hits 30.1
        rs_scan = np.geomspace(25.0, 250.0, 19)
        rv_scan = [fl_var_minimize(rs, d_val, 0.0)[1] for rs in rs_scan]
        max_rv = max(rv_scan)
        im = int(np.argmax(rv_scan))
        hv_curve.append({"d": d_val, "max_rs_var": max_rv, "at_rs": float(rs_scan[im])})
        print(f"  HV d={d_val:5.1f}: max rs_var* = {max_rv:.3f} at r_s = {rs_scan[im]:.1f} (threshold 30.1)")
    out["hv_max_rsvar"] = hv_curve

    print("\n=== 4. Lindemann boundary points for the thermodynamic estimates ===")
    # Only the boundary coordinates are used as inputs in the separate
    # refinement step. Keep the same N_bz for all density derivatives there.
    def analyze_point(rs, d, label):
        a = rs*da_to_rd
        wc = wc_phonons_and_lindemann(rs, d, N_bz=16)
        return dict(label=label, d=None if math.isinf(d) else d,
                    r_s=rs, a=a, d_over_a=None if math.isinf(d) else d/a,
                    gamma=wc['gamma'], e_wc=wc['e_wc'])

    boundary_pts = []
    # Check Lindemann r_s*(d) roots for selected d values:
    print("  Evaluating along Lindemann boundary (matched at r_s*(inf) = 30.1):")
    for d_val in [float("inf"), 200.0, 100.0, 60.0, 45.0, 40.0, 36.0]:
        if np.isinf(d_val):
            pt = analyze_point(30.1, float("inf"), "upper_inf")
            boundary_pts.append(pt)
            continue
        # Find both roots of d_star(d/a) == d_val along lind_curve
        def g_root(log_da):
            da = math.exp(log_da)
            rd = da * da_to_rd
            w = wc_phonons_and_lindemann(1.0, rd, N_bz=16)
            rs_s = 30.1 * (w["upsilon"] / ups_inf) ** 2
            return rd * rs_s - d_val
        # Scan for sign changes
        log_das = np.linspace(math.log(0.15), math.log(10.0), 40)
        vals = [g_root(x) for x in log_das]
        roots = []
        for i in range(len(vals) - 1):
            if vals[i] * vals[i + 1] < 0:
                da_r = math.exp(optimize.brentq(g_root, log_das[i], log_das[i + 1], xtol=1e-4))
                rd_r = da_r * da_to_rd
                rs_r = d_val / rd_r
                roots.append((rs_r, da_r))
        roots.sort()
        for idx, (rs_r, da_r) in enumerate(roots):
            edge = "reentrant" if (len(roots) == 2 and idx == 1) else "upper"
            pt = analyze_point(rs_r, d_val, f"{edge}_d{int(d_val)}")
            boundary_pts.append(pt)
            print(f"    d={d_val:5.1f} ({edge:9s}), rs={rs_r:6.2f}, d/a={da_r:.3f}")
    out["lindemann_boundary_analysis"] = boundary_pts

    print("\n=== 5. Fluid energy comparison at r_s=30 ===")
    out['fluid_comparison'] = []
    for d_val in (40., 60., 100., 200.):
        sf = fl_var_minimize(30., d_val)[0]
        yy = yy_eps_tot_p0(30., d_val)
        out['fluid_comparison'].append(dict(d=d_val, sf=sf, yy=yy, diff=sf-yy))
        print(f"    d={d_val:5.1f}, SF - Yang = {sf-yy:+.6e}")

    print("\n=== 6. Classical relaxed vacancy & interstitial energies vs d/a ===")
    defects = []
    # Cross-check finite-size scaling at d=inf (M=6, 8, 10)
    for M in [6, 8, 10]:
        dv = relaxed_defect_energy(float("inf"), "vacancy", N_shell=M)
        di = relaxed_defect_energy(float("inf"), "interstitial_cen", N_shell=M)
        defects.append(dv)
        defects.append(di)
        print(f"  d=inf, M={M:2d}: vac fixedA={dv['E_fixedA']:.5f} fixedn={dv['E_fixedn']:.5f} (perf_err={dv['e_perf_err']:+.1e}) | "
              f"int fixedA={di['E_fixedA']:.5f} fixedn={di['E_fixedn']:.5f}")
    # Finite-d baseline energies are computed in the other scripts.
    out["classical_defects"] = defects

    target = Path(__file__).resolve().parent / "data" / "phase_boundary_defects.json"
    target.parent.mkdir(exist_ok=True)
    with target.open("w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"\nSaved {target}")


if __name__ == "__main__":
    main()
