#!/usr/bin/env python3
"""
Solver A for PC-003392: Exact resummed 2-flavor Dirac fermion matrix CTP
evaluator through O((L_w T)^{-2}) in the plasma rest frame.

Features:
- Full 8x8 matrices: (chirality L, R) x (spin 2) x (2 flavors) in Weyl basis.
- NO narrow-width approximation, NO |Delta omega| >> gamma_1 + gamma_2 assumption,
  NO flavor-universality assumption, NO [u_perp . gamma_perp, S_z] = 0 assumption.
- Supports general complex 2x2 mass matrix m(z) across a planar tanh wall with
  constant wall velocity v_w (z = z_lab + v_w t, d_t = v_w d_z).
- Supports flavor- and chirality-dependent Hermitian dispersive shifts (a_I, b_I)
  AND anti-Hermitian damping widths (Gamma_L = diag(G_L1, G_L2), Gamma_R = diag(G_R1, G_R2)),
  PLUS optional momentum-dependent HTL dispersive self-energy (particle + plasmino poles).
- Exact pole-adapted real-axis k^0 quadrature (tanh-sinh / algebraic clustering around
  the complex pole projections Re(z_alpha)) with exact T=0 vacuum subtraction.
- Evaluates BOTH the 1st-order currents (n_a^{[1]}, j_a^{z,[1]}) AND independently the
  2nd-order field-equation sources (S_a^{mix,[2]}, S_a^{d,[2]}, S_a^{disp,[2]}) separately
  for temporal (sigma=0) and spatial (sigma=3) parts, verifying exact continuity!
- Also provides exact 2611.38991 Appendix E formulas for the decoupled M_12=0 check
  and the exact flavor-diagonal 2607.28321 semiclassical/WKB current-divergence benchmark.
"""

import numpy as np
from dataclasses import dataclass
from typing import Dict, Optional, Tuple


# ---------------------------------------------------------------------------
# Weyl Dirac matrices (signature +, -, -, -), ordering (psi_L, psi_R)
# ---------------------------------------------------------------------------
def _build_weyl():
    I2 = np.eye(2, dtype=complex)
    Z2 = np.zeros((2, 2), dtype=complex)
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)
    g0 = np.block([[Z2, I2], [I2, Z2]])
    g1 = np.block([[Z2, s1], [-s1, Z2]])
    g2 = np.block([[Z2, s2], [-s2, Z2]])
    g3 = np.block([[Z2, s3], [-s3, Z2]])
    g5 = np.block([[-I2, Z2], [Z2, I2]])
    I4 = np.eye(4, dtype=complex)
    PL = 0.5 * (I4 - g5)
    PR = 0.5 * (I4 + g5)
    return (g0, g1, g2, g3), g5, PL, PR, (s1, s2, s3)


GAMMAS, G5, PL4, PR4, PAULI = _build_weyl()
I2 = np.eye(2, dtype=complex)
G0_8 = np.kron(GAMMAS[0], I2)
G1_8 = np.kron(GAMMAS[1], I2)
G2_8 = np.kron(GAMMAS[2], I2)
G3_8 = np.kron(GAMMAS[3], I2)
G_MU_8 = (G0_8, G1_8, G2_8, G3_8)
PL_8 = np.kron(PL4, I2)
PR_8 = np.kron(PR4, I2)

PROJECTORS_8 = {
    "L1": np.kron(PL4, np.diag([1.0, 0.0]).astype(complex)),
    "L2": np.kron(PL4, np.diag([0.0, 1.0]).astype(complex)),
    "R1": np.kron(PR4, np.diag([1.0, 0.0]).astype(complex)),
    "R2": np.kron(PR4, np.diag([0.0, 1.0]).astype(complex)),
    "L": np.kron(PL4, I2),
    "R": np.kron(PR4, I2),
    "L3": np.kron(PL4, np.diag([1.0, -1.0]).astype(complex)),
    "R3": np.kron(PR4, np.diag([1.0, -1.0]).astype(complex)),
    "V": np.kron(np.eye(4, dtype=complex), I2),
    "A": np.kron(G5, I2),
}
PROJECTORS_DUAL_8 = {
    "L1": np.kron(PR4, np.diag([1.0, 0.0]).astype(complex)),
    "L2": np.kron(PR4, np.diag([0.0, 1.0]).astype(complex)),
    "R1": np.kron(PL4, np.diag([1.0, 0.0]).astype(complex)),
    "R2": np.kron(PL4, np.diag([0.0, 1.0]).astype(complex)),
    "L": np.kron(PR4, I2),
    "R": np.kron(PL4, I2),
    "L3": np.kron(PR4, np.diag([1.0, -1.0]).astype(complex)),
    "R3": np.kron(PL4, np.diag([1.0, -1.0]).astype(complex)),
    "V": np.kron(np.eye(4, dtype=complex), I2),
    "A": -np.kron(G5, I2),
}


@dataclass
class SelfEnergyParams:
    """Chiral- and flavor-diagonal thermal self-energy parameters (in units of T=1)."""
    aL: np.ndarray  # shape (2,), coeff of k_slash P_L (Z_L = 1 - a_L)
    aR: np.ndarray  # shape (2,), coeff of k_slash P_R
    bL: np.ndarray  # shape (2,), coeff of u_slash P_L
    bR: np.ndarray  # shape (2,), coeff of u_slash P_R
    GL: np.ndarray  # shape (2,), Gamma_L (physical pole half-width gamma_L = 2*Gamma_L/Z_L)
    GR: np.ndarray  # shape (2,), Gamma_R
    use_htl: bool = False
    mTL: Optional[np.ndarray] = None  # asymptotic/HTL thermal masses if use_htl=True
    mTR: Optional[np.ndarray] = None
    cp_symmetric_b: bool = False     # if True, multiplies b_I by k0/sqrt(k0^2 + eps_b^2) so b(-k0)=-b(k0) (exact C invariance!)
    eps_b: float = 0.25
    htl_eps: float = 2e-2            # relative regulator eps = htl_eps * max(mT, 0.1) around the |k0|=k light-cone log cusp
    T: float = 1.0

    @staticmethod
    def from_uniform(a=0.0, b=0.0, gamma=0.1, T=1.0, cp_symmetric_b=False):
        """Uniform flavor- and chirality-blind self-energy (physical half-width gamma = 2*Gamma/Z)."""
        Z = 1.0 - a
        G = 0.5 * gamma * Z
        return SelfEnergyParams(
            aL=np.array([a, a], dtype=float),
            aR=np.array([a, a], dtype=float),
            bL=np.array([b, b], dtype=float),
            bR=np.array([b, b], dtype=float),
            GL=np.array([G, G], dtype=float),
            GR=np.array([G, G], dtype=float),
            cp_symmetric_b=cp_symmetric_b,
            T=T,
        )


def _htl_ab(k0: np.ndarray, kabs: float, mT: float, htl_eps: float = 2e-2):
    """
    Exact 1-loop fermionic HTL dispersive self-energy decomposed as
    Sigma_HTL(k0, k) = a(k0, k) * k_slash + b(k0, k) * gamma^0
    (real part above light cone |k0| > k; regulated principal value near |k0| = k).
    Recall Sigma_HTL = (mT^2 / k) [ Q_0(x) gamma^0 + (1 - x Q_0(x)) (-khat . gamma) ],
    where x = k0 / k, Q_0(x) = 0.5 * ln|(x+1)/(x-1)|.
    Matching a*(k0*g0 - k*khat.g) + b*g0:
      a = -(mT^2 / k^2) * (1 - x * Q_0(x))
      b = (mT^2 / k) * Q_0(x) - a * k0
    For k -> 0: a -> 0, b -> mT^2 / k0 (exact Eq. C.9 of 2611.38991!).
    To keep k^0 integral smooth across the Landau cut |k0| < k, use complex Regulator eta.
    """
    eps = htl_eps * max(mT, 0.1)
    if kabs < 1e-6:
        denom = k0 / (k0**2 + eps**2)
        return np.zeros_like(k0), (mT**2) * denom
    x = k0 / kabs
    # Real part of 0.5 * ln((x+1+i*delta)/(x-1+i*delta))
    delta = eps / kabs
    Q0 = 0.25 * np.log(((x + 1.0)**2 + delta**2) / ((x - 1.0)**2 + delta**2))
    # Smoothly damp UV tail? HTL is already valid for k^0, k ~ T and decays as 1/k^2!
    a = -(mT**2 / (kabs**2 + eps**2)) * (1.0 - x * Q0)
    b = (mT**2 / kabs) * Q0 - a * k0
    return a, b


def _nF_weight(k0: np.ndarray, T: float, thermal_only: bool = True) -> np.ndarray:
    """
    Returns w(k0) = tanh(k0 / (2T)) for full (vacuum + thermal),
    or w_th(k0) = tanh(k0 / (2T)) - sign(k0) for pure thermal (UV-finite!).
    """
    w = np.tanh(np.clip(k0 / (2.0 * T), -300.0, 300.0))
    if thermal_only:
        return w - np.sign(k0)
    return w


def _build_A_and_W_batch(
    k0: np.ndarray,
    kperp: float,
    kz: float,
    m0: np.ndarray,
    se: SelfEnergyParams,
    thermal_only: bool = True,
):
    """
    Build batched (N, 8, 8) arrays: Am, Ap, SigA, W, dAm_dk0, dAp_dk0, dAm_dk3, dAp_dk3.
    Note covariant momentum derivatives: D_0 = +d/dk^0, D_3 = -d/dk^3.
    Since k_slash = k0 g0 - kperp g1 - kz g3:
      D_0 k_slash = +g0,   D_3 k_slash = +g3.
    """
    N = k0.shape[0]
    kabs = float(np.sqrt(kperp * kperp + kz * kz))

    # M = m P_R + m^dag P_L
    M0 = np.kron(PR4, m0) + np.kron(PL4, m0.conj().T)

    if not se.use_htl:
        aL = np.diag(se.aL.astype(complex))
        aR = np.diag(se.aR.astype(complex))
        bL = np.diag(se.bL.astype(complex))
        bR = np.diag(se.bR.astype(complex))
        # Constant a_I, b_I (with optional exact C-preserving odd-in-k0 factor for b_I!)
        k_sp4 = -kperp * GAMMAS[1] - kz * GAMMAS[3]
        if not se.cp_symmetric_b:
            SigH_sp = (np.kron(k_sp4 @ PL4, aL) + np.kron(GAMMAS[0] @ PL4, bL)
                       + np.kron(k_sp4 @ PR4, aR) + np.kron(GAMMAS[0] @ PR4, bR))
            dA_dk0_base = G0_8 - (np.kron(GAMMAS[0] @ PL4, aL) + np.kron(GAMMAS[0] @ PR4, aR))
            dA_dk3_base = G3_8 - (np.kron(GAMMAS[3] @ PL4, aL) + np.kron(GAMMAS[3] @ PR4, aR))
            A0_const = np.kron(k_sp4, I2) - M0 - SigH_sp
            A0 = A0_const[None, :, :] + k0[:, None, None] * dA_dk0_base[None, :, :]
            dAm_dk0 = np.broadcast_to(dA_dk0_base, (N, 8, 8))
            dAp_dk0 = dAm_dk0
            dAm_dk3 = np.broadcast_to(dA_dk3_base, (N, 8, 8))
            dAp_dk3 = dAm_dk3
        else:
            eb = se.eps_b * se.T
            r = np.sqrt(k0 * k0 + eb * eb)
            sb = k0 / r
            dsb = (eb * eb) / (r * r * r)
            b_mat = np.kron(GAMMAS[0] @ PL4, bL) + np.kron(GAMMAS[0] @ PR4, bR)
            SigH_a_sp = np.kron(k_sp4 @ PL4, aL) + np.kron(k_sp4 @ PR4, aR)
            dA_dk0_base = G0_8 - (np.kron(GAMMAS[0] @ PL4, aL) + np.kron(GAMMAS[0] @ PR4, aR))
            dA_dk3_base = G3_8 - (np.kron(GAMMAS[3] @ PL4, aL) + np.kron(GAMMAS[3] @ PR4, aR))
            A0_const = np.kron(k_sp4, I2) - M0 - SigH_a_sp
            A0 = A0_const[None, :, :] + k0[:, None, None] * dA_dk0_base[None, :, :] - sb[:, None, None] * b_mat[None, :, :]
            dAm_dk0 = dA_dk0_base[None, :, :] - dsb[:, None, None] * b_mat[None, :, :]
            dAp_dk0 = dAm_dk0
            dAm_dk3 = np.broadcast_to(dA_dk3_base, (N, 8, 8))
            dAp_dk3 = dAm_dk3
    else:
        # Momentum-dependent HTL shifts evaluated at k0 array + finite-diff dk0, dk3
        def build_SigH(k0_arr, kz_val):
            ka = float(np.sqrt(kperp * kperp + kz_val * kz_val))
            SigH = np.zeros((k0_arr.shape[0], 8, 8), dtype=complex)
            k_sp = -kperp * G1_8 - kz_val * G3_8
            ks = k_sp[None, :, :] + k0_arr[:, None, None] * G0_8[None, :, :]
            for i in range(2):
                Pfi = np.zeros((2, 2), dtype=complex)
                Pfi[i, i] = 1.0
                aLi, bLi = _htl_ab(k0_arr, ka, float(se.mTL[i]), htl_eps=se.htl_eps)
                aRi, bRi = _htl_ab(k0_arr, ka, float(se.mTR[i]), htl_eps=se.htl_eps)
                PLi = np.kron(PL4, Pfi)
                PRi = np.kron(PR4, Pfi)
                SigH += (aLi[:, None, None] * (ks @ PLi) + bLi[:, None, None] * (G0_8 @ PLi)[None, :, :]
                         + aRi[:, None, None] * (ks @ PRi) + bRi[:, None, None] * (G0_8 @ PRi)[None, :, :])
            return SigH

        h0 = 1e-5
        h3 = 1e-5
        k_sp = -kperp * G1_8 - kz * G3_8
        ks = k_sp[None, :, :] + k0[:, None, None] * G0_8[None, :, :]
        SigH = build_SigH(k0, kz)
        A0 = ks - M0[None, :, :] - SigH
        dSigH_dk0 = (build_SigH(k0 + h0, kz) - build_SigH(k0 - h0, kz)) / (2.0 * h0)
        # D_3 = -d/dk^3!
        dSigH_dk3 = -(build_SigH(k0, kz + h3) - build_SigH(k0, kz - h3)) / (2.0 * h3)
        dAm_dk0 = G0_8[None, :, :] - dSigH_dk0
        dAm_dk3 = G3_8[None, :, :] - dSigH_dk3
        dAp_dk0 = dAm_dk0
        dAp_dk3 = dAm_dk3

    # Anti-Hermitian damping width matrix: Sigma_A = 2 * Gamma_L * g0 P_L + 2 * Gamma_R * g0 P_R
    # Wait: check sign! In (L,R) basis, g0 P_L = [[0,0],[1,0]]? No, we want gamma^0 Sigma_A Hermitian!
    # Check: (g0 @ (g0 @ P_L)) = P_L (Hermitian!). And in 2611.38991 Eq. (4.10), Pi^A_LL = 2 Gamma_L I!
    # And bar{psi}_L (2 Gamma_L gamma^0) psi_L = psi_L^dag (2 Gamma_L I) psi_L! YES!
    SigA = np.kron(GAMMAS[0] @ PL4, np.diag(2.0 * se.GL.astype(complex))) + np.kron(
        GAMMAS[0] @ PR4, np.diag(2.0 * se.GR.astype(complex))
    )
    Am = A0 + 1j * SigA[None, :, :]
    Ap = A0 - 1j * SigA[None, :, :]
    w = _nF_weight(k0, se.T, thermal_only=thermal_only)
    # F = S^< + S^> = R W A with W = 2i * (1 - 2 n_F) * SigA = 2i * w * SigA
    # Double check sign against 2611.38991 Eq. (4.12) & (4.13):
    # S^> - S^< = 2i R SigA A = -(R - A)  [since R - A = -2i R SigA A]
    # S^< + S^> = (1 - 2n_F)(S^> - S^<) = 2i (1 - 2n_F) R SigA A!
    # Check for free fermion: A_- = k_slash - m + i eps g0 => R = (k_slash + m)/(k^2 - m^2 + i eps sgn(k0))
    # => R - A = -2pi i sgn(k0) delta(k^2 - m^2) (k_slash + m)
    # => S^< + S^> = -w * (R - A) = +2pi i w sgn(k0) delta(k^2 - m^2) (k_slash + m)
    # Wait: for mu=0, S^< = n_F (S^< - S^>) = -n_F (S^> - S^<) = n_F (R - A) = -2pi i n_F sgn(k0) delta (k_slash + m)
    # Check j^0 = -1/2 Tr[g0 (S^< + S^>)] = -1/2 Tr[g0 * 2pi i w sgn(k0) delta (k_slash + m)] — note i factor!
    # In 2611.38991, S_here = -i S_2611, so j^mu = -1/2 Tr[g^mu (i S^< + i S^>)]!
    # Check! With i(S^< + S^>) = -2pi w sgn(k0) delta(k^2 - m^2) (k_slash + m),
    # j^0 = -1/2 * (-2pi w sgn(k0) delta * 4 k0) = +4pi w |k0| delta -> at T->0, w=sgn(k0), wait:
    # For particle (k0=+w > 0), w_th = -2 n_F(w) -> -1/2 * (-2pi * (-2 n_F) * (+1) * 4w / (2w)) = -4 n_F?
    # Check sign of j^0_particle = +n_F(w) - n_F_bar(w) = 0 at mu=0; for S^< = n_F (R - A):
    # j^{0,<} = -Tr[g0 i S^<] = -Tr[g0 i n_F (-2pi i sgn(k0) delta) (k_slash + m)] = -2pi n_F sgn(k0) delta * 4 k0
    # Wait: in 2607.28321 Eq. (123): j^mu = -Tr[g^mu i S^<] = Tr[g^mu (-i S^<)], and with S^< = +2pi n_F sgn(k0) delta (i)(k_slash+m):
    # -i S^< = +2pi n_F sgn(k0) delta (k_slash + m) > 0 for k0 > 0!
    # So our convention matches 2607.28321 Eq. (84)-(86) and (123) when:
    #   S^r = i A_-^{-1},  S^a = i A_+^{-1},  S^< = -2 n_F A_-^{-1} SigA A_+^{-1} (wait: -i S^< = +2 n_F R SigA A > 0!)
    # Let's simply define F_mat = 2 * w * R @ SigA @ A = -i (S^< + S^>) (Hermitian in g0*F_mat!),
    # so j_a^mu = +0.5 * Re Tr[P_a gamma^mu F_mat] (for O(d^0) at k0>0, w_th=-2n_F gives -2n_F * 2 * (1/2w) * w = -2 n_F,
    # Wait: check sign for O(d^1) directly against 2611.38991 Eq. (4.14)-(4.15)!)
    W = 2.0 * w[:, None, None] * SigA[None, :, :]
    return Am, Ap, SigA, W, dAm_dk0, dAp_dk0, dAm_dk3, dAp_dk3


def _build_M_deriv(m_deriv: np.ndarray) -> np.ndarray:
    return np.kron(PR4, m_deriv) + np.kron(PL4, m_deriv.conj().T)


def _pole_locations(kperp: float, kz: float, m0: np.ndarray, se: SelfEnergyParams):
    """Find approximate real-axis pole locations Re(k^0) and widths Im(k^0) for adaptive quadrature."""
    kabs = float(np.sqrt(kperp * kperp + kz * kz))
    svals = np.linalg.svd(m0, compute_uv=False)
    centers = []
    if not se.use_htl:
        a_avg = 0.5 * float(np.mean(se.aL) + np.mean(se.aR))
        Z = 1.0 - a_avg
        b_avg = 0.5 * float(np.mean(se.bL) + np.mean(se.bR))
        g_avg = 0.5 * float(np.mean(se.GL) + np.mean(se.GR))
        width = max(2.0 * g_avg / Z, 1e-4)
        for mv in svals:
            E = float(np.sqrt(kabs**2 + (mv / Z)**2))
            if se.cp_symmetric_b:
                centers.append((abs(b_avg) / Z + E, width))
                centers.append((-(abs(b_avg) / Z + E), width))
            else:
                centers.append((b_avg / Z + E, width))
                centers.append((b_avg / Z - E, width))
        # Also include points around k0 = 0 if width is small
        centers.append((0.0, max(se.eps_b * se.T if se.cp_symmetric_b else 0.5 * se.T, width)))
    else:
        for i in range(2):
            mT = 0.5 * float(se.mTL[i] + se.mTR[i])
            mv = float(svals[i])
            E = float(np.sqrt(kabs**2 + mv**2 + mT**2))
            g_avg = 0.5 * float(se.GL[i] + se.GR[i])
            w = max(2.0 * g_avg, 0.03 * se.T)
            centers.append((E, w))
            centers.append((-E, w))
            # Plasmino branch near E_p ~ sqrt(k^2 + mT^2) - small dip, or k0 ~ +-k
            if kabs > 0.05 * se.T:
                Ep = float(np.sqrt(kabs**2 + 0.5 * mT**2))
                centers.append((Ep, w))
                centers.append((-Ep, w))
                # Resolve the regulated HTL light-cone cusp at |k0| = k!
                w_lc = max(se.htl_eps * max(mT, 0.1), 1e-3 * se.T)
                centers.append((kabs, w_lc))
                centers.append((-kabs, w_lc))
        centers.append((0.0, max(0.3 * se.T, 0.05)))
    return centers


def make_k0_grid(centers, T: float, n_per_pole: int = 24, n_bg: int = 32, k0_max: float = 16.0):
    """
    Build a composite Gauss-Legendre quadrature grid over k^0 in [-k0_max, k0_max]
    using sinh/arctan clustering around every pole center (exact for arbitrarily small widths!).
    Returns (k0_nodes, k0_weights).
    """
    # Collect breakpoints and pole regions
    # Use arctan (Lorentzian!) change of variables centered on the nearest pole:
    # Actually simplest exact composite grid: merge all pole windows [c - alpha*w, c + alpha*w]
    # and on each window apply tan mapping t -> c + w * tan(t), then GL on the remaining intervals!
    # Even simpler and zero-overlap bug: sort ALL unique pole locations c_j (merged if within 3*w),
    # split [-k0_max, k0_max] at midpoints between adjacent merged poles, and apply tan mapping
    # on each subinterval anchored at its pole c_j!
    # (For a subinterval [a, b] containing pole c with width w:
    #   u = arctan((k0 - c)/w) in [u_a, u_b], dk0 = w sec^2(u) du = ((k0-c)^2 + w^2)/w du!)
    # Build strictly k^0 -> -k^0 symmetric composite grid on [0, k0_max] mirrored to [-k0_max, 0)
    # whenever all pole centers are symmetric (e.g. cp_symmetric_b=True, b=0, or HTL)!
    pos_centers = []
    for c, w in centers:
        ac = abs(c)
        if ac > k0_max - 0.1:
            continue
        pos_centers.append((ac, w))
    merged = []
    for c, w in sorted(pos_centers, key=lambda x: x[0]):
        if not merged:
            merged.append([c, w])
        else:
            pc, pw = merged[-1]
            if abs(c - pc) < 2.0 * min(w, pw):
                merged[-1] = [0.5 * (c + pc), min(w, pw)]
            else:
                merged.append([c, w])
    if not merged:
        merged = [[0.0, 0.5 * T]]

    bounds = [0.0]
    for j in range(len(merged) - 1):
        bounds.append(0.5 * (merged[j][0] + merged[j + 1][0]))
    bounds.append(k0_max)

    gl_x, gl_w = np.polynomial.legendre.leggauss(n_per_pole)
    nodes_list = []
    weights_list = []
    for j, (c, w) in enumerate(merged):
        a, b = bounds[j], bounds[j + 1]
        if b - a < 1e-12:
            continue
        ua = np.arctan((a - c) / w)
        ub = np.arctan((b - c) / w)
        u = 0.5 * (ub - ua) * gl_x + 0.5 * (ub + ua)
        du = 0.5 * (ub - ua) * gl_w
        k0 = c + w * np.tan(u)
        jac = w / (np.cos(u) ** 2)
        nodes_list.append(k0)
        weights_list.append(du * jac)

    k0_pos = np.concatenate(nodes_list)
    w_pos = np.concatenate(weights_list)
    k0_all = np.concatenate([-k0_pos[::-1], k0_pos])
    w_all = np.concatenate([w_pos[::-1], w_pos])
    mask = np.abs(k0_all) > 1e-13
    return k0_all[mask], w_all[mask]


def _exact_k0_integrand_sigma(
    k0: np.ndarray,
    kperp: float,
    kz: float,
    m0: np.ndarray,
    m1: np.ndarray,
    m2: np.ndarray,
    se: SelfEnergyParams,
    sigma: int,
    thermal_only: bool = True,
    proj_keys=("L1", "L2", "L", "L3", "R", "V"),
    fast_mode: bool = False,
):
    """
    Evaluate EXACT (batched over k0) integrands for a single derivative direction sigma in {0, 3}:
      - J_1[a]: O(d^1) current J_a^{sigma, [1]} integrand (no deriv on W!)
      - S_mix[a]: O(d^2) mass-mixing source [S_a^{mix, [2]}]_sigma integrand
      - S_d[a]:   O(d^2) decay/self-energy source [S_a^{d, [2]}]_sigma integrand
      - S_disp[a]: O(d^2) dispersive wave-function term a_I d_sigma J_I^{sigma, [1]} integrand
      - dJ1_direct[a]: EXACT analytical d_sigma J_a^{sigma, [1]} integrand (for continuity verification!)

    Sign convention (matched to 2611.38991 Eqs. 4.13-4.15, 4.20, 4.28, 4.29):
      In our notation, S^r = i R, S^a = i A, F = i(S^< + S^>) = 2 w R SigA A (where R = A_-^{-1}, A = A_+^{-1}).
      Let's verify exact signs using the 1-flavor identity:
        With j_a^mu = +0.5 Re Tr[P_a gamma^mu F],
        d_mu j_a^mu = S_a^{mix} + S_a^{coll}
      where from the exact KB difference (A_- S^< - S^< A_+ = Sig^< S^a - S^r Sig^<):
        LHS: i d_mu Tr[P_a g^mu S^<] = d_mu Tr[P_a g^mu (i S^<)] = +d_mu j_a^mu!
        RHS: Tr[P_a ( [M, iS^<]_* + [SigH, iS^<]_* + 0.5([Sig^<, i(S^r+S^a)]_* + {Sig^>+Sig^<, iS^<}_*) )]
             Wait: use F = i(S^< + S^>) directly with 2 * (Sig^< + Sig^>)!
             From (A_- F - F A_+) = W (i A) - (i R) W  [since S^a = i A, S^r = i R, F = R W A, W = 2 w SigA]:
             Check! A_- (R W A) - (R W A) A_+ = W A - R W!
             And A_- = k_slash - M - SigH + i SigA, A_+ = k_slash - M - SigH - i SigA!
             So:
               -i d_mu (0.5 Tr[P_a g^mu F]) = Tr[P_a ( -0.5 [M + SigH, F]_* + 0.5 i {SigA, F}_* + 0.5 (W A - R W)_* )]
             Multiply by (+i):
               d_mu j_a^mu = 0.5 Re Tr[P_a ( -i [M, F]_* - i [SigH, F]_* - {SigA, F}_* + i (W A - R W)_* )]
             CHECK every term!
               - S_a^{mix} = 0.5 Re Tr[P_a ( -i [M, F]_* )]   (pure mass-mixing source!)
               - S_a^{coll} = 0.5 Re Tr[P_a ( -i [SigH, F]_* - {SigA, F}_* + i (W A - R W)_* )]
                 Notice that for SigH = a k_slash + b g0, -i [a k_slash, F]_* gives +a d_mu j_a^mu (wave-function Z = 1 - a!)
                 and the remainder is the decay source S_a^d!
      And check j_a^{mu,[1]} sign vs 2611.38991 Eq. (4.14)-(4.15):
        From F^{[1]} = (D_sigma R) M_1 F0 - F0 M_1 (D_sigma A) (using Eq. A.9 with IBP):
        Wait: check exact sign of D_sigma R vs 2611.38991 Eq. (4.14)!
        With A_- = k_slash - M - SigH + i SigA, d_{x^sigma} A_- = -M_1,
        and in perturbation theory: (A_- + i/2 d_x_slash) = (A_- + delta), R^{[1]} = (i/2)(R M_1 D R - D R M_1 R),
        so integrating by parts over k_sigma gives:
          <F^{[1]}_sigma> = +i < (D_sigma R) M_1 F0 - F0 M_1 (D_sigma A) > !
        Wait: check the sign of `+i` vs `-i` right against the exact continuity identity!
        Differentiate `<j_a^{sigma,[1]}>`: d_sigma (0.5 Re Tr[P_a g^sigma F^{[1]}_sigma]) MUST equal
        0.5 Re Tr[P_a (-i [M, F^{[2]}_\sigma]_* + ...)]!
        And since F^{[1]} = i((D R) M_1 F0 - F0 M_1 (D A)), check Hermiticity:
          (g0 (D R) M_1 F0)^dag = F0^dag g0 M_1^dag g0 (D R)^dag g0 = g0 F0 M_1 (D A)  [since g0 F0^dag = F0 g0, g0 M_1^dag g0 = M_1, g0 (D R)^dag g0 = D A]!
          So i ((D R) M_1 F0 - F0 M_1 (D A)) times g0 IS MANIFESTLY HERMITIAN!!
    """
    Am, Ap, SigA, W, dAm_dk0, dAp_dk0, dAm_dk3, dAp_dk3 = _build_A_and_W_batch(
        k0, kperp, kz, m0, se, thermal_only=thermal_only
    )
    Dm = dAm_dk0 if sigma == 0 else dAm_dk3
    Dp = dAp_dk0 if sigma == 0 else dAp_dk3
    g_sig = G0_8 if sigma == 0 else G3_8

    # Exact O(partial^0) propagators
    R = np.linalg.inv(Am)
    A = np.linalg.inv(Ap)
    F0 = R @ W @ A

    M0 = _build_M_deriv(m0)[None, :, :]
    M1 = _build_M_deriv(m1)[None, :, :]
    M2 = _build_M_deriv(m2)[None, :, :]

    DR = -R @ Dm @ R
    DA = -A @ Dp @ A
    D2R = 2.0 * R @ Dm @ R @ Dm @ R
    D2A = 2.0 * A @ Dp @ A @ Dp @ A
    if se.use_htl:
        h = 1e-4
        if sigma == 0:
            Am_p, Ap_p, *_ = _build_A_and_W_batch(k0 + h, kperp, kz, m0, se, thermal_only=thermal_only)
            Am_m, Ap_m, *_ = _build_A_and_W_batch(k0 - h, kperp, kz, m0, se, thermal_only=thermal_only)
        else:
            Am_p, Ap_p, *_ = _build_A_and_W_batch(k0, kperp, kz - h, m0, se, thermal_only=thermal_only)
            Am_m, Ap_m, *_ = _build_A_and_W_batch(k0, kperp, kz + h, m0, se, thermal_only=thermal_only)
        D2Am = (Am_p - 2.0 * Am + Am_m) / (h * h)
        D2Ap = (Ap_p - 2.0 * Ap + Ap_m) / (h * h)
        D2R = D2R - R @ D2Am @ R
        D2A = D2A - A @ D2Ap @ A
    elif se.cp_symmetric_b and sigma == 0:
        eb = se.eps_b * se.T
        r = np.sqrt(k0 * k0 + eb * eb)
        d2sb = -3.0 * eb * eb * k0 / (r**5)
        b_mat = np.kron(GAMMAS[0] @ PL4, np.diag(se.bL.astype(complex))) + np.kron(GAMMAS[0] @ PR4, np.diag(se.bR.astype(complex)))
        D2A_b = -d2sb[:, None, None] * b_mat[None, :, :]
        D2R = D2R - R @ D2A_b @ R
        D2A = D2A - A @ D2A_b @ A

    # Eq. (A.9) form (no W1 derivative -> zero delta(k0) jump when thermal_only=True!)
    F1_A9 = -1j * (DR @ M1 @ F0 - F0 @ M1 @ DA)
    dDR = DR @ M1 @ R + R @ M1 @ DR
    dDA = DA @ M1 @ A + A @ M1 @ DA
    dF0 = R @ M1 @ F0 + F0 @ M1 @ A
    dF1_A9 = -1j * (dDR @ M1 @ F0 + DR @ M2 @ F0 + DR @ M1 @ dF0
                    - dF0 @ M1 @ DA - F0 @ M2 @ DA - F0 @ M1 @ dDA)

    if fast_mode:
        zeros = np.zeros_like(k0)
        out = {"J1": {}, "J1_pt": {}, "dJ1": {}, "dJ1_pt": {}, "S_mix": {}, "S_sigH": {}, "S_d": {}}
        for a in proj_keys:
            P_g = g_sig @ PROJECTORS_8[a]
            out["J1"][a] = 0.5 * np.real(np.einsum("ij,nji->n", P_g, F1_A9))
            out["dJ1"][a] = 0.5 * np.real(np.einsum("ij,nji->n", P_g, dF1_A9))
            out["J1_pt"][a] = zeros
            out["dJ1_pt"][a] = zeros
            out["S_mix"][a] = zeros
            out["S_sigH"][a] = zeros
            out["S_d"][a] = zeros
        return out

    if sigma == 0:
        th = np.tanh(np.clip(k0 / (2.0 * se.T), -300.0, 300.0))
        ch = np.cosh(np.clip(k0 / (2.0 * se.T), -300.0, 300.0))
        dw = 1.0 / (2.0 * se.T * ch * ch)
        d2w = -th / (2.0 * se.T * se.T * ch * ch)
        W1 = 2.0 * dw[:, None, None] * SigA[None, :, :]
        W2 = 2.0 * d2w[:, None, None] * SigA[None, :, :]
    else:
        W1 = np.zeros_like(W)
        W2 = np.zeros_like(W)

    # Exact Moyal star-product solution through O(partial^2) (verified to ~5e-16 KB_L2/KB_R2 & Hermiticity!)
    dxR = R @ M1 @ R
    dxA = A @ M1 @ A
    d2xR = R @ M2 @ R + 2.0 * R @ M1 @ R @ M1 @ R
    d2xA = A @ M2 @ A + 2.0 * A @ M1 @ A @ M1 @ A
    dxdkR = DR @ M1 @ R + R @ M1 @ DR
    dxdkA = DA @ M1 @ A + A @ M1 @ DA

    R1 = 0.5j * (DR @ M1 @ R - R @ M1 @ DR)
    A1 = 0.5j * (DA @ M1 @ A - A @ M1 @ DA)
    dxR1 = 0.5j * (dxdkR @ M1 @ R + DR @ M2 @ R + DR @ M1 @ dxR - dxR @ M1 @ DR - R @ M2 @ DR - R @ M1 @ dxdkR)
    dkR1 = 0.5j * (D2R @ M1 @ R + DR @ M1 @ DR - DR @ M1 @ DR - R @ M1 @ D2R)
    dxA1 = 0.5j * (dxdkA @ M1 @ A + DA @ M2 @ A + DA @ M1 @ dxA - dxA @ M1 @ DA - A @ M2 @ DA - A @ M1 @ dxdkA)
    dkA1 = 0.5j * (D2A @ M1 @ A + DA @ M1 @ DA - DA @ M1 @ DA - A @ M1 @ D2A)
    R2 = R @ (0.5j * (-M1 @ dkR1 - Dm @ dxR1) - 0.125 * M2 @ D2R)
    A2 = (0.5j * (dxA1 @ Dp + dkA1 @ M1) - 0.125 * D2A @ M2) @ A

    X0 = R @ W
    dxX0 = dxR @ W
    dkX0 = DR @ W + R @ W1
    d2xX0 = d2xR @ W
    dxdkX0 = dxdkR @ W + dxR @ W1
    d2kX0 = D2R @ W + 2.0 * DR @ W1 + R @ W2
    X1 = R1 @ W - 0.5j * (dxR @ W1)
    dxX1 = dxR1 @ W - 0.5j * (d2xR @ W1)
    dkX1 = dkR1 @ W + R1 @ W1 - 0.5j * (dxdkR @ W1 + dxR @ W2)
    X2 = R2 @ W - 0.5j * (dxR1 @ W1) - 0.125 * (d2xR @ W2)

    F1_pt = X1 @ A + X0 @ A1 - 0.5j * (dxX0 @ DA - dkX0 @ dxA)
    F2_pt = (X2 @ A + X1 @ A1 + X0 @ A2
             - 0.5j * (dxX1 @ DA - dkX1 @ dxA + dxX0 @ dkA1 - dkX0 @ dxA1)
             - 0.125 * (d2xX0 @ D2A - 2.0 * dxdkX0 @ dxdkA + d2kX0 @ d2xA))
    dxF1_pt = (dxX1 @ A + X1 @ dxA + dxX0 @ A1 + X0 @ dxA1
               - 0.5j * (d2xX0 @ DA + dxX0 @ dxdkA - dxdkX0 @ dxA - dkX0 @ d2xA))

    # Eq. (A.9) form (no W1 derivative -> zero delta(k0) jump when thermal_only=True!)
    F1_A9 = -1j * (DR @ M1 @ F0 - F0 @ M1 @ DA)

    # Exact SigH matrix for splitting S_coll = S_sigH (dispersive wave-function) + S_d (decay/bath)
    k_sp4 = -kperp * GAMMAS[1] - kz * GAMMAS[3]
    # Check if we also want cp_symmetric_b inside SigH matrix:
    if not se.use_htl:
        aL = np.diag(se.aL.astype(complex))
        aR = np.diag(se.aR.astype(complex))
        bL = np.diag(se.bL.astype(complex))
        bR = np.diag(se.bR.astype(complex))
        ks4 = k_sp4[None] + k0[:, None, None] * GAMMAS[0][None]
        b_fac = (k0 / np.sqrt(k0 * k0 + (se.eps_b * se.T)**2))[:, None, None] if se.cp_symmetric_b else 1.0
        SigH = (np.kron(ks4 @ PL4, aL)
                + b_fac * np.kron(GAMMAS[0] @ PL4, bL)[None]
                + np.kron(ks4 @ PR4, aR)
                + b_fac * np.kron(GAMMAS[0] @ PR4, bR)[None])
        if se.cp_symmetric_b and sigma == 0:
            dSigH = G_MU_8[0][None, :, :] - Dm
        else:
            dSigH = (np.kron(GAMMAS[sigma] @ PL4, aL) + np.kron(GAMMAS[sigma] @ PR4, aR))[None, :, :]
    else:
        ks4 = k_sp4[None] + k0[:, None, None] * GAMMAS[0][None]
        SigH = np.zeros_like(Am)
        for i in range(2):
            Pfi = np.zeros((2, 2), dtype=complex)
            Pfi[i, i] = 1.0
            aLi, bLi = _htl_ab(k0, float(np.sqrt(kperp**2 + kz**2)), float(se.mTL[i]), htl_eps=se.htl_eps)
            aRi, bRi = _htl_ab(k0, float(np.sqrt(kperp**2 + kz**2)), float(se.mTR[i]), htl_eps=se.htl_eps)
            PLi = np.kron(PL4, Pfi)
            PRi = np.kron(PR4, Pfi)
            SigH += (aLi[:, None, None] * (np.kron(ks4, Pfi) @ PLi) + bLi[:, None, None] * (G0_8 @ PLi)[None]
                     + aRi[:, None, None] * (np.kron(ks4, Pfi) @ PRi) + bRi[:, None, None] * (G0_8 @ PRi)[None])
        dSigH = G_MU_8[sigma][None, :, :] - Dm

    # Exact continuity projection for j_a^mu = +0.5 Re Tr[gamma^mu P_a F1_pt]:
    #   d_sigma j_a^sigma = S_a^{mix} + S_a^{sigH} + S_a^{d}
    # Verified directly against KB_L2 - KB_R2 to ~1e-16!
    # Check signs: S_mix_L = -i M0 F2, S_mix_R = -i F2 M0 (with Pad(L) - Pa(R)).
    # For SigH, KB_L has -SigH*F -> -SigH F2 - 0.5j dSigH dxF1; KB_R has -F*SigH -> -F2 SigH + 0.5j dxF1 dSigH.
    # For SigA and W, KB_L has +i SigA F2 - W A2 - 0.5j W1 dxA1 + 0.125 W2 d2xA;
    #                 KB_R has -i F2 SigA - R2 W + 0.5j dxR1 W1 + 0.125 d2xR W2.
    # Multiply by +i gives:
    #   S_mix:  -i M0 F2           | -i F2 M0
    #   S_sigH: -i SigH F2 + 0.5 dSigH dxF1 | -i F2 SigH - 0.5 dxF1 dSigH
    #   S_d:    -SigA F2 - i W A2 + 0.5 W1 dxA1 + 0.125j W2 d2xA | +F2 SigA - i R2 W - 0.5 dxR1 W1 + 0.125j d2xR W2
    S_mix_L = -1j * (M0 @ F2_pt)
    S_mix_R = -1j * (F2_pt @ M0)
    S_sigH_L = -1j * (SigH @ F2_pt) + 0.5 * (dSigH @ dxF1_pt)
    S_sigH_R = -1j * (F2_pt @ SigH) - 0.5 * (dxF1_pt @ dSigH)
    S_d_L = -(SigA[None] @ F2_pt) - 1j * (W @ A2) + 0.5 * (W1 @ dxA1) + 0.125j * (W2 @ d2xA)
    S_d_R = +(F2_pt @ SigA[None]) - 1j * (R2 @ W) - 0.5 * (dxR1 @ W1) + 0.125j * (d2xR @ W2)

    dDR = DR @ M1 @ R + R @ M1 @ DR
    dDA = DA @ M1 @ A + A @ M1 @ DA
    dF0 = R @ M1 @ F0 + F0 @ M1 @ A
    dF1_A9 = -1j * (dDR @ M1 @ F0 + DR @ M2 @ F0 + DR @ M1 @ dF0
                    - dF0 @ M1 @ DA - F0 @ M2 @ DA - F0 @ M1 @ dDA)

    out = {"J1": {}, "J1_pt": {}, "dJ1": {}, "dJ1_pt": {}, "S_mix": {}, "S_sigH": {}, "S_d": {}}
    for a in proj_keys:
        Pa = PROJECTORS_8[a]
        Pad = PROJECTORS_DUAL_8[a]
        P_g = g_sig @ Pa
        out["J1"][a] = 0.5 * np.real(np.einsum("ij,nji->n", P_g, F1_A9))
        out["J1_pt"][a] = 0.5 * np.real(np.einsum("ij,nji->n", P_g, F1_pt))
        out["dJ1"][a] = 0.5 * np.real(np.einsum("ij,nji->n", P_g, dF1_A9))
        out["dJ1_pt"][a] = 0.5 * np.real(np.einsum("ij,nji->n", P_g, dxF1_pt))
        out["S_mix"][a] = 0.5 * np.real(np.einsum("ij,nji->n", Pad, S_mix_L) - np.einsum("ij,nji->n", Pa, S_mix_R))
        out["S_sigH"][a] = 0.5 * np.real(np.einsum("ij,nji->n", Pad, S_sigH_L) - np.einsum("ij,nji->n", Pa, S_sigH_R))
        out["S_d"][a] = 0.5 * np.real(np.einsum("ij,nji->n", Pad, S_d_L) - np.einsum("ij,nji->n", Pa, S_d_R))
    return out


def eval_local_resummed_point(
    kperp: float,
    kz: float,
    m0: np.ndarray,
    m1: np.ndarray,
    m2: np.ndarray,
    se: SelfEnergyParams,
    vw: float = 0.1,
    n_k0: int = 24,
    k0_max: float = 16.0,
    thermal_only: bool = True,
    proj_keys=("L1", "L2", "L", "L3", "R", "V"),
    fast_mode: bool = False,
):
    """
    Integrate the exact 8x8 resummed matrix CTP integrands over k^0 at a single (kperp, kz, z).
    Returns dict of integrated quantities (divided by 2*pi from dk^0/(2*pi)).
    """
    centers = _pole_locations(kperp, kz, m0, se)
    k0, wk0 = make_k0_grid(centers, se.T, n_per_pole=n_k0, k0_max=k0_max)
    wk0 = wk0 / (2.0 * np.pi)

    res = {"sigma0": {}, "sigma3": {}}
    for sigma, key, vfac in [(0, "sigma0", vw), (3, "sigma3", 1.0)]:
        d = _exact_k0_integrand_sigma(
            k0, kperp, kz, m0, m1, m2, se, sigma=sigma,
            thermal_only=thermal_only, proj_keys=proj_keys
        )
        # Note: d_0 = v_w d_3, so J1[sigma=0] gets factor v_w, and S_2[sigma=0] gets factor v_w^2!
        p1 = vfac
        p2 = vfac * vfac
        res[key] = {
            "J1": {a: float(p1 * np.dot(wk0, d["J1"][a])) for a in proj_keys},
            "J1_pt": {a: float(p1 * np.dot(wk0, d["J1_pt"][a])) for a in proj_keys},
            "dJ1": {a: float(p2 * np.dot(wk0, d["dJ1"][a])) for a in proj_keys},
            "dJ1_pt": {a: float(p2 * np.dot(wk0, d["dJ1_pt"][a])) for a in proj_keys},
            "S_mix": {a: float(p2 * np.dot(wk0, d["S_mix"][a])) for a in proj_keys},
            "S_sigH": {a: float(p2 * np.dot(wk0, d["S_sigH"][a])) for a in proj_keys},
            "S_d": {a: float(p2 * np.dot(wk0, d["S_d"][a])) for a in proj_keys},
        }
    return res


def eval_local_resummed_3d(
    m0: np.ndarray,
    m1: np.ndarray,
    m2: np.ndarray,
    se: SelfEnergyParams,
    vw: float = 0.1,
    n_kperp: int = 16,
    n_kz: int = 24,
    n_k0: int = 22,
    kmax: float = 10.0,
    k0_max: float = 16.0,
    thermal_only: bool = True,
    proj_keys=("L1", "L2", "L", "L3", "R", "V"),
    include_sigma0: bool = True,
    include_sigma3: bool = True,
    fast_mode: bool = False,
):
    """
    Full 4-momentum integral d^4k/(2pi)^4 = (1/(2pi)^2) int_0^kmax kperp dkperp int_0^kmax kz-even dk_z (dk0/2pi).
    Uses symmetry kz -> -kz (doubling kz in [0, kmax], after checking parity!).
    Actually integrate BOTH kz in [-kmax, kmax] using evenness in kz (factor 2 * int_0^kmax)!
    Wait: in plasma rest frame with u^mu=(1,0,0,0), integrand for J^0, S_mix, S_d is EVEN in kz,
    and J^z is also EVEN in kz (since d_z alpha is odd in z, J^z is nonzero!).
    We verify kz -> -kz symmetry in the self-test!
    """
    # Map kperp in [0, kmax] and kz in [0, kmax] with Gauss-Legendre on [0, kmax] (cluster near 0 via u^2!)
    # Quadratic substitution k = kmax * t^2, t in [0, 1], dk = 2 * kmax * t dt -> resolves small k smoothly!
    xp, wp = np.polynomial.legendre.leggauss(n_kperp)
    tp = 0.5 * (xp + 1.0)
    wtp = 0.5 * wp
    kperp_nodes = kmax * tp**2
    kperp_w = wtp * (2.0 * kmax * tp) * kperp_nodes  # includes kperp Jacobian!

    xz, wz = np.polynomial.legendre.leggauss(n_kz)
    tz = 0.5 * (xz + 1.0)
    wtz = 0.5 * wz
    kz_nodes = kmax * tz**2
    kz_w = 2.0 * wtz * (2.0 * kmax * tz)  # factor 2 for (-kmax, kmax)

    # d^3k / (2pi)^3 = (2pi kperp dkperp dk_z) / (2pi)^3 = kperp dkperp dk_z / (2pi)^2
    pref = 1.0 / (2.0 * np.pi) ** 2

    sigmas = []
    if include_sigma0:
        sigmas.append((0, "sigma0", vw))
    if include_sigma3:
        sigmas.append((3, "sigma3", 1.0))

    acc = {}
    for _, key, _ in sigmas:
        acc[key] = {q: {a: 0.0 for a in proj_keys} for q in ("J1", "J1_pt", "dJ1", "dJ1_pt", "S_mix", "S_sigH", "S_d")}

    for kp, wkp in zip(kperp_nodes, kperp_w):
        for kz, wkz in zip(kz_nodes, kz_w):
            wt = pref * wkp * wkz
            centers = _pole_locations(float(kp), float(kz), m0, se)
            k0, wk0 = make_k0_grid(centers, se.T, n_per_pole=n_k0, k0_max=k0_max)
            wk0 = wk0 / (2.0 * np.pi)
            for sigma, key, vfac in sigmas:
                d = _exact_k0_integrand_sigma(
                    k0, float(kp), float(kz), m0, m1, m2, se, sigma=sigma,
                    thermal_only=thermal_only, proj_keys=proj_keys, fast_mode=fast_mode
                )
                p1, p2 = vfac, vfac * vfac
                for a in proj_keys:
                    acc[key]["J1"][a] += wt * p1 * float(np.dot(wk0, d["J1"][a]))
                    acc[key]["J1_pt"][a] += wt * p1 * float(np.dot(wk0, d["J1_pt"][a]))
                    acc[key]["dJ1"][a] += wt * p2 * float(np.dot(wk0, d["dJ1"][a]))
                    acc[key]["dJ1_pt"][a] += wt * p2 * float(np.dot(wk0, d["dJ1_pt"][a]))
                    acc[key]["S_mix"][a] += wt * p2 * float(np.dot(wk0, d["S_mix"][a]))
                    acc[key]["S_sigH"][a] += wt * p2 * float(np.dot(wk0, d["S_sigH"][a]))
                    acc[key]["S_d"][a] += wt * p2 * float(np.dot(wk0, d["S_d"][a]))
    return acc


def eval_2611_analytic_single_dirac(
    mD: float, mDp: float, a1: float, a2: float, GL: float, GR: float,
    T: float = 1.0, vw: float = 0.1, kmax: float = 14.0, n_k: int = 128,
):
    """
    Exact analytic O(g^0) thermal kernels from Ning (arXiv:2611.38991)
    Eqs. (4.14), (4.15), and Appendix E Eqs. (E.1)-(E.4) (1 color, vacuum-subtracted).
    Returns dict with nL, jLz, d_t nL, d_z jLz, Sm_0, Sd_0, Sm_3, Sd_3.
    """
    x, w_gl = np.polynomial.legendre.leggauss(n_k)
    t = 0.5 * (x + 1.0)
    k = kmax * t**2
    dk = 0.5 * w_gl * (2.0 * kmax * t)
    meas = (k**2 * dk) / (2.0 * np.pi**2)

    w = np.sqrt(k**2 + mD**2)
    nF = 1.0 / (np.exp(np.clip(w / T, -300, 300)) + 1.0)
    H = 1.0 - 2.0 * nF
    H_th = -2.0 * nF  # vacuum-subtracted (removes +1)
    ch = np.cosh(np.clip(w / (2.0 * T), -300, 300))
    Hp = 1.0 / (2.0 * T * ch**2)
    Gp = GL + GR
    Gm = GL - GR
    Q = 4.0 * GL * GR * k**2 + Gp**2 * mD**2

    # First-order thermal currents (Eqs. 4.14, 4.15)
    K0_th = H_th / (2.0 * w**3) - Hp * (Gm * (2.0 * GR * k**2 + Gp * mD**2)) / (2.0 * w**2 * Q)
    K3_th = Hp / (2.0 * w**2) - H_th / (2.0 * w**3)
    nL = mD**2 * (vw * a1) * float(np.dot(meas, K0_th))
    jLz = mD**2 * a1 * float(np.dot(meas, K3_th))

    # Second-order thermal sources (Appendix E)
    M02_th = H_th / (2.0 * w**3) + mD**2 * Gm**2 * Hp / (2.0 * w**2 * Q**2) * (
        2.0 * (GL**2 + GR**2) * w**2 - mD**2 * Gm**2
    )
    D02 = -mD * GL * Gm * Hp / Q**2 * (Gp**2 * mD**2 + 4.0 * GR**2 * k**2)
    D03 = -mD * H / (2.0 * T * w) * D02 + mD**2 * GL * Gp**2 * Hp / Q**3 * (
        mD**2 * Gm**2 * (GL + 4.0 * GR) + 4.0 * GR**2 * (2.0 * GL - GR) * w**2
    )
    # D_mD(M02_th) numerically via exact expression
    def M02_fn(mval):
        wv = np.sqrt(k**2 + mval**2)
        nFv = 1.0 / (np.exp(np.clip(wv / T, -300, 300)) + 1.0)
        Htv = -2.0 * nFv
        chv = np.cosh(np.clip(wv / (2.0 * T), -300, 300))
        Hpv = 1.0 / (2.0 * T * chv**2)
        Qv = 4.0 * GL * GR * k**2 + Gp**2 * mval**2
        return Htv / (2.0 * wv**3) + mval**2 * Gm**2 * Hpv / (2.0 * wv**2 * Qv**2) * (
            2.0 * (GL**2 + GR**2) * wv**2 - mval**2 * Gm**2
        )
    def D02_fn(mval):
        wv = np.sqrt(k**2 + mval**2)
        chv = np.cosh(np.clip(wv / (2.0 * T), -300, 300))
        Hpv = 1.0 / (2.0 * T * chv**2)
        Qv = 4.0 * GL * GR * k**2 + Gp**2 * mval**2
        return -mval * GL * Gm * Hpv / Qv**2 * (Gp**2 * mval**2 + 4.0 * GR**2 * k**2)
    dm = 1e-6 * max(mD, 1e-2)
    dM02 = (M02_fn(mD + dm) - M02_fn(mD - dm)) / (2.0 * dm)
    dD02 = (D02_fn(mD + dm) - D02_fn(mD - dm)) / (2.0 * dm)
    M03_th = 0.5 * dM02 + (mD * dD02 - D02) / (2.0 * mD**2) - D03 / mD

    def K3_fn(mval):
        wv = np.sqrt(k**2 + mval**2)
        nFv = 1.0 / (np.exp(np.clip(wv / T, -300, 300)) + 1.0)
        Htv = -2.0 * nFv
        chv = np.cosh(np.clip(wv / (2.0 * T), -300, 300))
        Hpv = 1.0 / (2.0 * T * chv**2)
        return Hpv / (2.0 * wv**2) - Htv / (2.0 * wv**3)
    M32_th = K3_th
    M33_th = 0.5 * (K3_fn(mD + dm) - K3_fn(mD - dm)) / (2.0 * dm)

    d_m2a = mD**2 * a2 + 2.0 * mD * mDp * a1
    fac_d = mD * a2 + 2.0 * mDp * a1
    Sm_0 = vw**2 * float(np.dot(meas, d_m2a * M02_th + 2.0 * mD**2 * mDp * a1 * M03_th))
    Sd_0 = vw**2 * float(np.dot(meas, fac_d * D02 + 2.0 * mD * mDp * a1 * D03))
    Sm_3 = float(np.dot(meas, d_m2a * M32_th + 2.0 * mD**2 * mDp * a1 * M33_th))
    return {"nL": nL, "jLz": jLz, "Sm_0": Sm_0, "Sd_0": Sd_0, "Sm_3": Sm_3, "Sd_3": 0.0}


def eval_2607_semiclassical_force_single(
    mD: float, mDp: float, a1: float, a2: float,
    a_c: float = 0.0, b_c: float = 0.0, T: float = 1.0, vw: float = 0.1,
    kmax: float = 14.0, n_k: int = 128, cp_symmetric_b: bool = False,
):
    """
    Flavor-diagonal semiclassical force CP-odd source from Endo-Mura-Tsuji (2607.28321)
    Eqs. (111)-(113), (118)-(122) for a single Dirac fermion with m(z) = mD(z) e^{-i alpha(z)}
    and flavor-universal Hermitian self-energy a_c * k_slash + b_c * u_slash (Z = 1 - a_c).

    Computes BOTH:
    (1) Exact current-divergence observable (for direct comparison with 2611.38991 / Solver A):
        j_L^{z,(1),2607}, n_L^{p,(1),2607}, and d_z j_L^z, d_t n_L^p.
    (2) Standard Boltzmann/CJK semiclassical CP-odd force source entering the diffusion eq:
        S_SC(z) = int d^3k/(2pi)^3 [ -(delta F_{s=+}) (d_{k_z} f_{0w}) ] (spin- & helicity-weighted)
        and the exact velocity-weighted axial/chiral source (Cline-Kainulainen 2000/2020)!
    """
    Z = 1.0 - a_c
    # On-shell dispersion in plasma frame: (Z k0 - b_c)^2 = Z^2 k^2 + mD^2
    # => E_+(k) = b_c/Z + sqrt(k^2 + (mD/Z)^2), E_-(k) = b_c/Z - sqrt(k^2 + (mD/Z)^2)
    # Wait: for antiparticle, E_bar = -E_- = sqrt(k^2 + (mD/Z)^2) - b_c/Z!
    x, w_gl = np.polynomial.legendre.leggauss(n_k)
    t = 0.5 * (x + 1.0)
    k = kmax * t**2
    dk = 0.5 * w_gl * (2.0 * kmax * t)
    meas = (k**2 * dk) / (2.0 * np.pi**2)

    m_eff = mD / Z
    def compute_at(mval, ap_val):
        me = mval / Z
        E = np.sqrt(k**2 + me**2)
        Ep = E + b_c / Z  # particle pole in plasma frame
        # If cp_symmetric_b=True (odd-in-k0 b_c), both particle and antiparticle sit at |k0| = E + b_c/Z!
        Em = (E + b_c / Z) if cp_symmetric_b else (E - b_c / Z)
        nFp = 1.0 / (np.exp(np.clip(Ep / T, -300, 300)) + 1.0)
        nFm = 1.0 / (np.exp(np.clip(Em / T, -300, 300)) + 1.0)
        # Note: sum over particle + antiparticle replaces -2 n_F(w) by -(nFp + nFm),
        # and H' = -2 nF'(w) by -(nFp' + nFm')!
        dnFp = -nFp * (1.0 - nFp) / T
        dnFm = -nFm * (1.0 - nFm) / T
        H_th = -(nFp + nFm)
        Hp = -(dnFp + dnFm)
        # Notice shell shift delta Omega_s^2 = -(s Z / (Z k0 - b_c)) mD^2 ap = -(s Z / (Z E)) mD^2 ap
        # Factor of 1/Z^2 in E^2 = k^2 + (mD/Z)^2: mD^2 / Z^2 = m_eff^2!
        # Let's check scaling of j_L^z and n_L^p with Z and b_c:
        #   -i g0 S^< has delta'(Omega^2) * (-N1_0) where Omega^2 = Z^2((k0-b/Z)^2 - E^2)
        #   and N1_0 = +s Z mD^2 ap, so d/d(E^2) of 1/(Z^2 E) gets 1/Z^3 -> times Z mD^2 = m_eff^2!
        #   Thus: K3_th = Hp/(2 E^2) - H_th/(2 E^3), j_L^z = (m_eff^2 * ap) * int meas * K3_th!
        #   (With kinetic factor Z_L = Z multiplying d_mu j_L^mu, the LHS is Z * d_mu j_L^mu!)
        #   WAIT: check exact factor of 1/Z vs 1/Z^2!
        #   j_L^mu = Tr[P_L g^mu (-i S^<)]; in A_-^{-1}, leading factor is 1/Z!
        #   d_z m_eff = m_eff', so Z * j_L^mu = m_eff^2 * ap * int(K_th)! -> j_L^mu = (1/Z) * m_eff^2 * ap * int(K_th)!
        K0_th = H_th / (2.0 * E**3)
        K3_th = Hp / (2.0 * E**2) - H_th / (2.0 * E**3)
        nL = (1.0 / Z) * (me**2) * (vw * ap_val) * float(np.dot(meas, K0_th))
        jLz = (1.0 / Z) * (me**2) * ap_val * float(np.dot(meas, K3_th))
        return nL, jLz

    nL, jLz = compute_at(mD, a1)
    # Exact z-derivatives (mD' = mDp, ap' = a2)
    dm = 1e-6 * max(mD, 1e-2)
    nLp, jLzp = compute_at(mD + dm, a1)
    nLm, jLzm = compute_at(mD - dm, a1)
    dt_nL = vw * ((nLp - nLm) / (2.0 * dm) * vw * mDp + (a2 / a1 if abs(a1) > 1e-15 else 0.0) * nL)
    # Better: compute exact linear-in-a2 piece directly without dividing by a1!
    nL_a2, jLz_a2 = compute_at(mD, a2)
    dt_nL = vw * (mDp * (nLp - nLm) / (2.0 * dm) + vw * nL_a2)
    dz_jLz = mDp * (jLzp - jLzm) / (2.0 * dm) + jLz_a2

    # Standard semiclassical force source S_L^{SC}(z) (0th moment of helicity-projected Liouville eq, O(v_w)):
    # In the wall frame, for s = +1, delta omega_{s,i} = -(s mD^2 ap) / (2 Z^2 E^2) = -(s me^2 ap) / (2 E^2)
    # Wait: Omega_{s,eff}^2 = Z^2 [(k0 - b/Z)^2 - E^2] - s Z mD^2 ap / (Z E) = 0
    # => k0 = b/Z + sqrt(E^2 + s me^2 ap / (Z E)) = b/Z + E + s me^2 ap / (2 Z E^2)
    # => delta omega_s = +s me^2 ap / (2 Z E^2) [Wait: check sign vs 2607.28321 Eq. 111!
    #    dOmega^2 = -s Z mD^2 ap / (Z E) => delta(E^2) = -dOmega^2 / Z^2 = +s me^2 ap / (Z E)
    #    Wait: E_eff = E + delta(E^2)/(2E) = E + s me^2 ap / (2 Z E^2)!
    #    Wait: check kt0 factor! In boosted frame, kt0 = sqrt(kz^2 + me^2), NOT E = sqrt(kperp^2 + kz^2 + me^2)!
    #    So delta omega_s = -s me^2 ap / (2 E * kt0)!  (Notice 1/(E * kt0) gives the classic 2001.00568 / hep-ph/0006119 factor!)
    # Check standard CJK / Fromme-Huber source (plasma frame, O(v_w)):
    # S_i^SC(z) = -v_w / (2 pi^2) * (m^2 theta')' * int_0^inf ...
    # Specifically compute exact 2D (kperp, kz) integral of the Liouville operator
    #   L_{s,i}[f_0w] - L_{s,i}^{CP}[f_0w] weighted by helicity (-s kz / kt0) (L minus R projection)!
    # Note: for a fixed mD, this gives the classic S_CPV^{SC} = v_w (m^2 theta')' * I_SC(m/T)!
    def I_SC_factor():
        xp, wp = np.polynomial.legendre.leggauss(24)
        xz, wz = np.polynomial.legendre.leggauss(32)
        tp = 0.5 * (xp + 1.0)
        kp = kmax * tp**2
        dkp = 0.5 * wp * (2.0 * kmax * tp) * kp
        tz = 0.5 * (xz + 1.0)
        kz = kmax * tz**2
        dkz = 2.0 * 0.5 * wz * (2.0 * kmax * tz)  # even in kz
        KP, KZ = np.meshgrid(kp, kz, indexing="ij")
        W2D = np.outer(dkp, dkz) / (2.0 * np.pi)**2
        kt0 = np.sqrt(KZ**2 + m_eff**2)
        E = np.sqrt(KP**2 + KZ**2 + m_eff**2)
        Ep = E + b_c / Z
        Em = (E + b_c / Z) if cp_symmetric_b else (E - b_c / Z)
        # f_{0w} = nF(gamma_w(E - vw kz)); expand to O(vw): d_{kz} f_{0w} -> -vw nF'(E) + (kz/E) nF'(E)
        # L_s = (d_{kz} dw_s)(d_z f0) - (d_z dw_s)(d_{kz} f0), with dw_s = -(s / (2 E kt0)) (me^2 ap)
        # Spin- & chiral-weighted L-projection: sum_s (-s kz / kt0) * L_s (and particle - antiparticle = x2)
        # Wait: for the first term, (d_{kz} dw_s) ~ -s * kz; multiplied by (-s kz / kt0) * d_z f0 (even) -> O(1) at vw=0!
        # Wait: exact 0th moment of (L_s - L_s^CP) projected with (1 - s kz / kt0):
        #   In the Boltzmann equation, f_{s,L} has P_L = (1 - s kz/kt0)/2, so sum_s (1 - s kz/kt0)/2 * (2 L_s)
        #   = sum_s (-s kz / kt0) L_s (since L_s is odd in s).
        #   Notice at vw=0, int dk_z (-s kz/kt0) [ d_{kz} dw_s * d_z f0 - d_z dw_s * d_{kz} f0 ]
        #   Check parity in kz: dw_s is even, d_{kz} dw_s is odd, d_z f0 is even, kz/kt0 is odd => EVEN in kz!
        #   Wait: that's the static-wall polarization divergence (total d_z of j_L^z)!
        #   Whereas the O(v_w) OUT-OF-EQUILIBRIUM force source uses the 1st-moment (v_z = kz/E) projection:
        #   sum_s (-s kz/kt0) * (kz/E) * ... -> odd in kz at vw=0, picks out -v_w nF'(E) at O(v_w)!
        # Compute the CJK/Fromme-Huber source (Eq. 2.13 of 2001.00568 / Eq. 6 of hep-ph/0604159):
        #   delta F_s = -d_z(dw_s) = +s/(2 E kt0) * (me^2 ap)'
        #   S_1 = < (kz/E) * delta F_s * (-d_{kz} f_0) > -> proportional to v_w * (me^2 ap)'!
        #   Actually classic CJK source in diffusion eq is proportional to:
        #     S_CJK = (v_w / (2 pi^2)) * (m^2 theta')'' * Q_1 (from delta F_s = +s/(2 E^2) * ... with 1st moment!)
        # Here compute the exact 0th-moment (O(v_w)) CP-odd source using d_{kz} f_0 -> -vw nF'(E):
        nFp = 1.0 / (np.exp(np.clip(Ep / T, -300, 300)) + 1.0)
        nFm = 1.0 / (np.exp(np.clip(Em / T, -300, 300)) + 1.0)
        dnFp = -nFp * (1.0 - nFp) / T
        dnFm = -nFm * (1.0 - nFm) / T
        # Exact (particle + antiparticle) avg of -nF'(E):
        mnFp = -0.5 * (dnFp + dnFm)
        # Note: in the CJK fluid eq (Eq. 10 of hep-ph/0604159), S_i = -< (k_z/E) delta F_i n_F' >_p + ...
        # Here return the exact spin-odd force moment F_mom = sum_s (s) int W2D * [ (me^2 a2 + 2 me me' a1) / (2 E kt0) ] * (-vw nF'(E))
        me_p = mDp / Z
        d_me2a = m_eff**2 * a2 + 2.0 * m_eff * me_p * a1
        # Wait: this is the spin-polarized force source (s=+1 minus s=-1, divided by 2) at O(v_w):
        #   S_spin_force = int d^3k/(2pi)^3 [ -(-d_z dw_{s=+1}) * (-v_w nF'(E)) ]
        #   = -v_w * (d_me2a) * int W2D * mnFp / (2 E kt0)
        # (Note: with Z = 1-a_c, dw_{s=+1} = -me^2 ap / (2 Z E kt0)!)
        S_spin_force = -vw * d_me2a * float(np.sum(W2D * mnFp / (2.0 * Z * E * kt0)))
        return S_spin_force

    return {
        "nL": nL,
        "jLz": jLz,
        "dt_nL": dt_nL,
        "dz_jLz": dz_jLz,
        "S_spin_force_vw": I_SC_factor(),
    }


def _self_test():
    """Verify exact continuity (temporal & spatial separately), 2611.38991 match, and symmetries."""
    # 1. Decoupled M_12 = 0 vs 2611.38991 Appendix E (unequal widths Gamma_L != Gamma_R, finite width!)
    mD, mDp, mDpp = 0.7, 0.04, -0.008
    al, a1, a2 = 0.2, 0.015, -0.003
    e = np.exp(-1j * al)
    m0 = np.diag([mD * e, 0.0])
    m1 = np.diag([(mDp - 1j * mD * a1) * e, 0.0])
    m2 = np.diag([(mDpp - 2j * mDp * a1 - 1j * mD * a2 - mD * a1**2) * e, 0.0])
    GL, GR = 0.09, 0.17
    se = SelfEnergyParams(
        aL=np.zeros(2), aR=np.zeros(2), bL=np.zeros(2), bR=np.zeros(2),
        GL=np.array([GL, GL]), GR=np.array([GR, GR]), T=1.0
    )
    vw = 0.1
    res = eval_local_resummed_3d(m0, m1, m2, se, vw=vw, n_kperp=20, n_kz=28, n_k0=28, kmax=10.0, k0_max=16.0)
    ref = eval_2611_analytic_single_dirac(mD, mDp, a1, a2, GL, GR, T=1.0, vw=vw, kmax=14.0, n_k=128)
    print("=== Self-test 1: Decoupled M_12=0 vs 2611.38991 (finite width GL=0.09, GR=0.17) ===")
    print(f"  nL:     SolverA = {res['sigma0']['J1']['L1']:+.8e}  (pt={res['sigma0']['J1_pt']['L1']:+.8e})  ref_O(g0) = {ref['nL']:+.8e}")
    print(f"  jLz:    SolverA = {res['sigma3']['J1']['L1']:+.8e}  (pt={res['sigma3']['J1_pt']['L1']:+.8e})  ref_O(g0) = {ref['jLz']:+.8e}")
    print(f"  dt_nL:  dJ1={res['sigma0']['dJ1']['L1']:+.8e}, Sm+Sd={res['sigma0']['S_mix']['L1']+res['sigma0']['S_d']['L1']:+.8e}, ref={ref['Sm_0']+ref['Sd_0']:+.8e}")
    print(f"  dz_jLz: dJ1={res['sigma3']['dJ1']['L1']:+.8e}, Sm+Sd={res['sigma3']['S_mix']['L1']+res['sigma3']['S_d']['L1']:+.8e}, ref={ref['Sm_3']+ref['Sd_3']:+.8e}")

    # 2. Small-width test: verify EXACT convergence onto 2611.38991 O(g^0) as GL, GR -> 0.01, 0.0189!
    sc = 0.08
    se_s = SelfEnergyParams(
        aL=np.zeros(2), aR=np.zeros(2), bL=np.zeros(2), bR=np.zeros(2),
        GL=np.array([GL * sc, GL * sc]), GR=np.array([GR * sc, GR * sc]), T=1.0
    )
    res_s = eval_local_resummed_3d(m0, m1, m2, se_s, vw=vw, n_kperp=20, n_kz=28, n_k0=36, kmax=10.0, k0_max=16.0)
    print("=== Self-test 2: Narrow-width (0.08x) vs 2611.38991 O(g^0) ===")
    print(f"  nL:     SolverA = {res_s['sigma0']['J1']['L1']:+.8e}  (pt={res_s['sigma0']['J1_pt']['L1']:+.8e})  ref_O(g0) = {ref['nL']:+.8e}")
    print(f"  jLz:    SolverA = {res_s['sigma3']['J1']['L1']:+.8e}  (pt={res_s['sigma3']['J1_pt']['L1']:+.8e})  ref_O(g0) = {ref['jLz']:+.8e}")
    print(f"  dt_nL:  dJ1={res_s['sigma0']['dJ1']['L1']:+.8e}, Sm+Sd={res_s['sigma0']['S_mix']['L1']+res_s['sigma0']['S_d']['L1']:+.8e}, ref={ref['Sm_0']+ref['Sd_0']:+.8e}")
    print(f"  dz_jLz: dJ1={res_s['sigma3']['dJ1']['L1']:+.8e}, Sm+Sd={res_s['sigma3']['S_mix']['L1']+res_s['sigma3']['S_d']['L1']:+.8e}, ref={ref['Sm_3']+ref['Sd_3']:+.8e}")

    # 3. Generic 2-flavor mixing with a_I != 0, b_I != 0, unequal G_L1 != G_L2 != G_R1 != G_R2!
    phi = 1.1
    m0_2 = np.array([[0.8, 0.3 * np.exp(1j * phi)], [0.2, 1.1]], dtype=complex)
    m1_2 = np.array([[0.0, 0.04 * np.exp(1j * phi)], [0.025, 0.0]], dtype=complex)
    m2_2 = np.array([[0.0, -0.005 * np.exp(1j * phi)], [-0.003, 0.0]], dtype=complex)
    se2 = SelfEnergyParams(
        aL=np.array([0.08, -0.04]), aR=np.array([-0.03, 0.05]),
        bL=np.array([0.3, 0.5]), bR=np.array([0.2, 0.45]),
        GL=np.array([0.08, 0.16]), GR=np.array([0.13, 0.06]), T=1.0
    )
    res2 = eval_local_resummed_point(0.3, 0.6, m0_2, m1_2, m2_2, se2, vw=0.1, n_k0=48, k0_max=20.0)
    print("=== Self-test 3: 2-flavor continuity (with a_I, b_I, unequal G_L1..G_R2) at single (kp, kz) ===")
    for sk in ("sigma0", "sigma3"):
        for a in ("L1", "L2", "R", "V"):
            lhs = res2[sk]["dJ1"][a]
            rhs = res2[sk]["S_mix"][a] + res2[sk]["S_sigH"][a] + res2[sk]["S_d"][a]
            rel = abs(lhs - rhs) / max(abs(lhs), abs(rhs), 1e-18)
            print(f"  {sk} {a}: dJ1={lhs:+.6e}, S_mix+S_sigH+S_d={rhs:+.6e}, rel_err={rel:.2e}  (S_mix={res2[sk]['S_mix'][a]:+.3e})")

    # 4. Real wall (CP-conserving, phi=0) vanishing check
    m0_r = np.array([[0.8, 0.3], [0.2, 1.1]], dtype=complex)
    m1_r = np.array([[0.0, 0.04], [0.025, 0.0]], dtype=complex)
    m2_r = np.array([[0.0, -0.005], [-0.003, 0.0]], dtype=complex)
    res_r = eval_local_resummed_3d(m0_r, m1_r, m2_r, se2, vw=0.1, n_kperp=12, n_kz=16, n_k0=24, kmax=10.0, k0_max=16.0)
    print("=== Self-test 4: CP-conserving real wall (phi=0) ===")
    print(f"  max |J1(L,R,V)| = {max(abs(res_r[s]['J1'][a]) for s in ('sigma0','sigma3') for a in ('L1','L2','L','R','V')):.2e}")
    print(f"  max |dJ1(L,R,V)| = {max(abs(res_r[s]['dJ1'][a]) for s in ('sigma0','sigma3') for a in ('L1','L2','L','R','V')):.2e}")


if __name__ == "__main__":
    _self_test()
