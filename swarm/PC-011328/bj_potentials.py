"""Partial-wave fluctuation operators for the 3D SU(2)-Higgs sphaleron.

Implements the symmetric partial-wave potentials V_{ij}(r), masses m_i, and
orbital angular momenta l_i in background Feynman-R_xi (xi_gf = 1) gauge,
following Baacke & Junker, Phys. Rev. D 49, 2055 (1994) [hep-ph/9308310],
Appendix A, generalized to an arbitrary gauge-invariant scalar potential
V(rho) with rho = Phi^dagger Phi normalized so that the broken vacuum sits at
rho = 1 and m_W = 1.

For the tree-level potential V(rho) = (xi^2 / 2) (rho - 1)^2, this reduces
exactly to Baacke & Junker [hep-ph/9308310], where xi = m_H / m_W = sqrt(8 x).

For the 3D EFT (no temporal gauge field A_0), the Faddeev-Popov sector enters
with weight -2 in 2 * ln(kappa) (instead of 1 - 2 = -1 as in the 4D static
limit of Baacke & Junker).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Tuple
import numpy as np


@dataclass(frozen=True)
class ScalarPotential:
    """Gauge-invariant scalar potential V(rho), rho = Phi^dagger Phi.

    Units: m_W = 1, vacuum at rho = 1 with V'(1) = 0 and V(1) = 0.
    The 3D action density is:
        L_E = (1/4) F_{ij}^2 + 2 |D_i Phi|^2 + V(Phi^dagger Phi).
    """

    name: str
    m_H_sq: float
    V: Callable[[np.ndarray], np.ndarray]
    dV: Callable[[np.ndarray], np.ndarray]
    d2V: Callable[[np.ndarray], np.ndarray]


def tree_potential(xi: float) -> ScalarPotential:
    """Classical tree-level potential V(rho) = 0.5 * xi^2 * (rho - 1)^2."""
    xi2 = xi * xi
    return ScalarPotential(
        name=f"tree(xi={xi:.6g})",
        m_H_sq=xi2,
        V=lambda rho: 0.5 * xi2 * (rho - 1.0) ** 2,
        dV=lambda rho: xi2 * (rho - 1.0),
        d2V=lambda rho: np.full_like(np.asarray(rho, dtype=float), xi2),
    )


def radiative_v3(x: float, y: float, q: float = 1.0 / (4.0 * np.sqrt(2.0) * np.pi)) -> float:
    """Broken-phase minimum v_3(x, y) of V_3(v) = y v^2 - q v^3 + x v^4."""
    disc = 9.0 * q * q - 32.0 * x * y
    if disc <= 0.0:
        raise ValueError(f"No broken-phase minimum for x={x}, y={y}, q={q} (disc={disc})")
    return (3.0 * q + np.sqrt(disc)) / (8.0 * x)


def radiative_potential(
    x: float, y: float, q: float = 1.0 / (4.0 * np.sqrt(2.0) * np.pi)
) -> Tuple[ScalarPotential, float]:
    """Leading-order radiative 3D EFT potential in m_W = 1 units.

    From S_3D = int d^3x_3 [ (1/4) F^2 + |D phi|^2 + y phi^2 - q phi^3 + x phi^4 ]
    with phi = g_3 v_3 Phi, m_W = g_3^2 v_3 / sqrt(2), x_3 = r / m_W:
        V(rho) = (4 y / v_3^2) rho - (4 q / v_3) rho^(3/2) + 4 x rho^2 + const,
    with V(1) = 0 and V'(1) = 0.
    Returns (ScalarPotential, v_3).
    """
    v3 = radiative_v3(x, y, q)
    c1 = 4.0 * y / (v3 * v3)
    c32 = -4.0 * q / v3
    c2 = 4.0 * x
    v_vac = c1 + c32 + c2
    # V'(1) = c1 + 1.5*c32 + 2*c2 should be 0
    m_H_sq = 0.75 * c32 + 2.0 * c2
    if m_H_sq <= 0.0:
        raise ValueError(f"Tachyonic vacuum Higgs mass m_H^2={m_H_sq} for x={x}, y={y}")

    def V_fn(rho):
        r = np.maximum(np.asarray(rho, dtype=float), 0.0)
        return c1 * r + c32 * r * np.sqrt(r) + c2 * r * r - v_vac

    def dV_fn(rho):
        r = np.maximum(np.asarray(rho, dtype=float), 0.0)
        return c1 + 1.5 * c32 * np.sqrt(r) + 2.0 * c2 * r

    def d2V_fn(rho):
        r = np.maximum(np.asarray(rho, dtype=float), 0.0)
        # Note: always multiplied by rho = H_0^2 in the fluctuation operator,
        # so handle r = 0 cleanly by returning 0 for the singular piece only
        # via a safe helper; here return finite array where r > 0.
        out = np.full_like(r, 2.0 * c2)
        mask = r > 0.0
        out[mask] += 0.75 * c32 / np.sqrt(r[mask])
        return out

    pot = ScalarPotential(
        name=f"rad(x={x:.6g},y={y:.6g},q={q:.6g})",
        m_H_sq=m_H_sq,
        V=V_fn,
        dV=dV_fn,
        d2V=d2V_fn,
    )
    return pot, v3


def scalar_fluct_potentials(H0: float, pot: ScalarPotential) -> Tuple[float, float]:
    """Return (delta_V_goldstone, delta_V_higgs) for general V(rho).

    At rho = H0^2:
      - Goldstone: m_G^2 = 1, delta_V_G = 0.5 * V'(H0^2).
        For tree potential: 0.5 * xi^2 * (H0^2 - 1).
      - Higgs:     m_H^2 = V''(1), delta_V_H = 0.5 * V'(H0^2) + H0^2 * V''(H0^2) - V''(1).
        For tree potential: 1.5 * xi^2 * (H0^2 - 1).
    """
    rho = H0 * H0
    dV = float(pot.dV(rho))
    if rho > 0.0:
        rho_d2V = rho * float(pot.d2V(rho))
    else:
        rho_d2V = 0.0
    dV_G = 0.5 * dV
    dV_H = 0.5 * dV + rho_d2V - pot.m_H_sq
    return dV_G, dV_H


def channel_specs(sector: str, K: int, m_H: float) -> Tuple[np.ndarray, np.ndarray]:
    """Return (masses, orbital_l) arrays for sector in {'M', 'E', 'FP'} and K >= 0."""
    if K == 0:
        if sector == "M":
            return np.array([1.0, 1.0, 1.0]), np.array([2, 0, 1], dtype=int)
        if sector == "E":
            return np.array([1.0, m_H]), np.array([1, 0], dtype=int)
        if sector == "FP":
            return np.array([1.0]), np.array([1], dtype=int)
    elif K == 1:
        if sector == "M":
            return np.array([1.0, 1.0, 1.0, 1.0, 1.0, 1.0]), np.array([1, 1, 3, 1, 2, 0], dtype=int)
        if sector == "E":
            return np.array([1.0, 1.0, 1.0, 1.0, m_H]), np.array([2, 0, 2, 1, 1], dtype=int)
        if sector == "FP":
            return np.array([1.0, 1.0, 1.0]), np.array([2, 0, 1], dtype=int)
    else:
        if sector == "M":
            return (
                np.array([1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]),
                np.array([K + 2, K, K, K - 2, K, K + 1, K - 1], dtype=int),
            )
        if sector == "E":
            return (
                np.array([1.0, 1.0, 1.0, 1.0, 1.0, m_H]),
                np.array([K + 1, K - 1, K + 1, K - 1, K, K], dtype=int),
            )
        if sector == "FP":
            return np.array([1.0, 1.0, 1.0]), np.array([K + 1, K - 1, K], dtype=int)
    raise ValueError(f"Unknown sector={sector}, K={K}")


def potential_matrix(
    sector: str,
    K: int,
    r: float,
    f: float,
    fp: float,
    H: float,
    Hp: float,
    pot: ScalarPotential,
) -> np.ndarray:
    """Return symmetric N x N potential matrix V_{ij}(r) in channel (sector, K).

    Matches Baacke & Junker [hep-ph/9308310] Appendix A for tree_potential(xi).
    """
    dVG, dVH = scalar_fluct_potentials(H, pot)
    H2m1 = H * H - 1.0
    fm1 = f - 1.0
    fp1 = f + 1.0
    r2 = r * r
    inv_r = 1.0 / r
    inv_r2 = 1.0 / r2

    if K == 0:
        if sector == "M":
            V = np.zeros((3, 3), dtype=float)
            V[0, 0] = H2m1 - (8.0 * r * fp - fm1 * (7.0 * f + 15.0)) / (3.0 * r2)
            V[1, 1] = H2m1 + 8.0 * (r * fp + fm1 * f) / (3.0 * r2)
            V[2, 2] = dVG + H2m1 + fm1 * (f + 3.0) / (2.0 * r2)
            V[0, 1] = -np.sqrt(2.0) * (2.0 * r * fp - fm1 * (f + 3.0)) / (3.0 * r2)
            V[0, 2] = np.sqrt(2.0 / 3.0) * (fm1 * H - 2.0 * r * Hp) * inv_r
            V[1, 2] = 2.0 * (fm1 * H + r * Hp) / (np.sqrt(3.0) * r)
            V[1, 0], V[2, 0], V[2, 1] = V[0, 1], V[0, 2], V[1, 2]
            return V
        if sector == "E":
            V = np.zeros((2, 2), dtype=float)
            V[0, 0] = H2m1 + 3.0 * (f * f - 1.0) * inv_r2
            V[1, 1] = dVH + 0.5 * fm1 * fm1 * inv_r2
            V[0, 1] = -np.sqrt(2.0) * fm1 * H * inv_r
            V[1, 0] = V[0, 1]
            return V
        if sector == "FP":
            return np.array([[H2m1 + 2.0 * (f * f - 1.0) * inv_r2]], dtype=float)

    elif K == 1:
        if sector == "M":
            V = np.zeros((6, 6), dtype=float)
            V[0, 0] = H2m1 + 12.0 * fp / (5.0 * r) + fm1 * (65.0 * f + 61.0) / (30.0 * r2)
            V[1, 1] = H2m1 + 4.0 * fm1 * fm1 / (3.0 * r2)
            V[2, 2] = H2m1 - 12.0 * fp / (5.0 * r) + fm1 * (10.0 * f + 34.0) / (5.0 * r2)
            V[3, 3] = H2m1 + fm1 * (5.0 * f + 1.0) / (2.0 * r2)
            V[4, 4] = dVG + H2m1 + fm1 * (f + 5.0) / (2.0 * r2)
            V[5, 5] = dVG + H2m1 + fm1 * fm1 / (2.0 * r2)

            V[0, 1] = 2.0 * fm1 * fm1 / (3.0 * np.sqrt(5.0) * r2)
            V[0, 2] = (fm1 * (5.0 * f + 7.0) - 6.0 * r * fp) / (5.0 * np.sqrt(6.0) * r2)
            V[0, 3] = -(fm1 * (3.0 * f - 1.0) + 4.0 * r * fp) / (2.0 * np.sqrt(15.0) * r2)
            V[0, 4] = -(3.0 * fm1 * H + 4.0 * r * Hp) / (np.sqrt(10.0) * r)
            V[0, 5] = 0.0

            V[1, 2] = -np.sqrt(2.0 / 15.0) * fm1 * fm1 * inv_r2
            V[1, 3] = 4.0 * (fm1 - r * fp) / (np.sqrt(3.0) * r2)
            V[1, 4] = 0.0
            V[1, 5] = 2.0 * Hp

            V[2, 3] = -(fm1 * (f + 3.0) - 2.0 * r * fp) / (np.sqrt(10.0) * r2)
            V[2, 4] = -np.sqrt(3.0 / 5.0) * (fm1 * H - 2.0 * r * Hp) * inv_r
            V[2, 5] = 0.0

            V[3, 4] = fm1 * H / (np.sqrt(6.0) * r)
            V[3, 5] = -2.0 * fm1 * H / (np.sqrt(3.0) * r)
            V[4, 5] = 0.0
            return V + np.triu(V, 1).T

        if sector == "E":
            V = np.zeros((5, 5), dtype=float)
            V[0, 0] = H2m1 - 4.0 * fp / (3.0 * r) + fm1 * (9.0 * f + 13.0) / (6.0 * r2)
            V[1, 1] = H2m1 + 4.0 * fp / (3.0 * r) + fm1 * (6.0 * f - 2.0) / (3.0 * r2)
            V[2, 2] = H2m1 + fm1 * (5.0 * f + 9.0) / (2.0 * r2)
            V[3, 3] = dVG + H2m1 + fm1 * fp1 / (2.0 * r2)
            V[4, 4] = dVH + fm1 * fm1 / (2.0 * r2)

            V[0, 1] = -(2.0 * r * fp - fm1 * (3.0 * f + 1.0)) / (3.0 * np.sqrt(2.0) * r2)
            V[0, 2] = (4.0 * r * fp + fm1 * (f - 3.0)) / (2.0 * np.sqrt(3.0) * r2)
            V[0, 3] = -(4.0 * r * Hp - fm1 * H) / (np.sqrt(6.0) * r)
            V[0, 4] = -fm1 * H / (np.sqrt(3.0) * r)

            V[1, 2] = -(2.0 * r * fp - fm1 * (f + 3.0)) / (np.sqrt(6.0) * r2)
            V[1, 3] = (2.0 * r * Hp + fm1 * H) / (np.sqrt(3.0) * r)
            V[1, 4] = -np.sqrt(2.0 / 3.0) * fm1 * H * inv_r

            V[2, 3] = -fm1 * H / (np.sqrt(2.0) * r)
            V[2, 4] = -fm1 * H * inv_r
            V[3, 4] = np.sqrt(2.0) * fm1 * inv_r2
            return V + np.triu(V, 1).T

        if sector == "FP":
            V = np.zeros((3, 3), dtype=float)
            V[0, 0] = H2m1 + fm1 * (5.0 * f + 13.0) / (3.0 * r2)
            V[1, 1] = H2m1 + 4.0 * fm1 * fm1 / (3.0 * r2)
            V[2, 2] = H2m1 + fm1 * fp1 * inv_r2
            V[0, 1] = -np.sqrt(2.0) * fm1 * fm1 / (3.0 * r2)
            V[1, 0] = V[0, 1]
            return V

    else:
        Kf = float(K)
        if sector == "M":
            V = np.zeros((7, 7), dtype=float)
            V[0, 0] = (
                H2m1
                - 4.0 * fp * (Kf + 2.0) / (r * (2.0 * Kf + 3.0))
                + fm1 * (4.0 * Kf * Kf + 3.0 * (f + 5.0) * Kf + 7.0 * f + 15.0) / (r2 * (2.0 * Kf + 3.0))
            )
            V[1, 1] = (
                H2m1
                + 4.0 * fp * (Kf - 1.0) / (r * (2.0 * Kf - 1.0))
                - fm1
                * (
                    8.0 * Kf**4
                    - 6.0 * (f - 1.0) * Kf**3
                    + (5.0 * f - 7.0) * Kf**2
                    - 4.0 * Kf
                    - 3.0 * f
                    + 1.0
                )
                / (r2 * Kf * (4.0 * Kf * Kf - 1.0))
            )
            V[2, 2] = (
                H2m1
                + 4.0 * fp * (Kf + 2.0) / (r * (2.0 * Kf + 3.0))
                + fm1
                * (
                    8.0 * Kf**4
                    + 2.0 * (3.0 * f + 13.0) * Kf**3
                    + 23.0 * (f + 1.0) * Kf**2
                    + 4.0 * (7.0 * f + 1.0) * Kf
                    + 8.0 * f
                )
                / (r2 * (2.0 * Kf + 3.0) * (2.0 * Kf + 1.0) * (Kf + 1.0))
            )
            V[3, 3] = (
                H2m1
                - 4.0 * fp * (Kf - 1.0) / (r * (2.0 * Kf - 1.0))
                - fm1 * (4.0 * Kf * Kf - (3.0 * f + 7.0) * Kf + 4.0 * (f + 1.0)) / (r2 * (2.0 * Kf - 1.0))
            )
            V[4, 4] = H2m1 + fm1 * ((f + 1.0) * Kf * (Kf + 1.0) + 3.0 * f - 1.0) / (r2 * Kf * (Kf + 1.0))
            V[5, 5] = dVG + H2m1 + fm1 * (2.0 * Kf + f + 3.0) / (2.0 * r2)
            V[6, 6] = dVG + H2m1 - fm1 * (2.0 * Kf - f - 1.0) / (2.0 * r2)

            V[0, 1] = -np.sqrt((Kf + 1.0) * (Kf + 2.0) * (2.0 * Kf - 1.0) / (2.0 * Kf + 3.0)) * (
                fm1 * fm1 / (r2 * (2.0 * Kf + 1.0))
            )
            V[0, 2] = -np.sqrt((Kf + 2.0) / (Kf + 1.0)) * (
                2.0 * fp / (r * (2.0 * Kf + 3.0))
                - fm1 * (4.0 * (f + 1.0) * Kf + f + 3.0) / (r2 * (2.0 * Kf + 3.0) * (2.0 * Kf + 1.0))
            )
            V[0, 3] = 0.0
            V[0, 4] = -np.sqrt((Kf + 2.0) / ((2.0 * Kf + 1.0) * (2.0 * Kf + 3.0) * (Kf + 1.0))) * (
                2.0 * fp * Kf * inv_r - fm1 * (2.0 * (f + 1.0) * Kf - f + 1.0) * inv_r2
            )
            V[0, 5] = -np.sqrt((Kf + 2.0) / (2.0 * Kf + 3.0)) * (2.0 * r * Hp - fm1 * H) * inv_r
            V[0, 6] = 0.0

            V[1, 2] = 2.0 * fm1 * fm1 / (np.sqrt((2.0 * Kf + 3.0) * (2.0 * Kf - 1.0)) * r2 * (2.0 * Kf + 1.0))
            V[1, 3] = np.sqrt((Kf - 1.0) / Kf) * (
                2.0 * fp / (r * (2.0 * Kf - 1.0))
                - fm1 * (4.0 * (f + 1.0) * Kf + 3.0 * f + 1.0) / (r2 * (4.0 * Kf * Kf - 1.0))
            )
            # NOTE: fixes printed typo in hep-ph/9308310 App. A Eq. V^M_{25}, where
            # 2*fp*(K+1)/(r*K) must be 2*fp*(K+1)/r (exact tr(V_fp^2)=32 & K-indep spectrum).
            V[1, 4] = (
                1.0
                / np.sqrt(4.0 * Kf * Kf - 1.0)
                * (
                    2.0 * fp * (Kf + 1.0) * inv_r
                    + fm1 * (2.0 * (f - 1.0) * Kf * Kf + (f - 3.0) * Kf - 3.0 * f + 1.0) / (r2 * Kf)
                )
            )
            V[1, 5] = 0.0
            V[1, 6] = -(2.0 * r * Hp * Kf + fm1 * H * (Kf - 1.0)) / (np.sqrt(Kf * (2.0 * Kf - 1.0)) * r)

            V[2, 3] = -np.sqrt(Kf * (Kf - 1.0) * (2.0 * Kf + 3.0) / (2.0 * Kf - 1.0)) * (
                fm1 * fm1 / (r2 * (2.0 * Kf + 1.0))
            )
            V[2, 4] = (
                1.0
                / np.sqrt((2.0 * Kf + 1.0) * (2.0 * Kf + 3.0))
                * (
                    2.0 * fp * Kf * inv_r
                    + fm1 * (2.0 * (f - 1.0) * Kf * Kf + (3.0 * f - 1.0) * Kf - 2.0 * f + 2.0) / (r2 * (Kf + 1.0))
                )
            )
            V[2, 5] = (2.0 * r * Hp * (Kf + 1.0) + fm1 * H * (Kf + 2.0)) / (
                np.sqrt((Kf + 1.0) * (2.0 * Kf + 3.0)) * r
            )
            V[2, 6] = 0.0

            # NOTE: fixes 2nd printed typo in hep-ph/9308310 App. A Eq. V^M_{45}, where
            # (f+1)*K + 3*f + 1 must be 2*(f+1)*K + 3*f + 1 (exact Vf2M={-1,1,2,2,3}, LM_shift, & a_2).
            V[3, 4] = -np.sqrt((Kf - 1.0) / (Kf * (4.0 * Kf * Kf - 1.0))) * (
                2.0 * fp * (Kf + 1.0) * inv_r - fm1 * (2.0 * (f + 1.0) * Kf + 3.0 * f + 1.0) * inv_r2
            )
            V[3, 5] = 0.0
            V[3, 6] = np.sqrt((Kf - 1.0) / (2.0 * Kf - 1.0)) * (2.0 * r * Hp - fm1 * H) * inv_r

            V[4, 5] = Kf * fm1 * H / (np.sqrt((Kf + 1.0) * (2.0 * Kf + 1.0)) * r)
            V[4, 6] = -(Kf + 1.0) * fm1 * H / (np.sqrt(Kf * (2.0 * Kf + 1.0)) * r)
            V[5, 6] = 0.0
            return V + np.triu(V, 1).T

        if sector == "E":
            V = np.zeros((6, 6), dtype=float)
            V[0, 0] = (
                H2m1
                - 4.0 * fp / (r * (2.0 * Kf + 1.0))
                + fm1 * (2.0 * (f + 1.0) * Kf * Kf + (3.0 * f + 7.0) * Kf + 4.0 * f + 4.0)
                / (r2 * (2.0 * Kf + 1.0) * (Kf + 1.0))
            )
            V[1, 1] = (
                H2m1
                + 4.0 * fp / (r * (2.0 * Kf + 1.0))
                + fm1 * (2.0 * (f + 1.0) * Kf * Kf + (f - 3.0) * Kf + 3.0 * f - 1.0)
                / (r2 * Kf * (2.0 * Kf + 1.0))
            )
            V[2, 2] = H2m1 + fm1 * (
                4.0 * Kf**3 + (3.0 * f + 11.0) * Kf * Kf + 9.0 * (f + 1.0) * Kf + 3.0 * f + 3.0
            ) / (r2 * (2.0 * Kf + 1.0) * (Kf + 1.0))
            V[3, 3] = H2m1 - fm1 * (4.0 * Kf**3 - (3.0 * f - 1.0) * (Kf * Kf - Kf - 1.0)) / (
                r2 * Kf * (2.0 * Kf + 1.0)
            )
            V[4, 4] = dVG + H2m1 + 0.5 * (f * f - 1.0) * inv_r2
            V[5, 5] = dVH + 0.5 * fm1 * fm1 * inv_r2

            V[0, 1] = -(2.0 * r * fp - fm1 * (3.0 * f + 1.0)) / (
                np.sqrt(Kf * (Kf + 1.0)) * r2 * (2.0 * Kf + 1.0)
            )
            V[0, 2] = -(np.sqrt(Kf * (Kf + 2.0)) / (2.0 * Kf + 1.0)) * (
                2.0 * fp * inv_r + fm1 * (2.0 * (f - 1.0) * Kf - f - 1.0) / (r2 * (Kf + 1.0))
            )
            V[0, 3] = np.sqrt((Kf - 1.0) / Kf) / (r2 * (2.0 * Kf + 1.0)) * (
                2.0 * r * fp * (Kf + 1.0) - fm1 * (2.0 * (f + 1.0) * Kf + (3.0 * f + 1.0))
            )
            V[0, 4] = -(2.0 * r * Hp * (Kf + 1.0) - fm1 * H) / (np.sqrt((Kf + 1.0) * (2.0 * Kf + 1.0)) * r)
            V[0, 5] = -np.sqrt(Kf / (2.0 * Kf + 1.0)) * fm1 * H * inv_r

            V[1, 2] = np.sqrt((Kf + 2.0) / (Kf + 1.0)) / (r2 * (2.0 * Kf + 1.0)) * (
                2.0 * r * fp * Kf - fm1 * (2.0 * (f + 1.0) * Kf - f + 1.0)
            )
            V[1, 3] = -np.sqrt(Kf * Kf - 1.0) / (Kf * (2.0 * Kf + 1.0) * r2) * (
                2.0 * r * fp * Kf + fm1 * (2.0 * (f - 1.0) * Kf + 3.0 * f - 1.0)
            )
            V[1, 4] = (2.0 * r * Hp * Kf + fm1 * H) / (np.sqrt(Kf * (2.0 * Kf + 1.0)) * r)
            V[1, 5] = -np.sqrt((Kf + 1.0) / (2.0 * Kf + 1.0)) * fm1 * H * inv_r

            V[2, 3] = -np.sqrt((Kf - 1.0) * (Kf + 2.0)) * fm1 * fm1 / ((2.0 * Kf + 1.0) * r2)
            V[2, 4] = np.sqrt(Kf * (Kf + 2.0) / ((Kf + 1.0) * (2.0 * Kf + 1.0))) * fm1 * H * inv_r
            V[2, 5] = np.sqrt((Kf + 2.0) / (2.0 * Kf + 1.0)) * fm1 * H * inv_r

            V[3, 4] = -np.sqrt((Kf * Kf - 1.0) / (Kf * (2.0 * Kf + 1.0))) * fm1 * H * inv_r
            V[3, 5] = np.sqrt((Kf - 1.0) / (2.0 * Kf + 1.0)) * fm1 * H * inv_r
            V[4, 5] = np.sqrt(Kf * (Kf + 1.0)) * fm1 * inv_r2
            return V + np.triu(V, 1).T

        if sector == "FP":
            V = np.zeros((3, 3), dtype=float)
            V[0, 0] = H2m1 + fm1 * (4.0 * Kf * Kf + (3.0 * f + 7.0) * Kf + 2.0 * f + 2.0) / (
                (2.0 * Kf + 1.0) * r2
            )
            V[1, 1] = H2m1 - fm1 * (4.0 * Kf * Kf - (3.0 * f - 1.0) * Kf - f - 1.0) / (
                (2.0 * Kf + 1.0) * r2
            )
            V[2, 2] = H2m1 + (f * f - 1.0) * inv_r2
            V[0, 1] = -np.sqrt(Kf * (Kf + 1.0)) * fm1 * fm1 / ((2.0 * Kf + 1.0) * r2)
            V[1, 0] = V[0, 1]
            return V

    raise ValueError(f"Unknown sector={sector}, K={K}")
