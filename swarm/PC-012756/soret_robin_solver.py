"""Exact 1D steady-state and independent transient PDE solvers for coupled
Fick + Soret hydrogen-isotope permeation with nonlinear Sieverts/recombination
Robin boundary conditions.

All SI molar units are in moles of atomic species (H, D, or T):
  - C: mol (atoms) m^-3
  - J: mol (atoms) m^-2 s^-1
  - D: m^2 s^-1
  - S (K_S): mol (atoms) m^-3 Pa^-1/2
  - P = D * S: mol (atoms) m^-1 s^-1 Pa^-1/2
  - k_d: mol (atoms) m^-2 s^-1 Pa^-1
  - k_r: mol^-1 m^4 s^-1
  - Q*: J mol^-1  (sign convention of Long et al. 2025/2026 & FESTIM:
                   Q* > 0 gives a hot-to-cold thermal contribution)

References and scope of the numerical inputs are given in solution.md:
  - HTM steel_316L.py (IAEA-NDS/h-transport-materials, 6cc3b71)
  - C. S. Kim, ANL-75-55 (1975), Eq. (30), p. 18 (solid 316L k(T))
  - T. Tijssen, Fusion Eng. Des. 220, 115351 (2025) [UKAEA-CCFE-CP2516]
  - D. J. Long et al., arXiv:2508.05327 (2025) / PRL 2026 & arXiv:2603.20049
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from typing import Callable, Optional

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import expi

R_GAS = 8.31446261815324  # J mol^-1 K^-1 (exact SI 2019)

# C. S. Kim, ANL-75-55 (1975), Eq. (30), p. 18:
# k = 9.248e-2 + 1.571e-4 * T  [W cm^-1 K^-1] = 9.248 + 0.01571 * T [W m^-1 K^-1]
K316L_A = 9.248  # W m^-1 K^-1
K316L_B = 1.571e-2  # W m^-1 K^-2

# Steel 316L density and molar mass from HTM steel_316L.py
STEEL_316L_MOLAR_VOL_DENS = (8.0 / 56.52) * 1.0e6  # mol metal m^-3 (~1.4154e5)


@lru_cache(maxsize=8)
def _unit_rule(n: int) -> tuple[np.ndarray, np.ndarray]:
    """Reuse the same Gauss-Legendre rule for all evaluations in an inversion."""
    nodes, weights = np.polynomial.legendre.leggauss(n)
    s, w = (nodes + 1.0) / 2.0, weights / 2.0
    s.setflags(write=False)
    w.setflags(write=False)
    return s, w


@dataclass(frozen=True)
class BulkParams:
    name: str
    isotope_source: str
    D0: float  # m^2 s^-1
    ED: float  # J mol^-1
    S0: float  # mol m^-3 Pa^-1/2
    ES: float  # J mol^-1
    T_range_K: tuple[float, float]
    P0_reported: Optional[float] = None  # mol m^-1 s^-1 Pa^-1/2 (for consistency check)
    EP_reported: Optional[float] = None  # J mol^-1
    note: str = ""

    @property
    def P0(self) -> float:
        return self.D0 * self.S0

    @property
    def EP(self) -> float:
        return self.ED + self.ES

    def D(self, T: np.ndarray | float) -> np.ndarray | float:
        return self.D0 * np.exp(-self.ED / (R_GAS * T))

    def S(self, T: np.ndarray | float) -> np.ndarray | float:
        return self.S0 * np.exp(-self.ES / (R_GAS * T))

    def P(self, T: np.ndarray | float) -> np.ndarray | float:
        return self.P0 * np.exp(-self.EP / (R_GAS * T))

    def scaled_to_D(self, mode: str = "classical") -> "BulkParams":
        """Scale H or T bulk parameters to D.

        mode:
          - 'none': return unchanged
          - 'classical': D0 *= sqrt(m_src / m_D), S unchanged
        """
        if mode == "none" or self.isotope_source.upper() == "D":
            return self
        masses = {"H": 1.007825, "D": 2.014102, "T": 3.016049}
        m_src = masses[self.isotope_source.upper()]
        scale_D = np.sqrt(m_src / masses["D"])
        return BulkParams(
            name=f"{self.name}_D_scaled",
            isotope_source="D",
            D0=self.D0 * scale_D,
            ED=self.ED,
            S0=self.S0,
            ES=self.ES,
            T_range_K=self.T_range_K,
            P0_reported=(self.P0_reported * scale_D if self.P0_reported is not None else None),
            EP_reported=self.EP_reported,
            note=f"{self.note} [D0 scaled by sqrt(m_{self.isotope_source}/m_D)={scale_D:.4f}]".strip(),
        )


@dataclass(frozen=True)
class SurfaceParams:
    name: str
    isotope_source: str
    kd0: float  # mol m^-2 s^-1 Pa^-1
    Ekd: float  # J mol^-1
    kr0: float  # mol^-1 m^4 s^-1
    Ekr: float  # J mol^-1
    T_range_K: tuple[float, float]
    note: str = ""

    def kd(self, T: np.ndarray | float) -> np.ndarray | float:
        return self.kd0 * np.exp(-self.Ekd / (R_GAS * T))

    def kr(self, T: np.ndarray | float) -> np.ndarray | float:
        return self.kr0 * np.exp(-self.Ekr / (R_GAS * T))

    def KS_from_rates(self, T: np.ndarray | float) -> np.ndarray | float:
        return np.sqrt(self.kd(T) / self.kr(T))

    @property
    def S0_eff(self) -> float:
        return float(np.sqrt(self.kd0 / self.kr0))

    @property
    def ES_eff(self) -> float:
        return 0.5 * (self.Ekd - self.Ekr)

    def scaled_to_D(self, mode: str = "classical") -> "SurfaceParams":
        """Scale surface rates to D by classical gas-kinetic factor sqrt(m_src/m_D).

        Preserves equilibrium solubility K_S = sqrt(k_d / k_r) identically.
        """
        if mode == "none" or self.isotope_source.upper() == "D":
            return self
        masses = {"H": 1.007825, "D": 2.014102, "T": 3.016049}
        m_src = masses[self.isotope_source.upper()]
        scale = np.sqrt(m_src / masses["D"])
        return SurfaceParams(
            name=f"{self.name}_D_scaled",
            isotope_source="D",
            kd0=self.kd0 * scale,
            Ekd=self.Ekd,
            kr0=self.kr0 * scale,
            Ekr=self.Ekr,
            T_range_K=self.T_range_K,
            note=f"{self.note} [kd0,kr0 scaled by sqrt(m_{self.isotope_source}/m_D)={scale:.4f}]".strip(),
        )

    def matched_to_bulk(self, bulk: BulkParams, keep: str = "kr") -> "SurfaceParams":
        """Return thermodynamically consistent surface kinetics obeying kd/kr = S_bulk^2.

        keep='kr' preserves k_r(T) and sets k_d(T) = k_r(T) * S_bulk(T)^2.
        keep='kd' preserves k_d(T) and sets k_r(T) = k_d(T) / S_bulk(T)^2.
        """
        if keep == "kr":
            return SurfaceParams(
                name=f"{self.name}_matched_to_{bulk.name}_kr",
                isotope_source=bulk.isotope_source,
                kd0=self.kr0 * bulk.S0**2,
                Ekd=self.Ekr + 2.0 * bulk.ES,
                kr0=self.kr0,
                Ekr=self.Ekr,
                T_range_K=self.T_range_K,
                note=f"Matched kd = kr * S_bulk^2 ({bulk.name}); {self.note}",
            )
        if keep == "kd":
            return SurfaceParams(
                name=f"{self.name}_matched_to_{bulk.name}_kd",
                isotope_source=bulk.isotope_source,
                kd0=self.kd0,
                Ekd=self.Ekd,
                kr0=self.kd0 / bulk.S0**2,
                Ekr=self.Ekd - 2.0 * bulk.ES,
                T_range_K=self.T_range_K,
                note=f"Matched kr = kd / S_bulk^2 ({bulk.name}); {self.note}",
            )
        raise ValueError(f"Unknown keep={keep!r}")


def get_htm_bulk_ensemble() -> dict[str, BulkParams]:
    """Return 316L parameter sets from HTM, including compiled and derived inputs."""
    return {
        "houben_2019": BulkParams(
            name="houben_2019",
            isotope_source="D",
            D0=6.0e-7,
            ED=51.0e3,
            # 1 mol m^-3 mbar^-1/2 = 0.1 mol m^-3 Pa^-1/2
            S0=0.1,
            ES=7.0e3,
            T_range_K=(673.15, 773.15),  # D, S range 400-500 C; P range 300-550 C
            P0_reported=8.0e-8,  # 8e-7 mbar^-1/2 = 8e-8 Pa^-1/2
            EP_reported=58.0e3,
            note="HTM D0*S0=6e-8 vs reported P0=8e-8 (ratio 0.75); P measured 300-550 C, D/S 400-500 C.",
        ),
        "reiter_1996": BulkParams(
            name="reiter_1996",
            isotope_source="H",
            D0=3.70e-7,
            ED=51.9e3,
            S0=5.8e-6 * STEEL_316L_MOLAR_VOL_DENS,
            ES=13.1e3,
            T_range_K=(500.0, 1200.0),
            P0_reported=None,
            EP_reported=None,
            note="Reiter compilation avg (10 D papers, 5 S papers); HTM note typo says 'diffusivity' for S.",
        ),
        "forcey_1988": BulkParams(
            name="forcey_1988",
            isotope_source="H",
            D0=3.82e-7,
            ED=45.50e3,
            S0=1.50,
            ES=18.51e3,
            T_range_K=(523.15, 873.15),  # 250-600 C
            P0_reported=1.80e-7,
            EP_reported=64.03e3,
            note="Historical printed S. D0*S0=5.73e-7, about 3.18 times the separately reported permeability prefactor.",
        ),
        "xiukui_1989": BulkParams(
            name="xiukui_1989",
            isotope_source="H",
            D0=4.79e-7,
            ED=51.59e3,
            # P0 = 3.90e-4 mol m^-1 s^-1 MPa^-1/2 = 3.90e-7 Pa^-1/2; S = P/D
            S0=3.90e-7 / 4.79e-7,
            ES=64.06e3 - 51.59e3,
            T_range_K=(473.15, 703.15),  # 200-430 C
            P0_reported=3.90e-7,
            EP_reported=64.06e3,
            note="S derived thermodynamically as P/D from HTM xiukui_permeability & xiukui_diffusivity.",
        ),
    }


def get_htm_surface_ensemble() -> dict[str, SurfaceParams]:
    """Return 316L surface rate sets from Perujo et al. (1996) via HTM steel_316L.py."""
    return {
        "perujo_clean": SurfaceParams(
            name="perujo_clean",
            isotope_source="T",
            kd0=1.6e-3,
            Ekd=48.2e3,
            kr0=6.8e-3,
            Ekr=20.4e3,
            T_range_K=(450.0, 620.0),
            note="HTM esteban_* from perujo_low_1996 (clean, stationary). S0_eff=0.4851, ES_eff=13.90 kJ/mol.",
        ),
        "perujo_oxidised": SurfaceParams(
            name="perujo_oxidised",
            isotope_source="T",
            kd0=1.3e-6,
            Ekd=68.9e3,
            kr0=5.5e-6,
            Ekr=41.2e3,
            T_range_K=(450.0, 620.0),
            note="HTM esteban_* from perujo_low_1996 (oxidised, stationary). S0_eff=0.4862, ES_eff=13.85 kJ/mol.",
        ),
    }


def temp_profile(
    xi: np.ndarray, T0: float, Td: float, thermal_model: str = "linear"
) -> np.ndarray:
    """Exact steady-state 1D temperature profile T(xi) for xi = x/d in [0, 1].

    thermal_model:
      - 'linear': constant thermal conductivity k
      - 'anl75_55': exact solution of d/dx[(k0 + k1 T) dT/dx] = 0 with
                    Kim ANL-75-55 Eq. (30) for solid 316L.
    """
    xi_arr = np.asarray(xi, dtype=float)
    if thermal_model == "linear" or T0 == Td:
        return T0 + (Td - T0) * xi_arr
    if thermal_model == "anl75_55":
        q0 = K316L_A * T0 + 0.5 * K316L_B * T0**2
        qd = K316L_A * Td + 0.5 * K316L_B * Td**2
        q_int = (1.0 - xi_arr) * q0 + xi_arr * qd
        return (-K316L_A + np.sqrt(K316L_A**2 + 2.0 * K316L_B * q_int)) / K316L_B
    raise ValueError(f"Unknown thermal_model={thermal_model!r}")


def bulk_resistance(
    d: float,
    T0: float,
    Td: float,
    bulk: BulkParams,
    Qstar: float | Callable[[np.ndarray], np.ndarray],
    thermal_model: str = "linear",
    n_quad: int = 64,
) -> tuple[float, float, float]:
    """Compute (R_bulk, psi_0, psi_d) using Gauss-Legendre quadrature.

    For constant Q*, psi(T) = -Q* / (R T).
    For callable Q*(T), psi(T) = int_{T_ref}^{T} Q*(T') / (R T'^2) dT' with T_ref = T0.
    Uses dxi = k(T) / (k_bar * (Td - T0)) dT for steady conduction without sources.
    """
    s, w = _unit_rule(n_quad)

    if callable(Qstar):
        if T0 == Td:
            psi0 = 0.0
            psid = 0.0
            Ts = np.full_like(s, T0)
            psis = np.zeros_like(s)
            dxi_ds = np.ones_like(s)
        else:
            Ts = T0 + (Td - T0) * s
            if thermal_model == "linear":
                dxi_ds = np.ones_like(s)
            elif thermal_model == "anl75_55":
                k_bar = K316L_A + 0.5 * K316L_B * (T0 + Td)
                dxi_ds = (K316L_A + K316L_B * Ts) / k_bar
            else:
                raise ValueError(f"Unknown thermal_model={thermal_model!r}")
            # Compute psi(T) accurately via Gauss-Legendre on [T0, T]
            psi0 = 0.0
            # Vectorized sub-quadrature over [0, s_i]
            sub_s = s[:, None] * s[None, :]
            sub_T = T0 + (Td - T0) * sub_s
            sub_Q = Qstar(sub_T)
            psis = np.sum((sub_Q / (R_GAS * sub_T**2)) * (Td - T0) * s[:, None] * w[None, :], axis=1)
            Q_full = Qstar(Ts)
            psid = float(np.sum((Q_full / (R_GAS * Ts**2)) * (Td - T0) * w))
        integrand = np.exp(bulk.ED / (R_GAS * Ts) + psis) / bulk.D0 * dxi_ds
        R_bulk = float(d * np.sum(w * integrand))
        return R_bulk, psi0, psid

    # Constant Q*
    q_val = float(Qstar)
    psi0 = -q_val / (R_GAS * T0)
    psid = -q_val / (R_GAS * Td)
    if T0 == Td:
        return float(d * np.exp((bulk.ED - q_val) / (R_GAS * T0)) / bulk.D0), psi0, psid

    Ts = T0 + (Td - T0) * s
    if thermal_model == "linear":
        dxi_ds = np.ones_like(s)
    elif thermal_model == "anl75_55":
        k_bar = K316L_A + 0.5 * K316L_B * (T0 + Td)
        dxi_ds = (K316L_A + K316L_B * Ts) / k_bar
    else:
        raise ValueError(f"Unknown thermal_model={thermal_model!r}")

    # The unshifted integral is representable in the tabulated Q* and T ranges.
    A = (bulk.ED - q_val) / R_GAS
    R_bulk = float(d / bulk.D0 * np.sum(w * np.exp(A / Ts) * dxi_ds))
    return R_bulk, psi0, psid


def bulk_resistance_exact_ei(
    d: float, T0: float, Td: float, bulk: BulkParams, Qstar: float
) -> float:
    """Exact closed-form bulk resistance for linear T(x) and constant Q* via Ei."""
    if T0 == Td:
        return float(d * np.exp((bulk.ED - Qstar) / (R_GAS * T0)) / bulk.D0)
    A = (bulk.ED - Qstar) / R_GAS
    if abs(A) < 1e-12:
        return float(d / bulk.D0)
    def antideriv(T: float) -> float:
        return float(T * np.exp(A / T) - A * expi(A / T))
    return float(d / (bulk.D0 * (Td - T0)) * (antideriv(Td) - antideriv(T0)))


def solve_steady_state(
    d: float,
    T0: float,
    Td: float,
    p0: float,
    pd: float,
    bulk: BulkParams,
    Qstar: float | Callable[[np.ndarray], np.ndarray],
    surf0: Optional[SurfaceParams] = None,
    surfd: Optional[SurfaceParams] = None,
    thermal_model: str = "linear",
    n_quad: int = 64,
    rtol: float = 1e-14,
) -> dict[str, float]:
    """Solve the exact 1D steady-state Soret + nonlinear Robin permeation BVP.

    If surf0 is None and surfd is None, returns the exact DLR solution.
    If only one is None, treats that face as Sieverts equilibrium (DLR face).
    Scales the flux equation by exp(-max(psi0, psid)).
    """
    R_bulk, psi0, psid = bulk_resistance(d, T0, Td, bulk, Qstar, thermal_model, n_quad)
    # Use the same normalization on all terms in the flux equation.
    psi_shift = max(psi0, psid)
    # Also note for constant Q*, exp(A/Ts - psi_shift) = exp(ED/(R Ts) + psi(Ts) - psi_shift)
    if not callable(Qstar):
        q_val = float(Qstar)
        s, w = _unit_rule(n_quad)
        Ts = T0 + (Td - T0) * s if T0 != Td else np.full_like(s, T0)
        if thermal_model == "linear" or T0 == Td:
            dxi_ds = np.ones_like(s)
        else:
            k_bar = K316L_A + 0.5 * K316L_B * (T0 + Td)
            dxi_ds = (K316L_A + K316L_B * Ts) / k_bar
        R_shifted = float(
            d / bulk.D0 * np.sum(w * np.exp((bulk.ED - q_val) / (R_GAS * Ts) - psi_shift) * dxi_ds)
        )
    else:
        R_shifted = R_bulk * np.exp(-psi_shift)

    ep0 = float(np.exp(psi0 - psi_shift))
    epd = float(np.exp(psid - psi_shift))

    # Equilibrium solubility on each face: use bulk.S(T) in DLR, sqrt(kd/kr) when Robin active
    KS0_eq = float(bulk.S(T0)) if surf0 is None else float(surf0.KS_from_rates(T0))
    KSd_eq = float(bulk.S(Td)) if surfd is None else float(surfd.KS_from_rates(Td))

    if surf0 is None and surfd is None:
        C0 = KS0_eq * np.sqrt(p0)
        Cd = KSd_eq * np.sqrt(pd)
        J = (ep0 * C0 - epd * Cd) / R_shifted
        return {
            "J": float(J),
            "C0": float(C0),
            "Cd": float(Cd),
            "W0": 0.0,
            "Wd": 0.0,
            "R_bulk": float(R_bulk),
            "psi_diff": float(psid - psi0),
            "residual_rel": 0.0,
        }

    kd0_v = float(surf0.kd(T0)) if surf0 is not None else np.inf
    kr0_v = float(surf0.kr(T0)) if surf0 is not None else np.inf
    kdd_v = float(surfd.kd(Td)) if surfd is not None else np.inf
    krd_v = float(surfd.kr(Td)) if surfd is not None else np.inf

    def C0_of_J(J: float) -> float:
        if surf0 is None:
            return KS0_eq * np.sqrt(p0)
        return float(np.sqrt(max((kd0_v * p0 - J) / kr0_v, 0.0)))

    def Cd_of_J(J: float) -> float:
        if surfd is None:
            return KSd_eq * np.sqrt(pd)
        return float(np.sqrt(max((kdd_v * pd + J) / krd_v, 0.0)))

    def g(J: float) -> float:
        return J * R_shifted - ep0 * C0_of_J(J) + epd * Cd_of_J(J)

    # Exact feasibility bounds (use safe finite bound if one face is Dirichlet)
    if surf0 is not None and surfd is not None:
        J_lo = -kdd_v * pd
        J_hi = kd0_v * p0
    else:
        J_dlr_est = (ep0 * KS0_eq * np.sqrt(p0) - epd * KSd_eq * np.sqrt(pd)) / R_shifted
        J_lo = -kdd_v * pd if surfd is not None else min(J_dlr_est - 10.0 * abs(J_dlr_est) - 1e-30, 0.0)
        J_hi = kd0_v * p0 if surf0 is not None else max(J_dlr_est + 10.0 * abs(J_dlr_est) + 1e-30, 0.0)
        while g(J_lo) > 0.0:
            J_lo = 2.0 * J_lo - 1e-30
        while g(J_hi) < 0.0:
            J_hi = 2.0 * J_hi + 1e-30

    if J_lo == J_hi:
        J = J_lo
    else:
        scale_J = max(abs(J_lo), abs(J_hi), 1e-300)
        # The flux can be very small relative to the entry rate for a strong
        # opposing drift. Let the relative tolerance dominate away from zero.
        J = float(brentq(g, J_lo, J_hi, xtol=1e-30 * scale_J, rtol=rtol, maxiter=200))

    C0 = C0_of_J(J)
    Cd = Cd_of_J(J)
    scale_g = max(abs(J * R_shifted), abs(ep0 * C0), abs(epd * Cd), 1e-300)
    res_rel = abs(g(J)) / scale_g

    p_ref = max(p0, pd, 1e-300)
    W0 = (ep0 * KS0_eq / (R_shifted * kd0_v * np.sqrt(p_ref))) if surf0 is not None else 0.0
    Wd = (epd * KSd_eq / (R_shifted * kdd_v * np.sqrt(p_ref))) if surfd is not None else 0.0

    return {
        "J": float(J),
        "C0": float(C0),
        "Cd": float(Cd),
        "W0": float(W0),
        "Wd": float(Wd),
        "R_bulk": float(R_bulk),
        "psi_diff": float(psid - psi0),
        "residual_rel": float(res_rel),
    }


def solve_slr_exact(
    T0: float,
    Td: float,
    p0: float,
    pd: float,
    Qstar: float,
    surf0: SurfaceParams,
    surfd: SurfaceParams,
) -> float:
    """Exact closed-form SLR flux (D -> infinity, R_bulk -> 0) for constant Q*."""
    psi0 = -Qstar / (R_GAS * T0)
    psid = -Qstar / (R_GAS * Td)
    kr0 = float(surf0.kr(T0))
    krd = float(surfd.kr(Td))
    kd0 = float(surf0.kd(T0))
    kdd = float(surfd.kd(Td))
    # alpha = (kr0 / krd) * exp(2 * (psid - psi0)), overflow-safe
    log_alpha = np.log(kr0 / krd) + 2.0 * (psid - psi0)
    if log_alpha > 700.0:
        return float(-kdd * pd)
    if log_alpha < -700.0:
        return float(kd0 * p0)
    alpha = float(np.exp(log_alpha))
    return float((kd0 * p0 - alpha * kdd * pd) / (1.0 + alpha))


def solve_dlr_profile(
    xs: np.ndarray,
    d: float,
    T0: float,
    Td: float,
    C0: float,
    J: float,
    bulk: BulkParams,
    Qstar: float,
    thermal_model: str = "linear",
    n_quad: int = 48,
) -> np.ndarray:
    """Exact steady-state concentration profile C(x) from integrating-factor integral."""
    xis = np.asarray(xs, dtype=float) / d
    Ts = temp_profile(xis, T0, Td, thermal_model)
    s, w = _unit_rule(n_quad)
    # Vectorized integral from 0 to xi_i
    sub_xi = xis[:, None] * s[None, :]
    sub_T = temp_profile(sub_xi, T0, Td, thermal_model)
    # Shift by psi0 to avoid overflow
    psi0 = -Qstar / (R_GAS * T0)
    psi_T = -Qstar / (R_GAS * Ts)
    int_term = np.sum(
        np.exp((bulk.ED - Qstar) / (R_GAS * sub_T) - psi0) / bulk.D0 * d * xis[:, None] * w[None, :],
        axis=1,
    )
    return np.exp(psi0 - psi_T) * (C0 - J * int_term)


def asymptotic_dlr_log_enh(
    Tc: float,
    Th: float,
    bulk: BulkParams,
    Qstar: float,
    loading: str = "HC",
    ref: str = "Tmean",
    thermal_model: str = "linear",
) -> float:
    """Exact O(eps^2) asymptotic expansion of ln(J_noniso / J_iso(T_ref)) for DLR (p2=0)."""
    Tbar = 0.5 * (Tc + Th)
    eps = (Th - Tc) / Tbar
    eD = bulk.ED / (R_GAS * Tbar)
    eS = bulk.ES / (R_GAS * Tbar)
    q = Qstar / (R_GAS * Tbar)
    a = eD - q
    sgn = 1.0 if loading == "HC" else -1.0
    r = {"Th": 1.0, "Tmean": 0.0, "Tc": -1.0}[ref]
    kappa = 0.0 if thermal_model == "linear" else (K316L_B * Tbar) / (K316L_A + K316L_B * Tbar)

    eP = eD + eS
    c1 = 0.5 * ((eS + q) * sgn - eP * r)
    # Exact SymPy-verified O(eps^2) coefficient
    c2 = (
        -a**2 / 24.0
        + a * kappa / 12.0
        - a / 12.0
        - 0.25 * (eS + q)
        + 0.25 * eP * r**2
    )
    return float(c1 * eps + c2 * eps**2)


def solve_transient_fvm(
    d: float,
    T0: float,
    Td: float,
    p0: float,
    pd: float,
    bulk: BulkParams,
    Qstar: float,
    surf0: Optional[SurfaceParams],
    surfd: Optional[SurfaceParams],
    N: int,
    t_end: float,
    thermal_model: str = "linear",
    scheme: str = "centered",
    rtol: float = 1e-10,
    atol_scale: float = 1e-12,
    C_init: Optional[np.ndarray] = None,
) -> dict:
    """Independent 1D transient finite-volume method-of-lines (BDF) PDE solver.

    Supports:
      - scheme='centered': plain 2nd-order cell-centered FV discretization of
        J = -D(T) [dC/dx + (Q*/(R T^2)) C dT/dx] (genuinely independent of the
        integrating factor; exhibits O(dx^2) convergence).
      - scheme='sg': Scharfetter-Gummel flux with locally constant D and linear psi.

    Boundary faces use exact cell-face flux matching J = k_d p - k_r C_face^2
    with linear extrapolation from cell center (2nd order) via half-cell resistance.
    """
    dx = d / N
    x_c = (np.arange(N) + 0.5) * dx
    x_f = np.arange(N + 1) * dx
    T_c = temp_profile(x_c / d, T0, Td, thermal_model)
    T_f = temp_profile(x_f / d, T0, Td, thermal_model)
    D_f = bulk.D(T_f)
    # Finite-difference/analytic dT/dx at interior faces
    dTdx_f = np.zeros(N + 1)
    if thermal_model == "linear":
        dTdx_f[:] = (Td - T0) / d
    else:
        q_flux_k = (K316L_A * (Td - T0) + 0.5 * K316L_B * (Td**2 - T0**2)) / d
        dTdx_f[:] = q_flux_k / (K316L_A + K316L_B * T_f)

    # Interior face flux J_{i+1/2} = a_i * C_i - b_i * C_{i+1}
    if scheme == "centered":
        drift_f = D_f[1:-1] * Qstar / (R_GAS * T_f[1:-1] ** 2) * dTdx_f[1:-1]
        a_int = D_f[1:-1] / dx - 0.5 * drift_f
        b_int = D_f[1:-1] / dx + 0.5 * drift_f
    elif scheme == "sg":
        # Exact constant-J over [x_i, x_{i+1}] using linear T locally (trapezoid on resistance)
        dpsi = -Qstar / (R_GAS * T_c[1:]) - (-Qstar / (R_GAS * T_c[:-1]))
        # R_seg = dx / D_f * (exp(dpsi)-1)/dpsi (relative to psi_i)
        exp_mid = np.where(np.abs(dpsi) < 1e-8, 1.0 + 0.5 * dpsi, (np.exp(dpsi) - 1.0) / dpsi)
        inv_R = D_f[1:-1] / (dx * exp_mid)
        a_int = inv_R
        b_int = inv_R * np.exp(dpsi)
    else:
        raise ValueError(f"Unknown scheme={scheme!r}")

    # Boundary half-cell parameters linking cell-center C to face C_face:
    # J_0 = A0 * C_0_face - B0 * C[0]  and  J_0 = kd0*p0 - kr0*C_0_face^2
    # => kr0 * C_0_face^2 + A0 * C_0_face - (kd0*p0 + B0*C[0]) = 0  (exact quadratic!)
    if scheme == "centered":
        drift_0 = D_f[0] * Qstar / (R_GAS * T_f[0] ** 2) * dTdx_f[0]
        A0 = 2.0 * D_f[0] / dx - 0.5 * drift_0
        B0 = 2.0 * D_f[0] / dx + 0.5 * drift_0
        drift_d = D_f[-1] * Qstar / (R_GAS * T_f[-1] ** 2) * dTdx_f[-1]
        Ad = 2.0 * D_f[-1] / dx - 0.5 * drift_d
        Bd = 2.0 * D_f[-1] / dx + 0.5 * drift_d
    else:
        dpsi0 = -Qstar / (R_GAS * T_c[0]) - (-Qstar / (R_GAS * T_f[0]))
        em0 = 1.0 + 0.5 * dpsi0 if abs(dpsi0) < 1e-8 else (np.exp(dpsi0) - 1.0) / dpsi0
        invR0 = 2.0 * D_f[0] / (dx * em0)
        A0, B0 = invR0, invR0 * np.exp(dpsi0)

        dpsid = -Qstar / (R_GAS * T_f[-1]) - (-Qstar / (R_GAS * T_c[-1]))
        emd = 1.0 + 0.5 * dpsid if abs(dpsid) < 1e-8 else (np.exp(dpsid) - 1.0) / dpsid
        invRd = 2.0 * D_f[-1] / (dx * emd)
        Ad, Bd = invRd, invRd * np.exp(dpsid)

    kd0_v = float(surf0.kd(T0)) if surf0 is not None else None
    kr0_v = float(surf0.kr(T0)) if surf0 is not None else None
    kdd_v = float(surfd.kd(Td)) if surfd is not None else None
    krd_v = float(surfd.kr(Td)) if surfd is not None else None
    C0_dir = float(bulk.S(T0) * np.sqrt(p0))
    Cd_dir = float(bulk.S(Td) * np.sqrt(pd))

    # For finite rates use the kinetic form of the matched flux. It avoids
    # subtracting large, nearly equal half-cell transport terms in Ox runs.
    def boundary_flux_left(C_cell0: float) -> tuple[float, float]:
        if surf0 is None:
            Cf = C0_dir
            return A0 * Cf - B0 * C_cell0, Cf
        # kr0 Cf^2 + A0 Cf - (kd0 p0 + B0 C_cell0) = 0
        rhs = max(kd0_v * p0 + B0 * C_cell0, 0.0)
        Cf = (2.0 * rhs) / (A0 + np.sqrt(A0**2 + 4.0 * kr0_v * rhs))
        if rhs <= 0.0:
            return -B0 * C_cell0, Cf
        return kd0_v * p0 - kr0_v * Cf**2, Cf

    def boundary_flux_right(C_cellN: float) -> tuple[float, float]:
        if surfd is None:
            Cf = Cd_dir
            return Ad * C_cellN - Bd * Cf, Cf
        # kr_d Cf^2 + Bd Cf - (kd_d p_d + Ad C_cellN) = 0
        rhs = max(kdd_v * pd + Ad * C_cellN, 0.0)
        Cf = (2.0 * rhs) / (Bd + np.sqrt(Bd**2 + 4.0 * krd_v * rhs))
        if rhs <= 0.0:
            return Ad * C_cellN, Cf
        return krd_v * Cf**2 - kdd_v * pd, Cf

    def rhs_ode(_t: float, C: np.ndarray) -> np.ndarray:
        J_int = a_int * C[:-1] - b_int * C[1:]
        J_L, _ = boundary_flux_left(float(C[0]))
        J_R, _ = boundary_flux_right(float(C[-1]))
        dC = np.empty_like(C)
        dC[0] = (J_L - J_int[0]) / dx
        dC[1:-1] = (J_int[:-1] - J_int[1:]) / dx
        dC[-1] = (J_int[-1] - J_R) / dx
        return dC

    C_scale = max(C0_dir, Cd_dir, 1e-12)
    if C_init is None:
        C_init = np.zeros(N)

    # Sparse-banded Jacobian sparsity hint (tridiagonal)
    from scipy.sparse import diags
    jac_sparsity = diags([np.ones(N - 1), np.ones(N), np.ones(N - 1)], [-1, 0, 1], format="csc")

    sol = solve_ivp(
        rhs_ode,
        (0.0, t_end),
        C_init,
        method="BDF",
        rtol=rtol,
        atol=atol_scale * C_scale,
        jac_sparsity=jac_sparsity,
    )
    if not sol.success:
        raise RuntimeError(f"Transient FVM failed: {sol.message}")

    C_final = sol.y[:, -1]
    J_L, Cf0 = boundary_flux_left(float(C_final[0]))
    J_R, Cfd = boundary_flux_right(float(C_final[-1]))
    J_int = a_int * C_final[:-1] - b_int * C_final[1:]
    J_all = np.concatenate([[J_L], J_int, [J_R]])
    J_spread_rel = float(np.ptp(J_all) / max(abs(J_R), 1e-300))

    # Time series of exit flux for breakthrough/time-lag diagnostics
    J_R_t = np.array([boundary_flux_right(float(sol.y[-1, k]))[0] for k in range(sol.y.shape[1])])
    J_L_t = np.array([boundary_flux_left(float(sol.y[0, k]))[0] for k in range(sol.y.shape[1])])

    return {
        "J_L": float(J_L),
        "J_R": float(J_R),
        "J_spread_rel": J_spread_rel,
        "C0_face": float(Cf0),
        "Cd_face": float(Cfd),
        "x_c": x_c,
        "C_final": C_final,
        "t": sol.t,
        "J_L_t": J_L_t,
        "J_R_t": J_R_t,
        "nfev": sol.nfev,
    }
