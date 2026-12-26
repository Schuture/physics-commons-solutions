"""Wall velocities and their field integrals for the PC-002639 ramp calculation.

All fields in MV/cm along [001], velocities in m/s, energies in eV, lengths
in angstroms for the atomic inputs. The fits are independent of the MD speeds.
"""

from dataclasses import dataclass
from functools import cached_property, lru_cache
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit
from scipy.special import expn, erfc

HERE = Path(__file__).resolve().parent
DIGITIZED = HERE / "prx15_digitized.json"
E_CHG = 1.602176634e-19
KB_EV = 8.617333262e-5
UNIT_PS_E = 1e8 / (E_CHG * 1e30)  # (C/m^2)*(MV/cm) -> eV/A^3
B_LAT_A = 5.047
DS_REF = 0.14e-3  # nominal rounded offset in eV/A^2 for all ramp tables


def Ps_of_T(T, Ps0=0.52, Tc=900.0):
    return Ps0 * math.sqrt(max(0.0, 1.0 - T / Tc))


def drive_coeff(T, Ps0=0.52, Tc=900.0):
    """P_s b converted to eV/A^2 per MV/cm."""
    return Ps_of_T(T, Ps0, Tc) * B_LAT_A * UNIT_PS_E


@lru_cache(maxsize=None)
def fit_6e(path=DIGITIZED):
    """Return blue A, red A, red threshold and red constant from dots only."""
    data = json.loads(Path(path).read_text())
    xb, ub = np.asarray(data["dw_lgd_e_blue_dots"]).T
    xr, ur = np.asarray(data["dw_lgd_e_red_dots"]).T
    # Through-origin slope vs inverse field for the no-penalty control.
    blue = np.dot(xb, ub) / np.dot(xb, xb)
    (red, h, c), _ = curve_fit(
        lambda field, a, threshold, constant: constant + a / (field - threshold),
        1.0 / xr,
        ur,
        p0=[0.095, 0.105, 0.035],
        bounds=([0, 0, -1], [10, 0.17, 1]),
        ftol=1.0e-13,
        xtol=1.0e-13,
        gtol=1.0e-13,
    )
    return tuple(map(float, (blue, red, h, c)))


A_BLUE, A_RED, H_RED, C_RED = fit_6e()
F_REF = drive_coeff(300.0)
GAMMA_REF = math.sqrt(A_BLUE * F_REF / math.pi)
DS_FIT = H_RED * F_REF


@dataclass(frozen=True)
class WallLaw:
    """Effective parameters at T, before lambda and m_Av are applied.

    For the mobile wall the bare barriers are C + A/(E-h) and B/E.
    A common attempt speed and Avrami denominator are assumed. Only the
    faster channel is retained. A crossover is an equality of exponents.
    """

    T: float
    m_Av: float
    v0: float
    h: float
    A: float
    C: float
    B: float
    lambda_half: float
    lambda_full: float
    mode: str = "exact_twohop"  # historical mode name, a model assumption
    PRX_TC0: float = 57.4

    @property
    def thermal(self):
        return self.m_Av * KB_EV * self.T

    def barriers(self, E):
        """Unscaled (half, full) barriers. Infinite if the branch is closed."""
        if self.mode == "prx_mu2":
            raise ValueError("The empirical velocity has no separate step barriers")
        u1 = (
            self.C + self.A / (E - self.h)
            if E > self.h and self.mode == "exact_twohop"
            else math.inf
        )
        u2 = self.B / E if E > 0.0 else math.inf
        return u1, u2

    def weighted(self, E):
        u1, u2 = self.barriers(E)
        return self.lambda_half * u1, self.lambda_full * u2

    def active(self, E):
        if self.mode != "exact_twohop":
            return self.mode
        a, b = self.weighted(E)
        return "half" if a < b else "full"

    def velocity(self, E):
        if E <= 0:
            return 0.0
        if self.mode == "prx_mu2":
            return self.v0 * math.exp(-self.PRX_TC0 / (self.T * E**2))
        return self.v0 * math.exp(-min(self.weighted(E)) / self.thermal)

    def crossings(self, weighted=True):
        """All real roots above h, in increasing order, including the high root.

        c E^2 - (b-a+c h) E + b h = 0. The rationalized low root
        avoids cancellation for a small offset. Degenerate h=0,C=0 gives
        a single active channel at all positive fields.
        """
        if self.mode != "exact_twohop":
            return ()
        l1, l2 = (self.lambda_half, self.lambda_full) if weighted else (1.0, 1.0)
        a, b, c, h = l1 * self.A, l2 * self.B, l1 * self.C, self.h
        s = b - a + c * h
        if c == 0.0:
            return (b * h / s,) if s > 0 and h > 0 else ()
        discr = s * s - 4 * c * b * h
        if discr < 0 or s <= 0:
            return ()
        plus = s + math.sqrt(discr)
        roots = (2 * b * h / plus, plus / (2 * c))
        return tuple(sorted(set(x for x in roots if x > h)))

    @cached_property
    def segments(self):
        """Disjoint field intervals carrying one exponential each."""
        ends = (0.0,) + self.crossings() + (math.inf,)
        rows = []
        for lo, hi in zip(ends[:-1], ends[1:]):
            mid = lo + 1.0 if math.isinf(hi) else (lo + hi) / 2
            if self.active(mid) == "half":
                rows.append(
                    (
                        lo,
                        hi,
                        self.h,
                        self.lambda_half * self.A / self.thermal,
                        self.v0 * math.exp(-self.lambda_half * self.C / self.thermal),
                    )
                )
            else:
                rows.append((lo, hi, 0.0, self.lambda_full * self.B / self.thermal, self.v0))
        return tuple(rows)

    def integral(self, E):
        """Integral of velocity from 0 to E in field units, before dividing by S.

        For y = E-h > 0, d[y E_2(a/y)]/dy = exp(-a/y).
        E_2 is the generalized exponential integral scipy.special.expn(2,...).
        """
        if E <= 0:
            return 0.0
        if self.mode == "prx_mu2":
            a = math.sqrt(self.PRX_TC0 / self.T)
            return self.v0 * (E * math.exp(-((a / E) ** 2)) - math.sqrt(math.pi) * a * erfc(a / E))
        total = 0.0
        for lo, hi, h, a, pref in self.segments:
            if E <= lo:
                break
            y = min(E, hi) - h
            term = y * expn(2, a / y)
            if lo > h:
                term -= (lo - h) * expn(2, a / (lo - h))
            total += pref * term
        return float(total)


@lru_cache(maxsize=256)
def wall_law(
    T=300.0,
    ds_eVA2=DS_REF,
    gamma300_eVA=GAMMA_REF,
    m_Av=3.0,
    v0=1000.0,
    Ps0=0.52,
    Tc=900.0,
    soften_gamma=True,
    mode="exact_twohop",
    PRX_TC0=57.4,
    lambda_half=0.5,
    lambda_full=1.0,
):
    """Transfer the paired Fig. 6e fit to a specified scenario.

    For offsets at or above 0.14 meV/A^2 vary h, keeping the fitted pair
    fixed at reference gamma, polarization and temperature. The penalty-
    free control uses its own blue fit (A_blue, 0). Only for interpolations
    from zero to 0.14 do we linearly blend the two pairs. This transfer and
    the softening outside 300 K are assumptions, not further fits.
    """
    if not (
        0 < T < Tc
        and Tc > 300
        and Ps0 > 0
        and gamma300_eVA > 0
        and ds_eVA2 >= 0
        and m_Av > 0
        and v0 > 0
        and lambda_half > 0
        and lambda_full > 0
    ):
        raise ValueError(
            "Require 0 < T < Tc, Tc > 300 K, nonnegative offset and positive rate parameters"
        )
    if mode not in ("exact_twohop", "prx_mu2", "pbca_cross"):
        raise ValueError(mode)
    r = (1.0 - T / Tc) / (1.0 - 300.0 / Tc) if soften_gamma else 1.0
    F = drive_coeff(T, Ps0, Tc)
    # The coupled full-cell nucleus has two steps and no terrace penalty.
    A0 = math.pi * gamma300_eVA**2 * r / F
    B = 2.0 * A0
    # A0/A_BLUE is the common tension, polarization and temperature
    # scaling, equal to 1 at the reference conditions. The penalized
    # half-cell slope and constant both come from the red fit.
    A = A0 * (A_RED / A_BLUE)
    C = r * C_RED
    if ds_eVA2 < DS_REF:
        # Interpolate to the blue (A0, 0) zero-offset control.
        p = ds_eVA2 / DS_REF
        A = (1.0 - p) * A0 + p * A
        C *= p
    if mode == "pbca_cross":
        # Slow-wall sensitivity proxy with a single line of height b.
        # Driving energy 2 F E per area gives pi gamma^2/(2 F E).
        # The coupled mobile channel above uses TWO lines of height b/2.
        vp = 0.51 / (5.266 * 5.077)
        gamma = (2.0 * B_LAT_A / math.pi) * math.sqrt(2.0 * math.sqrt(0.0184 * 0.09175) * vp)
        B = math.pi * gamma**2 * r / (2.0 * F)
        lambda_full = 1.0
    return WallLaw(T, m_Av, v0, ds_eVA2 * r / F, A, C, B, lambda_half, lambda_full, mode, PRX_TC0)


def dw_velocity(
    E_MVcm, T=300.0, ds_eVA2=DS_REF, gamma300_eVA=GAMMA_REF, m_Av=3.0, v0=1000.0, **kwargs
):
    """Wall speed at the supplied field. See wall_law for parameter defaults.

    Yang et al., arXiv:2403.09426v3, Sec. II.8: lambda_half=0.5 maps a
    half-cell nucleus to a wall advancing one cell. lambda_full=1 because
    the postulated coupled nucleus already advances a full cell. Both
    factors enter before the competition between the two channels.
    """
    return wall_law(T, ds_eVA2, gamma300_eVA, m_Av, v0, **kwargs).velocity(E_MVcm)
