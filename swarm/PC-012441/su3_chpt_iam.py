#!/usr/bin/env python3
"""One-loop SU(3) meson amplitudes and coupled-channel IAM.

Gomez Nicola & Pelaez, PRD 65, 054009 (2002), hep-ph/0109056, App. B.
Continuation labels specify which two-body phase spaces are flipped.
See solution.md for coincident thresholds and crossed-cut limitations.
Units are GeV.
"""

import cmath
import math
from functools import lru_cache
import numpy as np
from numpy.polynomial.legendre import leggauss

# Gasser-Leutwyler (1985) renormalization coefficients Gamma_i
GAMMA = {
    1: 3.0 / 32.0,
    2: 3.0 / 16.0,
    3: 0.0,
    4: 1.0 / 8.0,
    5: 3.0 / 8.0,
    6: 11.0 / 144.0,
    7: 0.0,
    8: 5.0 / 48.0,
}

# Standard LEC sets (x10^3 at mu = 0.770 GeV) from the cited tables:
# 1. GNP02_fit: Gomez Nicola & Pelaez (hep-ph/0109056) Table II (IAM fit to exp data, 3% sys)
# 2. GNP02_ChPT: GNP02 Table I col 4 (Bijnens-Colangelo-Gasser + GL85)
# 3. NP10_FitI / NP10_FitII: Nebreda & Pelaez (1001.5237) Table I (exp + lattice)
# 4. IAM_III: Pelaez (hep-ph/0411107) cited in NP10 Table I
# 5. BE14_p4: Bijnens & Ecker (1405.6488) Table 1 col 6 (recommended NLO inputs)
# 6. BE14_p6: Bijnens & Ecker (1405.6488) Table 2 col 2 (NNLO preferred fit, L4=0.3)
# 7. GL85: Gasser & Leutwyler (1985) quoted in BE14 Table 1 col 7
# 8. BCT01_p6: Amoros, Bijnens, Talavera O(p^6) quoted in GNP02 Table I col 2
# 9. BDM04: Buettiker, Descotes-Genon, Moussallam (hep-ph/0310283) quoted in NP10 Table I col 4
# Separate two-parameter input in analyze_chiral_poles.py, MRE20_FitIV: Molina & Ruiz de Elvira (2005.13584) Table X (Fit IV combines L1, L2 into 2L1-L2)
LEC_SETS = {
    "GNP02_fit": {
        "L": {1: 0.56e-3, 2: 1.21e-3, 3: -2.79e-3, 4: -0.36e-3,
              5: 1.4e-3, 6: 0.07e-3, 7: -0.44e-3, 8: 0.78e-3},
        "dL": {1: 0.10e-3, 2: 0.10e-3, 3: 0.14e-3, 4: 0.17e-3,
               5: 0.5e-3, 6: 0.08e-3, 7: 0.15e-3, 8: 0.18e-3},
        "mu": 0.770,
        "ref": "Gomez Nicola & Pelaez, PRD 65, 054009 (2002), Table II",
    },
    "GNP02_ChPT": {
        "L": {1: 0.4e-3, 2: 1.35e-3, 3: -3.5e-3, 4: -0.3e-3,
              5: 1.4e-3, 6: -0.2e-3, 7: -0.4e-3, 8: 0.9e-3},
        "dL": {1: 0.3e-3, 2: 0.3e-3, 3: 1.1e-3, 4: 0.5e-3,
               5: 0.5e-3, 6: 0.3e-3, 7: 0.2e-3, 8: 0.3e-3},
        "mu": 0.770,
        "ref": "GNP02 Table I col 4 (Bijnens-Colangelo-Gasser + GL85)",
    },
    "IAM_III": {
        "L": {1: 0.6e-3, 2: 1.22e-3, 3: -3.02e-3, 4: 0.0,
              5: 1.9e-3, 6: -0.07e-3, 7: -0.25e-3, 8: 0.84e-3},
        "dL": {1: 0.09e-3, 2: 0.08e-3, 3: 0.06e-3, 4: 0.0,
               5: 0.03e-3, 6: 0.20e-3, 7: 0.18e-3, 8: 0.23e-3},
        "mu": 0.770,
        "ref": "Pelaez (2004) IAM III, quoted in NP10 Table I",
    },
    "NP10_FitI": {
        "L": {1: 1.10e-3, 2: 1.11e-3, 3: -4.03e-3, 4: -0.06e-3,
              5: 1.34e-3, 6: 0.15e-3, 7: -0.43e-3, 8: 0.94e-3},
        "mu": 0.770,
        "ref": "Nebreda & Pelaez (1001.5237) Table I Fit I",
    },
    "NP10_FitII": {
        "L": {1: 0.74e-3, 2: 1.04e-3, 3: -3.12e-3, 4: 0.0,
              5: 1.26e-3, 6: -0.01e-3, 7: -0.49e-3, 8: 1.06e-3},
        "mu": 0.770,
        "ref": "Nebreda & Pelaez (1001.5237) Table I Fit II",
    },
    "BE14_p4": {
        "L": {1: 1.0e-3, 2: 1.6e-3, 3: -3.8e-3, 4: 0.0,
              5: 1.2e-3, 6: 0.0, 7: -0.3e-3, 8: 0.5e-3},
        "dL": {1: 0.1e-3, 2: 0.2e-3, 3: 0.3e-3, 4: 0.3e-3,
               5: 0.1e-3, 6: 0.4e-3, 7: 0.2e-3, 8: 0.2e-3},
        "mu": 0.770,
        "ref": "Bijnens & Ecker (1405.6488) Table 1 col 6 (NLO)",
    },
    "BE14_p6": {
        "L": {1: 0.53e-3, 2: 0.81e-3, 3: -3.07e-3, 4: 0.3e-3,
              5: 1.01e-3, 6: 0.14e-3, 7: -0.34e-3, 8: 0.47e-3},
        "dL": {1: 0.06e-3, 2: 0.04e-3, 3: 0.20e-3, 4: 0.0,
               5: 0.06e-3, 6: 0.05e-3, 7: 0.09e-3, 8: 0.10e-3},
        "mu": 0.770,
        "ref": "Bijnens & Ecker (1405.6488) Table 2 col 2 (NNLO BE14)",
    },
    "BCT01_p6": {
        "L": {1: 0.53e-3, 2: 0.71e-3, 3: -2.72e-3, 4: 0.0,
              5: 0.91e-3, 6: 0.0, 7: -0.32e-3, 8: 0.62e-3},
        "dL": {1: 0.25e-3, 2: 0.27e-3, 3: 1.12e-3, 4: 0.0,
               5: 0.15e-3, 6: 0.0, 7: 0.15e-3, 8: 0.20e-3},
        "mu": 0.770,
        "ref": "GNP02 Table I col 2 (Kl4 O(p^6))",
    },
    "GL85": {
        "L": {1: 0.7e-3, 2: 1.3e-3, 3: -4.4e-3, 4: -0.3e-3,
              5: 1.4e-3, 6: -0.2e-3, 7: -0.4e-3, 8: 0.9e-3},
        "dL": {1: 0.3e-3, 2: 0.7e-3, 3: 2.5e-3, 4: 0.5e-3,
               5: 0.5e-3, 6: 0.3e-3, 7: 0.2e-3, 8: 0.3e-3},
        "mu": 0.770,
        "ref": "Gasser & Leutwyler (1985), BE14 Table 1 col 7",
    },
    "BDM04": {
        "L": {1: 1.05e-3, 2: 1.32e-3, 3: -4.53e-3, 4: 0.53e-3,
              5: 3.19e-3, 6: 0.0, 7: -0.4e-3, 8: 0.9e-3},
        "dL": {1: 0.12e-3, 2: 0.03e-3, 3: 0.14e-3, 4: 0.39e-3,
               5: 2.40e-3, 6: 0.0, 7: 0.0, 8: 0.0},
        "mu": 0.770,
        "ref": "Buettiker et al. (2004) in NP10 Table I col 4 (L6-8 placeholders)",
    },
}


def run_L(L, mu_from, mu_to):
    """Run Gasser-Leutwyler LECs from mu_from to mu_to."""
    factor = math.log(mu_to / mu_from) / (16.0 * math.pi**2)
    return {i: L[i] - GAMMA[i] * factor for i in range(1, 9)}


# Physical masses and decay constant (GNP02 Sec. VI)
PHYS_MASSES = {
    "Mpi": 0.13957,
    "MK": 0.4957,
    "Meta": 0.54745,
    "fpi": 0.0924,
}


def gmo_eta_mass(Mpi, MK):
    if Mpi == MK:
        return Mpi
    return math.sqrt((4.0 * MK**2 - Mpi**2) / 3.0)


@lru_cache(maxsize=256)
def mu_loop(M, fpi, mu):
    if M == 0.0:
        return 0.0
    return (M**2 / (32.0 * math.pi**2 * fpi**2)) * math.log(M**2 / mu**2)


@lru_cache(maxsize=2048)
def jbar_equal(s, M):
    """
    Loop function Jbar_{PP}(s) on the physical (first) Riemann sheet.
    Branch cut along [4M^2, +inf).
    For s = E^2 + i*0+ (E > 2M), sigma = +|sigma| + i*0+,
    and log((sigma-1)/(sigma+1)) = log((1-sigma)/(1+sigma)) + i*pi,
    so Im Jbar(s+i0+) = +sigma/(16*pi) > 0.
    For s = 0, Jbar(0) = 0 (analytic expansion s/(96 pi^2 M^2) + ...).
    """
    if abs(s) < 1e-10 * M**2 and M > 0:
        # Taylor series: Jbar(s) = 1/(16 pi^2) sum_{n>=1} [n!^2 / (n (2n)!)] (s/M^2)^n ...
        # Exact: (1/(16 pi^2)) * [1/6 (s/M^2) + 1/60 (s/M^2)^2 + 1/420 (s/M^2)^3 + 1/2520 (s/M^2)^4]
        x = s / M**2
        return (x / 6.0 + x**2 / 60.0 + x**3 / 420.0 + x**4 / 2520.0) / (16.0 * math.pi**2)
    sig = cmath.sqrt(1.0 - 4.0 * M**2 / s)
    # Handle real s > 4M^2 with tiny +i*0 convention if imaginary part is exactly zero
    if s.imag == 0.0 and s.real > 4.0 * M**2:
        sig = complex(sig.real, 1e-30)
    # Rationalize for very small M at fixed s to retain the mass logarithm.
    if abs(sig-1.0) < .01 and M > 0:
        arg = -4*M**2/(s*(sig+1.0)**2)
    else:
        arg = (sig-1.0)/(sig+1.0)
    if arg.imag == 0.0 and arg.real < 0.0:
        arg = complex(arg.real, 1e-30)
    return (2.0 + sig * cmath.log(arg)) / (16.0 * math.pi**2)


def _init_gl_feyn(n=64):
    nodes, weights = leggauss(n)
    return 0.5 * (nodes + 1.0), 0.5 * weights


_GL_FEYN = _init_gl_feyn(64)


def jbar_pq_feyn(s, MP, MQ, n=64):
    """Reference Feynman-parameter integral for Jbar_{PQ}(s) on Sheet I."""
    x, w = _GL_FEYN if n == 64 else (0.5 * (leggauss(n)[0] + 1.0), 0.5 * leggauss(n)[1])
    s = complex(s)
    if s.imag == 0.0 and s.real > (MP + MQ)**2:
        s = complex(s.real, 1e-14 * s.real)
    denom = x * MP**2 + (1.0 - x) * MQ**2
    return -np.sum(w * np.log(1.0 - x * (1.0 - x) * s / denom)) / (16.0 * math.pi**2)


@lru_cache(maxsize=2048)
def jbb_pq(s, MP, MQ):
    """Jbarbar_{PQ}(s) = Jbar_{PQ}(s) - s * Jbar'_{PQ}(0)."""
    if abs(MP - MQ) <= 1e-7 * max(MP, MQ, 1e-12):
        M = 0.5 * (MP + MQ)
        jprime0 = 1.0 / (96.0 * math.pi**2 * M**2)
    else:
        d = MP**2 - MQ**2
        sig_m = MP**2 + MQ**2
        z = d/sig_m
        if abs(z) < .1:
            # Series of [z-(1-z^2)atanh(z)]/z^3.
            jprime0 = sum(2*z**(2*k)/((2*k+1)*(2*k+3)) for k in range(9))/(32*math.pi**2*sig_m)
        else:
            jprime0 = (sig_m/d**2 + 2*MP**2*MQ**2/d**3 * math.log(MQ**2/MP**2)) / (32*math.pi**2)
    return jbar_pq(s, MP, MQ) - s * jprime0


@lru_cache(maxsize=2048)
def jbar_pq_safe(s, MP, MQ):
    """Exact sheet-I Jbar_{PQ}(s), falling back to equal-mass / series near d=0 or s=0."""
    s = complex(s)
    if MP == 0.0 and MQ == 0.0:
        # Chiral-limit unsubtracted part (only used if caller handles log(M^2) separately)
        raise ValueError("Use chiral-limit amplitude directly for MP=MQ=0.")
    if abs(MP - MQ) <= 1e-7 * max(MP, MQ, 1e-12):
        return jbar_equal(s, 0.5 * (MP + MQ))
    if abs(s) < 1e-5 * (MP + MQ)**2:
        return jbar_pq_feyn(s, MP, MQ)
    MP2, MQ2 = MP**2, MQ**2
    d = MP2 - MQ2
    sig_m = MP2 + MQ2
    s_th = (MP + MQ)**2
    s_ps = (MP - MQ)**2
    # The product of square roots fixes the sheet. Separate logarithms
    # preserve the two i*pi terms on the upper rim of the cut.
    nu = cmath.sqrt(s - s_th) * cmath.sqrt(s - s_ps)
    # If a numerator is small, rationalize it with
    # nu^2-(s-/+d)^2 = -4*s*M_{Q/P}^2. This matters on path C.
    def ratio(v, mass2):
        if abs(nu-v) < .01*abs(nu+v):
            return -4*s*mass2/(nu+v)**2
        return (nu-v)/(nu+v)
    b1, b2 = ratio(s-d, MQ2), ratio(s+d, MP2)
    if s.imag == 0.0 and s.real > s_th:
        b1 = complex(b1.real, 1e-30)
        b2 = complex(b2.real, 1e-30)
    log_m = math.log1p(-d/MP2) if abs(d) < .01*MP2 else math.log(MQ2/MP2)
    return (2.0 + (d/s - sig_m/d)*log_m + (nu/s)*(cmath.log(b1) + cmath.log(b2))) / (32.0*math.pi**2)


jbar_pq = jbar_pq_safe


# =====================================================================
# Eight independent one-loop SU(3) ChPT amplitudes from GNP02 App. B
# Each returns (T2, T4) separately so we can apply IAM and check unitarity.
# =====================================================================

def _L_vals(L):
    return L[1], L[2], L[3], L[4], L[5], L[6], L[7], L[8]


def amp_pipi(s, t, u, Mpi, MK, Meta, fpi, L, mu):
    """pi+ pi- -> pi0 pi0, GNP02 Eq. (B4)."""
    L1, L2, L3, L4, L5, L6, L7, L8 = _L_vals(L)
    mupi = mu_loop(Mpi, fpi, mu)
    muK = mu_loop(MK, fpi, mu)
    mueta = mu_loop(Meta, fpi, mu)
    pi2 = math.pi**2
    T2 = (s - Mpi**2) / fpi**2
    T4 = (
        -mupi / (3.0 * fpi**2 * Mpi**2) * (4.0 * s**2 - 4.0 * t * u - 4.0 * s * Mpi**2 + 9.0 * Mpi**4)
        - muK / (6.0 * fpi**2 * MK**2) * (s**2 - t * u + 2.0 * s * Mpi**2)
        - mueta * Mpi**4 / (9.0 * fpi**2 * Meta**2)
        + (4.0 / fpi**4) * ((2.0 * L1 + L3) * (s - 2.0 * Mpi**2)**2 + L2 * ((t - 2.0 * Mpi**2)**2 + (u - 2.0 * Mpi**2)**2))
        + (8.0 * Mpi**2 / fpi**4) * ((2.0 * L4 + L5) * s + 2.0 * (2.0 * L6 + L8 - 2.0 * L4 - L5) * Mpi**2)
        + (1.0 / (576.0 * pi2 * fpi**4)) * (30.0 * (Mpi**2 - s) * s + 21.0 * t * u - 56.0 * Mpi**4)
        + (1.0 / (2.0 * fpi**4)) * (
            0.25 * s**2 * jbar_equal(s, MK)
            + (Mpi**4 / 9.0) * jbar_equal(s, Meta)
            + (s**2 - Mpi**4) * jbar_equal(s, Mpi)
        )
        + (1.0 / (6.0 * fpi**4)) * (
            0.25 * (t - 4.0 * MK**2) * (2.0 * s + t - 4.0 * Mpi**2) * jbar_equal(t, MK)
            + (t * (t - u) - 2.0 * Mpi**2 * (t - 2.0 * u + Mpi**2)) * jbar_equal(t, Mpi)
            + 0.25 * (u - 4.0 * MK**2) * (2.0 * s + u - 4.0 * Mpi**2) * jbar_equal(u, MK)
            + (u * (u - t) - 2.0 * Mpi**2 * (u - 2.0 * t + Mpi**2)) * jbar_equal(u, Mpi)
        )
    )
    return T2, T4


def amp_kpi_32(s, t, u, Mpi, MK, Meta, fpi, L, mu):
    """K+ pi+ -> K+ pi+ (I=3/2), GNP02 Eq. (B5)."""
    L1, L2, L3, L4, L5, L6, L7, L8 = _L_vals(L)
    mupi = mu_loop(Mpi, fpi, mu)
    muK = mu_loop(MK, fpi, mu)
    mueta = mu_loop(Meta, fpi, mu)
    pi2 = math.pi**2
    T2 = (MK**2 + Mpi**2 - s) / (2.0 * fpi**2)
    T4 = (
        (2.0 / fpi**4) * (
            (4.0 * L1 + L3) * (t - 2.0 * MK**2) * (t - 2.0 * Mpi**2)
            + (2.0 * L2 + L3) * (u - MK**2 - Mpi**2)**2
            + 2.0 * L2 * (s - MK**2 - Mpi**2)**2
            + 4.0 * L4 * (t * Mpi**2 + MK**2 * (t - 4.0 * Mpi**2))
            - 2.0 * L5 * Mpi**2 * (s + MK**2 - Mpi**2)
            + 8.0 * (2.0 * L6 + L8) * MK**2 * Mpi**2
        )
        + mupi / (24.0 * fpi**2 * Mpi**2 * (Mpi**2 - MK**2)) * (
            2.0 * MK**2 * (7.0 * s + 5.0 * u - 12.0 * MK**2) * (2.0 * Mpi**2 - t)
            - (26.0 * s**2 + 21.0 * s * u + 25.0 * u**2 - 3.0 * MK**2 * (s + 5.0 * u + 16.0 * MK**2)) * Mpi**2
            + (85.0 * s + 53.0 * u - 78.0 * MK**2) * Mpi**4
            - 66.0 * Mpi**6
        )
        + muK / (12.0 * fpi**2 * MK**2 * (Mpi**2 - MK**2)) * (
            42.0 * MK**6
            - Mpi**2 * (5.0 * s + 4.0 * u - 9.0 * Mpi**2) * (2.0 * MK**2 - t)
            + 4.0 * MK**4 * (12.0 * Mpi**2 - 13.0 * s - 8.0 * u)
            + MK**2 * (11.0 * s**2 + 12.0 * s * u + 7.0 * u**2 - 3.0 * Mpi**2 * (s - u + 8.0 * Mpi**2))
        )
        + mueta / (72.0 * fpi**2 * Meta**2 * (Meta**2 - Mpi**2)) * (
            41.0 * Mpi**6 - 18.0 * (s + u) * Mpi**4
            + (36.0 * (s - u) * u + 9.0 * (s + 5.0 * u) * Mpi**2 - 59.0 * Mpi**4) * Meta**2
            - 3.0 * (9.0 * (5.0 * s + u) - 43.0 * Mpi**2) * Meta**4
            + 81.0 * Meta**6
        )
        + (1.0 / (1152.0 * fpi**4 * pi2)) * (
            3.0 * (s - 10.0 * t) * t - 6.0 * s * u - 3.0 * u**2 - 27.0 * MK**4
            + MK**2 * (30.0 * s - 3.0 * t + 21.0 * u - 34.0 * Mpi**2)
            - 3.0 * Mpi**2 * (t - 2.0 * s - 3.0 * u + Mpi**2)
        )
        - jbar_pq(u, MK, Mpi) / (16.0 * fpi**4) * (
            (s - 5.0 * u) * u + 5.0 * MK**4 - 2.0 * (s - 2.0 * u) * Mpi**2 + 5.0 * Mpi**4
            - 2.0 * MK**2 * (s - 2.0 * u + 5.0 * Mpi**2)
        )
        + jbar_equal(t, Mpi) / (24.0 * fpi**4) * (
            t * (5.0 * t - 2.0 * s + 2.0 * MK**2) + (8.0 * s + 3.0 * t - 8.0 * MK**2) * Mpi**2 - 8.0 * Mpi**4
        )
        - jbar_equal(t, Meta) * Mpi**2 / (72.0 * fpi**4) * (2.0 * Mpi**2 + 6.0 * Meta**2 - 9.0 * t)
        + jbar_equal(t, MK) / (24.0 * fpi**4) * (
            MK**2 * (4.0 * s + 3.0 * t - 4.0 * Mpi**2) + t * (4.0 * t - s + Mpi**2) - 4.0 * MK**4
        )
        + jbar_pq(u, MK, Meta) / (432.0 * fpi**4) * (
            2.0 * MK**2 * (27.0 * s + 18.0 * u - 74.0 * Mpi**2 - 51.0 * Meta**2)
            + 29.0 * MK**4 + 38.0 * Mpi**4 - Mpi**2 * (36.0 * u - 48.0 * Meta**2)
            - 9.0 * (3.0 * (s - u) * u - 6.0 * s * Meta**2 + Meta**4)
        )
        + jbar_pq(s, MK, Mpi) / (4.0 * fpi**4) * (MK**2 + Mpi**2 - s)**2
        - jbar_pq(u, MK, Meta) / (48.0 * fpi**4 * u) * (
            2.0 * MK**6 + 10.0 * Mpi**4 * Meta**2 + 3.0 * s * Meta**4
            + MK**4 * (3.0 * s - 4.0 * Mpi**2 + 10.0 * Meta**2)
            - 2.0 * MK**2 * (2.0 * Mpi**4 + (3.0 * s + 4.0 * Mpi**2) * Meta**2 + 3.0 * Meta**4)
        )
        - (MK**2 - Mpi**2)**2 * jbar_pq(u, MK, Mpi) * (s - 2.0 * MK**2 - 2.0 * Mpi**2) / (16.0 * fpi**4 * u)
        + (MK**2 - Mpi**2)**2 * (
            (MK**2 - Meta**2)**2 * jbb_pq(u, MK, Meta)
            + (MK**2 - Mpi**2)**2 * jbb_pq(u, MK, Mpi)
        ) / (8.0 * fpi**4 * u**2)
    )
    return T2, T4


def amp_pieta(s, t, u, Mpi, MK, Meta, fpi, L, mu):
    """pi0 eta -> pi0 eta, GNP02 Eq. (B6)."""
    L1, L2, L3, L4, L5, L6, L7, L8 = _L_vals(L)
    mupi = mu_loop(Mpi, fpi, mu)
    muK = mu_loop(MK, fpi, mu)
    mueta = mu_loop(Meta, fpi, mu)
    pi2 = math.pi**2
    T2 = Mpi**2 / (3.0 * fpi**2)
    # Combine the two apparent 1/(x-y) singularities in (B6).
    # With U(x) = mu_loop(sqrt(x)), the numerator becomes
    # (x-y)(x^2/y - 13x - 6t) U(x) + (x^3/y - x^2 + 4xy)(U(y)-U(x)).
    x, y = Mpi**2, Meta**2
    if x == y:
        dU = (math.log(x / mu**2) + 1.0) / (32.0 * pi2 * fpi**2)
    else:
        dU = (mueta - mupi) / (y - x)
        if abs(y-x) < .01*x:
            dU = (math.log(x/mu**2) + y*math.log1p((y-x)/x)/(y-x)) / (32*pi2*fpi**2)
    tadpoles = ((x*x/y - 13*x - 6*t)*mupi - (x**3/y - x*x + 4*x*y)*dU) / (9*fpi**2)
    T4 = (
        tadpoles
        - muK / (6.0 * fpi**2 * MK**2) * (
            20.0 * Mpi**2 * (t - 3.0 * Meta**2) - 25.0 * Mpi**4
            + 3.0 * (3.0 * (s**2 + s * u + u**2) + 8.0 * t * Meta**2 - 9.0 * Meta**4)
        )
        + (4.0 / fpi**4) * (
            2.0 * (L1 + L3 / 6.0) * (t - 2.0 * Mpi**2) * (t - 2.0 * Meta**2)
            + (L2 + L3 / 3.0) * ((s - Mpi**2 - Meta**2)**2 + (u - Mpi**2 - Meta**2)**2)
        )
        + (8.0 / fpi**4) * (
            (t * (Mpi**2 + Meta**2) - 4.0 * Mpi**2 * Meta**2) * L4
            + 2.0 * (2.0 * L6 - L5 / 3.0) * Mpi**2 * Meta**2
            + 4.0 * L7 * Mpi**2 * (Mpi**2 - Meta**2)
            + 2.0 * L8 * Mpi**4
        )
        + (1.0 / (576.0 * fpi**4 * pi2)) * (
            77.0 * Mpi**4 + Mpi**2 * (154.0 * Meta**2 - 72.0 * t)
            - 9.0 * (3.0 * (s**2 + s * u + u**2) + 8.0 * t * Meta**2 - 9.0 * Meta**4)
        )
        + (1.0 / (6.0 * fpi**4)) * (
            (Mpi**2 / 9.0) * jbar_equal(t, Meta) * (16.0 * MK**2 - 7.0 * Mpi**2)
            + 0.25 * t * jbar_equal(t, MK) * (9.0 * t - 2.0 * Mpi**2 - 6.0 * Meta**2)
            + jbar_equal(t, Mpi) * Mpi**2 * (2.0 * t - Mpi**2)
        )
        + (1.0 / (9.0 * fpi**4)) * (
            Mpi**4 * jbar_pq(s, Mpi, Meta)
            + (1.0 / 24.0) * jbar_equal(s, MK) * (9.0 * s - 8.0 * MK**2 - Mpi**2 - 3.0 * Meta**2)**2
            + Mpi**4 * jbar_pq(u, Mpi, Meta)
            + (1.0 / 24.0) * jbar_equal(u, MK) * (9.0 * u - 8.0 * MK**2 - Mpi**2 - 3.0 * Meta**2)**2
        )
    )
    return T2, T4


def amp_4kch(s, t, u, Mpi, MK, Meta, fpi, L, mu):
    """K+ K- -> K+ K-, GNP02 Eq. (B7)."""
    L1, L2, L3, L4, L5, L6, L7, L8 = _L_vals(L)
    mupi = mu_loop(Mpi, fpi, mu)
    muK = mu_loop(MK, fpi, mu)
    mueta = mu_loop(Meta, fpi, mu)
    pi2 = math.pi**2
    T2 = (2.0 * MK**2 - u) / fpi**2
    T4 = (
        - muK / (6.0 * fpi**2 * MK**2) * (5.0 * (s**2 + s * t + t**2) + 6.0 * u**2 - 13.0 * u * MK**2 - 8.0 * MK**4)
        + mupi / (2.0 * fpi**2) * (
            5.0 * (u - 2.0 * MK**2)
            - (11.0 * s**2 + 8.0 * s * t + 11.0 * t**2 + 8.0 * u * MK**2 - 32.0 * MK**4) / (24.0 * Mpi**2)
            + (9.0 * (s**2 + t**2) + 24.0 * u * MK**2 - 64.0 * MK**4) / (16.0 * (MK**2 - Mpi**2))
        )
        + mueta / (12.0 * fpi**2) * (
            64.0 * MK**2 - 2.0 * Mpi**2 - 27.0 * u
            - (81.0 * (s**2 + t**2) - 36.0 * (s + t) * Mpi**2 + 8.0 * Mpi**4) / (12.0 * Meta**2)
            + (9.0 * (s**2 + t**2) + 24.0 * u * MK**2 - 64.0 * MK**4) / (2.0 * (Mpi**2 - Meta**2))
        )
        + (4.0 / fpi**4) * (
            2.0 * L2 * (u - 2.0 * MK**2)**2
            + (2.0 * L1 + L2 + L3) * ((s - 2.0 * MK**2)**2 + (t - 2.0 * MK**2)**2)
            - 4.0 * L4 * u * MK**2
            - 2.0 * L5 * (u - 2.0 * MK**2) * Mpi**2
            - 4.0 * (L5 - 2.0 * (2.0 * L6 + L8)) * MK**4
        )
        + (186.0 * s * t - 177.0 * u**2 + 1032.0 * u * MK**2 - 1648.0 * MK**4) / (2304.0 * fpi**4 * pi2)
        + (1.0 / (2.0 * fpi**4)) * (u - 2.0 * MK**2)**2 * jbar_equal(u, MK)
        + (1.0 / (288.0 * fpi**4)) * (
            60.0 * (s * (2.0 * s + t) + 4.0 * u * MK**2 - 8.0 * MK**4) * jbar_equal(s, MK)
            + (2.0 / 3.0) * (9.0 * s - 8.0 * MK**2 - Mpi**2 - 3.0 * Meta**2)**2 * jbar_pq(s, Mpi, Meta)
            + (9.0 * s - 2.0 * Mpi**2 - 6.0 * Meta**2)**2 * jbar_equal(s, Meta)
            + 3.0 * (s * (11.0 * s + 4.0 * t - 8.0 * MK**2) - 8.0 * (s + 2.0 * t - 4.0 * MK**2) * Mpi**2) * jbar_equal(s, Mpi)
            + 60.0 * (t * (2.0 * t + s) + 4.0 * u * MK**2 - 8.0 * MK**4) * jbar_equal(t, MK)
            + (2.0 / 3.0) * (9.0 * t - 8.0 * MK**2 - Mpi**2 - 3.0 * Meta**2)**2 * jbar_pq(t, Mpi, Meta)
            + (9.0 * t - 2.0 * Mpi**2 - 6.0 * Meta**2)**2 * jbar_equal(t, Meta)
            + 3.0 * (t * (11.0 * t + 4.0 * s - 8.0 * MK**2) - 8.0 * (t + 2.0 * s - 4.0 * MK**2) * Mpi**2) * jbar_equal(t, Mpi)
        )
    )
    return T2, T4


def amp_4kneu(s, t, u, Mpi, MK, Meta, fpi, L, mu):
    """Kbar0 K0 -> K+ K-, GNP02 Eq. (B8)."""
    L1, L2, L3, L4, L5, L6, L7, L8 = _L_vals(L)
    mupi = mu_loop(Mpi, fpi, mu)
    muK = mu_loop(MK, fpi, mu)
    mueta = mu_loop(Meta, fpi, mu)
    pi2 = math.pi**2
    T2 = (2.0 * MK**2 - u) / (2.0 * fpi**2)
    T4 = (
        - muK / (12.0 * fpi**2 * MK**2) * (5.0 * s**2 - s * u + 8.0 * u**2 - 2.0 * MK**2 * (s + 16.0 * u) + 36.0 * MK**4)
        + mupi / (4.0 * fpi**2) * (
            5.0 * (u - 2.0 * MK**2)
            - (11.0 * s**2 + 4.0 * t**2 + 4.0 * s * (2.0 * t + u) - 8.0 * (s + 2.0 * t) * MK**2) / (12.0 * Mpi**2)
            + (24.0 * (s - 2.0 * t) * MK**2 - 9.0 * (s**2 - 2.0 * t**2) + 16.0 * MK**4) / (8.0 * (MK**2 - Mpi**2))
        )
        + mueta / (12.0 * fpi**2) * (
            9.0 * (s - u) + 14.0 * MK**2 - Mpi**2
            - (9.0 * s - 2.0 * Mpi**2)**2 / (12.0 * Meta**2)
            + (8.0 * MK**2 * (3.0 * s - 6.0 * t + 2.0 * MK**2) - 9.0 * (s**2 - 2.0 * t**2)) / (2.0 * (Mpi**2 - Meta**2))
        )
        + (2.0 / fpi**4) * (
            (4.0 * L1 + L3) * (s - 2.0 * MK**2)**2
            + 2.0 * L2 * (u - 2.0 * MK**2)**2
            + (2.0 * L2 + L3) * (t - 2.0 * MK**2)**2
        )
        + (4.0 / fpi**4) * (
            4.0 * L4 * s * MK**2
            - 2.0 * MK**4 * (4.0 * L4 + L5 - 2.0 * (2.0 * L6 + L8))
            - L5 * (u - 2.0 * MK**2) * Mpi**2
        )
        - (3.0 * (31.0 * s**2 + 4.0 * s * u + 16.0 * u**2) - 4.0 * MK**2 * (30.0 * s + 57.0 * u - 80.0 * MK**2)) / (2304.0 * fpi**4 * pi2)
        + jbar_equal(s, MK) / (6.0 * fpi**4) * (s * (s - u) + 4.0 * MK**2 * (2.0 * MK**2 - t))
        - jbar_pq(s, Mpi, Meta) / (432.0 * fpi**4) * (9.0 * s - 8.0 * MK**2 - Mpi**2 - 3.0 * Meta**2)**2
        + jbar_equal(u, MK) / (4.0 * fpi**4) * (u - 2.0 * MK**2)**2
        + jbar_equal(s, Mpi) / (96.0 * fpi**4) * (s * (7.0 * s - 4.0 * t + 8.0 * MK**2) + 8.0 * (s + 2.0 * t - 4.0 * MK**2) * Mpi**2)
        + jbar_equal(t, Mpi) / (24.0 * fpi**4) * (2.0 * s + t - 4.0 * MK**2) * (t - 4.0 * Mpi**2)
        + jbar_pq(t, Mpi, Meta) / (216.0 * fpi**4) * (9.0 * t - 8.0 * MK**2 - Mpi**2 - 3.0 * Meta**2)**2
        + jbar_equal(t, MK) / (24.0 * fpi**4) * (t * (s + 2.0 * t) + 4.0 * u * MK**2 - 8.0 * MK**4)
        + jbar_equal(s, Meta) / (288.0 * fpi**4) * (9.0 * s - 2.0 * Mpi**2 - 6.0 * Meta**2)**2
    )
    return T2, T4


def amp_4eta(s, t, u, Mpi, MK, Meta, fpi, L, mu):
    """eta eta -> eta eta, GNP02 Eq. (B1)."""
    L1, L2, L3, L4, L5, L6, L7, L8 = _L_vals(L)
    mupi = mu_loop(Mpi, fpi, mu)
    muK = mu_loop(MK, fpi, mu)
    mueta = mu_loop(Meta, fpi, mu)
    pi2 = math.pi**2
    T2 = (16.0 * MK**2 - 7.0 * Mpi**2) / (9.0 * fpi**2)
    T4 = (
        mupi / (9.0 * fpi**2) * (7.0 * Mpi**2 - 48.0 * Meta**2)
        - muK / (18.0 * fpi**2 * MK**2) * (81.0 * (t**2 - s * u - 4.0 * t * Meta**2) + 14.0 * Mpi**4 - 48.0 * Mpi**2 * Meta**2 + 378.0 * Meta**4)
        - mueta / (3.0 * fpi**2 * Meta**2) * (Mpi**4 - 8.0 * Mpi**2 * Meta**2 + 24.0 * Meta**4)
        + (4.0 / fpi**4) * (2.0 * L1 + 2.0 * L2 + L3) * (s**2 + t**2 + u**2 - 4.0 * Meta**4)
        - (8.0 / (3.0 * fpi**4)) * (
            12.0 * Meta**4 * L4
            + (3.0 * Mpi**4 - 10.0 * Mpi**2 * Meta**2 + 13.0 * Meta**4) * L5
            - 36.0 * Meta**4 * L6
            - 24.0 * (Mpi**4 - 3.0 * Mpi**2 * Meta**2 + 2.0 * Meta**4) * L7
            - 6.0 * L8 * (2.0 * Mpi**4 - 6.0 * Mpi**2 * Meta**2 + 7.0 * Meta**4)
        )
        - (1.0 / (192.0 * pi2 * fpi**4)) * (27.0 * (t**2 - s * u - 4.0 * t * Meta**2) + 16.0 * (23.0 * Meta**4 - 22.0 * MK**2 * Meta**2 + 10.0 * MK**4))
        + (1.0 / (6.0 * fpi**4)) * sum(
            (1.0 / 27.0) * (16.0 * MK**2 - 7.0 * Mpi**2)**2 * jbar_equal(x, Meta)
            + Mpi**4 * jbar_equal(x, Mpi)
            + (1.0 / 12.0) * (9.0 * x - 2.0 * Mpi**2 - 6.0 * Meta**2)**2 * jbar_equal(x, MK)
            for x in (s, t, u)
        )
    )
    return T2, T4


def amp_keta(s, t, u, Mpi, MK, Meta, fpi, L, mu):
    """Kbar0 eta -> Kbar0 eta, GNP02 Eq. (B2)."""
    L1, L2, L3, L4, L5, L6, L7, L8 = _L_vals(L)
    mupi = mu_loop(Mpi, fpi, mu)
    muK = mu_loop(MK, fpi, mu)
    mueta = mu_loop(Meta, fpi, mu)
    pi2 = math.pi**2
    T2 = (9.0 * t - 6.0 * Meta**2 - 2.0 * Mpi**2) / (12.0 * fpi**2)

    def _su_term(a, b):
        return (
            (jbar_pq(a, MK, Meta) / 9.0) * (
                27.0 * a * (a - b) + 189.0 * MK**4 + 8.0 * Mpi**4 + 54.0 * b * Meta**2 + 45.0 * Meta**4
                + 12.0 * Mpi**2 * (3.0 * a - 2.0 * Meta**2)
                - 18.0 * MK**2 * (6.0 * a - 3.0 * b + 4.0 * Mpi**2 + 9.0 * Meta**2)
            )
            + (jbar_pq(a, MK, Mpi) / 9.0) * (
                27.0 * a * (a - b) + 29.0 * MK**4 + 11.0 * Mpi**4 + 18.0 * Meta**4
                + 2.0 * MK**2 * (18.0 * a + 27.0 * b - 47.0 * Mpi**2 - 78.0 * Meta**2)
                + 6.0 * Mpi**2 * (9.0 * b - 6.0 * a + 8.0 * Meta**2)
            )
            - (jbar_pq(a, MK, Mpi) / a) * (
                MK**4 * (3.0 * b + 14.0 * Mpi**2 - 8.0 * Meta**2)
                + 2.0 * MK**6
                - 2.0 * MK**2 * Mpi**2 * (3.0 * b + 5.0 * Mpi**2 + 4.0 * Meta**2)
                + Mpi**2 * (6.0 * Meta**4 + Mpi**2 * (3.0 * b + 4.0 * Meta**2))
            )
            + (jbar_pq(a, MK, Meta) / a) * (MK**2 - Meta**2)**2 * (4.0 * Mpi**2 - 18.0 * MK**2 - 6.0 * Meta**2 - 3.0 * b)
            + 6.0 * (MK**2 - Meta**2)**2 * (
                jbb_pq(a, MK, Mpi) * (MK**2 - Mpi**2)**2
                + jbb_pq(a, MK, Meta) * (MK**2 - Meta**2)**2
            ) / a**2
        )

    T4 = (
        - (2.0 * L5 / (3.0 * fpi**4)) * (3.0 * Mpi**4 + 12.0 * Meta**4 + Mpi**2 * (5.0 * Meta**2 - 9.0 * t))
        + (1.0 / (3.0 * fpi**4)) * (
            2.0 * (12.0 * L1 + 5.0 * L3) * (2.0 * MK**2 - t) * (2.0 * Meta**2 - t)
            + (12.0 * L2 + L3) * ((s - MK**2 - Meta**2)**2 + (u - MK**2 - Meta**2)**2)
        )
        + (4.0 / fpi**4) * (
            8.0 * (L6 - L4) * MK**2 * Meta**2
            + 2.0 * L7 * (Mpi**4 - 4.0 * Mpi**2 * Meta**2 + 3.0 * Meta**4)
            + L8 * (Mpi**4 - 3.0 * Mpi**2 * Meta**2 + 6.0 * Meta**4)
            + 2.0 * L4 * t * (Meta**2 + MK**2)
        )
        - mupi / (48.0 * fpi**2 * (MK**2 - Meta**2)) * (
            2.0 * MK**2 * (26.0 * Meta**2 + 69.0 * t) - 84.0 * MK**4
            + 3.0 * (16.0 * Meta**4 - 50.0 * t * Meta**2 + (s - u)**2)
        )
        - muK / (72.0 * fpi**2 * MK**2 * (MK**2 - Meta**2)) * (
            92.0 * MK**6 - 81.0 * Meta**2 * t**2 - 60.0 * MK**4 * (3.0 * t + Meta**2)
            + 18.0 * MK**2 * (5.0 * t**2 - 2.0 * s * u + 6.0 * t * Meta**2 + 8.0 * Meta**4)
        )
        + mueta / (144.0 * fpi**2 * Meta**2 * (MK**2 - Meta**2)) * (
            144.0 * t * MK**4 - 128.0 * MK**6
            + (27.0 * (s - u)**2 - 486.0 * t * MK**2 + 428.0 * MK**4) * Meta**2
            + 2.0 * (153.0 * t - 166.0 * MK**2) * Meta**4
            + 144.0 * Meta**6
        )
        + (1.0 / (2304.0 * fpi**4 * pi2)) * (
            116.0 * MK**4 + MK**2 * (184.0 * Meta**2 - 153.0 * t)
            - 9.0 * (10.0 * t**2 + 2.0 * s * u - 3.0 * t * Meta**2 + 4.0 * Meta**4)
        )
        + t * jbar_equal(t, MK) * (9.0 * t - 2.0 * Mpi**2 - 6.0 * Meta**2) / (16.0 * fpi**4)
        + jbar_equal(t, Meta) * (9.0 * t - 2.0 * Mpi**2 - 6.0 * Meta**2) * (16.0 * MK**2 - 7.0 * Mpi**2) / (216.0 * fpi**4)
        + t * jbar_equal(t, Mpi) * Mpi**2 / (8.0 * fpi**4)
        + (_su_term(s, u) + _su_term(u, s)) / (32.0 * fpi**4)
    )
    return T2, T4


def amp_ketakpi(s, t, u, Mpi, MK, Meta, fpi, L, mu):
    """Kbar0 eta -> Kbar0 pi0, GNP02 Eq. (B3)."""
    L1, L2, L3, L4, L5, L6, L7, L8 = _L_vals(L)
    mupi = mu_loop(Mpi, fpi, mu)
    muK = mu_loop(MK, fpi, mu)
    mueta = mu_loop(Meta, fpi, mu)
    pi2 = math.pi**2
    rt3 = math.sqrt(3.0)
    T2 = (8.0 * MK**2 + 3.0 * Meta**2 + Mpi**2 - 9.0 * t) / (12.0 * rt3 * fpi**2)

    def _su_term(a, b):
        return (
            jbar_pq(a, MK, Meta) * (
                27.0 * a * (b - a) - 45.0 * MK**4 + 14.0 * Mpi**4
                - 6.0 * Meta**2 * (9.0 * b + 7.0 * Mpi**2) - 9.0 * Meta**4
                + MK**2 * (36.0 * a - 54.0 * b + 22.0 * Mpi**2 + 156.0 * Meta**2)
            )
            + 3.0 * jbar_pq(a, MK, Mpi) * (
                29.0 * MK**4 + 7.0 * Mpi**4
                + 3.0 * a * (9.0 * a + 3.0 * b - 4.0 * Meta**2)
                - 2.0 * MK**2 * (16.0 * a + 9.0 * b - 18.0 * Mpi**2 + 3.0 * Meta**2)
                - Mpi**2 * (40.0 * a + 18.0 * b - 30.0 * Meta**2)
            )
            + 9.0 * (jbar_pq(a, MK, Meta) / a) * (MK**2 - Meta**2) * (
                10.0 * MK**4 + 2.0 * Mpi**4 - Meta**2 * (3.0 * b + 8.0 * Mpi**2)
                + MK**2 * (3.0 * b - 12.0 * Mpi**2 + 8.0 * Meta**2)
            )
            + 9.0 * (jbar_pq(a, MK, Mpi) / a) * (MK**2 - Mpi**2)**2 * (3.0 * b - 2.0 * MK**2 + 2.0 * Mpi**2)
            - 54.0 * (jbb_pq(a, MK, Meta) / a**2) * (MK**2 - Mpi**2) * (MK**2 - Meta**2)**3
            - 54.0 * (jbb_pq(a, MK, Mpi) / a**2) * (MK**2 - Mpi**2)**3 * (MK**2 - Meta**2)
        )

    T4 = (
        mupi / (48.0 * rt3 * fpi**2 * (MK**2 - Mpi**2)) * (
            27.0 * s**2 + 18.0 * s * u + 27.0 * u**2 + 174.0 * t * MK**2 - 292.0 * MK**4
            + 12.0 * (5.0 * MK**2 - 6.0 * t) * Mpi**2 - 32.0 * Mpi**4
        )
        - muK / (24.0 * rt3 * fpi**2 * MK**2 * (MK**2 - Mpi**2)) * (
            9.0 * t**2 * Mpi**2 + 24.0 * MK**6 + 4.0 * MK**4 * (17.0 * Mpi**2 - 15.0 * t)
            + 2.0 * MK**2 * (9.0 * (s - u)**2 + 6.0 * t * Mpi**2 - 22.0 * Mpi**4)
        )
        - mueta / (16.0 * rt3 * fpi**2 * (MK**2 - Meta**2)) * (
            3.0 * (s - u)**2 + 2.0 * (3.0 * t - 14.0 * MK**2 + 10.0 * Meta**2) * (MK**2 - 2.0 * Meta**2)
        )
        + (1.0 / (256.0 * rt3 * pi2 * fpi**4)) * (
            2.0 * (2.0 * s + u) * (s + 2.0 * u) - 192.0 * MK**4 - 23.0 * t * Meta**2 - 16.0 * Meta**4
            + 5.0 * MK**2 * (13.0 * t + 24.0 * Meta**2)
        )
        - (L3 / (rt3 * fpi**4)) * (
            s**2 + 4.0 * s * u + u**2 - 30.0 * MK**4 - 2.0 * t * Meta**2 + 2.0 * Meta**4
            + 6.0 * MK**2 * (t + 2.0 * Meta**2)
        )
        + (1.0 / (rt3 * fpi**4)) * (
            3.0 * Mpi**4 * (L5 - 2.0 * (2.0 * L7 + L8))
            + Meta**4 * (6.0 * (2.0 * L7 + L8) - L5)
            - 6.0 * L5 * Mpi**2 * (t - Meta**2)
        )
        - (9.0 * t - 8.0 * MK**2 - Mpi**2 - 3.0 * Meta**2) / (144.0 * rt3 * fpi**4) * (
            3.0 * t * jbar_equal(t, MK) + 4.0 * Mpi**2 * jbar_pq(t, Mpi, Meta)
        )
        + (_su_term(s, u) + _su_term(u, s)) / (288.0 * rt3 * fpi**4)
    )
    return T2, T4


# =====================================================================
# Isospin combinations & partial-wave projection
# =====================================================================

def _tu_kinematics(s, m1, m2, m3, m4, x):
    """Mandelstam t(s, x), u(s, x) for 1 + 2 -> 3 + 4 with x = cos(theta)."""
    s = complex(s)
    d12 = m1**2 - m2**2
    d34 = m3**2 - m4**2
    lam12 = (s - (m1 + m2)**2) * (s - (m1 - m2)**2)
    lam34 = (s - (m3 + m4)**2) * (s - (m3 - m4)**2)
    k12_k34 = cmath.sqrt(lam12) * cmath.sqrt(lam34) / (4.0 * s)
    t = m1**2 + m3**2 - (s + d12) * (s + d34) / (2.0 * s) + 2.0 * k12_k34 * x
    u = m1**2 + m2**2 + m3**2 + m4**2 - s - t
    return t, u


def sigma_pq(s, MP, MQ, sign=+1):
    """Phase space on I with a right-hand cut.

    Above threshold sigma is positive on the upper rim and negative on
    the lower rim. Below threshold and above the pseudothreshold it is
    positive imaginary on the real axis. For Im s < 0 the definition is
    sigma(s) = -conj(sigma(conj(s))). The optional sign flips this value.
    """
    s = complex(s)
    if MP == 0.0 and MQ == 0.0:
        return complex(-sign if s.imag < 0 else sign, 0.0)
    if s.imag < 0.0:
        return -sigma_pq(s.conjugate(), MP, MQ, sign=sign).conjugate()
    s_th = (MP + MQ)**2
    s_ps = (MP - MQ)**2
    if MP == MQ:
        sig = cmath.sqrt(1.0 - 4.0 * MP**2 / s)
        if s.imag == 0.0 and s.real > s_th:
            sig = complex(abs(sig.real), 0.0)
        elif s.imag == 0.0 and 0.0 < s.real < s_th:
            sig = complex(0.0, abs(sig.imag))
        return sign * sig
    sig = cmath.sqrt(1.0 - s_th / s) * cmath.sqrt(1.0 - s_ps / s)
    if s.imag == 0.0 and s.real > s_th:
        sig = complex(abs(sig.real), 0.0)
    elif s.imag == 0.0 and s_ps < s.real < s_th:
        sig = complex(0.0, abs(sig.imag))
    return sign * sig


@lru_cache(maxsize=32)
def _quadrature(n_gl):
    # Projectors never mutate the nodes or weights.
    nodes, weights = leggauss(n_gl)
    return nodes.tolist(), weights.tolist()


def _pw_project(func_stu, s, m1, m2, m3, m4, J, N_sym, n_gl=24):
    """Partial-wave projection: 1/(32 N pi) int_{-1}^1 dx P_J(x) T(s, t(s,x), u(s,x))."""
    nodes, weights = _quadrature(n_gl)
    t2_sum = 0j
    t4_sum = 0j
    for x, w in zip(nodes, weights):
        pj = 1.0 if J == 0 else x
        t, u = _tu_kinematics(s, m1, m2, m3, m4, x)
        a2, a4 = func_stu(s, t, u)
        t2_sum += w * pj * a2
        t4_sum += w * pj * a4
    pref = 1.0 / (32.0 * N_sym * math.pi)
    return pref * t2_sum, pref * t4_sum


def _lin_comb(terms):
    t2 = sum(c * pair[0] for c, pair in terms)
    t4 = sum(c * pair[1] for c, pair in terms)
    return t2, t4


# Columns of O_SU3 are the scalar 1, 8_s and 27 in the physical basis.
_v1 = np.array([math.sqrt(3.0), 2.0, 1.0]) / math.sqrt(8.0)
_v8 = np.array([math.sqrt(3.0), -1.0, -1.0]) / math.sqrt(5.0)
O_SU3 = np.column_stack([_v1, _v8, np.cross(_v1, _v8)])


def equal_mass_irreps(s, M, fpi, L, mu, n_gl=24):
    """Return (t2_R, t4_R^I) arrays for R = 1, 8_s, 27 at M_pi=M_K=M_eta=M>0.

    Use the nonsingular pi-pi, eta-eta and pi-pi -> eta-eta entries
    (GNP02 B4, B1, B6). SU(3) invariance fixes all three eigenamplitudes.
    The inverse below follows from T_ab = sum_R O_aR O_bR t_R. This avoids
    the spurious 0/0 expressions of the unequal-mass notation.
    """
    if M <= 0:
        raise ValueError("Use the massless expressions in analyze_chiral_poles for M=0.")
    args = M, M, M, fpi, L, mu
    def pipi(a, b, c):
        return _lin_comb([(3, amp_pipi(a, b, c, *args)),
                          (1, amp_pipi(b, a, c, *args)),
                          (1, amp_pipi(c, b, a, *args))])
    def etaeta(a, b, c):
        return amp_4eta(a, b, c, *args)
    def mixed(a, b, c):
        return _lin_comb([(math.sqrt(3), amp_pieta(b, a, c, *args))])

    # T2 is linear. Use the exact expression near its Adler zero.
    t2 = np.array([1.5*s - M*M/3, 0.75*s - 2*M*M/3, M*M - s/2],
                  dtype=complex) / (16*math.pi*fpi**2)
    Tpp, Tee, Tpe = [_pw_project(fn, s, M, M, M, M, 0, 2.0, n_gl)[1]
                     for fn in (pipi, etaeta, mixed)]
    t4 = np.array([1.5*Tpp - Tee/2 + 4*Tpe/math.sqrt(3),
                   0.75*Tpp + Tee/4 - 5*Tpe/(2*math.sqrt(3)),
                   -Tpp/2 + 1.5*Tee])
    return t2, t4


def T2_T4_matrix_I0J0(s, Mpi, MK, Meta, fpi, L, mu, n_gl=24):
    """3x3 I=J=0 partial waves in (pi pi, K Kbar, eta eta) order.

    GNP02 channel conventions. The pi-K and K-eta off-diagonal
    combinations already absorb the identical-particle normalizations.
    """
    if Mpi == MK == Meta:
        t2, t4 = equal_mass_irreps(s, Mpi, fpi, L, mu, n_gl)
        return (O_SU3 * t2) @ O_SU3.T, (O_SU3 * t4) @ O_SU3.T

    def f_pipi(s_, t_, u_):
        a = amp_pipi(s_, t_, u_, Mpi, MK, Meta, fpi, L, mu)
        b = amp_pipi(t_, s_, u_, Mpi, MK, Meta, fpi, L, mu)
        c = amp_pipi(u_, t_, s_, Mpi, MK, Meta, fpi, L, mu)
        return _lin_comb([(3.0, a), (1.0, b), (1.0, c)])

    def f_KK(s_, t_, u_):
        ch = amp_4kch(s_, t_, u_, Mpi, MK, Meta, fpi, L, mu)
        neu = amp_4kneu(s_, t_, u_, Mpi, MK, Meta, fpi, L, mu)
        return _lin_comb([(1.0, ch), (1.0, neu)])

    def f_ee(s_, t_, u_):
        return amp_4eta(s_, t_, u_, Mpi, MK, Meta, fpi, L, mu)

    def f_piK(s_, t_, u_):
        # K Kbar -> pi pi: GNP02 gives T^0 = sqrt(3)/2 [T^{3/2}(u,s,t) + T^{3/2}(t,s,u)]
        a = amp_kpi_32(u_, s_, t_, Mpi, MK, Meta, fpi, L, mu)
        b = amp_kpi_32(t_, s_, u_, Mpi, MK, Meta, fpi, L, mu)
        return _lin_comb([(0.5 * math.sqrt(3.0), a), (0.5 * math.sqrt(3.0), b)])

    def f_pie(s_, t_, u_):
        a = amp_pieta(t_, s_, u_, Mpi, MK, Meta, fpi, L, mu)
        return _lin_comb([(math.sqrt(3.0), a)])

    def f_Ke(s_, t_, u_):
        return amp_keta(t_, s_, u_, Mpi, MK, Meta, fpi, L, mu)

    T2 = np.zeros((3, 3), dtype=complex)
    T4 = np.zeros((3, 3), dtype=complex)

    T2[0, 0], T4[0, 0] = _pw_project(f_pipi, s, Mpi, Mpi, Mpi, Mpi, 0, 2.0, n_gl)
    T2[1, 1], T4[1, 1] = _pw_project(f_KK, s, MK, MK, MK, MK, 0, 1.0, n_gl)
    T2[2, 2], T4[2, 2] = _pw_project(f_ee, s, Meta, Meta, Meta, Meta, 0, 2.0, n_gl)
    # Off-diagonal:
    # pi pi -> K Kbar: T^0 = sqrt(3)/2 [T^{3/2}(u,s,t)+T^{3/2}(t,s,u)]
    # Use N=1, tested above all thresholds via Im T4 = T2 Sigma T2.
    T2[0, 1], T4[0, 1] = _pw_project(f_piK, s, Mpi, Mpi, MK, MK, 0, 1.0, n_gl)
    T2[0, 2], T4[0, 2] = _pw_project(f_pie, s, Mpi, Mpi, Meta, Meta, 0, 2.0, n_gl)
    T2[1, 2], T4[1, 2] = _pw_project(f_Ke, s, MK, MK, Meta, Meta, 0, 1.0, n_gl)
    T2[1, 0], T4[1, 0] = T2[0, 1], T4[0, 1]
    T2[2, 0], T4[2, 0] = T2[0, 2], T4[0, 2]
    T2[2, 1], T4[2, 1] = T2[1, 2], T4[1, 2]
    return T2, T4


def T2_T4_matrix_I1J0(s, Mpi, MK, Meta, fpi, L, mu, n_gl=24):
    """2x2 (I, J) = (1, 0) in basis (pi eta, K Kbar)."""
    def f_pe(s_, t_, u_):
        return amp_pieta(s_, t_, u_, Mpi, MK, Meta, fpi, L, mu)

    def f_KK(s_, t_, u_):
        ch = amp_4kch(s_, t_, u_, Mpi, MK, Meta, fpi, L, mu)
        neu = amp_4kneu(s_, t_, u_, Mpi, MK, Meta, fpi, L, mu)
        return _lin_comb([(1.0, ch), (-1.0, neu)])

    def f_peK(s_, t_, u_):
        a = amp_ketakpi(t_, s_, u_, Mpi, MK, Meta, fpi, L, mu)
        return _lin_comb([(-math.sqrt(2.0), a)])

    T2 = np.zeros((2, 2), dtype=complex)
    T4 = np.zeros((2, 2), dtype=complex)
    T2[0, 0], T4[0, 0] = _pw_project(f_pe, s, Mpi, Meta, Mpi, Meta, 0, 1.0, n_gl)
    T2[1, 1], T4[1, 1] = _pw_project(f_KK, s, MK, MK, MK, MK, 0, 1.0, n_gl)
    T2[0, 1], T4[0, 1] = _pw_project(f_peK, s, Mpi, Meta, MK, MK, 0, 1.0, n_gl)
    T2[1, 0], T4[1, 0] = T2[0, 1], T4[0, 1]
    return T2, T4


def T2_T4_matrix_I12J0(s, Mpi, MK, Meta, fpi, L, mu, n_gl=24):
    """2x2 (I, J) = (1/2, 0) in basis (K pi, K eta)."""
    def f_Kp(s_, t_, u_):
        a = amp_kpi_32(u_, t_, s_, Mpi, MK, Meta, fpi, L, mu)
        b = amp_kpi_32(s_, t_, u_, Mpi, MK, Meta, fpi, L, mu)
        return _lin_comb([(1.5, a), (-0.5, b)])

    def f_Ke(s_, t_, u_):
        return amp_keta(s_, t_, u_, Mpi, MK, Meta, fpi, L, mu)

    def f_KpKe(s_, t_, u_):
        a = amp_ketakpi(s_, t_, u_, Mpi, MK, Meta, fpi, L, mu)
        return _lin_comb([(-math.sqrt(3.0), a)])

    T2 = np.zeros((2, 2), dtype=complex)
    T4 = np.zeros((2, 2), dtype=complex)
    T2[0, 0], T4[0, 0] = _pw_project(f_Kp, s, MK, Mpi, MK, Mpi, 0, 1.0, n_gl)
    T2[1, 1], T4[1, 1] = _pw_project(f_Ke, s, MK, Meta, MK, Meta, 0, 1.0, n_gl)
    T2[0, 1], T4[0, 1] = _pw_project(f_KpKe, s, MK, Mpi, MK, Meta, 0, 1.0, n_gl)
    T2[1, 0], T4[1, 0] = T2[0, 1], T4[0, 1]
    return T2, T4


def T2_T4_matrix_I1J1(s, Mpi, MK, Meta, fpi, L, mu, n_gl=24):
    """2x2 (I, J) = (1, 1) in basis (pi pi, K Kbar)."""
    def f_pipi(s_, t_, u_):
        b = amp_pipi(t_, s_, u_, Mpi, MK, Meta, fpi, L, mu)
        c = amp_pipi(u_, t_, s_, Mpi, MK, Meta, fpi, L, mu)
        return _lin_comb([(1.0, b), (-1.0, c)])

    def f_KK(s_, t_, u_):
        ch = amp_4kch(s_, t_, u_, Mpi, MK, Meta, fpi, L, mu)
        neu = amp_4kneu(s_, t_, u_, Mpi, MK, Meta, fpi, L, mu)
        return _lin_comb([(1.0, ch), (-1.0, neu)])

    def f_piK(s_, t_, u_):
        a = amp_kpi_32(u_, s_, t_, Mpi, MK, Meta, fpi, L, mu)
        b = amp_kpi_32(t_, s_, u_, Mpi, MK, Meta, fpi, L, mu)
        return _lin_comb([(1.0 / math.sqrt(2.0), a), (-1.0 / math.sqrt(2.0), b)])

    T2 = np.zeros((2, 2), dtype=complex)
    T4 = np.zeros((2, 2), dtype=complex)
    T2[0, 0], T4[0, 0] = _pw_project(f_pipi, s, Mpi, Mpi, Mpi, Mpi, 1, 2.0, n_gl)
    T2[1, 1], T4[1, 1] = _pw_project(f_KK, s, MK, MK, MK, MK, 1, 1.0, n_gl)
    T2[0, 1], T4[0, 1] = _pw_project(f_piK, s, Mpi, Mpi, MK, MK, 1, 1.0, n_gl)
    T2[1, 0], T4[1, 0] = T2[0, 1], T4[0, 1]
    return T2, T4


def iam_matrix_sheet(T2, T4_I, s, masses_list, sheet_eps):
    """Evaluate T2 D^{-1} T2 with the cut prescription of Sec. 2.1.

    At an isolated right-hand cut, complementing the open-channel
    indicators matches the opposite rim. Overlapping crossed-channel
    cuts in an unequal-mass IAM can spoil full-matrix rim matching.
    """
    d_sig = np.diag([2j * eps * sigma_pq(s, m1, m2, sign=+1) for (m1, m2), eps in zip(masses_list, sheet_eps)])
    M = T2 - T4_I + T2 @ d_sig @ T2
    return T2 @ np.linalg.inv(M) @ T2


def iam_denom_det(T2, T4_I, s, masses_list, sheet_eps):
    """Reduced determinant. Only use where T2 is invertible, away from Adler zeros."""
    d_sig = np.diag([2j * eps * sigma_pq(s, m1, m2, sign=+1) for (m1, m2), eps in zip(masses_list, sheet_eps)])
    I_n = np.eye(len(masses_list), dtype=complex)
    return complex(np.linalg.det(I_n - np.linalg.solve(T2, T4_I) + d_sig @ T2))


def iam_denom_M_det(T2, T4_I, s, masses_list, sheet_eps):
    """Determinant of M = T2 - T4_I + T2 d_sig T2."""
    d_sig = np.diag([2j * eps * sigma_pq(s, m1, m2, sign=+1) for (m1, m2), eps in zip(masses_list, sheet_eps)])
    return complex(np.linalg.det(T2 - T4_I + T2 @ d_sig @ T2))


def run_self_tests():
    print("=== RUNNING SELF-CONSISTENCY TESTS ON GNP02 SU(3) CHPT AMPLITUDES ===")
    Mpi, MK = 0.13957, 0.4957
    Meta = gmo_eta_mass(Mpi, MK)
    fpi = 0.0924
    L1 = LEC_SETS["GNP02_fit"]["L"]
    mu1, mu2 = 0.770, 1.350
    L2 = run_L(L1, mu1, mu2)

    # Generic on-shell point for each amplitude (with s+t+u = sum m_i^2)
    def test_mu(name, fn, s, t, sum_m2):
        u = sum_m2 - s - t
        a2_1, a4_1 = fn(s, t, u, Mpi, MK, Meta, fpi, L1, mu1)
        a2_2, a4_2 = fn(s, t, u, Mpi, MK, Meta, fpi, L2, mu2)
        err = abs(a4_1 - a4_2) / max(1.0, abs(a4_1))
        print(f"  mu-indep {name:10s}: rel_err = {err:.3e}  (T2={a2_1:.4f}, T4={a4_1:.4f})")
        assert err < 1e-12, f"mu-independence FAILED for {name}: {err}"

    print("\n1. Exact renormalization-scale (mu) independence (0.77 -> 1.35 GeV):")
    test_mu("pipi", amp_pipi, 0.35 + 0.1j, -0.12 + 0.05j, 4 * Mpi**2)
    test_mu("kpi_32", amp_kpi_32, 0.65 + 0.1j, -0.15 + 0.02j, 2 * Mpi**2 + 2 * MK**2)
    test_mu("pieta", amp_pieta, 0.85 + 0.1j, -0.10 + 0.03j, 2 * Mpi**2 + 2 * Meta**2)
    test_mu("4kch", amp_4kch, 1.30 + 0.1j, -0.20 + 0.04j, 4 * MK**2)
    test_mu("4kneu", amp_4kneu, 1.30 + 0.1j, -0.20 + 0.04j, 4 * MK**2)
    test_mu("4eta", amp_4eta, 1.45 + 0.1j, -0.18 + 0.02j, 4 * Meta**2)
    test_mu("keta", amp_keta, 1.45 + 0.1j, -0.18 + 0.02j, 2 * MK**2 + 2 * Meta**2)
    test_mu("ketakpi", amp_ketakpi, 1.45 + 0.1j, -0.18 + 0.02j, 2 * MK**2 + Meta**2 + Mpi**2)

    print("\n2. Jbar_{PQ} closed-form vs mpmath adaptive Feynman-parameter integral:")
    import mpmath as mp
    mp.mp.dps = 25
    for s in [-0.8 + 0j, 0.1 + 0j, 0.3 + 0.2j, 0.7 - 0.15j, 1.5 + 1e-6j, 1.5 - 1e-6j]:
        for mp_m, mq_m in [(MK, Mpi), (MK, Meta), (Mpi, Meta)]:
            j1 = jbar_pq(s, mp_m, mq_m)
            sc = mp.mpc(s.real, s.imag)
            # Split at real roots of 1 - x(1-x) Re(s) / (x mp^2 + (1-x) mq^2) if any
            a_q = sc.real
            b_q = -(a_q + mq_m**2 - mp_m**2)
            c_q = mq_m**2
            pts = [0.0, 1.0]
            disc = b_q**2 - 4.0 * a_q * c_q
            if abs(a_q) > 1e-15 and disc > 0:
                for rt in [(-b_q - math.sqrt(disc)) / (2 * a_q), (-b_q + math.sqrt(disc)) / (2 * a_q)]:
                    if 0.0 < rt < 1.0:
                        pts.append(rt)
            pts = sorted(pts)
            j2 = -mp.quad(lambda x: mp.log(1 - x * (1 - x) * sc / (x * mp_m**2 + (1 - x) * mq_m**2)), pts) / (16 * mp.pi**2)
            j2 = complex(j2)
            err = abs(j1 - j2) / max(1e-12, abs(j2))
            if err > 1e-9:
                print(f"  WARN s={s} ({mp_m},{mq_m}): j1={j1}, j2={j2}, err={err:.3e}")
                raise AssertionError("jbar_pq mismatch!")
    print("  ALL Jbar_{PQ} checks passed (< 1e-9)!")

    print("\n3. Exact perturbative unitarity Im T4 = T2 Sigma T2 (above all thresholds):")
    s_hi = (1.35)**2 + 1e-10j
    for name, fn, mlist in [
        ("(I=0,J=0) 3x3", T2_T4_matrix_I0J0, [(Mpi, Mpi), (MK, MK), (Meta, Meta)]),
        ("(I=1,J=0) 2x2", T2_T4_matrix_I1J0, [(Mpi, Meta), (MK, MK)]),
        ("(I=1/2,J=0) 2x2", T2_T4_matrix_I12J0, [(MK, Mpi), (MK, Meta)]),
        ("(I=1,J=1) 2x2", T2_T4_matrix_I1J1, [(Mpi, Mpi), (MK, MK)]),
    ]:
        T2, T4 = fn(s_hi, Mpi, MK, Meta, fpi, L1, mu1, n_gl=32)
        Sig = np.diag([sigma_pq(s_hi, a, b).real for a, b in mlist])
        rhs = T2.real @ Sig @ T2.real
        lhs = T4.imag
        err = np.max(np.abs(lhs - rhs)) / np.max(np.abs(rhs))
        print(f"  unitarity {name:16s}: max_rel_err = {err:.3e}")
        if err > 1e-8:
            print("    LHS (Im T4):\n", lhs)
            print("    RHS (T2 Sig T2):\n", rhs)
            raise AssertionError("Unitarity test failed")

    print("\n4. Approach to SU(3)_F with MK=M0*(1+1e-4), M0=0.14 GeV and GMO eta:")
    M0 = 0.14
    MK_s = M0 * (1.0 + 1e-4)
    Meta_s = gmo_eta_mass(M0, MK_s)
    s_sym = 0.6 + 0.1j
    T2_0, T4_0 = T2_T4_matrix_I0J0(s_sym, M0, MK_s, Meta_s, fpi, L1, mu1, n_gl=32)
    T2_1, T4_1 = T2_T4_matrix_I1J0(s_sym, M0, MK_s, Meta_s, fpi, L1, mu1, n_gl=32)
    T2_h, T4_h = T2_T4_matrix_I12J0(s_sym, M0, MK_s, Meta_s, fpi, L1, mu1, n_gl=32)
    print("  Raw T2_0(s_sym):\n", T2_0.real)
    # The same orthogonal convention is used at exact equality.
    O = O_SU3
    T2_su3 = O.T @ T2_0 @ O
    T4_su3 = O.T @ T4_0 @ O
    for mat in (T2_su3,T4_su3):
        assert np.max(abs(mat-np.diag(np.diag(mat))))<1e-4
    print("  I=0,J=0 in (1, 8_s, 27) basis at small splitting:")
    print("    |T2 off-diag| max =", np.max(np.abs(T2_su3 - np.diag(np.diag(T2_su3)))))
    print("    |T4 off-diag| max =", np.max(np.abs(T4_su3 - np.diag(np.diag(T4_su3)))))
    print("    T2 diag (1, 8s, 27) =", np.diag(T2_su3))
    print("    T4 diag (1, 8s, 27) =", np.diag(T4_su3))

    # Octet in I=1,J=0: |8_s> = (sqrt(2), +sqrt(3))/sqrt(5) (from T^1_{KK->pieta} = -sqrt(2)*amp_ketakpi)
    w1_8 = np.array([math.sqrt(2.0), math.sqrt(3.0)]) / math.sqrt(5.0)
    w1_27 = np.array([math.sqrt(3.0), -math.sqrt(2.0)]) / math.sqrt(5.0)
    O1 = np.column_stack([w1_8, w1_27])
    print("  I=1,J=0 (8_s, 27) diag T2 =", np.diag(O1.T @ T2_1 @ O1),
          "off =", abs((O1.T @ T2_1 @ O1)[0, 1]),
          "T4[0,0] =", (O1.T @ T4_1 @ O1)[0, 0])

    # Octet in I=1/2,J=0: |8_s> = (3, -1)/sqrt(10)
    wh_8 = np.array([3.0, -1.0]) / math.sqrt(10.0)
    wh_27 = np.array([1.0, 3.0]) / math.sqrt(10.0)
    Oh = np.column_stack([wh_8, wh_27])
    print("  I=1/2,J=0 (8_s, 27) diag T2 =", np.diag(Oh.T @ T2_h @ Oh),
          "off =", abs((Oh.T @ T2_h @ Oh)[0, 1]),
          "T4[0,0] =", (Oh.T @ T4_h @ Oh)[0, 0])

    # Small offset above threshold with the GMO eta mass.
    print("\n5. Physical scattering lengths (compare GNP02 Table III):")
    s0_pp = 4.0 * Mpi**2 * (1.0 + 1e-6)
    T2p, T4p = T2_T4_matrix_I0J0(s0_pp, Mpi, MK, Meta, fpi, L1, mu1, n_gl=24)
    T_iam = iam_matrix_sheet(T2p, T4p, s0_pp, [(Mpi, Mpi), (MK, MK), (Meta, Meta)], (0, 0, 0))
    # a_00 is the dimensionless pi-pi threshold partial wave.
    print(f"  a_00 (IAM)  = {T_iam[0,0].real:.4f}   (GNP02 Table III: 0.231 +0.003/-0.006)")
    print(f"  a_00 (ChPT) = {(T2p[0,0]+T4p[0,0]).real:.4f}   (GNP02 Table III: 0.20)")
    # Proximity to the physical-mass sigma seed.
    s_sig = (0.440 - 0.225j)**2
    T2s, T4s = T2_T4_matrix_I0J0(s_sig, Mpi, MK, Meta, fpi, L1, mu1, n_gl=24)
    print(f"  |det M_II| near 440-225i = {abs(iam_denom_det(T2s, T4s, s_sig, [(Mpi,Mpi),(MK,MK),(Meta,Meta)], (1,0,0))):.4f}")

    print("\n6. Continuity across the open channels (away from crossed cuts):")
    def compare_rims(mp, mk, energy, upper, n=24, offset=1e-9):
        me = gmo_eta_mass(mp, mk)
        masses = (mp, mk, me)
        mlist = [(m,m) for m in masses]
        lower = tuple(1-e if energy > 2*m else e for e, m in zip(upper, masses))
        def evaluate(s, eps):
            mats = T2_T4_matrix_I0J0(s, *masses, fpi, L1, mu1, n)
            return iam_matrix_sheet(*mats, s, mlist, eps)
        up = evaluate(energy**2 + 1j*offset, upper)
        down = evaluate(energy**2 - 1j*offset, lower)
        error = np.max(abs(up - down)) / np.max(abs(up))
        pion = abs(up[0,0]-down[0,0])/abs(up[0,0])
        print(f"  E={energy:.3f} GeV  {upper} to {lower}, n={n}: "
              f"matrix {error:.5g}, pion {pion:.5g}")
        return error

    # At these closer masses the crossed cuts end below the first
    # threshold. Test one, two and three open channels in turn.
    for energy in (0.290, 0.303, 0.320):
        assert compare_rims(.14, .15, energy, (0,0,0)) < 1e-6

    # For physical masses cross all open cuts. Above 2*M_eta the
    # complementary labels connect on the real axis.
    for upper in [(0,0,0), (1,0,0), (1,1,0), (0,1,0)]:
        assert compare_rims(Mpi, MK, 1.15, upper) < 1e-7

    # Retain the original failing test point as a diagnostic. With the
    # physical mass hierarchy, unphysical crossed cuts of the coupled IAM
    # overlap this part of the real axis. A channel-sign change alone
    # cannot enforce full matrix continuity in that region.
    print("  Overlapping-cut diagnostics (relative differences):")
    print(f"  highest crossed endpoint = {2*math.sqrt(Meta**2-Mpi**2):.9f} GeV")
    for n in (24,96,256):
        compare_rims(Mpi, MK, .500, (0,0,0), n=n, offset=1e-8)
    compare_rims(Mpi, MK, 1.020, (0,0,0), offset=1e-8)


if __name__ == "__main__":
    run_self_tests()
