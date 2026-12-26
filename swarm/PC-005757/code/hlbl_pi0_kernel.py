#!/usr/bin/env python3
"""Numerical quadrature for the pion-pole integral and its first variation.

Also compare selected published inputs. The two-dimensional extensions of
diagonal data are model exercises. For these exercises the BMW total TFF
is a reference shape for the connected leg, not a separate measurement of it.
"""
import csv
from functools import lru_cache
import json
import os
from pathlib import Path
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import curve_fit

# Physical constants (PDG / arXiv:2305.04570 / arXiv:2308.12458 conventions)
ALPHA_EM = 1.0 / 137.035999084
M_MU = 0.1056583755   # GeV
M_PI0 = 0.1349768     # GeV
F_PI = 0.092277       # GeV (FLAG/PDG isospin-symmetric)


# Table entries and their sources. The two-pole-shift comparison uses
# the published uncertainties. Only BMW extrapolates this term in a.
DATA = Path(__file__).resolve().parents[1] / "data"
PUBLISHED = json.loads((DATA / "published_inputs.json").read_text(encoding="utf-8"))
BMW25_DISC = PUBLISHED["BMW25"]["shift_continuum"]
MAINZ19_CENTRAL = PUBLISHED["Mainz19"]["shift_mass_fit"][0]
MAINZ19_DIFF = (MAINZ19_CENTRAL, abs(MAINZ19_CENTRAL) * PUBLISHED["Mainz19"]["assigned_relative_error"])
LIN25_64I_DISC = PUBLISHED["Lin25"]["shift_64I"]


def input_comparison():
    """Keep the original inverse-variance arithmetic as a sensitivity check."""
    values, errors = np.array([BMW25_DISC, MAINZ19_DIFF]).T
    weights = 1.0 / errors**2
    mean = float(np.average(values, weights=weights))
    error = float(1.0 / np.sqrt(weights.sum()))
    chi2 = float(np.sum(weights * (values - mean)**2))
    print(f"  BMW25 only continuum-extrapolated input, linearized: {values[0]:+.2f} +/- {errors[0]:.2f} x 10^-11")
    print(f"  Mainz19 non-extrapolated in a, with-minus-without: {values[1]:+.2f} +/- {errors[1]:.2f} x 10^-11")
    print(f"  Illustrative mixed average (diagonal errors): {mean:+.3f}({error:.3f}) "
          f"x 10^-11, chi2/dof={chi2:.2f}/1")
    return {"units": "1e-11", "bmw25_continuum_linearized": BMW25_DISC,
            "mainz19_no_continuum_extrapolation_with_minus_without": MAINZ19_DIFF,
            "lin25_64I_finite_a": LIN25_64I_DISC,
            "lin25_24D_point_finite_a": PUBLISHED["Lin25"]["shift_24D_point"],
            "lin25_24D_U1_finite_a": PUBLISHED["Lin25"]["shift_24D_U1"],
            "illustrative_mixed_average_BMW_Mainz":
                {"val": mean, "err": error, "chi2": chi2, "dof": 1,
                 "interpretation": "One continuum-extrapolated and one non-extrapolated input. "
                                   "Independent errors assumed. No continuum inference."}}


def ratio_pct(d, ed, c, ec):
    """100*d/c and first-order error, neglecting covariance."""
    return [100.0 * d / c, float(100.0 * np.hypot(ed / c, d * ec / c**2))]


def compare_24id_24d():
    """arXiv:2208.03834 Table III (eV) and 2411.06349v2 Table S I
    (10^-3 GeV^-1). Keep the decay amplitudes and on-shell TFF distinct.
    """
    inputs = {"christ_24ID_Im": PUBLISHED["Christ23"]["Im_d_ed_c_ec"],
              "christ_24ID_Re": PUBLISHED["Christ23"]["Re_d_ed_c_ec"]}
    inputs.update({"lin_" + k: v for k, v in PUBLISHED["Lin25"]["tff_in_1e-3_GeV^-1"].items()})
    ratios = {label: ratio_pct(*args) for label, args in inputs.items()}
    im, eim = ratios["christ_24ID_Im"]
    comparisons = {}
    print("\n  24ID decay amplitude vs 24D TFF, different observables, zero covariance assumed")
    for label, (r, er) in ratios.items():
        print(f"    {label:16s} {r:+.2f}({er:.2f})%")
        if label.startswith("lin_24D"):
            err = float(np.hypot(er, eim))
            comparisons[label] = {"difference_pp": r - im, "error_pp": err,
                                  "separation_in_quadrature_errors": (r - im) / err}
            print(f"      difference vs 24ID Im = {r-im:.3f} +/- {err:.3f} pp, {(r-im)/err:.2f} nominal sigma")
    print(f"    24ID Im ratio is {abs(im/eim):.2f} quoted errors from zero")
    return {"inputs_d_ed_c_ec": inputs, "ratios_pct": ratios,
            "24ID_Im_absolute_distance_from_zero_sigma": abs(im/eim),
            "lin_minus_christ_Im": comparisons,
            "interpretation": "Different observables. First-order diagonal errors only. "
                              "These separations do not test a common mean."}


def weight_functions(Q1, Q2, tau, m_mu=M_MU, m_pi=M_PI0):
    """Exact dimensionless HLbL pion-pole weight functions w_1, w_2
    (Jegerlehner & Nyffeler 2009; Nyffeler 2016 PRD 94, 053006; arXiv:2308.12458 App. A).

    Master formula:
      a_mu^{pi0-pole} = (alpha/pi)^3 int_0^inf dQ1 int_0^inf dQ2 int_-1^1 dtau
         [ w_1(Q1,Q2,tau) F(-Q1^2,-Q3^2) F(-Q2^2,0)
         + w_2(Q1,Q2,tau) F(-Q1^2,-Q2^2) F(-Q3^2,0) ]
    with Q3^2 = Q1^2 + Q2^2 + 2 Q1 Q2 tau.

    Note: for numerical stability as Q_i -> 0, use
      1 - R_{mi} = -4 m_mu^2 / (Q_i^2 (1 + R_{mi}))
      and the arctangent form for X(Q1, Q2, tau).
    """
    m2 = m_mu * m_mu
    Q1s = Q1 * Q1
    Q2s = Q2 * Q2
    Q3s = np.maximum(Q1s + Q2s + 2.0 * Q1 * Q2 * tau, 1e-30)

    P1 = 1.0 / Q1s
    P2 = 1.0 / Q2s
    P3 = 1.0 / Q3s

    Rm1 = np.sqrt(1.0 + 4.0 * m2 * P1)
    Rm2 = np.sqrt(1.0 + 4.0 * m2 * P2)
    # Numerically stable (1 - R_mi) = -4 m^2 / (Q_i^2 (1 + R_mi))
    omR1 = -4.0 * m2 / (Q1s * (1.0 + Rm1))
    omR2 = -4.0 * m2 / (Q2s * (1.0 + Rm2))
    # Also note (1 - R_mi) / m^2 = -4 / (Q_i^2 (1 + R_mi)) -> stable!
    omR1_m2 = -4.0 / (Q1s * (1.0 + Rm1))
    omR2_m2 = -4.0 / (Q2s * (1.0 + Rm2))

    x = np.sqrt(np.maximum(1.0 - tau * tau, 1e-30))
    # z = (Q1 Q2 / 4 m^2) (1 - R1)(1 - R2) = 4 m^2 / (Q1 Q2 (1+R1)(1+R2)) in (0, 1)
    z = 4.0 * m2 / (Q1 * Q2 * (1.0 + Rm1) * (1.0 + Rm2))
    # Note: 1 - z*tau > 0 strictly since z in (0, 1) and tau in (-1, 1)
    X = np.arctan(z * x / (1.0 - z * tau)) / (Q1 * Q2 * x)

    # Exact I_1 from arXiv:2308.12458 App. A (checked against Nyffeler 2016 PRD 94, 053006)
    Q1Q2t = Q1 * Q2 * tau
    I1 = (
        X * (
            8.0 * P1 * P2 * Q1Q2t
            - 2.0 * P1 * P3 * (Q2s * Q2s / m2 - 2.0 * Q2s)
            + 4.0 * P2 * P3 * Q1s
            - 4.0 * P2
            - 2.0 * P1 * (2.0 - Q2s / m2 + 2.0 * Q1Q2t / m2)
            - 2.0 * P3 * (4.0 + Q1s / m2 - 2.0 * Q2s / m2)
            + 2.0 / m2
        )
        - 2.0 * P1 * P2 * (1.0 + omR1_m2 * Q1Q2t)
        + P1 * P3 * (2.0 - omR1_m2 * Q2s)
        + P2 * P3 * (2.0 + omR1 * omR1_m2 * Q1Q2t)
        + P1 * omR1_m2
        + 3.0 * P3 * omR1_m2
    )

    I2 = (
        X * (
            4.0 * P1 * P2 * Q1Q2t
            + 2.0 * P1 * P3 * Q2s
            - 2.0 * P1
            + 2.0 * P2 * P3 * Q1s
            - 2.0 * P2
            - 4.0 * P3
            - 4.0 / m2
        )
        - 2.0 * P1 * P2
        - 1.5 * P1 * omR2_m2
        - 1.5 * P2 * omR1_m2
        - 0.5 * P3 * (omR1_m2 + omR2_m2)
        + P1 * P3 * (2.0 + 1.5 * omR2_m2 * Q2s + 0.5 * omR2 * omR2_m2 * Q1Q2t)
        + P2 * P3 * (2.0 + 1.5 * omR1_m2 * Q1s + 0.5 * omR1 * omR1_m2 * Q1Q2t)
    )

    pref = -(2.0 * np.pi / 3.0) * x * (Q1s * Q1) * (Q2s * Q2)
    w1 = pref / (Q2s + m_pi * m_pi) * I1
    w2 = pref / (Q3s + m_pi * m_pi) * I2
    return w1, w2


def make_quadrature_grid(nQ=64, ntau=36, Qmax=50.0, scale=0.35):
    """Build mapped Gauss-Legendre grid in (Q1, Q2, tau).
    Mapping: Q = scale * (1 + u) / (1 - u + eps_map) with u in [-1, 1],
    specifically rational map Q = scale * (1 + u) / (1 - u + 2*scale/Qmax).
    Concentrates nodes around Q ~ m_mu .. 1 GeV where w_1, w_2 peak while covering up to Qmax.
    """
    u, wu = np.polynomial.legendre.leggauss(nQ)
    c = 2.0 * scale / Qmax
    Q = scale * (1.0 + u) / (1.0 - u + c)
    dQ = scale * (2.0 + c) / (1.0 - u + c) ** 2
    wQ = wu * dQ

    tau, wtau = np.polynomial.legendre.leggauss(ntau)
    return Q, wQ, tau, wtau


@lru_cache(maxsize=1)
def _quadrature_kernel(nQ, ntau, Qmax, scale, m_pi):
    """Reuse the most recent grid when comparing several form factors."""
    Q, wQ, tau, wtau = make_quadrature_grid(nQ, ntau, Qmax, scale)
    Q1, Q2, T = np.meshgrid(Q, Q, tau, indexing="ij", copy=False)
    W = np.einsum("i,j,k->ijk", wQ, wQ, wtau)
    w1, w2 = weight_functions(Q1, Q2, T, M_MU, m_pi)
    Q1s, Q2s = Q1 * Q1, Q2 * Q2
    Q3s = np.maximum(Q1s + Q2s + 2.0 * Q1 * Q2 * T, 0.0)
    arrays = (Q1s, Q2s, Q3s, W, w1, w2)
    for a in arrays:
        a.flags.writeable = False
    return arrays


def integrate_hlbl(F_func, G_func=None, nQ=64, ntau=36, Qmax=50.0, scale=0.35, m_pi=M_PI0,
                   *, separate=False):
    """Quadrature in units of 10^-11, with Euclidean squared arguments.

    With no G return A[F]. With G return the first variation B[G,F]+B[F,G].
    If separate=True, return those two terms in that order. The first has G
    at the double-virtual vertex, the second at the single-virtual vertex.
    """
    Q1s, Q2s, Q3s, W, w1, w2 = _quadrature_kernel(nQ, ntau, Qmax, scale, m_pi)
    Z = np.zeros_like(Q1s)
    F13 = F_func(Q1s, Q3s)
    F20 = F_func(Q2s, Z)
    F12 = F_func(Q1s, Q2s)
    F30 = F_func(Q3s, Z)

    norm = (ALPHA_EM / np.pi) ** 3 * 1e11

    def weighted_sum(integrand):
        return float(norm * np.sum(W * integrand))

    if G_func is None:
        if separate:
            raise ValueError("Separate placements require the second TFF")
        return weighted_sum(w1 * F13 * F20 + w2 * F12 * F30)
    G13 = G_func(Q1s, Q3s)
    G20 = G_func(Q2s, Z)
    G12 = G_func(Q1s, Q2s)
    G30 = G_func(Q3s, Z)
    if separate:
        return (weighted_sum(w1 * G13 * F20 + w2 * G12 * F30),
                weighted_sum(w1 * F13 * G20 + w2 * F12 * G30))
    return weighted_sum(w1 * (F13 * G20 + G13 * F20) + w2 * (F12 * G30 + G12 * F30))


# ----------------------------------------------------------------------
# Benchmark form factors
# ----------------------------------------------------------------------
def F_VMD(Q1s, Q2s, alpha=None, MV=0.77):
    if alpha is None:
        alpha = 1.0 / (4.0 * np.pi ** 2 * F_PI)
    mv2 = MV * MV
    return alpha * mv2 * mv2 / ((mv2 + Q1s) * (mv2 + Q2s))


def F_LMDV(Q1s, Q2s, fpi=0.0924, MV1=0.77549, MV2=1.465, h2_bar=-10.63, h5_bar=6.93):
    """Knecht & Nyffeler (2002) / Jegerlehner & Nyffeler (2009) LMD+V model.
    Uses Euclidean arguments Q1s = -q1^2 >= 0, Q2s = -q2^2 >= 0.
    """
    q1s, q2s = -Q1s, -Q2s
    m1s, m2s = MV1 * MV1, MV2 * MV2
    alpha = 1.0 / (4.0 * np.pi ** 2 * fpi)
    c = -fpi / 3.0
    h0t = c
    h2t = c * h2_bar
    h5t = c * h5_bar / (m1s * m2s)
    num = (h0t * q1s * q2s * (q1s + q2s) + h2t * q1s * q2s
           + h5t * m1s * m2s * (q1s + q2s) + alpha * m1s * m1s * m2s * m2s)
    den = (m1s - q1s) * (m2s - q1s) * (m1s - q2s) * (m2s - q2s)
    return num / den


def F_BMW2025_zexp(Q1s, Q2s):
    """BMW 2025 (arXiv:2305.04570 App. A, pion row) continuum pion z-expansion, N=2."""
    z_input = PUBLISHED["BMW25"]["z_expansion"]
    c00, c01, c11, c20, c21, c22 = z_input["c00_c01_c11_c20_c21_c22"]
    tc = 4.0 * M_PI0 * M_PI0
    Qmax2 = z_input["Qmax_squared_GeV2"]
    Lam = z_input["Lambda_GeV"]
    t0 = tc * (1.0 - np.sqrt(1.0 + Qmax2 / tc))
    N = 2
    def basis(Qs):
        z = (np.sqrt(tc + Qs) - np.sqrt(tc - t0)) / (np.sqrt(tc + Qs) + np.sqrt(tc - t0))
        b = []
        for n in range(N + 1):
            b.append(z ** n + ((-1) ** (N + n)) * (n / (N + 1.0)) * z ** (N + 1))
        return b
    b1 = basis(Q1s)
    b2 = basis(Q2s)
    coeffs = {
        (0, 0): c00,
        (0, 1): c01, (1, 0): c01,
        (1, 1): c11,
        (2, 0): c20, (0, 2): c20,
        (2, 1): c21, (1, 2): c21,
        (2, 2): c22,
    }
    s = np.zeros_like(Q1s, dtype=float)
    for (n, m), c in coeffs.items():
        s += c * b1[n] * b2[m]
    P = 1.0 + (Q1s + Q2s) / (Lam * Lam)
    return s / P


def load_mainz2019_interpolator(path):
    """Load ancillary TFF.dat from arXiv:1903.09471 (Q1s >= Q2s grid, step 0.025 -> 4.975)."""
    vals = {}
    q1_set, q2_set = set(), set()
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            q1, q2, v, e = map(float, line.split())
            q1_set.add(q1); q2_set.add(q2)
            vals[(q1, q2)] = v
            vals[(q2, q1)] = v
    qs = np.array(sorted(q1_set))
    grid = np.zeros((len(qs), len(qs)))
    for i, q1 in enumerate(qs):
        for j, q2 in enumerate(qs):
            grid[i, j] = vals[(q1, q2)]
    interp = RegularGridInterpolator((qs, qs), grid, bounds_error=False, fill_value=None)
    qmax = qs[-1]

    def F(Q1s, Q2s):
        out = np.empty_like(Q1s, dtype=float)
        mask = (Q1s <= qmax) & (Q2s <= qmax)
        if np.any(mask):
            pts = np.stack([Q1s[mask], Q2s[mask]], axis=-1)
            out[mask] = interp(pts)
        if np.any(~mask):
            # Use LMD+V outside the table (no matching imposed).
            out[~mask] = F_LMDV(Q1s[~mask], Q2s[~mask])
        return out

    return F, qs[-1]


# ----------------------------------------------------------------------
# 2D extensions of double-virtual F_disc(-Q^2, -Q^2)
# ----------------------------------------------------------------------
def dvmd_2d(Q1s, Q2s, c1, M1, c2, M2):
    """Sum of two factorized VMD terms (Mainz 2024 arXiv:2503.11428 ansatz!)."""
    m1s, m2s = M1 * M1, M2 * M2
    return c1 / ((1.0 + Q1s / m1s) * (1.0 + Q2s / m1s)) + c2 / ((1.0 + Q1s / m2s) * (1.0 + Q2s / m2s))


def dvmd_diag(Q2, c1, M1, c2, M2):
    return dvmd_2d(Q2, Q2, c1, M1, c2, M2)


def vmd1_diag(Q2, c1, M1):
    return c1 / (1.0 + Q2 / (M1 * M1)) ** 2


def vmd1_2d(Q1s, Q2s, c1, M1):
    return c1 / ((1.0 + Q1s / (M1 * M1)) * (1.0 + Q2s / (M1 * M1)))


def tripole_diag(Q2, c1, M1):
    """Faster-falling dipole-like (1+Q^2/M^2)^-3 = O(1/Q^6) double-virtual test."""
    return c1 / (1.0 + Q2 / (M1 * M1)) ** 3


def tripole_2d(Q1s, Q2s, c1, M1):
    return c1 / ((1.0 + Q1s / (M1 * M1)) ** 1.5 * (1.0 + Q2s / (M1 * M1)) ** 1.5)


def zexp_disc_P1_2d(Q1s, Q2s, c0, c1, c2, Lam=0.775):
    """Symmetric P=1 z-expansion along diagonals (BMW 2025 App. B style):
      F_disc(-Q1^2,-Q2^2) = c0 + c1*(z1 + z2) + c2*(z1*z2)  (or z1^2 + z2^2).
    Along Q1=Q2: c0 + 2 c1 z + c2 z^2.
    """
    tc = 4.0 * M_PI0 * M_PI0
    Qmax2 = 2.2
    t0 = tc * (1.0 - np.sqrt(1.0 + Qmax2 / tc))
    z1 = (np.sqrt(tc + Q1s) - np.sqrt(tc - t0)) / (np.sqrt(tc + Q1s) + np.sqrt(tc - t0))
    z2 = (np.sqrt(tc + Q2s) - np.sqrt(tc - t0)) / (np.sqrt(tc + Q2s) + np.sqrt(tc - t0))
    return c0 + c1 * (z1 + z2) + c2 * z1 * z2


def omega_phi_massmix_2d(Q1s, Q2s, A, M_rho=0.77526, M_omega=0.78266, M_phi=1.01946):
    """Pure omega-phi mass-mixing shape (normalized by amplitude A at Q1=Q2=0):
      F_disc(-Q1^2,-Q2^2) = (1/2) [ G(Q1s,Q2s) + G(Q2s,Q1s) ]
      G(Q1s,Q2s) = A_norm / (M_rho^2 + Q1s) * 1/(M_omega^2 + Q2s) * [1/(M_omega^2+Q2s) - 1/(M_phi^2+Q2s)].
    Notice this is NOT factorized in (Q1s, Q2s) — tests single-virtual vs double-virtual!
    """
    mr2, mw2, mp2 = M_rho ** 2, M_omega ** 2, M_phi ** 2
    norm0 = (1.0 / (mr2 * mw2)) * (1.0 / mw2 - 1.0 / mp2)
    G12 = (1.0 / ((mr2 + Q1s) * (mw2 + Q2s))) * (1.0 / (mw2 + Q2s) - 1.0 / (mp2 + Q2s))
    G21 = (1.0 / ((mr2 + Q2s) * (mw2 + Q1s))) * (1.0 / (mw2 + Q1s) - 1.0 / (mp2 + Q1s))
    return A * 0.5 * (G12 + G21) / norm0


def omega_phi_massmix_diag(Q2, A):
    return omega_phi_massmix_2d(Q2, Q2, A)


def load_csv(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def main():
    data_dir = DATA

    # ------------------------------------------------------------------
    # 1. Benchmark validation & quadrature convergence table
    # ------------------------------------------------------------------
    print("=== 1. BENCHMARK VALIDATION & QUADRATURE CONVERGENCE ===")
    grids = [(24, 16, 10.0), (32, 20, 20.0), (48, 28, 30.0), (64, 36, 50.0), (96, 48, 80.0), (128, 64, 120.0)]
    conv_rows = []
    for nQ, nt, Qmax in grids:
        a_vmd = integrate_hlbl(F_VMD, nQ=nQ, ntau=nt, Qmax=Qmax)
        a_lmdv = integrate_hlbl(F_LMDV, nQ=nQ, ntau=nt, Qmax=Qmax)
        a_bmw = integrate_hlbl(F_BMW2025_zexp, nQ=nQ, ntau=nt, Qmax=Qmax)
        conv_rows.append((nQ, nt, Qmax, a_vmd, a_lmdv, a_bmw))
        print(f"  nQ={nQ:3d}, ntau={nt:2d}, Qmax={Qmax:5.1f} GeV: VMD={a_vmd:.5f}, LMD+V={a_lmdv:.5f}, BMW25_z={a_bmw:.5f} (x10^-11)")

    # Check Mainz 2019 ancillary TFF.dat
    F_m19, qmax_m19 = load_mainz2019_interpolator(os.path.join(data_dir, "mainz2019_TFF.dat"))
    a_m19 = integrate_hlbl(F_m19, nQ=96, ntau=48, Qmax=80.0)
    a_m19_cut = integrate_hlbl(lambda q1, q2: np.where((q1 <= qmax_m19) & (q2 <= qmax_m19), F_m19(q1, q2), 0.0), nQ=96, ntau=48, Qmax=80.0)
    print(f"  Mainz 2019 TFF.dat (Q^2<={qmax_m19:.3f} + LMD+V tail): {a_m19:.3f} x 10^-11 (cut only: {a_m19_cut:.3f}; pub: 59.7 +/- 3.6)")
    # Check JN09 VMD normalization (F_pi = 0.0920 GeV gives 57.0 vs 0.092277 giving 56.642)
    a_vmd_jn = integrate_hlbl(lambda q1, q2: F_VMD(q1, q2, alpha=1.0 / (4.0 * np.pi**2 * 0.0920), MV=0.77), nQ=96, ntau=48, Qmax=80.0)
    print(f"  VMD (F_pi=0.0920, MV=0.77, JN09 match): {a_vmd_jn:.3f} x 10^-11 (JN09 pub: 57.0)")

    # Cross-check weight functions w_1, w_2 against Nyffeler 2016 (PRD 94, 053006; arXiv:1602.03398) Table 3 and Appendix A
    w1_mx, _ = weight_functions(np.array(0.177), np.array(0.145), np.array(-0.471))
    w1_mn, _ = weight_functions(np.array(0.118), np.array(1.207), np.array(0.698))
    _, w2_mx = weight_functions(np.array(0.097), np.array(0.097), np.array(-0.684))
    assert abs(w1_mx - 4.563) < 0.005, f"w1 max mismatch: {w1_mx}"
    assert abs(w1_mn - (-0.0044)) < 0.0005, f"w1 min mismatch: {w1_mn}"
    assert abs(w2_mx - 0.495) < 0.005, f"w2 max mismatch: {w2_mx}"
    # Check tau -> +/-1 analytic limits of w_2 / (1 - abs(tau))^(3/2) (arXiv:1602.03398 Eqs. for lim_{tau->+-1})
    q1t, q2t = 0.25, 0.40
    m2 = M_MU * M_MU
    Rm1t, Rm2t = np.sqrt(1 + 4 * m2 / q1t**2), np.sqrt(1 + 4 * m2 / q2t**2)
    def w2_lim(sgn):
        qs = q1t + sgn * q2t
        return (-sgn * 16 * np.sqrt(2) * np.pi / (9 * m2) * q1t**2 * q2t**2
                / ((qs**2 + M_PI0**2) * qs**3)
                * (q1t**3 * (1 - Rm1t) + sgn * q2t**3 * (1 - Rm2t)
                   + m2 * (q1t * (3 - Rm1t) + sgn * q2t * (3 - Rm2t))))
    eps_t = 1e-6
    _, w2_p = weight_functions(np.array(q1t), np.array(q2t), np.array(1.0 - eps_t))
    _, w2_m = weight_functions(np.array(q1t), np.array(q2t), np.array(-1.0 + eps_t))
    r_p = (w2_p / eps_t ** 1.5) / w2_lim(+1.0)
    r_m = (w2_m / eps_t ** 1.5) / w2_lim(-1.0)
    assert abs(r_p - 1.0) < 1e-3 and abs(r_m - 1.0) < 1e-3, (r_p, r_m)
    # Also check diagonal tau -> -1 sqrt(1+tau) limits (Eqs. w1_tau_to_-1_diagonal, w2_tau_to_-1_diagonal)
    qd = 0.25
    Rmd = np.sqrt(1 + 4 * m2 / qd**2)
    w1_d_lim = (32 * np.sqrt(2) * np.pi / (3 * m2) * qd**2
                * (2 * m2**2 - 2 * m2 * qd**2 - qd**4 * (1 - Rmd))
                / ((qd**2 + M_PI0**2) * (4 * m2 + qd**2 * (1 - Rmd))))
    w2_d_lim = (8 * np.sqrt(2) * np.pi / (3 * m2 * M_PI0**2) * qd**2
                * (4 * m2**2 + m2 * qd**2 * (5 - 3 * Rmd) + qd**4 * (1 - Rmd))
                / (4 * m2 + qd**2))
    w1_d, w2_d = weight_functions(np.array(qd), np.array(qd), np.array(-1.0 + 1e-7))
    rd1 = (w1_d / np.sqrt(1e-7)) / w1_d_lim
    rd2 = (w2_d / np.sqrt(1e-7)) / w2_d_lim
    assert abs(rd1 - 1.0) < 1e-2 and abs(rd2 - 1.0) < 1e-2, (rd1, rd2)
    print(f"  Nyffeler16 Table 3 check: Max w1={float(w1_mx):.3f} (4.563), Min w1={float(w1_mn):.4f} (-0.0044), Max w2={float(w2_mx):.3f} (0.495)")
    print(f"  Nyffeler16 tau->+/-1 w2 limit ratios: +1 -> {float(r_p):.6f}, -1 -> {float(r_m):.6f} (expect 1.0)")
    print(f"  Nyffeler16 diag tau->-1 limit ratios: w1 -> {float(rd1):.6f}, w2 -> {float(rd2):.6f} (expect 1.0)")
    print(f"  Benchmarks: VMD(MV=0.77) ~ 57.0 (JN09: 57.0), LMD+V ~ 62.9 (JN09: 62.9), BMW25 pub ~ 57.8(1.8)(0.9)")

    # Check sensitivity to Qmax at fixed nQ=96
    print("\n  UV cutoff convergence (nQ=96, ntau=48):")
    cutoff_rows = []
    for Qmax in [2.0, 5.0, 10.0, 20.0, 50.0, 80.0, 150.0]:
        a_bmw = integrate_hlbl(F_BMW2025_zexp, nQ=96, ntau=48, Qmax=Qmax)
        a_lmdv = integrate_hlbl(F_LMDV, nQ=96, ntau=48, Qmax=Qmax)
        cutoff_rows.append({"Qmax_GeV": Qmax, "LMDV": a_lmdv, "BMW25_z": a_bmw})
        print(f"    Qmax={Qmax:5.1f} GeV: LMD+V={a_lmdv:.5f}, BMW25_z={a_bmw:.5f}")

    # ------------------------------------------------------------------
    # 2. Check Gateaux derivative linearity & quadratic remainder
    # ------------------------------------------------------------------
    print("\n=== 2. BILINEAR / GATEAUX DERIVATIVE CHECK ===")
    F_conn_ref = F_BMW2025_zexp
    # Pure scaling check: F_disc = -0.015 * F_conn -> dA/deps|_{eps=0} = -0.030 * A[F_conn] EXACTLY!
    lin_exact = integrate_hlbl(F_conn_ref, lambda q1, q2: -0.015 * F_conn_ref(q1, q2), nQ=64, ntau=36, Qmax=50.0)
    a0 = integrate_hlbl(F_conn_ref, nQ=64, ntau=36, Qmax=50.0)
    quad_exact = integrate_hlbl(lambda q1, q2: -0.015 * F_conn_ref(q1, q2), nQ=64, ntau=36, Qmax=50.0)
    a1 = integrate_hlbl(lambda q1, q2: (1.0 - 0.015) * F_conn_ref(q1, q2), nQ=64, ntau=36, Qmax=50.0)
    print(f"  A[F_conn]        = {a0:.6f}")
    print(f"  dA/deps|_0       = {lin_exact:.6f}  (exact -0.030*A0 = {-0.030*a0:.6f})")
    print(f"  A[F_disc]        = {quad_exact:.6f}  (0.015^2 * A0 = {0.015**2*a0:.6f})")
    print(f"  A[F]-A[F_conn]   = {a1-a0:.6f}  (lin+quad = {lin_exact+quad_exact:.6f})")
    assert abs(lin_exact - (-0.030 * a0)) < 1e-10
    assert abs((a1 - a0) - (lin_exact + quad_exact)) < 1e-10

    dA_dv, dA_sv = integrate_hlbl(F_conn_ref, lambda s, t: -0.015 * F_conn_ref(s, t), separate=True)
    assert abs(dA_dv - dA_sv) < 1e-11 and abs(dA_dv + dA_sv - lin_exact) < 1e-11
    print(f"  For proportional D: B[D,C]={dA_dv:+.6f}, B[C,D]={dA_sv:+.6f}")

    # ------------------------------------------------------------------
    # 3. Matched-kinematics F_disc(-Q^2,-Q^2) comparison & fits
    # ------------------------------------------------------------------
    print("\n=== 3. MATCHED-KINEMATICS DOUBLE-VIRTUAL F_disc(-Q^2,-Q^2) COMPARISON ===")
    # Load BMW 2025 (a=0.064 fm, phys m_pi)
    bmw_pts = [r for r in load_csv(os.path.join(data_dir, "bmw2025_tff_disc.csv")) if r["frame"] == "p0"]
    Q2_bmw = np.array([float(r["Q2_GeV2"]) for r in bmw_pts])
    y_bmw = np.array([float(r["Q2_Fdisc_GeV"]) for r in bmw_pts])
    e_bmw = np.array([float(r["err_GeV"]) for r in bmw_pts])
    # Also band
    bmw_band = load_csv(os.path.join(data_dir, "bmw2025_tff_disc_band.csv"))
    Q2_bmwb = np.array([float(r["Q2_GeV2"]) for r in bmw_band])
    ym_bmwb = 0.5 * (np.array([float(r["low_GeV"]) for r in bmw_band]) + np.array([float(r["high_GeV"]) for r in bmw_band]))
    ye_bmwb = 0.5 * (np.array([float(r["high_GeV"]) for r in bmw_band]) - np.array([float(r["low_GeV"]) for r in bmw_band]))

    # Load Lin 2025 24D bands (point-source & U1 stochastic)
    lin_all = load_csv(os.path.join(data_dir, "lin2025_fqq_disc_24D.csv"))
    lin_pt = [r for r in lin_all if r["estimator"] == "point"]
    lin_u1 = [r for r in lin_all if r["estimator"] == "U1"]
    Q2_lpt = np.array([float(r["Q2_GeV2"]) for r in lin_pt])
    ym_lpt = np.array([float(r["mid_GeV"]) for r in lin_pt])
    ye_lpt = np.array([float(r["err_GeV"]) for r in lin_pt])
    Q2_lu1 = np.array([float(r["Q2_GeV2"]) for r in lin_u1])
    ym_lu1 = np.array([float(r["mid_GeV"]) for r in lin_u1])
    ye_lu1 = np.array([float(r["err_GeV"]) for r in lin_u1])

    # Load Mainz 2023 E250 DeltaF = F_disc / F_conn
    mz_rows = load_csv(os.path.join(data_dir, "mainz2023_e250_ratio_dv.csv"))
    Q2_mz = np.array([float(r["Q2_GeV2"]) for r in mz_rows])
    r_mz = np.array([float(r["Fdisc_over_Fconn"]) for r in mz_rows])
    er_mz = np.array([float(r["err"]) for r in mz_rows])

    # Convert the Mainz E250 ratio with the BMW total TFF as a connected proxy.
    Fconn_at_mz = F_BMW2025_zexp(Q2_mz, Q2_mz)

    # Compare bands at positive virtualities. Q^2 F vanishes at the origin.
    print("  Q^2 [GeV^2] |  BMW25 (a=0.064) [MeV]  |  Lin25 24D pt [MeV]    |  Lin25 24D U1 [MeV]    | Mainz23 E250 ratio [%] | ratio Lin/BMW")
    matched_table = []
    for q2 in [0.24, 0.5, 1.0, 1.5, 2.0, 2.5]:
        b_m = float(np.interp(q2, Q2_bmwb, ym_bmwb)) * 1e3
        b_e = float(np.interp(q2, Q2_bmwb, ye_bmwb)) * 1e3
        lp_m = float(np.interp(q2, Q2_lpt, ym_lpt)) * 1e3
        lp_e = float(np.interp(q2, Q2_lpt, ye_lpt)) * 1e3
        lu_m = float(np.interp(q2, Q2_lu1, ym_lu1)) * 1e3
        lu_e = float(np.interp(q2, Q2_lu1, ye_lu1)) * 1e3
        # Mainz E250 local weighted avg within +/- 0.12 GeV^2
        msk = np.abs(Q2_mz - q2) < 0.12
        if np.any(msk):
            wts = 1.0 / er_mz[msk] ** 2
            mr = float(np.sum(wts * r_mz[msk]) / np.sum(wts)) * 100
            me = float(1.0 / np.sqrt(np.sum(wts))) * 100
            mz_str = f"{mr:+6.2f}({me:.2f})%"
        else:
            mz_str = "     ---      "
        rat = lp_m / b_m if abs(b_m) > 1e-6 else np.nan
        print(f"  {q2:11.2f} |  {b_m:+7.3f}({b_e:.3f})          |  {lp_m:+7.3f}({lp_e:.3f})         |  {lu_m:+7.3f}({lu_e:.3f})         |  {mz_str:22s}| {rat:+6.2f}")
        matched_table.append({"Q2": q2, "bmw_Q2F_MeV": b_m, "bmw_err_MeV": b_e,
                              "lin_pt_Q2F_MeV": lp_m, "lin_pt_err_MeV": lp_e,
                              "lin_u1_Q2F_MeV": lu_m, "lin_u1_err_MeV": lu_e,
                              "mainz_e250_ratio_pct": [mr, me] if np.any(msk) else None,
                              "ratio_lin_over_bmw": rat})

    # Descriptive scale fit: Lin point-source vs BMW band over [0.15, 2.15] GeV^2.
    qgrid = np.linspace(0.15, 2.15, 21)
    yb_g = np.interp(qgrid, Q2_bmwb, ym_bmwb)
    eb_g = np.interp(qgrid, Q2_bmwb, ye_bmwb)
    yl_g = np.interp(qgrid, Q2_lpt, ym_lpt)
    el_g = np.interp(qgrid, Q2_lpt, ye_lpt)
    # Weighted least squares for kappa minimizing sum (yl - kappa yb)^2 / (el^2 + kappa^2 eb^2)
    kappas = np.linspace(-2.0, 0.0, 2001)
    chi2_k = np.array([np.sum((yl_g - k * yb_g) ** 2 / (el_g ** 2 + (k * eb_g) ** 2)) for k in kappas])
    k_best = kappas[np.argmin(chi2_k)]
    # Diagonal objective within 1 of its minimum. No confidence level implied.
    k_lo = kappas[chi2_k <= chi2_k.min() + 1.0][0]
    k_hi = kappas[chi2_k <= chi2_k.min() + 1.0][-1]
    print(f"\n  Scale fit Lin24D(pt) = kappa * BMW25(a=0.064) on Q^2 in [0.15, 2.15] GeV^2 (21 pts):")
    print(f"    kappa = {k_best:+.3f} (+{k_hi-k_best:.3f}/-{k_best-k_lo:.3f}), chi^2/dof = {chi2_k.min():.2f}/20")
    print(f"    (Interpolated band points are correlated. The objective is descriptive.)")

    # ------------------------------------------------------------------
    # 4. Fit 2D ansatze to BMW25, Mainz E250, and Lin25 24D and compute dA/deps|_0
    # ------------------------------------------------------------------
    print("\n=== 4. GATEAUX DERIVATIVE d/deps A[F_conn + eps F_disc]|_{eps=0} ACROSS 2D ANSATZE ===")
    results_json = {
        "units": "Integrals in 1e-11, momenta in GeV, Euclidean squared arguments in GeV^2.",
        "constants": {"alpha": ALPHA_EM, "M_mu_GeV": M_MU, "M_pi0_GeV": M_PI0, "F_pi_GeV": F_PI},
        "convergence": [], "cutoffs_96_48": cutoff_rows,
        "kernel_tests": {"w1_max": float(w1_mx), "w1_min": float(w1_mn), "w2_max": float(w2_mx),
                         "w2_endpoint_ratios": [float(r_p), float(r_m)],
                         "diagonal_endpoint_ratios": [float(rd1), float(rd2)],
                         "vmd_fpi_0.092": a_vmd_jn, "mainz_table_with_LMDV_tail": a_m19,
                         "mainz_table_only": a_m19_cut},
        "proportional_example": {"D_over_C": -0.015, "A_C": a0, "A_D": quad_exact,
                                "derivative": lin_exact, "finite_difference": a1-a0,
                                "B_DC": dA_dv, "B_CD": dA_sv},
        "matched_table": matched_table,
        "model_description": "Fixed extensions of digitized diagonal data, BMW total TFF as connected proxy. "
                             "Fit errors are conditional on diagonal weights and model.",
        "datasets": {}
    }

    for row in conv_rows:
        results_json["convergence"].append({
            "nQ": row[0], "ntau": row[1], "Qmax": row[2],
            "VMD": row[3], "LMDV": row[4], "BMW25_z": row[5]
        })

    # Helper: fit a dataset of (Q2, Fdisc, err) with 4 distinct 2D extensions:
    #   (i)   1-VMD factorized: c / (1+Q1^2/M^2)(1+Q2^2/M^2)
    #   (ii)  tripole-like factorized: c / ((1+Q1^2/M^2)(1+Q2^2/M^2))^{3/2}
    #   (iii) omega-phi mass-mixing (non-factorized!)
    #   (iv)  2-VMD (Mainz 2024 style) with M1=0.775 GeV, M2 free (when constrained by Q^2=0 point)
    def analyze_dataset(name, Q2_data, F_data, eF_data, F_conn_fn, F0_pt=None, eF0_pt=None):
        print(f"\n  --- {name} ---")
        if F0_pt is not None:
            q_fit = np.concatenate([[0.0], Q2_data])
            f_fit = np.concatenate([[F0_pt], F_data])
            ef_fit = np.concatenate([[eF0_pt], eF_data])
        else:
            q_fit, f_fit, ef_fit = Q2_data, F_data, eF_data

        out = {}
        # (i) 1-VMD
        p1, cov1 = curve_fit(vmd1_diag, q_fit, f_fit, p0=[f_fit[0], 0.65], sigma=ef_fit, absolute_sigma=True, bounds=([-0.05, 0.2], [0.05, 2.5]))
        chi1 = float(np.sum(((f_fit - vmd1_diag(q_fit, *p1)) / ef_fit) ** 2))
        dA1 = integrate_hlbl(F_conn_fn, lambda q1, q2: vmd1_2d(q1, q2, *p1), nQ=64, ntau=36, Qmax=50.0)
        # Monte Carlo err from fit covariance
        rng = np.random.default_rng(42)
        p_s = rng.multivariate_normal(p1, cov1, size=30)
        dA1_s = [integrate_hlbl(F_conn_fn, lambda q1, q2, ps=ps: vmd1_2d(q1, q2, *ps), nQ=32, ntau=20, Qmax=25.0) for ps in p_s]
        eA1 = float(np.std(dA1_s))
        print(f"    1-VMD:     c={p1[0]:+.5f}, M={p1[1]:.3f} GeV, chi2/dof={chi1:.1f}/{len(q_fit)-2}, dA={dA1:+.3f}({eA1:.3f}) x10^-11")
        out["1VMD"] = {"c": float(p1[0]), "M": float(p1[1]), "chi2": chi1, "dof": len(q_fit) - 2, "dA": dA1, "err": eA1}

        # (ii) Tripole (1+Q^2/M^2)^-3
        p2, cov2 = curve_fit(tripole_diag, q_fit, f_fit, p0=[f_fit[0], 0.90], sigma=ef_fit, absolute_sigma=True, bounds=([-0.05, 0.3], [0.05, 3.0]))
        chi2 = float(np.sum(((f_fit - tripole_diag(q_fit, *p2)) / ef_fit) ** 2))
        dA2 = integrate_hlbl(F_conn_fn, lambda q1, q2: tripole_2d(q1, q2, *p2), nQ=64, ntau=36, Qmax=50.0)
        print(f"    Tripole:   c={p2[0]:+.5f}, M={p2[1]:.3f} GeV, chi2/dof={chi2:.1f}/{len(q_fit)-2}, dA={dA2:+.3f} x10^-11")
        out["tripole"] = {"c": float(p2[0]), "M": float(p2[1]), "chi2": chi2, "dof": len(q_fit) - 2, "dA": dA2}

        # (iii) Non-factorized omega-phi mass-mixing shape (1-param amplitude A!)
        p3, cov3 = curve_fit(omega_phi_massmix_diag, q_fit, f_fit, p0=[f_fit[0]], sigma=ef_fit, absolute_sigma=True)
        chi3 = float(np.sum(((f_fit - omega_phi_massmix_diag(q_fit, *p3)) / ef_fit) ** 2))
        dA3 = integrate_hlbl(F_conn_fn, lambda q1, q2: omega_phi_massmix_2d(q1, q2, *p3), nQ=64, ntau=36, Qmax=50.0)
        print(f"    om-phi MM: A={p3[0]:+.5f},              chi2/dof={chi3:.1f}/{len(q_fit)-1}, dA={dA3:+.3f} x10^-11")
        out["omega_phi_MM"] = {"A": float(p3[0]), "chi2": chi3, "dof": len(q_fit) - 1, "dA": dA3}

        # (iv) 2-VMD (Mainz 2024 style: M1=0.775, M2 free, c1, c2 free — fixes sign flip at large Q^2 if present!)
        try:
            p4, cov4 = curve_fit(
                lambda q, c1, c2, M2: dvmd_2d(q, q, c1, 0.775, c2, M2),
                q_fit, f_fit, p0=[f_fit[0] * 1.5, -f_fit[0] * 0.5, 1.3],
                sigma=ef_fit, absolute_sigma=True,
                bounds=([-0.1, -0.1, 0.3], [0.1, 0.1, 3.0]), maxfev=10000
            )
            chi4 = float(np.sum(((f_fit - dvmd_2d(q_fit, q_fit, p4[0], 0.775, p4[1], p4[2])) / ef_fit) ** 2))
            dA4 = integrate_hlbl(F_conn_fn, lambda q1, q2: dvmd_2d(q1, q2, p4[0], 0.775, p4[1], p4[2]), nQ=64, ntau=36, Qmax=50.0)
            print(f"    2-VMD:     c1={p4[0]:+.5f}, c2={p4[1]:+.5f}, M2={p4[2]:.3f}, chi2/dof={chi4:.1f}/{len(q_fit)-3}, dA={dA4:+.3f} x10^-11")
            out["2VMD"] = {"c1": float(p4[0]), "c2": float(p4[1]), "M2": float(p4[2]), "chi2": chi4, "dof": len(q_fit) - 3, "dA": dA4}
        except Exception as exc:
            print(f"    2-VMD fit failed: {exc}")

        results_json["datasets"][name] = out
        return out

    # BMW 2025 raw p0 data points (convert Q^2*F_disc -> F_disc, drop Q^2<0.05 noisy first point)
    m_b = Q2_bmw > 0.05
    analyze_dataset("BMW2025_a0.064_p0", Q2_bmw[m_b], y_bmw[m_b] / Q2_bmw[m_b], e_bmw[m_b] / Q2_bmw[m_b], F_BMW2025_zexp)

    # Lin 2025 24D point-source band (sampled at 15 well-spaced Q^2 points + published F_disc(0,0) = +4.1(7)e-3)
    fd, efd = PUBLISHED["Lin25"]["tff_in_1e-3_GeV^-1"]["24D_SO3"][:2]
    idx_l = np.linspace(3, len(Q2_lpt) - 1, 15, dtype=int)
    analyze_dataset("Lin2025_24D_pt", Q2_lpt[idx_l], ym_lpt[idx_l] / Q2_lpt[idx_l], ye_lpt[idx_l] / Q2_lpt[idx_l],
                    F_BMW2025_zexp, F0_pt=fd / 1000, eF0_pt=efd / 1000)

    # Lin 2025 24D U(1) stochastic band
    idx_u = np.linspace(3, len(Q2_lu1) - 1, 15, dtype=int)
    analyze_dataset("Lin2025_24D_U1", Q2_lu1[idx_u], ym_lu1[idx_u] / Q2_lu1[idx_u], ye_lu1[idx_u] / Q2_lu1[idx_u],
                    F_BMW2025_zexp, F0_pt=fd / 1000, eF0_pt=efd / 1000)

    # Mainz E250 (ratio converted using the BMW total TFF as a connected proxy).
    analyze_dataset("Mainz2023_E250_a0.064", Q2_mz, r_mz * Fconn_at_mz, er_mz * Fconn_at_mz, F_BMW2025_zexp)

    print("\n=== 5. PUBLISHED SHIFTS AND EXTRAPOLATION CHECKS ===")
    results_json["published_shift_comparison"] = input_comparison()

    # Also refit BMW25 amu_disc vs a^2 (linear and quadratic/cut checks!)
    bmw_amu_rows = load_csv(os.path.join(data_dir, "bmw2025_amu_disc.csv"))
    a2_b = np.array([float(r["a2_fm2"]) for r in bmw_amu_rows])
    y_ab = np.array([float(r["amu_disc_1e11"]) for r in bmw_amu_rows])
    e_ab = np.array([float(r["err_1e11"]) for r in bmw_amu_rows])
    def wls_lin(x, y, e):
        X = np.vstack([np.ones_like(x), x]).T
        W = np.diag(1.0 / e ** 2)
        cov = np.linalg.inv(X.T @ W @ X)
        b = cov @ (X.T @ W @ y)
        chi2 = float(np.sum(((y - X @ b) / e) ** 2))
        return b, cov, chi2
    def wls_quad(x, y, e):
        X = np.vstack([np.ones_like(x), x, x ** 2]).T
        W = np.diag(1.0 / e ** 2)
        cov = np.linalg.inv(X.T @ W @ X)
        b = cov @ (X.T @ W @ y)
        chi2 = float(np.sum(((y - X @ b) / e) ** 2))
        return b, cov, chi2
    b_all, cov_all, chi_all = wls_lin(a2_b, y_ab, e_ab)
    bq_all, covq_all, chiq_all = wls_quad(a2_b, y_ab, e_ab)
    b_c5, cov_c5, chi_c5 = wls_lin(a2_b[:-1], y_ab[:-1], e_ab[:-1])  # drop coarsest 0.131 fm
    b_c4, cov_c4, chi_c4 = wls_lin(a2_b[:3], y_ab[:3], e_ab[:3])    # finest 3: 0.064, 0.077, 0.094 fm
    c_c3 = np.sum(y_ab[:3] / e_ab[:3] ** 2) / np.sum(1.0 / e_ab[:3] ** 2)
    ec_c3 = 1.0 / np.sqrt(np.sum(1.0 / e_ab[:3] ** 2))
    print("\n  BMW 2025 continuum extrapolation sensitivity (from digitized amu_disc.pdf):")
    print(f"    Linear a^2 (all 6):        {b_all[0]:+.3f}({np.sqrt(cov_all[0,0]):.3f}), slope={b_all[1]:+.1f}, chi2/dof={chi_all:.2f}/4 (pub: -1.33(19))")
    print(f"    Quad a^2+a^4 (all 6):      {bq_all[0]:+.3f}({np.sqrt(covq_all[0,0]):.3f}), chi2/dof={chiq_all:.2f}/3")
    print(f"    Linear a^2 (drop coarsest):{b_c5[0]:+.3f}({np.sqrt(cov_c5[0,0]):.3f}), chi2/dof={chi_c5:.2f}/3")
    print(f"    Linear a^2 (finest 3):     {b_c4[0]:+.3f}({np.sqrt(cov_c4[0,0]):.3f}), chi2/dof={chi_c4:.2f}/1")
    print(f"    Constant   (finest 3):     {c_c3:+.3f}({ec_c3:.3f}), chi2/dof={np.sum(((y_ab[:3]-c_c3)/e_ab[:3])**2):.2f}/2")

    # Mainz 2019 linear fit check: Damu = slope * (mK^2 - mpi^2)
    m19_rows = load_csv(os.path.join(data_dir, "mainz2019_damu_disc.csv"))
    x_m19 = np.array([float(r["mK2_minus_mpi2_GeV2"]) for r in m19_rows])
    y_m19 = np.array([float(r["Damu_disc_1e11"]) for r in m19_rows])
    e_m19 = np.array([float(r["err_1e11"]) for r in m19_rows])
    sl = np.sum(x_m19 * y_m19 / e_m19 ** 2) / np.sum(x_m19 ** 2 / e_m19 ** 2)
    esl = 1.0 / np.sqrt(np.sum(x_m19 ** 2 / e_m19 ** 2))
    dm_phys = 0.4956 ** 2 - 0.1350 ** 2  # 0.2274 GeV^2
    print(f"\n  Mainz 2019 reproduction: linear-in-(mK^2-mpi^2) at phys pt ({dm_phys:.4f} GeV^2): "
          f"{sl*dm_phys:+.3f}({esl*dm_phys:.3f}) x 10^-11 (pub: -1.0(0.3)_stat)")

    results_json["mainz19_mass_fit_only"] = {
        "mK2_minus_mpi2_GeV2": dm_phys, "fit_value": float(sl*dm_phys),
        "diagonal_fit_error": float(esl*dm_phys),
        "interpretation": "Through-origin mass fit only. No extrapolation in lattice spacing."}
    results_json["24ID_24D_comparison"] = compare_24id_24d()

    # Check Su 2026 C24P29 ratios
    print("\n  Su, Liu, Sun 2026 (C24P29, Table II & sumover.pdf):")
    su_summary = {}
    for lbl, (fd, efd, fc, efc) in PUBLISHED["Su26"]["tff_in_1e-3_GeV^-1"].items():
        ratio, eratio = ratio_pct(fd, efd, fc, efc)
        su_summary[lbl] = {"d_ed_c_ec": [fd, efd, fc, efc], "ratio_pct": [ratio, eratio]}
        print(f"    {lbl:14s}: disc/conn = {ratio:+.2f}({eratio:.2f})%")
    # tau=0 from sumover.pdf
    su_rows = load_csv(os.path.join(data_dir, "su2026_c24p29_Atau.csv"))
    c0 = [float(r["A_GeV"]) for r in su_rows if r["component"] == "conn" and int(r["tau_a"]) == 0][0]
    d0 = [float(r["A_GeV"]) for r in su_rows if r["component"] == "100xdisc" and int(r["tau_a"]) == 0][0] / 100.0
    ed0 = [float(r["err_GeV"]) for r in su_rows if r["component"] == "100xdisc" and int(r["tau_a"]) == 0][0] / 100.0
    print(f"    A_disc(0)/A_conn(0) = {d0/c0*100:+.2f}({ed0/c0*100:.2f})%")

    su_summary["tau0_amplitude_ratio_pct_fixed_denominator"] = [d0/c0*100, ed0/c0*100]
    results_json["su_C24P29"] = su_summary
    # ETMC time-slice ratios, fixing the connected denominator. This is a
    # plot reading; the charged SU(2) test is in verify_wick_signs.py.
    etmc_summary = {}
    print("\n  ETMC 2023 (orbit 10, |q1|^2 = 10 (2pi/L)^2):")
    for ens, Lfm in PUBLISHED["ETMC23"]["L_fm"].items():
        q1s = PUBLISHED["ETMC23"]["orbit"] * (2 * np.pi * 0.197327 / Lfm) ** 2
        erows = load_csv(os.path.join(data_dir, f"etmc2023_{ens}_Atilde.csv"))
        d = {r["component"]: (float(r["Atilde"]), float(r["err"])) for r in erows if int(r["tau_a"]) == 0}
        cc = d["conn"][0]
        vl, evl = d["10xVdisc_l"][0] / 10, d["10xVdisc_l"][1] / 10
        vs, evs = d["10xVdisc_s"][0] / 10, d["10xVdisc_s"][1] / 10
        vc, evc = d["10xVdisc_c"][0] / 10, d["10xVdisc_c"][1] / 10
        tot = vl + vs + vc
        etot = np.sqrt(evl ** 2 + evs ** 2 + evc ** 2)
        etmc_summary[ens] = {
            "q_spatial_squared_GeV2": float(q1s),
            "light_pct": [100*vl/cc, 100*evl/cc],
            "strange_pct": [100*vs/cc, 100*evs/cc],
            "charm_pct": [100*vc/cc, 100*evc/cc],
            "sum_pct": [100*tot/cc, float(100*etot/cc)],
            "plotted_full_minus_conn_pct": 100*(d["full"][0]-cc)/cc,
        }
        print(f"    {ens} (|q1|^2={q1s:.3f} GeV^2): l/c={vl/cc*100:+.2f}({evl/cc*100:.2f})%, "
              f"s/c={vs/cc*100:+.2f}({evs/cc*100:.2f})%, c/c={vc/cc*100:+.2f}({evc/cc*100:.2f})%, "
              f"(l+s+c)/c={tot/cc*100:+.2f}({etot/cc*100:.2f})%")

    # Save JSON summary
    results_json["etmc_tau0_fixed_denominator"] = etmc_summary
    results_json["scale_kappa_lin_over_bmw"] = {"kappa": float(k_best), "lo": float(k_lo), "hi": float(k_hi), "chi2": float(chi2_k.min()), "dof": 20}
    results_json["bmw_cont_extrap_check"] = {
        "linear_all6": [float(b_all[0]), float(np.sqrt(cov_all[0, 0])), chi_all],
        "linear_all6_slope_fm^-2": float(b_all[1]),
        "quadratic_all6": [float(bq_all[0]), float(np.sqrt(covq_all[0, 0])), chiq_all],
        "linear_drop_coarsest": [float(b_c5[0]), float(np.sqrt(cov_c5[0, 0])), chi_c5],
        "linear_finest3": [float(b_c4[0]), float(np.sqrt(cov_c4[0, 0])), chi_c4],
        "const_finest3": [float(c_c3), float(ec_c3), float(np.sum(((y_ab[:3]-c_c3)/e_ab[:3])**2))],
    }
    with open(os.path.join(data_dir, "hlbl_analysis_summary.json"), "w") as f:
        json.dump(results_json, f, indent=2, allow_nan=False)
        f.write("\n")
    print("\nSaved data/hlbl_analysis_summary.json")


if __name__ == "__main__":
    main()
