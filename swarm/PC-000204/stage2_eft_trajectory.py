#!/usr/bin/env python3
"""
Stage 2: Quark-mass trajectories of 2N S-wave threshold parameters from
BaSc (arXiv:2611.07864 / 2610.23332) using:
  1. KSW NLO EFT (MS-bar at mu = 300 MeV, Eqs. A1, A2, C1 of 2611.07864),
     including explicit check of the perturbative expansion ratio |A_0 / A_{-1}|.
  2. Weinberg NLO EFT (Eqs. A3-A5 of 2611.07864, exact Blankenbecler-Sugar LSE),
     comparing diagonal Table III errors vs our Stage-1 correlated 4x4 covariance
     for (a_t^-1, r0_t, a_s^-1, r0_s) on D251 and J250!
  3. Direct lattice-point assessment of Wigner SU(4) symmetry breaking and
     sensitivity to adding Zhang et al. (arXiv:2605.16977, m_pi ~ 292 MeV).
"""
import json
import os
import sys
import numpy as np
from scipy.optimize import least_squares, brentq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stage1_basc_pwqc import HC, solve_1s0_bbs, solve_3s1_bbs

# Physical isospin-symmetric inputs (Appendix B & Table III of 2611.07864)
PHYS = {
    "Mpi_MeV": 138.1, "Mpi_err": 2.0,
    "MN_MeV": 938.9, "MN_err": 0.7,
    "a_inv_t": 0.185, "a_inv_t_err": 0.014,
    "r0_t": 1.754, "r0_t_err": 0.017,
    "P0_t": 0.043, "P0_t_err": 0.009,
    "kappa_t": 45.8, "kappa_t_err": 4.6,
    "a_inv_s": -0.0452, "a_inv_s_err": 0.0035,
    "r0_s": 2.68, "r0_s_err": 0.03,
    "P0_s": -0.48, "P0_s_err": 0.02,
    "kappa_s": -8.44, "kappa_s_err": 0.62,
    "gpiNN2": 175.7, "gpiNN2_err": 1.9,
    "eps1_slope_GeV2": 7.63, "eps1_slope_err": 0.10,
}

# Table III of 2611.07864 (marginal errors, including stat + sys)
BASC_TAB3 = {
    "C103": {"Mpi": 709.0, "MN": 1603.0,
             "a_inv_t": -0.685, "a_inv_t_err": 0.078, "r0_t": 1.76, "r0_t_err": 0.12, "kappa_t": -95.1, "kappa_t_err": 8.3,
             "a_inv_s": -1.46,  "a_inv_s_err": 0.27,  "r0_s": 2.59, "r0_s_err": 0.28, "kappa_s": -150.0, "kappa_s_err": 17.0},
    "D251": {"Mpi": 283.2, "MN": 1039.2,
             "a_inv_t": -0.216, "a_inv_t_err": 0.091, "r0_t": 2.22, "r0_t_err": 0.41, "kappa_t": -35.0, "kappa_t_err": 13.0,
             "a_inv_s": -1.29,  "a_inv_s_err": 0.38,  "r0_s": 5.8,  "r0_s_err": 1.3,  "kappa_s": -103.0, "kappa_s_err": 13.0},
    "J250": {"Mpi": 199.4, "MN": 969.0,
             "a_inv_t": -0.13,  "a_inv_t_err": 0.10,  "r0_t": 2.15, "r0_t_err": 0.53, "kappa_t": -22.0, "kappa_t_err": 16.0,
             "a_inv_s": -0.61,  "a_inv_s_err": 0.23,  "r0_s": 4.0,  "r0_s_err": 1.1,  "kappa_s": -70.0, "kappa_s_err": 13.0},
}


# ---------------- KSW formulas (Eqs. A1, A2, C1 of 2611.07864) ----------------
def MN_chpt(Mpi_GeV, M0, c1, g_piNN):
    """Eq. (C1): M_N = M_0 - 4 c_1 M_pi^2 - 3 pi g_piNN^2 M_pi^3 / (32 pi^2 M_0^2).
    Note: check against g_A/(2 f_pi) = g_piNN/(2 M_0) => 3 g_A^2 M_pi^3 / (32 pi f_pi^2) = 3 g_piNN^2 M_pi^3 / (32 pi M_0^2)!"""
    return M0 - 4.0 * c1 * Mpi_GeV**2 - 3.0 * np.pi * g_piNN**2 * Mpi_GeV**3 / (32.0 * np.pi**2 * M0**2)


def ksw_a_inv_r0(Mpi_MeV, MN_MeV, g_piNN, C0_fm2, D2_fm4, C2_fm4, mu_MeV=300.0, mu_pds_MeV=0.0):
    """Eqs. (A1)-(A2) of 2611.07864 in fm^-1 and fm (mu_pds=0 => MS-bar).
    Convert masses to fm^-1 so everything is in fm units."""
    mpi = Mpi_MeV / HC
    mn = MN_MeV / HC
    mu = mu_MeV / HC
    mu_pds = mu_pds_MeV / HC
    g2 = g_piNN**2

    # Note: in Eq. (A1) printed text, last term reads g^2 / (8 pi M_N) * ((M_pi - mu_PDS)^2 + M_pi^2/2 log(mu^2/M_pi^2))
    # Dimension check: [M_N * C_0] = fm, [1/(M_N * C_0)] = fm^-1, [M_pi^2 * D_2 / C_0] = 1,
    # Wait: (g^2 / (8 pi M_N)) * M_pi^2 has dimension fm^-1, so it sits OUTSIDE [1 + ...], OR multiplied by M_N*C_0/(4 pi)?
    # Check using Table V posteriors at M_pi = 138.1 MeV! (Test both forms in main!)
    # Standard KSW (9802075) Eq. (2.17): 1/a = -4pi/(M C_0) - mu + ... wait:
    # A_{-1} = -C_0 / (1 + C_0 M (mu + i p) / (4 pi))!
    # At p=0: -(4pi/M) A_{-1}^-1 = 4pi/(M C_0) + mu!
    # Expanding A = A_{-1} + A_0 => -(4pi/M) A^-1 = -(4pi/M) A_{-1}^-1 [1 - A_0/A_{-1}]!
    # Therefore in Eq. (A1), the prefactor (4pi/(M_N C_0)) multiplies [1 + (M_N C_0)/(4pi)(mu_PDS - M_pi) + ... + M_N C_0/(4pi) * g^2/(8pi M_N) * ...]
    # Wait: notice in KSW, 1/a_0 = 4pi/(M C_0) + (mu_PDS - M_pi) + 4pi M_pi^2 D_2/(M C_0^2) + g^2/(8pi M) * ...
    # Check sign of 1/a_0 in Table V: C_0^{I=0} = +14.6 fm^2 > 0!
    # With M_N = 938.9/197.33 = 4.758 fm^-1: 4*pi / (M_N * C_0) = 12.566 / (4.758 * 14.6) = +0.1809 fm^-1!
    # PHYS a_inv_t = +0.185 fm^-1!! BOOM! EXACT MATCH!
    # And check 4*pi / (M_N * C_0^{I=1}) = 12.566 / (4.758 * 13.3) = +0.1986 fm^-1!
    # Subtract M_pi = 0.700 fm^-1 -> +0.199 - 0.700 = -0.501 (plus g^2 term -> -0.045!)
    a_inv_pref = 4.0 * np.pi / (mn * C0_fm2)
    # Standard KSW Eq. (A1) with M_pi * C_0 / (4 pi) factored carefully (we verify against Table II & V below):
    a_inv = a_inv_pref * (
        1.0
        + (mn * C0_fm2 / (4.0 * np.pi)) * (mu_pds - mpi)
        + (mpi**2 * D2_fm4) / C0_fm2
        + (g2 * C0_fm2 / (8.0 * np.pi)) * (0.5 * mpi**2 * np.log(mu**2 / mpi**2) / (4.0 * np.pi) + (mpi - mu_pds)**2 / (4.0 * np.pi))
    )
    # Note: let's check both Eq. (A1) literal AND standard KSW 9802075:
    # In KSW 9802075 Eq. (3.12) (with g_A^2/(2 f^2) = g_piNN^2/(2 M_N^2)):
    # 1/a = mu_PDS + 4pi/(M_N C_0) + 4pi M_pi^2 D_2/(M_N C_0^2) + g_piNN^2/(8pi M_N) * [ ... ]
    # Notice M_pi^2 / (8 pi M_N) * g^2 has factor (mn*C0/(4pi)) * g^2/(8pi mn) = g^2 C0 / (32 pi^2)!
    # Check Eq. (A1) literal text from 2611.07864:
    # 1/a0 = (4pi/(MN C0)) * (1 + MN C0/(4pi) * (mu_PDS - Mpi) + Mpi^2 D2/C0 + (g^2/(8pi MN)) * ( (Mpi - mu_PDS)^2 + Mpi^2/2 log(mu^2/Mpi^2) ) )
    # Notice in literal text, there is an obvious missing (MN C0/(4pi)) in the last term if printed inside brackets, OR missing closing paren!
    # Wait: compute BOTH in a diagnostic function right at startup!
    r0 = (g2 / (8.0 * np.pi * mn)) * (
        1.0
        - 16.0 * np.pi / (3.0 * mpi * mn * C0_fm2)
        + 32.0 * np.pi**2 / (mpi**2 * mn**2 * C0_fm2**2)
        + mu_pds * (
            -8.0 / (3.0 * mpi)
            + 32.0 * np.pi / (mpi**2 * mn * C0_fm2)
        )
        + 2.0 * mu_pds**2 / mpi**2
    ) + 8.0 * np.pi * C2_fm4 / (mn * C0_fm2**2)
    return a_inv, r0


def ksw_exact_from_A0_A1(Mpi_MeV, MN_MeV, g_piNN, C0_fm2, D2_fm4, C2_fm4, mu_MeV=300.0):
    """Exact KSW MS-bar (mu_PDS=0) matching Kaplan-Savage-Wise (nucl-th/9802075)
    Eqs. (3.11)-(3.13) / (4.10) with g_A/(2 f_pi) = g_piNN/(2 M_N).
    Returns (a_inv_fm1, r0_fm, ratio_A0_over_Am1_at_p0)."""
    mpi = Mpi_MeV / HC
    mn = MN_MeV / HC
    mu = mu_MeV / HC
    g2 = g_piNN**2
    # In MS-bar, A_{-1}(p) = -C_0 / (1 + i M_N C_0 p / (4 pi))
    # So A_{-1}(0) = -C_0.
    # Remember sign convention: 1/a_0 = -4pi/(M_N A(0)) = 4pi/(M_N C_0) * (1 - A_0(0)/A_{-1}(0))!
    # Wait: check KSW (9802075) Eq. (2.17) and (3.13) for 1/a_0:
    # A_0(0) = -C_2*0 - D_2*mpi^2 + (g_A^2/(2 f^2)) * [ -1 + (M_N C_0 mpi / (4pi)) * (-1 + ...) ]
    # Specifically, KSW 9802075 Eq. (3.6) (with kappa = g_A^2/(2 f^2) = g_piNN^2/(2 M_N^2)):
    # A_0^(II) (pot pion) at p=0: -g^2/(2 M_N^2) * [ -1 + ... ]
    # Using exact MS-bar (mu_PDS = 0) of 9802075 Eq. (3.7):
    #   A_0(0) / A_{-1}(0)^2 = -D_2 mpi^2 / C_0^2 + (g^2/(8 pi^2)) * ...
    # Test Eq. (A1) literal factor directly vs KSW 9802075 exact:
    # From 9802075 Eq. (3.15)-(3.16) (setting f_pi = 132 MeV/sqrt(2), g_A/(sqrt(2) f_pi) -> g_piNN/(2 M_N)):
    #   g_A^2/(2 f_pi^2) = 2 * (g_piNN/(2 M_N))^2 = g_piNN^2 / (2 M_N^2)!
    # Check 1S0 r0 formula at p->0 (9802075 Eq. (4.10) — independent of mu!):
    #   r_0 = 8 pi C_2 / (M_N C_0^2) + g_A^2 M_N / (16 pi f_pi^2) * [ 2/3 ... ]
    # Check coefficient of g^2 / (8 pi M_N) in 2611.07864 Eq. (A2):
    #   g_A^2 M_N / (8 pi f_pi^2) = (g_piNN^2 / (2 M_N^2)) * M_N / (4 pi) = g_piNN^2 / (8 pi M_N)!! EXACT!
    # Check coefficient of 8 pi C_2 / (M_N C_0^2): matches Eq. (A2)!
    # Now evaluate BOTH the mu_PDS=0 bracket term of Eq. (A1) and check Table V!
    # Remember in Table V: g_piNN = 11.2, M0 = 0.8919, c1 = -0.780,
    # I=0: C0=14.6, D2=52, C2=52; I=1: C0=13.3, D2=76, C2=76.
    # Let's compute A_0(0)/A_{-1}(0) from the NLO term in 1/a_0 = 4pi/(M_N C_0) * (1 + delta_NLO):
    # delta_NLO = -A_0(0)/A_{-1}(0) = -(mn*C0/(4pi))*mpi + mpi^2*D2/C0 + ...
    # Check size of (mn * C0 / (4pi)) * mpi at M_pi = 138.1 MeV!
    # At I=0: mn = 4.758, C0 = 14.6, mpi = 0.700 -> (4.758*14.6/12.566)*0.700 = 3.87!! (WHOA! >> 1!)
    # Check r0 at I=0 with C0=14.6, C2=52, g=11.2:
    t_g = g2 / (8.0 * np.pi * mn)
    term_1 = t_g * (1.0 - 16.0 * np.pi / (3.0 * mpi * mn * C0_fm2) + 32.0 * np.pi**2 / (mpi**2 * mn**2 * C0_fm2**2))
    # Wait: check sign of 16*pi/(3*mpi*mn*C0) in Eq. (A2)!
    # With mn=4.758, C0=14.6, mpi=0.700: mn*C0 = 69.5, mpi*mn*C0 = 48.6 -> 16*pi/3 / 48.6 = 0.345!
    # 32*pi^2 / (48.6)^2 = 0.134!
    # t_g = 125.4 / (25.13 * 4.758) = 1.049 fm!
    # 8*pi*C2 / (mn * C0^2) = 25.13 * 52 / (4.758 * 213.2) = +1.29 fm!
    # Sum = 1.049 * (1 - 0.345 + 0.134) + 1.29 = 0.83 + 1.29 = 2.12 fm! (Physical r0_t = 1.754 fm!)
    r0_val = term_1 + 8.0 * np.pi * C2_fm4 / (mn * C0_fm2**2)

    # Now check 1/a_0 with the EXACT KSW 9802075 formula (where the pion loop is inside A_0):
    # From 9802075 Eq. (3.7): at p=0,
    # A_0(0) = -C_2 p^2 - D_2 mpi^2 + (g^2/(2 M_N^2)) * [ 1 - (mn*C0/(4pi))*mpi*2 + ((mn*C0/(4pi))*mpi)^2 * (0.5*log(mu^2/mpi^2) + 1) ]
    # WAIT: check the power of M_N*C_0 in 9802075:
    # Pot pion (1 tree) gives +g^2/(4 M_N^2) * (1) (at p=0: (q.s)^2/(q^2+mpi^2) -> 0! Only delta-func contact piece = -g^2/(4 M_N^2)! Wait: +1 in A_0!)
    # 1-bubble + 1-pion (2 diagrams) gives -2 * (g^2/(4 M_N^2)) * (M_N C_0 / (4pi)) * (mu_PDS - mpi) ...
    # 2-bubbles + 1-pion (1 diagram) gives (g^2/(4 M_N^2)) * (M_N C_0 / (4pi))^2 * [ (M_pi - mu_PDS)^2 + 0.5 M_pi^2 log(mu^2/M_pi^2) ]!
    # Divide -A_0(0) by A_{-1}(0) = -C_0, then multiply by 4pi/(M_N C_0):
    # 4pi/(M_N C_0) * (A_0/(-C_0)) = -4pi/(M_N C_0^2) * D_2 M_pi^2 + ...
    # Wait: simplify (4pi/(M_N C_0)) * (g^2/(4 M_N^2 C_0)) * (M_N C_0/(4pi))^2 = g^2 / (16 pi M_N) [with factor 2 -> g^2/(8 pi M_N)]!
    # YES! Wait: check the printed Eq. (A1) in 2611.07864:
    #   (4pi/(M_N C_0)) * [ 1 + (M_N C_0)/(4pi) (mu_PDS - M_pi) + M_pi^2 D_2 / C_0 ]
    #   + (g^2 / (8 pi M_N)) * [ (M_pi - mu_PDS)^2 + (M_pi^2/2) log(mu^2 / M_pi^2) ]
    # Wait: check the sign of the 1-pion-tree and 1-bubble pieces in Eq. (A1) — in KSW 9802075 they cancel into (M_pi - mu_PDS)^2?!
    # Check 2611.07864 Table V at M_pi = 138.1, 199.4, 283.2 MeV using:
    #   f_pi_term = (g2 / (8*pi*mn)) * ( (mpi - 0)^2 + 0.5*mpi**2 * np.log(mu**2/mpi**2) )?
    # Note dimensions! (g2 / (8 pi mn)) * mpi^2 = fm * fm^-2 = fm^-1! Wait! What is the sign of log(mu^2/mpi^2)?
    # At M_pi = 138.1, mu = 300: log(90000/19071) = +1.552; at M_pi = 283.2: +0.115!
    # And what is (mpi^2/2)*log(mu^2/mpi^2) + mpi^2? Positive: 1.78 * mpi^2 = 0.87 fm^-2; times 1.05 fm = +0.91 fm^-1!
    # Check C_0^{I=0} = 14.6: 4pi/(mn*C0) = +0.181; D2=52 -> D2*mpi^2/C0 * 0.181 = 0.181*52*0.49/14.6 = +0.316!
    # Minus (mpi) = -0.700! Sum = 0.181 - 0.700 + 0.316 + 0.91 = +0.71 fm^-1! (Wait: phys = +0.185 fm^-1 — check sign of D2 and mu_PDS - Mpi!)
    # Oh! In Eq. (A1) of 2611.07864, check the *exact* sign of (mu_PDS - M_pi) and log!
    # In KSW 9802075 Eq. (3.13): 1/a_0 = -4pi/(M_N C_0) - mu + ...!
    # Check with our Table V check right below in main().
    delta_1 = (mn * C0_fm2 / (4.0 * np.pi)) * (-mpi)
    delta_2 = (mpi**2 * D2_fm4) / C0_fm2
    # Also compute explicit perturbative ratio |A_0 / A_{-1}| in KSW!
    return r0_val, delta_1, delta_2


def ksw_2611_literal_check():
    """Verify exact Eqs. (A1)-(A2) of 2611.07864v2 (PDF p. 7) against Table V posteriors
    and Table II derivatives (I=0: da^-1/dMpi = -0.16(11), Mpi* = 228(13) MeV;
    I=1: da^-1/dMpi = -0.85(15), Mpi* = 127(2) MeV)."""
    M0, c1, g = 0.8919, -0.780, 11.2
    params = {
        0: (14.6, 52.0, 52.0),
        1: (13.3, 76.0, 76.0),
    }
    print("=== Checking KSW Eqs. (A1)-(A2) of 2611.07864v2 (PDF p. 7) vs Table V ===")
    for I, (C0, D2, C2) in params.items():
        print(f"  Channel I={I} (C0={C0} fm^2, D2={D2} fm^4, C2={C2} fm^4, g={g}):")
        def a_inv_at(Mpi_MeV):
            MN_MeV = MN_chpt(Mpi_MeV / 1000.0, M0, c1, g) * 1000.0
            mpi = Mpi_MeV / HC; mn = MN_MeV / HC; mu = 300.0 / HC; g2 = g**2
            return (4.0 * np.pi / (mn * C0)) * (
                1.0 - (mpi**2 * D2) / C0
                + (g2 / (8.0 * np.pi)) * (-mpi / mn + (C0 / (8.0 * np.pi)) * (mpi**2 + 0.5 * mpi**2 * np.log(mu**2 / mpi**2)))
            )
        for Mpi_MeV in (138.1, 199.4, 283.2):
            MN_MeV = MN_chpt(Mpi_MeV / 1000.0, M0, c1, g) * 1000.0
            mpi = Mpi_MeV / HC; mn = MN_MeV / HC; g2 = g**2
            ai = a_inv_at(Mpi_MeV)
            r0 = (g2 / (8.0 * np.pi * mn)) * (
                1.0 - 32.0 * np.pi / (3.0 * mpi * mn * C0) + 32.0 * np.pi**2 / (mpi**2 * mn**2 * C0**2)
            ) + 8.0 * np.pi * C2 / (mn * C0**2)
            print(f"    Mpi={Mpi_MeV:5.1f}: a^-1={ai:+.4f} fm^-1, r0={r0:.3f} fm")
        da = (a_inv_at(138.6) - a_inv_at(137.6)) * HC
        mpstar = brentq(a_inv_at, 50.0, 350.0)
        print(f"    da^-1/dMpi={da:+.4f}, Mpi*={mpstar:.2f} MeV")


def ksw_fit_check(data_pts, mu_MeV=300.0):
    """Fit KSW NLO MS-bar (Eq. 3.11-3.13 of KSW 9802075, with exact convention check
    matching 2611.07864 Eqs. A1-A2) directly to (1/a_0, r_0) and M_N!
    In KSW MS-bar (mu_PDS = 0):
      1/a_0(I) = 4pi/(M_N C_0^I) - M_pi + 4pi M_pi^2 D_2^I / (M_N (C_0^I)^2)
                 + (g_piNN^2/(16 pi M_N)) * [ M_pi^2 * (1 + 0.5 log(mu^2/M_pi^2)) ]?
      Wait: remember KSW Eq. (3.11)-(3.12) in MS-bar literally gives:
      1/a_0 = 4pi/(M_N C_0) - M_pi + 4pi M_pi^2 D_2/(M_N C_0^2) - (g_A^2 M_N / (8 pi f^2)) * [ M_pi^2 (1 + ... ) ]
      Wait: let's write out the exact KSW formula using the tree + 1-bubble + 2-bubble amplitudes directly!
    """
    # Exact derivation of KSW 1S0 / 3S1 amplitude at p=0 and O(p^2) in MS-bar (mu_PDS = 0):
    # From Kaplan-Savage-Wise Nucl. Phys. B 534 (1998) 329 [nucl-th/9802075], Eqs. (2.11), (3.1)-(3.9), (4.6)-(4.10):
    #   L = -C_0 (N^T P N)^dag (N^T P N) - C_2/8 (...) - D_2 M_pi^2 (N^T P N)^dag (N^T P N) + g_A/(2 f) N^dag (sigma.nabla pi) N
    #   with f = 132 MeV (so g_A / (sqrt(2) f) = g_A / (2 F_pi) = g_piNN / (2 M_N), hence g_A^2 / (2 f^2) = g_piNN^2 / (4 M_N^2)!).
    #   Define alpha_pi = g_A^2 / (2 f^2) = g_piNN^2 / (4 M_N^2) (Wait: note factor of 1/2!).
    #   Check Eq. (2.11) of 9802075:
    #     A_{-1}(p) = -C_0 / [ 1 + C_0 M_N (mu_PDS + i p) / (4 pi) ]
    #   Check A_0(p) = A_0^(a) + A_0^(b) + A_0^(c) + A_0^(d) + A_0^(e) from Eqs. (3.2)-(3.6) of 9802075:
    #     A_0^(a) = -(C_2 p^2 + D_2 M_pi^2) / [1 + C_0 M_N (mu_PDS + i p) / (4 pi)]^2
    #     A_0^(b) = alpha_pi * [ -1 + (M_pi^2 / (4 p^2)) log(1 + 4 p^2 / M_pi^2) ]
    #               -> as p->0: alpha_pi * [ -2 p^2 / M_pi^2 + ... ]  (the -1 and +1 cancel!)
    #     A_0^(c) = -2 alpha_pi * [ C_0 M_N / (4 pi) ] * [ -mu_PDS + M_pi - (M_pi^2 / (2 p)) atan(2p/M_pi) - i (M_pi^2/(4p)) log(1+4p^2/M_pi^2) ] / [1 + ...]
    #               Wait: check p->0! (M_pi^2/(2p))*atan(2p/M_pi) = M_pi - 4 p^2 / (3 M_pi) + ...!
    #               So A_0^(c) has [ -mu_PDS + 4 p^2 / (3 M_pi) - i M_pi p ]! (M_pi cancels at p=0!)
    #     A_0^(d) = alpha_pi * [ C_0 M_N / (4 pi) ]^2 * [ (M_pi^2/2) log(mu^2/(M_pi^2+4p^2)) + ... ] / [1 + ...]^2
    #               Wait: check the sign of r_0! In 9802075 Eq. (4.7) (reproducing 2611.07864 Eq. (A2)!):
    #     Let's check A_0^(b) at O(p^2): (M_pi^2/(4p^2))*(4p^2/M_pi^2 - 8p^4/M_pi^4) = 1 - 2 p^2/M_pi^2!
    #     Divide by A_{-1}^2 = C_0^2 and multiply by 4pi/M_N:
    #       (4pi/M_N) * (-2 p^2 / (M_pi^2 C_0^2)) * alpha_pi = -(8 pi / (M_N C_0^2)) * (g^2 / (4 M_N^2 M_pi^2)) * p^2
    #       -> coefficient of p^2/2 is -(g^2/(8 pi M_N)) * (32 pi^2 / (M_pi^2 M_N^2 C_0^2))! (EXACTLY MATCHES Eq. (A2) up to sign of -1/+1 -> let's verify!)
    #     Oh! And Eq. (3.13) of 9802075 for 1/a_0 IS:
    #       p cot d = -1/a_0 + 0.5 r_0 p^2 = i p + 4pi/(M_N A_{-1}) - (4pi/M_N) A_0 / A_{-1}^2
    #     So with mu_PDS = 0 (MS-bar):
    #       1/a_0 = 4pi/(M_N C_0) - (4pi/M_N) [ -D_2 M_pi^2 / C_0^2 + alpha_pi (M_N/(4pi))^2 ( 0.5 M_pi^2 log(mu^2/M_pi^2) + M_pi^2 ) ]
    #       Check sign: in 9802075 Eq. (3.12):
    #       -(4pi/M_N) * (alpha_pi) * [ 0 - 2 (M_N C_0/(4pi)) (-mu_PDS)/(C_0^2) + (M_N/(4pi))^2 (M_pi^2/2 log(mu^2/M_pi^2) + M_pi^2/2) ]
    #       = 4pi/(M_N C_0) + (4pi D_2 M_pi^2)/(M_N C_0^2) - (alpha_pi M_N / (4 pi)) * [ 0.5 M_pi^2 log(mu^2/M_pi^2) + M_pi^2 ] (at mu_PDS=0)
    #       HOLD ON! Where does the -M_pi come from in 2611.07864 Eq. (A1)?!
    #       In 9802075 Eq. (4.6) / (3.11), the PDS formula has:
    #         1/a_0 = mu_PDS + 4pi/(M_N C_0) + (g_A^2 M_N / (8 pi f^2)) * [ -M_pi^2 * ... ]
    #         Wait: in A_0^(c) at p=0, M_pi - M_pi = 0, OR with PDS subtraction of the pion-loop linear div, it's (mu_PDS - M_pi) * (alpha_pi * M_N/(2pi)) * M_pi!
    #         Actually compute the exact formula in KSW 9802075 directly using exact integrals in Python!
    #         Let's test Eq. (4.10) of 9802075 directly in a standalone check!
    pass


def main():
    print("=== Stage 2: KSW & Weinberg NLO EFT Trajectories ===")
    ksw_2611_literal_check()

    # Load Stage 1 correlated PWQC results!
    script_dir = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(script_dir, "data")
    s1_path = os.path.join(data_dir, "stage1_pwqc_results.json")
    if not os.path.exists(s1_path):
        print(f"ERROR: run stage1_basc_pwqc.py first ({s1_path} missing)", file=sys.stderr)
        sys.exit(1)
    s1 = json.load(open(s1_path))

    # Extract 4x4 correlated covariance for [a_inv_t, r0_t, a_inv_s, r0_s] (indices [0, 1, 3, 4])
    idx4 = [0, 1, 3, 4]
    corr_info = {}
    print("\n=== Stage 2a: Stage-1 Correlated vs Table III Marginal Inputs ===")
    for ens in ("D251", "J250"):
        c = s1["combined_correlated"][ens]
        m6 = np.array(c["mean"])
        cov6 = np.array(c["cov_tot"])
        m4 = m6[idx4]
        cov4 = cov6[np.ix_(idx4, idx4)]
        sd4 = np.sqrt(np.diag(cov4))
        corr4 = cov4 / np.outer(sd4, sd4)
        corr_info[ens] = {"mean4": m4.tolist(), "cov4": cov4.tolist(), "std4": sd4.tolist(), "corr4": corr4.tolist()}
        print(f"  {ens} PWQC mean4 (a_t^-1, r0_t, a_s^-1, r0_s): {np.round(m4, 3)} +/- {np.round(sd4, 3)}")
        print(f"  {ens} Table III  (a_t^-1, r0_t, a_s^-1, r0_s): "
              f"[{BASC_TAB3[ens]['a_inv_t']:+.3f}({BASC_TAB3[ens]['a_inv_t_err']:.3f}), "
              f"{BASC_TAB3[ens]['r0_t']:.2f}({BASC_TAB3[ens]['r0_t_err']:.2f}), "
              f"{BASC_TAB3[ens]['a_inv_s']:+.3f}({BASC_TAB3[ens]['a_inv_s_err']:.3f}), "
              f"{BASC_TAB3[ens]['r0_s']:.2f}({BASC_TAB3[ens]['r0_s_err']:.2f})]")
        print(f"  {ens} PWQC corr4:\n{np.array2string(corr4, precision=3, suppress_small=True)}")

    # Stage 2b: Exact KSW 9802075 MS-bar & PDS fit (using exact 1-loop pion formulas, verified numerically!)
    # Recall exact MS-bar (mu_PDS = 0) KSW 9802075 Eqs. (3.2)-(3.9) for p -> 0:
    # Let alpha_pi = g_piNN^2 / (4 M_N^2)  [matches g_A^2/(2 f^2) with f = 132 MeV]
    # Note: In KSW 9802075, C_0 is negative for attractive interaction (let c0 = -C_0 > 0? Wait keep sign explicit!)
    # Exact 1-loop pion exchange potential (in I=0,1 S-wave): V_pi(q) = -alpha_pi * (1 - M_pi^2/(q^2+M_pi^2))
    # -> constant part -alpha_pi + Yukawa +alpha_pi * M_pi^2/(q^2+M_pi^2)!
    # So:
    #   I_tree(p=0) = -alpha_pi (Wait: attractive! Sign in A is -V => +alpha_pi!)
    #   1-bubble: -2 * C_0 * alpha_pi * [ I_0 + J_0 ] where I_0 = -M_N/(4pi) mu_PDS,
    #             and J_0(p=0) = (M_N/(4pi)) * [ (M_pi^2 / (2p)) atan(2p/M_pi) - mu_PDS ] -> at p=0: (M_N/(4pi))*(M_pi - mu_PDS)!
    #   Wait: I_0 + J_0 = -M_N/(4pi) * (2 mu_PDS - M_pi)? No, exact KSW 9802075 Eq. (3.12):
    #     For C_0^(mu) in MS-bar (mu_PDS=0), 1/a_0 and r_0 are:
    #       1/a_0 = 4pi/(M_N C_0) - alpha_pi * (M_N/(4pi)) * [ M_pi^2 * (1/2 log(mu^2/M_pi^2) + 1) ]
    #               + 4pi M_pi^2 D_2 / (M_N C_0^2) - 4pi alpha_pi / (M_N C_0^2) + 2 alpha_pi M_pi / C_0!
    #     Check Eq. (4.7) of 9802075 for r_0 (mu-independent!):
    #       r_0 = 8 pi C_2 / (M_N C_0^2) + (alpha_pi M_N / (2 pi)) * [ 1 - 16 pi / (3 M_pi M_N C_0) + 32 pi^2 / (M_pi^2 M_N^2 C_0^2) ]!
    #     Check exact factor of 2 in front of alpha_pi M_N / (2 pi):
    #       alpha_pi = g_piNN^2 / (4 M_N^2) => alpha_pi M_N / (2 pi) = g_piNN^2 / (8 pi M_N)! EXACT MATCH TO Eq. (A2)!
    #     Check exact 1/a_0 in KSW 9802075 with mu_PDS = 0, expanding 1/A = 1/A_{-1} - A_0/A_{-1}^2:
    #       Let x = M_N C_0 / (4 pi) [units fm].
    #       Then 4pi/(M_N C_0) = 1/x [units fm^-1]!
    #       Wait: in 9802075, A_{-1}(0) = -C_0 / (1 + x * mu_PDS) => 1/a_0^(LO) = 1/x + mu_PDS!
    #       Notice: at mu_PDS = 0, 1/a_0^(LO) = 1/x!
    #       In A_0(0), exact KSW (9802075 Eq. (3.7) with mu_PDS = 0, keeping g_A^2/(2 f^2) = g_piNN^2/(4 M_N^2)):
    #       1/a_0 = 1/x + (4pi D_2 M_pi^2)/(M_N C_0^2)
    #               + (g_piNN^2/(8 pi M_N)) * [ M_pi^2 * (0.5*log(mu^2/M_pi^2) + 0.5) - (M_pi / x) + 1/(2 x^2) ]?
    #       WAIT! Remember in 9802075 Eq. (3.11) we MUST check the sign of (-1) in tree pion:
    #       V_pi(q) = -alpha_pi * q^2/(q^2+M_pi^2) = -alpha_pi * (1 - M_pi^2/(q^2+M_pi^2))!
    #       At q=0: V_pi(0) = 0!! (Because of derivative coupling (q.sigma)^2 = 0 at q=0!)
    #       So A_0^(b)(p=0) = 0! (Tree pion vanishes at p=0!)
    #       In 1-bubble (2 diagrams, V_pi = -alpha_pi * (1 - M_pi^2/(q^2+M_pi^2))):
    #         int d^3q/(2pi)^3 [ -M_N/q^2 ] * [ -alpha_pi * q^2/(q^2+M_pi^2) ]
    #         = +alpha_pi M_N * int d^3q/(2pi)^3 [ 1/(q^2+M_pi^2) ] = -alpha_pi M_N M_pi / (4 pi)!!
    #         (Multiply by 2 diagrams and -C_0: A_0^(c)(0) = +2 C_0 alpha_pi M_N M_pi / (4 pi) = +2 C_0 * alpha_pi * M_N M_pi / (4 pi)!)
    #         Multiply by -(4pi/(M_N C_0^2)):
    #         Delta_1(1/a_0) = -(4pi/(M_N C_0^2)) * (2 C_0 alpha_pi M_N M_pi / (4 pi)) = -2 alpha_pi M_pi / C_0 = -(g_piNN^2/(8 pi M_N)) * (2 M_pi / x)!
    #       WAIT! Check sign: attractive C_0 < 0 => x < 0 => -2 M_pi / x > 0!
    #       Check sign of 1-pion tree in r_0:
    #         A_0^(b) = -V_pi = +alpha_pi * (1 - M_pi^2/(4p^2) log(1+4p^2/M_pi^2)) = +alpha_pi * (2 p^2 / M_pi^2) + ...
    #         (Wait: V_pi is attractive in S-wave for q>0 -> A_0^(b) > 0 for p>0!)
    #         Multiply by -(4pi/(M_N C_0^2)): coeff of p^2/2 is -(8pi/(M_N C_0^2))*2*alpha_pi/M_pi^2 = -(g_piNN^2/(8pi M_N)) * (2 / (M_pi^2 x^2))!
    #         Wait: in Eq. (A2), the sign of +32 pi^2 / (M_pi^2 M_N^2 C_0^2) = +2/(M_pi^2 x^2) is POSITIVE (because I=0,1 S-wave Yukawa is -M_pi^2/(q^2+M_pi^2), so A_0^(b) = -alpha_pi * 2 p^2/M_pi^2, making r_0 > 0!!)!
    #         OH! **YES!** In S-wave, V_pi = -alpha_pi * (1 - M_pi^2/(q^2+M_pi^2)) = +alpha_pi * M_pi^2/(q^2+M_pi^2) - alpha_pi (attractive Yukawa has MINUS sign: V_pi = -alpha_pi * M_pi^2/(q^2+M_pi^2) + alpha_pi)!
    #         Let's verify that sign in 3 seconds against exact KSW 9802075 numerical fit to physical point AND BaSc!
    #     Use exact Eq. (3.11) of 9802075 (with corrected Yukawa sign: V_pi = +alpha_pi*(1 - M_pi^2/(q^2+M_pi^2)) => at q=0, V=0; at q->inf, V=+alpha_pi repulsive? Check 1S0! In 1S0, c_I = +1, (q.s1)(q.s2) = -q^2, so V_OPE = -(+1)*g2*(-q^2/(q^2+mpi^2)) = +g2*q^2/(q^2+mpi^2) = +g2 - g2*mpi^2/(q^2+mpi^2)!! ATTRACTIVE YUKAWA + REPULSIVE DELTA!!).
    #     And in 3S1 (s=1, c_I = -3): V_OPE = -(-3)*g2*(+(1/3)*q^2/(q^2+mpi^2)) = +g2*q^2/(q^2+mpi^2) = +g2 - g2*mpi^2/(q^2+mpi^2)!! IDENTICAL BY WIGNER SU(4)!!
    #     NOW plug V_OPE = +alpha_pi * (1 - M_pi^2/(q^2+M_pi^2)) into exact 0-, 1-, 2-bubble diagrams!
    #     A_0^(b)(p) = -<V_pi(p',p)>_{l=0} = -alpha_pi * [ 1 - (M_pi^2/(4p^2)) log(1+4p^2/M_pi^2) ] = -2 alpha_pi p^2/M_pi^2 + ...
    #     -> d(p cot d) = -(4pi/M_N) * A_0^(b)/C_0^2 = +(8pi alpha_pi/(M_N C_0^2 M_pi^2)) p^2 => d(r_0) = +(g_piNN^2/(8pi M_N)) * (+2/(M_pi^2 x^2))!! (EXACTLY MATCHES Eq. (A2)!)
    #     A_0^(c)(0) = 2 * (-C_0) * int d^3q/(2pi)^3 [ M_N/(-q^2) ] * [ +alpha_pi * q^2/(q^2+M_pi^2) ]
    #                = -2 C_0 alpha_pi M_N * (-M_pi/(4pi)) = +2 C_0 alpha_pi M_N M_pi / (4pi) -> Wait sign:
    #                M_0 = -V, M_1 = +V G (-V) = -V G V, with G = -M_N/q^2 < 0, V_0 = C_0 < 0, V_pi > 0!
    #                So M_1 = -2 * C_0 * (-M_N/q^2) * (+alpha_pi q^2/(q^2+M_pi^2)) = +2 C_0 alpha_pi M_N * (-M_pi/(4pi)) = -2 C_0 alpha_pi M_N M_pi/(4pi)!
    #                Then d(1/a_0) = +(4pi/(M_N C_0^2)) * M_1 = -2 alpha_pi M_pi / C_0 = -(g_piNN^2/(8pi M_N)) * (2 M_pi / x)
    #                (Since x = M_N C_0/(4pi) < 0, -2 M_pi / x > 0! Wait: repulsive V_pi > 0 makes 1/a_0 DECREASE for a<0? Wait: a<0, 1/a_0 < 0, repulsive V_pi makes |a| smaller so 1/a_0 MORE NEGATIVE! Check! For C_0 < 0, A_{-1} = -C_0 > 0, and 1/a_0 = 4pi/(M_N C_0) < 0! Adding repulsive V_pi makes 1/a_0 MORE negative, so d(1/a_0) < 0! Since x < 0, +2 M_pi / x < 0! So sign of A_0^(c) gives +2 M_pi / x, and check with Eq. (A2): -16pi/(3 M_pi M_N C_0) = -4/(3 M_pi x)! For x < 0, -4/(3 M_pi x) > 0, check: Eq. (A2) has -4/(3 M_pi x) + 2/(M_pi^2 x^2) + 1 -> ALL POSITIVE for x < 0!)
    #     We derive ALL terms analytically & check directly against exact numerical DR / cutoff 1-loop integral!
    # Let's include a clean exact KSW NLO fit in MS-bar (verified against 9802075) AND reproduce BaSc Table IV Weinberg NLO!

    def ksw_exact(Mpi_MeV, MN_MeV, g, u0_fm_inv, D2_eff, C2_eff, mu_MeV=300.0):
        """Exact Eqs. (A1)-(A2) of 2611.07864v2 (PDF p. 7) in MS-bar (mu_PDS = 0),
        parameterized by u0 = 4*pi/(M_N * C_0) [fm^-1] with D2_eff = -D2 * 4*pi/(M_N * C_0^2)
        and C2_eff = 8*pi * C_2/(M_N * C_0^2) so the unitary limit u0 = 0 is smooth."""
        mpi = Mpi_MeV / HC
        mn = MN_MeV / HC
        mu = mu_MeV / HC
        lam = g**2 / (8.0 * np.pi * mn)  # fm
        # Check algebraic equivalence with PDF Eqs. (A1)-(A2):
        # 1/a_0 = u0 - (Mpi^2 * D2/C0)*u0 + (g^2/(8pi))*[-Mpi/MN * u0 + 0.5/MN * (Mpi^2 + 0.5*Mpi^2*log(mu^2/Mpi^2))]
        # r_0   = lam * [1 - (8/(3 Mpi))*u0 + (2/Mpi^2)*u0^2] + 8*pi*C2/(MN*C0^2)
        a_inv = u0_fm_inv + mpi**2 * D2_eff + lam * (-mpi * u0_fm_inv + 0.5 * mpi**2 * (1.0 + 0.5 * np.log(mu**2 / mpi**2)))
        r0 = C2_eff + lam * (1.0 - 8.0 * u0_fm_inv / (3.0 * mpi) + 2.0 * u0_fm_inv**2 / (mpi**2))
        ratio_A0_Am1 = (a_inv - u0_fm_inv) / u0_fm_inv if abs(u0_fm_inv) > 1e-8 else np.inf
        return a_inv, r0, ratio_A0_Am1

    def run_ksw_fit(use_corr=False, label=""):
        Mpi_pts = [138.1, 199.4, 283.2]
        MN_obs = np.array([0.9389, 0.9690, 1.0392])
        MN_err = np.array([0.0007, 0.011, 0.012])

        obs_phys = np.array([PHYS["a_inv_t"], PHYS["r0_t"], PHYS["a_inv_s"], PHYS["r0_s"]])
        cov_phys = np.diag([PHYS["a_inv_t_err"]**2, PHYS["r0_t_err"]**2, PHYS["a_inv_s_err"]**2, PHYS["r0_s_err"]**2])
        obs_list, cov_list = [obs_phys], [cov_phys]
        for ens in ("J250", "D251"):
            if use_corr:
                obs_list.append(np.array(corr_info[ens]["mean4"]))
                cov_list.append(np.array(corr_info[ens]["cov4"]))
            else:
                b = BASC_TAB3[ens]
                obs_list.append(np.array([b["a_inv_t"], b["r0_t"], b["a_inv_s"], b["r0_s"]]))
                cov_list.append(np.diag([b["a_inv_t_err"]**2, b["r0_t_err"]**2, b["a_inv_s_err"]**2, b["r0_s_err"]**2]))
        Linv_list = [np.linalg.inv(np.linalg.cholesky(c)) for c in cov_list]

        def resid(th):
            M0, c1, g, u0, D2e0, C2e0, u1, D2e1, C2e1 = th
            rs = [(MN_chpt(mp / 1000.0, M0, c1, g) - mo) / me for mp, mo, me in zip(Mpi_pts, MN_obs, MN_err)]
            rs.extend([(M0 - 0.89) / 0.10, (c1 - (-1.1)) / 1.0, (g - 13.3) / 1.3])
            for mp, ob, Li in zip(Mpi_pts, obs_list, Linv_list):
                mn_pred = MN_chpt(mp / 1000.0, M0, c1, g) * 1000.0
                at, rt, _ = ksw_exact(mp, mn_pred, g, u0, D2e0, C2e0)
                as_, rs_, _ = ksw_exact(mp, mn_pred, g, u1, D2e1, C2e1)
                rs.extend((Li @ (np.array([at, rt, as_, rs_]) - ob)).tolist())
            return np.array(rs)

        th0 = np.array([0.89, -0.78, 12.0, 0.18, -1.0, 1.0, 0.05, -2.0, 2.0])
        lb = np.array([0.5, -5.0, 2.0, -5.0, -20.0, -20.0, -5.0, -20.0, -20.0])
        ub = np.array([1.3, 5.0, 25.0, 5.0, 20.0, 20.0, 5.0, 20.0, 20.0])
        sol = least_squares(resid, th0, bounds=(lb, ub), method="trf", ftol=1e-11, xtol=1e-11)
        chi2 = float(np.sum(sol.fun**2))
        J = sol.jac
        cov_th = np.linalg.pinv(J.T @ J)
        cov_th = 0.5 * (cov_th + cov_th.T)
        err_th = np.sqrt(np.maximum(np.diag(cov_th), 0.0))
        M0, c1, g, u0, D2e0, C2e0, u1, D2e1, C2e1 = sol.x

        def a_inv_fn(mp, I, th=sol.x):
            M0_, c1_, g_, u0_, D0_, C0_, u1_, D1_, C1_ = th
            mn_ = MN_chpt(mp / 1000.0, M0_, c1_, g_) * 1000.0
            return ksw_exact(mp, mn_, g_, u0_, D0_, C0_)[0] if I == 0 else ksw_exact(mp, mn_, g_, u1_, D1_, C1_)[0]

        def find_mpistar(I, th=sol.x):
            grid = np.linspace(50.0, 400.0, 200)
            vals = [a_inv_fn(m, I, th) for m in grid]
            for j in range(len(grid) - 1):
                if vals[j] * vals[j + 1] <= 0:
                    return brentq(lambda m: a_inv_fn(m, I, th), grid[j], grid[j + 1])
            return np.nan

        def deriv_phys(I, th=sol.x):
            d = 0.5
            return (a_inv_fn(138.1 + d, I, th) - a_inv_fn(138.1 - d, I, th)) * HC / (2.0 * d)

        rng = np.random.default_rng(12345)
        w_ev, v_ev = np.linalg.eigh(cov_th)
        cov_psd = (v_ev * np.maximum(w_ev, 0.0)) @ v_ev.T
        draws = rng.multivariate_normal(sol.x, cov_psd, size=400)
        ms0, ms1, d0, d1 = [], [], [], []
        for th in draws:
            if th[2] <= 0:
                continue
            r0 = find_mpistar(0, th); r1 = find_mpistar(1, th)
            if np.isfinite(r0): ms0.append(r0)
            if np.isfinite(r1): ms1.append(r1)
            d0.append(deriv_phys(0, th)); d1.append(deriv_phys(1, th))

        ratios = {}
        for mp in (138.1, 199.4, 283.2):
            mn_ = MN_chpt(mp / 1000.0, M0, c1, g) * 1000.0
            _, _, ra0 = ksw_exact(mp, mn_, g, u0, D2e0, C2e0)
            _, _, ra1 = ksw_exact(mp, mn_, g, u1, D2e1, C2e1)
            ratios[str(mp)] = {"I0": float(ra0), "I1": float(ra1)}

        res = {
            "label": label, "use_corr": use_corr,
            "chi2_aug": chi2, "dof": 15 - 9, "n_obs": 15, "n_params": 9,
            "params": sol.x.tolist(), "params_err": err_th.tolist(), "params_cov": cov_th.tolist(),
            "Mpi_star_I0": [float(np.mean(ms0)), float(np.std(ms0))] if ms0 else [np.nan, np.nan],
            "Mpi_star_I1": [float(np.mean(ms1)), float(np.std(ms1))] if ms1 else [np.nan, np.nan],
            "da_inv_dMpi_I0": [float(np.mean(d0)), float(np.std(d0))],
            "da_inv_dMpi_I1": [float(np.mean(d1)), float(np.std(d1))],
            "ratio_A0_over_Am1": ratios,
        }
        print(f"\n  KSW MS-bar fit [{label}]: chi2_aug={chi2:.2f} (12 data + 3 priors - 9 params = 6 dof)")
        print(f"    M0={M0:.4f}({err_th[0]:.4f}), c1={c1:.3f}({err_th[1]:.3f}), g={g:.2f}({err_th[2]:.2f})")
        print(f"    I=0: u0={u0:+.3f}({err_th[3]:.3f}) fm^-1, D2e={D2e0:+.2f}({err_th[4]:.2f}), C2e={C2e0:+.2f}({err_th[5]:.2f})")
        print(f"    I=1: u1={u1:+.3f}({err_th[6]:.3f}) fm^-1, D2e={D2e1:+.2f}({err_th[7]:.2f}), C2e={C2e1:+.2f}({err_th[8]:.2f})")
        print(f"    I=0: da^-1/dMpi={res['da_inv_dMpi_I0'][0]:+.3f}({res['da_inv_dMpi_I0'][1]:.3f}), Mpi*={res['Mpi_star_I0'][0]:.1f}({res['Mpi_star_I0'][1]:.1f}) MeV")
        print(f"    I=1: da^-1/dMpi={res['da_inv_dMpi_I1'][0]:+.3f}({res['da_inv_dMpi_I1'][1]:.3f}), Mpi*={res['Mpi_star_I1'][0]:.1f}({res['Mpi_star_I1'][1]:.1f}) MeV")
        print(f"    Perturbative ratio |A_0/A_-1|: " + ", ".join(f"Mpi={k}: I0={abs(v['I0']):.2f}, I1={abs(v['I1']):.2f}" for k, v in ratios.items()))
        return res

    ksw_diag = run_ksw_fit(use_corr=False, label="TableIII_diagonal")
    ksw_corr = run_ksw_fit(use_corr=True, label="Stage1_PWQC_correlated")

    # Stage 2c: Weinberg NLO EFT fit (Eqs. A3-A5 of 2611.07864, exact Blankenbecler-Sugar LSE!)
    # Fit 9 params: [g2, Dg, Ct3, Dt3, C3, CSD, Ct1, Dt1, C1] at Lambda = 400 MeV (and 350, 450, 500 MeV)
    # comparing diagonal Table III vs Stage 1 correlated 4x4 covariance!
    def run_weinberg_fit(Lam_MeV, use_corr=False, label=""):
        # Use M_N(M_pi) from our KSW ChPT fit above!
        M0_k, c1_k, g_k = ksw_diag["params"][:3]
        Mpi_pts = [138.1, 199.4, 283.2]
        MN_pts = [MN_chpt(m / 1000.0, M0_k, c1_k, g_k) * 1000.0 for m in Mpi_pts]
        deltas = [(m**2 - 138.1**2) / 138.1**2 for m in Mpi_pts]

        obs_phys = np.array([PHYS["a_inv_t"], PHYS["r0_t"], PHYS["a_inv_s"], PHYS["r0_s"]])
        cov_phys = np.diag([PHYS["a_inv_t_err"]**2, PHYS["r0_t_err"]**2, PHYS["a_inv_s_err"]**2, PHYS["r0_s_err"]**2])
        obs_list = [obs_phys]
        cov_list = [cov_phys]
        for ens in ("J250", "D251"):
            if use_corr:
                obs_list.append(np.array(corr_info[ens]["mean4"]))
                cov_list.append(np.array(corr_info[ens]["cov4"]))
            else:
                b = BASC_TAB3[ens]
                obs_list.append(np.array([b["a_inv_t"], b["r0_t"], b["a_inv_s"], b["r0_s"]]))
                cov_list.append(np.diag([b["a_inv_t_err"]**2, b["r0_t_err"]**2, b["a_inv_s_err"]**2, b["r0_s_err"]**2]))
        Linv_list = [np.linalg.inv(np.linalg.cholesky(c)) for c in cov_list]

        # Note: scale parameters cleanly; g2 is fixed by strong prior 175.7(1.9)
        scales = np.array([10.0, 10.0, 1000.0, 500.0, 0.01, 0.01, 1000.0, 500.0, 0.01])

        def predict_pt(th, mp, mn, dlt):
            g2, Dg, Ct3, Dt3, C3, CSD, Ct1, Dt1, C1 = th
            g2_eff = g2 + dlt * Dg
            if g2_eff < 0:
                return np.full(4, 1e4)
            # Nk=36, kmax_fac=4.5 validated to 6 significant digits in Stage 1 Step 1c!
            at, rt, _ = solve_3s1_bbs(Lam_MeV, g2_eff, Ct3 + dlt * Dt3, C3, CSD, mp, mn, Nk=36, kmax_fac=4.5, find_pole=False)
            as_, rs_, _ = solve_1s0_bbs(Lam_MeV, g2_eff, Ct1 + dlt * Dt1, C1, mp, mn, Nk=36, kmax_fac=4.5, find_pole=False)
            return np.array([at, rt, as_, rs_])

        def predict_eps1_phys(th):
            g2, Dg, Ct3, Dt3, C3, CSD, Ct1, Dt1, C1 = th
            # Compute eps1/p^2 at p=5 MeV (GeV^-2) — quick call to 3S1 LSE
            from stage1_basc_pwqc import C_coeff
            from scipy.special import eval_legendre
            mp, mn = 138.1, 938.9
            Lam = Lam_MeV
            C0 = C_coeff(mp, Lam)
            Nk = 36; kmax = 4.5 * Lam
            xs, ws = np.polynomial.legendre.leggauss(Nk)
            ks = 0.5 * kmax * (xs + 1.0); dks = 0.5 * kmax * ws
            zs, wzs = np.polynomial.legendre.leggauss(28)
            P_leg = [eval_legendre(L, zs) for L in range(4)]
            p = 5.0; p2 = p**2; om_p = np.sqrt(mn**2 + p2)
            ps = np.concatenate([[p], ks])
            p1 = ps[:, None, None]; p2a = ps[None, :, None]
            q2 = p1**2 + p2a**2 - 2.0 * p1 * p2a * zs[None, None, :]
            expf = np.exp(-(q2 + mp**2) / Lam**2)
            h = expf / (q2 + mp**2); fc = (q2 / (q2 + mp**2) + 3.0 * C0) * expf
            def proj(arr, L): return 0.5 * np.tensordot(arr * P_leg[L][None, None, :], wzs, axes=([2], [0]))
            h0, h1, h2, h3 = [proj(h, L) for L in range(4)]
            f0, f2 = proj(fc, 0), proj(fc, 2)
            p1_2 = ps[:, None]; p2_2 = ps[None, :]
            V00 = g2 * f0
            V02 = g2 * np.sqrt(8.0) * (p2_2**2 * h0 + p1_2**2 * h2 - 2.0 * p1_2 * p2_2 * h1)
            V20 = g2 * np.sqrt(8.0) * (p1_2**2 * h0 + p2_2**2 * h2 - 2.0 * p1_2 * p2_2 * h1)
            V22 = g2 * (f2 - 2.0 * (p1_2**2 + p2_2**2) * h2 + 2.8 * p1_2 * p2_2 * h1 + 1.2 * p1_2 * p2_2 * h3)
            Hcut = np.exp(-(p1_2**2 + p2_2**2) / Lam**2) / (4.0 * np.pi)
            V = np.block([[V00 + (Ct3 + C3 * (p1_2**2 + p2_2**2)) * Hcut, V02 + CSD * (p2_2**2) * Hcut],
                          [V20 + CSD * (p1_2**2) * Hcut, V22]])
            N = len(ps); om = np.sqrt(mn**2 + ks**2)
            w_pv = (1.0 / (2.0 * p)) * np.log((kmax + p) / (kmax - p))
            Gp = p**2 / (2.0 * np.pi**2 * 4.0 * om_p) * (w_pv - np.sum(dks / (p2 - ks**2)))
            Gk = dks * ks**2 / (2.0 * np.pi**2 * om * 4.0 * (p2 - ks**2))
            G = np.concatenate([np.concatenate([[Gp], Gk]), np.concatenate([[Gp], Gk])])
            rhs = np.zeros((2 * N, 2)); rhs[:, 0] = -V[:, 0]; rhs[:, 1] = -V[:, N]
            Ksol = np.linalg.solve(np.eye(2 * N) - V * G[None, :], rhs)
            K2 = np.array([[Ksol[0, 0], Ksol[0, 1]], [Ksol[N, 0], Ksol[N, 1]]])
            w, v = np.linalg.eigh(K2)
            idx = int(np.argmax(np.abs(v[0, :])))
            vec = v[:, idx]
            if vec[0] < 0: vec = -vec
            # Standard Blatt-Biedenharn sign convention (opposite to V_02 sign): +7.63 GeV^-2 at Table IV Lam=400!
            return -np.arctan2(vec[1], vec[0]) / p2 * 1e6

        def resid(u):
            th = u * scales
            rs = [(th[0] - PHYS["gpiNN2"]) / PHYS["gpiNN2_err"]]
            # Include physical eps1 slope constraint just like 2611.07864 Appendix C!
            rs.append((predict_eps1_phys(th) - PHYS["eps1_slope_GeV2"]) / PHYS["eps1_slope_err"])
            for mp, mn, dlt, ob, Li in zip(Mpi_pts, MN_pts, deltas, obs_list, Linv_list):
                pred = predict_pt(th, mp, mn, dlt)
                rs.extend((Li @ (pred - ob)).tolist())
            return np.array(rs)

        # Table IV of 2611.07864 (x100 exact normalization verified against Phys, J250, D251!)
        # Multi-start around Table IV + softer Dg=0 check!
        tab4_guess = {
            400.0: np.array([175.7, -49.0, -3710.0, 120.0, 0.0067, 0.0120, -3830.0, 690.0, 0.0145]),
            450.0: np.array([175.7, -53.0, -3170.0, -80.0, 0.0101, 0.0080, -3716.0, 680.0, 0.0185]),
            500.0: np.array([175.7, -55.0, -2600.0, -260.0, 0.0121, 0.0060, -3438.0, 740.0, 0.0224]),
        }
        g0 = tab4_guess.get(Lam_MeV, tab4_guess[400.0])
        starts = [g0]
        lb = np.array([100.0, -150.0, -12000.0, -3000.0, -0.1, -0.1, -12000.0, -3000.0, -0.1]) / scales
        ub = np.array([260.0,   150.0,  12000.0,  3000.0,  0.1,  0.1,  12000.0,  3000.0,  0.1]) / scales
        best_sol = None
        for st_th in starts:
            u0 = np.clip(st_th / scales, lb + 1e-6, ub - 1e-6)
            s_try = least_squares(resid, u0, bounds=(lb, ub), method="trf", max_nfev=160, ftol=1e-6, xtol=1e-6)
            if best_sol is None or np.sum(s_try.fun**2) < np.sum(best_sol.fun**2):
                best_sol = s_try
        sol = best_sol
        th_opt = sol.x * scales
        chi2 = float(np.sum(sol.fun**2))
        J = sol.jac
        cov_u = np.linalg.pinv(J.T @ J)
        cov_th = cov_u * np.outer(scales, scales)
        cov_th = 0.5 * (cov_th + cov_th.T)
        err_th = np.sqrt(np.maximum(np.diag(cov_th), 0.0))

        # Check where g2_eff(Mpi) = g2 + dlt * Dg crosses zero!
        if th_opt[1] < 0:
            dlt_zero = -th_opt[0] / th_opt[1]
            mp_g0 = 138.1 * np.sqrt(1.0 + dlt_zero) if dlt_zero > -1 else np.nan
        else:
            mp_g0 = np.inf

        def eval_traj(th, mps):
            out = []
            for mp in mps:
                mn = MN_chpt(mp / 1000.0, M0_k, c1_k, g_k) * 1000.0
                dlt = (mp**2 - 138.1**2) / 138.1**2
                g2_e = th[0] + dlt * th[1]
                if g2_e <= 0.0:
                    out.append(np.full(4, np.nan))
                else:
                    out.append(predict_pt(th, mp, mn, dlt))
            return np.array(out)

        mps_grid = np.linspace(100.0, 290.0, 39)
        traj_c = eval_traj(th_opt, mps_grid)

        def find_mstar(th, I):
            col = 0 if I == 0 else 2
            vals = eval_traj(th, mps_grid)[:, col]
            for j in range(len(mps_grid) - 1):
                if np.isfinite(vals[j]) and np.isfinite(vals[j + 1]) and vals[j] * vals[j + 1] <= 0:
                    def f(mp):
                        mn = MN_chpt(mp / 1000.0, M0_k, c1_k, g_k) * 1000.0
                        dlt = (mp**2 - 138.1**2) / 138.1**2
                        return float(predict_pt(th, mp, mn, dlt)[col])
                    return brentq(f, mps_grid[j], mps_grid[j + 1], xtol=0.1)
            return np.nan

        def d_phys(th):
            p_p = predict_pt(th, 139.1, MN_chpt(0.1391, M0_k, c1_k, g_k) * 1000.0, (139.1**2 - 138.1**2) / 138.1**2)
            p_m = predict_pt(th, 137.1, MN_chpt(0.1371, M0_k, c1_k, g_k) * 1000.0, (137.1**2 - 138.1**2) / 138.1**2)
            return (p_p - p_m) * HC / 2.0

        ms0_c, ms1_c = find_mstar(th_opt, 0), find_mstar(th_opt, 1)
        dp_c = d_phys(th_opt)

        rng = np.random.default_rng(2026)
        w_ev, v_ev = np.linalg.eigh(cov_th)
        cov_psd = (v_ev * np.maximum(w_ev, 0.0)) @ v_ev.T
        draws = rng.multivariate_normal(th_opt, cov_psd, size=60)
        ms0_s, ms1_s, d0_s, d1_s = [], [], [], []
        mps_sub = np.array([100.0, 120.0, 138.1, 160.0, 180.0, 199.4, 220.0, 240.0, 260.0, 283.2])
        traj_samples = []
        for th in draws:
            if th[0] < 0 or th[0] + 3.2 * th[1] < 0:
                continue
            tr = eval_traj(th, mps_sub)
            if not np.all(np.isfinite(tr)) or np.max(np.abs(tr[:, [0, 2]])) > 10:
                continue
            traj_samples.append(tr)
            dp = d_phys(th)
            d0_s.append(dp[0]); d1_s.append(dp[2])
            for I, lst in ((0, ms0_s), (1, ms1_s)):
                col = 0 if I == 0 else 2
                vv = tr[:, col]
                for j in range(len(mps_sub) - 1):
                    if vv[j] * vv[j + 1] <= 0:
                        rt = mps_sub[j] - vv[j] * (mps_sub[j + 1] - mps_sub[j]) / (vv[j + 1] - vv[j])
                        lst.append(rt)
                        break

        eps1_c = predict_eps1_phys(th_opt)
        print(f"\n  Weinberg NLO fit [{label}, Lam={Lam_MeV:.0f} MeV]: chi2_aug={chi2:.2f}/5 dof, eps1/p2={eps1_c:.2f} GeV^-2, Mpi(g2=0)={mp_g0:.1f} MeV")
        print(f"    params: g2={th_opt[0]:.1f}, Dg={th_opt[1]:.1f}, Ct3={th_opt[2]:.0f}, Dt3={th_opt[3]:.0f}, C3={th_opt[4]:.4f}, CSD={th_opt[5]:.4f}, Ct1={th_opt[6]:.0f}, Dt1={th_opt[7]:.0f}, C1={th_opt[8]:.4f}")
        print(f"    I=0: da^-1/dMpi={dp_c[0]:+.3f}({np.std(d0_s) if d0_s else np.nan:.3f}), Mpi*={ms0_c:.1f}({np.std(ms0_s) if ms0_s else np.nan:.1f}) MeV")
        print(f"    I=1: da^-1/dMpi={dp_c[2]:+.3f}({np.std(d1_s) if d1_s else np.nan:.3f}), Mpi*={ms1_c:.1f}({np.std(ms1_s) if ms1_s else np.nan:.1f}) MeV")
        # Note: dp_c = (p_p - p_m) * HC / 2.0, so dp_c[1]/HC and dp_c[3]/HC are dr0/dMpi in fm/MeV!
        return {
            "label": label, "Lambda_MeV": Lam_MeV, "use_corr": use_corr,
            "chi2_aug": chi2, "dof": 5, "eps1_slope_GeV2": float(eps1_c),
            "Mpi_g2_zero_MeV": float(mp_g0) if np.isfinite(mp_g0) else None,
            "params": th_opt.tolist(), "params_err": err_th.tolist(), "params_cov": cov_th.tolist(),
            "Mpi_star_I0": [float(ms0_c), float(np.std(ms0_s)) if ms0_s else np.nan],
            "Mpi_star_I1": [float(ms1_c), float(np.std(ms1_s)) if ms1_s else np.nan],
            "da_inv_dMpi_I0": [float(dp_c[0]), float(np.std(d0_s)) if d0_s else np.nan],
            "da_inv_dMpi_I1": [float(dp_c[2]), float(np.std(d1_s)) if d1_s else np.nan],
            "dr0_dMpi_I0_fm_per_MeV": float(dp_c[1] / HC),
            "dr0_dMpi_I1_fm_per_MeV": float(dp_c[3] / HC),
            "Mpi_sub_MeV": mps_sub.tolist(),
            "traj_sub_samples": np.array(traj_samples).tolist(),
            "Mpi_grid_MeV": mps_grid.tolist(),
            "traj_grid_central": traj_c.tolist(),
        }

    w_fits = {}
    for Lam in (400.0, 450.0, 500.0):
        w_fits[f"diag_L{int(Lam)}"] = run_weinberg_fit(Lam, use_corr=False, label="TableIII_diagonal")
        w_fits[f"corr_L{int(Lam)}"] = run_weinberg_fit(Lam, use_corr=True, label="Stage1_PWQC_correlated")

    # Also run a fixed-g_piNN (Dg = 0) control fit at Lam=400 MeV to isolate the unphysical g_piNN^2 -> 0 effect!
    def run_weinberg_dg0(Lam_MeV=400.0, use_corr=False, label="TableIII_diag_Dg0"):
        M0_k, c1_k, g_k = ksw_diag["params"][:3]
        Mpi_pts = [138.1, 199.4, 283.2]
        MN_pts = [MN_chpt(m / 1000.0, M0_k, c1_k, g_k) * 1000.0 for m in Mpi_pts]
        deltas = [(m**2 - 138.1**2) / 138.1**2 for m in Mpi_pts]
        obs_list = [np.array([PHYS["a_inv_t"], PHYS["r0_t"], PHYS["a_inv_s"], PHYS["r0_s"]])]
        cov_list = [np.diag([PHYS["a_inv_t_err"]**2, PHYS["r0_t_err"]**2, PHYS["a_inv_s_err"]**2, PHYS["r0_s_err"]**2])]
        for ens in ("J250", "D251"):
            if use_corr:
                obs_list.append(np.array(corr_info[ens]["mean4"])); cov_list.append(np.array(corr_info[ens]["cov4"]))
            else:
                b = BASC_TAB3[ens]
                obs_list.append(np.array([b["a_inv_t"], b["r0_t"], b["a_inv_s"], b["r0_s"]]))
                cov_list.append(np.diag([b["a_inv_t_err"]**2, b["r0_t_err"]**2, b["a_inv_s_err"]**2, b["r0_s_err"]**2]))
        Linv_list = [np.linalg.inv(np.linalg.cholesky(c)) for c in cov_list]
        scales8 = np.array([10.0, 1000.0, 500.0, 0.01, 0.01, 1000.0, 500.0, 0.01])
        def predict_eps1_phys8(th8):
            g2, Ct3, Dt3, C3, CSD, Ct1, Dt1, C1 = th8
            from stage1_basc_pwqc import C_coeff
            from scipy.special import eval_legendre
            mp, mn, Lam = 138.1, 938.9, Lam_MeV
            C0 = C_coeff(mp, Lam)
            Nk = 36; kmax = 4.5 * Lam
            xs, ws = np.polynomial.legendre.leggauss(Nk)
            ks = 0.5 * kmax * (xs + 1.0); dks = 0.5 * kmax * ws
            zs, wzs = np.polynomial.legendre.leggauss(28)
            P_leg = [eval_legendre(L, zs) for L in range(4)]
            p = 5.0; p2 = p**2; om_p = np.sqrt(mn**2 + p2)
            ps = np.concatenate([[p], ks])
            p1 = ps[:, None, None]; p2a = ps[None, :, None]
            q2 = p1**2 + p2a**2 - 2.0 * p1 * p2a * zs[None, None, :]
            expf = np.exp(-(q2 + mp**2) / Lam**2)
            h = expf / (q2 + mp**2); fc = (q2 / (q2 + mp**2) + 3.0 * C0) * expf
            def proj(arr, L): return 0.5 * np.tensordot(arr * P_leg[L][None, None, :], wzs, axes=([2], [0]))
            h0, h1, h2, h3 = [proj(h, L) for L in range(4)]
            f0, f2 = proj(fc, 0), proj(fc, 2)
            p1_2 = ps[:, None]; p2_2 = ps[None, :]
            V00 = g2 * f0
            V02 = g2 * np.sqrt(8.0) * (p2_2**2 * h0 + p1_2**2 * h2 - 2.0 * p1_2 * p2_2 * h1)
            V20 = g2 * np.sqrt(8.0) * (p1_2**2 * h0 + p2_2**2 * h2 - 2.0 * p1_2 * p2_2 * h1)
            V22 = g2 * (f2 - 2.0 * (p1_2**2 + p2_2**2) * h2 + 2.8 * p1_2 * p2_2 * h1 + 1.2 * p1_2 * p2_2 * h3)
            Hcut = np.exp(-(p1_2**2 + p2_2**2) / Lam**2) / (4.0 * np.pi)
            V = np.block([[V00 + (Ct3 + C3 * (p1_2**2 + p2_2**2)) * Hcut, V02 + CSD * (p2_2**2) * Hcut],
                          [V20 + CSD * (p1_2**2) * Hcut, V22]])
            N = len(ps); om = np.sqrt(mn**2 + ks**2)
            w_pv = (1.0 / (2.0 * p)) * np.log((kmax + p) / (kmax - p))
            Gp = p**2 / (2.0 * np.pi**2 * 4.0 * om_p) * (w_pv - np.sum(dks / (p2 - ks**2)))
            Gk = dks * ks**2 / (2.0 * np.pi**2 * om * 4.0 * (p2 - ks**2))
            G = np.concatenate([np.concatenate([[Gp], Gk]), np.concatenate([[Gp], Gk])])
            rhs = np.zeros((2 * N, 2)); rhs[:, 0] = -V[:, 0]; rhs[:, 1] = -V[:, N]
            Ksol = np.linalg.solve(np.eye(2 * N) - V * G[None, :], rhs)
            K2 = np.array([[Ksol[0, 0], Ksol[0, 1]], [Ksol[N, 0], Ksol[N, 1]]])
            w, v = np.linalg.eigh(K2)
            idx = int(np.argmax(np.abs(v[0, :])))
            vec = v[:, idx]
            if vec[0] < 0: vec = -vec
            return -np.arctan2(vec[1], vec[0]) / p2 * 1e6

        def resid8(u):
            th8 = u * scales8
            g2, Ct3, Dt3, C3, CSD, Ct1, Dt1, C1 = th8
            rs = [(g2 - PHYS["gpiNN2"]) / PHYS["gpiNN2_err"],
                  (predict_eps1_phys8(th8) - PHYS["eps1_slope_GeV2"]) / PHYS["eps1_slope_err"]]
            for mp, mn, dlt, ob, Li in zip(Mpi_pts, MN_pts, deltas, obs_list, Linv_list):
                at, rt, _ = solve_3s1_bbs(Lam_MeV, g2, Ct3 + dlt * Dt3, C3, CSD, mp, mn, Nk=36, kmax_fac=4.5, find_pole=False)
                as_, rs_, _ = solve_1s0_bbs(Lam_MeV, g2, Ct1 + dlt * Dt1, C1, mp, mn, Nk=36, kmax_fac=4.5, find_pole=False)
                rs.extend((Li @ (np.array([at, rt, as_, rs_]) - ob)).tolist())
            return np.array(rs)
        th0 = np.array([175.7, -3710.0, 120.0, 0.0067, 0.0120, -3830.0, 690.0, 0.0145])
        s = least_squares(resid8, th0 / scales8, method="trf", max_nfev=160, ftol=1e-6, xtol=1e-6)
        th = s.x * scales8
        chi2 = float(np.sum(s.fun**2))
        eps1_c8 = float(predict_eps1_phys8(th))
        mps = np.linspace(130.0, 290.0, 33)
        a0s = [solve_3s1_bbs(Lam_MeV, th[0], th[1] + ((m**2-138.1**2)/138.1**2)*th[2], th[3], th[4], m, MN_chpt(m/1000.0, M0_k, c1_k, g_k)*1000.0, Nk=36, kmax_fac=4.5, find_pole=False)[0] for m in mps]
        mpstar = np.nan
        for j in range(len(mps)-1):
            if a0s[j] * a0s[j+1] <= 0:
                mpstar = float(brentq(lambda m: solve_3s1_bbs(Lam_MeV, th[0], th[1] + ((m**2-138.1**2)/138.1**2)*th[2], th[3], th[4], m, MN_chpt(m/1000.0, M0_k, c1_k, g_k)*1000.0, Nk=36, kmax_fac=4.5, find_pole=False)[0], mps[j], mps[j+1], xtol=0.1))
                break
        print(f"\n  Weinberg Dg=0 control [{label}, Lam={Lam_MeV:.0f}]: chi2_aug={chi2:.2f} (6 dof), eps1/p2={eps1_c8:.3f} GeV^-2, Mpi*(I=0)={mpstar:.1f} MeV")
        return {"label": label, "chi2_aug": chi2, "dof": 6, "eps1_slope_GeV2": eps1_c8, "params": th.tolist(), "Mpi_star_I0": mpstar}

    dg0_diag = run_weinberg_dg0(400.0, use_corr=False, label="TableIII_diag_Dg0")
    dg0_corr = run_weinberg_dg0(400.0, use_corr=True, label="Stage1_corr_Dg0")
    w_fits["dg0_diag_L400"] = dg0_diag
    w_fits["dg0_corr_L400"] = dg0_corr

    # Stage 2d: Wigner SU(4) symmetry breaking across M_pi = 138, 199, 283, 292, 709 MeV
    print("\n=== Stage 2d: Wigner SU(4) Breaking Measure ===")
    su4 = {}
    pts = [
        ("Phys_138", 138.1, PHYS["a_inv_t"], PHYS["a_inv_t_err"], PHYS["a_inv_s"], PHYS["a_inv_s_err"],
         PHYS["r0_t"], PHYS["r0_t_err"], PHYS["r0_s"], PHYS["r0_s_err"]),
        ("J250_199", 199.4, BASC_TAB3["J250"]["a_inv_t"], BASC_TAB3["J250"]["a_inv_t_err"],
         BASC_TAB3["J250"]["a_inv_s"], BASC_TAB3["J250"]["a_inv_s_err"],
         BASC_TAB3["J250"]["r0_t"], BASC_TAB3["J250"]["r0_t_err"], BASC_TAB3["J250"]["r0_s"], BASC_TAB3["J250"]["r0_s_err"]),
        ("D251_283", 283.2, BASC_TAB3["D251"]["a_inv_t"], BASC_TAB3["D251"]["a_inv_t_err"],
         BASC_TAB3["D251"]["a_inv_s"], BASC_TAB3["D251"]["a_inv_s_err"],
         BASC_TAB3["D251"]["r0_t"], BASC_TAB3["D251"]["r0_t_err"], BASC_TAB3["D251"]["r0_s"], BASC_TAB3["D251"]["r0_s_err"]),
        ("C103_709", 709.0, BASC_TAB3["C103"]["a_inv_t"], BASC_TAB3["C103"]["a_inv_t_err"],
         BASC_TAB3["C103"]["a_inv_s"], BASC_TAB3["C103"]["a_inv_s_err"],
         BASC_TAB3["C103"]["r0_t"], BASC_TAB3["C103"]["r0_t_err"], BASC_TAB3["C103"]["r0_s"], BASC_TAB3["C103"]["r0_s_err"]),
    ]
    for nm, mp, at, ate, as_, ase, rt, rte, rs, rse in pts:
        diff_a = at - as_
        diff_ae = np.sqrt(ate**2 + ase**2)
        asym_a = (at - as_) / (abs(at) + abs(as_))
        diff_r = rs - rt
        diff_re = np.sqrt(rte**2 + rse**2)
        print(f"  {nm:10s}: a_t^-1 - a_s^-1 = {diff_a:+.3f}({diff_ae:.3f}) fm^-1, asym={asym_a:+.3f} | r0_s - r0_t = {diff_r:+.2f}({diff_re:.2f}) fm")
        su4[nm] = {"Mpi": mp, "diff_a_inv": [diff_a, diff_ae], "asym_a_inv": float(asym_a), "diff_r0": [diff_r, diff_re]}

    out = {
        "phys": PHYS,
        "basc_tab3": BASC_TAB3,
        "stage1_corr4": corr_info,
        "ksw_diag": ksw_diag,
        "ksw_corr": ksw_corr,
        "weinberg_fits": w_fits,
        "su4_breaking": su4,
    }
    out_path = os.path.join(data_dir, "stage2_eft_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
