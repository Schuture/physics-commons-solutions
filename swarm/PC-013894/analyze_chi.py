#!/usr/bin/env python3
"""Common-scheme lattice comparison for PC-013894.

Run python3 analyze_chi.py from this directory. The input tables in data/
and companion modules suffice for an offline calculation.
The outputs are results_summary.json and result.json. See README.md for fast checks.
"""
import json
import math
import os
import time
import mpmath as mp
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import ive

from correlated_fit import correlated_fits
from make_result import write_result

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
OUT_JSON = os.path.join(HERE, "results_summary.json")

HBARC = 197.3269804  # MeV * fm
ZETA3 = float(mp.zeta(3))
ZETA_P_M1 = float(mp.diff(mp.zeta, -1))
GAMMA_E = float(mp.euler)
ALPHA_HALF = float(1.0 / 6.0 - mp.log(2) / 6.0 - 17.0 / 72.0 - 2.0 * mp.diff(mp.zeta, -1))

# Boccaletti & Nogradi, JHEP 03 (2020) 045, arXiv:2001.03383, Eq. (cmsbar) & (param)
C0_MS = 5.0 / 6.0 + math.log(2.0) - 2.0 * math.log(math.pi)
C1_MS = 4.0 * ZETA_P_M1 + 11.0 / 36.0 - (11.0 / 3.0) * math.log(2.0)
C2_MS = -4.0 * ZETA_P_M1 - 67.0 / 396.0 - (1.0 / 3.0) * math.log(2.0)
C2_PV = 2.0 * ALPHA_HALF
A_PARAM_COEFFS = (0.247153244, 1.356391323, 0.675021523, 0.145446632, 0.008359667)

# Common physical quark-mass inputs from opened papers:
# z = m_u/m_d = 0.48(3) [Grilli di Cortona et al. 2015, arXiv:1511.02867]
# m_s / m_l^phys = 27.42(12) [quoted in Ding et al. 2026, arXiv:2611.09150]
# m_l^MSbar(2 GeV) = 3.427(51) MeV [quoted in Kotov et al. 2025, arXiv:2502.15407]
# m_s^MSbar(2 GeV) = 93.6 MeV [quoted in Petreczky et al. 2016, arXiv:1606.03145]
# m_c(m_c) = 1.27(2) GeV (standard PDG charm scale; cross-checked with Lambda4=292(16) MeV [2001.03383])
Z_UD = 0.48
Z_UD_ERR = 0.03
H_PHYS_INV = 27.42
H_PHYS_INV_ERR = 0.12
H_PHYS = 1.0 / H_PHYS_INV
ML_2GEV_MEV = 3.427
ML_2GEV_ERR_MEV = 0.051
MS_2GEV_MEV = 93.6
MC_MC_GEV = 1.27
MC_MC_ERR_GEV = 0.02
MZ_GEV = 91.1876
AS_MZ = 0.1180
AS_MZ_ERR = 0.0009
MB_MB_GEV = 4.18


def load_json(name):
    with open(os.path.join(DATA_DIR, name)) as f:
        return json.load(f)


# ==============================================================================
# Helpers: 4-loop QCD RG, Boccaletti-Nogradi A(lam), DHLM F_c(m*rho)
# ==============================================================================
def beta_coeffs(nf):
    b0 = (11.0 - 2.0 / 3.0 * nf) / 4.0
    b1 = (102.0 - 38.0 / 3.0 * nf) / 16.0
    b2 = (2857.0 / 2.0 - 5033.0 / 18.0 * nf + 325.0 / 54.0 * nf**2) / 64.0
    b3 = (
        149753.0 / 6.0
        + 3564.0 * ZETA3
        - (1078361.0 / 162.0 + 6508.0 / 27.0 * ZETA3) * nf
        + (50065.0 / 162.0 + 6472.0 / 81.0 * ZETA3) * nf**2
        + 1093.0 / 729.0 * nf**3
    ) / 256.0
    return (b0, b1, b2, b3)


def gamma_coeffs(nf):
    g0 = 1.0
    g1 = (202.0 / 3.0 - 20.0 / 9.0 * nf) / 16.0
    g2 = (1249.0 - (2216.0 / 27.0 + 160.0 / 3.0 * ZETA3) * nf - 140.0 / 81.0 * nf**2) / 64.0
    return (g0, g1, g2)


def run_as_pt(mu0, as0, mu1, nf, loops=4):
    if abs(mu0 - mu1) < 1e-12:
        return as0
    bs = beta_coeffs(nf)[:loops]
    sol = solve_ivp(
        lambda t, y: [-sum(b * y[0] ** (k + 2) for k, b in enumerate(bs))],
        (math.log(mu0**2), math.log(mu1**2)),
        [as0 / math.pi],
        method="DOP853",
        rtol=1e-12,
        atol=1e-15,
    )
    if not sol.success:
        raise RuntimeError(f"Coupling evolution failed: {sol.message}")
    return float(sol.y[0, -1] * math.pi)


def run_as_from_lambda(mu, lam, nf, loops=4):
    bs = beta_coeffs(nf)[:loops]
    b0, b1, b2, b3 = beta_coeffs(nf)
    mu_hi = max(100.0, 20.0 * lam, mu)
    L = math.log((mu_hi / lam) ** 2)
    ll = math.log(L)
    B1, B2, B3 = b1 / b0, b2 / b0, b3 / b0
    a_hi = (
        1.0
        / (b0 * L)
        * (
            1.0
            - B1 / (b0 * L) * ll
            + (B1 / (b0 * L)) ** 2 * (ll**2 - ll - 1.0 + B2 / B1**2)
            + (B1 / (b0 * L)) ** 3
            * (-ll**3 + 2.5 * ll**2 + 2.0 * ll - 0.5 - 3.0 * B2 / B1**2 * ll + B3 / (2.0 * B1**3))
        )
    )
    sol = solve_ivp(
        lambda t, y: [-sum(b * y[0] ** (k + 2) for k, b in enumerate(bs))],
        (math.log(mu_hi**2), math.log(mu**2)),
        [a_hi],
        method="DOP853",
        rtol=1e-12,
        atol=1e-15,
    )
    if not sol.success:
        raise RuntimeError(f"Coupling evolution failed: {sol.message}")
    return float(sol.y[0, -1] * math.pi)


def lambda_from_as(mu, alpha_s, nf, loops=4):
    bs = beta_coeffs(nf)[:loops]
    mu_hi = 1000.0
    a_hi = run_as_pt(mu, alpha_s, mu_hi, nf, loops=loops) / math.pi
    b0, b1 = bs[0], bs[1]

    def integr(x):
        den = sum(b * x ** (k + 2) for k, b in enumerate(bs))
        return 1.0 / den - 1.0 / (b0 * x * x) + b1 / (b0 * b0 * x)

    val, _ = quad(integr, 1e-7, a_hi, epsabs=1e-10, epsrel=1e-10)
    L = 1.0 / (b0 * a_hi) + (b1 / (b0 * b0)) * math.log(b0 * a_hi) - val
    return float(mu_hi * math.exp(-0.5 * L))


def run_mass(mu0, m0, as0, mu1, nf, loops=3):
    if abs(mu0 - mu1) < 1e-12:
        return m0
    bs = beta_coeffs(nf)[: loops + 1]
    gs = gamma_coeffs(nf)[:loops]
    sol = solve_ivp(
        lambda t, y: [
            -sum(b * y[0] ** (k + 2) for k, b in enumerate(bs)),
            -sum(g * y[0] ** (k + 1) for k, g in enumerate(gs)),
        ],
        (math.log(mu0**2), math.log(mu1**2)),
        [as0 / math.pi, math.log(m0)],
        method="DOP853",
        rtol=1e-12,
        atol=1e-15,
    )
    if not sol.success:
        raise RuntimeError(f"Mass evolution failed: {sol.message}")
    return float(math.exp(sol.y[1, -1]))


def A12_bn(lam):
    """12*A_param(lam) from Boccaletti & Nogradi (2001.03383) Eq. (param)."""
    p0, p1, p2, p3, p4 = A_PARAM_COEFFS
    l2 = lam * lam
    return -p0 * math.log(1.0 + l2 * (p1 + l2 * (p2 + l2 * (p3 + l2 * p4))))


def A12_gpy(lam):
    """12*A_GPY(lam) from Gross-Pisarski-Yaffe as quoted in 2001.03383 Eq. (agpy)."""
    if lam <= 0.0:
        return 0.0
    return -math.log(1.0 + lam * lam / 3.0) + 12.0 * 0.01289764 / (1.0 + 0.15858 * lam ** (-1.5)) ** 8


def f_F_debye(w):
    """Massive Dirac fermion fraction of 1-loop Debye mass squared, w = m/T."""
    if w <= 0.0:
        return 1.0
    if w > 30.0:
        return 0.0
    val, _ = quad(
        lambda x: (2.0 * x * x + w * w) / (math.hypot(x, w) * (math.exp(math.hypot(x, w)) + 1.0))
        if math.hypot(x, w) < 500.0
        else 0.0,
        0.0,
        max(25.0, 20.0 + w),
        epsabs=1e-12,
        epsrel=1e-10,
    )
    return float(6.0 / (math.pi**2) * val)


def bessel_ratio_I(nu, z):
    """Compute z * I'_nu(z) / I_nu(z) = nu + z * I_{nu+1}(z) / I_nu(z) accurately."""
    if z == 0.0:
        return float(nu)
    if z > 0.5 * nu:
        i0 = ive(nu, z)
        if i0 > 1e-200:
            i1 = ive(nu + 1, z)
            return float(nu + z * (i1 / i0))
    tiny = 1e-300
    f = 2.0 * (nu + 1) / z
    C, D = f, 0.0
    for j in range(2, 250):
        a = 2.0 * (nu + j) / z
        D = a + D
        if abs(D) < tiny:
            D = tiny
        D = 1.0 / D
        C = a + 1.0 / C
        if abs(C) < tiny:
            C = tiny
        delta = C * D
        f *= delta
        if abs(delta - 1.0) < 1e-14:
            break
    return float(nu + z / f)


def dhlm_ode_pair(k, m, r0=1e-5, Rmax=None, rtol=1e-9, atol=1e-11):
    """Solve log-r transformed DHLM Eq. (nonlinear) for pair (l,l+1/2)+(l+1/2,l), k=2l."""
    nu1, nu2, c1 = k + 1, k + 2, 2 * k + 3
    if Rmax is None:
        Rmax = max(60.0, (4 * k + 80.0) / m) if m > 0 else 200.0
    u1_0 = (c1 - 3.0) / (2.0 * (nu1 + 1.0)) * r0 * r0
    u2_0 = (-c1 - 3.0) / (2.0 * (nu2 + 1.0)) * r0 * r0
    S_0 = 0.5 * (u1_0 + u2_0)

    def rhs(t, y):
        u1, u2, _ = y
        r = math.exp(t)
        r2 = r * r
        fac = r2 / (r2 + 1.0)
        v1 = fac * (c1 - 3.0 / (r2 + 1.0))
        v2 = fac * (-c1 - 3.0 / (r2 + 1.0))
        z = m * r
        b1 = bessel_ratio_I(nu1, z)
        b2 = bessel_ratio_I(nu2, z)
        return [-u1 * u1 - 2.0 * b1 * u1 + v1, -u2 * u2 - 2.0 * b2 * u2 + v2, u1 + u2]

    sol = solve_ivp(rhs, (math.log(r0), math.log(Rmax)), [u1_0, u2_0, S_0], method="DOP853", rtol=rtol, atol=atol)
    if not sol.success:
        raise RuntimeError(f"DHLM ODE failed at m={m}, k={k}: {sol.message}")
    tail = -1.0 / (m * Rmax**3) if m > 0 else 0.0  # int_{Rmax}^inf (-3/(m r^4)) dr
    return float(sol.y[2, -1] + tail)


# ==============================================================================
# Module 0: DHLM (hep-th/0410190) verification & spline construction
# ==============================================================================
def module_0_dhlm(dhlm_json):
    print("\n=== MODULE 0: DHLM (hep-th/0410190) Verification ===")
    pts = dhlm_json["points"]
    xs = np.array([p["m_rho"] for p in pts], dtype=float)
    ys = np.array([p["Gamma_S_tilde_ren"] for p in pts], dtype=float)
    ys[0] = ALPHA_HALF
    cs = CubicSpline(xs, ys)

    def gamma_S_tilde(x):
        if x <= 3.0:
            return float(cs(x))
        return (
            -math.log(x) / 6.0
            - 1.0 / (75.0 * x**2)
            - 17.0 / (735.0 * x**4)
            + 232.0 / (2835.0 * x**6)
            - 7916.0 / (148225.0 * x**8)
        )

    # Exact m=0 convergence table (analytic P(k,0)=ln((k+1)/(k+2)))
    m0_table = []
    for L in [15, 25, 40, 60, 200, 1000]:
        s = sum((k + 1) * (k + 2) * math.log((k + 1) / (k + 2)) for k in range(2 * L + 1))
        val = s + 2 * L * L + 4 * L - (1.0 / 6.0) * math.log(L) + (127.0 / 72.0 - math.log(2.0) / 3.0)
        m0_table.append({"L": L, "val": val, "err_vs_alpha_half": val - ALPHA_HALF})
    print(f"  Exact m=0 alpha(1/2) = {ALPHA_HALF:.10f}; L=60 err={m0_table[3]['err_vs_alpha_half']:+.2e}, L=1000 err={m0_table[-1]['err_vs_alpha_half']:+.2e}")

    # Direct ODE verification at m=0.1, 0.2 (L=15, 25, 40; analytic tail -1/(m*Rmax^3))
    # Plus extra size L=40 beyond L=25 and 1/L Richardson extrapolation
    ode_checks = []
    for m in [0.1, 0.2]:
        Ls = [15, 25, 40]
        s = 0.0
        vals = {}
        for k in range(2 * max(Ls) + 1):
            Rmax = max(60.0, (4 * k + 80.0) / m)
            s += (k + 1) * (k + 2) * dhlm_ode_pair(k, m, Rmax=Rmax)
            if k % 2 == 0 and (k // 2) in Ls:
                L = k // 2
                corr = (
                    2 * L * L
                    + 4 * L
                    - (1.0 / 6.0 + 0.5 * m * m) * math.log(L)
                    + (127.0 / 72.0 - math.log(2.0) / 3.0 + 0.5 * m * m - m * m * math.log(2.0) + 0.5 * m * m * math.log(m))
                )
                vals[L] = s + corr
        rich_25_40 = (40.0 * vals[40] - 25.0 * vals[25]) / 15.0
        fig1_val = float(cs(m))
        sm_paper = ALPHA_HALF + 0.5 * (math.log(m) + GAMMA_E - math.log(2.0)) * m * m
        sm_plus_half = ALPHA_HALF + 0.5 * (math.log(m) + GAMMA_E - math.log(2.0) + 0.5) * m * m
        row = {
            "m_rho": m,
            "L15": vals[15],
            "L25": vals[25],
            "L40": vals[40],
            "rich_25_40": rich_25_40,
            "fig1_eps": fig1_val,
            "diff_rich_vs_fig1": rich_25_40 - fig1_val,
            "eq_masslimit_as_printed": sm_paper,
            "eq_masslimit_with_plus_half": sm_plus_half,
        }
        ode_checks.append(row)
        print(
            f"  ODE m={m:.1f}: L15={vals[15]:+.6f} L25={vals[25]:+.6f} L40={vals[40]:+.6f} "
            f"Rich={rich_25_40:+.6f} vs fig1={fig1_val:+.6f} (diff={row['diff_rich_vs_fig1']:+.2e}) "
            f"| printed_sm={sm_paper:+.6f}, sm+1/2={sm_plus_half:+.6f}"
        )

    # Check small-m discrepancy note in idet.tex Eq. (masslimit) using figure1.eps dots m=0.01..0.05
    sm_audit = []
    for p in pts[1:7]:
        m = p["m_rho"]
        g = p["Gamma_S_tilde_ren"]
        c_eff = (g - ALPHA_HALF) / (0.5 * m * m) - math.log(m)
        sm_audit.append({"m_rho": m, "fig1": g, "const_eff": c_eff})
    print(f"  Small-m const_eff (m=0.02..0.05): {[round(r['const_eff'],4) for r in sm_audit[1:5]]} (printed gamma-ln2={GAMMA_E-math.log(2):.4f}; gamma-ln2+1/2={GAMMA_E-math.log(2)+0.5:.4f})")

    # Large-m matching check at x=3.0
    g3_fig1 = float(cs(3.0))
    g3_sdw = -math.log(3.0) / 6.0 - 1.0 / (75.0 * 9.0) - 17.0 / (735.0 * 81.0) + 232.0 / (2835.0 * 729.0) - 7916.0 / (148225.0 * 6561.0)
    print(f"  Large-m match at x=3.0: fig1={g3_fig1:+.6f}, Schwinger-DeWitt={g3_sdw:+.6f} (diff={g3_fig1-g3_sdw:+.2e})")
    return gamma_S_tilde, {
        "alpha_half_exact": ALPHA_HALF,
        "c2_PV_exact": C2_PV,
        "c2_MSbar_exact": C2_MS,
        "c2_diff_exact": C2_PV - C2_MS,
        "m0_convergence": m0_table,
        "ode_checks": ode_checks,
        "small_m_audit": sm_audit,
        "match_x3_fig1": g3_fig1,
        "match_x3_sdw": g3_sdw,
        "match_x3_diff": g3_fig1 - g3_sdw,
    }


# ==============================================================================
# Module A: Isospin breaking, Ding 2026 C_top(T) mass rescaling, scale setting
# ==============================================================================
def build_ctop_interp(ding_json):
    scan = sorted(
        [r for r in ding_json["ctop_scan_extracted"] if sum(r["color"]) > 0.1],
        key=lambda r: r["T_MeV"],
    )
    # The digitized red scan is at finite spacing. Use the continuum
    # estimate near 211 MeV, as in the original response prescription.
    anchor = ding_json["continuum_T210p8_MeV"]
    scan_nodes = [r for r in scan if abs(r["T_MeV"] - anchor["T_MeV"]) > 1]
    nodes = sorted(scan_nodes + [anchor], key=lambda r: r["T_MeV"])
    Ts_c = np.array([r["T_MeV"] for r in nodes] + [1000.0])
    Cs_c = np.array([round(r["Ctop"], 3) for r in nodes] + [2.0])
    # The last two response widths were analyst choices. These widths
    # are descriptive only and do not enter the fit covariance.
    CEs_c = np.array([round(r["Ctop_err"], 3) for r in nodes] + [0.02])
    CEs_c[-2] = 0.05

    def ctop(T):
        if T <= Ts_c[0]:
            return float(Cs_c[0]), float(CEs_c[0])
        if T >= 300.0:
            return 2.0, 0.02
        return float(np.interp(T, Ts_c, Cs_c)), float(np.interp(T, Ts_c, CEs_c))

    return ctop, {"Ts": Ts_c.tolist(), "Cs": Cs_c.tolist(), "CEs": CEs_c.tolist(), "raw_scan": scan,
                  "note": "Ctop=2 at T>=300 MeV. Last two widths are model choices. Fits hold Ctop fixed."}


def module_A_scheme(ding_json):
    print("\n=== MODULE A: Isospin Breaking & Mass-Rescaling Conventions ===")
    assert ding_json["H_phys_inv"] == H_PHYS_INV
    assert ding_json["H_phys_inv_err"] == H_PHYS_INV_ERR
    z, dz = Z_UD, Z_UD_ERR
    # 2-flavor LO ChPT / leading DIGA
    f_ib_2f = 4.0 * z / (1.0 + z) ** 2
    df_ib_2f_dz = 4.0 * (1.0 - z) / (1.0 + z) ** 3
    f_ib_2f_err = abs(df_ib_2f_dz) * dz

    # 3-flavor LO ChPT: chi = Sigma / (1/m_u + 1/m_d + 1/m_s); m_u=2z/(1+z)*m_l, m_d=2/(1+z)*m_l, m_s=m_l/H
    # => chi(z)/chi(1) = [2 z (2 + H)] / [(1 + z)^2 + 2 z H]
    def _f_ib_3f(zv):
        return 2.0 * zv * (2.0 + H_PHYS) / ((1.0 + zv) ** 2 + 2.0 * zv * H_PHYS)

    assert abs(_f_ib_3f(1.0) - 1.0) < 1e-14
    f_ib_3f = _f_ib_3f(z)
    eps = 1e-6
    df_ib_3f_dz = (_f_ib_3f(z + eps) - _f_ib_3f(z - eps)) / (2.0 * eps)
    f_ib_3f_err = abs(df_ib_3f_dz) * dz

    print(f"  z = m_u/m_d = {z:.2f}({int(dz*100)}) [1511.02867]")
    print(f"  f_IB^(2f LO / DIGA) = {f_ib_2f:.4f} +/- {f_ib_2f_err:.4f}  (fourth root: {f_ib_2f**0.25:.4f} +/- {0.25*f_ib_2f**(-0.75)*f_ib_2f_err:.4f})")
    print(f"  f_IB^(3f LO ChPT)   = {f_ib_3f:.4f} +/- {f_ib_3f_err:.4f}  (fourth root: {f_ib_3f**0.25:.4f} +/- {0.25*f_ib_3f**(-0.75)*f_ib_3f_err:.4f})")
    print(f"  BMWc rounded factor = 0.8800 (fourth root: {0.88**0.25:.4f}; diff vs 2f LO = {(0.88/f_ib_2f-1)*100:+.2f}% in chi)")

    ctop_fn, ctop_table = build_ctop_interp(ding_json)
    print(f"  Ding 2026 C_top anchor T=210.8 MeV: {ding_json['continuum_T210p8_MeV']['Ctop']}({int(ding_json['continuum_T210p8_MeV']['Ctop_err']*100)})")
    print(f"  Petreczky (H=1/20 -> 1/27.42) factor on chi^(1/4): T=165 -> {(20/27.42)**(ctop_fn(165)[0]/4):.4f}, T=211 -> {(20/27.42)**(ctop_fn(211)[0]/4):.4f}, T>=300 -> {(20/27.42)**0.5:.4f}")
    print(f"  Athenodorou/Bonanno (28.15 -> 27.42) on chi^(1/4): T>=300 -> {(28.15/27.42)**0.5:.4f}")
    print(f"  BMWc (27.63 -> 27.42) on chi^(1/4): T>=300 -> {(27.63/27.42)**0.5:.4f}")
    print(f"  Gavai (27.0 -> 27.42) on chi^(1/4): T=170 -> {(27.0/27.42)**(ctop_fn(170)[0]/4):.4f}")

    # Scale-setting sensitivity: delta(chi^(1/4))/chi^(1/4) = b * delta(T)/T
    scale_sens = {}
    for dT in [0.01, 0.015, 0.02]:
        scale_sens[f"dT_{dT*100:.1f}pct"] = {f"b_{b:.1f}": {"d_chi14_pct": 100 * b * dT, "d_chi_pct": 100 * 4 * b * dT} for b in [1.5, 2.0, 2.1]}

    return {
        "z_ud": z,
        "z_ud_err": dz,
        "H_phys_inv": H_PHYS_INV,
        "H_phys_inv_err": H_PHYS_INV_ERR,
        "f_IB_2f_LO": f_ib_2f,
        "f_IB_2f_LO_err": f_ib_2f_err,
        "f_IB_3f_LO": f_ib_3f,
        "f_IB_3f_LO_err": f_ib_3f_err,
        "bmwc_ib_factor": 0.88,
        "ctop_table": ctop_table,
        "scale_setting_sensitivity": scale_sens,
        "rescale_factors_T300plus_chi14": {
            "petreczky_20_to_27p42": (20.0 / H_PHYS_INV) ** 0.5,
            "athenodorou_bonanno_28p15_to_27p42": (28.15 / H_PHYS_INV) ** 0.5,
            "bmwc_27p63_to_27p42": (27.63 / H_PHYS_INV) ** 0.5,
            "gavai_27p0_to_27p42_T170": (27.0 / H_PHYS_INV) ** (ctop_fn(170.0)[0] / 4.0),
        },
    }, ctop_fn


# ==============================================================================
# Module B: N_f = 2+1 -> 2+1+1 Charm-Quark Matching & DIGA Benchmarks
# ==============================================================================
def density_constant_msbar(nf, c2=C2_MS):
    """SU(3) coefficient of (4 pi / alpha_s)^6, arXiv:2001.03383 (3.3)."""
    return math.exp(C0_MS + 3.0 * C1_MS + nf * c2) / 2.0


def check_diga_conventions():
    """Compare products, keeping scheme and flavor convention fixed.

    arXiv:1508.06917 (16)-(17) prints a finite-decimal exponent at Nf=0.
    arXiv:1606.03145 (9) uses the 2 pi convention at nonzero Nf.
    """
    exponent = 3.0 * C1_MS + 6.0 * math.log(2.0)
    d_printed = math.exp(5.0 / 6.0 - 4.534122) / math.pi**2
    d_analytic = math.exp(5.0 / 6.0 + exponent) / math.pi**2
    c = density_constant_msbar(0)
    rel_printed = d_printed / (64 * c) - 1
    # At Nf=3,4 we simply multiply both sides by the SAME flavor factor.
    ratios = []
    for nf in (0, 3, 4):
        for alpha in (0.2, 0.336, 0.5):
            lhs = d_analytic * math.exp(nf * C2_MS) * (2 * math.pi / alpha)**6
            rhs = density_constant_msbar(nf) * (4 * math.pi / alpha)**6
            ratios.append(lhs / rhs)
    err = max(abs(r - 1) for r in ratios)
    assert abs(rel_printed) < 1e-6 and err < 1e-13
    print(f"  DIGA convention check: d_printed/(64 C)={1+rel_printed:.10f}, "
          f"max relative difference with analytic exponent={err:.2g}")
    return {
        "C_Nf0_4pi": c, "d_Nf0_2pi_printed": d_printed,
        "d_Nf0_2pi_analytic": d_analytic, "analytic_exponent": exponent,
        "d_printed_over_64C": 1 + rel_printed,
        "d_analytic_over_C": d_analytic / c,
        "max_relative_product_error_same_flavor_factor": err,
    }


def module_B_charm_and_diga(gamma_S_tilde):
    print("\n=== MODULE B: 4-loop QCD RG, N_f=2+1 -> 2+1+1 Charm Matching & DIGA ===")
    # Anchor from alpha_s^(5)(M_Z) = 0.1180(9), decoupling at m_b=4.18, m_c=1.27
    def lambdas_from_as_mz(as_mz, mc_val=MC_MC_GEV, c2_sign=+1.0):
        lam5 = lambda_from_as(MZ_GEV, as_mz, 5)
        as5_mb = run_as_pt(MZ_GEV, as_mz, MB_MB_GEV, 5)
        as4_mb = as5_mb * (1.0 + c2_sign * (11.0 / 72.0) * (as5_mb / math.pi) ** 2)
        lam4 = lambda_from_as(MB_MB_GEV, as4_mb, 4)
        as4_mc = run_as_pt(MB_MB_GEV, as4_mb, mc_val, 4)
        as3_mc = as4_mc * (1.0 + c2_sign * (11.0 / 72.0) * (as4_mc / math.pi) ** 2)
        lam3 = lambda_from_as(mc_val, as3_mc, 3)
        as3_1p5 = run_as_pt(mc_val, as3_mc, 1.5, 3)
        return lam5, lam4, lam3, as4_mc, as3_mc, as3_1p5

    lam5, lam4, lam3, as4_mc, as3_mc, as3_1p5 = lambdas_from_as_mz(AS_MZ)
    lam5_p, lam4_p, lam3_p, *_ = lambdas_from_as_mz(AS_MZ + AS_MZ_ERR)
    lam5_m, lam4_m, lam3_m, *_ = lambdas_from_as_mz(AS_MZ - AS_MZ_ERR)
    _, lam4_alt, lam3_alt, *_ = lambdas_from_as_mz(AS_MZ, c2_sign=-1.0)
    print(f"  From alpha_s^(5)(M_Z)={AS_MZ:.4f}({int(AS_MZ_ERR*1e4)}):")
    print(f"    Lambda^(5) = {lam5*1000:.1f} +/- {(lam5_p-lam5_m)*500:.1f} MeV")
    print(f"    Lambda^(4) = {lam4*1000:.1f} +/- {(lam4_p-lam4_m)*500:.1f} MeV (2001.03383/PDG: 292(16) MeV; -11/72 sign: {lam4_alt*1000:.1f} MeV)")
    print(f"    Lambda^(3) = {lam3*1000:.1f} +/- {(lam3_p-lam3_m)*500:.1f} MeV; alpha_s^(3)(1.5 GeV) = {as3_1p5:.4f} (Petreczky: 0.336)")

    # One-loop-inspired model for the massive-charm matching factor R_c(T) = chi_{2+1+1}(T) / chi_{2+1}(T)
    # Central prescription as m_c -> inf: F_c(x) = x^(1/3) * exp(2 * gamma_S_tilde(x)) -> 1 - 2/(75 x^2)
    as5_mb_central = run_as_pt(MZ_GEV, AS_MZ, MB_MB_GEV, 5)
    as4_mb_central = as5_mb_central * (1 + (11.0 / 72.0) * (as5_mb_central / math.pi)**2)

    def compute_Rc_grid(T_GeV, mc0=MC_MC_GEV, mu_fac=math.pi, det_mode="fF", n_grid=800, lam_max=8.0, msbar_shift=False, use_gpy=False, massless_charm=False, run_mc=True):
        mu = max(1.0, mu_fac * T_GeV)
        if run_mc:
            as4_m = run_as_pt(MB_MB_GEV, as4_mb_central, mc0, 4)
            mc_mu = run_mass(mc0, mc0, as4_m, mu, 4)
        else:
            mc_mu = mc0
        w = mc_mu / T_GeV
        ff = 1.0 if massless_charm else f_F_debye(w)
        fd = ff if det_mode == "fF" else (0.0 if det_mode == "0" else 1.0)
        Afn = A12_gpy if use_gpy else A12_bn
        # Midpoint rule on [0, lam_max] with n_grid points
        h = lam_max / n_grid
        lams = (np.arange(n_grid) + 0.5) * h
        num = 0.0
        den = 0.0
        for lam in lams:
            l2 = lam * lam
            a12 = Afn(lam)
            S3 = 3.0 * l2 + a12
            w3 = (lam**7) * math.exp(-S3)
            den += w3
            S4 = (1.0 / 3.0) * l2 * (9.0 + ff) + a12 * (1.0 - fd / 6.0)
            x = mc_mu * lam / (math.pi * T_GeV)
            if massless_charm:
                fc = (x ** (1.0 / 3.0)) * math.exp(2.0 * ALPHA_HALF)
            else:
                fc = (x ** (1.0 / 3.0)) * math.exp(2.0 * gamma_S_tilde(x))
            num += (lam**7) * math.exp(-S4) * fc
        val = num / den
        if msbar_shift:
            val *= math.exp(-1.0 / 33.0)
        return float(val), float(mc_mu), float(ff)

    # Heavy-quark decoupling test at T = 0.5 GeV (fixed mc = mc0)
    decoupling_test = []
    for mc_t in [1.27, 2.0, 5.0, 20.0, 100.0]:
        r, _, ff = compute_Rc_grid(0.5, mc0=mc_t, run_mc=False)
        decoupling_test.append({"mc_GeV": mc_t, "Rc": r, "f_F": ff})
    print(f"  Heavy-quark decoupling test (T=500 MeV): {[(d['mc_GeV'], round(d['Rc'],5)) for d in decoupling_test]}")

    # Quadrature grid convergence table at T = 500 MeV and 1000 MeV (relied-on N=800, extra N=1600)
    quad_conv = []
    for N in [100, 200, 400, 800, 1600]:
        r500, *_ = compute_Rc_grid(0.5, n_grid=N)
        r1000, *_ = compute_Rc_grid(1.0, n_grid=N)
        quad_conv.append({"n_grid": N, "Rc_500": r500, "Rc_1000": r1000})
    print("  Quad convergence Rc(500):", [(q["n_grid"], round(q["Rc_500"], 8)) for q in quad_conv])
    print("  Quad convergence Rc(1000):", [(q["n_grid"], round(q["Rc_1000"], 8)) for q in quad_conv])

    # Full R_c(T) table with systematic envelope
    T_list = [250, 300, 350, 400, 420, 430, 500, 570, 600, 720, 750, 860, 1000, 1500, 2000]
    Rc_rows = []
    print("\n  T[MeV]  R_c(cen)  [lo,     hi]     R_c^(1/4)  +/-err   mc(piT)  f_F   R_c(no_run)  R_c(MSbar)")
    for TMeV in T_list:
        T = TMeV / 1000.0
        cen, mc_mu, ff = compute_Rc_grid(T, det_mode="fF", mu_fac=math.pi)
        vars_vals = [
            cen,
            compute_Rc_grid(T, det_mode="0", mu_fac=math.pi)[0],
            compute_Rc_grid(T, det_mode="1", mu_fac=math.pi)[0],
            compute_Rc_grid(T, det_mode="fF", mu_fac=0.5 * math.pi)[0],
            compute_Rc_grid(T, det_mode="fF", mu_fac=2.0 * math.pi)[0],
            compute_Rc_grid(T, det_mode="fF", mc0=MC_MC_GEV - MC_MC_ERR_GEV)[0],
            compute_Rc_grid(T, det_mode="fF", mc0=MC_MC_GEV + MC_MC_ERR_GEV)[0],
            compute_Rc_grid(T, det_mode="fF", msbar_shift=True)[0],
            compute_Rc_grid(T, det_mode="fF", run_mc=False)[0],
        ]
        # Systematic envelope excludes the no_run check (shown separately), includes det_mode, mu, mc0, MSbar/PV shift
        env_vals = vars_vals[:8]
        r_lo, r_hi = min(env_vals), max(env_vals)
        r_err = 0.5 * (r_hi - r_lo)
        r14 = cen**0.25
        r14_err = 0.5 * (r_hi**0.25 - r_lo**0.25)
        r_ms = vars_vals[7]
        r_norun = vars_vals[8]
        Rc_rows.append(
            {
                "T_MeV": TMeV,
                "Rc": cen,
                "Rc_lo": r_lo,
                "Rc_hi": r_hi,
                "Rc_err": r_err,
                "Rc14": r14,
                "Rc14_err": r14_err,
                "mc_mu_MeV": mc_mu * 1000.0,
                "f_F": ff,
                "Rc_fixed_mc127": r_norun,
                "Rc_MSbar_shift": r_ms,
                "Rc_det0": vars_vals[1],
                "Rc_det1": vars_vals[2],
                "Rc_mu_half": vars_vals[3],
                "Rc_mu_two": vars_vals[4],
                "Rc_mc_low": vars_vals[5],
                "Rc_mc_high": vars_vals[6],
            }
        )
        print(
            f"  {TMeV:5d}   {cen:6.4f}   [{r_lo:.4f}, {r_hi:.4f}]  {r14:.4f}  +/-{r14_err:.4f}  "
            f"{mc_mu*1000:6.1f}  {ff:.3f}   {r_norun:6.4f}      {r_ms:6.4f}"
        )

    # One-loop and RG-improved DIGA calculation (Boccaletti & Nogradi 2001.03383)
    def diga_chi_GeV4(T_GeV, nf, lam_qcd_GeV, mu_fac=math.pi, two_loop=True, use_gpy=False, c2=C2_MS, flavor_3p1=False, ms_over_ml=H_PHYS_INV):
        mu = max(0.8, mu_fac * T_GeV)
        asm = run_as_from_lambda(mu, lam_qcd_GeV, nf)
        b0 = 11.0 - 2.0 / 3.0 * nf
        b1 = 102.0 - 38.0 / 3.0 * nf
        ms_mu = run_mass(2.0, MS_2GEV_MEV / 1000.0, run_as_from_lambda(2.0, lam_qcd_GeV, nf), mu, nf)
        ml_mu = ms_mu if flavor_3p1 else ms_mu / ms_over_ml
        if nf == 3:
            masses = [ml_mu, ml_mu, ms_mu]
        else:
            mc_mu = run_mass(MC_MC_GEV, MC_MC_GEV, run_as_from_lambda(MC_MC_GEV, lam_qcd_GeV, nf), mu, nf)
            masses = [ml_mu, ml_mu, ms_mu, mc_mu]
        C = density_constant_msbar(nf, c2)
        Afn = A12_gpy if use_gpy else A12_bn
        exp2 = (b1 - 12.0 * b0 + 8.0 * nf) * asm / (4.0 * math.pi) if two_loop else 0.0
        pref = (
            2.0
            * C
            * (4.0 * math.pi / asm) ** 6
            * math.exp(-2.0 * math.pi / asm)
            * (mu**b0)
            * ((math.pi * T_GeV) ** (4.0 - b0 - nf))
            * float(np.prod(masses))
        )

        def integ(lam):
            if lam <= 0.0:
                return 0.0
            S = (1.0 / 3.0) * lam * lam * (6.0 + nf) + Afn(lam) * (1.0 + (3.0 - nf) / 6.0)
            return (lam ** (b0 + nf - 5.0)) * ((lam * mu / (math.pi * T_GeV)) ** exp2) * math.exp(-S)

        integral, _ = quad(integ, 0.0, 15.0, epsabs=1e-13, epsrel=1e-10)
        return float(pref * integral)

    # Cross-check against 2001.03383 benchmark: 3+1 flavor, T=2000 MeV, Lambda4=292 MeV
    chi_bn_1L = diga_chi_GeV4(2.0, 4, 0.292, two_loop=False, flavor_3p1=True)
    chi_bn_2L = diga_chi_GeV4(2.0, 4, 0.292, two_loop=True, flavor_3p1=True)
    ln_bn_1L = math.log(chi_bn_1L * 1e12)
    ln_bn_2L = math.log(chi_bn_2L * 1e12)
    assert abs(ln_bn_2L - 1.15) < 0.25, f"2001.03383 benchmark mismatch: {ln_bn_2L}"
    print(f"\n  2001.03383 benchmark (T=2 GeV, 3+1, Lambda4=292 MeV): 1L ln(chi/MeV^4)={ln_bn_1L:.3f}, 2L={ln_bn_2L:.3f} (paper 2L: 1.15(3)(46))")

    # Separate charm comparison with alternative running/screening prescriptions
    c3_1_m = diga_chi_GeV4(1.0, 3, lam3, two_loop=True, ms_over_ml=20.0)
    c4_1_m = diga_chi_GeV4(1.0, 4, lam4, two_loop=True, ms_over_ml=20.0)
    c3_1_pv = diga_chi_GeV4(1.0, 3, 0.332, two_loop=True, use_gpy=True, c2=C2_PV, ms_over_ml=20.0)
    c4_1_pv_same = diga_chi_GeV4(1.0, 4, 0.332, two_loop=True, use_gpy=True, c2=C2_PV, ms_over_ml=20.0)
    c4_1_pv_292 = diga_chi_GeV4(1.0, 4, 0.292, two_loop=True, use_gpy=True, c2=C2_PV, ms_over_ml=20.0)
    print(
        f"  Charm-model comparison (T=1 GeV, H=1/20): matched 2L BN MSbar chi4/chi3={c4_1_m/c3_1_m:.4f}, "
        f"2L GPY PV (L4=292/L3=332)={c4_1_pv_292/c3_1_pv:.4f}, "
        f"same Lambda3=332 (chi4/chi3)^(1/4)={(c4_1_pv_same/c3_1_pv)**0.25:.4f} (chi4/chi3={c4_1_pv_same/c3_1_pv:.4f})"
    )

    # Also compute RG-improved DIGA at T=400, 500, 600, 1000 MeV for N_f=3 and N_f=4 (physical H=1/27.42)
    diga_table = []
    for TMeV in [400, 500, 600, 1000]:
        T = TMeV / 1000.0
        c4_cen = diga_chi_GeV4(T, 4, lam4, mu_fac=math.pi, two_loop=True)
        c4_mu_lo = diga_chi_GeV4(T, 4, lam4, mu_fac=0.5 * math.pi, two_loop=True)
        c4_mu_hi = diga_chi_GeV4(T, 4, lam4, mu_fac=2.0 * math.pi, two_loop=True)
        c4_lam_hi = diga_chi_GeV4(T, 4, lam4 + 0.016, mu_fac=math.pi, two_loop=True)
        c4_lam_lo = diga_chi_GeV4(T, 4, lam4 - 0.016, mu_fac=math.pi, two_loop=True)
        c3_cen = diga_chi_GeV4(T, 3, lam3, mu_fac=math.pi, two_loop=True)
        c3_lam_hi = diga_chi_GeV4(T, 3, lam3 + 0.017, mu_fac=math.pi, two_loop=True)
        c3_lam_lo = diga_chi_GeV4(T, 3, lam3 - 0.017, mu_fac=math.pi, two_loop=True)
        diga_table.append(
            {
                "T_MeV": TMeV,
                "nf4_chi14_MeV": (c4_cen * 1e12) ** 0.25,
                "nf4_chi14_mu_range": [min(c4_mu_lo, c4_mu_hi) ** 0.25 * 1000, max(c4_mu_lo, c4_mu_hi) ** 0.25 * 1000],
                "nf4_chi14_lam_range": [(c4_lam_lo * 1e12) ** 0.25, (c4_lam_hi * 1e12) ** 0.25],
                "nf4_chi_MeV4": c4_cen * 1e12,
                "nf3_chi14_MeV": (c3_cen * 1e12) ** 0.25,
                "nf3_chi14_lam_range": [(c3_lam_lo * 1e12) ** 0.25, (c3_lam_hi * 1e12) ** 0.25],
                "nf3_chi_MeV4": c3_cen * 1e12,
                "diga_ratio_4_over_3": c4_cen / c3_cen,
            }
        )

    # Also store small-lambda and large-lambda verification of A12_bn
    lam_asympt = [
        {"lam": 0.1, "A12_bn": A12_bn(0.1), "small_lo": -math.log(1 + 0.01 / 3)},
        {"lam": 0.5, "A12_bn": A12_bn(0.5), "small_lo": -math.log(1 + 0.25 / 3)},
        {"lam": 1.0, "A12_bn": A12_bn(1.0), "A12_gpy": A12_gpy(1.0), "diff_bn_gpy": A12_bn(1.0) - A12_gpy(1.0)},
        {"lam": 5.0, "A12_bn": A12_bn(5.0), "large_asym": -math.log(25) + 1.25338375 - math.log(25) / 25 - 1.39978864 / 25},
        {"lam": 8.0, "A12_bn": A12_bn(8.0), "large_asym": -math.log(64) + 1.25338375 - math.log(64) / 64 - 1.39978864 / 64},
    ]

    # Interpolator for R_c(T) and R_c^(1/4)(T)
    rc_Ts = np.array([r["T_MeV"] for r in Rc_rows], dtype=float)
    rc_vals = np.array([r["Rc"] for r in Rc_rows], dtype=float)
    rc_errs = np.array([r["Rc_err"] for r in Rc_rows], dtype=float)
    rc_cs = CubicSpline(np.log(rc_Ts), rc_vals)
    rce_cs = CubicSpline(np.log(rc_Ts), rc_errs)

    def Rc_fn(T_MeV):
        if T_MeV <= 200.0:
            return 1.0, 0.0
        if T_MeV < 250.0:
            # Analyst convention: linear ramp from 1.0 at 200 to Rc(250) at 250.
            f = (T_MeV - 200.0) / 50.0
            r250 = float(rc_vals[0])
            e250 = float(rc_errs[0])
            return 1.0 + f * (r250 - 1.0), f * e250
        return float(rc_cs(math.log(T_MeV))), max(0.0, float(rce_cs(math.log(T_MeV))))

    return Rc_fn, {
        "diga_prefactor_conventions": check_diga_conventions(),
        "qcd_rg": {
            "as_MZ": AS_MZ,
            "as_MZ_err": AS_MZ_ERR,
            "lam5_MeV": lam5 * 1000.0,
            "lam5_err_MeV": (lam5_p - lam5_m) * 500.0,
            "lam4_MeV": lam4 * 1000.0,
            "lam4_err_MeV": (lam4_p - lam4_m) * 500.0,
            "lam3_MeV": lam3 * 1000.0,
            "lam3_err_MeV": (lam3_p - lam3_m) * 500.0,
            "as3_1p5GeV": as3_1p5,
            "lam4_alt_c2_sign_MeV": lam4_alt * 1000.0,
        },
        "decoupling_test_T500": decoupling_test,
        "quadrature_convergence": quad_conv,
        "Rc_table": Rc_rows,
        "bn2020_benchmark_T2GeV_3p1": {"ln_chi_1L_MeV4": ln_bn_1L, "ln_chi_2L_MeV4": ln_bn_2L, "paper_2L": "1.15(3)(46)"},
        "petreczky_11pct_audit_T1GeV": {
            "matched_2L_BN_MSbar_chi4_over_chi3": c4_1_m / c3_1_m,
            "matched_2L_GPY_PV_L4_292_L3_332": c4_1_pv_292 / c3_1_pv,
            "same_Lambda3_332_GPY_PV_chi4_over_chi3": c4_1_pv_same / c3_1_pv,
            "same_Lambda3_332_GPY_PV_fourth_root": (c4_1_pv_same / c3_1_pv) ** 0.25,
        },
        "diga_table": diga_table,
        "A_param_asympt_checks": lam_asympt,
    }


# ==============================================================================
# Helper: log-log interpolation for BMWc / Petreczky
# ==============================================================================
def make_loglog_interp(Ts, vals, errs, method="cubic"):
    x = np.log(np.asarray(Ts, dtype=float))
    y = np.log(np.asarray(vals, dtype=float))
    ry = np.asarray(errs, dtype=float) / np.asarray(vals, dtype=float)
    if method == "cubic":
        cs_y = CubicSpline(x, y)
        cs_r = CubicSpline(x, ry)

        def fn(T):
            lx = math.log(T)
            v = math.exp(float(cs_y(lx)))
            return v, v * max(0.0, float(cs_r(lx)))

    else:

        def fn(T):
            lx = math.log(T)
            v = math.exp(float(np.interp(lx, x, y)))
            return v, v * float(np.interp(lx, x, ry))

    return fn


def fit_line_wls(x, y, ye):
    x, y, ye = np.asarray(x, float), np.asarray(y, float), np.asarray(ye, float)
    w = 1.0 / (ye * ye)
    S = np.sum(w)
    Sx = np.sum(w * x)
    Sy = np.sum(w * y)
    Sxx = np.sum(w * x * x)
    Sxy = np.sum(w * x * y)
    D = S * Sxx - Sx * Sx
    c0 = (Sxx * Sy - Sx * Sxy) / D
    c1 = (S * Sxy - Sx * Sy) / D
    e0 = math.sqrt(Sxx / D)
    e1 = math.sqrt(S / D)
    chi2 = float(np.sum(w * (y - (c0 + c1 * x)) ** 2))
    dof = max(0, len(x) - 2)
    return {"c0": float(c0), "c0_err": e0, "c1": float(c1), "c1_err": e1, "chi2": chi2, "dof": dof}


def fit_quad_wls(x, y, ye):
    x, y, ye = np.asarray(x, float), np.asarray(y, float), np.asarray(ye, float)
    w = 1.0 / (ye * ye)
    X = np.vstack([np.ones_like(x), x, x * x]).T
    XtWX = X.T @ (w[:, None] * X)
    cov = np.linalg.inv(XtWX)
    beta = cov @ (X.T @ (w * y))
    chi2 = float(np.sum(w * (y - X @ beta) ** 2))
    return {"c0": float(beta[0]), "c0_err": float(math.sqrt(cov[0, 0])), "c1": float(beta[1]), "c2": float(beta[2]), "chi2": chi2, "dof": max(0, len(x) - 3)}


# ==============================================================================
# Module C: Formulation Audits (TWQCD, Kotov WTM, JLQCD, Petreczky, etc.)
# ==============================================================================
def module_C_audits(bmwc_json, pet_json, ath_json, bn24_json, bo_json, tw_json, kt_json, jl_json, gv_json, fd_json, dg_json, ctop_fn, Rc_fn):
    print("\n=== MODULE C: Formulation Audits ===")
    # BMWc iso-symmetric (remove 0.88 IB factor, and tiny 27.63 -> 27.42 light-mass shift)
    bm_T = np.array([r["T_MeV"] for r in bmwc_json["rows"]], dtype=float)
    bm_c14_ib = np.array([r["chi14_MeV_iso_broken"] for r in bmwc_json["rows"]], dtype=float)
    bm_e14_ib = np.array([r["chi14_err_MeV_iso_broken"] for r in bmwc_json["rows"]], dtype=float)
    bm_c14_iso = bm_c14_ib / (0.88**0.25)
    bm_e14_iso = bm_e14_ib / (0.88**0.25)
    # Apply tiny 27.63 -> 27.42 mass shift using C_top(T)
    bm_scale = np.array([(27.63 / H_PHYS_INV) ** (ctop_fn(t)[0] / 4.0) for t in bm_T])
    bm_c14_iso_h = bm_c14_iso * bm_scale
    bm_e14_iso_h = bm_e14_iso * bm_scale
    bmwc_interp_iso = make_loglog_interp(bm_T, bm_c14_iso_h, bm_e14_iso_h, method="cubic")
    bmwc_interp_lin = make_loglog_interp(bm_T, bm_c14_iso_h, bm_e14_iso_h, method="linear")
    bmwc_interp_ib = make_loglog_interp(bm_T, bm_c14_ib, bm_e14_ib, method="cubic")

    # 1. Check the isospin convention of the BMWc overlay in Kotov 2025
    ib_mismatch = []
    for r in kt_json["bmwc_as_plotted_by_kotov2025"]:
        t = r["T_MeV"]
        ib_ref, _ = bmwc_interp_ib(t)
        iso_ref, _ = bmwc_interp_iso(t)
        ib_mismatch.append(
            {
                "T_MeV": t,
                "plotted_by_kotov2025": r["chi14_MeV"],
                "bmwc_tabulated_iso_broken": ib_ref,
                "bmwc_iso_sym": iso_ref,
                "ratio_plotted_to_ib": r["chi14_MeV"] / ib_ref,
                "ratio_plotted_to_iso": r["chi14_MeV"] / iso_ref,
            }
        )
    print(f"  Kotov 2025 vs BMWc IB check: max |plotted/iso_broken - 1| = {max(abs(r['ratio_plotted_to_ib']-1) for r in ib_mismatch):.2e}; plotted/iso_sym ~ {np.mean([r['ratio_plotted_to_iso'] for r in ib_mismatch]):.4f} (includes the light-mass shift)")

    # 2. Kotov 2025 alternative continuum extrapolations (200, 300, 400, 500, 600 MeV)
    kt_extrap_audit = {}
    for tk, d in kt_json["chi_ferm_cont_extr"].items():
        pts = d["finite_a_pts"]
        a2 = np.array([p["a2_fm2"] for p in pts])
        y = np.array([p["chi14_MeV"] for p in pts])
        ye = np.array([p["chi14_err_MeV"] for p in pts])
        f_lin = fit_line_wls(a2, y, ye)
        f_log = fit_line_wls(a2, np.log(y), ye / y)
        f_a4 = fit_line_wls(a2 * a2, y, ye)
        bm_v, bm_e = bmwc_interp_iso(float(tk))
        kt_extrap_audit[tk] = {
            "T_MeV": float(tk),
            "published_cont_chi14": d["cont_chi14_MeV"],
            "published_cont_err": d["cont_chi14_err_MeV"],
            "linear_a2": f_lin,
            "loglinear_a2": {"c0": math.exp(f_log["c0"]), "c0_err": math.exp(f_log["c0"]) * f_log["c0_err"], "chi2": f_log["chi2"], "dof": f_log["dof"]},
            "linear_a4": f_a4,
            "bmwc_iso_chi14": bm_v,
            "bmwc_iso_err": bm_e,
            "tension_pub_vs_bmwc_sigma": (d["cont_chi14_MeV"] - bm_v) / math.hypot(d["cont_chi14_err_MeV"], bm_e),
            "tension_loglin_vs_bmwc_sigma": (math.exp(f_log["c0"]) - bm_v) / math.hypot(math.exp(f_log["c0"]) * f_log["c0_err"], bm_e),
        }
        print(
            f"  Kotov extrap T={tk}: pub={d['cont_chi14_MeV']:.2f}({d['cont_chi14_err_MeV']:.2f}), "
            f"lin_a2={f_lin['c0']:.2f}({f_lin['c0_err']:.2f}) [chi2={f_lin['chi2']:.2f}], "
            f"loglin={math.exp(f_log['c0']):.2f}({math.exp(f_log['c0'])*f_log['c0_err']:.2f}) [chi2={f_log['chi2']:.2f}], "
            f"BMWc_iso={bm_v:.2f}({bm_e:.2f}) [{kt_extrap_audit[tk]['tension_pub_vs_bmwc_sigma']:+.1f} sigma]"
        )

    # 3. Kotov 2025 WBZM geometric-mean diagnostic & implied lambda_W (DIAGNOSTIC ONLY)
    # Using m_l(2 GeV) = 3.427 MeV, m_s(2 GeV) = 93.6 MeV
    kt_wbzm = []
    pairs = [("B64", "B64_B48_red", 0.07957), ("C80", "C80", 0.06821), ("D96", "D96", 0.05692)]
    for kf, kg, a_fm in pairs:
        fr = kt_json["chi_ferm_raw"][kf]
        gr = kt_json["chi_gluo_raw_tau0p444"][kg]
        for pf in fr:
            tf = pf["T_MeV"]
            # Find matching gluonic point within 3 MeV
            cands = [pg for pg in gr if abs(pg["T_MeV"] - tf) < 3.0]
            if not cands:
                continue
            pg = min(cands, key=lambda x: abs(x["T_MeV"] - tf))
            cf, ef = pf["chi14_MeV"], pf["chi14_err_MeV"]
            cg, eg = pg["chi14_MeV"], pg["chi14_err_MeV"]
            geom = math.sqrt(cf * cg)
            geom_err = geom * 0.5 * math.hypot(ef / cf, eg / cg)
            ratio_gf = (cg / cf) ** 2  # = R_l = 1 + (lambda_W / m_l)^2
            lam_W = ML_2GEV_MEV * math.sqrt(max(0.0, ratio_gf - 1.0))
            R_s = 1.0 + (lam_W / MS_2GEV_MEV) ** 2
            geom_Rs = geom / (R_s**0.5)
            geom_Rs_err = geom_err / (R_s**0.5)
            bm_v, bm_e = bmwc_interp_iso(tf)
            kt_wbzm.append(
                {
                    "ensemble": kf,
                    "a_fm": a_fm,
                    "T_MeV": tf,
                    "chi14_ferm": cf,
                    "chi14_gluo": cg,
                    "ratio_gluo_to_ferm_chi14": cg / cf,
                    "chi14_geom": geom,
                    "chi14_geom_err": geom_err,
                    "implied_lambda_W_MeV": lam_W,
                    "lambda_W_over_a2_MeV_fm2": lam_W / (a_fm**2),
                    "R_s": R_s,
                    "chi14_geom_Rs_corr": geom_Rs,
                    "chi14_geom_Rs_corr_err": geom_Rs_err,
                    "bmwc_iso": bm_v,
                    "bmwc_iso_err": bm_e,
                    "geom_over_bmwc": geom / bm_v,
                    "geom_Rs_over_bmwc": geom_Rs / bm_v,
                }
            )
    # Also compute implied lambda_W scaling at fixed T=300 MeV using cont_extr ferm and interpolated gluo
    gluo_T300 = {}
    for kf, kg, a_fm in pairs:
        gr = sorted(kt_json["chi_gluo_raw_tau0p444"][kg], key=lambda x: x["T_MeV"])
        Ts = [p["T_MeV"] for p in gr]
        ys = [p["chi14_MeV"] for p in gr]
        es = [p["chi14_err_MeV"] for p in gr]
        gluo_T300[kf] = make_loglog_interp(Ts, ys, es, method="linear")(300.0)[0]
    wbzm_T300_scaling = []
    for p in kt_json["chi_ferm_cont_extr"]["300"]["finite_a_pts"]:
        a_fm = p["a_fm"]
        ens = "D96" if a_fm < 0.06 else ("C80" if a_fm < 0.075 else "B64")
        cg = gluo_T300[ens]
        cf = p["chi14_MeV"]
        lam_W = ML_2GEV_MEV * math.sqrt(max(0.0, (cg / cf) ** 2 - 1.0))
        wbzm_T300_scaling.append({"ensemble": ens, "a_fm": a_fm, "T_MeV": 300.0, "chi14_ferm": cf, "chi14_gluo_interp": cg, "lambda_W_MeV": lam_W, "lambda_W_over_a2": lam_W / a_fm**2})
    print("  Kotov WBZM lambda_W scaling at T=300 MeV:", [(w["ensemble"], round(w["lambda_W_MeV"], 1), int(round(w["lambda_W_over_a2"]))) for w in wbzm_T300_scaling])
    print(f"  Kotov WBZM across {len(kt_wbzm)} matched pts (T=154..578 MeV): geom/BMW = [{min(r['geom_over_bmwc'] for r in kt_wbzm):.2f}, {max(r['geom_over_bmwc'] for r in kt_wbzm):.2f}], geom_Rs/BMW = [{min(r['geom_Rs_over_bmwc'] for r in kt_wbzm):.2f}, {max(r['geom_Rs_over_bmwc'] for r in kt_wbzm):.2f}]")

    # Reference estimates of |Q|>=1 counts (dominant |Q|=1 assumption) on D96 (Ls = 5.46 fm, N_conf = 500..1000)
    d96_q_counts = []
    Ls_d96 = 5.46
    for tf in [300.0, 347.0, 433.0, 577.0, 722.0]:
        bm_v, _ = bmwc_interp_iso(tf)
        chi_fm4 = (bm_v / HBARC) ** 4
        V_fm4 = (Ls_d96**3) * (HBARC / tf)
        q2 = chi_fm4 * V_fm4
        d96_q_counts.append({
            "T_MeV": tf, "chi14_bmwc_iso_MeV": bm_v, "Q2_reference_per_cfg": q2,
            "expected_nonzero_upper_500": q2 * 500, "expected_nonzero_upper_1000": q2 * 1000,
        })
    print("  D96 BMWc-based upper estimate of |Q|>=1 (N=1000):",
          [(d["T_MeV"], round(d["expected_nonzero_upper_1000"], 3)) for d in d96_q_counts])

    # D96 raw fermionic high-T slope check (Nt=10, 8, 6: 346.7, 433.3, 577.8 MeV)
    d96_hi = sorted([p for p in kt_json["chi_ferm_raw"]["D96"] if p["T_MeV"] >= 340.0], key=lambda x: x["T_MeV"])
    d96_slope = fit_line_wls([math.log(p["T_MeV"]) for p in d96_hi], [math.log(p["chi14_MeV"]) for p in d96_hi], [p["chi14_err_MeV"] / p["chi14_MeV"] for p in d96_hi])
    print(f"  D96 raw chi_ferm^(1/4) slope (347..578 MeV, {len(d96_hi)} pts): b_eff = {-d96_slope['c1']:.2f} +/- {d96_slope['c1_err']:.2f}")

    # 4. TWQCD 2022 audit: solve W^(2)(eps_eff)^(-1) = chi_TW / chi_BMW_iso (n=1 pair) using Eq. (eq:W2)
    tw_audit = []
    for r in tw_json["rows"]:
        beta = r["beta"]
        if abs(beta - 6.20) < 1e-3:
            bm = tw_json["bare_masses_beta620"]
        elif abs(beta - 6.18) < 1e-3:
            bm = tw_json["bare_masses_beta618"]
        else:
            bm = tw_json["bare_masses_beta615"]
        mud, ms, mc, m0 = bm["m_ud_a"], bm["m_s_a"], bm["m_c_a"], bm["m_0"]
        tf = r["T_MeV"]
        bm_v, bm_e = bmwc_interp_iso(tf)
        ratio_chi14 = r["chi14_MeV"] / bm_v
        ratio_chi = ratio_chi14**4
        tension = (r["chi14_MeV"] - bm_v) / math.hypot(r["chi14_err_MeV"], bm_e)

        def W2(eps):
            return (
                (mud / (mud + eps * (m0 - 0.5 * mud))) ** 2
                * (ms / (ms + eps * (m0 - 0.5 * ms)))
                * (mc / (mc + eps * (m0 - 0.5 * mc)))
            )

        eps_eff = None
        if ratio_chi > 1.01:
            eps_eff = float(brentq(lambda e: 1.0 / W2(e) - ratio_chi, 1e-7, 1.0))
        tw_audit.append(
            {
                "beta": beta,
                "a_fm": r["a_fm"],
                "Nt": r["Nt"],
                "T_MeV": tf,
                "chi14_TW": r["chi14_MeV"],
                "chi14_TW_err": r["chi14_err_MeV"],
                "bmwc_iso": bm_v,
                "bmwc_iso_err": bm_e,
                "ratio_chi14": ratio_chi14,
                "ratio_chi": ratio_chi,
                "tension_sigma": tension,
                "eps_eff_W2": eps_eff,
                "sqrt8t_times_T": 2.56 * tf / HBARC,
            }
        )
    print(
        f"  TWQCD 2022 (15 ens): T>=310 MeV ratio_chi14=[{min(r['ratio_chi14'] for r in tw_audit if r['T_MeV']>=310):.2f}, {max(r['ratio_chi14'] for r in tw_audit if r['T_MeV']>=310):.2f}], "
        f"eps_eff=[{min(r['eps_eff_W2'] for r in tw_audit if r['T_MeV']>=310 and r['eps_eff_W2']):.4f}, {max(r['eps_eff_W2'] for r in tw_audit if r['T_MeV']>=310 and r['eps_eff_W2']):.4f}] (vs lambda_min=0.05)"
    )

    # 5. JLQCD 2026 MDWF T=250 MeV scaling fits
    lv = [r for r in jl_json["T250_vs_a2"] if r["ensemble"] in ("64^3x16", "48^3x12", "40^3x10")]
    lv = sorted(lv, key=lambda r: r["a2_fm2"])
    a2_j = [r["a2_fm2"] for r in lv]
    a_j = [r["a_fm"] for r in lv]
    y_j = [r["chi14_MeV"] for r in lv]
    ye_j = [r["chi14_err_MeV"] for r in lv]
    y4_j = [v**4 for v in y_j]
    y4e_j = [4 * v**3 * e for v, e in zip(y_j, ye_j)]

    def bmwc_2p1(t):
        """Match the native BMWc fourth root and its input error to 2+1."""
        factor = Rc_fn(t)[0]**(-0.25)
        return tuple(x * factor for x in bmwc_interp_iso(t))

    bm250, bm250e = bmwc_2p1(250.)
    jl_fits = {
        "chi14_lin_a2_3pts": fit_line_wls(a2_j, y_j, ye_j),
        "chi14_lin_a2_2finest": fit_line_wls(a2_j[:2], y_j[:2], ye_j[:2]),
        "chi14_lin_a_3pts": fit_line_wls(a_j, y_j, ye_j),
        "chi_lin_a4_3pts": fit_line_wls([x * x for x in a2_j], y4_j, y4e_j),
        "chi_lin_a2_3pts": fit_line_wls(a2_j, y4_j, y4e_j),
        "Nt16_largeV_unextrapolated": lv[0],
        "bmwc_iso_at_250": {"scheme": "2+1+1", "chi14_MeV": bmwc_interp_iso(250.0)[0],
                            "chi14_err_MeV": bmwc_interp_iso(250.0)[1]},
        "bmwc_iso_2p1_at_250": {"chi14_MeV": bm250, "chi14_err_MeV": bm250e},
    }
    print(
        f"  JLQCD 2026 T=250 MeV: Nt16={lv[0]['chi14_MeV']:.2f}({lv[0]['chi14_err_MeV']:.2f}) vs BMWc_iso_2p1={bm250:.2f}({bm250e:.2f}); "
        f"lin_a2={jl_fits['chi14_lin_a2_3pts']['c0']:.2f}({jl_fits['chi14_lin_a2_3pts']['c0_err']:.2f}), "
        f"2pt_a2={jl_fits['chi14_lin_a2_2finest']['c0']:.2f}({jl_fits['chi14_lin_a2_2finest']['c0_err']:.2f}), "
        f"lin_a={jl_fits['chi14_lin_a_3pts']['c0']:.2f}({jl_fits['chi14_lin_a_3pts']['c0_err']:.2f})"
    )

    # 6. Petreczky 2016 rescaled comparison (gauge vs fermion vs geom vs cont_all)
    pet_all = pet_json["datasets"]["cont_all"]
    pet_g = pet_json["datasets"]["cont_gauge.dat"]
    pet_f = pet_json["datasets"]["cont_fermion.dat"]
    pet_g_fn = make_loglog_interp([r[0] for r in pet_g], [r[1] for r in pet_g], [r[2] for r in pet_g], method="linear")
    pet_f_fn = make_loglog_interp([r[0] for r in pet_f], [r[1] for r in pet_f], [r[2] for r in pet_f], method="linear")
    pet_all_fn = make_loglog_interp([r[0] for r in pet_all], [r[1] for r in pet_all], [r[2] for r in pet_all], method="linear")
    pet_comp = []
    for t in [170.0, 200.0, 250.0, 300.0, 350.0, 400.0, 430.0, 500.0]:
        ct, _ = ctop_fn(t)
        rf = (20.0 / H_PHYS_INV) ** (ct / 4.0)
        gv, ge = pet_g_fn(t)
        fv, fe = pet_f_fn(t)
        gm = math.sqrt(gv * fv)
        bm211, bme = bmwc_interp_iso(t)
        rc, _ = Rc_fn(t)
        bm21 = bm211 / (rc**0.25)
        pet_comp.append(
            {
                "T_MeV": t,
                "Ctop": ct,
                "rescale_chi14": rf,
                "gauge_raw": gv,
                "ferm_raw": fv,
                "geom_raw": gm,
                "gauge_rescaled_2p1": gv * rf,
                "ferm_rescaled_2p1": fv * rf,
                "geom_rescaled_2p1": gm * rf,
                "cont_all_rescaled_2p1": pet_all_fn(t)[0] * rf if t >= 290.0 else None,
                "bmwc_2p1_equiv": bm21,
                "bmwc_2p1p1": bm211,
                "geom_2p1_over_bmwc_2p1": (gm * rf) / bm21,
            }
        )
    print("  Petreczky 2016 rescaled geom (2+1) / BMWc (2+1 equiv):", [(int(r["T_MeV"]), round(r["geom_2p1_over_bmwc_2p1"], 3)) for r in pet_comp])

    # 7. Gavai 2024 MDWF & Fodor 2025 overlap slab & Bonanno 2024 PTBC vs BMWc
    gv_comp = []
    for r in gv_json["rows"]:
        t = r["T_MeV"]
        ct, _ = ctop_fn(t)
        rf = (27.0 / H_PHYS_INV) ** (ct / 4.0)
        bm_v, bm_e = bmwc_interp_iso(t)
        gv_comp.append({"T_MeV": t, "raw": r["chi14_MeV"], "rescaled": r["chi14_MeV"] * rf, "err": r["chi14_err_MeV"] * rf, "bmwc_iso": bm_v, "sigma": (r["chi14_MeV"] * rf - bm_v) / math.hypot(r["chi14_err_MeV"] * rf, bm_e)})
    fd_comp = []
    for r in fd_json["rows_inf_vol"]:
        t = r["T_MeV"]
        bm_v, bm_e = bmwc_interp_iso(t)
        fd_comp.append({"T_MeV": t, "chi14": r["chi14_MeV"], "err": r["chi14_err_MeV"], "bmwc_iso": bm_v, "sigma": (r["chi14_MeV"] - bm_v) / math.hypot(r["chi14_err_MeV"], bm_e), "note": r["note"]})
    # Bonanno 2024 PTBC at T=570 MeV
    bn570 = bn24_json["T570_continuum"]
    rf_bn = (28.15 / H_PHYS_INV) ** 0.5
    rc570, _ = Rc_fn(570.0)
    bm570_211, bm570e = bmwc_interp_iso(570.0)
    bn570_21 = bn570["chi14_MeV"] * rf_bn
    bn570_21e = bn570["chi14_err_MeV"] * rf_bn
    bn570_211 = bn570_21 * (rc570**0.25)
    bn570_211e = bn570_21e * (rc570**0.25)
    print(f"  Gavai 2024 rescaled vs BMWc_iso (sigma): {[round(r['sigma'], 2) for r in gv_comp]}")
    print(f"  Fodor 2025 overlap vs BMWc_iso (sigma): {[round(r['sigma'], 2) for r in fd_comp]}")
    print(f"  Bonanno 2024 PTBC T=570 MeV: raw 2+1={bn570['chi14_MeV']:.2f}({bn570['chi14_err_MeV']:.2f}), rescaled 2+1+1={bn570_211:.2f}({bn570_211e:.2f}) vs BMWc_iso={bm570_211:.2f}({bm570e:.2f}) [{(bn570_211-bm570_211)/math.hypot(bn570_211e,bm570e):+.2f} sigma]")
    # Ding 2026 anchor T=210.8 MeV
    dg_a = dg_json["continuum_T210p8_MeV"]
    bm211, bm211e = bmwc_2p1(dg_a["T_MeV"])
    print(f"  Ding 2026 T=210.8 MeV: {dg_a['chi14_phys_MeV']:.2f}({dg_a['chi14_phys_err_MeV']:.2f}) vs BMWc_iso_2p1={bm211:.2f}({bm211e:.2f}) [{(dg_a['chi14_phys_MeV']-bm211)/math.hypot(dg_a['chi14_phys_err_MeV'],bm211e):+.2f} sigma]")

    return {
        "bmwc_iso_rows": [{"T_MeV": float(t), "chi14_ib": float(ci), "chi14_iso_h2742": float(ch), "chi14_err_iso_h2742": float(eh)} for t, ci, ch, eh in zip(bm_T, bm_c14_ib, bm_c14_iso_h, bm_e14_iso_h)],
        "kotov_ib_mismatch": ib_mismatch,
        "kotov_extrap_audit": kt_extrap_audit,
        "kotov_wbzm_matched": kt_wbzm,
        "kotov_wbzm_T300_scaling": wbzm_T300_scaling,
        "kotov_d96_expected_Q": d96_q_counts,
        "kotov_d96_highT_slope_b": {"b_eff": -d96_slope["c1"], "b_eff_err": d96_slope["c1_err"]},
        "twqcd_audit": tw_audit,
        "jlqcd_T250_fits": jl_fits,
        "petreczky_comparison": pet_comp,
        "gavai_comparison": gv_comp,
        "fodor_comparison": fd_comp,
        "bonanno2024_T570": {"raw_2p1": bn570["chi14_MeV"], "raw_err": bn570["chi14_err_MeV"], "rescaled_2p1p1": bn570_211, "rescaled_2p1p1_err": bn570_211e, "bmwc_iso": bm570_211, "bmwc_iso_err": bm570e, "sigma": (bn570_211 - bm570_211) / math.hypot(bn570_211e, bm570e)},
        "ding2026_T210p8": {"scheme": "2+1", "chi14_phys": dg_a["chi14_phys_MeV"],
                            "err": dg_a["chi14_phys_err_MeV"], "bmwc_iso": bm211,
                            "bmwc_iso_err": bm211e, "sigma": (dg_a["chi14_phys_MeV"] - bm211)
                            / math.hypot(dg_a["chi14_phys_err_MeV"], bm211e)},
        "bonati2015_2018_note": bo_json["bonati2018_rows"],
    }, (bmwc_interp_iso, bmwc_interp_lin, pet_all_fn, pet_g_fn, pet_f_fn)


# ==============================================================================
# Module D & E: Power-Law Fits, K-factors, Common-Scheme Reference & LOO
# ==============================================================================
def wmean_birge(vals, errs):
    v = np.asarray(vals, float)
    e = np.asarray(errs, float)
    if not len(v) or v.shape != e.shape or not np.all(np.isfinite(v)) or not np.all(np.isfinite(e) & (e>0)):
        raise ValueError("Pointwise weights require finite observations and positive finite errors")
    w = 1.0 / (e * e)
    mean = float(np.sum(w * v) / np.sum(w))
    raw_err = float(1.0 / math.sqrt(np.sum(w)))
    if len(v) == 1:
        return {"mean": mean, "raw_err": raw_err, "birge_S": 1.0, "chi2": 0.0, "dof": 0, "err_inflated": raw_err, "n": 1}
    chi2 = float(np.sum(w * (v - mean) ** 2))
    dof = len(v) - 1
    S = max(1.0, math.sqrt(chi2 / dof))
    return {"mean": mean, "raw_err": raw_err, "birge_S": S, "chi2": chi2, "dof": dof, "err_inflated": raw_err * S, "n": len(v)}


def module_DE_reconcile(bmwc_json, pet_json, ath_json, bn24_json, tw_json, kt_json, gv_json, fd_json, dg_json, ctop_fn, Rc_fn, modB, modC, helpers):
    print("\n=== MODULE D & E: Power-Law Fits, DIGA K-Factors & Common-Scheme Reference ===")
    bmwc_iso_fn, bmwc_lin_fn, pet_all_fn, pet_g_fn, pet_f_fn = helpers

    def power_fit(Ts, ys, es, label):
        lx = np.log(np.asarray(Ts, float) / 400.0)
        ly = np.log(np.asarray(ys, float))
        re = np.asarray(es, float) / np.asarray(ys, float)
        f = fit_line_wls(lx, ly, re)
        # Fixed b = 2.0
        w = 1.0 / (re * re)
        c0_fix = float(np.sum(w * (ly + 2.0 * lx)) / np.sum(w))
        e0_fix = float(1.0 / math.sqrt(np.sum(w)))
        chi2_fix = float(np.sum(w * (ly + 2.0 * lx - c0_fix) ** 2))
        out = {
            "label": label,
            "method": "Descriptive log WLS, input point errors only (diagonal)",
            "T_MeV": [float(t) for t in Ts],
            "n": len(Ts),
            "T_range": [float(min(Ts)), float(max(Ts))],
            "A400_free": math.exp(f["c0"]),
            "A400_free_err": math.exp(f["c0"]) * f["c0_err"],
            "b_free": -f["c1"],
            "b_free_err": f["c1_err"],
            "chi2_free": f["chi2"],
            "dof_free": f["dof"],
            "A400_b2": math.exp(c0_fix),
            "A400_b2_err": math.exp(c0_fix) * e0_fix,
            "chi2_b2": chi2_fix,
            "dof_b2": len(Ts) - 1,
        }
        print(
            f"  Fit {label:28s}: A(400)={out['A400_free']:5.2f}({out['A400_free_err']:.2f}), b={out['b_free']:.2f}({out['b_free_err']:.2f}) "
            f"[chi2={out['chi2_free']:.2f}/{out['dof_free']}]; fixed b=2: A(400)={out['A400_b2']:5.2f}({out['A400_b2_err']:.2f}) [chi2={out['chi2_b2']:.2f}/{out['dof_b2']}]"
        )
        return out

    # Descriptive single-study comparisons. Their errors are input-only.
    # The covariance analysis of the common-scheme curve follows separately.
    bm_pl = [r for r in modC["bmwc_iso_rows"] if 290.0 <= r["T_MeV"] <= 600.0]
    pw_fits = [
        power_fit([r["T_MeV"] for r in bm_pl], [r["chi14_iso_h2742"] for r in bm_pl], [r["chi14_err_iso_h2742"] for r in bm_pl], "BMWc iso (290-600, 2+1+1)"),
    ]
    # Petreczky rescaled cont_all (300..500 MeV)
    pt_Ts = [300.0, 350.0, 400.0, 450.0, 500.0]
    rf_pt = (20.0 / H_PHYS_INV) ** 0.5
    pw_fits.append(
        power_fit(pt_Ts, [pet_all_fn(t)[0] * rf_pt for t in pt_Ts], [pet_all_fn(t)[1] * rf_pt for t in pt_Ts], "Petreczky all resc (2+1)")
    )
    pw_fits.append(
        power_fit(pt_Ts, [pet_all_fn(t)[0] * rf_pt * (Rc_fn(t)[0] ** 0.25) for t in pt_Ts], [pet_all_fn(t)[1] * rf_pt * (Rc_fn(t)[0] ** 0.25) for t in pt_Ts], "Petreczky all+R_c (2+1+1)")
    )
    # Petreczky geom
    gm_ys = [math.sqrt(pet_g_fn(t)[0] * pet_f_fn(t)[0]) * rf_pt for t in pt_Ts]
    gm_es = [0.5 * gm_ys[i] * math.hypot(pet_g_fn(t)[1] / pet_g_fn(t)[0], pet_f_fn(t)[1] / pet_f_fn(t)[0]) for i, t in enumerate(pt_Ts)]
    pw_fits.append(power_fit(pt_Ts, gm_ys, gm_es, "Petreczky geom resc (2+1)"))
    # Athenodorou SP (300..570 MeV)
    rf_at = (28.15 / H_PHYS_INV) ** 0.5
    ath_hi = [r for r in ath_json["rows"] if r["T_MeV"] >= 300.0]
    pw_fits.append(power_fit([r["T_MeV"] for r in ath_hi], [r["chi14_sp_MeV"] * rf_at for r in ath_hi], [r["chi14_sp_err_MeV"] * rf_at for r in ath_hi], "Athenodorou SP (2+1)"))
    # Kotov cont_extr (300..600 MeV)
    kt_hi = [kt_json["chi_ferm_cont_extr"][k] for k in ["300", "400", "500", "600"]]
    pw_fits.append(power_fit([r["T_MeV"] for r in kt_hi], [r["cont_chi14_MeV"] for r in kt_hi], [r["cont_chi14_err_MeV"] for r in kt_hi], "Kotov cont_extr (300-600)"))
    # Kotov WBZM geom/R_s^(1/2) diagnostic (D96/C80/B64, T>=300 MeV)
    wb_hi = [r for r in modC["kotov_wbzm_matched"] if r["T_MeV"] >= 300.0]
    pw_fits.append(power_fit([r["T_MeV"] for r in wb_hi], [r["chi14_geom_Rs_corr"] for r in wb_hi], [r["chi14_geom_Rs_corr_err"] for r in wb_hi], "Kotov geom/Rs^1/2 [diag]"))

    # K-factor vs updated 2-loop Boccaletti-Nogradi MSbar DIGA
    k_factors = []
    for row in modB["diga_table"]:
        T = row["T_MeV"]
        bm_v, bm_e = bmwc_iso_fn(T)
        chi_lat = bm_v**4
        k4 = chi_lat / row["nf4_chi_MeV4"]
        k4_lam_lo = chi_lat / (row["nf4_chi14_lam_range"][1] ** 4)
        k4_lam_hi = chi_lat / (row["nf4_chi14_lam_range"][0] ** 4)
        k4_lat_err = k4 * 4.0 * (bm_e / bm_v)
        # Pure 2+1 equivalent (BMWc / Rc)
        rc, _ = Rc_fn(T)
        k3 = (chi_lat / rc) / row["nf3_chi_MeV4"]
        k_factors.append(
            {
                "T_MeV": T,
                "BMWc_iso_chi14": bm_v,
                "DIGA_2L_BN_MSbar_nf4_chi14": row["nf4_chi14_MeV"],
                "DIGA_2L_BN_MSbar_nf3_chi14": row["nf3_chi14_MeV"],
                "K_nf4": k4,
                "K_nf4_lat_err": k4_lat_err,
                "K_nf4_lam_range": [k4_lam_lo, k4_lam_hi],
                "K_nf3_via_Rc": k3,
            }
        )
    print("\n  DIGA K-factors (BMWc iso / 2L BN MSbar DIGA):")
    for kf in k_factors:
        print(f"    T={kf['T_MeV']:4d} MeV: lat={kf['BMWc_iso_chi14']:5.2f}, DIGA4={kf['DIGA_2L_BN_MSbar_nf4_chi14']:5.2f}, K4={kf['K_nf4']:5.2f} +/- {kf['K_nf4_lat_err']:.2f} (Lambda: [{kf['K_nf4_lam_range'][0]:.2f}, {kf['K_nf4_lam_range'][1]:.2f}]), K3={kf['K_nf3_via_Rc']:5.2f}")

    # Pointwise reference curve on grid T_grid
    # Scheme: N_f=2+1 for T <= 250 MeV, N_f=2+1+1 for T > 250 MeV, isospin-symmetric m_u=m_d=m_l^phys (H^-1=27.42(12))
    # Plus pure 2+1, pure 2+1+1, and isospin-broken (m_u != m_d) columns.
    T_grid = [155.0, 170.0, 200.0, 211.0, 230.0, 250.0, 290.0, 300.0, 350.0, 365.0, 420.0, 430.0, 500.0, 570.0, 600.0, 720.0, 860.0, 1000.0]

    def gather_inputs(T, include_bmwc=True, include_kotov_raw=False, include_kotov_geom=False, include_twqcd=False, bmwc_interp_fn=bmwc_iso_fn, use_pet_geom=False):
        """Return list of (name, chi14_target_scheme, err) matched within <= 5 MeV of T."""
        items = []
        rc, _ = Rc_fn(T)
        rc14 = rc**0.25
        target_2p1p1 = T > 250.0
        ct, _ = ctop_fn(T)

        # BMWc 2016 (native 2+1+1; convert to 2+1 via /rc14 when T<=250)
        if include_bmwc:
            bv, be = bmwc_interp_fn(T)
            if target_2p1p1:
                items.append(("BMWc16", bv, be))
            else:
                items.append(("BMWc16", bv / rc14, be / rc14))

        # Fodor 2025 overlap slab (native 2+1, 134.6..164.4 MeV)
        for r in fd_json["rows_inf_vol"]:
            if abs(r["T_MeV"] - T) <= 5.0:
                val, err = r["chi14_MeV"], r["chi14_err_MeV"]
                if target_2p1p1:
                    val, err = val * rc14, err * rc14
                items.append(("Fodor25_ov", val, err))
                break

        # Gavai 2024 MDWF (native 2+1, H=1/27.0, 159..186 MeV)
        for r in gv_json["rows"]:
            if abs(r["T_MeV"] - T) <= 5.0:
                rf = (27.0 / H_PHYS_INV) ** (ct / 4.0)
                val, err = r["chi14_MeV"] * rf, r["chi14_err_MeV"] * rf
                if target_2p1p1:
                    val, err = val * rc14, err * rc14
                items.append(("Gavai24_MDWF", val, err))
                break

        # Ding 2026 HISQ continuum anchor (native 2+1, T=210.8 MeV)
        dg_a = dg_json["continuum_T210p8_MeV"]
        if abs(dg_a["T_MeV"] - T) <= 5.0:
            items.append(("Ding26_HISQ", dg_a["chi14_phys_MeV"], dg_a["chi14_phys_err_MeV"]))

        # Petreczky 2016 HISQ: one summary per node. Use cont_all where available.
        if 170.0 <= T <= 500.0:
            rf = (20.0 / H_PHYS_INV) ** (ct / 4.0)
            if T >= 290.0 and not use_pet_geom:
                pv, pe = pet_all_fn(T)
                nm = "Pet16_all"
            else:
                gv, ge = pet_g_fn(T)
                fv, fe = pet_f_fn(T)
                pv = math.sqrt(gv * fv)
                # Use larger of relative errors to be conservative for correlated gauge+fermion
                pe = pv * max(ge / gv, fe / fv)
                nm = "Pet16_geom"
            val, err = pv * rf, pe * rf
            if target_2p1p1:
                val, err = val * rc14, err * rc14
            # Sample the published continuum curves only on this comparison grid.
            if T in (170.0, 200.0, 230.0, 250.0, 290.0, 300.0, 350.0, 365.0, 420.0, 430.0, 500.0):
                items.append((nm, val, err))

        # Include PTBC alone at 570 MeV to avoid possible ensemble overlap.
        if abs(T - 570.0) <= 1.0:
            bn = bn24_json["T570_continuum"]
            rf = (28.15 / H_PHYS_INV) ** 0.5
            items.append(("Bonanno24_PTBC", bn["chi14_MeV"] * rf * rc14, bn["chi14_err_MeV"] * rf * rc14))
        else:
            # Athenodorou 2022 SP (native 2+1, H=1/28.15)
            for r in ath_json["rows"]:
                if abs(r["T_MeV"] - T) <= 1.0:
                    rf = (28.15 / H_PHYS_INV) ** (ct / 4.0)
                    val, err = r["chi14_sp_MeV"] * rf, r["chi14_sp_err_MeV"] * rf
                    if target_2p1p1:
                        val, err = val * rc14, err * rc14
                    items.append(("Ath22_SP", val, err))
                    break

        # Optional sensitivity: Kotov 2025 raw cont_extr (2+1+1)
        if include_kotov_raw:
            tk = str(int(round(T)))
            if tk in kt_json["chi_ferm_cont_extr"]:
                d = kt_json["chi_ferm_cont_extr"][tk]
                val, err = d["cont_chi14_MeV"], d["cont_chi14_err_MeV"]
                if not target_2p1p1:
                    val, err = val / rc14, err / rc14
                items.append(("Kotov25_raw", val, err))

        # Optional sensitivity: Kotov 2025 WBZM geom/Rs^(1/2) (diagnostic only, D96 finest matched point within 18 MeV)
        if include_kotov_geom:
            cands = [r for r in modC["kotov_wbzm_matched"] if r["ensemble"] == "D96" and abs(r["T_MeV"] - T) <= 18.0]
            if cands:
                p = min(cands, key=lambda x: abs(x["T_MeV"] - T))
                # Shift along local b=2 slope from p['T_MeV'] to T
                b_loc = 2.0 if T >= 300.0 else 1.5
                val = p["chi14_geom_Rs_corr"] * (p["T_MeV"] / T) ** b_loc
                err = p["chi14_geom_Rs_corr_err"] * (p["T_MeV"] / T) ** b_loc
                if not target_2p1p1:
                    val, err = val / rc14, err / rc14
                items.append(("Kotov25_geomD96", val, err))

        # Optional sensitivity: TWQCD 2022 (2+1+1)
        if include_twqcd:
            cands = [r for r in tw_json["rows"] if abs(r["T_MeV"] - T) <= 8.0]
            if cands:
                p = min(cands, key=lambda x: abs(x["T_MeV"] - T))
                val, err = p["chi14_MeV"], p["chi14_err_MeV"]
                if not target_2p1p1:
                    val, err = val / rc14, err / rc14
                items.append(("TWQCD22", val, err))

        return items

    f_ib_2f = 4.0 * Z_UD / (1.0 + Z_UD) ** 2
    f_ib_2f_err = abs(4.0 * (1.0 - Z_UD) / (1.0 + Z_UD) ** 3) * Z_UD_ERR
    f_ib_3f = 2.0 * Z_UD * (2.0 + H_PHYS) / ((1.0 + Z_UD) ** 2 + 2.0 * Z_UD * H_PHYS)

    curve_rows = []
    print("\n  T[MeV]  Scheme   n   chi14_iso   input  Birge   scale  charm  tot_iso   chi14_2+1  chi14_2+1+1  chi14_IB(phys)  S_Birge  Inputs")
    for T in T_grid:
        items = gather_inputs(T)
        wm = wmean_birge([x[1] for x in items], [x[2] for x in items])
        mean = wm["mean"]
        rc, rce = Rc_fn(T)
        rc14 = rc**0.25
        rc14_rel_err = 0.25 * (rce / rc) if rc > 0 else 0.0
        # Scale-setting systematic: dT/T = 1.5%, slope b(T) ~ 1.0 (155) -> 2.0 (300+)
        b_eff = 1.0 if T <= 155 else (1.5 if T <= 215 else (1.9 if T <= 290 else 2.0))
        syst_scale = mean * b_eff * 0.015
        # Retain the original full-curve charm allowance above 250 MeV.
        # The converted-input-only stress test in correlated_fit.py isolates
        # the direct exposure. BMWc is already a dynamical-charm result.
        syst_charm = mean * rc14_rel_err if T > 250.0 else 0.0
        # IB uncertainty from z, for the optional broken-isospin column alone.
        f_ib = f_ib_3f if T <= 210.0 else f_ib_2f
        f_ib14 = f_ib**0.25
        # d ln f_3f / dz = (d ln f_2f / dz) / (1 + H*f_2f/2).
        ib_relative_err = f_ib_2f_err / f_ib_2f
        if T <= 210:
            ib_relative_err /= 1 + H_PHYS * f_ib_2f / 2
        syst_ib14 = mean * 0.25 * ib_relative_err
        tot_iso = math.sqrt(wm["err_inflated"] ** 2 + syst_scale**2 + syst_charm**2)
        tot_ib = math.sqrt((tot_iso * f_ib14) ** 2 + (syst_ib14 * f_ib14) ** 2)
        scheme = "2+1" if T <= 250.0 else "2+1+1"
        c21 = mean if T <= 250.0 else mean / rc14
        c211 = mean * rc14 if T <= 250.0 else mean
        c_ib = mean * f_ib14
        inputs = [
            {"name": name, "chi14_MeV": value, "err_MeV": error,
             "weight": (wm["raw_err"] / error) ** 2}
            for name, value, error in items
        ]
        assert abs(sum(i["weight"] for i in inputs) - 1.0) < 1e-12
        assert inputs[0]["name"] == "BMWc16"
        curve_rows.append(
            {
                "T_MeV": T,
                "primary_scheme": scheme,
                "n_inputs": wm["n"],
                "inputs": inputs,
                "bmwc_weight": inputs[0]["weight"],
                "bmwc_interpolated": T not in {r["T_MeV"] for r in bmwc_json["rows"]},
                "chi14_iso_MeV": mean,
                "stat_single_MeV": wm["raw_err"],
                "birge_S": wm["birge_S"],
                "chi2": wm["chi2"],
                "dof": wm["dof"],
                "stat_birge_MeV": wm["err_inflated"],
                "syst_scale_MeV": syst_scale,
                "syst_charm_MeV": syst_charm,
                "tot_iso_MeV": tot_iso,
                "chi14_pure_2p1_MeV": c21,
                "chi14_pure_2p1p1_MeV": c211,
                "chi14_phys_IB_MeV": c_ib,
                "tot_phys_IB_MeV": tot_ib,
                "f_IB_used": f_ib,
                "Rc_used": rc,
                "Rc_half_envelope": rce,
                "chi_iso_fm4": (mean / HBARC) ** 4,
            }
        )
        names = ",".join(x[0] for x in items)
        print(
            f"  {T:5.0f}   {scheme:5s}   {wm['n']:2d}   {mean:7.2f}   {wm['raw_err']:4.2f}   {wm['err_inflated']:4.2f}   "
            f"{syst_scale:4.2f}   {syst_charm:4.2f}   {tot_iso:5.2f}     {c21:7.2f}      {c211:7.2f}       {c_ib:7.2f}     {wm['birge_S']:4.2f}   {names}"
        )

    # Cover every high-T grid point. A missing minus_BMWc is recorded as null.
    sens_Ts = [200.0] + [t for t in T_grid if t >= 300.0]
    sens_table = []
    print("\n  Sensitivity / Leave-One-Out (primary scheme, chi14 [MeV] +/- Birge-inflated input error):")
    for T in sens_Ts:
        base = wmean_birge(*zip(*[(x[1], x[2]) for x in gather_inputs(T)]))
        no_bm_items = gather_inputs(T, include_bmwc=False)
        no_bm = wmean_birge([x[1] for x in no_bm_items], [x[2] for x in no_bm_items]) if no_bm_items else None
        p_kt = wmean_birge(*zip(*[(x[1], x[2]) for x in gather_inputs(T, include_kotov_raw=True)]))
        p_kg = wmean_birge(*zip(*[(x[1], x[2]) for x in gather_inputs(T, include_kotov_geom=True)]))
        p_tw = wmean_birge(*zip(*[(x[1], x[2]) for x in gather_inputs(T, include_twqcd=True)]))
        p_lin = wmean_birge(*zip(*[(x[1], x[2]) for x in gather_inputs(T, bmwc_interp_fn=bmwc_lin_fn)]))
        row = {
            "T_MeV": T,
            "baseline": base,
            "minus_BMWc": no_bm,
            "plus_Kotov_raw": p_kt,
            "plus_Kotov_geomD96": p_kg,
            "plus_TWQCD": p_tw,
            "BMWc_loglog_linear": p_lin,
        }
        sens_table.append(row)
        nb_s = f"{no_bm['mean']:.2f}({no_bm['err_inflated']:.2f})" if no_bm else "n/a"
        print(
            f"    T={T:3.0f}: base={base['mean']:5.2f}({base['err_inflated']:.2f})[S={base['birge_S']:.2f}]  "
            f"-BMWc={nb_s:11s}  +KotRaw={p_kt['mean']:5.2f}({p_kt['err_inflated']:.2f})[S={p_kt['birge_S']:.2f}]  "
            f"+KotGeom={p_kg['mean']:5.2f}({p_kg['err_inflated']:.2f})[S={p_kg['birge_S']:.2f}]  "
            f"+TW={p_tw['mean']:5.2f}({p_tw['err_inflated']:.2f})[S={p_tw['birge_S']:.2f}]"
        )

    bm_ib_fn = make_loglog_interp(
        [r["T_MeV"] for r in bmwc_json["rows"]],
        [r["chi14_MeV_iso_broken"] for r in bmwc_json["rows"]],
        [r["chi14_err_MeV_iso_broken"] for r in bmwc_json["rows"]],
        method="cubic",
    )
    bm_noib_fn = make_loglog_interp(
        [r["T_MeV"] for r in bmwc_json["rows"]],
        [r["chi14_MeV_iso_broken"] / (0.88**0.25) for r in bmwc_json["rows"]],
        [r["chi14_err_MeV_iso_broken"] / (0.88**0.25) for r in bmwc_json["rows"]],
        method="cubic",
    )

    rc_tab_T = np.log([r["T_MeV"] for r in modB["Rc_table"]])
    rc_lo_cs = CubicSpline(rc_tab_T, [r["Rc_lo"] for r in modB["Rc_table"]])
    rc_hi_cs = CubicSpline(rc_tab_T, [r["Rc_hi"] for r in modB["Rc_table"]])

    # Direct SP versus BMWc and Petreczky pulls, including 570 for comparison only.
    # Use input errors before Birge inflation or any added common allowances,
    # and also record the Athenodorou-style baselines (BMWc IB removal only;
    # Petreczky gluonic rescaled by 135/160), a charm+scale sensitivity pull,
    # and the pull range across the full charm-matching envelope [Rc_lo, Rc_hi].
    sp_checks = []
    for sp in ath_json["rows"]:
        T = sp["T_MeV"]
        mass_factor = (ath_json["m_s_over_m_l"] / H_PHYS_INV) ** (ctop_fn(T)[0] / 4.0)
        factor = mass_factor * (Rc_fn(T)[0]**0.25 if T > 250 else 1.0)
        val, err = sp["chi14_sp_MeV"] * factor, sp["chi14_sp_err_MeV"] * factor
        ref = next(r for r in curve_rows if r["T_MeV"] == T)
        bm = ref["inputs"][0]
        bv, be = bm["chi14_MeV"], bm["err_MeV"]
        b_noib, be_noib = bm_noib_fn(T)
        sig_ib_only = (sp["chi14_sp_MeV"] - b_noib) / math.hypot(sp["chi14_sp_err_MeV"], be_noib)
        if T > 250:
            rc_rel = ref["Rc_half_envelope"] / (4.0 * ref["Rc_used"])
            sig_charm_scale = (val - bv) / math.hypot(err, be, val * rc_rel, 0.03 * val, 0.03 * bv)
            sig_rc_env = [
                (sp["chi14_sp_MeV"] * mass_factor * (rc_b**0.25) - bv)
                / math.hypot(sp["chi14_sp_err_MeV"] * mass_factor * (rc_b**0.25), be)
                for rc_b in (float(rc_lo_cs(math.log(T))), float(rc_hi_cs(math.log(T))))
            ]
        else:
            sig_charm_scale = None
            sig_rc_env = None
        pet_inp = next((i for i in ref["inputs"] if i["name"] in ("Pet16_all", "Pet16_geom")), None)
        if pet_inp is not None:
            pv_al, pe_al = pet_inp["chi14_MeV"], pet_inp["err_MeV"]
            sig_pet_al = (val - pv_al) / math.hypot(err, pe_al)
            pg, pge = pet_g_fn(T)
            pg_mpi, pge_mpi = pg * (135.0 / 160.0), pge * (135.0 / 160.0)
            sig_pet_mpi = (sp["chi14_sp_MeV"] - pg_mpi) / math.hypot(sp["chi14_sp_err_MeV"], pge_mpi)
        else:
            pv_al = pe_al = sig_pet_al = pg_mpi = pge_mpi = sig_pet_mpi = None
        sp_checks.append({
            "T_MeV": T, "SP_MeV": val, "SP_err_MeV": err,
            "BMWc_MeV": bv, "BMWc_err_MeV": be,
            "sigma": (val - bv) / math.hypot(err, be),
            "BMWc_ib_removed_only_MeV": b_noib,
            "BMWc_ib_removed_only_err_MeV": be_noib,
            "sigma_ib_removed_only": sig_ib_only,
            "sigma_with_charm_and_indep_scale": sig_charm_scale,
            "sigma_Rc_envelope_range": sig_rc_env,
            "Petreczky_aligned_MeV": pv_al,
            "Petreczky_aligned_err_MeV": pe_al,
            "sigma_vs_Petreczky_aligned": sig_pet_al,
            "Petreczky_gauge_mpi_rescaled_MeV": pg_mpi,
            "Petreczky_gauge_mpi_rescaled_err_MeV": pge_mpi,
            "sigma_vs_Petreczky_mpi_rescaled": sig_pet_mpi,
            "SP_in_mean": any(i["name"] == "Ath22_SP" for i in ref["inputs"]),
        })
    print("  BMWc weights (%):", [(r["T_MeV"], round(r["bmwc_weight"]*100, 2))
                                 for r in curve_rows if r["T_MeV"] >= 300])
    print("  SP vs BMWc (IB-only -> aligned):", [(r["T_MeV"], round(r["sigma_ib_removed_only"], 3), round(r["sigma"], 3)) for r in sp_checks])
    print("  SP vs Petreczky (aligned):", [(r["T_MeV"], round(r["sigma_vs_Petreczky_aligned"], 3)) for r in sp_checks if r["sigma_vs_Petreczky_aligned"] is not None])

    gls_fits, covariance = correlated_fits(curve_rows, modC["bmwc_iso_rows"])
    pw_fits.extend(gls_fits)
    for fit in gls_fits:
        print(f"  {fit['label']}: A={fit['A400_free']:.5f} +/- {fit['A400_free_err']:.5f} MeV, "
              f"b={fit['b_free']:.5f} +/- {fit['b_free_err']:.5f}, "
              f"chi2/dof={fit['chi2_free']:.5f}/{fit['dof_free']}")
        print(f"    fixed b=2: A={fit['A400_b2']:.5f} +/- {fit['A400_b2_err']:.5f} MeV, "
              f"chi2/dof={fit['chi2_b2']:.5f}/{fit['dof_b2']}")

    # Before-vs-after scheme alignment tension check (Petreczky 2016 vs BMWc 2016)
    tension_before_after = []
    for T in [200.0, 300.0, 350.0, 420.0, 500.0]:
        bm_raw, bm_rawe = bm_ib_fn(T)
        bm_noib, bm_noibe = bm_noib_fn(T)
        bm_iso, bm_isoe = bmwc_iso_fn(T)
        if T >= 290.0:
            pv, pe = pet_all_fn(T)
        else:
            gv, ge = pet_g_fn(T)
            fv, fe = pet_f_fn(T)
            pv, pe = math.sqrt(gv * fv), math.sqrt(gv * fv) * max(ge / gv, fe / fv)
        ct, _ = ctop_fn(T)
        rf = (20.0 / H_PHYS_INV) ** (ct / 4.0)
        rc, _ = Rc_fn(T)
        pv_2p1, pe_2p1 = pv * rf, pe * rf
        pv_aligned = pv_2p1 * (rc**0.25)
        pe_aligned = pe_2p1 * (rc**0.25)
        sig_before = (pv - bm_raw) / math.hypot(pe, bm_rawe)
        sig_no_rc = (pv_2p1 - bm_iso) / math.hypot(pe_2p1, bm_isoe)
        sig_after = (pv_aligned - bm_iso) / math.hypot(pe_aligned, bm_isoe)
        sig_pet_rc_env = (
            [
                (pv_2p1 * (rc_b**0.25) - bm_iso) / math.hypot(pe_2p1 * (rc_b**0.25), bm_isoe)
                for rc_b in (float(rc_lo_cs(math.log(T))), float(rc_hi_cs(math.log(T))))
            ]
            if T > 250
            else None
        )
        pg, pge = pet_g_fn(T)
        pg_mpi, pge_mpi = pg * (135.0 / 160.0), pge * (135.0 / 160.0)
        sig_ath = (pg_mpi - bm_noib) / math.hypot(pge_mpi, bm_noibe)
        tension_before_after.append(
            {
                "T_MeV": T,
                "pet_raw": pv,
                "pet_raw_err": pe,
                "bmwc_raw_ib": bm_raw,
                "bmwc_raw_ib_err": bm_rawe,
                "sigma_before": sig_before,
                "pet_aligned_2p1_iso": pv_2p1,
                "pet_aligned_2p1_err": pe_2p1,
                "sigma_after_ib_and_mass_no_Rc": sig_no_rc,
                "pet_aligned_2p1p1_iso": pv_aligned,
                "pet_aligned_err": pe_aligned,
                "bmwc_aligned_iso": bm_iso,
                "bmwc_aligned_err": bm_isoe,
                "sigma_after": sig_after,
                "sigma_Rc_envelope_range": sig_pet_rc_env,
                "pet_gauge_mpi_rescaled": pg_mpi,
                "pet_gauge_mpi_rescaled_err": pge_mpi,
                "sigma_athenodorou_style": sig_ath,
            }
        )
    print("\n  Petreczky vs BMWc tension before -> IB+mass(no Rc) -> after (+Rc) [Athenodorou-style]:")
    for r in tension_before_after:
        print(
            f"    T={r['T_MeV']:3.0f}: {r['pet_raw']:5.2f} vs {r['bmwc_raw_ib']:5.2f} ({r['sigma_before']:+.2f}s) "
            f"--> noRc ({r['sigma_after_ib_and_mass_no_Rc']:+.2f}s) "
            f"--> {r['pet_aligned_2p1p1_iso']:5.2f} vs {r['bmwc_aligned_iso']:5.2f} ({r['sigma_after']:+.2f}s) "
            f"[Ath-style: {r['sigma_athenodorou_style']:+.2f}s]"
        )

    return {
        # Keep the original JSON lookup keys for compatibility with posted data.
        "scope": "Common-scheme reference, effectively BMWc at high T. Formulation discrepancies remain open.",
        "power_law_fits": pw_fits,
        "fit_covariance": covariance,
        "spectral_projector_vs_bmwc": sp_checks,
        "diga_k_factors": k_factors,
        "reconciled_curve": curve_rows,
        "sensitivity_leave_one_out": sens_table,
        "tension_pet_vs_bmwc_before_after": tension_before_after,
    }


def main():
    t0 = time.time()
    bmwc_json = load_json("bmwc2016_table_s9.json")
    pet_json = load_json("petreczky2016_data.json")
    ath_json = load_json("athenodorou2022_table2.json")
    bn24_json = load_json("bonanno2024_ptbc.json")
    bo_json = load_json("bonati2015_2018.json")
    tw_json = load_json("twqcd2022_table1.json")
    kt_json = load_json("kotov2025_wtm.json")
    jl_json = load_json("jlqcd2026_mdwf.json")
    gv_json = load_json("gavai2024_mdwf.json")
    fd_json = load_json("fodor2025_overlap.json")
    dg_json = load_json("ding2026_hisq_chiral_response.json")
    dhlm_json = load_json("dhlm2005_fig1.json")

    gamma_S_tilde, mod0 = module_0_dhlm(dhlm_json)
    modA, ctop_fn = module_A_scheme(dg_json)
    Rc_fn, modB = module_B_charm_and_diga(gamma_S_tilde)
    modC, helpers = module_C_audits(bmwc_json, pet_json, ath_json, bn24_json, bo_json, tw_json, kt_json, jl_json, gv_json, fd_json, dg_json, ctop_fn, Rc_fn)
    modDE = module_DE_reconcile(bmwc_json, pet_json, ath_json, bn24_json, tw_json, kt_json, gv_json, fd_json, dg_json, ctop_fn, Rc_fn, modB, modC, helpers)

    out = {
        "problem_id": "PC-013894",
        "module_0_dhlm": mod0,
        "module_A_scheme": modA,
        "module_B_charm_and_diga": modB,
        "module_C_audits": modC,
        "module_DE_reconcile": modDE,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
        f.write("\n")
    write_result(out)
    print(f"\nWrote {OUT_JSON} and result.json in {time.time() - t0:.2f} s.")


if __name__ == "__main__":
    main()
