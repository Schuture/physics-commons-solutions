#!/usr/bin/env python3
"""
smeft_benchmarks.py — Illustrative perturbative 3D SMEFT benchmarks using
2601.05793 App. A.2 (tree-level 4D input matching) and the B_0 + B_1
prescription of 2512.05565. Includes a check of the xi -> 0 limit of Z_NLO,
a numerical comparison of xi=0 and xi=1, and a test with g3' set to zero
after matching. Box sizes and sweep times are planning estimates only.
"""
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.integrate import trapezoid
from scipy.optimize import brentq

# Fixed 4D inputs (masses in GeV, GF in GeV^-2).
GF = 1.1663787e-5
Mh = 125.10
MW = 80.379
MZ = 91.188
Mt = 172.9
alpha_s = 0.1179
Nf = 3

g0_sq = 4.0 * math.sqrt(2.0) * GF * MW**2
v0_sq = 4.0 * MW**2 / g0_sq
g_sq_0 = g0_sq
gp_sq_0 = g0_sq * (MZ**2 / MW**2 - 1.0)
gY_sq_0 = 0.5 * g0_sq * (Mt**2 / MW**2)
gs_sq_0 = 4.0 * math.pi * alpha_s
gammaE = 0.5772156649015329
zeta_prime_over_zeta_2 = -0.5699609930945328
zeta3 = 1.2020569031595942


def smeft_3d_params(T, Lambda, mu4=None, mu3=None, *, original_mass_in_quartic=False):
    """Tree-level 4D matching + 2-loop DR (2601.05793 App A.1-A.2).
       Sign convention of 2601.05793: V = -m^2 |H|^2 + lam |H|^4 + c6 |H|^6.
    """
    if mu4 is None:
        mu4 = T
    c6 = 1.0 / Lambda**2
    g2, gp2, gY2, gs2 = g_sq_0, gp_sq_0, gY_sq_0, gs_sq_0
    m2_4d = 0.5 * Mh**2 - 0.75 * c6 * v0_sq**2
    lam_4d = 0.5 * Mh**2 / v0_sq - 1.5 * c6 * v0_sq
    if mu3 is None:
        mu3 = g2 * T
    Lb = 2.0 * math.log(mu4 / T) - 2.0 * (math.log(4.0 * math.pi) - gammaE)
    Lf = Lb + 4.0 * math.log(2.0)
    c_const = 0.5 * (math.log(8.0 * math.pi / 9.0) + zeta_prime_over_zeta_2 - 2.0 * gammaE)
    fp2 = (4.0 * math.pi)**2
    m3_sq = (
        m2_4d
        - (T**2 / 16.0) * (3 * g2 + gp2 + 4 * gY2 + 8 * lam_4d)
        - 0.25 * T**4 * c6
        - (1.0 / fp2) * (
            -m2_4d * ((0.75 * (3 * g2 + gp2) - 6 * lam_4d) * Lb - 3 * gY2 * Lf)
            + T**2 * (
                (167 / 96) * g2**2 + (1 / 288) * gp2**2 - (3 / 16) * g2 * gp2 + 0.25 * lam_4d * (3 * g2 + gp2)
                + Lb * ((17 / 16) * g2**2 - (5 / 48) * gp2**2 - (3 / 16) * g2 * gp2 + 0.75 * lam_4d * (3 * g2 + gp2) - 6 * lam_4d**2)
                + (c_const + math.log(3 * T / mu3)) * ((81 / 16) * g2**2 + 3 * lam_4d * (3 * g2 + gp2) - 12 * lam_4d**2 - (7 / 16) * gp2**2 - (15 / 8) * g2 * gp2)
                - gY2 * ((3 / 16) * g2 + (11 / 48) * gp2 + 2 * gs2)
                + ((1 / 12) * g2**2 + (5 / 108) * gp2**2) * Nf
                + Lf * (gY2 * ((9 / 16) * g2 + (17 / 48) * gp2 + 2 * gs2 - 3 * lam_4d) + (3 / 8) * gY2**2 - ((1 / 4) * g2**2 + (5 / 36) * gp2**2) * Nf)
                + math.log(2.0) * (gY2 * (-(21 / 8) * g2 - (47 / 72) * gp2 + (8 / 3) * gs2 + 9 * lam_4d) - 1.5 * gY2**2 + (1.5 * g2**2 + (5 / 6) * gp2**2) * Nf)
            )
        )
    )
    mD = math.sqrt(g2 * T**2 * (5 / 6 + Nf / 3))
    mDp = math.sqrt(gp2 * T**2 * (1 / 6 + 5 * Nf / 9))
    g3_sq = g2 * T * (1.0 + (g2 / fp2) * ((43 / 6) * Lb + 2 / 3 - (4 * Nf / 3) * Lf))
    gp3_sq = gp2 * T * (1.0 + (gp2 / fp2) * (-(1 / 6) * Lb - (20 * Nf / 9) * Lf))
    # In 2601.05793 Eq. (A.21) the mass multiplying 12 T c6 Lb is
    # mu_h^2. See 2009.10080 Eqs. (A.14), (B.76) or 2407.01981 Eqs.
    # (A7), (B6). It is the coefficient of +|H|^2, here -m2_4d.
    # The original benchmark substituted the Higgs pole mass squared.
    # Retain that option solely to reproduce the old input as a control.
    mu_h_sq = Mh**2 if original_mass_in_quartic else -m2_4d
    lam3 = (
        T * (lam_4d + (1 / fp2) * (
            (1 / 8) * (3 * g2**2 + gp2**2 + 2 * g2 * gp2) + 3 * Lf * (gY2**2 - 2 * lam_4d * gY2)
            - Lb * ((3 / 16) * (3 * g2**2 + gp2**2 + 2 * g2 * gp2) - 1.5 * (3 * g2 + gp2 - 8 * lam_4d) * lam_4d)
        ))
        + T**3 * c6
        - (mu_h_sq / fp2) * 12 * T * c6 * Lb
    )
    c6_3 = (
        T**2 * c6 * (1.0 + (1 / fp2) * ((-54 * lam_4d + (9 / 4) * (3 * g2 + gp2)) * Lb - 9 * gY2 * Lf))
        - (zeta3 / (768 * math.pi**4)) * (-(3 / 8) * (3 * g2**3 + 3 * g2**2 * gp2 + 3 * g2 * gp2**2 + gp2**3) - 240 * lam_4d**3 + 84 * gY2**3)
    )
    h1 = 0.25 * g2 * T * (1.0 + (1 / fp2) * (((43 / 6) * Lb + 17 / 2 - (4 * Nf / 3) * (Lf - 1)) * g2 + 0.5 * gp2 - 6 * gY2 + 12 * lam_4d))
    h2 = 0.25 * gp2 * T * (1.0 + (1 / fp2) * (1.5 * g2 - ((Lb - 1) / 6 + (20 * Nf * (Lf - 1)) / 9) * gp2 - (34 / 3) * gY2 + 12 * lam_4d))
    h3 = 0.5 * math.sqrt(g2 * gp2) * T * (1.0 + (1 / fp2) * (-g2 + gp2 / 3 + Lb * ((43 / 12) * g2 - gp2 / 12) - Nf * (Lf - 1) * ((2 / 3) * g2 + (10 / 9) * gp2) + 4 * lam_4d + 2 * gY2))
    g3b_sq = g3_sq * (1.0 - g3_sq / (6.0 * 4.0 * math.pi * mD))
    gp3b_sq = gp3_sq
    m3b_sq = (
        m3_sq + (1 / (4 * math.pi)) * (3 * h1 * mD + h2 * mDp)
        - (1 / fp2) * (
            3 * g3_sq * h1 - 3 * h1**2 - h2**2 - 1.5 * h3**2
            + (-0.75 * g3_sq**2 + 12 * g3_sq * h1) * math.log(mu3 / (2 * mD))
            - 6 * h1**2 * math.log(mu3 / (2 * mD))
            - 2 * h2**2 * math.log(mu3 / (2 * mDp))
            - 3 * h3**2 * math.log(mu3 / (mD + mDp))
        )
    )
    lam3b = lam3 - (1 / (8 * math.pi)) * (3 * h1**2 / mD + h2**2 / mDp + h3**2 / (mD + mDp))
    c6_3b = c6_3 + (1 / (8 * math.pi)) * (h1**3 / mD**3)
    return {
        "soft": dict(g2=g3_sq, gp2=gp3_sq, lam=lam3, m2=m3_sq, c6=c6_3, mu3=mu3),
        "us": dict(g2=g3b_sq, gp2=gp3b_sq, lam=lam3b, m2=m3b_sq, c6=c6_3b, mu3=mu3),
    }


def AB_coeffs(g2, gp2):
    g = math.sqrt(g2)
    gp = math.sqrt(gp2)
    cW = g / math.sqrt(g2 + gp2)
    A = (
        cW**3 * (36 * g**6 + 28 * g**4 * gp**2 - 15 * g**2 * gp**4 - 4 * gp**6) / (1024 * math.pi**2 * g**2)
        + cW**2 * (71 * g**6 + 20 * g**4 * gp**2 - 78 * g**2 * gp**4 - 15 * gp**6) / (3072 * math.pi**2 * g**2)
        + cW**4 * (5 * g**4 + 9 * g**2 * gp**2 + gp**4) * math.log(g) / (1024 * math.pi**2)
        + cW**4 * (20 * g**4 * gp**4 + 19 * g**2 * gp**6 + 2 * gp**8) * math.log(g / cW + g) / (1024 * math.pi**2 * g**4)
        + (3 * g**4 + 14 * g**2 * gp**2 + 3 * gp**4) * math.log(g / cW) / (1024 * math.pi**2)
        + cW**2 * (-42 * g**6 - 19 * g**4 * gp**2 + 8 * g**2 * gp**4 + gp**6) * math.log(g / cW + 2 * g) / (1024 * math.pi**2 * g**2)
        + cW**2 * math.log(2.0) * (13 * g**6 + 9 * g**4 * gp**2) / (256 * math.pi**2 * g**2)
    )
    B = (-17 * g**4 + 18 * g**2 * gp**2 + 3 * gp**4) / (512 * math.pi**2)
    return A, B


def make_potentials(p, xi=0.0):
    g2, gp2, lam, m2, c6, mu3 = p["g2"], p["gp2"], p["lam"], p["m2"], p["c6"], p["mu3"]
    g = math.sqrt(g2)
    gz = math.sqrt(g2 + gp2)
    A, B = AB_coeffs(g2, gp2)

    def V_LO(phi):
        phi = abs(phi)
        mW = 0.5 * g * phi
        mZ = 0.5 * gz * phi
        return -0.5 * m2 * phi**2 + 0.25 * lam * phi**4 + 0.125 * c6 * phi**6 - (1 / (12 * math.pi)) * (4 * mW**3 + 2 * mZ**3)

    def dV_LO(phi):
        if phi <= 0:
            return 0.0
        return -m2 * phi + lam * phi**3 + 0.75 * c6 * phi**5 - ((2 * g**3 + gz**3) / (16 * math.pi)) * phi**2

    def V_NLO(phi):
        if phi <= 1e-12:
            return 0.0
        mW = 0.5 * g * phi
        mZ = 0.5 * gz * phi
        mG2 = -m2 + lam * phi**2 + 0.75 * c6 * phi**4
        V0 = A * phi**2 + B * phi**2 * math.log(phi / mu3)
        Vxi = (2 * mW + mZ) * (2 * mW**3 + mZ**3) / (16 * math.pi**2 * phi**2) - (2 * mW + mZ) / (8 * math.pi) * mG2
        return V0 + math.sqrt(xi) * Vxi

    def Z_NLO(phi):
        if phi <= 1e-12:
            return 0.0
        return -11.0 * (gz + 2 * g) / (48 * math.pi * phi)

    return V_LO, dV_LO, V_NLO, Z_NLO


def find_Tc(Lambda, scale="us", use_u1=True):
    def gap(T):
        p = dict(smeft_3d_params(T, Lambda)[scale])
        if not use_u1:
            p["gp2"] = 0.0
        V_LO, dV_LO, _, _ = make_potentials(p)
        phis = np.linspace(0.01, 500.0, 5000)
        dvs = np.array([dV_LO(ph) for ph in phis])
        roots = [brentq(dV_LO, phis[i], phis[i + 1]) for i in range(len(phis) - 1) if dvs[i] <= 0 and dvs[i + 1] > 0]
        return V_LO(roots[-1]) if roots else 1e6

    Tc = brentq(gap, 60.0, 150.0, xtol=1e-7)
    p = dict(smeft_3d_params(Tc, Lambda)[scale])
    if not use_u1:
        p["gp2"] = 0.0
    _, dV_LO, _, _ = make_potentials(p)
    phis = np.linspace(0.01, 500.0, 5000)
    dvs = np.array([dV_LO(ph) for ph in phis])
    v0 = [brentq(dV_LO, phis[i], phis[i + 1]) for i in range(len(phis) - 1) if dvs[i] <= 0 and dvs[i + 1] > 0][-1]
    return Tc, v0, p


def solve_bounce_1d(p, xi=0.0, shoot_step=0.01, profile_step=0.01):
    """Shoot and integrate on the same radial grid by default."""
    g2 = p["g2"]
    g = math.sqrt(g2)
    V_LO, dV_LO, V_NLO, Z_NLO = make_potentials(p, xi=xi)
    if p["m2"] >= 0:
        return None
    phis = np.linspace(1e-4, 500.0, 10000)
    dvs = np.array([dV_LO(ph) for ph in phis])
    pos_roots = []
    for i in range(len(phis) - 1):
        if dvs[i] >= 0 and dvs[i + 1] < 0:
            pos_roots.append(("max", brentq(dV_LO, phis[i], phis[i + 1])))
        elif dvs[i] <= 0 and dvs[i + 1] > 0:
            pos_roots.append(("min", brentq(dV_LO, phis[i], phis[i + 1])))
    if len(pos_roots) < 2 or V_LO(pos_roots[-1][1]) >= 0:
        return None
    phi_bar, phi_min = pos_roots[0][1], pos_roots[-1][1]
    phi_esc = brentq(V_LO, phi_bar, phi_min)
    meff = math.sqrt(-p["m2"])

    def rk4(u0, xmax=60.0, dx=shoot_step):
        phi0 = u0 * phi_min
        eps = 1e-4
        a0 = dV_LO(phi0) / (meff**2 * phi_min)
        u = u0 + eps * eps * a0 / 6.0
        du = eps * a0 / 3.0
        x = eps
        xs, us, dus = [0.0, x], [u0, u], [0.0, du]

        def rhs(x_, u_, du_):
            if u_ <= 0:
                return du_, 0.0
            return du_, dV_LO(u_ * phi_min) / (meff**2 * phi_min) - 2.0 * du_ / x_

        for _ in range(int(xmax / dx)):
            if u < 0.0:
                return -1, xs, us, dus
            if du > 0.0:
                return +1, xs, us, dus
            k1u, k1v = rhs(x, u, du)
            k2u, k2v = rhs(x + 0.5 * dx, u + 0.5 * dx * k1u, du + 0.5 * dx * k1v)
            k3u, k3v = rhs(x + 0.5 * dx, u + 0.5 * dx * k2u, du + 0.5 * dx * k2v)
            k4u, k4v = rhs(x + dx, u + dx * k3u, du + dx * k3v)
            u += (dx / 6.0) * (k1u + 2 * k2u + 2 * k3u + k4u)
            du += (dx / 6.0) * (k1v + 2 * k2v + 2 * k3v + k4v)
            x += dx
            xs.append(x)
            us.append(u)
            dus.append(du)
            if u < 1e-7 and abs(du) < 1e-7:
                break
        return 0, xs, us, dus

    lo = phi_esc / phi_min + 1e-8
    hi = 1.0 - 1e-12
    s_lo = rk4(lo)[0]
    s_hi = rk4(hi)[0]
    if s_lo == s_hi:
        return None
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        s = rk4(mid)[0]
        if s == 0:
            break
        if s == s_lo:
            lo = mid
        else:
            hi = mid
    u0 = 0.5 * (lo + hi)
    _, xs, us, dus = rk4(u0, xmax=60.0, dx=profile_step)
    xs, us, dus = np.array(xs), np.array(us), np.array(dus)
    keep = us > 0
    xs, us, dus = xs[keep], us[keep], dus[keep]
    rs = xs / meff
    phis_b = us * phi_min
    dphis_b = dus * phi_min * meff
    B0 = float(trapezoid(4 * math.pi * rs**2 * (np.array([V_LO(ph) for ph in phis_b]) + 0.5 * dphis_b**2), rs))
    B1_V = float(trapezoid(4 * math.pi * rs**2 * np.array([V_NLO(ph) for ph in phis_b]), rs))
    B1_Z = float(trapezoid(4 * math.pi * rs**2 * (0.5 * np.array([Z_NLO(ph) for ph in phis_b]) * dphis_b**2), rs))
    Rb = float(np.interp(0.5 * phis_b[0], phis_b[::-1], rs[::-1]))
    phi_m_g = phi_min / g
    mW_g2 = 0.5 * phi_m_g
    x = -p["lam"] / g2
    y = -p["m2"] / g2**2
    mh_g2 = math.sqrt(max(0.0, y - 3.0 * x * phi_m_g**2 + 3.75 * p["c6"] * phi_m_g**4))
    return dict(
        B0=B0, B1_V=B1_V, B1_Z=B1_Z, B1=B1_V + B1_Z, B=B0 + B1_V + B1_Z,
        phi0_g=float(phis_b[0] / g), phi_min_g=float(phi_m_g),
        Rb_g2=Rb * g2, mW_g2=float(mW_g2), mh_g2=float(mh_g2),
        meff_g2=float(meff / g2),
    )


def verify_znlo_from_2601():
    g, gp, phi, xi = sp.symbols("g gp phi xi", positive=True)
    mW = g * phi / 2
    mZ = sp.sqrt(g**2 + gp**2) * phi / 2
    mcW, mcZ = sp.sqrt(xi) * mW, sp.sqrt(xi) * mZ
    expr = (
        g**2 * (
            2 * gp**2 * phi**2 * (xi**2 * (-7 / mcZ**3 - 1 / mcZ**3) + 32 * xi / (mcZ * mZ * (mcZ + mZ)) - 10 / mZ**3)
            + 64 * (xi * (2 * mcZ + mcW + 2 * mcZ + mcW) / ((2 * mcZ) * (2 * mcW)) + 4 / (mW + mcW) + 2 / (mcZ + mZ))
        )
        + gp**2 * (64 * (xi / (2 * mcZ) + 2 / (mcZ + mZ)))
        + g**4 * phi**2 * (64 * xi / (mcW * mW * (mcW + mW)) + 32 * xi / (mcZ * mZ * (mcZ + mZ))
                           + xi**2 * (-7 / mcZ**3 - 14 / mcW**3 - 1 / mcZ**3 - 2 / mcW**3) - 20 / mW**3 - 10 / mZ**3)
        + gp**4 * phi**2 * (xi**2 * (-7 / mcZ**3 - 1 / mcZ**3) + 32 * xi / (mcZ * mZ * (mcZ + mZ)) - 10 / mZ**3)
    )
    Z_lim = sp.simplify(sp.limit(-expr / (768 * sp.pi), xi, 0))
    Z_2512 = -11 * (2 * g + sp.sqrt(g**2 + gp**2)) / (48 * sp.pi * phi)
    assert sp.simplify(Z_lim - Z_2512) == 0
    return str(Z_lim)


def main():
    out = {"benchmark_conventions": {
        "inputs": "tree-level 4D, mu4 = T, mu3 = g^2 T",
        "quartic_mass": "mu_h^2 = -m2_4d in Eq. (A.21) of 2601.05793",
        "step": 0.01,
        "scope": "Illustrative perturbative bounces. Section 4 uses the original fixed 3D inputs.",
    }}
    z_str = verify_znlo_from_2601()
    print(f"=== 1. Verified 2601.05793 (xi->0) == 2512.05565 (znlo): {z_str} ===")
    out["Z_NLO_verified"] = z_str

    print("\n=== 2. Critical temperatures (tree-level 4D matching + 2-loop DR, mu4=T, mu3=g^2 T) ===")
    tc_rows = []
    for Lam in [570.0, 600.0, 670.0, 700.0]:
        for sc in ["soft", "us"]:
            Tc, v0, p = find_Tc(Lam, sc, use_u1=True)
            Tc_no, _, _ = find_Tc(Lam, sc, use_u1=False)
            row = dict(Lambda=Lam, scale=sc, Tc=Tc, Tc_noU1=Tc_no, g3_sq=p["g2"],
                       x=-p["lam"] / p["g2"], y=-p["m2"] / p["g2"]**2,
                       xp=p["gp2"] / p["g2"], c6_3=p["c6"], v0_g=v0 / math.sqrt(p["g2"]))
            tc_rows.append(row)
            print(f"  Lam={Lam:.0f} {sc:4s}: Tc={Tc:6.2f} (noU1:{Tc_no:6.2f}), x={row['x']:.4f}, y={row['y']:.4f}, x'={row['xp']:.4f}, c6={row['c6_3']:.5f}")
    out["Tc_table"] = tc_rows

    print("\n=== 3. Nielsen identity check (Lam=570, T=75.0, us) ===")
    p_ni = dict(smeft_3d_params(75.0, 570.0)["us"])
    r0 = solve_bounce_1d(p_ni, xi=0.0)
    r1 = solve_bounce_1d(p_ni, xi=1.0)
    nielsen_diff = abs(r1["B"] - r0["B"])
    print(f"  B(xi=0)={r0['B']:.4f}, B(xi=1)={r1['B']:.4f}, |diff|={nielsen_diff:.2e}")
    assert nielsen_diff < 1e-3
    out["nielsen_check"] = dict(B_xi0=r0["B"], B_xi1=r1["B"], abs_diff=nielsen_diff)

    print("\n=== 4. Representative SMEFT bounce benchmarks (ultrasoft) ===")
    pts = [
        (570.0, 58.88),
        (600.0, 71.19),
        (670.0, 93.65),
        (670.0, 89.65),
        (700.0, 96.84),
    ]
    brows = []
    for Lam, T in pts:
        p = dict(smeft_3d_params(T, Lam)["us"])
        r = solve_bounce_1d(p, xi=0.0)
        pno = dict(p)
        pno["gp2"] = 0.0
        rno = solve_bounce_1d(pno, xi=0.0)
        x = -p["lam"] / p["g2"]
        y = -p["m2"] / p["g2"]**2
        xp = p["gp2"] / p["g2"]
        ag2_max = 0.5 / max(r["mW_g2"], r["mh_g2"])
        Lg2_min = max(6.0 * r["Rb_g2"], 8.0 / r["meff_g2"])
        Ns_min = Lg2_min / ag2_max
        row = dict(
            Lambda=Lam, T=T, x=x, y=y, xp=xp, c6_3=p["c6"],
            B0=r["B0"], B1_V=r["B1_V"], B1_Z=r["B1_Z"], B1=r["B1"], B=r["B"],
            B0_noU1=rno["B0"], B1_noU1=rno["B1"], B_noU1=rno["B"],
            u1_shift_pct=100.0 * (rno["B"] - r["B"]) / r["B"],
            Rb_g2=r["Rb_g2"], mW_g2=r["mW_g2"], mh_g2=r["mh_g2"], meff_g2=r["meff_g2"],
            ag2_max_05=ag2_max, Lg2_min=Lg2_min, Ns_min=Ns_min,
        )
        brows.append(row)
        print(f"  Lam={Lam:.0f} T={T:5.2f}: x={x:.4f} y={y:.4f} c6={p['c6']:.5f} | "
              f"B0={r['B0']:5.1f} B1={r['B1']:+5.1f} B={r['B']:5.1f} | "
              f"noU1: B0={rno['B0']:5.1f} B1={rno['B1']:+5.1f} B={rno['B']:5.1f} ({row['u1_shift_pct']:+.1f}%) | "
              f"Rb*g2={r['Rb_g2']:.2f} mW/g2={r['mW_g2']:.2f} mh/g2={r['mh_g2']:.2f} ag2<={ag2_max:.3f} Ns>={math.ceil(Ns_min)}")
    out["bounce_benchmarks"] = brows

    # Separate the input change from the numerical step sensitivity.
    # Neither change enters the fixed-3D-input test of the lattice mass.
    p = smeft_3d_params(89.65, 670.0)["us"]
    step_test = []
    for step in (0.02, 0.01, 0.005):
        r = solve_bounce_1d(p, shoot_step=step, profile_step=step)
        step_test.append(dict(step=step, B0=r["B0"], B1_V=r["B1_V"], B1_Z=r["B1_Z"], B=r["B"]))
        print(f"  Lam=670 T=89.65, common step {step}: B={r['B']:.6f}")
    out["common_step_check"] = dict(Lambda=670.0, T=89.65, rows=step_test)

    old = smeft_3d_params(89.65, 670.0, original_mass_in_quartic=True)["us"]
    old_steps = solve_bounce_1d(old, shoot_step=0.02, profile_step=0.005)
    common = solve_bounce_1d(old)
    x_old = -old["lam"] / old["g2"]
    x_new = -p["lam"] / p["g2"]
    # Difference predicted directly by the last term in (A.21).
    pole2 = Mh**2
    coeff = -pole2 / 2 + 3 * v0_sq**2 / (4 * 670.0**2)
    lb = 2 * (gammaE - math.log(4 * math.pi))
    dx = 12 * 89.65 * (coeff - pole2) * lb / ((4 * math.pi)**2 * 670.0**2 * p["g2"])
    assert abs(x_new - x_old - dx) < 1e-14
    assert all(old[k] == p[k] for k in ("g2", "gp2", "m2", "c6", "mu3"))
    out["quartic_input_check"] = dict(
        Lambda=670.0, T=89.65, pole_sq_GeV2=pole2, mu_h_sq_GeV2=coeff,
        original_x=x_old, corrected_x=x_new, delta_x=dx,
        original_B_steps_002_0005=old_steps["B"], original_B_common_step_001=common["B"],
        corrected_B_common_step_001=step_test[1]["B"],
    )
    print(f"  Eq. (A.21) input check: original x={x_old:.8f}, corrected x={x_new:.8f}")
    print(f"  Original input B={old_steps['B']:.6f} (original steps), {common['B']:.6f} (common step 0.01)")

    print("\n=== 5. Illustrative sweep times assuming 1.30e-3 ms/site/sweep ===")
    rate = 1.30e-3  # Assumed ms/(site*sweep). No simulation timings are measured here.
    proj = []
    for L in [16, 20, 24, 32, 40, 48, 64, 72]:
        ms = rate * L**3
        min_30k = ms * 30000.0 / 60000.0
        proj.append(dict(L=L, ms_per_sw=ms, min_per_30k_sw_1core=min_30k))
        print(f"  L={L:2d}: {ms:6.2f} ms/sweep  |  30k sweeps (1 core) = {min_30k:6.1f} min")
    out["runtime_projection"] = proj

    Path(__file__).with_name("smeft_benchmark_results.json").write_text(json.dumps(out, indent=2) + "\n")
    print("\nWrote smeft_benchmark_results.json")


if __name__ == "__main__":
    main()
