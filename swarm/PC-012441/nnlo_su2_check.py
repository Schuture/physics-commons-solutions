#!/usr/bin/env python3
"""
Exact two-loop O(p^6) SU(2) ChPT + IAM calculation of the f0(500)/sigma pole
in the SU(2) chiral limit (M_pi -> 0, F = F_SU2 ~ 86.2 MeV), directly from
Bijnens, Colangelo, Ecker, Gasser, Sainio (NPB 508, 263 (1997), hep-ph/9707291),
to rigorously quantify the O(p^4) -> O(p^6) chiral-truncation shift on the sigma pole!
"""

import cmath
import json
import math
import numpy as np
from scipy import optimize

N = 16.0 * math.pi**2
GAM = {1: 1.0 / 3.0, 2: 2.0 / 3.0, 3: -0.5, 4: 2.0}


def lbar_to_lr(lbar, gamma_i, Mpi_phys=0.13957, mu=1.0):
    """Relation: lbar_i = (32 pi^2 / gamma_i) l_i^r(mu) - log(Mpi^2 / mu^2)."""
    return (gamma_i / (32.0 * math.pi**2)) * (lbar + math.log(Mpi_phys**2 / mu**2))


def b_coeffs(l1, l2, l3, l4, r_vals, Mpi, Fpi, mu):
    """Exact BCEGS97 Appendix C constants b_1..b_6 (dimensionless, x2 = Mpi^2/Fpi^2)."""
    x2 = (Mpi / Fpi)**2
    L = math.log(Mpi**2 / mu**2) / N
    l = {1: l1, 2: l2, 3: l3, 4: l4}
    k = {i: (4.0 * l[i] - GAM[i] * L) * L for i in (1, 2, 3, 4)}
    r1, r2, r3, r4, r5, r6 = r_vals
    b1 = (8*l1 + 2*l3 - 2*l4 + 7/6*L + 13/(18*N)
          + x2 * ((56/9*l1 + 80/9*l2 + 15*l3 + 26/9*l4 + 47/108*L - 17/216 + 3509/(1296*N))/N
                  + (4*k[1] + 28*k[2] - 6*k[3] + 13*k[4])/6
                  + (32*l1 + 12*l3 - 5*l4)*l4 - 8*l3**2 + r1))
    b2 = (-8*l1 + 2*l4 - 2/3*L - 2/(9*N)
          + x2 * ((-24*l1 - 166/9*l2 - 18*l3 - 8/9*l4 - 203/54*L + 317/3456 - 1789/(432*N))/N
                  - (54*k[1] + 62*k[2] + 15*k[3] + 10*k[4])/6
                  - (32*l1 + 4*l3 - 5*l4)*l4 + r2))
    b3 = (2*l1 + 0.5*l2 - 0.5*L - 7/(12*N)
          + x2 * ((178/9*l1 + 38/3*l2 - 7/3*l4 - 365/216*L - 311/6912 + 7063/(864*N))/N
                  + 2*(4*l1 + l2)*l4 + (38*k[1] + 30*k[2] - 3*k[4])/6 + r3))
    b4 = (0.5*l2 - L/6 - 5/(36*N)
          + x2 * ((10/9*l1 + 4/9*l2 - 5/9*l4 + 47/216*L + 17/3456 + 1655/(2592*N))/N
                  + 2*l2*l4 - (k[1] + 4*k[2] + k[4])/6 + r4))
    b5 = ((-31/6*l1 - 145/36*l2 + 625/288*L + 7/864 - 66029/(20736*N))/N
          - 21/16*k[1] - 107/96*k[2] + r5)
    b6 = ((-7/18*l1 - 35/36*l2 + 257/864*L + 1/432 - 11375/(20736*N))/N
          - 5/48*k[1] - 25/96*k[2] + r6)
    return b1, b2, b3, b4, b5, b6


def loop_funcs_su2(s):
    """Exact BCEGS97 loop functions Jbar, K1, K2, K3, K4 (dimensionless s -> s/Mpi^2)."""
    s = complex(s)
    if abs(s) < 1e-6:
        # Series around s=0: Jbar(s) = s/(6N), not needed far from s=0
        return s / (6 * N), 0j, 0j, 0j, 0j
    z = 1.0 - 4.0 / s
    sz = cmath.sqrt(z)
    if s.imag == 0.0 and s.real > 4.0:
        sz = complex(abs(sz.real), 1e-30)
    arg = (sz - 1.0) / (sz + 1.0)
    if arg.imag == 0.0 and arg.real < 0.0:
        arg = complex(arg.real, 1e-30)
    h = cmath.log(arg) / (N * sz)
    v = (h**3, h**2, h, -1.0 / (2.0 * N**2))
    Jbar = z * v[2] - 4.0 * N * v[3]
    K1 = z * v[1]
    K2 = z**2 * v[1] + 8.0 * v[3]
    K3 = N * z / s * v[0] + math.pi**2 / (N * s) * v[2] + math.pi**2 * v[3]
    K4 = (0.5 * K1 + K3 / 3.0 + Jbar / N + (math.pi**2 - 6.0) * s / (12.0 * N**2)) / (s * z)
    return Jbar, K1, K2, K3, K4


def A_246(s, t, u, Mpi, Fpi, l1, l2, l3, l4, r_vals, mu):
    """Return (A2, A4, A6) in GeV-normalized units (physical s,t,u in GeV^2)."""
    sd, td, ud = s / Mpi**2, t / Mpi**2, u / Mpi**2
    x2 = (Mpi / Fpi)**2
    b1, b2, b3, b4, b5, b6 = b_coeffs(l1, l2, l3, l4, r_vals, Mpi, Fpi, mu)
    pi2 = math.pi**2

    def F1(a):
        jb, *_ = loop_funcs_su2(a)
        return 0.5 * jb * (a**2 - 1.0)

    def G1(a, b):
        jb, *_ = loop_funcs_su2(b)
        return (jb / 6.0) * (14.0 - 4.0 * a - 10.0 * b + a * b + 2.0 * b**2)

    def F2(a):
        jb, k1, k2, k3, _ = loop_funcs_su2(a)
        return (
            jb * ((503/108*a**3 - 929/54*a**2 + 887/27*a - 140/9) / N
                  + b1 * (4*a - 3) + b2 * (a**2 + 4*a - 4)
                  + b3 / 3 * (8*a**3 - 21*a**2 + 48*a - 32)
                  + b4 / 3 * (16*a**3 - 71*a**2 + 112*a - 48))
            + k1 / 18 * (20*a**3 - 119*a**2 + 210*a - 135 - 9/16*pi2*(a - 4))
            + k2 / 32 * (a * pi2 - 24)
            + k3 / 9 * (3*a**2 - 17*a + 9)
        )

    def G2(a, b):
        jb, k1, k2, k3, k4 = loop_funcs_su2(b)
        return (
            jb * ((412/27 - a/54*(b**2 + 5*b + 159) - b*(267/216*b**2 - 727/108*b + 1571/108)) / N
                  + b1 * (2 - b) + b2 / 3 * (b - 4) * (2*b + a - 5)
                  - b3 / 6 * (b - 4)**2 * (3*b + 2*a - 8)
                  + b4 / 6 * (2*a*(3*b - 4)*(b - 4) - 32*b + 40*b**2 - 11*b**3))
            + k1 / 36 * (174 + 8*a - 10*b**3 + 72*b**2 - 185*b - pi2/16*(b - 4)*(3*a - 8))
            + k2 / 9 * (1 + 4*a + pi2/64*b*(3*a - 8))
            + k3 / 9 * (1 + 3*a*b - a + 3*b**2 - 9*b)
            + 5/3 * k4 * (4 - 2*a - b)
        )

    # Note: b_i contains O(1) + O(x2) parts! Separate A4 and A6 strictly by order in x2 (1/F^4 vs 1/F^6)!
    # Better: compute b_i at order 0 (1-loop) and order x2 (2-loop) separately!
    b1_0, b2_0, b3_0, b4_0, _, _ = b_coeffs(l1, l2, l3, l4, r_vals, Mpi, 1e12, mu)  # x2=0
    b1_1, b2_1, b3_1, b4_1 = (b1 - b1_0), (b2 - b2_0), (b3 - b3_0), (b4 - b4_0)

    # In F2, G2 use only the O(1) parts b_i_0 (since F2, G2 already multiply x2^3)!
    def F2_0(a):
        jb, k1, k2, k3, _ = loop_funcs_su2(a)
        return (
            jb * ((503/108*a**3 - 929/54*a**2 + 887/27*a - 140/9) / N
                  + b1_0 * (4*a - 3) + b2_0 * (a**2 + 4*a - 4)
                  + b3_0 / 3 * (8*a**3 - 21*a**2 + 48*a - 32)
                  + b4_0 / 3 * (16*a**3 - 71*a**2 + 112*a - 48))
            + k1 / 18 * (20*a**3 - 119*a**2 + 210*a - 135 - 9/16*pi2*(a - 4))
            + k2 / 32 * (a * pi2 - 24)
            + k3 / 9 * (3*a**2 - 17*a + 9)
        )

    def G2_0(a, b):
        jb, k1, k2, k3, k4 = loop_funcs_su2(b)
        return (
            jb * ((412/27 - a/54*(b**2 + 5*b + 159) - b*(267/216*b**2 - 727/108*b + 1571/108)) / N
                  + b1_0 * (2 - b) + b2_0 / 3 * (b - 4) * (2*b + a - 5)
                  - b3_0 / 6 * (b - 4)**2 * (3*b + 2*a - 8)
                  + b4_0 / 6 * (2*a*(3*b - 4)*(b - 4) - 32*b + 40*b**2 - 11*b**3))
            + k1 / 36 * (174 + 8*a - 10*b**3 + 72*b**2 - 185*b - pi2/16*(b - 4)*(3*a - 8))
            + k2 / 9 * (1 + 4*a + pi2/64*b*(3*a - 8))
            + k3 / 9 * (1 + 3*a*b - a + 3*b**2 - 9*b)
            + 5/3 * k4 * (4 - 2*a - b)
        )

    A2 = x2 * (sd - 1.0)
    A4 = x2**2 * (b1_0 + b2_0 * sd + b3_0 * sd**2 + b4_0 * (td - ud)**2 + F1(sd) + G1(sd, td) + G1(sd, ud))
    A6 = x2**2 * (b1_1 + b2_1 * sd + b3_1 * sd**2 + b4_1 * (td - ud)**2) + x2**3 * (b5 * sd**3 + b6 * sd * (td - ud)**2 + F2_0(sd) + G2_0(sd, td) + G2_0(sd, ud))
    return A2, A4, A6


def pw_I0J0_246(s, Mpi, Fpi, l1, l2, l3, l4, r_vals, mu, n_gl=24):
    nodes, weights = np.polynomial.legendre.leggauss(n_gl)
    s = complex(s)
    k2 = (s - 4.0 * Mpi**2) / 4.0
    t2_acc = t4_acc = t6_acc = 0j
    for x, w in zip(nodes, weights):
        t = -2.0 * k2 * (1.0 - x)
        u = -2.0 * k2 * (1.0 + x)
        a2s, a4s, a6s = A_246(s, t, u, Mpi, Fpi, l1, l2, l3, l4, r_vals, mu)
        a2t, a4t, a6t = A_246(t, u, s, Mpi, Fpi, l1, l2, l3, l4, r_vals, mu)
        a2u, a4u, a6u = A_246(u, s, t, Mpi, Fpi, l1, l2, l3, l4, r_vals, mu)
        t2_acc += w * (3.0 * a2s + a2t + a2u)
        t4_acc += w * (3.0 * a4s + a4t + a4u)
        t6_acc += w * (3.0 * a6s + a6t + a6u)
    pref = 1.0 / (64.0 * math.pi)
    return pref * t2_acc, pref * t4_acc, pref * t6_acc


def iam_denom(E, Mpi, Fpi, l1, l2, l3, l4, r_vals, mu, order=6, n_gl=24):
    s = complex(E)**2
    t2, t4, t6 = pw_I0J0_246(s, Mpi, Fpi, l1, l2, l3, l4, r_vals, mu, n_gl=n_gl)
    # Sheet II continuation in lower half-plane:
    # t_I^{-1} = 1/t2 - t4/t2^2 + (t4^2/t2^3 - t6/t2^2)
    # t_II^{-1} = t_I^{-1} + 2i * sigma_R(s)  (where sigma_R = -|sigma| on s - i0+)
    sig = complex(1.0) if Mpi == 0 else cmath.sqrt(1.0 - 4.0 * Mpi**2 / s)
    if s.imag < 0:
        sig = -sig.conjugate() if Mpi > 0 else complex(-1.0)
        if Mpi > 0:
            sig = -cmath.sqrt(1.0 - 4.0 * Mpi**2 / s.conjugate()).conjugate()
    if order == 4:
        inv_t = (t2 - t4) / t2**2
    else:
        inv_t = (t2 - t4 + t4**2 / t2 - t6) / t2**2
    return (inv_t + 2j * sig) * t2


def find_root(fn, E0):
    def res(xy):
        v = fn(complex(xy[0], xy[1]))
        return [v.real, v.imag]
    sol = optimize.root(res, [E0.real, E0.imag], method="hybr", tol=1e-12)
    E = complex(sol.x[0], sol.x[1])
    if abs(fn(E)) < 1e-8 and sol.success:
        return E
    return None


def main():
    print("=" * 72)
    print("TWO-LOOP O(p^6) vs ONE-LOOP O(p^4) SU(2) CHIRAL-LIMIT IAM CHECK")
    print("=" * 72)

    r_R = (-0.6e-4, 1.3e-4, -1.7e-4, -1.0e-4, 1.1e-4, 0.3e-4)
    mu = 1.0
    sets = {
        "BCEGS_SetI": (-1.7, 6.1, 2.9, 4.3, r_R),
        "BCEGS_SetII": (-1.5, 4.5, 2.9, 4.3, r_R),
        "CGL2001_lbar": (-0.4, 4.3, 2.9, 4.4, r_R),
    }

    # 1. Verify Table I of BCEGS97 AND two-loop unitarity AND Mpi -> 0 convergence!
    lb1, lb2, lb3, lb4, rv = sets["BCEGS_SetI"]
    l1 = lbar_to_lr(lb1, GAM[1], 0.13957, mu)
    l2 = lbar_to_lr(lb2, GAM[2], 0.13957, mu)
    l3 = lbar_to_lr(lb3, GAM[3], 0.13957, mu)
    l4 = lbar_to_lr(lb4, GAM[4], 0.13957, mu)
    b = b_coeffs(l1, l2, l3, l4, rv, 0.13957, 0.0932, mu)
    print("\n1. Self-checks on BCEGS97 Set I (Mpi=139.57, Fpi=93.2 MeV, mu=1 GeV):")
    print(f"   10^2 b1={b[0]*1e2:.2f} (-9.11), 10^2 b2={b[1]*1e2:.2f} (8.84), "
          f"10^3 b3={b[2]*1e3:.2f} (-4.27), 10^3 b4={b[3]*1e3:.2f} (7.05), "
          f"10^4 b5={b[4]*1e4:.2f} (2.32), 10^4 b6={b[5]*1e4:.2f} (1.49)")

    # Check 2-loop perturbative unitarity: Im t4 = sig t2^2, Im t6 = 2 sig t2 Re(t4)
    s_u = 0.5**2 + 1e-9j
    t2u, t4u, t6u = pw_I0J0_246(s_u, 0.13957, 0.0932, l1, l2, l3, l4, rv, mu, n_gl=32)
    sig_u = math.sqrt(1.0 - 4.0 * 0.13957**2 / 0.5**2)
    e4 = abs(t4u.imag - sig_u * t2u.real**2) / abs(t4u.imag)
    e6 = abs(t6u.imag - 2.0 * sig_u * t2u.real * t4u.real) / abs(t6u.imag)
    print(f"   Unitarity check at E=500 MeV: rel_err Im(t4) = {e4:.3e}, Im(t6) = {e6:.3e}")

    # Check chiral-limit convergence as Mpi -> 0 (with fixed l_i^r(mu=1 GeV) and F = 86.2 MeV)
    print("\n2. Verification of Mpi -> 0 convergence (BCEGS_SetI, fixed l_i^r(1 GeV), F = 86.2 MeV):")
    for mp in [0.020, 0.010, 0.005, 0.002]:
        r4 = find_root(lambda E, m=mp: iam_denom(E, m, 0.0862, l1, l2, l3, l4, rv, mu, order=4, n_gl=24), 0.42 - 0.25j)
        r6 = find_root(lambda E, m=mp: iam_denom(E, m, 0.0862, l1, l2, l3, l4, rv, mu, order=6, n_gl=24), 0.42 - 0.25j)
        print(f"   Mpi={mp*1000:4.1f} MeV: O(p^4) = {r4.real*1000:.2f}{r4.imag*1000:+.2f}i MeV  |  "
              f"O(p^6) = {r6.real*1000:.2f}{r6.imag*1000:+.2f}i MeV")

    # 3. Full comparison table: Physical (Mpi=139.57, Fpi=92.4) vs SU(2) CL (Mpi=2 MeV, F=86.2 MeV) vs F0=80 MeV
    print("\n3. O(p^4) vs O(p^6) IAM sigma pole (Physical vs SU(2) chiral limit):")
    results = {}
    for sname, (lb1, lb2, lb3, lb4, rv) in sets.items():
        l1 = lbar_to_lr(lb1, GAM[1], 0.13957, mu)
        l2 = lbar_to_lr(lb2, GAM[2], 0.13957, mu)
        l3 = lbar_to_lr(lb3, GAM[3], 0.13957, mu)
        l4 = lbar_to_lr(lb4, GAM[4], 0.13957, mu)
        row = {}
        for tag, mp, fp in [("phys", 0.13957, 0.0924), ("SU2CL_F86", 0.002, 0.0862), ("SU2CL_F80", 0.002, 0.0800)]:
            r4 = find_root(lambda E, m=mp, f=fp: iam_denom(E, m, f, l1, l2, l3, l4, rv, mu, order=4, n_gl=24), 0.42 - 0.22j)
            r6 = find_root(lambda E, m=mp, f=fp: iam_denom(E, m, f, l1, l2, l3, l4, rv, mu, order=6, n_gl=24), 0.42 - 0.22j)
            row[tag] = {
                "p4": [r4.real*1000, -r4.imag*1000] if r4 else None,
                "p6": [r6.real*1000, -r6.imag*1000] if r6 else None,
            }
        # Compute relative shift |E6 - E4| / |E4| in SU2 CL
        e4 = complex(row["SU2CL_F86"]["p4"][0], -row["SU2CL_F86"]["p4"][1])
        e6 = complex(row["SU2CL_F86"]["p6"][0], -row["SU2CL_F86"]["p6"][1])
        d_re = (e6.real - e4.real)
        d_im = (e6.imag - e4.imag)
        print(f"  {sname:13s}:")
        print(f"    Phys (92.4) : O(p^4) = {row['phys']['p4'][0]:.1f}-{row['phys']['p4'][1]:.1f}i  |  O(p^6) = {row['phys']['p6'][0]:.1f}-{row['phys']['p6'][1]:.1f}i")
        print(f"    CL (F=86.2) : O(p^4) = {row['SU2CL_F86']['p4'][0]:.1f}-{row['SU2CL_F86']['p4'][1]:.1f}i  |  O(p^6) = {row['SU2CL_F86']['p6'][0]:.1f}-{row['SU2CL_F86']['p6'][1]:.1f}i  (shift: {d_re:+.1f} {-d_im:+.1f}i MeV, rel={abs(e6-e4)/abs(e4)*100:.1f}%)")
        print(f"    CL (F=80.0) : O(p^4) = {row['SU2CL_F80']['p4'][0]:.1f}-{row['SU2CL_F80']['p4'][1]:.1f}i  |  O(p^6) = {row['SU2CL_F80']['p6'][0]:.1f}-{row['SU2CL_F80']['p6'][1]:.1f}i")
        results[sname] = row

    with open("submission/PC-012441/nnlo_su2_results.json", "w") as fp:
        json.dump(results, fp, indent=2)
    print("\nSaved submission/PC-012441/nnlo_su2_results.json")


if __name__ == "__main__":
    main()
