"""Algebraic identities and finite residue tests for the reduced bootstrap.
The scalar polarization and D=4 helicity tests are separate from a fully
covariant D=10 spinning decomposition.

Conventions: alpha' = 4 (first massive level M^2 = 1), s + t + u = 0,
M_VS(s, u) = -Gamma(-s) Gamma(-t) Gamma(-u) / (Gamma(1+s) Gamma(1+t) Gamma(1+u))
           = 1/(stu) + 2*zeta(3) + ...,
with residue -Res_{s=n} M_VS(s, u) = R_VS(n, u) = [prod_{k=1}^{n-1} (u+k) / n!]^2.

SO(32) heterotic tree normalization:
  g_YM^2 = 8,  8*pi*G = 2,  g_YM*kappa = 4  =>  8*pi*G*M^2 / g_YM^2 = 1/4.
"""

import json
import math
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
import sympy as sp


# ---------------------------------------------------------------------------
# Special polynomials & exact Virasoro-Shapiro residue
# ---------------------------------------------------------------------------
HERE = Path(__file__).resolve().parent


def gegenbauer_P(J, x, D=10):
    x = np.asarray(x, dtype=float)
    if J == 0:
        return np.ones_like(x)
    if J == 1:
        return x.copy()
    lam = (D - 3) / 2.0
    pm1 = np.ones_like(x)
    p0 = x.copy()
    for k in range(1, J):
        p1 = (2.0 * (k + lam) * x * p0 - k * pm1) / (k + 2.0 * lam)
        pm1, p0 = p0, p1
    return p0


def proj_P(fn, J, D=10, n_gl=100):
    x, w = leggauss(n_gl)
    wt = w * np.power(np.maximum(1.0 - x * x, 0.0), (D - 4) / 2.0)
    pj = gegenbauer_P(J, x, D)
    return float(np.sum(wt * fn(x) * pj) / np.sum(wt * pj * pj))


def jacobi_P(n, a, b, x):
    x = np.asarray(x, dtype=float)
    if n == 0:
        return np.ones_like(x)
    if n == 1:
        return 0.5 * ((a - b) + (a + b + 2.0) * x)
    p0 = np.ones_like(x)
    p1 = 0.5 * ((a - b) + (a + b + 2.0) * x)
    for k in range(1, n):
        A = 2 * (k + 1) * (k + a + b + 1) * (2 * k + a + b)
        B = (2 * k + a + b + 1) * (a * a - b * b)
        C = (2 * k + a + b) * (2 * k + a + b + 1) * (2 * k + a + b + 2)
        D_c = 2 * (k + a) * (k + b) * (2 * k + a + b + 2)
        p0, p1 = p1, ((B + C * x) * p1 - D_c * p0) / A
    return p1


def wigner_d00(J, x):
    return jacobi_P(J, 0, 0, x)


def wigner_d01(J, x):
    return np.sqrt((J + 1.0) / J) * 0.5 * np.sqrt(np.maximum(1.0 - x * x, 0.0)) * jacobi_P(J - 1, 1, 1, x)


def wigner_d11(J, x):
    return 0.5 * (1.0 + x) * jacobi_P(J - 1, 0, 2, x)


def R_VS(n, u):
    u = np.asarray(u, dtype=float)
    p = np.ones_like(u)
    for k in range(1, n):
        p = p * (u + k)
    return (p / math.factorial(n)) ** 2


# ---------------------------------------------------------------------------
# 1. Exact 4D spinor-helicity & Koba-Nielsen checks for gghh, gggh, ghgh
# ---------------------------------------------------------------------------

def check_koba_nielsen_and_ward():
    sv, uv = sp.symbols("s u")
    tv = -sv - uv

    def g_ratio(x, n):
        r = sp.Integer(1)
        if n >= 0:
            for k in range(n):
                r *= (x + k)
        else:
            for k in range(1, -n + 1):
                r /= (x - k)
        return r

    def L_ratio(a, b, s, t, u):
        # Normalized Koba-Nielsen ratio L(a, b) / M_VS(s, u) at z1=0, z2=z, z3=1, z4=inf
        return sp.simplify(-g_ratio(-s, a) * g_ratio(-u, b) * (t / g_ratio(t, a + b)))

    assert sp.simplify(L_ratio(0, 0, sv, tv, uv) - (-tv)) == 0
    assert sp.simplify(L_ratio(0, 1, sv, tv, uv) - uv) == 0
    assert sp.simplify(L_ratio(1, 0, sv, tv, uv) - sv) == 0
    assert sp.simplify(L_ratio(-1, 1, sv, tv, uv) - (-tv * uv / (sv + 1))) == 0
    assert sp.simplify(L_ratio(1, -1, sv, tv, uv) - (-sv * tv / (uv + 1))) == 0
    assert sp.simplify(L_ratio(1, 1, sv, tv, uv) - (-sv * uv / (tv + 1))) == 0
    assert sp.simplify(L_ratio(-1, 0, sv, tv, uv) - (tv * (tv - 1) / (sv + 1))) == 0

    # Verify 2606.09980 Eq. (18) numerator identity at alpha' = 4
    eq18 = (
        16 * 16 * (sv**2 + tv**2 + uv**2)
        + 24 * 64 * sv * tv * uv
        - 256 * (sv**4 + tv**4 + uv**4)
    ) / (8 * (4 + 4 * sv) * (4 + 4 * tv) * (4 + 4 * uv))
    m_hhhh_half = -(tv * uv / (1 + sv) + sv * uv / (1 + tv) + sv * tv / (1 + uv))
    assert sp.simplify(eq18 - m_hhhh_half) == 0

    # 4D complex spinor-helicity verification for gggh(+), gghh(+-), gghh(++)
    def rand_4pt_spinors(seed):
        rng = np.random.default_rng(seed)
        l = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
        lt = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        P = -(np.outer(l[0], lt[0]) + np.outer(l[1], lt[1]))
        L = np.vstack([l[2], l[3]]).T
        lt23 = np.linalg.solve(L, P)
        return l, np.vstack([lt, lt23])

    def ang(l, i, j):
        return l[i, 0] * l[j, 1] - l[i, 1] * l[j, 0]

    def sq(lt, i, j):
        return lt[i, 1] * lt[j, 0] - lt[i, 0] * lt[j, 1]

    def dot(A, B):
        return -0.5 * (A[0, 0] * B[1, 1] - A[0, 1] * B[1, 0] - A[1, 0] * B[0, 1] + A[1, 1] * B[0, 0])

    def eps_plus(l, lt, i, ref):
        return np.sqrt(2.0) * np.outer(l[ref], lt[i]) / ang(l, ref, i)

    def eps_minus(l, lt, i, ref):
        return np.sqrt(2.0) * np.outer(l[i], lt[ref]) / sq(lt, i, ref)

    def L_num(a, b, s, t, u):
        def gr(x, n):
            r = 1.0 + 0j
            if n >= 0:
                for k in range(n):
                    r *= (x + k)
            else:
                for k in range(1, -n + 1):
                    r /= (x - k)
            return r
        return -gr(-s, a) * gr(-u, b) * (t / gr(t, a + b))

    max_err_gggh = 0.0
    max_err_pm = 0.0
    max_err_pp = 0.0
    max_err_gauge = 0.0
    for seed in [7, 19, 31, 53]:
        l, lt = rand_4pt_spinors(seed)
        p = [np.outer(l[i], lt[i]) for i in range(4)]
        assert np.max(np.abs(sum(p))) < 1e-13
        s = -2 * dot(p[0], p[1])
        t = -2 * dot(p[0], p[2])
        u = -2 * dot(p[1], p[2])

        # gggh(+)
        def ev_gggh(ref):
            e4 = eps_plus(l, lt, 3, ref)
            return dot(e4, p[1]) * L_num(1, 0, s, t, u) + dot(e4, p[2]) * L_num(0, 0, s, t, u)

        v0, v1, v2 = ev_gggh(0), ev_gggh(1), ev_gggh(2)
        pref_gggh = sq(lt, 0, 3) * sq(lt, 1, 3) * ang(l, 0, 1)
        max_err_gauge = max(max_err_gauge, abs(v0 - v1), abs(v0 - v2))
        max_err_gggh = max(max_err_gggh, abs(v0 / pref_gggh - (-1.0 / np.sqrt(2.0))))
        # Total antisymmetry in (1, 2, 3)
        assert abs(pref_gggh - sq(lt, 1, 3) * sq(lt, 2, 3) * ang(l, 1, 2)) < 1e-11
        assert abs(pref_gggh - sq(lt, 2, 3) * sq(lt, 0, 3) * ang(l, 2, 0)) < 1e-11

        # gghh (c_ee = 1, c_ek = 2)
        def ev_gghh(e3, e4):
            return (
                dot(e3, e4) * L_num(-1, 1, s, t, u)
                + 2.0 * (
                    dot(e3, p[0]) * dot(e4, p[1]) * L_num(0, 1, s, t, u)
                    + dot(e3, p[0]) * dot(e4, p[2]) * L_num(-1, 1, s, t, u)
                    + dot(e3, p[1]) * dot(e4, p[1]) * L_num(0, 0, s, t, u)
                    + dot(e3, p[1]) * dot(e4, p[2]) * L_num(-1, 0, s, t, u)
                )
            )

        e3p, e4m, e4p = eps_plus(l, lt, 2, 0), eps_minus(l, lt, 3, 1), eps_plus(l, lt, 3, 1)
        max_err_gauge = max(max_err_gauge, abs(ev_gghh(p[2], e4m)), abs(ev_gghh(e3p, p[3])))
        vpm = ev_gghh(e3p, e4m)
        vpp = ev_gghh(e3p, e4p)
        max_err_gauge = max(max_err_gauge, abs(vpm - ev_gghh(eps_plus(l, lt, 2, 1), eps_minus(l, lt, 3, 0))))
        max_err_pm = max(max_err_pm, abs(vpm / ((ang(l, 3, 0) * sq(lt, 0, 2)) ** 2) - (-1.0)))
        max_err_pp = max(max_err_pp, abs(vpp / (sq(lt, 2, 3) ** 2 * (-t * u / (s + 1.0))) - 1.0))

    return {
        "eq18_equals_half_Mhhhh_Het": True,
        "max_gauge_and_ref_err": float(max_err_gauge),
        "max_gggh_formula_err": float(max_err_gggh),
        "max_gghh_pm_formula_err": float(max_err_pm),
        "max_gghh_pp_formula_err": float(max_err_pp),
        "ratio_8piG_M2_over_gYM2_het": 0.25,
    }


# ---------------------------------------------------------------------------
# 2. Explicit SO(4) verification of 2606.09980 Eqs. (48)-(49)
# ---------------------------------------------------------------------------

def check_so4_projectors():
    N4 = 4
    gens = []
    for i in range(N4):
        for j in range(i + 1, N4):
            M = np.zeros((N4, N4))
            M[i, j] = 1.0 / math.sqrt(2.0)
            M[j, i] = -1.0 / math.sqrt(2.0)
            gens.append(1j * M)
    d = len(gens)
    f = np.zeros((d, d, d))
    for a in range(d):
        for b in range(d):
            comm = gens[a] @ gens[b] - gens[b] @ gens[a]
            for c in range(d):
                f[a, b, c] = (np.trace(comm @ gens[c]) / 1j).real
    assert abs(np.sum(f[:, :, 0] ** 2) - (N4 - 2)) < 1e-13
    # Using P5^{abdc} = (1/(N-2)) f^{abi} f^{cdi} (matching 2->2 out-state convention!)
    P5 = np.einsum("abi,cdi->abcd", f, f) / (N4 - 2)
    norm5 = np.einsum("abcd,abcd->", P5, P5)

    def tr4(a, b, c, d_):
        return np.trace(gens[a] @ gens[b] @ gens[c] @ gens[d_]).real

    T_st = np.array([[[[tr4(a, b, c, d_) for d_ in range(d)] for c in range(d)] for b in range(d)] for a in range(d)])
    T_su = np.array([[[[tr4(a, c, d_, b) for d_ in range(d)] for c in range(d)] for b in range(d)] for a in range(d)])
    T_tu = np.array([[[[tr4(a, d_, b, c) for d_ in range(d)] for c in range(d)] for b in range(d)] for a in range(d)])
    D_st = np.einsum("ac,bd->abcd", np.eye(d), np.eye(d))
    D_su = np.einsum("ad,bc->abcd", np.eye(d), np.eye(d))
    D_tu = np.einsum("ab,cd->abcd", np.eye(d), np.eye(d))

    coeffs = {
        name: round(float(np.einsum("abcd,abcd->", tens, P5) / norm5), 10)
        for name, tens in [
            ("m1_st", T_st), ("m1_su", T_su), ("m1_tu", T_tu),
            ("m2_st", D_st), ("m2_su", D_su), ("m2_tu", D_tu),
        ]
    }
    assert coeffs == {"m1_st": -0.5, "m1_su": 0.5, "m1_tu": 0.0, "m2_st": 1.0, "m2_su": -1.0, "m2_tu": 0.0}, coeffs
    return {"SO4_P5_abdc_coeffs": coeffs, "matches_2606_Eqs_48_49": True}


# ---------------------------------------------------------------------------
# 3. 2x2 Singlet (|gg;1>, |hh;1>) and 2x2 Adjoint (|gg;5>, |gh;5>) checks
# ---------------------------------------------------------------------------

def exact_so32_levels():
    """Finite-level rational checks in D=10, with P_J(1)=1."""
    x = sp.Symbol("x")
    half = sp.Rational(1, 2)
    N, D, nV = 32, 10, 496
    # Build a triangular coefficient matrix once.
    basis = [sp.Poly(1, x, domain=sp.QQ), sp.Poly(x, x, domain=sp.QQ)]
    for j in range(1, 12):
        num = (2*j + D-3)*x*basis[-1].as_expr() - j*basis[-2].as_expr()
        basis.append(sp.Poly(num/(j+D-3), x, domain=sp.QQ))

    def decompose(f):
        f = sp.Poly(sp.cancel(f), x, domain=sp.QQ)
        coeffs = [sp.Integer(0)]*len(basis)
        for j in range(len(basis)-1, -1, -1):
            coeffs[j] = f.nth(j)/basis[j].LC()
            f = f - basis[j].mul_ground(coeffs[j])
        assert f.is_zero
        return coeffs

    dets, counts = {}, [0]*6
    for n in range(1, 7):
        t, u = -half*n*(1+x), -half*n*(1-x)
        rv = (sp.prod(u+j for j in range(1, n))/sp.factorial(n))**2
        st, su, tu = -8*u, -8*t, -8*n
        ds, du, dt = -2*n*t/(1+u), -2*n*u/(1+t), -2*t*u/(1+n)
        channels = [
            half*(N-1)*(st+su) + half*tu + nV*dt + ds+du,
            (N-2)*half**2*(st+su) + half*tu + ds+du,
            half*tu + ds+du, -tu + ds+du,
            (N-2)*half**2*(su-st) + ds-du, ds-du,
        ]
        for i, expr in enumerate(channels):
            cs = decompose(rv*expr)
            for j, c in enumerate(cs):
                if j % 2 == int(i >= 4) and j <= 2*n:
                    assert c >= 0, (n, j, i+1, c)
                    counts[i] += 1
                else:
                    assert c == 0, (n, j, i+1, c)
            if i == 0:
                m11 = cs[0]
        # n_H=1 scalar singlet at J=0, in the same convention.
        m22 = decompose(rv*(dt+ds+du))[0]
        mixed = decompose(rv*dt)[0]
        dets[str(n)] = str(m11*m22 - nV*mixed**2)
    assert dets["2"] == "-124/2673"
    return {"levels": [1, 2, 3, 4, 5, 6], "checked_spins_per_R": counts,
            "all_gluon_coeffs_nonnegative": True,
            "naive_singlet_determinant_J0_nH1": dets}


def check_singlet_and_adjoint_blocks():
    N = 32
    nV = N * (N - 1) // 2

    # 3a. SO(32) 2x2 singlet across D = 4, 6, 8, 9, 10 for n_H = 1, 6, 8
    singlet_so32 = {}
    for D in [4, 6, 8, 9, 10]:
        singlet_so32[str(D)] = {}
        for n_H in ([1, 6, 8] if D == 4 else [1, 6]):
            bad = []
            min_det = 1e9
            for n in range(1, 9):
                def ms_fn(x):
                    u = -0.5 * n * (1 - x); t = -0.5 * n * (1 + x)
                    return (-2.0 * t * u / (1.0 + n)) * R_VS(n, u)
                def mtu_fn(x):
                    u = -0.5 * n * (1 - x); t = -0.5 * n * (1 + x)
                    return (-2.0 * n * u / (1.0 + t) - 2.0 * n * t / (1.0 + u)) * R_VS(n, u)
                def m1_fn(x):
                    u = -0.5 * n * (1 - x); t = -0.5 * n * (1 + x)
                    return ((N - 1) / 2.0 * (-8.0 * u - 8.0 * t) + 0.5 * (-8.0 * n)) * R_VS(n, u)
                for J in range(0, 2 * n + 1, 2):
                    a_s = proj_P(ms_fn, J, D)
                    a_tu = proj_P(mtu_fn, J, D)
                    a_1 = proj_P(m1_fn, J, D)
                    m11 = nV * a_s + a_tu + a_1
                    m22 = n_H * a_s + a_tu
                    m12 = math.sqrt(nV * n_H) * a_s
                    det = m11 * m22 - m12 * m12
                    min_det = min(min_det, det)
                    if m11 < -1e-10 or m22 < -1e-10 or det < -1e-10:
                        bad.append({"n": n, "J": J, "m11": round(m11, 6), "m22": round(m22, 6), "det": round(det, 6)})
            singlet_so32[str(D)][f"nH={n_H}"] = {"min_det": round(min_det, 8), "violations": bad}

    # Check exact analytic formula at n=1, J=0: det = (N-1)*[16 - (D-2)/(D-1)*(N/2 + n_H)]
    for D, Nv, nH in [(4, 32, 8), (4, 32, 6), (4, 32, 1), (10, 32, 1), (10, 32, 6)]:
        exact = (Nv - 1) * (16.0 - (D - 2.0) / (D - 1.0) * (Nv / 2.0 + nH))
        a_s = -(D - 2.0) / (4.0 * (D - 1.0))
        m11 = (4 * Nv - 4) + (Nv * (Nv - 1) / 2) * a_s
        m22 = 4.0 + nH * a_s
        det = m11 * m22 - (Nv * (Nv - 1) / 2) * nH * a_s * a_s
        assert abs(det - exact) < 1e-11, (D, Nv, nH, det, exact)

    # Cross-check the quadrature against the exact calculation.
    assert abs(singlet_so32["10"]["nH=1"]["violations"][0]["det"] - (-124.0 / 2673.0)) < 1e-6

    # 3b. Singlet component of pure 4g at several N in D=10 (n=1..6)
    so_n_crit_d10 = {}
    for Nv in [32, 33, 34, 36, 37]:
        nVv = Nv * (Nv - 1) // 2
        viols = []
        for n in range(1, 7):
            def fn1(x):
                u = -0.5 * n * (1 - x); t = -0.5 * n * (1 + x)
                m1 = (Nv - 1) / 2.0 * (-8 * u - 8 * t) + 0.5 * (-8 * n)
                m2 = nVv * (-2 * t * u / (1 + n)) - 2 * n * u / (1 + t) - 2 * n * t / (1 + u)
                return (m1 + m2) * R_VS(n, u)
            for J in range(0, 2 * n + 1, 2):
                val = proj_P(fn1, J, 10)
                if val < -1e-10:
                    viols.append((n, J, round(val, 5)))
        so_n_crit_d10[str(Nv)] = viols

    # 3c. SO(32) 2x2 adjoint block (|gg;5>, |gh;5>) in D=4 for n=1..6 (all J <= 2n-1!)
    adj_so32 = []
    xg, wg = leggauss(80)
    for n in range(1, 7):
        t = -0.5 * n * (1.0 - xg)
        u = -0.5 * n * (1.0 + xg)
        rv = R_VS(n, u)
        # Forward x=+1 corresponds to t=0, u=-n for d^J_{1,1}(x) = (1+x)/2 * P_{J-1}^{(0,2)}(x)
        m_gg = (2.0 * (N - 2) * n * xg + (-2.0 * n * u / (1.0 + t) + 2.0 * n * t / (1.0 + u))) * rv
        f_gg = m_gg * (n ** 2)
        f_gh = 2.0 * (n ** 4) * 0.5 * (1.0 + xg) * rv
        f_mix = math.sqrt(8.0 * (N - 2)) * (n ** 3.5) * 0.5 * np.sqrt(np.maximum(1.0 - xg * xg, 0.0)) * rv
        for J in range(1, 2 * n + 1):
            fac = 0.5 * (2 * J + 1)
            a_gg = float(fac * np.sum(wg * f_gg * wigner_d00(J, xg)))
            a_gh = float(fac * np.sum(wg * f_gh * wigner_d11(J, xg)))
            a_mix = float(fac * np.sum(wg * f_mix * wigner_d01(J, xg)))
            assert a_gg >= -1e-9 and a_gh >= -1e-9
            det = a_gg * a_gh - a_mix * a_mix
            assert det >= -1e-6 * max(1.0, a_gg * a_gh), (n, J, a_gg, a_gh, a_mix, det)
            ratio = (a_mix ** 2) / (a_gg * a_gh) if (a_gg > 1e-10 and a_gh > 1e-10) else None
            if J % 2 == 1 and ratio is not None:
                adj_so32.append({"n": n, "J": J, "a_gg": round(a_gg, 4), "a_gh": round(a_gh, 4),
                                 "a_mix": round(a_mix, 4), "ratio": round(ratio, 8)})

    # 3d. Finite checks of the singlet for pure M_Het^(2), n=1..15.
    pure_m2_crit = {}
    for D in [4, 10]:
        pure_m2_crit[str(D)] = {}
        for nVv in ([16, 24, 25] if D == 4 else [6, 10, 15, 16, 17, 18, 19]):
            first_bad = None
            for n in range(1, 16):
                def fn(x):
                    u = -0.5 * n * (1 - x); t = -0.5 * n * (1 + x)
                    return (nVv * (-2 * t * u / (1 + n)) - 2 * n * u / (1 + t) - 2 * n * t / (1 + u)) * R_VS(n, u)
                for J in range(0, 2 * n + 1, 2):
                    val = proj_P(fn, J, D)
                    if val < -1e-11:
                        first_bad = {"n": n, "J": J, "val": round(val, 6)}
                        break
                if first_bad:
                    break
            pure_m2_crit[str(D)][f"nV={nVv}"] = first_bad

    # 3e. Check M_Het^(2) + 2x2 singlet (n_H=1) for n_V=15 in D=4 and D=10
    # Note: for n_V=15, M1=0, m11=15 a_s + a_tu, m22=a_s+a_tu, m12=sqrt(15)*a_s => det = a_tu*(16 a_s + a_tu)
    pure_m2_singlet = {}
    for D in [4, 10]:
        bad = []
        for n in range(1, 9):
            def ms_fn(x):
                u = -0.5 * n * (1 - x); t = -0.5 * n * (1 + x)
                return (-2.0 * t * u / (1.0 + n)) * R_VS(n, u)
            def mtu_fn(x):
                u = -0.5 * n * (1 - x); t = -0.5 * n * (1 + x)
                return (-2.0 * n * u / (1.0 + t) - 2.0 * n * t / (1.0 + u)) * R_VS(n, u)
            for J in range(0, 2 * n + 1, 2):
                a_s = proj_P(ms_fn, J, D); a_tu = proj_P(mtu_fn, J, D)
                m11 = 15 * a_s + a_tu; m22 = a_s + a_tu; det = a_tu * (16 * a_s + a_tu)
                if m11 < -1e-11 or m22 < -1e-11 or det < -1e-11:
                    bad.append({"n": n, "J": J, "det": round(det, 6)})
        pure_m2_singlet[str(D)] = bad

    # 3f. E_8 level-1 heterotic check (5 irreps: 1, 3875, 27000, 248, 30380) + 2x2 singlet (n_H=1)
    lams_e8 = np.array([-1.0, -0.2, 1.0 / 30.0, -0.5, 0.0])
    p_e8 = [0, 0, 0, 1, 1]
    Xt = lams_e8
    Xu = np.array([-lams_e8[i] if p_e8[i] == 0 else lams_e8[i] for i in range(5)])
    Xs = np.array([0.0 if p_e8[i] == 0 else 2.0 * lams_e8[i] for i in range(5)])
    e8_viols = []
    for n in range(1, 7):
        for R in range(5):
            Js = range(0, 2 * n + 1, 2) if p_e8[R] == 0 else range(1, 2 * n + 1, 2)
            for J in Js:
                def fn(x):
                    u = -0.5 * n * (1 - x); t = -0.5 * n * (1 + x)
                    m1_part = 5.0 * (-8 * u * (Xu[R] + Xs[R]) - 8 * t * (-Xt[R] - Xs[R]) - 8 * n * (Xt[R] - Xu[R]))
                    m2_part = (-2 * n * t / (1 + u)) + (1.0 if p_e8[R] == 0 else -1.0) * (-2 * n * u / (1 + t)) + (248.0 if R == 0 else 0.0) * (-2 * t * u / (1 + n))
                    return (m1_part + m2_part) * R_VS(n, u)
                val = proj_P(fn, J, 10)
                if val < -1e-10:
                    e8_viols.append((n, R, J, val))
    e8_singlet_viols = {}
    for D in [4, 10]:
        bad = []
        for n in range(1, 7):
            def ms_fn(x):
                u = -0.5 * n * (1 - x); t = -0.5 * n * (1 + x)
                return (-2 * t * u / (1 + n)) * R_VS(n, u)
            def mtu_fn(x):
                u = -0.5 * n * (1 - x); t = -0.5 * n * (1 + x)
                return (-2 * n * u / (1 + t) - 2 * n * t / (1 + u)) * R_VS(n, u)
            def m1_fn(x):
                u = -0.5 * n * (1 - x); t = -0.5 * n * (1 + x)
                return 5.0 * (-8 * u * (Xu[0] + Xs[0]) - 8 * t * (-Xt[0] - Xs[0]) - 8 * n * (Xt[0] - Xu[0])) * R_VS(n, u)
            for J in range(0, 2 * n + 1, 2):
                a_s = proj_P(ms_fn, J, D); a_tu = proj_P(mtu_fn, J, D); a_1 = proj_P(m1_fn, J, D)
                m11 = 248 * a_s + a_tu + a_1; m22 = a_s + a_tu; det = m11 * m22 - 248 * a_s * a_s
                if m11 < -1e-10 or m22 < -1e-10 or det < -1e-10:
                    bad.append({"n": n, "J": J, "det": round(det, 6)})
        e8_singlet_viols[str(D)] = bad

    return {
        "SO32_D10_exact": exact_so32_levels(),
        "singlet_SO32": singlet_so32,
        "SO_N_pure_4g_D10_violations": so_n_crit_d10,
        "adjoint_SO32_D4_lead_checks": adj_so32,
        "pure_MHet2_crit_nV": pure_m2_crit,
        "pure_MHet2_nV15_singlet_nH1_violations": pure_m2_singlet,
        "E8_het_D10_n1to6_violations": e8_viols,
        "E8_het_singlet_nH1_violations": e8_singlet_viols,
    }


# ---------------------------------------------------------------------------
# 4. Four-gluon moments and mixed residue sums
# ---------------------------------------------------------------------------

def check_sum_rules_and_errata():
    # Verify 2606.09980 Eq. (80) Y_{1,0}^{(1)} R=3 entry typo: -J^2 - 20 vs 20 - J^2
    # Exact Y_{1,0}^{(1)} = Res_{u=0} (1/u) [ (M1(t,u)/(m^4) - M1(s,t)/(u m^2)) - (m^2->-m^2-u, s<->t) ] m^2 P_J(1+2u/m^2)
    u = sp.Symbol("u")
    N = 32; nV = N * (N - 1) // 2
    a1, a2, a3, a4, a5, a6 = sp.symbols("a1:7")
    m1st, m1su, m1tu, m2st, m2su, m2tu = sp.symbols("m1st m1su m1tu m2st m2su m2tu")
    sol = sp.solve([
        sp.Rational(N - 1, 2) * (m1st + m1su) + sp.Rational(1, 2) * m1tu + nV * m2tu + m2st + m2su - a1,
        sp.Rational(N - 2, 4) * (m1st + m1su) + sp.Rational(1, 2) * m1tu + m2st + m2su - a2,
        sp.Rational(1, 2) * m1tu + m2st + m2su - a3,
        -m1tu + m2st + m2su - a4,
        sp.Rational(N - 2, 4) * (m1su - m1st) + m2st - m2su - a5,
        m2st - m2su - a6,
    ], [m1st, m1su, m1tu, m2st, m2su, m2tu])
    As = [a1, a2, a3, a4, a5, a6]; par = [1, 1, 1, 1, -1, -1]
    c_u1m = [sp.expand(sol[m1su] - par[i] * sol[m1tu]).coeff(As[i]) for i in range(6)]
    assert [15 * x for x in c_u1m] == [0, 1, -11, 10, 1, -1]

    # Eq. (71) with n=1, l=0, z=m^2=1 and L=J(J+7) in D=10.
    # The u^0 coefficient needs only the linear Taylor term of P_J.
    L = sp.Symbol("L")
    pj = 1 + L*u/4
    vals_y10 = {}
    for i, dens in enumerate(As):
        st, su, tu = (sp.expand(sol[f]).coeff(dens) for f in (m1st, m1su, m1tu))
        expr = (par[i]*tu - st/u - su/(-1-u)**2 + st/(u*(-1-u))) * pj
        vals_y10[i+1] = sp.expand(15*sp.residue(expr/u, u, 0))
    expected = [0, L, -L-20, 20, 4-L, L-4]
    assert all(sp.expand(-2*x - y) == 0 for x, y in zip(vals_y10.values(), expected))
    # Express the sample in the same normalization as the displayed row.
    exact_y10 = {k: int(-2*w.subs(L, 44)) for k, w in vals_y10.items()}
    assert exact_y10[3] == -64
    C1_sum = 0.0
    g11_sum = 0.0
    g12_sum = 0.0
    g02_sum = 0.0
    y10_het = 0.0
    # Use Eq. (80) with corrected R=3 (-J^2 - 20) vs paper (20 - J^2)
    y10_paper_het = 0.0
    xg, wg = leggauss(100)
    wt_p = wg * (1 - xg**2) ** 3
    for n in range(1, 35):
        u_ = -0.5 * n * (1 - xg); t_ = -0.5 * n * (1 + xg); rv = R_VS(n, u_)
        m1st_, m1su_, m1tu_ = -8 * u_ * rv, -8 * t_ * rv, -8 * n * rv
        m2st_, m2su_, m2tu_ = (-2 * n * t_ / (1 + u_)) * rv, (-2 * n * u_ / (1 + t_)) * rv, (-2 * t_ * u_ / (1 + n)) * rv
        chs = [
            (N - 1) / 2.0 * (m1st_ + m1su_) + 0.5 * m1tu_ + nV * m2tu_ + m2st_ + m2su_,
            (N - 2) / 4.0 * (m1st_ + m1su_) + 0.5 * m1tu_ + m2st_ + m2su_,
            0.5 * m1tu_ + m2st_ + m2su_,
            -m1tu_ + m2st_ + m2su_,
            (N - 2) / 4.0 * (m1su_ - m1st_) + m2st_ - m2su_,
            m2st_ - m2su_,
        ]
        for R in range(6):
            Js = range(0, 2 * n + 1, 2) if R < 4 else range(1, 2 * n + 1, 2)
            for Jv in Js:
                pj = gegenbauer_P(Jv, xg, 10)
                a = float(np.sum(wt_p * chs[R] * pj) / np.sum(wt_p * pj * pj))
                if abs(a) < 1e-18:
                    continue
                C1_sum += a / (n * n)
                g11_sum += (a / (n * n)) * [0, 1, -11, 10, 1, -1][R] / 15.0
                g12_sum += (a / (n * n)) * [-3 / 248.0, 1 / 40.0, 308 / 155.0, 1.0, 0.0, -3.0][R] / 6.0
                g02_sum += (a / n) * [15, -31, 2496, 1240, 0, -3720][R] / 7440.0
                J2v = Jv * (Jv + 7)
                y10_corr = [0, J2v, -J2v - 20, 20, 4 - J2v, J2v - 4][R]
                y10_pap = [0, J2v, 20 - J2v, 20, 4 - J2v, J2v - 4][R]
                y10_het += (a / (n * n)) * y10_corr
                y10_paper_het += (a / (n * n)) * y10_pap

    # Check Type I C_1/g_YM^2 too (M^2 = 1 => alpha' = 2)
    C1_I = 0.0
    xg_I, wg_I = leggauss(80); wt_I = wg_I * (1 - xg_I**2)**3
    for n in range(1, 40):
        u_ = -0.5 * n * (1 - xg_I); t_ = -0.5 * n * (1 + xg_I)
        def rI(z):
            p = np.ones_like(z)
            for k in range(1, n):
                p = p * (z + k)
            return p / math.factorial(n)
        m_su, m_st = rI(u_), rI(t_)
        for R, arr, Js in [(0, (N - 1) / 2.0 * (m_st + m_su), range(0, n + 1, 2)),
                           (1, (N - 2) / 4.0 * (m_st + m_su), range(0, n + 1, 2)),
                           (4, (N - 2) / 4.0 * (m_su - m_st), range(1, n + 1, 2))]:
            for Jv in Js:
                pj = gegenbauer_P(Jv, xg_I, 10)
                a = float(np.sum(wt_I * arr * pj) / np.sum(wt_I * pj * pj))
                C1_I += a / (n * n)

    # At fixed t, the two heavy residues in s*(-M_VS) are n R_n
    # and (n+t) R_n. The sign of the crossed one includes du/ds=-1.
    t_v = -0.3
    ghgh_rhs = gggh_sum_check = 0.0
    prod_sq = 1.0
    for n in range(1, 120):
        rv_n = prod_sq / n**2
        gggh_sum_check += (2*n+t_v)*rv_n
        ghgh_rhs += (1/n + 1/(n+t_v)) * (2*n*(n+t_v))*rv_n
        prod_sq *= (1+t_v/n)**2
    # n^2 R_n - (n+1)^2 R_{n+1} = -t(2n+t)R_n.
    tail = -prod_sq / t_v
    assert abs(gggh_sum_check + tail + 1/t_v) < 1e-13
    assert abs(ghgh_rhs - 2*gggh_sum_check) < 1e-13

    from mpmath import mp
    mp.dps = 25
    def m_vs_mp(s_val, t_val):
        u_val = -s_val - t_val
        return -mp.gamma(-s_val) * mp.gamma(-t_val) * mp.gamma(-u_val) / (mp.gamma(1 + s_val) * mp.gamma(1 + t_val) * mp.gamma(1 + u_val))
    tv_mp = mp.mpf("-0.3")
    res_m_t = mp.limit(lambda s: (s + tv_mp) * s * (-m_vs_mp(s, tv_mp)), -tv_mp)
    res_s1 = mp.limit(lambda s: (s - 1) * s * (-m_vs_mp(s, tv_mp)), 1)
    res_u1 = mp.limit(lambda s: (s + 1 + tv_mp) * s * (-m_vs_mp(s, tv_mp)), -1 - tv_mp)
    assert abs(res_m_t - 1/tv_mp) < mp.mpf("1e-20")
    assert abs(res_s1 - 1) < mp.mpf("1e-20")
    assert abs(res_u1 - (1+tv_mp)) < mp.mpf("1e-20")
    return {
        "Het_SO32_C1_n34": round(C1_sum / 8.0, 4),
        "Het_SO32_g1_1_n34": round(g11_sum, 6),
        "Het_SO32_16zeta3": round(float(16*mp.zeta(3)), 6),
        "Het_SO32_g1_2_n34": round(g12_sum, 8),
        "Het_SO32_g0_2_n34": round(g02_sum, 8),
        "TypeI_SO32_C1_n39": round(C1_I, 4),
        "Eq80_Y10_R3_exact_check_J4_D10": exact_y10,
        "Eq80_Y10_corrected_D10": [str(x) for x in expected],
        "Het_Y10_corrected_R3_sum": round(y10_het, 8),
        "Het_Y10_paper_R3_sum": round(y10_paper_het, 6),
        "ghgh_pm_k0_t_m0p3": {"LHS": round(-2.0 / t_v, 6), "RHS_n_lt_120": round(ghgh_rhs, 6), "tail": round(2*tail, 6)},
        "gggh_p_k0_t_m0p3": {
            "res_m_t": float(res_m_t),
            "res_s1": float(res_s1),
            "res_u1": float(res_u1),
            "RHS_n_lt_120": round(gggh_sum_check, 6),
            "tail": round(tail, 6),
            "LHS_minus_res_m_t": round(float(-res_m_t), 6),
        },
    }


def main():
    out = {
        "koba_nielsen_and_ward": check_koba_nielsen_and_ward(),
        "so4_projectors": check_so4_projectors(),
        "psd_blocks": check_singlet_and_adjoint_blocks(),
        "sum_rules_and_errata": check_sum_rules_and_errata(),
    }
    with open(HERE / "heterotic_summary.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Wrote heterotic_summary.json")
    print("  KN/Ward max err:", out["koba_nielsen_and_ward"]["max_gauge_and_ref_err"],
          out["koba_nielsen_and_ward"]["max_gggh_formula_err"],
          out["koba_nielsen_and_ward"]["max_gghh_pm_formula_err"],
          out["koba_nielsen_and_ward"]["max_gghh_pp_formula_err"])
    print("  SO(32) singlet D=4 nH=1,6,8 min_det:", {k: v["min_det"] for k, v in out["psd_blocks"]["singlet_SO32"]["4"].items()})
    print("  SO(32) singlet D=10 nH=1 viols:", out["psd_blocks"]["singlet_SO32"]["10"]["nH=1"]["violations"])
    print("  SO(32) adjoint D=4 leading (n=1,2,3):", [r for r in out["psd_blocks"]["adjoint_SO32_D4_lead_checks"] if r["J"] == 2 * r["n"] - 1])
    print("  Pure M_Het^(2) crit nV:", out["psd_blocks"]["pure_MHet2_crit_nV"])
    print("  Pure M_Het^(2) nV=15 singlet nH=1 viols:", out["psd_blocks"]["pure_MHet2_nV15_singlet_nH1_violations"])
    print("  E_8 het D=10 viols:", out["psd_blocks"]["E8_het_D10_n1to6_violations"],
          "singlet:", out["psd_blocks"]["E8_het_singlet_nH1_violations"])
    print("  Sum rules:", out["sum_rules_and_errata"])


if __name__ == "__main__":
    main()
