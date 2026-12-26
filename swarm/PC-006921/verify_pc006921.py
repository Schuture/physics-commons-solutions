#!/usr/bin/env python3
"""
Reproducible high-precision verification suite for PC-006921:
"Off-shell spectral model for Kerr absorption and vanishing static tidal response"
"""

import argparse
import json
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp

# ---------------------------------------------------------------------------
# 1. Truncated MST solver (Sasaki & Tagoshi 2003, Living Rev. Rel. 6, 6)
#    Units: G = M = 1, eps = 2*omega = R_S*omega, q = chi = a/M, aw = q*eps/2.
# ---------------------------------------------------------------------------


def spheroidal_lambda(s, l, m, aw, nmax=40):
    s = mp.mpf(s)
    l = mp.mpf(l)
    m = mp.mpf(m)
    c = mp.mpf(aw)
    if c == 0:
        return l * (l + 1) - s * (s + 1)
    k1 = abs(m - s) / 2
    k2 = abs(m + s) / 2

    def alpha(n):
        return -2 * (n + 1) * (n + 2 * k1 + 1)

    def beta_fn(n, A, cv):
        return (
            n * (n - 1)
            + 2 * n * (k1 + k2 + 1 - 2 * cv)
            - (2 * cv * (2 * k1 + s + 1) - (k1 + k2) * (k1 + k2 + 1))
            - (cv**2 + s * (s + 1) + A)
        )

    def gamma_fn(n, cv):
        return 2 * cv * (n + k1 + k2 + s)

    n_inv = int(round(float(l - (k1 + k2))))
    steps = 1 if abs(c) <= mp.mpf("0.25") else max(4, int(float(abs(c)) * 5))
    A_cur = l * (l + 1) - s * (s + 1)
    if steps == 1:
        ll1 = l * (l + 1)
        A_cur = (
            (-mp.mpf(2) / 3 * c**2)
            if (l == 0 and s == 0)
            else (ll1 - s * (s + 1) - 2 * c * m * s**2 / ll1 - c**2)
        )
    tol_r = mp.mpf(10) ** (-(mp.mp.dps - 10))
    for j in range(1, steps + 1):
        cj = c * j / steps

        def cf_err(A):
            r = mp.mpf(0)
            for n in range(nmax, n_inv, -1):
                r = -gamma_fn(n, cj) / (beta_fn(n, A, cj) + alpha(n) * r)
            lv = mp.mpf(0)
            for n in range(0, n_inv):
                lv = -alpha(n) / (beta_fn(n, A, cj) + gamma_fn(n, cj) * lv)
            val = beta_fn(n_inv, A, cj) + alpha(n_inv) * r
            if n_inv > 0:
                val += gamma_fn(n_inv, cj) * lv
            return val

        A_cur = mp.findroot(cf_err, [A_cur, A_cur + mp.mpf("1e-6")], tol=tol_r)
    return A_cur + c**2 - 2 * c * m


def _nu_cf(s, l, m, q, eps, lam, nmax):
    kap = mp.sqrt(1 - q**2)
    tau = (eps - m * q) / kap

    def alpha(n, nu):
        x = n + nu
        return (
            1j
            * eps
            * kap
            * (x + 1 + s + 1j * eps)
            * (x + 1 + s - 1j * eps)
            * (x + 1 + 1j * tau)
            / ((x + 1) * (2 * x + 3))
        )

    def beta(n, nu):
        x = n + nu
        return (
            -lam
            - s * (s + 1)
            + x * (x + 1)
            + eps**2
            + eps * (eps - m * q)
            + eps * (eps - m * q) * (s**2 + eps**2) / (x * (x + 1))
        )

    def gamma(n, nu):
        x = n + nu
        return (
            -1j
            * eps
            * kap
            * (x - s + 1j * eps)
            * (x - s - 1j * eps)
            * (x - 1j * tau)
            / (x * (2 * x - 1))
        )

    def eq(nu):
        r = mp.mpc(0)
        for k in range(nmax, 0, -1):
            r = -gamma(k, nu) / (beta(k, nu) + alpha(k, nu) * r)
        lv = mp.mpc(0)
        for k in range(-nmax, 0):
            lv = -alpha(k, nu) / (beta(k, nu) + gamma(k, nu) * lv)
        return beta(0, nu) + alpha(0, nu) * r + gamma(0, nu) * lv

    return alpha, beta, gamma, eq


def find_nu(s, l, m, q, eps, nmax=35, nu_seed=None):
    s = mp.mpf(s)
    l = mp.mpf(l)
    m = mp.mpf(m)
    q = mp.mpf(q)
    eps = mp.mpf(eps)
    aw = q * eps / 2
    lam = spheroidal_lambda(s, l, m, aw, nmax=max(30, int(abs(aw) * 4) + 25))
    alpha, beta, gamma, eq = _nu_cf(s, l, m, q, eps, lam, nmax)
    tol_root = mp.mpf(10) ** (-(mp.mp.dps - 10))
    tol_chk = mp.mpf(10) ** (-(mp.mp.dps - 15))
    seeds = []
    if nu_seed is not None:
        seeds.append(nu_seed)
    if l == 0:
        nu2 = -mp.mpf(7) / 6
    else:
        ll1 = l * (l + 1)
        nu2 = -(
            2
            + s**2 / ll1
            - (l + 1 + s) ** 2 * (l + 1 - s) ** 2 / (2 * (2 * l + 3) * (2 * l + 1) * (l + 1))
            + (l - s) ** 2 * (l + s) ** 2 / (2 * l * (2 * l - 1) * (2 * l + 1))
        ) / (2 * l + 1)
    sd0 = l + nu2 * eps**2
    if abs(sd0 - round(float(sd0.real))) < 1e-18:
        sd0 += mp.mpf("1e-9")
    seeds.append(sd0)

    def acceptable(nu):
        return abs(mp.sin(2 * mp.pi * nu)) > mp.mpf("1e-9") and abs(eq(nu)) < tol_chk

    for sd in seeds:
        try:
            nu = mp.findroot(eq, sd, tol=tol_root, maxsteps=25)
            if acceptable(nu):
                return lam, alpha, beta, gamma, nu, abs(eq(nu))
        except (ValueError, ZeroDivisionError):
            pass

    # In the complex-nu regime try a secant pair along Re(nu)=-1/2.
    # A sign change of the real part supplies seeds only. We still check
    # the full complex residual and reject trivial half-integer roots.
    prev = mp.mpc("-0.5", "0.001")
    v_prev = mp.re(eq(prev))
    for j in range(1, 41):
        cur = mp.mpc("-0.5", mp.mpf(j) / 10)
        v_cur = mp.re(eq(cur))
        if v_cur * v_prev <= 0:
            try:
                nu = mp.findroot(eq, (prev, cur), tol=tol_root, maxsteps=30)
                if acceptable(nu):
                    return lam, alpha, beta, gamma, nu, abs(eq(nu))
            except (ValueError, ZeroDivisionError):
                pass
        prev, v_prev = cur, v_cur
    for y in [0.15, 0.4, 0.8, 1.3, 2.0, 3.0]:
        try:
            nu = mp.findroot(eq, mp.mpc("-0.5", y), tol=tol_root, maxsteps=25)
            if acceptable(nu):
                return lam, alpha, beta, gamma, nu, abs(eq(nu))
        except (ValueError, ZeroDivisionError):
            pass
    raise RuntimeError(f"nu failed for s={s},l={l},m={m},q={q},eps={eps}")


def mst_solve(s, l, m, chi, eps, nmax=40, nu_seed=None):
    if s not in (0, -1, -2) or l < max(abs(s), abs(m)):
        raise ValueError("Unsupported partial wave")
    s = mp.mpf(s)
    l = mp.mpf(l)
    m = mp.mpf(m)
    q = mp.mpf(chi)
    eps = mp.mpf(eps)
    kap = mp.sqrt(1 - q**2)
    tau = (eps - m * q) / kap
    eps_p = (eps + tau) / 2
    aw = q * eps / 2
    lam, alpha, beta, gamma, nu, res = find_nu(s, l, m, q, eps, nmax=nmax, nu_seed=nu_seed)

    f = {0: mp.mpc(1)}
    r_val = mp.mpc(0)
    Rs = {}
    for k in range(nmax, 0, -1):
        r_val = -gamma(k, nu) / (beta(k, nu) + alpha(k, nu) * r_val)
        Rs[k] = r_val
    for k in range(1, nmax + 1):
        f[k] = f[k - 1] * Rs[k]
    l_val = mp.mpc(0)
    Ls = {}
    for k in range(-nmax, 0):
        l_val = -alpha(k, nu) / (beta(k, nu) + gamma(k, nu) * l_val)
        Ls[k] = l_val
    for k in range(-1, -nmax - 1, -1):
        f[k] = f[k + 1] * Ls[k]

    def K_func(nu_p, f_dict):
        pref = (
            mp.exp(1j * eps * kap)
            * (2 * eps * kap) ** (s - nu_p)
            * mp.mpf(2) ** (-s)
            * mp.gamma(1 - s - 2j * eps_p)
            * mp.gamma(2 * nu_p + 2)
            / (
                mp.gamma(nu_p + 1 - s + 1j * eps)
                * mp.gamma(nu_p + 1 + 1j * tau)
                * mp.gamma(nu_p + 1 + s + 1j * eps)
            )
        )
        s1 = mp.mpc(0)
        for n in range(0, nmax + 1):
            s1 += (
                (-1) ** n
                * mp.gamma(n + 2 * nu_p + 1)
                / mp.factorial(n)
                * mp.gamma(n + nu_p + 1 + s + 1j * eps)
                / mp.gamma(n + nu_p + 1 - s - 1j * eps)
                * mp.gamma(n + nu_p + 1 + 1j * tau)
                / mp.gamma(n + nu_p + 1 - 1j * tau)
                * f_dict[n]
            )
        s2 = mp.mpc(0)
        for n in range(-nmax, 1):
            s2 += (
                (-1) ** n
                / (mp.factorial(-n) * mp.rf(2 * nu_p + 2, n))
                * mp.rf(nu_p + 1 + s - 1j * eps, n)
                / mp.rf(nu_p + 1 - s + 1j * eps, n)
                * f_dict[n]
            )
        return pref * s1 / s2

    f_neg = {n: f[-n] for n in range(-nmax, nmax + 1)}
    K_pos = K_func(nu, f)
    K_neg = K_func(-nu - 1, f_neg)
    sum_f = sum(f[n] for n in range(-nmax, nmax + 1))
    sum_f_alt = sum(
        (-1) ** n * mp.rf(nu + 1 + s - 1j * eps, n) / mp.rf(nu + 1 - s + 1j * eps, n) * f[n]
        for n in range(-nmax, nmax + 1)
    )
    A_plus = (
        mp.exp(-mp.pi * eps / 2)
        * mp.exp(1j * mp.pi * (nu + 1 - s) / 2)
        * mp.mpf(2) ** (-1 + s - 1j * eps)
        * mp.gamma(nu + 1 - s + 1j * eps)
        / mp.gamma(nu + 1 + s - 1j * eps)
        * sum_f
    )
    A_minus = (
        mp.mpf(2) ** (-1 - s + 1j * eps)
        * mp.exp(-1j * mp.pi * (nu + 1 + s) / 2)
        * mp.exp(-mp.pi * eps / 2)
        * sum_f_alt
    )
    w = eps / 2
    B_trans = (eps * kap / w) ** (2 * s) * mp.exp(1j * eps_p * mp.log(kap)) * sum_f
    B_inc = (
        w ** (-1)
        * (
            K_pos
            - 1j
            * mp.exp(-1j * mp.pi * nu)
            * mp.sin(mp.pi * (nu - s + 1j * eps))
            / mp.sin(mp.pi * (nu + s - 1j * eps))
            * K_neg
        )
        * A_plus
        * mp.exp(-1j * eps * mp.log(eps))
    )
    B_ref = (
        w ** (-1 - 2 * s)
        * (K_pos + 1j * mp.exp(1j * mp.pi * nu) * K_neg)
        * A_minus
        * mp.exp(1j * eps * mp.log(eps))
    )

    r_p = 1 + kap
    k_hor = w - m * q / (2 * r_p)
    te = kap / (4 * r_p)
    rr = abs(B_ref / B_inc) ** 2
    rt = abs(B_trans / B_inc) ** 2
    # Exact Teukolsky-Press (1974) flux conservation R + T = 1:
    if s == 0:
        R = rr
        T = (2 * r_p * k_hor / w) * rt
    elif s == -1:
        B2 = lam**2 + 4 * aw * m - 4 * aw**2
        R = (B2 / (16 * w**4)) * rr
        T = ((2 * r_p) ** 3 * k_hor * (k_hor**2 + 4 * te**2) / w**3) * rt
    elif s == -2:
        C2 = (
            ((lam + 2) ** 2 + 4 * aw * m - 4 * aw**2) * (lam**2 + 36 * aw * m - 36 * aw**2)
            + (2 * lam + 3) * (96 * aw**2 - 48 * aw * m)
            + 144 * w**2 * (1 - q**2)
        )
        R = (C2 / (256 * w**8)) * rr
        T = ((2 * r_p) ** 5 * k_hor * (k_hor**2 + 4 * te**2) * (k_hor**2 + 16 * te**2) / w**5) * rt
    k_rat = K_neg / K_pos
    S_nz = (1 + 1j * mp.exp(1j * mp.pi * nu) * k_rat) / (
        1
        - 1j
        * mp.exp(-1j * mp.pi * nu)
        * mp.sin(mp.pi * (nu - s + 1j * eps))
        / mp.sin(mp.pi * (nu + s - 1j * eps))
        * k_rat
    )
    return dict(
        nu=nu, res=res, lam=lam, R=R, T=T, err=abs(R + T - 1), S_nz=S_nz, k_rat=k_rat, rr=rr, rt=rt
    )


# ---------------------------------------------------------------------------
# 2. Fast independent Schwarzschild Regge-Wheeler ODE solver (R_S = 1, w = eps)
#    for full-spectrum dispersion integrals up to eps_cut = 12.
# ---------------------------------------------------------------------------


def rw_greybody_scipy(
    s, l, eps, r_inf_mult=40.0, n_hor=25, n_inf=25, rtol=1e-11, atol=1e-13, r_min=10.0
):
    w = float(eps)
    ll1 = float(l * (l + 1))
    alpha = float(1 - s * s)
    # Horizon Frobenius series: psi = e^{-i w r*} sum a_k (r-1)^k
    a = np.zeros(n_hor + 1, dtype=np.complex128)
    a[0] = 1.0
    for n in range(n_hor):
        denom = (n + 1) * (n + 1 - 2j * w)
        rhs = (2 * n * (n - 1) + (1 - 6j * w) * n - (ll1 + alpha)) * a[n]
        if n >= 1:
            rhs += ((n - 1) * (n - 2) - 6j * w * (n - 1) - ll1) * a[n - 1]
        if n >= 2:
            rhs += (-2j * w * (n - 2)) * a[n - 2]
        a[n + 1] = -rhs / denom
    y0 = 0.05
    r0 = 1.0 + y0
    ys = y0 ** np.arange(n_hor + 1)
    g0 = np.dot(a, ys)
    dg0 = np.dot(a[1:] * np.arange(1, n_hor + 1), ys[:-1])
    psi0 = g0
    dpsi0 = (y0 / r0) * dg0 - 1j * w * g0  # dpsi/dr*
    # Keep omega*r_end large even at the lowest frequencies on a fine grid.
    r_end = float(max(r_min, r_inf_mult / w))

    def ode(r, Y):
        f = 1.0 - 1.0 / r
        V = f * (ll1 / r**2 + alpha / r**3)
        return [Y[1] / f, (V - w * w) * Y[0] / f]

    sol = solve_ivp(ode, (r0, r_end), [psi0, dpsi0], method="DOP853", rtol=rtol, atol=atol)
    if not sol.success:
        raise RuntimeError(sol.message)
    psi_e, dpsi_e = sol.y[0, -1], sol.y[1, -1]
    # Asymptotic outgoing series psi_+ = e^{+i w r*} h(r), h=sum c_k r^{-k}.
    # f h''+(f'+2iw) h' -(ll1/r^2+alpha/r^3) h = 0.  The f' h'
    # term contributes -(k-2)c_{k-2}, in addition to -(k-2)(k-1)
    # from f h''.  Thus the coefficient involves k(k-2).
    c = np.zeros(n_inf + 1, dtype=np.complex128)
    c[0] = 1.0
    for k in range(1, n_inf + 1):
        rhs = ((k - 1) * k - ll1) * c[k - 1]
        if k >= 2:
            rhs += (-(k - 2) * k - alpha) * c[k - 2]
        c[k] = rhs / (2j * w * k)
    # Fixed order for the large matching radii used here. An early zero
    # (e.g. c_1 = 0 at l=0) is not a valid least-term truncation test.
    ks = np.arange(n_inf + 1)
    up = np.sum(c * r_end ** (-ks))
    dup = (1.0 - 1.0 / r_end) * np.sum(-ks[1:] * c[1:] * r_end ** (-ks[1:] - 1)) + 1j * w * up
    um = np.conj(up)
    dum = np.conj(dup)
    det = um * dup - up * dum
    A_inc = (psi_e * dup - dpsi_e * up) / det
    A_ref = (um * dpsi_e - dum * psi_e) / det
    T = 1.0 / (abs(A_inc) ** 2)
    R = abs(A_ref / A_inc) ** 2
    return float(T), float(abs(R + T - 1))


def gamma_lo_coeff(s, l):
    s_abs = abs(int(s))
    L1 = (
        -2
        * mp.factorial(l) ** 2
        * mp.factorial(l - s_abs)
        * mp.factorial(l + s_abs)
        / (mp.factorial(2 * l) ** 2 * mp.fac2(2 * l + 1))
    )
    return (mp.binomial(2 * l, l) * L1) ** 2


def mst_benchmarks():
    results = {}

    # PART 1: finite MST flux benchmarks (40 decimal working digits)
    mp.mp.dps = 40
    mst_checks = []
    for s, l, m, q, eps in [
        (0, 0, 0, "0", "0.02"),
        (0, 0, 0, "0", "0.5"),
        (0, 0, 0, "0", "1.5"),
        (0, 1, 0, "0", "0.5"),
        (0, 1, 1, "0.8", "0.2"),
        (0, 1, 1, "0.8", "0.8"),
        (0, 1, -1, "0.8", "0.2"),
        (-1, 1, 0, "0", "0.02"),
        (-1, 1, 0, "0", "0.5"),
        (-1, 1, 1, "0.8", "0.2"),
        (-1, 1, -1, "0.8", "0.2"),
        (-2, 2, 0, "0", "0.02"),
        (-2, 2, 0, "0", "0.5"),
        (-2, 2, 2, "0.8", "0.2"),
        (-2, 2, 2, "0.8", "0.8"),
        (-2, 2, -2, "0.8", "0.2"),
    ]:
        o = mst_solve(s, l, m, q, eps, nmax=40)
        if o["err"] > mp.mpf("1e-20") or not mp.isfinite(o["T"]):
            raise ArithmeticError(f"Flux check failed for {(s, l, m, q, eps)}")
        mst_checks.append(
            dict(
                s=s,
                l=l,
                m=m,
                chi=q,
                eps=eps,
                R=mp.nstr(o["R"], 14),
                T=mp.nstr(o["T"], 14),
                abs_R_plus_T_minus_1=f"{float(o['err']):.2e}",
            )
        )
    results["mst_checks"] = mst_checks
    print("=== PART 1: MST R+T=1 checks (dps=40) ===", flush=True)
    for r in mst_checks:
        print(
            f"  s={r['s']:2} l={r['l']} m={r['m']:2} chi={r['chi']:3} eps={r['eps']:4} -> T={r['T']:>16}  |R+T-1|={r['abs_R_plus_T_minus_1']}",
            flush=True,
        )

    # PART 2: low-frequency Schwarzschild samples, not a log test
    print("\n=== PART 2: Schwarzschild low-freq Gamma & phase samples ===", flush=True)
    lowfreq_checks = []
    for s, l in [(0, 0), (0, 1), (-1, 1), (-2, 2)]:
        c_lo = gamma_lo_coeff(s, l)
        rows = []
        for es in ["1e-2", "3e-3", "1e-3", "1e-4"]:
            e = mp.mpf(es)
            o = mst_solve(s, l, 0, 0, e, nmax=30)
            g_rat = o["T"] / (c_lo * e ** (2 * l + 2))
            d_nz = mp.arg(o["S_nz"]) / 2
            # A scaled phase ratio is only a diagnostic at these frequencies.
            rows.append(
                dict(
                    eps=es,
                    Gamma_over_LO=mp.nstr(g_rat, 12),
                    NLO_coeff_over_eps=mp.nstr((g_rat - 1) / e, 10),
                    d_nz_over_eps_2l1=mp.nstr(d_nz / e ** (2 * l + 1), 10),
                )
            )
        lowfreq_checks.append(dict(s=s, l=l, c_lo=mp.nstr(c_lo, 12), rows=rows))
        print(
            f"  s={s:2} l={l}: LO={mp.nstr(c_lo, 8)}, NLO/eps@1e-4={rows[-1]['NLO_coeff_over_eps']}, "
            f"d_nz/eps^(2l+1)@1e-3={rows[-2]['d_nz_over_eps_2l1']} @1e-4={rows[-1]['d_nz_over_eps_2l1']}",
            flush=True,
        )
    results["lowfreq_checks"] = lowfreq_checks

    return results


MODES_SCHW = ((0, 0), (0, 1), (-1, 1), (-2, 2))


def rw_mst_comparison():
    rows = []
    for s, l in MODES_SCHW:
        for eps in ("0.1", "0.3", "0.5"):
            T_rw, err_rw = rw_greybody_scipy(s, l, float(eps))
            o_mst = mst_solve(s, l, 0, 0, eps, nmax=35)
            rel = abs(T_rw / float(o_mst["T"]) - 1)
            if not rel < 1e-8:
                raise ArithmeticError(f"RW/MST mismatch at {(s, l, eps)}")
            rows.append(
                dict(
                    s=s,
                    l=l,
                    eps=eps,
                    T_rw=T_rw,
                    T_mst=mp.nstr(o_mst["T"], 18),
                    rel_diff=rel,
                    rw_unitarity_err=err_rw,
                )
            )
    print(
        f"RW vs MST: {len(rows)} points, max relative difference "
        f"{max(r['rel_diff'] for r in rows):.3e}",
        flush=True,
    )
    return rows


def simpson(values, step):
    """Composite Simpson integration on an even number of subintervals."""
    if len(values) < 3 or len(values) % 2 != 1:
        raise ValueError("Need a positive even number of Simpson panels")
    return float(
        (values[0] + values[-1] + 4 * np.sum(values[1:-1:2]) + 2 * np.sum(values[2:-2:2]))
        * step
        / 3
    )


def dispersion_mode(s, l):
    """Raw data and quadratures for one normalized real-frequency moment.

    Store every node. The grid uses 1/160 through 2, then 1/40 through 12.
    Compute three uniform-grid Simpson estimates and two additional low-band
    refinements, reporting the cutoff tail separately.
    """
    print(f"RW s={s}, l={l}", flush=True)
    c_lo = float(gamma_lo_coeff(s, l))
    power = 2 * l + 2
    ks = list(range(1, 321)) + list(range(324, 1921, 4))
    gamma = {}
    max_rw_err = 0.0
    for k in ks:
        eps = k / 160
        Tk, errk = rw_greybody_scipy(s, l, eps)
        if not (0 < Tk < 1 + 1e-7 and errk < 1e-7):
            raise ArithmeticError(f"Flux check failed at {(s, l, eps)}")
        gamma[k] = Tk
        max_rw_err = max(max_rw_err, errk)

    # Separate matches with changed outer radius, series orders and ODE tolerances.
    matches = []
    for k in (1, 4, 16, 80, 160, 320, 640, 1280, 1920):
        Tp, Ep = rw_greybody_scipy(
            s, l, k / 160, r_inf_mult=60, n_hor=32, n_inf=32, rtol=2e-13, atol=2e-15, r_min=18
        )
        matches.append(
            dict(eps=k / 160, T_refined=Tp, flux_residual=Ep, rel_change=abs(Tp / gamma[k] - 1))
        )
    if not max(t["rel_change"] for t in matches) < 1e-7:
        raise ArithmeticError("RW refinement did not agree")

    def integrated(first, last, stride):
        values = np.array(
            [
                2 * gamma[k] / (c_lo * (k / 160) ** power) if k else 2.0
                for k in range(first, last + 1, stride)
            ]
        )
        return simpson(values, stride / 160)

    rows = []
    for ec in (2, 4, 8, 12):
        coarse, medium, fine = (integrated(0, 160 * ec, stride) for stride in (16, 8, 4))
        high = integrated(320, 160 * ec, 4) if ec > 2 else 0.0
        low1 = integrated(0, 320, 2)
        low2 = integrated(0, 320, 1)
        tail = 2 / (c_lo * (power - 1) * ec ** (power - 1))
        row = dict(
            eps_cut=ec,
            I_h100=coarse,
            I_h050=medium,
            I_h025=fine,
            I_low_h0125=low1,
            I_low_h00625=low2,
            I_high_h025=high,
            I_trunc=low2 + high,
            diff_100_050=abs(coarse - medium),
            diff_050_025=abs(medium - fine),
            diff_low_025_0125=abs(fine - (low1 + high)),
            diff_low_0125_00625=abs(low1 - low2),
            tail_Gamma1=tail,
            I_plus_tail=low2 + high + tail,
        )
        print(
            f"  E={ec:2d}  I={row['I_trunc']:.10f}  tail <= {tail:.6g}  "
            f"I+tail={row['I_plus_tail']:.10f}",
            flush=True,
        )
        rows.append(row)
    return dict(
        c_lo=c_lo,
        max_rw_err=max_rw_err,
        refinement=matches,
        table=rows,
        Gamma_1_to_320_step_1_over_160=[gamma[k] for k in ks[:320]],
        Gamma_324_to_1920_step_4_over_160=[gamma[k] for k in ks[320:]],
    )


def run_schwarzschild():
    with mp.workdps(40):
        results = mst_benchmarks()
        print("\n=== PART 3: Schwarzschild real-frequency moment ===", flush=True)
        results["rw_vs_mst"] = rw_mst_comparison()
        results["dispersion_schwarzschild"] = {
            f"s={s},l={l}": dispersion_mode(s, l) for s, l in MODES_SCHW
        }
    out = Path(__file__).resolve().with_name("results.json")
    out.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Saved {out.name}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--parts123",
        action="store_true",
        help="only recompute the benchmark and Schwarzschild file",
    )
    args = parser.parse_args()
    run_schwarzschild()
    if not args.parts123:
        from run_part4_5 import run

        run(mst_solve)


if __name__ == "__main__":
    main()
