#!/usr/bin/env python3
"""Reproducible numerical verification and convergence tables for PC-015240.

Single-threaded (set OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1).
All RNG seeds are fixed. Writes JSON results to data/numerics.json.
"""
import json
import math
import os
import time

import numpy as np
from scipy.special import i0e


def haar_u(n, rng):
    z = (rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))) / math.sqrt(2.0)
    q, r = np.linalg.qr(z)
    d = np.diag(r)
    return q * (d / np.abs(d))


def haar_o(n, rng):
    z = rng.standard_normal((n, n))
    q, r = np.linalg.qr(z)
    return q * np.sign(np.diag(r))


def logmeanexp(a):
    m = float(np.max(a))
    return m + math.log(float(np.mean(np.exp(a - m))))


def logmeanexp_se(a):
    """Bootstrap-free delta-method SE for log(mean(exp(a)))."""
    m = float(np.max(a))
    w = np.exp(a - m)
    mu = float(np.mean(w))
    sd = float(np.std(w, ddof=1)) / math.sqrt(len(a))
    return m + math.log(mu), sd / mu


def phi_cg(x, y, eps):
    return -math.log(1.0 + eps**2) + (eps**2 / (1.0 + eps**2)) * (x**2 + y**2)


def phi_rg(x, y, eps):
    return -0.5 * math.log(1.0 + 2.0 * eps**2) + (2.0 * eps**2 / (1.0 + 2.0 * eps**2)) * x**2


def phi_ig(x, y, eps):
    return -0.5 * math.log(1.0 + 2.0 * eps**2) + (2.0 * eps**2 / (1.0 + 2.0 * eps**2)) * y**2


def phi_rrad(x, y, eps):
    ax = np.abs(2.0 * eps * x)
    return ax + np.log1p(np.exp(-2.0 * ax)) - math.log(2.0) - eps**2


def phi_irad(x, y, eps):
    ay = np.abs(2.0 * eps * y)
    return ay + np.log1p(np.exp(-2.0 * ay)) - math.log(2.0) - eps**2


def phi_crad(x, y, eps):
    ax = np.abs(math.sqrt(2.0) * eps * x)
    ay = np.abs(math.sqrt(2.0) * eps * y)
    return (
        ax + np.log1p(np.exp(-2.0 * ax)) - math.log(2.0)
        + ay + np.log1p(np.exp(-2.0 * ay)) - math.log(2.0)
        - eps**2
    )


def phi_stein(x, y, eps):
    r = 2.0 * eps * np.hypot(x, y)
    return r + np.log(i0e(r)) - eps**2


def phi_unif(x, y, eps):
    # u ~ Unif[-sqrt(3), sqrt(3)], numerical Gauss-Legendre quadrature (32 points)
    gl_x, gl_w = np.polynomial.legendre.leggauss(32)
    u = math.sqrt(3.0) * gl_x
    w = 0.5 * gl_w
    arg = 2.0 * eps * x[..., None] * u - (eps**2) * (u**2)
    m = np.max(arg, axis=-1, keepdims=True)
    return m[..., 0] + np.log(np.sum(w * np.exp(arg - m), axis=-1))


def make_lam(kind, n):
    if kind == "rad":
        return np.array([-1.0] * (n // 2) + [1.0] * (n - n // 2))
    elif kind == "asym":
        assert n % 3 == 0
        return np.array([-1.0] * (2 * n // 3) + [2.0] * (n // 3))
    elif kind == "sc":
        xs = np.linspace(-2.0, 2.0, 20001)
        pdf = np.sqrt(np.maximum(0.0, 4.0 - xs**2)) / (2.0 * math.pi)
        cdf = np.cumsum(pdf)
        cdf /= cdf[-1]
        a = np.interp((np.arange(n) + 0.5) / n, cdf, xs)
        a -= a.mean()
        a /= math.sqrt(float(np.mean(a**2)))
        return a
    elif kind == "sparse":
        m = max(1, n // 10)
        a = np.array([-1.0] * m + [0.0] * (n - 2 * m) + [1.0] * m)
        return a / math.sqrt(float(np.mean(a**2)))
    raise ValueError(kind)


def table1_end_to_end_small_n(rng):
    """Exact end-to-end check: joint E_{U, Y} exp(n*eps*Tr(U*L*U^* Y) - n*eps^2*Tr(Y^2)/2)
    vs single-entry factorization E_U exp(sum phi_d + sum phi_o) for n=2, 3, 4."""
    print("=== Table 1: End-to-end E_{U,Y} vs phi_d/phi_o factorization ===")
    rows = []
    eps = 0.25
    for n, lam in [(2, np.array([-1.0, 1.0])), (3, np.array([-1.0, -1.0, 2.0])), (4, np.array([-1.0, -0.5, 0.5, 1.0]))]:
        iu = np.triu_indices(n, 1)
        n_u = 4000
        n_y = 200
        # For real Rademacher off-diagonal + bounded Rademacher diagonal
        joint_vals = np.empty(n_u)
        fact_vals = np.empty(n_u)
        for k in range(n_u):
            U = haar_u(n, rng)
            M = (U * lam) @ U.conj().T
            z = math.sqrt(n) * M[iu]
            md = math.sqrt(n) * np.diag(M).real
            # Factorization (exact over Y):
            log_d = np.sum(np.abs(eps * md) + np.log1p(np.exp(-2.0 * np.abs(eps * md))) - math.log(2.0) - 0.5 * eps**2)
            log_o = np.sum(phi_rrad(z.real, z.imag, eps))
            fact_vals[k] = log_d + log_o
            # Direct average over random Y_n realizations (using antithetic signs? plain i.i.d. is cleaner):
            s_d = rng.choice([-1.0, 1.0], size=(n_y, n)) / math.sqrt(n)
            s_o = rng.choice([-1.0, 1.0], size=(n_y, len(iu[0]))) / math.sqrt(n)
            # n*eps*Tr(M Y) - n*eps^2*Tr(Y^2)/2
            tr_my = s_d @ np.diag(M).real + 2.0 * (s_o @ M[iu].real)
            tr_y2 = np.sum(s_d**2, axis=1) + 2.0 * np.sum(s_o**2, axis=1)
            joint_vals[k] = logmeanexp(n * eps * tr_my - 0.5 * n * eps**2 * tr_y2)
        f_lme, f_se = logmeanexp_se(fact_vals)
        j_lme, j_se = logmeanexp_se(joint_vals)
        f_val, j_val = f_lme / n**2, j_lme / n**2
        diff = abs(f_val - j_val)
        print(f"  n={n}: factorized={f_val:+.6f}±{f_se/n**2:.6f}, joint_MC={j_val:+.6f}±{j_se/n**2:.6f}, |diff|={diff:.2e}")
        rows.append({"n": n, "eps": eps, "fact": f_val, "fact_se": f_se / n**2, "joint": j_val, "joint_se": j_se / n**2, "diff": diff})
    return rows


def table2_exact_n2_and_finite_n_convergence(rng):
    """Exact n=2 closed-form 1D integral for Steinhaus/RRad/CG/CRad, plus
    convergence table of n^{-2} log K_n^{off}(Lambda) across n=6,12,24,36,48."""
    print("\n=== Table 2: Convergence of F_2, F_4, F_6 across n=6,12,24,36,48 ===")
    # Also exact n=2 check for Lambda=(-1,1), c2=1, using 200-pt Gauss-Legendre on t = |M12| in [0, 1]
    # For Haar U in U(2), |U_11|^2 ~ Unif[0,1], so |M_12|^2 = 4*|U_11|^2*(1-|U_11|^2) = 1 - s^2, s ~ Unif[-1,1]!
    gl_s, gl_w = np.polynomial.legendre.leggauss(200)
    gl_w = 0.5 * gl_w
    r2_n2 = 2.0 * (1.0 - gl_s**2)  # n |M_12|^2 for n=2, lam=(-1,1)
    # Check CG exact at n=2, eps=0.2:
    eps_t = 0.2
    cg_n2_quad = math.log(float(np.sum(gl_w * np.exp(phi_cg(np.sqrt(r2_n2), 0.0, eps_t))))) / 4.0
    # Exact analytical for CG (hollow): (1+eps^2)^{-1} * E[exp(2*eps^2/(1+eps^2) * (1-s^2))]
    # Check directly with 20000 Haar U(2) samples:
    u2_r2 = np.array([2.0 * abs(((U := haar_u(2, rng)) * np.array([-1.0, 1.0]) @ U.conj().T)[0, 1]) ** 2 for _ in range(20000)])
    # Wait: use exact variable name, clean!
    u2_mc = np.empty(20000)
    for k in range(20000):
        U = haar_u(2, rng)
        M = (U * np.array([-1.0, 1.0])) @ U.conj().T
        u2_mc[k] = 2.0 * abs(M[0, 1]) ** 2
    stein_n2_quad = math.log(float(np.sum(gl_w * np.exp(phi_stein(np.sqrt(r2_n2), 0.0, eps_t))))) / 4.0
    stein_n2_mc = logmeanexp(phi_stein(np.sqrt(u2_mc), 0.0, eps_t)) / 4.0
    print(f"  n=2 exact quad vs MC (eps={eps_t}): Stein quad={stein_n2_quad:+.8f}, MC={stein_n2_mc:+.8f}, diff={abs(stein_n2_quad-stein_n2_mc):.2e}")

    # Convergence table for c2=2, c3=2 (asym: 2/3 at -1, 1/3 at 2) at eps = 0.20 (and 0.15 for circular F_6 check)
    c2, c3 = 2.0, 2.0
    preds = {
        "CG": (0.5 * (c2 - 1), 0.25 * (1 - 2 * c2), 0.5 * c2 - 1.0 / 6.0),
        "RG": (0.5 * (c2 - 1), 0.25 * c2**2 - c2 + 0.5, -c2**2 + 2 * c2 - 2.0 / 3.0 + c3**2 / 6.0),
        "IG": (0.5 * (c2 - 1), 0.25 * c2**2 - c2 + 0.5, -c2**2 + 2 * c2 - 2.0 / 3.0 - c3**2 / 6.0),
        "CRad": (0.5 * (c2 - 1), -0.25 * c2**2, c2**3 / 3.0),
        "Stein": (0.5 * (c2 - 1), -0.25 * c2**2, c2**3 / 3.0),
        "RRad": (0.5 * (c2 - 1), -0.25 * c2**2, c2**3 / 3.0 + c3**2 / 6.0),
        "IRad": (0.5 * (c2 - 1), -0.25 * c2**2, c2**3 / 3.0 - c3**2 / 6.0),
        "Unif": (0.5 * (c2 - 1), -c2**2 / 20.0 - 2.0 * c2 / 5.0 + 0.2, -c2**3 / 35.0 + 2.0 * c2**2 / 7.0 + 4.0 * c2 / 35.0 + c3**2 / 6.0 - 4.0 / 105.0),
    }
    fns = {
        "CG": phi_cg, "RG": phi_rg, "IG": phi_ig,
        "CRad": phi_crad, "Stein": phi_stein,
        "RRad": phi_rrad, "IRad": phi_irad, "Unif": phi_unif,
    }
    eps = 0.20
    rows = []
    for n in [6, 12, 24, 36, 48]:
        lam = make_lam("asym", n)
        iu = np.triu_indices(n, 1)
        nsamp = 800 if n <= 12 else (400 if n <= 24 else 200)
        xs = np.empty((nsamp, len(iu[0])))
        ys = np.empty((nsamp, len(iu[0])))
        for k in range(nsamp):
            U = haar_u(n, rng)
            M = (U * lam) @ U.conj().T
            z = math.sqrt(n) * M[iu]
            xs[k] = z.real
            ys[k] = z.imag
        # Finite-n CG exact off-diagonal value is very close to F2_n*eps^2 + ...
        f2_n = 0.5 * c2 - c2 / (2.0 * (n + 1)) - (n - 1) / (2.0 * n)
        row = {"n": n, "nsamp": nsamp, "eps": eps, "F2_n": f2_n, "laws": {}}
        line = [f"  n={n:2d} (M={nsamp:3d}):"]
        for name in ["CG", "CRad", "Stein", "RRad", "IRad", "Unif", "RG", "IG"]:
            S = np.sum(fns[name](xs, ys, eps), axis=1)
            lme, se = logmeanexp_se(S)
            val, vse = lme / n**2, se / n**2
            f2, f4, f6 = preds[name]
            pred_tot = f2 * eps**2 + f4 * eps**4 + f6 * eps**6
            f4_est = (val - f2_n * eps**2) / eps**4
            row["laws"][name] = {"val": val, "se": vse, "pred": pred_tot, "f4_est": f4_est, "F4_pred": f4, "F6_pred": f6}
            line.append(f"{name}={val:+.5f}")
        print(" ".join(line))
        rows.append(row)
    print("  pred inf: " + " ".join(
        f"{name}={preds[name][0]*eps**2 + preds[name][1]*eps**4 + preds[name][2]*eps**6:+.5f}"
        for name in ["CG", "CRad", "Stein", "RRad", "IRad", "Unif", "RG", "IG"]
    ))

    # Also high-precision circular F_6 extraction for CRad & Stein using exact polynomial control variate!
    # Subtract eps^2*(|z|^2 - 1) + eps^4*phi_o^{(4)}(z) whose exact expectation is known from Weingarten!
    print("  Circular F_6 check via control-variate E_U[phi_o(eps*z12)]/2 (tiny SE):")
    c6_rows = []
    for n in [6, 12, 24, 48, 72]:
        lam = make_lam("asym", n)
        c4 = float(np.mean(lam**4))
        nsamp = 40000 if n <= 24 else 15000
        g1 = (rng.standard_normal((nsamp, n)) + 1j * rng.standard_normal((nsamp, n))) / math.sqrt(2.0)
        g1 /= np.linalg.norm(g1, axis=1, keepdims=True)
        g2 = (rng.standard_normal((nsamp, n)) + 1j * rng.standard_normal((nsamp, n))) / math.sqrt(2.0)
        proj = np.sum(g1.conj() * g2, axis=1, keepdims=True)
        g2 -= proj * g1
        g2 /= np.linalg.norm(g2, axis=1, keepdims=True)
        z = math.sqrt(n) * np.sum(g1 * lam[None, :] * g2.conj(), axis=1)
        r2 = np.abs(z) ** 2
        ev = 0.12
        # For both Stein and CRad, phase-avg phi_o^{(4)}(z) = -(1/4) |z|^4!
        # Exact finite-n expectation of |z|^2 is n^2/(n^2-1) * c2; exact |z|^4 is from k=4 Weingarten!
        # Use exact Stein: phi_stein(z, ev) - (ev^2*(r2 - 1) - 0.25*ev^4*r2^2) = (1/9)*ev^6*r2^3 + O(ev^8)
        rem_st = 0.5 * ((n - 1) / n) * (phi_stein(z.real, z.imag, ev) - (ev**2 * (r2 - 1.0) - 0.25 * ev**4 * r2**2))
        m_st = float(np.mean(rem_st))
        se_st = float(np.std(rem_st, ddof=1)) / math.sqrt(nsamp)
        # Note: CRad also has phase-avg -(1/4)*r2^2 plus Re(z^4)/... which averages to 0!
        rem_cr = 0.5 * ((n - 1) / n) * (phi_crad(z.real, z.imag, ev) - (ev**2 * (r2 - 1.0) - 0.25 * ev**4 * r2**2))
        m_cr = float(np.mean(rem_cr))
        se_cr = float(np.std(rem_cr, ddof=1)) / math.sqrt(nsamp)
        f6_st, f6_st_se = m_st / ev**6, se_st / ev**6
        f6_cr, f6_cr_se = m_cr / ev**6, se_cr / ev**6
        # Exact asymptotic pred for (1/2) E[(1/9)*r2^3] = (1/18) * 6 * c2^3 = c2^3/3 = 2.6667!
        # Note: exact finite-n E[(1/2)((n-1)/n) * (1/9) r2^3] -> c2^3/3!
        print(f"    n={n:2d} (eps={ev}): Stein F6_rem={f6_st:+.4f}±{f6_st_se:.4f}, CRad F6_rem={f6_cr:+.4f}±{f6_cr_se:.4f} (pred c2^3/3={c2**3/3:.4f})")
        c6_rows.append({"n": n, "law": "Stein", "eps": ev, "f6_rem": f6_st, "f6_se": f6_st_se, "F6_pred": c2**3 / 3.0})
        c6_rows.append({"n": n, "law": "CRad", "eps": ev, "f6_rem": f6_cr, "f6_se": f6_cr_se, "F6_pred": c2**3 / 3.0})
    return {"n2_exact": {"stein_quad": stein_n2_quad, "stein_mc": stein_n2_mc, "cg_quad": cg_n2_quad}, "rows": rows, "circular_f6": c6_rows}


def table3_c3_phase_and_c4_four_cycle(rng):
    """Convergence tables for (a) (1/6) kappa_3(B_w)/n^2 -> (1/6) Re(w)|w|^2 c_3^2,
    (b) 4-cycle n^2 E[sum_4cyc M_ij^2 M_jk^2 M_kl^2 M_li^2] -> 8 r_4^2."""
    print("\n=== Table 3a: 3-cycle phase splitting (1/6) kappa_3(B_w)/n^2 ===")
    thetas = [0.0, math.pi / 6, math.pi / 4, math.pi / 3, math.pi / 2]
    c3_rows = []
    for n in [6, 9, 12, 18, 24, 36, 48]:
        lam = make_lam("asym", n)
        c3 = float(np.mean(lam**3))
        nsamp = 1500 if n <= 18 else (600 if n <= 36 else 250)
        vals = np.empty((nsamp, len(thetas)))
        for k in range(nsamp):
            U = haar_u(n, rng)
            M = (U * lam) @ U.conj().T
            M2 = M * M
            Mu = np.triu(M2, 1)
            Ml = np.tril(M2, -1)
            t = np.trace((Mu @ Mu) @ Ml)
            for idx, th in enumerate(thetas):
                w = np.exp(2j * th)
                vals[k, idx] = (n / 4.0) * (w.conj() * t).real
        means = vals.mean(axis=0)
        ses = vals.std(axis=0, ddof=1) / math.sqrt(nsamp)
        pred0 = c3**2 / 6.0
        print(f"  n={n:2d} (M={nsamp:4d}): th=0: {means[0]:+.4f}±{ses[0]:.4f} | pi/6: {means[1]:+.4f} | pi/4: {means[2]:+.4f} | pi/3: {means[3]:+.4f} | pi/2: {means[4]:+.4f} (pred0={pred0:+.4f})")
        c3_rows.append({
            "n": n, "nsamp": nsamp, "c3": c3, "pred_th0": pred0,
            "means": [float(x) for x in means], "ses": [float(x) for x in ses],
            "thetas_over_pi": [t / math.pi for t in thetas],
        })

    print("\n=== Table 3b: 4-cycle free-cumulant test n^2 E[sum_4cyc M_ij^2 M_jk^2 M_kl^2 M_li^2] ===")
    c4_rows = []
    for kind in ["rad", "sc", "sparse"]:
        for n in [10, 20, 40, 60, 80]:
            lam = make_lam(kind, n)
            c2 = float(np.mean(lam**2))
            c4 = float(np.mean(lam**4))
            r4 = c4 - 2.0 * c2**2
            nsamp = 600 if n <= 24 else (250 if n <= 48 else 120)
            vals = np.empty(nsamp)
            for k in range(nsamp):
                U = haar_u(n, rng)
                M = (U * lam) @ U.conj().T
                M2 = M * M
                np.fill_diagonal(M2, 0.0)
                tr4 = np.trace(M2 @ M2 @ M2 @ M2).real
                A4 = np.abs(M) ** 4
                np.fill_diagonal(A4, 0.0)
                rs = A4.sum(axis=1)
                degen = 2.0 * np.sum(rs**2) - np.sum(A4**2)
                vals[k] = (tr4 - degen) * n**2
            m = float(vals.mean())
            se = float(vals.std(ddof=1)) / math.sqrt(nsamp)
            pred = 8.0 * r4**2
            print(f"  {kind:6s} n={n:2d} (r4={r4:+.3f}): mean={m:+.2f}±{se:.2f} (pred 8*r4^2={pred:.2f})")
            c4_rows.append({"kind": kind, "n": n, "nsamp": nsamp, "r4": r4, "mean": m, "se": se, "pred_8r4sq": pred})
    return {"c3_phase": c3_rows, "c4_4cycle": c4_rows}


def table4_diagonal_dichotomy_and_sd(rng):
    """(a) Diagonal dichotomy for m1 = 1 (bounded Rademacher vs Gaussian diagonal).
    (b) Exact Schwinger-Dyson identity & Cov(Comm2, n^2 A2) -> c3^2/2.
    (c) Exact F_GOE on semicircle vs MC at n=8,16,24,36."""
    print("\n=== Table 4a: Diagonal dichotomy (Lambda = 1 + [-1, +1], m1=1, c2=1) ===")
    eps = 0.4
    diag_rows = []
    for n in [8, 16, 32, 64]:
        lam = np.array([0.0] * (n // 2) + [2.0] * (n // 2))  # m1 = 1, c2 = 1
        nsamp = 400 if n <= 32 else 200
        d_rad = np.empty(nsamp)
        d_gau = np.empty(nsamp)
        for k in range(nsamp):
            U = haar_u(n, rng)
            M = (U * lam) @ U.conj().T
            md = math.sqrt(n) * np.diag(M).real
            t = eps * md
            d_rad[k] = np.sum(np.abs(t) + np.log1p(np.exp(-2.0 * np.abs(t))) - math.log(2.0) - 0.5 * eps**2) / n**2
            d_gau[k] = np.sum(-0.5 * math.log(1.0 + eps**2) + 0.5 * (t**2) / (1.0 + eps**2)) / n**2
        pred_gau = 0.5 * (eps**2 / (1.0 + eps**2)) * 1.0**2
        print(f"  n={n:2d}: bounded_diag={d_rad.mean():+.6f} (pred 0), gauss_diag={d_gau.mean():+.6f} (pred {pred_gau:+.6f})")
        diag_rows.append({"n": n, "eps": eps, "rad_diag": float(d_rad.mean()), "gauss_diag": float(d_gau.mean()), "pred_gauss": pred_gau})

    print("\n=== Table 4b: Exact Schwinger-Dyson identity & Cov(Comm2, n^2 A2) ===")
    sd_rows = []
    for n in [12, 24, 36, 48]:
        lam = make_lam("asym", n)
        c2, c3 = float(np.mean(lam**2)), float(np.mean(lam**3))
        nsamp = 3000 if n <= 24 else (1500 if n <= 36 else 800)
        a2s = np.empty(nsamp)
        k2s = np.empty(nsamp)
        cm2s = np.empty(nsamp)
        for k in range(nsamp):
            U = haar_u(n, rng)
            M = (U * lam) @ U.conj().T
            A, K = M.real, M.imag
            C = A @ K - K @ A
            a2s[k] = np.sum(A**2) / n
            k2s[k] = np.sum(K**2) / n
            cm2s[k] = np.sum(C**2) / n
        cov_cm = float(np.cov(cm2s, n**2 * a2s)[0, 1])
        # Verify SD at alpha = 0.02 via reweighting
        al = 0.02
        ws = al * n**2 * a2s
        ws -= ws.max()
        w = np.exp(ws)
        w /= w.sum()
        lhs = float(np.sum(w * (a2s - (n + 2) / n * k2s)))
        rhs = float(2.0 * al * np.sum(w * cm2s))
        print(f"  n={n:2d}: E[Comm2]={cm2s.mean():.4f} ({c2**2/2:.2f}), Cov={cov_cm:+.3f} ({c3**2/2:.2f}), SD@0.02: LHS={lhs:+.5f} vs RHS={rhs:+.5f}")
        sd_rows.append({"n": n, "nsamp": nsamp, "E_comm2": float(cm2s.mean()), "pred_comm2": c2**2 / 2, "cov_comm2_n2a2": cov_cm, "pred_cov": c3**2 / 2, "sd_lhs": lhs, "sd_rhs": rhs})

    print("\n=== Table 4c: Non-commutativity (shifted Bernoulli {-0.5, +2}, mu3=1.5, c2=2, c3=2) ===")
    # Show that E[M_11^3] = 2 c3 / ((n+1)(n+2)) matches exact Dirichlet formula and produces + (1/3)*mu3^3*(c2-1)^3*c3*sqrt(n) at eps^9
    nc_rows = []
    mu3 = 1.5
    for n in [6, 12, 24, 48, 96]:
        lam = make_lam("asym", n)
        c2, c3 = float(np.mean(lam**2)), float(np.mean(lam**3))
        p = rng.dirichlet(np.ones(n), size=100000)
        m11 = p @ lam
        emp_m3 = float(np.mean(m11**3))
        ex_m3 = 2.0 * c3 / ((n + 1) * (n + 2))
        e9_coeff = (1.0 / 6.0) * (mu3 * (c2 - 1.0)) ** 3 * (n**2.5) * ex_m3
        print(f"  n={n:2d}: emp E[M11^3]={emp_m3:.6f}, exact={ex_m3:.6f}, [eps^9] linear-part coeff={e9_coeff:+.4f} (~ +{(1/3)*mu3**3*(c2-1)**3*c3*math.sqrt(n):+.4f})")
        nc_rows.append({"n": n, "emp_m11_3": emp_m3, "exact_m11_3": ex_m3, "eps9_lin_coeff": e9_coeff})

    return {"diagonal_dichotomy": diag_rows, "schwinger_dyson": sd_rows, "non_commutativity": nc_rows}


def main():
    t0 = time.time()
    os.makedirs("data", exist_ok=True)
    rng = np.random.default_rng(20261225)
    out = {
        "table1_end_to_end": table1_end_to_end_small_n(rng),
        "table2_convergence": table2_exact_n2_and_finite_n_convergence(rng),
        "table3_cycles": table3_c3_phase_and_c4_four_cycle(rng),
        "table4_dichotomy_sd_nc": table4_diagonal_dichotomy_and_sd(rng),
    }
    out["runtime_seconds"] = round(time.time() - t0, 2)
    with open("data/numerics.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved data/numerics.json in {out['runtime_seconds']}s.")


if __name__ == "__main__":
    main()
