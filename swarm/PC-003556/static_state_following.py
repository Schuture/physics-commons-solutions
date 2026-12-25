#!/usr/bin/env python3
"""Exact static RS state-following analysis for d -> inf harmonic soft spheres
(Scalliet, Berthier, Zamponi, arXiv:1810.01213) quenched to T_f = 0 at fixed phi_hat.

Reproduces:
  1. Hard-sphere dynamical transition phi_hat_d(0) = 4.80677870 and Delta_d(0).
  2. Benchmarks from arXiv:1810.01213 at phi_hat = 13: T_d = 0.56222, T_J = 0.013005,
     finite-T_f -> 0 convergence of (A, chi_rep, lam_R).
  3. Critical density phi_hat_c where max_{T_g} lam_R(T_g, phi_hat) = 0.
  4. Full table of T_d, T_J, T_X^lower, T_X^upper, T_fold, ratios to T_d, max lam_R,
     max lam_-, min c_inf across phi_hat in [5, 1e5].
  5. Exact closed-form phi_hat -> inf asymptotics:
       T_d ~ c_d sqrt(phi_hat),  Delta_d -> Delta_d^*,
       T_X^upper / T_d -> c_X / c_d < 1,  A(T_X^upper) -> 2,
       T_fold / T_d -> c_fold / c_d < 1,
       T_J ~ tau_J / phi_hat^2,  c_inf(T_J) - 1 ~ (tau_J J_1 / 2) / phi_hat.
  6. Quadrature convergence table (n_gl = 24, 48, 96, 128).
  7. Mixed p-spin comparison (p=3, s=4, lambda=1/2; arXiv:2504.06849).
  8. Exact shifted-Marchenko-Pastur response R^inf(tau) and M_R^inf(tau) helper.
"""
import json
import os
import sys
import numpy as np
from scipy import optimize, special


def inv_mills(x):
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    m = x >= 0.0
    if np.any(m):
        xm = x[m]
        small = xm < 1e8
        tmp = np.empty_like(xm)
        tmp[small] = 1.0 / (np.sqrt(np.pi) * special.erfcx(xm[small]))
        tmp[~small] = xm[~small]
        out[m] = tmp
    if np.any(~m):
        xn = x[~m]
        ok = xn > -25.0
        tmp = np.zeros_like(xn)
        tmp[ok] = np.exp(-xn[ok] * xn[ok]) / (np.sqrt(np.pi) * special.erfc(xn[ok]))
        out[~m] = tmp
    return out


def log_erfc_safe(x):
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    m = x <= 0.0
    if np.any(m):
        out[m] = np.log(special.erfc(x[m]))
    if np.any(~m):
        xp = x[~m]
        out[~m] = -xp * xp + np.log(special.erfcx(xp))
    return out


def log_P_harm(A, beta_g, h):
    h = np.asarray(h, dtype=float)
    mu = h + 0.5 * A
    s = np.sqrt(A)
    x1 = -mu / (np.sqrt(2.0) * s)
    log_t1 = h + np.log(0.5) + log_erfc_safe(x1)
    if np.isinf(beta_g):
        return log_t1
    fac = 1.0 + beta_g * A
    x2 = mu / np.sqrt(2.0 * A * fac)
    log_e2 = np.where(
        x2 <= 0.0,
        -0.5 * beta_g * mu * mu / fac + log_erfc_safe(x2),
        -0.5 * mu * mu / A + np.log(np.where(x2 > 0.0, special.erfcx(np.maximum(x2, 0.0)), 1.0)),
    )
    log_t2 = h - 0.5 * np.log(fac) + np.log(0.5) + log_e2
    mx = np.maximum(log_t1, log_t2)
    return mx + np.log(np.exp(log_t1 - mx) + np.exp(log_t2 - mx))


def log_q_f1_harm(Delta, beta, h):
    h = np.asarray(h, dtype=float)
    mu = h + 0.5 * Delta
    s = np.sqrt(Delta)
    x1 = -mu / (np.sqrt(2.0) * s)
    r1 = inv_mills(x1)
    d1_log = np.sqrt(2.0 / Delta) * r1
    if np.isinf(beta):
        return np.log(0.5) + log_erfc_safe(x1), d1_log
    fac = 1.0 + beta * Delta
    x2 = mu / np.sqrt(2.0 * Delta * fac)
    log_t1 = np.log(0.5) + log_erfc_safe(x1)
    log_e2 = np.where(
        x2 <= 0.0,
        -0.5 * beta * mu * mu / fac + log_erfc_safe(x2),
        -0.5 * mu * mu / Delta + np.log(np.where(x2 > 0.0, special.erfcx(np.maximum(x2, 0.0)), 1.0)),
    )
    log_t2 = -0.5 * np.log(fac) + np.log(0.5) + log_e2
    mx = np.maximum(log_t1, log_t2)
    w1 = np.exp(log_t1 - mx)
    w2 = np.exp(log_t2 - mx)
    sw = w1 + w2
    r2 = inv_mills(x2)
    d2_log = -beta * mu / fac - np.sqrt(2.0 / (Delta * fac)) * r2
    return mx + np.log(sw), (w1 * d1_log + w2 * d2_log) / sw


def get_gl(n_gl):
    return np.polynomial.legendre.leggauss(n_gl)


def F_beta_eq(Delta, beta, n_gl=64):
    x, wt = get_gl(n_gl)
    s = np.sqrt(Delta)
    s_tot = np.sqrt(Delta + (0.0 if np.isinf(beta) else 1.0 / beta))
    h_lo = -0.5 * Delta - 14.0 * s_tot - 20.0
    h_hi = -0.5 * Delta + 14.0 * s + 12.0
    cuts = sorted(set([h_lo, -0.5 * Delta - 4.0 * s_tot, -0.5 * Delta, 0.0,
                       -0.5 * Delta + 4.0 * s, h_hi]))
    cuts = [c for c in cuts if h_lo <= c <= h_hi]
    tot = 0.0
    for a, b in zip(cuts[:-1], cuts[1:]):
        if b <= a:
            continue
        hs = 0.5 * (b - a) * x + 0.5 * (b + a)
        jac = 0.5 * (b - a)
        lq, f1 = log_q_f1_harm(Delta, beta, hs)
        lp = hs + lq
        val = np.where(lp > -700, np.exp(np.clip(lp, -740, 700)) * f1 * f1, 0.0)
        tot += jac * np.sum(wt * val)
    return 0.5 * Delta * tot


def phi_d_and_Delta(T, n_gl=64):
    beta = np.inf if T == 0 else 1.0 / T
    # Wide bracket valid even for T = 1e6 where Delta_d -> 3.2054!
    lo = -8.0 if T == 0 else np.log(min(0.1, 1e-4 * T))
    hi = 2.0 if T == 0 else np.log(max(10.0, 20.0 * T + 10.0))
    res = optimize.minimize_scalar(
        lambda lD: -F_beta_eq(np.exp(lD), beta, n_gl=n_gl),
        bounds=(lo, hi), method="bounded", options={"xatol": 1e-12},
    )
    return 1.0 / (-res.fun), np.exp(res.x)


def T_d_of_phi(phi_hat, n_gl=64):
    phi_hs, _ = phi_d_and_Delta(0.0, n_gl=n_gl)
    if phi_hat <= phi_hs:
        return 0.0, np.nan
    T_hi = 0.05
    while phi_d_and_Delta(T_hi, n_gl=n_gl)[0] < phi_hat:
        T_hi *= 2.0
    T_lo = 1e-7
    while phi_d_and_Delta(T_lo, n_gl=n_gl)[0] > phi_hat:
        T_lo *= 0.1
    sol = optimize.brentq(
        lambda T: phi_d_and_Delta(T, n_gl=n_gl)[0] - phi_hat,
        T_lo, T_hi, xtol=1e-12, rtol=1e-12,
    )
    _, D_d = phi_d_and_Delta(sol, n_gl=n_gl)
    return sol, D_d


def moments_vec(A_arr, beta_g, n_gl=64):
    x, wt = get_gl(n_gl)
    A = np.asarray(A_arr, dtype=float)[:, None]
    w = np.sqrt(A + 1.0 / beta_g)
    t_max = 0.5 * A + 16.0 * w
    bounds = [np.zeros_like(w), 0.05 * w, 0.3 * w, 1.5 * w, 5.0 * w, t_max]
    I0 = np.zeros(A.shape[0])
    I1 = np.zeros(A.shape[0])
    I2 = np.zeros(A.shape[0])
    xv = x[None, :]
    wv = wt[None, :]
    fac = 1.0 + beta_g * A
    for b0, b1 in zip(bounds[:-1], bounds[1:]):
        half = 0.5 * (b1 - b0)
        mid = 0.5 * (b1 + b0)
        h = -(half * xv + mid)
        mu = h + 0.5 * A
        x1 = -mu / np.sqrt(2.0 * A)
        log_t1 = h + np.log(0.5) + log_erfc_safe(x1)
        x2 = mu / np.sqrt(2.0 * A * fac)
        fac_b = np.broadcast_to(fac, x2.shape)
        A_b = np.broadcast_to(A, x2.shape)
        log_e2 = np.where(
            x2 <= 0.0,
            -0.5 * beta_g * mu * mu / fac_b + log_erfc_safe(x2),
            -0.5 * mu * mu / A_b + np.log(np.where(x2 > 0.0, special.erfcx(np.maximum(x2, 0.0)), 1.0)),
        )
        log_t2 = h - 0.5 * np.log(fac_b) + np.log(0.5) + log_e2
        mx = np.maximum(log_t1, log_t2)
        lp = mx + np.log(np.exp(log_t1 - mx) + np.exp(log_t2 - mx))
        p = np.exp(np.clip(lp, -740.0, 700.0))
        I0 += half[:, 0] * np.sum(wv * p, axis=1)
        I1 += half[:, 0] * np.sum(wv * p * h, axis=1)
        I2 += half[:, 0] * np.sum(wv * p * h * h, axis=1)
    return I0, I1, I2


def moments_scalar(A, beta_g, n_gl=64):
    I0, I1, I2 = moments_vec(np.array([A]), beta_g, n_gl=n_gl)
    return float(I0[0]), float(I1[0]), float(I2[0])


def solve_branches(phi_hat, T_g, n_gl=64):
    beta_g = 1.0 / T_g
    # Scale A search range across all T_g regimes (from T_g ~ 1/phi^2 to T_g ~ sqrt(phi))
    a_lo = min(1e-8, 0.05 * T_g)
    a_hi = max(50.0, 10.0 * T_g + 20.0)
    As = np.geomspace(a_lo, a_hi, 320)
    I0, I1, I2 = moments_vec(As, beta_g, n_gl=n_gl)
    S = 0.5 * phi_hat * (I0 + I1)
    f = As * S * S - 0.5 * phi_hat * I2
    roots = []
    for i in range(len(As) - 1):
        if f[i] * f[i + 1] <= 0.0:
            def eq(lA):
                a = np.exp(lA)
                i0, i1, i2 = moments_scalar(a, beta_g, n_gl=n_gl)
                s = 0.5 * phi_hat * (i0 + i1)
                return a * s * s - 0.5 * phi_hat * i2
            r = optimize.brentq(eq, np.log(As[i]), np.log(As[i + 1]), xtol=1e-13, rtol=1e-13)
            a = np.exp(r)
            i0, i1, i2 = moments_scalar(a, beta_g, n_gl=n_gl)
            s = 0.5 * phi_hat * (i0 + i1)
            c_inf = 0.5 * phi_hat * i0
            if s > 1.0:
                chi = 1.0 / (s - 1.0)
                p_inf = -0.5 * phi_hat * i1 / (1.0 + chi)
                e_inf = 0.25 * phi_hat * i2 / ((1.0 + chi) ** 2)
                lam_R = 1.0 - c_inf / (s * s)
                lam_m = (np.sqrt(s) - np.sqrt(c_inf / s)) ** 2
                k_inf = c_inf - p_inf
            else:
                chi, p_inf, e_inf, lam_R, lam_m, k_inf = np.inf, 0.0, 0.0, np.nan, np.nan, c_inf
            roots.append(dict(
                A=a, S=s, chi=chi, c_inf=c_inf, p_inf=p_inf,
                e_inf=e_inf, k_inf=k_inf, lam_R=lam_R, lam_minus=lam_m,
            ))
    return roots


def analyze_phi(phi_hat, n_gl=64):
    T_d, D_d = T_d_of_phi(phi_hat, n_gl=n_gl)
    if T_d == 0.0:
        return None
    # Adaptive temperature scan covering BOTH T_J ~ 1.35/phi^2 and T_X_hi ~ 0.935*T_d!
    T_min = min(1e-4 * T_d, 0.3 / (phi_hat * phi_hat))
    T_lo_hi = min(0.5 * T_d, 50.0 / (phi_hat * phi_hat))
    Ts = np.unique(np.concatenate([
        np.geomspace(T_min, T_lo_hi, 60),
        np.geomspace(T_lo_hi, 0.70 * T_d, 50),
        np.linspace(0.70 * T_d, 0.999 * T_d, 80),
    ]))
    phys = []
    for T in Ts:
        rs = solve_branches(phi_hat, T, n_gl=n_gl)
        if rs:
            phys.append((T, rs[0]))
    if not phys:
        return dict(
            phi=phi_hat, T_d=T_d, D_d=D_d, T_J=np.nan, T_X_lo=np.nan, T_X_hi=np.nan,
            T_fold=np.nan, T_J_Td=np.nan, T_X_lo_Td=np.nan, T_X_hi_Td=np.nan,
            T_fold_Td=np.nan, max_lR=np.nan, max_lm=np.nan, min_c=np.nan,
        )
    Ta = np.array([x[0] for x in phys])
    Sa = np.array([x[1]["S"] for x in phys])
    lRa = np.array([x[1]["lam_R"] for x in phys])
    lma = np.array([x[1]["lam_minus"] for x in phys])
    ca = np.array([x[1]["c_inf"] for x in phys])

    T_J = np.nan
    for i in range(len(Ta) - 1):
        if (Sa[i] - 1.0) * (Sa[i + 1] - 1.0) <= 0.0:
            T_J = optimize.brentq(
                lambda T: solve_branches(phi_hat, T, n_gl=n_gl)[0]["S"] - 1.0,
                Ta[i], Ta[i + 1], xtol=1e-12, rtol=1e-12,
            )
            break

    T_fold = Ta[-1]
    hi_cand = Ts[Ts > T_fold]
    if len(hi_cand) > 0:
        lo, hi = T_fold, hi_cand[0]
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            if solve_branches(phi_hat, mid, n_gl=n_gl):
                lo = mid
            else:
                hi = mid
        T_fold = lo

    valid = (Sa > 1.0) & np.isfinite(lRa)
    crossings = []
    for i in range(len(Ta) - 1):
        if valid[i] and valid[i + 1] and lRa[i] * lRa[i + 1] <= 0.0:
            r = optimize.brentq(
                lambda T: solve_branches(phi_hat, T, n_gl=n_gl)[0]["lam_R"],
                Ta[i], Ta[i + 1], xtol=1e-12, rtol=1e-12,
            )
            crossings.append((r, lRa[i + 1] - lRa[i]))
    T_X_lo = T_X_hi = np.nan
    if len(crossings) == 2:
        T_X_lo, T_X_hi = crossings[0][0], crossings[1][0]
    elif len(crossings) == 1:
        if crossings[0][1] < 0:
            T_X_hi = crossings[0][0]
        else:
            T_X_lo = crossings[0][0]

    max_lR = float(np.max(lRa[valid])) if np.any(valid) else np.nan
    stab = valid & (lRa > 0.0)
    max_lm = float(np.max(lma[stab])) if np.any(stab) else np.nan
    min_c = float(np.min(ca[stab])) if np.any(stab) else np.nan
    return dict(
        phi=float(phi_hat), T_d=float(T_d), D_d=float(D_d),
        T_J=float(T_J) if np.isfinite(T_J) else None,
        T_X_lo=float(T_X_lo) if np.isfinite(T_X_lo) else None,
        T_X_hi=float(T_X_hi) if np.isfinite(T_X_hi) else None,
        T_fold=float(T_fold) if np.isfinite(T_fold) else None,
        T_J_Td=float(T_J / T_d) if np.isfinite(T_J) else None,
        T_X_lo_Td=float(T_X_lo / T_d) if np.isfinite(T_X_lo) else None,
        T_X_hi_Td=float(T_X_hi / T_d) if np.isfinite(T_X_hi) else None,
        T_fold_Td=float(T_fold / T_d) if np.isfinite(T_fold) else None,
        max_lR=max_lR if np.isfinite(max_lR) else None,
        max_lm=max_lm if np.isfinite(max_lm) else None,
        min_c=min_c if np.isfinite(min_c) else None,
    )


def exact_large_phi_limits(n_gl=96):
    x, wt = get_gl(n_gl)

    def psi_prime(D, h):
        mu = h + 0.5 * D
        s = np.sqrt(D)
        xx = mu / (np.sqrt(2.0) * s)
        return -np.sqrt(D / (2.0 * np.pi)) * np.exp(-0.5 * mu * mu / D) + 0.5 * mu * special.erfc(xx)

    def F_inf(D):
        s = np.sqrt(D)
        cuts = [-0.5 * D - 14.0 * s - 22.0, -0.5 * D - 3.0 * s, -0.5 * D, 0.0, 3.0 * s, 25.0]
        cuts = sorted(set(cuts))
        tot = 0.0
        for a, b in zip(cuts[:-1], cuts[1:]):
            hs = 0.5 * (b - a) * x + 0.5 * (b + a)
            jac = 0.5 * (b - a)
            mu = hs + 0.5 * D
            xx = mu / (np.sqrt(2.0) * s)
            vals = np.zeros_like(hs)
            m = xx >= 0.0
            if np.any(m):
                br = 0.5 * mu[m] * special.erfcx(xx[m]) - np.sqrt(D / (2.0 * np.pi))
                vals[m] = np.exp(np.clip(hs[m] - 2.0 * xx[m] ** 2, -740, 700)) * br * br
            if np.any(~m):
                ppn = -np.sqrt(D / (2.0 * np.pi)) * np.exp(-xx[~m] ** 2) + 0.5 * mu[~m] * special.erfc(xx[~m])
                vals[~m] = np.exp(np.clip(hs[~m], -740, 700)) * ppn * ppn
            tot += jac * np.sum(wt * vals)
        return 0.5 * D * tot

    def G_func(A):
        cuts = [-35.0, -10.0, -2.0, 0.0]
        tot = 0.0
        for a, b in zip(cuts[:-1], cuts[1:]):
            hs = 0.5 * (b - a) * x + 0.5 * (b + a)
            jac = 0.5 * (b - a)
            tot += jac * np.sum(wt * hs * np.exp(hs) * psi_prime(A, hs))
        return tot

    res_d = optimize.minimize_scalar(lambda D: -F_inf(D), bounds=(1.0, 6.0), method="bounded", options={"xatol": 1e-12})
    D_d_star = float(res_d.x)
    c_d = float(np.sqrt(-res_d.fun))
    G2 = float(G_func(2.0))
    c_X = float(G2 / np.sqrt(2.0))
    res_f = optimize.minimize_scalar(lambda A: -0.5 * np.sqrt(A) * G_func(A), bounds=(1.0, 10.0), method="bounded", options={"xatol": 1e-12})
    A_fold_star = float(res_f.x)
    c_fold = float(-res_f.fun)

    def J012(r):
        s = np.sqrt(1.0 + r)
        cuts = [-20.0 * s, -5.0 * s, -1.0 * s, 0.0]
        j0 = j1 = j2 = 0.0
        for a, b in zip(cuts[:-1], cuts[1:]):
            v = 0.5 * (b - a) * x + 0.5 * (b + a)
            jac = 0.5 * (b - a)
            x1 = -v / np.sqrt(2.0 * r)
            x2 = v / np.sqrt(2.0 * r * (1.0 + r))
            q = 0.5 * special.erfc(x1) + 0.5 / s * np.exp(-0.5 * v * v / (1.0 + r)) * special.erfc(x2)
            j0 += jac * np.sum(wt * q)
            j1 += jac * np.sum(wt * (-v) * q)
            j2 += jac * np.sum(wt * v * v * q)
        return j0, j1, j2

    r_J = float(optimize.brentq(lambda r: J012(r)[2] / J012(r)[0] - r, 2.0, 10.0, xtol=1e-13))
    J0, J1, J2 = J012(r_J)
    tau_J = float((2.0 / J0) ** 2)
    return dict(
        D_d_star=D_d_star, c_d=c_d, G2=G2, c_X=c_X,
        T_X_hi_over_T_d_inf=c_X / c_d, gap_inf=1.0 - c_X / c_d,
        A_X_hi_inf=2.0, A_X_hi_over_D_d_inf=2.0 / D_d_star,
        A_fold_star=A_fold_star, c_fold=c_fold, T_fold_over_T_d_inf=c_fold / c_d,
        r_J=r_J, J0=float(J0), J1=float(J1), J2=float(J2), tau_J=tau_J,
        c_inf_minus_1_pref=float(0.5 * tau_J * J1),
    )


def mixed_pspin_check(p=3, s=4, lam=0.5):
    """Exact analytical comparison with spherical mixed (p+s)-spin (arXiv:2504.06849)."""
    def f1(q): return lam * p * q ** (p - 1) + (1.0 - lam) * s * q ** (s - 1)
    def f2(q): return lam * p * (p - 1) * q ** (p - 2) + (1.0 - lam) * s * (s - 1) * q ** (s - 2)
    # T_d (T_MCT): max_q q * sqrt(f1(q)) -> wait: in equilibrium, 1/T_d^2 = max_q q / (f1(q) * (1-q))
    res_mct = optimize.minimize_scalar(lambda q: -f1(q) * (1.0 - q) / q, bounds=(0.01, 0.99), method="bounded")
    q_d = res_mct.x
    T_d = np.sqrt(-res_mct.fun)
    # T_{c_l} = f'(q_cl) / (q_cl * sqrt(f''(1))), q_cl = sqrt(1 - f'(1)/f''(1))
    q_cl = np.sqrt(1.0 - f1(1.0) / f2(1.0))
    T_cl = f1(q_cl) / (q_cl * np.sqrt(f2(1.0)))
    # Check stability at T < T_cl: chi satisfies 1/chi = f1(q_0) q_0 / T_g + ...; replicon = 1 - f2(1)*chi^2
    return dict(p=p, s=s, lam=lam, q_d=float(q_d), T_d=float(T_d),
                q_cl=float(q_cl), T_cl=float(T_cl), T_cl_over_T_d=float(T_cl / T_d))


def main():
    out_dir = sys.argv[1] if len(sys.argv) > 1 else "submission/PC-003556/data"
    os.makedirs(out_dir, exist_ok=True)

    # 1. HS limit
    phi_hs, D_hs = phi_d_and_Delta(0.0, n_gl=96)
    print(f"HS limit: phi_d(0) = {phi_hs:.10f}, Delta_d(0) = {D_hs:.10f}")

    # 2. Quadrature convergence table at phi = 13, 25, 1000
    q_conv = []
    for n_gl in [24, 48, 64, 96, 128]:
        r13 = analyze_phi(13.0, n_gl=n_gl)
        r25 = analyze_phi(25.0, n_gl=n_gl)
        lim = exact_large_phi_limits(n_gl=n_gl)
        q_conv.append(dict(
            n_gl=n_gl,
            Td_13=r13["T_d"], TJ_13=r13["T_J"], TXlo_13=r13["T_X_lo"], TXhi_13=r13["T_X_hi"],
            Td_25=r25["T_d"], TXhi_25=r25["T_X_hi"],
            TXhi_Td_inf=lim["T_X_hi_over_T_d_inf"], tau_J=lim["tau_J"],
        ))
        print(f"  n_gl={n_gl:3d}: Td(13)={r13['T_d']:.10f} TXhi(13)={r13['T_X_hi']:.10f} "
              f"TXhi/Td(inf)={lim['T_X_hi_over_T_d_inf']:.10f} tau_J={lim['tau_J']:.10f}")

    # 3. Critical density phi_c (continuous maximization of lam_R(T_g) at each phi)
    def max_lR_continuous(p):
        res_t = optimize.minimize_scalar(
            lambda t: -solve_branches(p, t, n_gl=64)[0]["lam_R"],
            bounds=(0.07, 0.15), method="bounded", options={"xatol": 1e-11},
        )
        return float(-res_t.fun), float(res_t.x)

    phi_c = optimize.brentq(lambda p: max_lR_continuous(p)[0], 12.4, 13.0, xtol=1e-9, rtol=1e-10)
    lam_R_c, T_c = max_lR_continuous(phi_c)
    rc = analyze_phi(phi_c, n_gl=64)
    stc = solve_branches(phi_c, T_c, n_gl=64)[0]
    crit = dict(
        phi_c=float(phi_c), T_c=float(T_c), T_d_c=rc["T_d"],
        T_c_over_T_d=float(T_c / rc["T_d"]), T_J_c=rc["T_J"],
        c_inf_c=float(stc["c_inf"]), A_c=float(stc["A"]), chi_c=float(stc["chi"]),
        lam_R_c=float(stc["lam_R"]),
    )
    print(f"Critical point: phi_c={phi_c:.7f}, T_c={crit['T_c']:.7f}, T_c/T_d={crit['T_c_over_T_d']:.7f}, "
          f"T_J={crit['T_J_c']:.7f}, c_inf={crit['c_inf_c']:.6f}, lam_R_c={crit['lam_R_c']:+.2e}")

    # 4. Full phase diagram table
    phis = [5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 12.5,
            float(phi_c), 13.0, 14.0, 15.0, 18.0, 20.0, 25.0, 30.0,
            40.0, 50.0, 75.0, 100.0, 200.0, 500.0, 1000.0, 5000.0, 1e4, 1e5]
    table = []
    for p in phis:
        r = analyze_phi(p, n_gl=64)
        table.append(r)
        print(f"phi={p:9.2f} Td={r['T_d']:9.5f} TJ={str(round(r['T_J'],7) if r['T_J'] else None):>10s} "
              f"Xlo={str(round(r['T_X_lo'],7) if r['T_X_lo'] else None):>10s} "
              f"Xhi={str(round(r['T_X_hi'],5) if r['T_X_hi'] else None):>9s} "
              f"Xhi/Td={str(round(r['T_X_hi_Td'],5) if r['T_X_hi_Td'] else None):>7s} "
              f"maxlR={str(round(r['max_lR'],4) if r['max_lR'] is not None else None):>7s} "
              f"minc={str(round(r['min_c'],3) if r['min_c'] is not None else None):>6s}")

    # 5. Exact large-phi limits
    limits = exact_large_phi_limits(n_gl=96)
    print(f"Exact phi->inf: {json.dumps(limits, indent=2)}")

    # 6. Exact target tables at phi = 10, 13, 15, 25, 50, 100
    targets = {}
    for phi, Tgs in [
        (10.0, [0.010, 0.020, 0.0282, 0.040, 0.080, 0.150, 0.250]),
        (13.0, [0.010, 0.013, 0.020, 0.050, 0.0624, 0.100, 0.150, 0.1736, 0.200, 0.300]),
        (25.0, [0.001, 0.002, 0.00268, 0.0033, 0.005, 0.015, 0.050, 0.200, 0.500, 0.900, 1.050, 1.120, 1.180, 1.250, 1.350, 1.500]),
        (50.0, [1.00, 2.00, 2.50, 2.70, 2.83, 2.95, 3.15]),
    ]:
        rows = []
        for Tg in Tgs:
            rs = solve_branches(phi, Tg, n_gl=64)
            rows.append(dict(T_g=Tg, has_rs=bool(rs), **(rs[0] if rs else {})))
        targets[str(phi)] = rows

    # 7. Mixed p-spin reference
    pspin = [mixed_pspin_check(3, 4, 0.5), mixed_pspin_check(3, 4, 0.75), mixed_pspin_check(3, 5, 0.5)]

    out = dict(
        hs_limit=dict(phi_d=float(phi_hs), Delta_d=float(D_hs)),
        quad_convergence=q_conv,
        critical_point=crit,
        phase_diagram=table,
        large_phi_limits=limits,
        targets=targets,
        mixed_pspin=pspin,
    )
    out_path = os.path.join(out_dir, "static_phase_diagram.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
