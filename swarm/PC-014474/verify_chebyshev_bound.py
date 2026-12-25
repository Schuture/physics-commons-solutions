#!/usr/bin/env python3
"""
Exact numerical verification of Theorem 2 (Unconditional worst-case Chebyshev
upper bound on T_{m^{-K}}(x) for ALL structured OPI instances at slightly
reduced decoding degree ell' = floor(n/2) - c).

Recall Theorem 3 of Gil-Fuster et al. (arXiv:2607.28120):
  For any polynomial Q(s/m) of degree 2c < d - 2*ell' (i.e. ell' <= floor(n/2) - c),
  E_{z ~ DQI(ell')}[Q(f_x(z))] = E_{Bin, P*}[Q(S/m)] EXACTLY for ALL equal-size F_i.

Using Q(t) = (t - mu)^2 * (T_{c-1}(L(t)) / T_{c-1}(L(mu + delta)))^2 with
L(t) = 2t / (mu + delta/2) - 1, we obtain the rigorous instance-independent bound:
  Pr_{DQI(ell')}[f_x(z) >= mu + delta] <= E_{Bin, P*}[Q(S/m)] / delta^2.

We evaluate the EXACT RHS (using the exact binomial surrogate distribution,
no asymptotic approximation!) for both c = O(log m) (fixed delta) and
c = ceil(m^(1/3) * (log m)^(2/3)) (vanishing delta = C * (log m / m)^(2/3)).
"""
import numpy as np
from verify_surrogate import surrogate_stats, riccati_constants


def cheb_T_log(n, x):
    """Return log|T_n(x)| for scalar/array x >= -1 (exact for x > 1)."""
    out = np.empty_like(x, dtype=np.float64)
    in_b = np.abs(x) <= 1.0
    if np.any(in_b):
        val = np.abs(np.cos(n * np.arccos(np.clip(x[in_b], -1.0, 1.0))))
        out[in_b] = np.where(val > 0.0, np.log(np.maximum(val, 1e-300)), -np.inf)
    gt = x > 1.0
    if np.any(gt):
        ac = np.arccosh(x[gt])
        # log(cosh(n * ac)) = n*ac - log(2) + log(1 + exp(-2*n*ac))
        z = n * ac
        out[gt] = z - np.log(2.0) + np.log1p(np.exp(-2.0 * z))
    return out


def exact_cheb_bound(m, n, c, delta, rho=0.5):
    ell = n // 2 - c
    assert 2 * ell + 2 * c <= n, "Need 2c < d - 2*ell = n + 1 - 2*ell"
    s, s_max, lam, w, var_s, log_psi, log_prob = surrogate_stats(m, ell, rho)
    mu = s_max / m
    t = s / m
    # Also compute exact mu at max degree ell_max = (n - 1) // 2 (where Theorem 4.1 applies)
    ell_max = (n - 1) // 2
    _, s_max_full, _, _, _, _, _ = surrogate_stats(m, ell_max, rho)
    mu_full = s_max_full / m

    deg = c - 1
    L = 2.0 * t / (mu + 0.5 * delta) - 1.0
    L_d = np.array([2.0 * (mu + delta) / (mu + 0.5 * delta) - 1.0])
    log_denom = 2.0 * cheb_T_log(deg, L_d)[0]
    log_num = np.full_like(t, -np.inf)
    nz = np.abs(t - mu) > 0.0
    log_num[nz] = 2.0 * np.log(np.abs(t[nz] - mu)) + 2.0 * cheb_T_log(deg, L[nz])
    log_Q = log_num - log_denom
    # Verify Q(t) >= delta^2 for all t >= mu + delta (by monotonicity of T_deg on [1, inf))
    log_terms = log_prob + log_Q - 2.0 * np.log(delta)
    mx = np.max(log_terms[np.isfinite(log_terms)])
    rhs = np.exp(mx + np.log(np.sum(np.exp(log_terms - mx))))

    # Also compute the 3 analytic piece bounds from our proof:
    #   Term 1: Var(S/m) / (delta^2 * T_{c-1}(L(mu+delta))^2)
    #   Term 2: sum_{mu+delta/2 < t < mu+delta} prob(t)
    #   Term 3: sum_{t >= mu+delta} prob(t) * Q(t) / delta^2
    t1 = np.exp(np.log(var_s / (m * m)) - 2.0 * np.log(delta) - log_denom)
    m2 = (t > mu + 0.5 * delta) & (t < mu + delta)
    t2 = np.sum(np.exp(log_prob[m2]))
    m3 = t >= mu + delta
    t3 = np.sum(np.exp(log_terms[m3])) if np.any(m3) else 0.0
    # Verify exact lower bound Q(t) >= delta^2 on t >= mu + delta
    min_Q_hi = np.min(np.exp(log_Q[m3] - 2.0 * np.log(delta))) if np.any(m3) else 1.0
    assert min_Q_hi >= 1.0 - 1e-12, f"Q(t)/delta^2 min={min_Q_hi}"
    # Also compute analytic Riccati bound on Term 2 + Term 3 (confirming zero asymptotics needed!)
    ap = (ell + 1.0) / m
    tp, tm, shift, kappa, c1 = riccati_constants(rho, ap)
    j0 = int(np.ceil(m * tp + shift))
    ricc_t23 = 0.0
    if m2.any() or m3.any():
        hi = t > mu + 0.5 * delta
        if np.min(s[hi]) >= j0:
            log_p_ricc = np.log(var_s) - c1 * m * (((s[hi] - j0) / m) ** 1.5) - 2.0 * np.log(s[hi] - s_max)
            lt_r = log_p_ricc + log_Q[hi] - 2.0 * np.log(delta)
            mxr = np.max(lt_r)
            ricc_t23 = np.exp(mxr + np.log(np.sum(np.exp(lt_r - mxr))))
        else:
            ricc_t23 = np.inf
    return ell, mu, mu_full, rhs, t1, t2, t3, ricc_t23


def main():
    print("=== Part A: Fixed delta = 0.02, c = O(log m) (balanced n = m/2, rho = 0.5) ===")
    print(f"  {'m':>5} {'ell':>4} {'c':>3} {'mu_full':>8} {'mu(ell)':>8} {'drop':>8} {'RHS_ub':>10} "
          f"{'T1':>9} {'T2':>9} {'T3':>9} {'Ricc23':>9} {'m^2*ub':>9}")
    for m in [400, 800, 1600, 3200, 6400]:
        n = m // 2
        # Pick c ~ 12 * log(m) so 2*(c-1)*sqrt(0.02) ~ 3.4 * log(m) -> beats m^-2 easily!
        c = int(np.ceil(12.0 * np.log(m)))
        delta = 0.02
        ell, mu, mu_full, rhs, t1, t2, t3, ricc = exact_cheb_bound(m, n, c, delta, 0.5)
        print(f"  {m:5d} {ell:4d} {c:3d} {mu_full:8.5f} {mu:8.5f} {mu_full-mu:8.5f} {rhs:10.3e} "
              f"{t1:9.2e} {t2:9.2e} {t3:9.2e} {ricc:9.2e} {rhs*m*m:9.3e}")

    print("\n=== Part B: Vanishing delta = C * (log m / m)^(2/3), c = ceil(m^(1/3) * (log m)^(2/3)) (target < m^-2) ===")
    mu_inf = 0.5 + np.sqrt(3.0) / 4.0
    print(f"  {'m':>5} {'ell':>4} {'c':>3} {'delta':>7} {'mu_inf-mu':>9} {'T_ub-muinf':>10} {'RHS_ub':>10} "
          f"{'T1':>9} {'T2':>9} {'T3':>9} {'Ricc23':>9} {'m^2*ub':>9}")
    for m in [400, 800, 1600, 3200, 6400]:
        n = m // 2
        lm = np.log(m)
        c = int(np.ceil((m ** (1.0 / 3.0)) * (lm ** (2.0 / 3.0))))
        delta = 4.0 * ((lm / m) ** (2.0 / 3.0))
        if mu + delta if False else False:
            pass
        # Cap delta if mu + delta > 1
        ell_tmp = n // 2 - c
        _, sm, _, _, _, _, _ = surrogate_stats(m, ell_tmp, 0.5)
        if sm / m + delta >= 1.0:
            delta = 0.99 - sm / m
        ell, mu, mu_full, rhs, t1, t2, t3, ricc = exact_cheb_bound(m, n, c, delta, 0.5)
        print(f"  {m:5d} {ell:4d} {c:3d} {delta:7.4f} {mu_inf-mu:9.5f} {mu+delta-mu_inf:+10.5f} {rhs:10.3e} "
              f"{t1:9.2e} {t2:9.2e} {t3:9.2e} {ricc:9.2e} {rhs*m*m:9.3e}")

    print("\n=== Part C: General K=4 target (< m^-4) with c = ceil(2 * m^(1/3) * (log m)^(2/3)), delta = 5 * (log m / m)^(2/3) ===")
    for m in [800, 1600, 3200, 6400]:
        n = m // 2
        lm = np.log(m)
        c = int(np.ceil(2.0 * (m ** (1.0 / 3.0)) * (lm ** (2.0 / 3.0))))
        delta = 5.0 * ((lm / m) ** (2.0 / 3.0))
        ell_tmp = n // 2 - c
        _, sm, _, _, _, _, _ = surrogate_stats(m, ell_tmp, 0.5)
        if sm / m + delta >= 1.0:
            print(f"  m={m}: skipped (mu+delta >= 1)")
            continue
        ell, mu, mu_full, rhs, t1, t2, t3, ricc = exact_cheb_bound(m, n, c, delta, 0.5)
        print(f"  m={m:4d} ell={ell:4d} c={c:3d} delta={delta:.4f} mu={mu:.5f} T_ub={mu+delta:.5f} "
              f"RHS={rhs:.3e} m^4*RHS={rhs*(m**4):.3e} (T1={t1:.2e}, T2={t2:.2e}, T3={t3:.2e}, Ricc23={ricc:.2e})")


if __name__ == "__main__":
    main()
