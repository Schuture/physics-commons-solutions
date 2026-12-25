#!/usr/bin/env python3
"""
Exact verification of Theorem 1 (Binomial-Surrogate Law for Ideal DQI on OPI).

Checks:
1. Direct numerical verification that the optimal degree-ell polynomial P*
   maximizing E_{Binom(m,rho)}[s |P(s)|^2] subject to E[|P(s)|^2] = 1 equals
   sum_{k=0}^ell w_k^* K_hat_k(s; m, rho) where w^* is the top eigenvector of
   Jordan et al.'s tridiagonal matrix A^{(m, ell, d_rho)}.
2. Exact Christoffel-Darboux identity:
     Pr_{Bin, P^*}[S = s] = Var(S) * psi_{ell+1}(s)^2 / (s - s_max)^2
   with Var(S) = rho*(1-rho) * a_{ell+1}^2 * (w_ell^*)^2.
3. Elementary 4-line variance upper bound Var(S/m) <= C/m and bordering bound
   a_{ell+1}^2 (w_ell^*)^2 <= (lam(ell+1) - lam(ell)) * (lam(ell+1) - (ell+1)d).
4. Exact Airy asymptotics (mean shift, variance limit, tail constant T_c) and
   exact Krawtchouk saddle-point rate function I_tot(t; rho, alpha) up to m=6400
   (and m=12800 for Christoffel ratio).
5. Non-asymptotic Riccati upper bound on psi_{ell+1}(s)^2 for s >= j_0.
"""
import numpy as np
from scipy.linalg import eigh, eigh_tridiagonal
from scipy.special import gammaln
import mpmath as mp


def jacobi_matrix(m, ell, rho):
    d = (1.0 - 2.0 * rho) / np.sqrt(rho * (1.0 - rho))
    diag = np.arange(ell + 1, dtype=np.float64) * d
    j = np.arange(1, ell + 1, dtype=np.float64)
    off = np.sqrt(j * (m - j + 1.0))
    return d, diag, off


def eval_log_psi_ell1(m, ell, rho):
    """Evaluate log|psi_{ell+1}(s)| for s=0..m stably using rescaled recurrence."""
    d = (1.0 - 2.0 * rho) / np.sqrt(rho * (1.0 - rho))
    s = np.arange(m + 1, dtype=np.float64)
    x = (s - m * rho) / np.sqrt(rho * (1.0 - rho))
    log_psi0 = 0.5 * (
        gammaln(m + 1.0) - gammaln(s + 1.0) - gammaln(m - s + 1.0)
        + s * np.log(rho) + (m - s) * np.log(1.0 - rho)
    )
    prev = np.zeros(m + 1, dtype=np.float64)
    curr = np.ones(m + 1, dtype=np.float64)
    log_scale = log_psi0.copy()
    for k in range(ell + 1):
        a_k = np.sqrt(k * (m - k + 1.0)) if k > 0 else 0.0
        a_k1 = np.sqrt((k + 1.0) * (m - k))
        nxt = ((x - k * d) * curr - a_k * prev) / a_k1
        mx = np.maximum(np.abs(curr), np.abs(nxt))
        hi = mx > 1e50
        if np.any(hi):
            curr[hi] *= 1e-50
            nxt[hi] *= 1e-50
            log_scale[hi] += np.log(1e50)
        lo = (mx < 1e-50) & (mx > 0.0)
        if np.any(lo):
            curr[lo] *= 1e50
            nxt[lo] *= 1e50
            log_scale[lo] -= np.log(1e50)
        prev, curr = curr, nxt
    out = np.full(m + 1, -np.inf)
    nz = np.abs(curr) > 0.0
    out[nz] = np.log(np.abs(curr[nz])) + log_scale[nz]
    return out


def surrogate_stats(m, ell, rho):
    d, diag, off = jacobi_matrix(m, ell, rho)
    evals, evecs = eigh_tridiagonal(diag, off)
    lam = evals[-1]
    w = evecs[:, -1]
    if w[-1] < 0:
        w = -w
    s_max = m * rho + np.sqrt(rho * (1.0 - rho)) * lam
    a_ell1 = np.sqrt((ell + 1.0) * (m - ell))
    var_s = rho * (1.0 - rho) * (a_ell1 ** 2) * (w[-1] ** 2)
    s = np.arange(m + 1, dtype=np.float64)
    log_psi = eval_log_psi_ell1(m, ell, rho)
    log_prob = np.full(m + 1, -np.inf)
    diff = np.abs(s - s_max)
    ok = np.isfinite(log_psi) & (diff > 1e-9)
    log_prob[ok] = np.log(var_s) + 2.0 * log_psi[ok] - 2.0 * np.log(diff[ok])
    return s, s_max, lam, w, var_s, log_psi, log_prob


def rate_function_exact(t, rho, alpha):
    if t >= 1.0:
        # Exact identity: I_tot(1; rho, alpha) = D_KL(1 - alpha || rho)
        return (1.0 - alpha) * np.log((1.0 - alpha) / rho) + alpha * np.log(alpha / (1.0 - rho))
    q = (1.0 - rho) / rho
    h_a = -alpha * np.log(alpha) - (1.0 - alpha) * np.log(1.0 - alpha)
    A = q * (alpha - 1.0)
    B = t * q - (1.0 - t) - alpha * (q - 1.0)
    C = -alpha
    disc = B * B - 4.0 * A * C
    if disc <= 0.0:
        return 0.0
    roots = [(-B + np.sqrt(disc)) / (2.0 * A), (-B - np.sqrt(disc)) / (2.0 * A)]
    cands = [z for z in roots if 0.0 < z < 1.0]
    val = min(t * np.log(1.0 + q * z) + (1.0 - t) * np.log(1.0 - z) - alpha * np.log(z) for z in cands)
    log_Khat_sq = 2.0 * val - h_a - alpha * np.log(q)
    dkl = t * np.log(t / rho) + (1.0 - t) * np.log((1.0 - t) / (1.0 - rho))
    return dkl - log_Khat_sq


def riccati_constants(rho, alpha_p):
    assert rho <= 0.5 and alpha_p <= 0.5 and rho + alpha_p < 1.0
    t_plus = (np.sqrt(alpha_p * (1.0 - rho)) + np.sqrt(rho * (1.0 - alpha_p))) ** 2
    t_minus = (np.sqrt(alpha_p * (1.0 - rho)) - np.sqrt(rho * (1.0 - alpha_p))) ** 2
    shift = max(2.0, np.sqrt(rho * (1.0 - rho) / (alpha_p * (1.0 - alpha_p))))
    kappa = 2.0 * np.sqrt(alpha_p * (1.0 - alpha_p) * rho * (1.0 - rho)) / ((1.0 - rho - alpha_p) ** 2)
    x_max = kappa * (1.0 - t_plus)
    c_min = np.arccosh(1.0 + x_max) / np.sqrt(x_max)
    c1 = (4.0 / 3.0) * c_min * np.sqrt(kappa)
    return t_plus, t_minus, shift, kappa, c1


def main():
    a1 = -float(mp.airyaizero(1))
    print("=== 1. Direct monomial-basis verification vs Krawtchouk Jacobi matrix ===")
    for m, ell, rho in [(12, 3, 0.5), (15, 4, 0.4), (20, 5, 0.4545)]:
        s = np.arange(m + 1, dtype=np.float64)
        b = np.exp(
            gammaln(m + 1.0) - gammaln(s + 1.0) - gammaln(m - s + 1.0)
            + s * np.log(rho) + (m - s) * np.log(1.0 - rho)
        )
        # Orthonormalize monomials 1, s, ..., s^ell under b via Gram-Schmidt (QR)
        V = np.vstack([(s / m) ** k for k in range(ell + 1)]).T
        Q, _ = np.linalg.qr(V * np.sqrt(b)[:, None])
        # Maximizer of Q^T diag(s) Q:
        S_mat = Q.T @ (s[:, None] * Q)
        ev, ec = eigh(S_mat)
        amp_mono = Q @ ec[:, -1]
        prob_mono = amp_mono ** 2
        mu_mono = np.sum(s * prob_mono)
        var_mono = np.sum((s - mu_mono) ** 2 * prob_mono)
        # Compare with Christoffel-Darboux formula:
        _, s_max, lam, w, var_cd, _, log_prob_cd = surrogate_stats(m, ell, rho)
        prob_cd = np.exp(log_prob_cd)
        err_p = np.max(np.abs(prob_mono - prob_cd))
        # Check bordering inequality:
        _, diag1, off1 = jacobi_matrix(m, ell + 1, rho)
        lam1 = eigh_tridiagonal(diag1, off1, eigvals_only=True)[-1]
        d = (1.0 - 2.0 * rho) / np.sqrt(rho * (1.0 - rho))
        a_ell1_sq_wl_sq = ((ell + 1.0) * (m - ell)) * (w[-1] ** 2)
        rhs_border = (lam1 - lam) * (lam1 - (ell + 1.0) * d)
        print(f"  m={m:2d} ell={ell} rho={rho:.4f}: |mu_mono-s_max|={abs(mu_mono-s_max):.2e} "
              f"|var_mono-var_cd|={abs(var_mono-var_cd):.2e} max|p_mono-p_cd|={err_p:.2e} "
              f"border: {a_ell1_sq_wl_sq:.3f} <= {rhs_border:.3f}")

    print("\n=== 2. Balanced regime (rho=0.5, alpha=0.25) convergence table up to m=6400 ===")
    rho, alpha = 0.5, 0.25
    mu_inf = (np.sqrt(alpha * (1.0 - rho)) + np.sqrt(rho * (1.0 - alpha))) ** 2
    d_rho = (1.0 - 2.0 * rho) / np.sqrt(rho * (1.0 - rho))
    d_alpha = (1.0 - 2.0 * alpha) / np.sqrt(alpha * (1.0 - alpha))
    mu_shift_pred = a1 * np.sqrt(rho * (1.0 - rho)) * ((d_rho + d_alpha) ** (2.0 / 3.0)) * ((alpha * (1.0 - alpha)) ** (1.0 / 6.0))
    var_pred = rho * (1.0 - rho) * (1.0 - 2.0 * alpha) + (1.0 - 2.0 * rho) * np.sqrt(rho * (1.0 - rho) * alpha * (1.0 - alpha))
    gp = -d_rho + (1.0 - 2.0 * mu_inf) / np.sqrt(mu_inf * (1.0 - mu_inf))
    Ls_pred = (np.sqrt(mu_inf * (1.0 - mu_inf)) / abs(gp)) ** (1.0 / 3.0)
    Tc_pred = Ls_pred * (0.75 ** (2.0 / 3.0))
    I1_exact = rate_function_exact(1.0, rho, alpha)
    I97_exact = rate_function_exact(0.97, rho, alpha)
    print(f"  Analytic limits: mu_inf={mu_inf:.10f}, mu_shift*m^(2/3)->{mu_shift_pred:.6f}, "
          f"m*Var(S/m)->{var_pred:.6f}, Tc->{Tc_pred:.6f}, I(0.97)={I97_exact:.6f}, I(1)={I1_exact:.6f}")
    _, _, sh_b, kap_b, c1_b = riccati_constants(rho, alpha)
    print(f"  Riccati constants at (0.5, 0.25): shift={sh_b:.4f}, kappa={kap_b:.4f}, c1={c1_b:.4f}")
    print(f"  {'m':>5} {'ell':>4} {'norm':>9} {'mu':>9} {'shift*m2/3':>10} {'m*Var':>8} "
          f"{'T(m^-2)-mu':>10} {'Tc(m^-2)':>8} {'I(0.97)':>8} {'I(1.0)':>8} {'max_Ricc':>9}")
    for m in [40, 100, 200, 400, 800, 1600, 3200, 6400]:
        ell = m // 4
        s, s_max, lam, w, var_s, log_psi, log_prob = surrogate_stats(m, ell, rho)
        prob = np.exp(log_prob)
        cdf_ge = np.cumsum(prob[::-1])[::-1]
        mu = s_max / m
        idx2 = np.where(cdf_ge >= 1.0 / (m * m))[0]
        T2 = s[idx2[-1]] / m
        tc2 = (T2 - mu) * (m ** (2.0 / 3.0)) / (np.log(m * m) ** (2.0 / 3.0))
        i97 = -log_prob[int(round(0.97 * m))] / m
        i1 = -log_prob[m] / m
        # Verify exact non-asymptotic Riccati upper bound!
        ap = (ell + 1.0) / m
        tp, tm, shift, kappa, c1 = riccati_constants(rho, ap)
        j0 = int(np.ceil(m * tp + shift))
        # Exact upper bound: psi(s)^2 <= exp(-c1 * m * ((s - j0)/m)^(3/2)) for all s >= j0
        if j0 < m:
            js = np.arange(j0, m + 1, dtype=np.float64)
            log_ub = -c1 * m * (((js - j0) / m) ** 1.5)
            max_ricc = np.max(2.0 * log_psi[j0:] - log_ub)
        else:
            max_ricc = np.nan
        print(f"  {m:5d} {ell:4d} {prob.sum():9.6f} {mu:9.6f} {(mu_inf - mu)*m**(2/3):10.5f} "
              f"{var_s/m:8.5f} {T2 - mu:10.5f} {tc2:8.4f} {i97:8.5f} {i1:8.5f} {max_ricc:+9.3f}")

    print("\n=== 3. General (rho, alpha) regimes at m=1600 and m=6400 (with Riccati check) ===")
    for rho, alpha in [(0.5, 0.05), (0.5, 0.40), (0.3, 0.25), (0.4, 0.30), (0.6, 0.20)]:
        tp_inf = (np.sqrt(alpha * (1.0 - rho)) + np.sqrt(rho * (1.0 - alpha))) ** 2
        d_rho = (1.0 - 2.0 * rho) / np.sqrt(rho * (1.0 - rho))
        d_alpha = (1.0 - 2.0 * alpha) / np.sqrt(alpha * (1.0 - alpha))
        var_pred = rho * (1.0 - rho) * (1.0 - 2.0 * alpha) + (1.0 - 2.0 * rho) * np.sqrt(rho * (1.0 - rho) * alpha * (1.0 - alpha))
        gp = -d_rho + (1.0 - 2.0 * tp_inf) / np.sqrt(tp_inf * (1.0 - tp_inf))
        Ls_pred = (np.sqrt(tp_inf * (1.0 - tp_inf)) / abs(gp)) ** (1.0 / 3.0)
        Tc_pred = Ls_pred * (0.75 ** (2.0 / 3.0))
        I1_ex = rate_function_exact(1.0, rho, alpha)
        for m in [1600, 6400]:
            ell = int(round(alpha * m))
            s, s_max, lam, w, var_s, log_psi, log_prob = surrogate_stats(m, ell, rho)
            prob = np.exp(log_prob)
            cdf_ge = np.cumsum(prob[::-1])[::-1]
            mu = s_max / m
            T20 = s[np.where(cdf_ge >= 1e-20)[0][-1]] / m
            tc20 = (T20 - mu) * (m ** (2.0 / 3.0)) / (np.log(1e20) ** (2.0 / 3.0))
            ricc_str = "n/a(rho>.5)"
            if rho <= 0.5:
                ap = (ell + 1.0) / m
                tp, tm, shift, kappa, c1 = riccati_constants(rho, ap)
                j0 = int(np.ceil(m * tp + shift))
                if j0 < m:
                    js = np.arange(j0, m + 1, dtype=np.float64)
                    # Verify step-by-step induction monotonicity q_+(j+1) <= q_+(j) too!
                    b_all = np.sqrt(js * (m - js + 1.0))
                    g_all = (m * rho + (1.0 - 2.0 * rho) * js - (ell + 1.0)) / np.sqrt(rho * (1.0 - rho))
                    disc = g_all ** 2 - 4.0 * b_all ** 2
                    ok_ind = bool(np.all(disc >= 0.0))
                    if ok_ind:
                        q_all = 0.5 * (g_all - np.sqrt(disc))
                        ok_ind = bool(np.all(np.diff(q_all) <= 1e-12))
                    max_r = np.max(2.0 * log_psi[j0:] + c1 * m * (((js - j0) / m) ** 1.5))
                    ricc_str = f"ind={ok_ind},max={max_r:+.2f}"
            print(f"  rho={rho:.1f} a={alpha:.2f} m={m:4d}: mu={mu:.5f}({tp_inf:.5f}) "
                  f"m*Var={var_s/m:.5f}({var_pred:.5f}) Tc20={tc20:.4f}({Tc_pred:.4f}) "
                  f"I(1)={-log_prob[m]/m:.5f}({I1_ex:.5f}) {ricc_str}")

    print("\n=== 4. Christoffel ratio m * |P*(m)|^2 / sum_{j=0}^ell K_hat_j(m)^2 (rho=0.5, alpha=0.25) ===")
    pred_ch = 0.25 / (0.5 - np.sqrt(3.0) / 4.0) ** 2
    for m in [400, 1600, 6400, 12800]:
        ell = m // 4
        _, diag, off = jacobi_matrix(m, ell, 0.5)
        evals, evecs = eigh_tridiagonal(diag, off)
        lam = evals[-1]; w = evecs[:, -1]
        s_max = 0.5 * m + 0.5 * lam
        a_ell1 = np.sqrt((ell + 1.0) * (m - ell))
        var_s = 0.25 * (a_ell1 ** 2) * (w[-1] ** 2)
        ks = np.arange(ell + 2, dtype=np.float64)
        log_K2 = gammaln(m + 1.0) - gammaln(ks + 1.0) - gammaln(m - ks + 1.0)
        log_P2_m = np.log(var_s) + log_K2[ell + 1] - 2.0 * np.log(m - s_max)
        mx = np.max(log_K2[:ell + 1])
        log_ch = mx + np.log(np.sum(np.exp(log_K2[:ell + 1] - mx)))
        rat = np.exp(log_P2_m - log_ch)
        print(f"  m={m:5d} ell={ell:4d}: Ch_ub={rat:.6f}  m*Ch_ub={m*rat:.4f}  (limit={pred_ch:.4f})")

    print("\n=== 5. Verify exact shift-bound lemma (lambda_max(ell+1) - lambda_max(ell)) ===")
    for m in [400, 1600, 6400]:
        ell = m // 4
        d, diag0, off0 = jacobi_matrix(m, ell, 0.5)
        _, diag1, off1 = jacobi_matrix(m, ell + 1, 0.5)
        lam0 = eigh_tridiagonal(diag0, off0, eigvals_only=True)[-1]
        lam1 = eigh_tridiagonal(diag1, off1, eigvals_only=True)[-1]
        # Exact shift upper bound with k1 = ell // 2:
        k1 = ell // 2
        ev1 = eigh_tridiagonal(diag1, off1)[1][:, -1]
        p_low = np.sum(ev1[:k1 + 1] ** 2)
        tail_term = (m - 2.0 * k1) / (2.0 * np.sqrt(k1 * (m - k1)))
        print(f"  m={m:4d} ell={ell:4d}: lam1-lam0={lam1-lam0:.5f}  (2/sqrt(3)={2/np.sqrt(3):.5f})  "
              f"P(k<=ell/2)={p_low:.3e}  tail_slope_at_ell/2={tail_term:.4f}")


if __name__ == "__main__":
    main()
