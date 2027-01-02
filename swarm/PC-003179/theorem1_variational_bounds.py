#!/usr/bin/env python3
"""
Theorem 1: Exact Variational Merger-Accretion-GR-Mass-Loss Ceiling Bounds
for the Nanohertz Gravitational-Wave Background Anchored to a Local SMBH Census.

Proves and numerically verifies:
  1A. Accretion-timing monotonicity & post-merger accretion scaling (1 - f_post)^{5/3}.
  1B. Exact Bellman variational supremum B_inf(eps) over ALL arbitrary finite asymmetric
      binary merger trees with Barausse-Morozova-Rezzolla (2012, arXiv:1206.3803) NR
      gravitational-wave mass loss eps_GW(x, chi1, chi2), including symmetry-breaking
      away from equal-mass mergers (x < 0.5) for spinning-primary/non-spinning-secondary
      hierarchies, plus Monte Carlo stress-test over 600,000 random asymmetric trees per spin.
  1C. Single-remnant mass-budget-constrained Bellman DP B_DP(R; chi) as a function of
      the total progenitor-to-remnant mass ratio R = M_init / M_0 >= 1 (with achievable
      closed-form continuous fresh-leaf minor-merger lower-bound limit W_minor(R; chi),
      explicit suboptimality checks below R_sat, height-induction linear upper-bound
      initial slope verification, cubic grid clustering near R=1, Gauss-Seidel
      convergence to 1e-9, upper concave envelope B_hat_DP(R; chi), dense internal-
      accretion verification, and numerical spin-crossover budgets in R).
  1D. Population-level spin-coupled Soltan-PTA ceiling optimizing over arbitrary
      mass-dependent (and heterogeneous) allocations R(M, omega) >= 1 subject to the
      mass-averaged Novikov-Thorne thin-disk Soltan budget (via exact Legendre-Fenchel
      duality on the sampled concave envelope B_hat_DP(R; chi), giving machine-precision
      primal-dual agreement on the sampled Bellman curve and numerical DP estimates of
      the continuous ceilings), together with the uniform-R special case and exact
      global thin-disk spin wall chi_crit(rho_BH).
"""

import json
import math
import time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar

BASE_DIR = Path(__file__).resolve().parent


def r_isco_kerr(a):
    """Bardeen, Press & Teukolsky (1972) equatorial ISCO radius r_ISCO / (GM/c^2)."""
    a = np.asarray(a, dtype=float)
    z1 = 1.0 + np.cbrt(1.0 - a**2) * (np.cbrt(1.0 + a) + np.cbrt(1.0 - a))
    z2 = np.sqrt(3.0 * a**2 + z1**2)
    return 3.0 + z2 - np.sign(a) * np.sqrt((3.0 - z1) * (3.0 + z1 + 2.0 * z2))


def eps_isco_kerr(a):
    """Novikov-Thorne thin-disk radiative efficiency 1 - E_ISCO(a), BMR12 Eq. (16)."""
    r = r_isco_kerr(a)
    return 1.0 - np.sqrt(1.0 - 2.0 / (3.0 * r))


def eps_gw_bmr12(x, chi1, chi2, p0=0.04827, p1=0.01707):
    """
    Fractional GR mass-energy radiated in inspiral+merger+ringdown:
    Barausse, Morozova & Rezzolla (2012, ApJ 758, 63; arXiv:1206.3803), Eqs. (12), (16)-(18).
    x = m2 / (m1 + m2) in (0, 0.5], where m1 >= m2; chi1, chi2 are aligned spin projections.
    """
    x = np.asarray(x, dtype=float)
    nu = x * (1.0 - x)
    a_tilde = (1.0 - x)**2 * chi1 + x**2 * chi2
    e_isco = eps_isco_kerr(a_tilde)
    return e_isco * nu + 4.0 * nu**2 * (4.0 * p0 + 16.0 * p1 * a_tilde * (a_tilde + 1.0) - e_isco)


def G_functional(x, eps_vals, kappa=1.0):
    """Exact Bellman ratio G_{eps,kappa}(x) = 4 x (1-x) / [(1-eps)^{5/3} - kappa^{5/3}(x^{5/3}+(1-x)^{5/3})]."""
    denom = (1.0 - eps_vals)**(5.0 / 3.0) - (kappa**(5.0 / 3.0)) * (x**(5.0 / 3.0) + (1.0 - x)**(5.0 / 3.0))
    return 4.0 * x * (1.0 - x) / denom


def solve_unconstrained_ceiling(chi1, chi2, kappa=1.0, zero_gw_loss=False, nx=200_000):
    xs = np.linspace(1e-7, 0.5, nx)
    eps = np.zeros_like(xs) if zero_gw_loss else eps_gw_bmr12(xs, chi1, chi2)
    lam = (kappa**(5.0 / 3.0)) * (xs**(5.0 / 3.0) + (1.0 - xs)**(5.0 / 3.0)) / (1.0 - eps)**(5.0 / 3.0)
    assert np.all(lam < 1.0), "Spectral stability violated!"
    G = G_functional(xs, eps, kappa=kappa)
    imax = int(np.argmax(G))

    xs_dp = np.linspace(1e-4, 0.5, 4000)
    eps_dp = np.zeros_like(xs_dp) if zero_gw_loss else eps_gw_bmr12(xs_dp, chi1, chi2)
    pref_dp = (1.0 - eps_dp)**(-5.0 / 3.0)
    k_factor = (kappa**(5.0 / 3.0)) * (xs_dp**(5.0 / 3.0) + (1.0 - xs_dp)**(5.0 / 3.0))
    B_K = [0.0]
    x_opt_K = [None]
    for _ in range(1, 16):
        vals = pref_dp * (4.0 * xs_dp * (1.0 - xs_dp) + B_K[-1] * k_factor)
        j = int(np.argmax(vals))
        B_K.append(float(vals[j]))
        x_opt_K.append(float(xs_dp[j]))

    return {
        "chi1": chi1,
        "chi2": chi2,
        "kappa": kappa,
        "zero_gw_loss": zero_gw_loss,
        "eps_eq": float(0.0 if zero_gw_loss else eps_gw_bmr12(0.5, chi1, chi2)),
        "eps_1": float(0.0 if zero_gw_loss else eps_isco_kerr(chi1)),
        "G_zero_plus": float(G[0]),
        "G_equal_mass": float(G[-1]),
        "B_inf": float(G[imax]),
        "sqrt_B_inf": float(math.sqrt(G[imax])),
        "x_star": float(xs[imax]),
        "q_star": float(xs[imax] / (1.0 - xs[imax])),
        "B_K": B_K[1:],
        "x_opt_K": x_opt_K[1:],
    }


def stress_test_random_asymmetric_trees(chi1, chi2, B_inf_bound, n_trees=50_000, seed=42):
    """Monte Carlo verification of Theorem 1B across 600,000 random inhomogeneous asymmetric trees."""
    rng = np.random.default_rng(seed)
    max_W = 0.0
    violations = 0
    W = np.zeros(n_trees, dtype=float)
    for _ in range(12):
        W_left = W[rng.permutation(n_trees)]
        W_right = W[rng.permutation(n_trees)]
        u = rng.random(n_trees)
        x = np.where(u < 0.5, rng.uniform(1e-4, 0.5, n_trees),
                     np.where(u < 0.8, rng.uniform(0.25, 0.5, n_trees),
                              rng.uniform(0.45, 0.5, n_trees)))
        eps = eps_gw_bmr12(x, chi1, chi2)
        W_new = (1.0 - eps)**(-5.0 / 3.0) * (
            4.0 * x * (1.0 - x) + (x**(5.0 / 3.0)) * W_left + ((1.0 - x)**(5.0 / 3.0)) * W_right
        )
        keep = rng.random(n_trees) > 0.05
        W = np.where(keep, W_new, 0.0)
        cur_max = float(np.max(W))
        if cur_max > max_W:
            max_W = cur_max
        violations += int(np.sum(W > B_inf_bound * (1.0 + 1e-12)))
    return {"n_trees": n_trees * 12, "max_W_observed": max_W, "B_inf_bound": B_inf_bound, "violations": violations}


def W_minor_analytic(R, chi1):
    """
    Achievable closed-form lower-bound limit in the continuous fresh-leaf minor-merger
    (x -> 0+) regime:
      W_minor(R; chi1) = [12 / (5 (1 - eps_1))] * [1 - max(0, 1 - ((1 - eps_1)/eps_1)(R - 1))^{5/3}],
    where eps_1 = 1 - E_ISCO(chi1). Saturates at G_eps(0+) = 12 / (5 (1 - eps_1)) at
    R_sat = 1 + eps_1 / (1 - eps_1). Note: W_minor(R; chi) <= B(R; chi) for all R >= 1,
    but finite-x mergers strictly exceed W_minor below R_sat because W'_minor(R_sat^-) = 0.
    """
    e1 = float(eps_isco_kerr(chi1))
    u = np.maximum(0.0, 1.0 - ((1.0 - e1) / e1) * (np.asarray(R, dtype=float) - 1.0))
    return (12.0 / (5.0 * (1.0 - e1))) * (1.0 - u**(5.0 / 3.0))


def solve_budget_constrained_bellman(chi1, chi2, R_max=12.0, n_R=800, n_x=400, n_alpha=61, tol=1e-9, n_iter=300):
    """
    Numerical 1D Bellman DP for fixed progenitor-to-remnant mass ratio R = M_init / M_0 >= 1:
        B(1) = 0,
        B(R) = sup_{x in (0, 0.5], R1, R2 >= 1, x R1 + (1-x) R2 = (1 - eps(x)) R}
               (1 - eps(x))^{-5/3} [ 4 x (1-x) + x^{5/3} B(R1) + (1-x)^{5/3} B(R2) ].
    Uses cubic clustering R_grid = 1 + (R_max - 1) * u^3 for high resolution near R = 1
    while extending to R_max = 12.0, seeded with W_minor_analytic and solved via Gauss-Seidel.
    """
    u = np.linspace(0.0, 1.0, n_R)
    R_grid = 1.0 + (R_max - 1.0) * (u**3)
    x_grid = np.unique(np.concatenate([
        np.geomspace(1e-5, 0.05, n_x // 3),
        np.linspace(0.05, 0.5, n_x - n_x // 3),
    ]))
    eps_x = eps_gw_bmr12(x_grid, chi1, chi2)
    one_m_eps = 1.0 - eps_x
    pref_x = one_m_eps**(-5.0 / 3.0)
    w0_x = 4.0 * x_grid * (1.0 - x_grid)
    x53 = x_grid**(5.0 / 3.0)
    omx53 = (1.0 - x_grid)**(5.0 / 3.0)

    alphas = np.linspace(0.0, 1.0, n_alpha)
    B = W_minor_analytic(R_grid, chi1)
    x_best = np.zeros(n_R, dtype=float)

    max_diff = 1.0
    for it in range(n_iter):
        max_diff = 0.0
        for i in range(1, n_R):
            R = R_grid[i]
            R_eff = one_m_eps * R
            valid = R_eff >= 1.0
            if not np.any(valid):
                continue
            xv = x_grid[valid]
            deff_v = R_eff[valid] - 1.0
            a_mat = np.vstack([np.broadcast_to(alphas[:, None], (len(alphas), len(xv))), xv[None, :]])
            R1 = 1.0 + a_mat * deff_v[None, :] / xv[None, :]
            R2 = 1.0 + (1.0 - a_mat) * deff_v[None, :] / (1.0 - xv[None, :])
            in_bounds = (R1 <= R_max) & (R2 <= R_max)
            B1 = np.interp(np.minimum(R1, R_max), R_grid, B)
            B2 = np.interp(np.minimum(R2, R_max), R_grid, B)
            vals = pref_x[valid][None, :] * (w0_x[valid][None, :] + x53[valid][None, :] * B1 + omx53[valid][None, :] * B2)
            vals = np.where(in_bounds, vals, -1.0)
            best_flat = int(np.argmax(vals))
            _, jv = divmod(best_flat, len(xv))
            w_min = float(W_minor_analytic(R, chi1))
            cand = max(w_min, float(vals.ravel()[best_flat]))
            diff = abs(cand - B[i])
            if diff > max_diff:
                max_diff = diff
            B[i] = cand
            x_best[i] = float(xv[jv]) if float(vals.ravel()[best_flat]) >= w_min - 1e-12 else 0.0
        if max_diff < tol:
            break
    return R_grid, B, x_best, it + 1, max_diff


def upper_concave_envelope(R_grid, B_grid):
    """Upper concave envelope B_hat(R) of a monotone grid curve (R_grid, B_grid) via Andrew's chain."""
    hull_idx = []
    for i in range(len(R_grid)):
        while len(hull_idx) >= 2:
            i1, i2 = hull_idx[-2], hull_idx[-1]
            s1 = (B_grid[i2] - B_grid[i1]) / (R_grid[i2] - R_grid[i1])
            s2 = (B_grid[i] - B_grid[i2]) / (R_grid[i] - R_grid[i2])
            if s2 >= s1 - 1e-14:
                hull_idx.pop()
            else:
                break
        hull_idx.append(i)
    hull_idx = np.array(hull_idx, dtype=int)
    R_h = R_grid[hull_idx]
    B_h = B_grid[hull_idx]
    return R_h, B_h, np.interp(R_grid, R_h, B_h)


def optimize_population_soltan_ceiling(log10_M, phi_per_dex, R_bar_max, R_grid, B_grid, B_inf):
    """
    Theorem 1D population-level variational optimization over arbitrary mass-dependent
    (and heterogeneous) remnant allocations R(M, omega) >= 1 subject to the mass-averaged
    Soltan constraint:
        (1 / rho_BH) * int M * E[R(M, omega) | M] * phi(M) dlog10M <= R_bar_max.

    Solves the exact Legendre-Fenchel primal and raw un-hulled dual problems FOR THE
    GIVEN SAMPLED BELLMAN CURVE (R_grid, B_grid) on the given mass grid log10_M, and
    returns:
      - B_pop: exact primal optimum on the sampled Bellman curve (R_grid, B_grid) over
               [1, R_max] (a numerical DP estimate of the continuous Theorem 1D ceiling)
      - B_pop_dual: exact raw un-hulled Legendre-Fenchel dual on (R_grid, B_grid)
                    (agrees with B_pop to ~1e-15 on the sampled curve)
      - B_pop_sampled_tail_upper: exact dual upper bound on the sampled Bellman curve
                                  (R_grid, B_grid) extended by B_inf for R > R_max
                                  (bounds R > R_max tail truncation on the sampled curve
                                  only; does NOT bound continuous DP discretization error
                                  on [1, R_max]).
    """
    M = 10.0**log10_M
    dl = np.diff(log10_M)
    w_trap = np.zeros_like(log10_M)
    w_trap[0], w_trap[-1] = 0.5 * dl[0], 0.5 * dl[-1]
    w_trap[1:-1] = 0.5 * (dl[:-1] + dl[1:])
    w_mass = w_trap * phi_per_dex * M
    w_gw = w_trap * phi_per_dex * (M**(5.0 / 3.0))
    rho = float(np.sum(w_mass))
    I53 = float(np.sum(w_gw))

    if R_bar_max <= 1.0 + 1e-15:
        return {
            "B_pop": 0.0, "B_pop_dual": 0.0, "B_pop_sampled_tail_upper": 0.0,
            "duality_gap": 0.0, "sampled_tail_bracket_width": 0.0,
            "log10_M_thr": None, "frac_mass_active": 0.0, "frac_gw_active": 0.0,
            "R_max_used": 1.0, "mu": None, "R_mean_check": 1.0,
        }

    def _solve_curve(R_c, B_c):
        R_h, B_h, _ = upper_concave_envelope(R_c, B_c)
        slopes = np.diff(B_h) / np.diff(R_h)
        slope_max = float(slopes[0])
        slopes_asc = slopes[::-1]
        R_h_rev = R_h[::-1]
        B_h_rev = B_h[::-1]

        def eval_mu(mu):
            lam = mu * (M**(-2.0 / 3.0))
            idx_lo = np.searchsorted(slopes_asc, lam, side="right")
            idx_hi = np.searchsorted(slopes_asc, lam, side="left")
            R_lo, B_lo = R_h_rev[idx_lo], B_h_rev[idx_lo]
            R_hi, B_hi = R_h_rev[idx_hi], B_h_rev[idx_hi]
            r_lo = float(np.sum(w_mass * R_lo)) / rho
            r_hi = float(np.sum(w_mass * R_hi)) / rho
            b_lo = float(np.sum(w_gw * B_lo)) / I53
            b_hi = float(np.sum(w_gw * B_hi)) / I53
            B_star = B_lo - lam * (R_lo - 1.0)
            b_dual = (float(np.sum(w_gw * B_star)) + mu * (R_bar_max - 1.0) * rho) / I53
            return r_lo, r_hi, b_lo, b_hi, b_dual, R_lo, R_hi

        def eval_raw_dual(mu):
            lam = mu * (M**(-2.0 / 3.0))
            # Exact raw un-hulled conjugate over all sampled points (R_c, B_c)
            B_star_raw = np.max(B_c[None, :] - lam[:, None] * (R_c[None, :] - 1.0), axis=1)
            return (float(np.sum(w_gw * B_star_raw)) + mu * (R_bar_max - 1.0) * rho) / I53

        mu_hi = slope_max * (M[-1]**(2.0 / 3.0)) * 1.05
        l_hi = math.log(mu_hi)
        l_lo = l_hi - 50.0
        while eval_mu(math.exp(l_lo))[1] < R_bar_max and l_lo > -300.0:
            l_lo -= 30.0

        if eval_mu(math.exp(l_lo))[1] <= R_bar_max:
            mu_star = math.exp(l_lo)
            _, r_hi, _, b_hi, _, _, R_opt = eval_mu(mu_star)
            B_pop, R_avg = b_hi, r_hi
            b_dual = eval_raw_dual(mu_star)
        else:
            for _ in range(140):
                l_mid = 0.5 * (l_lo + l_hi)
                r_lo_m, r_hi_m, _, _, _, _, _ = eval_mu(math.exp(l_mid))
                if r_hi_m < R_bar_max:
                    l_hi = l_mid
                elif r_lo_m > R_bar_max:
                    l_lo = l_mid
                else:
                    l_lo = l_hi = l_mid
                    break
            mu_star = math.exp(0.5 * (l_lo + l_hi))
            r_a, _, b_a, _, _, R_a, _ = eval_mu(math.exp(l_hi))
            _, r_b, _, b_b, _, _, R_b = eval_mu(math.exp(l_lo))
            theta = float(np.clip((R_bar_max - r_a) / (r_b - r_a), 0.0, 1.0)) if r_b > r_a + 1e-15 else 0.0
            B_pop = (1.0 - theta) * b_a + theta * b_b
            R_avg = (1.0 - theta) * r_a + theta * r_b
            b_dual = min(eval_raw_dual(math.exp(l_hi)), eval_raw_dual(math.exp(l_lo)), eval_raw_dual(mu_star))
            R_opt = (1.0 - theta) * R_a + theta * R_b

        active = R_opt > 1.0 + 1e-12
        M_thr = (mu_star / slope_max)**1.5
        return (
            B_pop, b_dual, R_avg, mu_star,
            math.log10(M_thr), float(np.sum(w_mass[active])) / rho,
            float(np.sum(w_gw[active])) / I53, float(np.max(R_opt)),
        )

    B_pop, B_dual, R_avg, mu_star, lM_thr, fm, fgw, R_used = _solve_curve(R_grid, B_grid)
    # Exact R > R_max tail upper bound ON THE SAMPLED CURVE using Theorem 1B (B(R) <= B_inf)
    R_up = np.concatenate([R_grid, [R_grid[-1] + 1e-9]])
    B_up = np.concatenate([B_grid, [B_inf]])
    _, B_pop_sampled_tail_upper, _, _, _, _, _, _ = _solve_curve(R_up, B_up)
    return {
        "B_pop": float(B_pop),
        "B_pop_dual": float(B_dual),
        "B_pop_sampled_tail_upper": float(B_pop_sampled_tail_upper),
        "duality_gap": float(B_dual - B_pop),
        "sampled_tail_bracket_width": float(B_pop_sampled_tail_upper - B_pop),
        "log10_M_thr": float(lM_thr),
        "frac_mass_active": float(fm),
        "frac_gw_active": float(fgw),
        "R_max_used": float(R_used),
        "mu": float(mu_star),
        "R_mean_check": float(R_avg),
    }


# =============================================================================
# Outward-Rounded Interval-Arithmetic Dual Bellman Certifier
# Rigorously bounds continuous Bellman discretization error with zero lambda-
# or x-discretization gap and exact rational exponents (1/3, 2/3, 5/3 via cbrt).
# =============================================================================
def _iv_dn(x):
    """Conservative outward downward rounding in IEEE-754 float64 (8 ulps)."""
    x = np.asarray(x, dtype=np.float64)
    return x - 8.0 * np.spacing(np.maximum(np.abs(x), 1e-300))


def _iv_up(x):
    """Conservative outward upward rounding in IEEE-754 float64 (8 ulps)."""
    x = np.asarray(x, dtype=np.float64)
    return x + 8.0 * np.spacing(np.maximum(np.abs(x), 1e-300))


_FIVE_THIRDS_L = float(_iv_dn(5.0 / 3.0))
_TWO_THIRDS_L = float(_iv_dn(2.0 / 3.0))


def _iv_sqrt_L(x):
    return np.maximum(0.0, _iv_dn(np.sqrt(np.maximum(0.0, x))))


def _iv_sqrt_U(x):
    return _iv_up(np.sqrt(np.maximum(0.0, x)))


def _iv_cbrt_L(x):
    return np.maximum(0.0, _iv_dn(np.cbrt(np.maximum(0.0, x))))


def _iv_cbrt_U(x):
    return _iv_up(np.cbrt(np.maximum(0.0, x)))


def _iv_pow23_L(x):
    c = _iv_cbrt_L(x)
    return np.maximum(0.0, _iv_dn(c * c))


def _iv_pow23_U(x):
    c = _iv_cbrt_U(x)
    return _iv_up(c * c)


def _iv_pow53_L(x):
    return np.maximum(0.0, _iv_dn(np.maximum(0.0, x) * _iv_pow23_L(x)))


def _iv_pow53_U(x):
    return _iv_up(np.maximum(0.0, x) * _iv_pow23_U(x))


def _iv_mul(aL, aU, bL, bU):
    p1, p2, p3, p4 = aL * bL, aL * bU, aU * bL, aU * bU
    lo = np.minimum(np.minimum(p1, p2), np.minimum(p3, p4))
    hi = np.maximum(np.maximum(p1, p2), np.maximum(p3, p4))
    return _iv_dn(lo), _iv_up(hi)


def iv_r_and_eps_isco_point(a):
    """
    Outward-rounded interval enclosures [rL, rU], [eL, eU], [dpL, dpU] of exact
    Bardeen-Press-Teukolsky r_ISCO(a), eps_ISCO(a), and its exact positive strictly
    increasing derivative deps_ISCO/da = sqrt(3) / [r * (sqrt(3*r - 2) - 1)^2].
    """
    a = np.asarray(a, dtype=np.float64)
    a2L = np.maximum(0.0, _iv_dn(a * a))
    a2U = np.minimum(1.0, _iv_up(a * a))
    oma2L = np.maximum(0.0, _iv_dn(1.0 - a2U))
    oma2U = _iv_up(1.0 - a2L)
    c0L, c0U = _iv_cbrt_L(oma2L), _iv_cbrt_U(oma2U)
    pL, pU = _iv_cbrt_L(np.maximum(0.0, _iv_dn(1.0 + a))), _iv_cbrt_U(_iv_up(1.0 + a))
    mL, mU = _iv_cbrt_L(np.maximum(0.0, _iv_dn(1.0 - a))), _iv_cbrt_U(_iv_up(1.0 - a))
    sumL, sumU = _iv_dn(pL + mL), _iv_up(pU + mU)
    z1L = np.minimum(3.0, _iv_dn(1.0 + _iv_dn(c0L * sumL)))
    z1U = np.minimum(3.0, _iv_up(1.0 + _iv_up(c0U * sumU)))
    z2L = _iv_sqrt_L(_iv_dn(_iv_dn(3.0 * a2L) + _iv_dn(z1L * z1L)))
    z2U = _iv_sqrt_U(_iv_up(_iv_up(3.0 * a2U) + _iv_up(z1U * z1U)))
    t1L = np.maximum(0.0, _iv_dn(3.0 - z1U))
    t1U = np.maximum(0.0, _iv_up(3.0 - z1L))
    t2L = _iv_dn(3.0 + _iv_dn(z1L + _iv_dn(2.0 * z2L)))
    t2U = _iv_up(3.0 + _iv_up(z1U + _iv_up(2.0 * z2U)))
    radL, radU = _iv_sqrt_L(_iv_dn(t1L * t2L)), _iv_sqrt_U(_iv_up(t1U * t2U))
    rL = np.where(a > 0.0, _iv_dn(3.0 + _iv_dn(z2L - radU)), np.where(a < 0.0, _iv_dn(3.0 + _iv_dn(z2L + radL)), 6.0))
    rU = np.where(a > 0.0, _iv_up(3.0 + _iv_up(z2U - radL)), np.where(a < 0.0, _iv_up(3.0 + _iv_up(z2U + radU)), 6.0))
    eL = np.maximum(0.0, _iv_dn(1.0 - _iv_sqrt_U(_iv_up(1.0 - _iv_dn(2.0 / _iv_up(3.0 * rU))))))
    eU = _iv_up(1.0 - _iv_sqrt_L(np.maximum(0.0, _iv_dn(1.0 - _iv_up(2.0 / _iv_dn(3.0 * rL))))))
    s3L, s3U = _iv_sqrt_L(3.0), _iv_sqrt_U(3.0)
    b_lo = _iv_dn(_iv_sqrt_L(np.maximum(1.0, _iv_dn(_iv_dn(3.0 * rL) - 2.0))) - 1.0)
    b_hi = _iv_up(_iv_sqrt_U(_iv_up(_iv_up(3.0 * rU) - 2.0)) - 1.0)
    assert np.all(b_lo > 0.0), "ISCO derivative denominator not strictly positive"
    dpL = _iv_dn(s3L / _iv_up(rU * _iv_up(b_hi * b_hi)))
    dpU = _iv_up(s3U / _iv_dn(rL * _iv_dn(b_lo * b_lo)))
    return rL, rU, eL, eU, dpL, dpU


def iv_eps_isco_point(a):
    """Outward-rounded interval enclosure [eL, eU] of exact Bardeen-Press-Teukolsky eps_ISCO(a)."""
    _, _, eL, eU, _, _ = iv_r_and_eps_isco_point(a)
    return eL, eU


def iv_eps_gw_equal_spin(xL, xU, chi, p0=0.04827, p1=0.01707):
    """
    Outward-rounded interval enclosure of eps_GW(x, chi, chi) and eps_GW(x)/x on [xL, xU] subset [0, 0.5].
    Uses exact non-negative decomposition eps_GW = nu * [(1 - 4*nu)*eps_ISCO(a_tilde) + 4*nu*(4*p0 + 16*p1*a_tilde*(a_tilde+1))]
    and strict monotonicity of nu(x) on [0, 0.5] and eps_ISCO(a) on (-1, 1).
    """
    nuL = np.maximum(0.0, _iv_dn(xL * _iv_dn(1.0 - xL)))
    nuU = np.minimum(0.25, _iv_up(xU * _iv_up(1.0 - xU)))
    fL = _iv_dn(1.0 - _iv_up(2.0 * nuU))
    fU = np.minimum(1.0, _iv_up(1.0 - _iv_dn(2.0 * nuL)))
    if chi >= 0.0:
        aL, aU = _iv_dn(chi * fL), _iv_up(chi * fU)
    else:
        aL, aU = _iv_dn(chi * fU), _iv_up(chi * fL)
    eL, _ = iv_eps_isco_point(aL)
    _, eU = iv_eps_isco_point(aU)
    q1L, q1U = _iv_mul(aL, aL, _iv_dn(aL + 1.0), _iv_up(aL + 1.0))
    q2L, q2U = _iv_mul(aU, aU, _iv_dn(aU + 1.0), _iv_up(aU + 1.0))
    qL = np.where((aL <= -0.5) & (aU >= -0.5), -0.25, np.minimum(q1L, q2L))
    qU = np.maximum(q1U, q2U)
    c1L = np.maximum(0.0, _iv_dn(1.0 - _iv_up(4.0 * nuU)))
    c1U = _iv_up(1.0 - _iv_dn(4.0 * nuL))
    t1L, t1U = _iv_dn(c1L * eL), _iv_up(c1U * eU)
    p0L, p0U = float(_iv_dn(p0)), float(_iv_up(p0))
    p1L, p1U = float(_iv_dn(p1)), float(_iv_up(p1))
    polyL = _iv_dn(_iv_dn(4.0 * p0L) + _iv_dn(_iv_dn(16.0 * p1L) * qL))
    polyU = _iv_up(_iv_up(4.0 * p0U) + _iv_up(_iv_up(16.0 * p1U) * qU))
    assert np.all(polyL >= 0.0), f"Negative GW loss polynomial at chi={chi}"
    t2L = np.maximum(0.0, _iv_dn(_iv_dn(4.0 * nuL) * polyL))
    t2U = _iv_up(_iv_up(4.0 * nuU) * polyU)
    brL, brU = np.maximum(0.0, _iv_dn(t1L + t2L)), _iv_up(t1U + t2U)
    epsL, epsU = np.maximum(0.0, _iv_dn(nuL * brL)), _iv_up(nuU * brU)
    eoxL = np.maximum(0.0, _iv_dn(_iv_dn(1.0 - xU) * brL))
    eoxU = _iv_up(_iv_up(1.0 - xL) * brU)
    return epsL, epsU, eoxL, eoxU


def certify_wminor_optimality_range(chi, lam_c, n_x=6000, p0=0.04827, p1=0.01707):
    """
    Certifies via outward-rounded 1D interval arithmetic over x in (0, 0.5] that:
      1. delta(x) = (eps_GW(x; chi) - eps_1(chi)*x)/x^2 > 0 for all x in (0, 0.5],
         which also proves C(chi) = sup_x 4 x (1-x)^{1/3} / eps_GW(x) = 4 / eps_1(chi)
         and B(x) = ((1-eps)^{2/3}/(1-eps_1)) * (eps - eps_1*x) > 0 everywhere;
      2. eps_GW(x; chi) < x for all x in (0, 0.5];
      3. F(lam_c, x) = A(x) - lam_c*B(x) + x^{5/3}*W_minor^*(lam_c*((1-eps)/x)^{2/3}) <= 0
         for all continuous x in (0, 0.5].
    Because (1-x)^{5/3}*((1-eps)/(1-x))^{5/3} = (1-eps)^{5/3} cancels the lam^{5/2} term in
    W_minor^* identically and B(x) > 0 makes F(lam, x) monotonically non-increasing in lam,
    this proves (D W_minor^*)(lam) <= W_minor^*(lam) for ALL real lam >= lam_c with zero
    lambda- or x-discretization gap. By backward-causal height induction, this establishes
    exact optimality B(R; chi) = B_hat(R; chi) = W_minor(R; chi) for ALL R in [1, R_opt_cert]
    (including arbitrary internal accretion).
    """
    t0 = time.time()
    _, _, e1L, e1U, _, _ = iv_r_and_eps_isco_point(chi)
    e1L, e1U = float(e1L), float(e1U)
    ome1L, ome1U = float(_iv_dn(1.0 - e1U)), float(_iv_up(1.0 - e1L))
    lmaxU = float(_iv_up(4.0 / e1L))

    x_edges = np.unique(np.concatenate([
        [0.0], np.geomspace(1e-7, 0.05, n_x // 2), np.linspace(0.05, 0.5, n_x - n_x // 2),
    ]))
    xL, xU = x_edges[:-1], x_edges[1:]
    epsL, epsU, eoxL, eoxU = iv_eps_gw_equal_spin(xL, xU, chi, p0=p0, p1=p1)
    assert float(np.max(eoxU)) < 1.0, f"eps_GW/x >= 1 at chi={chi}"

    # Outward-rounded enclosure of delta(x) = (eps_GW(x) - eps_1*x)/x^2 via MVT on eps_ISCO
    nuL = np.maximum(0.0, _iv_dn(xL * _iv_dn(1.0 - xL)))
    nuU = np.minimum(0.25, _iv_up(xU * _iv_up(1.0 - xU)))
    fL = _iv_dn(1.0 - _iv_up(2.0 * nuU))
    fU = np.minimum(1.0, _iv_up(1.0 - _iv_dn(2.0 * nuL)))
    aL, aU = (_iv_dn(chi * fL), _iv_up(chi * fU)) if chi >= 0.0 else (_iv_dn(chi * fU), _iv_up(chi * fL))
    _, _, _, _, dp_min, _ = iv_r_and_eps_isco_point(np.minimum(aL, chi))
    _, _, _, _, _, dp_max = iv_r_and_eps_isco_point(np.maximum(aU, chi))
    omxL, omxU = _iv_dn(1.0 - xU), _iv_up(1.0 - xL)
    if chi >= 0.0:
        slopeL = _iv_dn(_iv_dn(-2.0 * chi) * _iv_up(omxU * dp_max))
        slopeU = _iv_up(_iv_up(-2.0 * chi) * _iv_dn(omxL * dp_min))
    else:
        slopeL = _iv_dn(_iv_dn(-2.0 * chi) * _iv_dn(omxL * dp_min))
        slopeU = _iv_up(_iv_up(-2.0 * chi) * _iv_up(omxU * dp_max))
    c1L = np.maximum(0.0, _iv_dn(1.0 - _iv_up(4.0 * nuU)))
    c1U = _iv_up(1.0 - _iv_dn(4.0 * nuL))
    term_d1L, term_d1U = _iv_mul(_iv_dn(omxL * c1L), _iv_up(omxU * c1U), slopeL, slopeU)
    omx2L, omx2U = _iv_dn(omxL * omxL), _iv_up(omxU * omxU)
    term_d2L = _iv_dn(-_iv_up(_iv_up(1.0 + _iv_up(4.0 * omx2U)) * e1U))
    term_d2U = _iv_up(-_iv_dn(_iv_dn(1.0 + _iv_dn(4.0 * omx2L)) * e1L))
    p0L, p0U = float(_iv_dn(p0)), float(_iv_up(p0))
    p1L, p1U = float(_iv_dn(p1)), float(_iv_up(p1))
    q1L, q1U = _iv_mul(aL, aL, _iv_dn(aL + 1.0), _iv_up(aL + 1.0))
    q2L, q2U = _iv_mul(aU, aU, _iv_dn(aU + 1.0), _iv_up(aU + 1.0))
    qL = np.where((aL <= -0.5) & (aU >= -0.5), -0.25, np.minimum(q1L, q2L))
    qU = np.maximum(q1U, q2U)
    polyL = _iv_dn(_iv_dn(4.0 * p0L) + _iv_dn(_iv_dn(16.0 * p1L) * qL))
    polyU = _iv_up(_iv_up(4.0 * p0U) + _iv_up(_iv_up(16.0 * p1U) * qU))
    term_d3L, term_d3U = _iv_mul(_iv_dn(4.0 * omx2L), _iv_up(4.0 * omx2U), polyL, polyU)
    deltaL = _iv_dn(_iv_dn(term_d1L + term_d2L) + term_d3L)
    deltaU = _iv_up(_iv_up(term_d1U + term_d2U) + term_d3U)
    min_delta = float(np.min(deltaL))
    assert min_delta > 0.0, f"deltaL <= 0 at chi={chi}: {min_delta}"

    # Form 1: exact divided-by-x^2 Taylor remainder bound where W_minor^*(lam_1) = 0
    omeL, omeU = _iv_dn(1.0 - epsU), _iv_up(1.0 - epsL)
    m1L = np.where(xU > 0.0, _iv_pow23_L(_iv_dn(omeL / np.maximum(xU, 1e-300))), np.inf)
    l1L = _iv_dn(lam_c * m1L)
    zero_w1 = (l1L >= lmaxU)
    coefL = _iv_dn(4.0 - _iv_up(lam_c * _iv_pow23_U(omeU)))
    coefU = _iv_up(4.0 - _iv_dn(lam_c * _iv_pow23_L(omeL)))
    _, cd_U = _iv_mul(coefL, coefU, deltaL, deltaU)
    t_del_U = np.where(cd_U >= 0.0, _iv_up(cd_U / ome1L), _iv_up(cd_U / ome1U))
    c43_U = float(_iv_up(_iv_up(4.0 / 3.0) / ome1L))
    c427_U = float(_iv_up(_iv_up(4.0 / 27.0) / ome1L))
    t_q_U = _iv_up(c43_U * _iv_up(1.0 - _iv_dn(eoxL * eoxL)))
    omx43L = _iv_dn(omxL * _iv_cbrt_L(omxL))
    t_rem_U = _iv_up(_iv_up(c427_U / omx43L) * xU)
    F_div_x2_U = np.where(zero_w1, _iv_up(_iv_up(_iv_up(t_del_U - 4.0) + t_q_U) + t_rem_U), np.inf)

    # Form 2: direct interval bound on F(lam_c, x) for finite x > 0
    x2L = _iv_dn(xL * xL)
    diff_eps_L = np.maximum(_iv_dn(epsL - _iv_up(e1U * xU)), _iv_dn(x2L * deltaL))
    B_L = np.maximum(0.0, _iv_dn(_iv_dn(_iv_pow23_L(omeL) / ome1U) * diff_eps_L))
    diff53_L = np.maximum(0.0, _iv_dn(_iv_pow53_L(omeL) - _iv_pow53_U(omxU)))
    c12_5_L = float(_iv_dn(12.0 / 5.0))
    c12_5_U = float(_iv_up(12.0 / 5.0))
    c8_5_U = float(_iv_up(8.0 / 5.0))
    A_U = _iv_up(_iv_up(4.0 * _iv_up(xU * _iv_up(1.0 - xU))) - _iv_dn(_iv_dn(c12_5_L / ome1U) * diff53_L))
    t1_U = np.minimum(1.0, _iv_up(_iv_up(e1U * l1L) / 4.0))
    t1_52_U = _iv_up(_iv_up(t1_U * t1_U) * _iv_sqrt_U(t1_U))
    w1_raw_U = _iv_up(_iv_up(_iv_up(c12_5_U - _iv_dn(e1L * l1L)) + _iv_up(c8_5_U * t1_52_U)) / ome1L)
    w1_U = np.where(zero_w1, 0.0, np.maximum(0.0, w1_raw_U))
    F_dir_U = _iv_up(_iv_up(A_U - _iv_dn(lam_c * B_L)) + _iv_up(_iv_pow53_U(xU) * w1_U))

    max_res = float(np.max(np.minimum(F_div_x2_U, F_dir_U)))
    assert max_res <= 0.0, f"W_minor optimality certificate failed at chi={chi}, lam_c={lam_c}: {max_res}"

    t_c_U = float(_iv_up(_iv_up(e1U * lam_c) / 4.0))
    u_c_U = float(_iv_up(t_c_U * _iv_sqrt_U(t_c_U)))
    R_opt_cert = float(_iv_dn(1.0 + _iv_dn(_iv_dn(e1L / ome1U) * _iv_dn(1.0 - u_c_U))))
    e1_pt = float(eps_isco_kerr(chi))
    R_sat = 1.0 + e1_pt / (1.0 - e1_pt)
    return {
        "chi": float(chi), "lam_c_cert": float(lam_c),
        "R_opt_cert": R_opt_cert, "R_sat": R_sat,
        "frac_of_Rsat_minus_1": float((R_opt_cert - 1.0) / (R_sat - 1.0)),
        "min_delta_cert": min_delta, "max_res_cert": max_res,
        "n_x": n_x, "time_s": time.time() - t0,
    }


def certify_dual_bellman_continuous(chi, n_lam=1400):
    """
    Constructs and independently certifies a Hybrid Exact-W_minor^* + Piecewise-Linear
    convex, non-increasing Dual Bellman super-solution Phi_bar(lam; chi) >= B^*(lam; chi)
    for ALL continuous lam >= 0 and ALL finite trees (dry or with arbitrary internal accretion).

    Hybrid architecture (zero lambda- or x-discretization gap):
      1. First certifies exact optimality of W_minor^*(lam) on [lam_c, infinity) via
         certify_wminor_optimality_range(chi, lam_c) — eliminating ALL piecewise-linear chord
         inflation across ~85-95% of the lambda domain and proving C(chi) = 4/eps_1(chi)
         and max_x eps_GW(x)/x < 1 analytically;
      2. Concentrates all n_lam breakpoints inside [0, lam_c] ONLY, with dual-clustered x
         subintervals refined near both x = 0 and x = 0.5, grafting linearly onto exact
         W_minor^*(lam_c) with outward-rounded global convexity across lam_c
         (s_{N-2}^up <= (W_minor^*)'(lam_c^+)^dn <= 0);
      3. Certifies Phi_bar(0) >= B_inf_cert and (D Phi_bar)(lam_i) <= Phi_bar(lam_i) at every
         breakpoint lam_i in (0, lam_c) via outward-rounded interval arithmetic (exact rational
         cbrt/sqrt powers, 8-ulp rounding). By convexity of D[Phi_bar] and linearity of Phi_bar
         on each [lam_i, lam_{i+1}], this proves (D Phi_bar)(lam) <= Phi_bar(lam) for EVERY
         real lam >= 0.
    """
    t0 = time.time()
    # Locate dual minor-to-major tangent chord slope lam_opt and certify W_minor^* on [lam_c, inf)
    e1_pt = float(eps_isco_kerr(chi))
    lmax_pt = 4.0 / e1_pt
    xs_d = np.unique(np.concatenate([np.geomspace(1e-6, 0.05, 300), np.linspace(0.05, 0.5, 300)]))
    eps_d = eps_gw_bmr12(xs_d, chi, chi)
    ome_d = 1.0 - eps_d
    pref_d = ome_d**(-5.0 / 3.0)
    w0_d = 4.0 * xs_d * (1.0 - xs_d)
    clam_d = (ome_d**(2.0 / 3.0)) * eps_d
    x53_d, omx53_d = xs_d**(5.0 / 3.0), (1.0 - xs_d)**(5.0 / 3.0)
    m1_d, m2_d = (ome_d / xs_d)**(2.0 / 3.0), (ome_d / (1.0 - xs_d))**(2.0 / 3.0)

    def _wm_pt(lv):
        la = np.asarray(lv, dtype=float)
        t = np.minimum(1.0, e1_pt * la / 4.0)
        return np.where(la < lmax_pt, (1.0 / (1.0 - e1_pt)) * (2.4 - e1_pt * la + 1.6 * (t**2.5)), 0.0)

    l_scan = np.linspace(0.5, 10.0, 300)
    pos = np.where([
        float(np.max(pref_d * (w0_d - lv * clam_d + x53_d * _wm_pt(lv * m1_d) + omx53_d * _wm_pt(lv * m2_d))) - _wm_pt(lv)) > 1e-13
        for lv in l_scan
    ])[0]
    llo, lhi = l_scan[pos[-1]], l_scan[pos[-1] + 1]
    for _ in range(30):
        lm = 0.5 * (llo + lhi)
        if float(np.max(pref_d * (w0_d - lm * clam_d + x53_d * _wm_pt(lm * m1_d) + omx53_d * _wm_pt(lm * m2_d))) - _wm_pt(lm)) > 0.0:
            llo = lm
        else:
            lhi = lm
    wcert = None
    for eps_add in [1e-3, 5e-3, 1e-2, 5e-2, 0.1]:
        try:
            wcert = certify_wminor_optimality_range(chi, float(lhi) + eps_add, n_x=6000)
            break
        except AssertionError:
            continue
    assert wcert is not None, f"W_minor tail certification failed at chi={chi}"
    lam_c = wcert["lam_c_cert"]

    _, _, e1L, e1U, _, _ = iv_r_and_eps_isco_point(chi)
    e1L, e1U = float(e1L), float(e1U)
    ome1L, ome1U = float(_iv_dn(1.0 - e1U)), float(_iv_up(1.0 - e1L))
    lmaxU, lmaxL = float(_iv_up(4.0 / e1L)), float(_iv_dn(4.0 / e1U))
    c12_5_U, c8_5_U = float(_iv_up(12.0 / 5.0)), float(_iv_up(8.0 / 5.0))
    c12_5_L, c8_5_L = float(_iv_dn(12.0 / 5.0)), float(_iv_dn(8.0 / 5.0))

    def eval_wm_star_U(l_arr):
        l_arr = np.asarray(l_arr, dtype=np.float64)
        tU = np.minimum(1.0, _iv_up(_iv_up(e1U * l_arr) / 4.0))
        t52U = _iv_up(_iv_up(tU * tU) * _iv_sqrt_U(tU))
        raw = _iv_up(_iv_up(_iv_up(c12_5_U - _iv_dn(e1L * l_arr)) + _iv_up(c8_5_U * t52U)) / ome1L)
        return np.where(l_arr >= lmaxU, 0.0, np.maximum(0.0, raw))

    def eval_wm_star_L(l_arr):
        l_arr = np.asarray(l_arr, dtype=np.float64)
        tL = np.minimum(1.0, _iv_dn(_iv_dn(e1L * l_arr) / 4.0))
        t52L = _iv_dn(_iv_dn(tL * tL) * _iv_sqrt_L(tL))
        raw = _iv_dn(_iv_dn(_iv_dn(c12_5_L - _iv_up(e1U * l_arr)) + _iv_dn(c8_5_L * t52L)) / ome1U)
        return np.where(l_arr >= lmaxL, 0.0, np.maximum(0.0, raw))

    # Certify max_eox_cert < 1 and tight B_inf_cert with dual-clustered grid
    x_cert_edges = np.unique(np.concatenate([
        [0.0], np.geomspace(1e-8, 0.05, 1500), np.linspace(0.05, 0.45, 1500), np.linspace(0.45, 0.5, 3000),
    ]))
    xLc, xUc = x_cert_edges[:-1], x_cert_edges[1:]
    epsLc, epsUc, eoxLc, eoxUc = iv_eps_gw_equal_spin(xLc, xUc, chi)
    max_eox_cert = float(np.max(eoxUc))
    assert max_eox_cert < 1.0, f"eps_GW/x >= 1 at chi={chi}"
    C_cert = lmaxU  # Already proven exact via certify_wminor_optimality_range (delta > 0)
    h_Uc = _iv_up(_iv_pow53_U(xLc) + _iv_pow53_U(_iv_up(1.0 - xLc)))
    denom_std_L = _iv_dn(_iv_pow53_L(_iv_dn(1.0 - epsUc)) - h_Uc)
    G_std_U = np.where(denom_std_L > 0, _iv_up(_iv_up(4.0 * _iv_up(xUc * _iv_up(1.0 - xUc))) / denom_std_L), np.inf)
    denom_ox_L = _iv_dn(_iv_dn(_iv_dn(_FIVE_THIRDS_L * _iv_pow23_L(_iv_dn(1.0 - xUc))) * _iv_dn(1.0 - eoxUc)) - _iv_pow23_U(xUc))
    G_ox_U = np.where(denom_ox_L > 0, _iv_up(_iv_up(4.0 * _iv_up(1.0 - xLc)) / denom_ox_L), np.inf)
    G_U = np.minimum(G_std_U, G_ox_U)
    assert np.all(np.isfinite(G_U))
    B_inf_cert = float(np.max(G_U))

    # Breakpoints concentrated strictly on [0, lam_c]
    u = np.linspace(0.0, 1.0, n_lam)
    lam_grid = lam_c * (0.25 * u + 0.75 * (u**1.5))
    lam_grid[0], lam_grid[-1] = 0.0, lam_c

    # Uniformly fine x-partition on [0.05, 0.5] plus log-clustered small-x tail
    x_edges = np.unique(np.concatenate([
        np.geomspace(1e-7, 0.05, 500),
        np.linspace(0.05, 0.5, 3400),
    ]))
    n_x = len(x_edges) - 1
    xL, xU = x_edges[:-1], x_edges[1:]
    epsL, epsU, eoxL, eoxU = iv_eps_gw_equal_spin(xL, xU, chi)
    omeL, omeU = _iv_dn(1.0 - epsU), _iv_up(1.0 - epsL)
    ome23L, ome53L = _iv_pow23_L(omeL), _iv_pow53_L(omeL)
    x53L, x53U = _iv_pow53_L(xL), _iv_pow53_U(xU)
    x23U = _iv_pow23_U(xU)
    omx53L, omx53U = _iv_pow53_L(_iv_dn(1.0 - xU)), _iv_pow53_U(_iv_up(1.0 - xL))
    hU = _iv_up(_iv_pow53_U(xL) + _iv_pow53_U(_iv_up(1.0 - xL)))
    hL = _iv_dn(_iv_pow53_L(xU) + _iv_pow53_L(_iv_dn(1.0 - xU)))
    gap_h_L = np.maximum(
        _iv_dn(ome53L - hU),
        _iv_dn(_iv_dn(_iv_dn(_FIVE_THIRDS_L * _iv_pow23_L(_iv_dn(1.0 - xU))) * _iv_dn(xL * _iv_dn(1.0 - eoxU))) - x53U),
    )
    use_h = gap_h_L > 0.0
    diff53_ox_L = _iv_dn(_iv_dn(_FIVE_THIRDS_L * _iv_pow23_L(_iv_dn(1.0 - xU))) * _iv_dn(1.0 - eoxU))
    c_l2_ox_L = _iv_dn(_iv_dn(_TWO_THIRDS_L * _iv_dn(1.0 - xU)) * _iv_dn(1.0 - eoxU))
    m1L = _iv_pow23_L(_iv_dn(omeL / xU))
    ratio2_L = np.maximum(_iv_dn(omeL / _iv_up(1.0 - xL)), _iv_dn(1.0 + _iv_dn(_iv_dn(xL * _iv_dn(1.0 - eoxU)) / _iv_up(1.0 - xL))))
    m2L = _iv_pow23_L(ratio2_L)
    m2U = _iv_pow23_U(_iv_up(omeU / _iv_dn(1.0 - xU)))

    eps0L, eps0U, eox0L, eox0U = iv_eps_gw_equal_spin(np.zeros_like(x_edges), x_edges, chi)
    m2_0_U = _iv_pow23_U(_iv_up(_iv_up(1.0 - eps0L) / _iv_dn(1.0 - x_edges)))
    m1_0_L = _iv_pow23_L(_iv_dn(_iv_dn(1.0 - eps0U) / np.maximum(x_edges, 1e-300)))

    def eval_hybrid_U(l_arr, Phi_arr, k_min):
        l_arr = np.asarray(l_arr, dtype=np.float64)
        assert np.all(l_arr >= lam_grid[k_min]), "Out-of-range lambda query in eval_hybrid_U"
        in_tail = l_arr >= lam_c
        l_pl = np.minimum(l_arr, lam_c)
        idx = np.clip(np.searchsorted(lam_grid, l_pl, side="right") - 1, k_min, n_lam - 2)
        la, lb = lam_grid[idx], lam_grid[idx + 1]
        pa, pb = Phi_arr[idx], Phi_arr[idx + 1]
        tL = np.clip(_iv_dn(_iv_dn(l_pl - la) / _iv_up(lb - la)), 0.0, 1.0)
        val_pl = _iv_up(_iv_up(_iv_up(1.0 - tL) * pa) + _iv_up(tL * pb))
        return np.where(in_tail, eval_wm_star_U(l_arr), val_pl)

    # Exact graft at lam_c: Phi_bar(lam_c) = W_minor^*(lam_c) in [Phi_c_L, Phi_c_U],
    # with right derivative (W_minor^*)'(lam_c^+) >= s_right_dn.
    Phi_c_U = float(eval_wm_star_U(lam_c))
    Phi_c_L = float(eval_wm_star_L(lam_c))
    t_c_L = float(_iv_dn(_iv_dn(e1L * lam_c) / 4.0))
    u_c_L = float(_iv_dn(t_c_L * _iv_sqrt_L(t_c_L)))
    s_right_dn = float(_iv_dn(-_iv_up(_iv_up(e1U / ome1L) * _iv_up(1.0 - u_c_L))))

    Phi = np.zeros(n_lam, dtype=np.float64)
    Phi[-1] = Phi_c_U
    s_next = s_right_dn
    for i in range(n_lam - 2, 0, -1):
        lam, lam_next = lam_grid[i], lam_grid[i + 1]
        dlam = lam_next - lam
        ok0 = (_iv_up(lam * m2_0_U) <= lam_next) & (x_edges <= 5e-5)
        j0 = int(np.where(ok0)[0][-1]) if np.any(ok0) else 0
        x0 = x_edges[j0]
        assert _iv_up(lam * m2_0_U[j0]) <= lam_next

        l1_0 = _iv_dn(lam * m1_0_L[j0])
        phi_l1_0 = float(eval_hybrid_U(np.array([l1_0]), Phi, i + 1)[0]) if l1_0 >= lam_next else B_inf_cert
        cA_L = _iv_dn(_iv_dn(_FIVE_THIRDS_L * _iv_pow23_L(_iv_dn(1.0 - x0))) * _iv_dn(1.0 - eox0U[j0]))
        cB_L = _iv_dn(_iv_dn(_iv_dn(_TWO_THIRDS_L * _iv_dn(1.0 - x0)) * _iv_dn(1.0 - eox0U[j0])) * _iv_dn(lam / _iv_up(dlam)))
        rhs_small = _iv_up(_iv_up(4.0 - _iv_dn(lam * _iv_dn(_iv_pow23_L(_iv_dn(1.0 - eps0U[j0])) * eox0L[j0])))
                           + _iv_up(_iv_pow23_U(x0) * phi_l1_0)
                           + _iv_up(cB_L * Phi[i + 1]))
        phi_req_small = float(_iv_up(rhs_small / _iv_dn(cA_L + cB_L))) if rhs_small > 0 else 0.0

        sl = slice(j0, len(xL))
        gU = _iv_up(_iv_up(4.0 * _iv_up(1.0 - xL[sl])) - _iv_dn(lam * _iv_dn(ome23L[sl] * eoxL[sl])))
        dir_fact = np.where(gU >= 0.0, _iv_up(xU[sl] * gU), _iv_up(xL[sl] * gU))
        dir_std = _iv_up(_iv_up(4.0 * _iv_up(xU[sl] * _iv_up(1.0 - xU[sl]))) - _iv_dn(lam * _iv_dn(ome23L[sl] * epsL[sl])))
        directU = np.minimum(dir_fact, dir_std)

        l1L, l2L, l2U = _iv_dn(lam * m1L[sl]), _iv_dn(lam * m2L[sl]), _iv_up(lam * m2U[sl])
        in1, in2 = l1L < lam_next, l2L < lam_next
        p1U = np.where(in1, 0.0, eval_hybrid_U(np.maximum(l1L, lam_next), Phi, i + 1))
        p2U = np.where(in2, 0.0, eval_hybrid_U(np.maximum(l2L, lam_next), Phi, i + 1))
        t1L = np.where(in1, np.clip(_iv_dn(_iv_dn(l1L - lam) / _iv_up(dlam)), 0.0, 1.0), 1.0)
        t2L = np.where(in2, np.clip(_iv_dn(_iv_dn(l2L - lam) / _iv_up(dlam)), 0.0, 1.0), 1.0)

        in2_U = l2U <= lam_next
        p2_at_l2U = np.where(in2_U, Phi[i + 1], eval_hybrid_U(np.maximum(l2U, lam_next), Phi, i + 1))
        dt2_U = np.where(in2_U, _iv_up(dlam), _iv_up(l2U - lam))
        c_sec_L = _iv_dn(c_l2_ox_L[sl] * _iv_dn(lam / dt2_U))
        lhs_C = _iv_dn(_iv_dn(diff53_ox_L[sl] + c_sec_L) - _iv_up(x23U[sl] * np.where(in1, _iv_up(1.0 - t1L), 0.0)))
        rhs_C = _iv_up(_iv_up(gU + _iv_up(x23U[sl] * np.where(in1, _iv_up(t1L * Phi[i + 1]), p1U)))
                       + _iv_up(c_sec_L * p2_at_l2U))
        req_C = np.where(lhs_C > 0.0, _iv_up(rhs_C / lhs_C), np.inf)

        # Tight h(x)-preserving Form B: for d1 >= d2 >= 0 (p1U <= p2U),
        # x^{5/3} d1 + (1-x)^{5/3} d2 = h(x) d2 + x^{5/3}(d1 - d2) >= hL d2 + x53L (d1 - d2)
        p1_eff = np.where(in1, Phi[i + 1], p1U)
        p2_eff = np.where(in2, Phi[i + 1], p2U)
        use_h_pair = (~in1) & (~in2) & (p1U <= p2U)
        w1L = np.where(in1, _iv_dn(x53L[sl] * t1L), x53L[sl])
        w2L = np.where(use_h_pair, np.maximum(omx53L[sl], _iv_dn(hL[sl] - x53L[sl])),
                       np.where(in2, _iv_dn(omx53L[sl] * t2L), omx53L[sl]))
        lhs_B = _iv_dn(gap_h_L[sl] + _iv_dn(w1L + w2L))
        rhs_B = _iv_up(directU + _iv_up(_iv_up(w1L * p1_eff) + _iv_up(w2L * p2_eff)))
        req_B = np.where(use_h[sl] & (lhs_B > 0.0), _iv_up(rhs_B / lhs_B), np.inf)

        phi_req_iv = float(np.max(np.minimum(req_C, req_B)))
        phi_req_conv = float(_iv_up(Phi[i + 1] - _iv_dn(s_next * dlam)))
        Phi[i] = max(0.0, Phi[i + 1], phi_req_small, phi_req_iv, phi_req_conv) + 1e-11
        phi_right_L = Phi_c_L if i == n_lam - 2 else Phi[i + 1]
        s_next = float(_iv_dn(_iv_dn(phi_right_L - Phi[i]) / _iv_dn(dlam)))

    dlam0 = lam_grid[1] - lam_grid[0]
    Phi[0] = max(B_inf_cert, float(_iv_up(Phi[1] - _iv_dn(s_next * dlam0)))) + 1e-10

    # Independent a-posteriori verification of all super-solution & global convexity axioms
    dlam_all = np.diff(lam_grid)
    dPhi_up = np.diff(Phi)
    Phi_dn_end = Phi.copy()
    Phi_dn_end[-1] = Phi_c_L
    dPhi_dn = np.diff(Phi_dn_end)
    s_up = _iv_up(_iv_up(dPhi_up) / _iv_up(dlam_all))
    s_dn = _iv_dn(_iv_dn(dPhi_dn) / _iv_dn(dlam_all))
    assert np.all(Phi >= 0.0) and np.all(dPhi_up <= 0.0) and Phi[-2] >= Phi[-1]
    assert np.all(s_up <= 0.0) and np.all(s_up[:-1] <= s_dn[1:]) and s_up[-1] <= s_right_dn
    assert Phi[0] >= B_inf_cert
    max_small_res, max_iv_res = -1e9, -1e9
    for i in range(1, n_lam - 1):
        lam, lam_next = lam_grid[i], lam_grid[i + 1]
        dlam = lam_next - lam
        ok0 = (_iv_up(lam * m2_0_U) <= lam_next) & (x_edges <= 5e-5)
        j0 = int(np.where(ok0)[0][-1]) if np.any(ok0) else 0
        x0 = x_edges[j0]
        assert _iv_up(lam * m2_0_U[j0]) <= lam_next
        l1_0 = _iv_dn(lam * m1_0_L[j0])
        phi_l1_0 = float(eval_hybrid_U(np.array([l1_0]), Phi, 0)[0])
        cA_L = _iv_dn(_iv_dn(_FIVE_THIRDS_L * _iv_pow23_L(_iv_dn(1.0 - x0))) * _iv_dn(1.0 - eox0U[j0]))
        cB_L = _iv_dn(_iv_dn(_iv_dn(_TWO_THIRDS_L * _iv_dn(1.0 - x0)) * _iv_dn(1.0 - eox0U[j0])) * lam)
        t_sm0 = _iv_up(4.0 - _iv_dn(lam * _iv_dn(_iv_pow23_L(_iv_dn(1.0 - eps0U[j0])) * eox0L[j0])))
        t_sm1 = _iv_up(t_sm0 + _iv_up(_iv_pow23_U(x0) * phi_l1_0))
        t_sm2 = _iv_up(t_sm1 - _iv_dn(cA_L * Phi[i]))
        res_small = float(_iv_up(t_sm2 + _iv_up(cB_L * s_up[i])))
        max_small_res = max(max_small_res, res_small)
        assert res_small <= 0.0, f"Small-x certificate failed at chi={chi}, i={i}: {res_small}"

        sl = slice(j0, len(xL))
        gU = _iv_up(_iv_up(4.0 * _iv_up(1.0 - xL[sl])) - _iv_dn(lam * _iv_dn(ome23L[sl] * eoxL[sl])))
        dir_fact = np.where(gU >= 0.0, _iv_up(xU[sl] * gU), _iv_up(xL[sl] * gU))
        dir_std = _iv_up(_iv_up(4.0 * _iv_up(xU[sl] * _iv_up(1.0 - xU[sl]))) - _iv_dn(lam * _iv_dn(ome23L[sl] * epsL[sl])))
        directU = np.minimum(dir_fact, dir_std)
        l1L, l2L, l2U = _iv_dn(lam * m1L[sl]), _iv_dn(lam * m2L[sl]), _iv_up(lam * m2U[sl])
        p1U, p2U = eval_hybrid_U(l1L, Phi, 0), eval_hybrid_U(l2L, Phi, 0)
        in2_U = l2U <= lam_next
        p2_at_l2U = np.where(in2_U, Phi[i + 1], eval_hybrid_U(l2U, Phi, 0))
        dt2_U = np.where(in2_U, _iv_up(dlam), _iv_up(l2U - lam))
        c_sec_L = _iv_dn(c_l2_ox_L[sl] * _iv_dn(lam / dt2_U))
        d_sec_L = _iv_dn(Phi[i] - p2_at_l2U)
        term_sec_U = np.where(d_sec_L >= 0.0, -_iv_dn(c_sec_L * d_sec_L), np.inf)
        Del_C_ox = _iv_up(_iv_up(gU + _iv_up(x23U[sl] * p1U)) + _iv_up(term_sec_U - _iv_dn(diff53_ox_L[sl] * Phi[i])))
        d1_L, d2_L = _iv_dn(Phi[i] - p1U), _iv_dn(Phi[i] - p2U)
        term1U = np.where(d1_L >= 0.0, -_iv_dn(x53L[sl] * d1_L), _iv_up(x53U[sl] * _iv_up(p1U - Phi[i])))
        term2U = np.where(d2_L >= 0.0, -_iv_dn(omx53L[sl] * d2_L), _iv_up(omx53U[sl] * _iv_up(p2U - Phi[i])))
        sum12_std = _iv_up(term1U + term2U)
        dd_L = _iv_dn(d1_L - d2_L)
        sum12_h = np.where((d2_L >= 0.0) & (dd_L >= 0.0), -_iv_dn(_iv_dn(hL[sl] * d2_L) + _iv_dn(x53L[sl] * dd_L)), np.inf)
        sum12_U = np.minimum(sum12_std, sum12_h)
        Del_B = np.where(use_h[sl], _iv_up(_iv_up(directU + sum12_U) - _iv_dn(gap_h_L[sl] * Phi[i])), np.inf)
        res_iv = float(np.max(np.minimum(Del_C_ox, Del_B)))
        max_iv_res = max(max_iv_res, res_iv)
        assert res_iv <= 0.0, f"Interval certificate failed at chi={chi}, i={i}: {res_iv}"

    return {
        "chi": float(chi), "lam_grid": lam_grid, "Phi": Phi,
        "lam_c": lam_c, "R_opt_cert": wcert["R_opt_cert"],
        "e1L": e1L, "e1U": e1U, "ome1L": ome1L, "lmaxU": lmaxU,
        "C_cert": C_cert, "B_inf_cert": B_inf_cert, "Phi0": float(Phi[0]),
        "max_eox_cert": max_eox_cert,
        "max_small_res": max_small_res, "max_iv_res": max_iv_res,
        "n_lam": n_lam, "n_x": n_x, "time_s": time.time() - t0,
    }


def eval_certified_population_upper(log10_M, phi_per_dex, R_bar_max, cert):
    """
    Evaluates a mathematically certified continuous upper bound on B_pop for ALL continuous
    merger trees (dry or internally accreting) and ALL mass-dependent/heterogeneous allocations
    R(M, omega) >= 1 on the given trapezoidal mass grid log10_M, using weak duality with
    the Hybrid Exact-W_minor^* + Piecewise-Linear Dual Bellman super-solution cert.
    """
    if R_bar_max <= 1.0 + 1e-15:
        return 0.0
    M = 10.0**log10_M
    dl = np.diff(log10_M)
    wt = np.zeros_like(log10_M)
    wt[0], wt[-1] = 0.5 * dl[0], 0.5 * dl[-1]
    wt[1:-1] = 0.5 * (dl[:-1] + dl[1:])
    wm = wt * phi_per_dex * M
    wg = wt * phi_per_dex * (M**(5.0 / 3.0))
    rho, I53 = float(np.sum(wm)), float(np.sum(wg))
    rho_U = rho + 4.0 * len(wm) * float(np.spacing(max(abs(rho), 1e-300)))
    I53_L = I53 - 4.0 * len(wg) * float(np.spacing(max(abs(I53), 1e-300)))
    lg, Ph, lc = cert["lam_grid"], cert["Phi"], cert["lam_c"]
    e1L, e1U, ome1L, lmaxU = cert["e1L"], cert["e1U"], cert["ome1L"], cert["lmaxU"]
    c12_5_U, c8_5_U = float(_iv_up(12.0 / 5.0)), float(_iv_up(8.0 / 5.0))
    pos_w = wg > 0.0
    ratio_L = np.zeros_like(M)
    ratio_L[pos_w] = np.maximum(0.0, _iv_dn(wm[pos_w] / wg[pos_w]))

    def _eval_upper_at_mu(mu):
        lam_L = np.maximum(0.0, _iv_dn(mu * ratio_L))
        in_tail = lam_L >= lc
        l_pl = np.minimum(lam_L, lc)
        idx = np.clip(np.searchsorted(lg, l_pl, side="right") - 1, 0, len(lg) - 2)
        la, lb = lg[idx], lg[idx + 1]
        pa, pb = Ph[idx], Ph[idx + 1]
        tL = np.clip(_iv_dn(_iv_dn(l_pl - la) / _iv_up(lb - la)), 0.0, 1.0)
        val_pl = _iv_up(_iv_up(_iv_up(1.0 - tL) * pa) + _iv_up(tL * pb))
        tU = np.minimum(1.0, _iv_up(_iv_up(e1U * lam_L) / 4.0))
        t52U = _iv_up(_iv_up(tU * tU) * _iv_sqrt_U(tU))
        val_wm = np.where(
            lam_L >= lmaxU, 0.0,
            np.maximum(0.0, _iv_up(_iv_up(_iv_up(c12_5_U - _iv_dn(e1L * lam_L)) + _iv_up(c8_5_U * t52U)) / ome1L)),
        )
        Phi_U = np.where(in_tail, val_wm, val_pl)
        terms = np.where(pos_w, _iv_up(wg * Phi_U), 0.0)
        s_gw = float(np.sum(terms))
        s_gw_U = s_gw + 4.0 * len(terms) * float(np.spacing(max(abs(s_gw), 1e-300)))
        lin_U = float(_iv_up(_iv_up(mu * _iv_up(R_bar_max - 1.0)) * rho_U))
        return float(_iv_up(_iv_up(s_gw_U + lin_U) / I53_L))

    res = minimize_scalar(lambda lmu: _eval_upper_at_mu(math.exp(lmu)), bounds=(-8.0, 23.0), method="bounded", options={"xatol": 1e-10})
    return _eval_upper_at_mu(math.exp(res.x))


def solve_chi_crit(rho_bh, u_agn_c2):
    """Exact critical spin chi_crit where thin-disk Soltan hits R_bar_max(chi_crit) = 1."""
    eps_req = u_agn_c2 / (rho_bh + u_agn_c2)
    if eps_req < float(eps_isco_kerr(-0.999999)):
        return None
    if eps_req >= float(eps_isco_kerr(0.999999)):
        return 1.0
    lo, hi = -0.999999, 0.999999
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if float(eps_isco_kerr(mid)) < eps_req:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def soltan_coupled_bounds():
    """Shen et al. (2020) / SZQ24 Eq. (9) Soltan accreted mass density vs aligned spin chi."""
    rho0 = 4.81e5
    rho0_hi = 4.81e5 + 1.24e5
    u_agn_c2 = rho0 / 9.0
    u_agn_c2_hi = rho0_hi / 9.0
    rows = []
    for chi in [-0.998, 0.0, 0.5, 0.7, 0.9, 0.998]:
        eps_r_nt = float(eps_isco_kerr(chi))
        eps_gw_eq = float(eps_gw_bmr12(0.5, chi, chi))
        rho_acc_nt = u_agn_c2 * (1.0 - eps_r_nt) / eps_r_nt
        rho_acc_nt_hi = u_agn_c2_hi * (1.0 - eps_r_nt) / eps_r_nt
        rows.append({
            "chi": chi,
            "eps_r_NT": eps_r_nt,
            "eps_GW_eq": eps_gw_eq,
            "rho_acc_NT_med": rho_acc_nt,
            "rho_acc_NT_hi1sig": rho_acc_nt_hi,
            "R_max_B10_MM13": rho_acc_nt / 4.532e5,
            "R_max_LM24": rho_acc_nt / 1.648e6,
            "eps_r_req_LM24_K0": u_agn_c2 / (1.648e6 + u_agn_c2),
            "eps_r_req_LM24_K1": u_agn_c2 / (1.648e6 / (1.0 - eps_gw_eq) + u_agn_c2),
            "eps_r_req_LM24_K3": u_agn_c2 / (1.648e6 / (1.0 - eps_gw_eq)**3 + u_agn_c2),
        })
    return rows


def run():
    print("=== THEOREM 1B: EXACT UNCONSTRAINED ARBITRARY-TREE CEILINGS ===")
    szq_ref = solve_unconstrained_ceiling(0.0, 0.0, kappa=1.0, zero_gw_loss=True)
    exact_szq = 1.0 / (1.0 - 2.0**(-2.0 / 3.0))
    print(f"Benchmark SZQ24 (eps_GW=0): B_inf={szq_ref['B_inf']:.8f} vs exact {exact_szq:.8f} (err={abs(szq_ref['B_inf']-exact_szq):.2e}), G(0+)={szq_ref['G_zero_plus']:.6f}")
    sz24_k05 = solve_unconstrained_ceiling(0.0, 0.0, kappa=0.5, zero_gw_loss=True)
    exact_k05 = 1.0 / (1.0 - 2.0**(-2.0 / 3.0) * 0.5**(5.0 / 3.0))
    print(f"Benchmark SZ24 Eq.36 (kappa=0.5, eps=0): B_inf={sz24_k05['B_inf']:.8f} vs exact {exact_k05:.8f}")

    unconstrained = {}
    for label, c1, c2 in [
        ("zero_loss", 0.0, 0.0),
        ("eq_spin_-0.998", -0.998, -0.998),
        ("eq_spin_0.0", 0.0, 0.0),
        ("eq_spin_0.5", 0.5, 0.5),
        ("eq_spin_0.7", 0.7, 0.7),
        ("eq_spin_0.9", 0.9, 0.9),
        ("eq_spin_0.998", 0.998, 0.998),
        ("prim_spin_0.5", 0.5, 0.0),
        ("prim_spin_0.7", 0.7, 0.0),
        ("prim_spin_0.9", 0.9, 0.0),
        ("prim_spin_0.998", 0.998, 0.0),
    ]:
        res = solve_unconstrained_ceiling(c1, c2, kappa=1.0, zero_gw_loss=(label == "zero_loss"))
        unconstrained[label] = res
        print(f"  {label:16s}: eps_eq={res['eps_eq']:.5f} | B_1={res['B_K'][0]:.4f}, B_2={res['B_K'][1]:.4f}, B_3={res['B_K'][2]:.4f}, B_inf={res['B_inf']:.5f} (sqrt={res['sqrt_B_inf']:.4f}) @ x*={res['x_star']:.4f}")

    print("\n=== MONTE CARLO ARBITRARY-TREE STRESS TEST (600,000 random trees per spin) ===")
    mc_results = {}
    for label, c1, c2 in [("eq_spin_0.0", 0.0, 0.0), ("eq_spin_0.7", 0.7, 0.7), ("prim_spin_0.998", 0.998, 0.0)]:
        mc = stress_test_random_asymmetric_trees(c1, c2, unconstrained[label]["B_inf"])
        mc_results[label] = mc
        print(f"  {label:16s}: max_W={mc['max_W_observed']:.5f} <= B_inf={mc['B_inf_bound']:.5f}, violations={mc['violations']} / {mc['n_trees']}")

    print("\n=== THEOREM 1C: CONVERGENCE OF MASS-BUDGET-CONSTRAINED BELLMAN DP B(R; chi) (R_max=12, cubic grid) ===")
    R_eval = np.array([1.01, 1.02, 1.05, 1.10, 1.20, 1.35, 1.50, 2.00])
    conv_rows = []
    for n_R, n_x, n_a in [(200, 150, 21), (400, 250, 41), (800, 400, 61), (1200, 500, 101)]:
        Rg, Bg, xg, nit, diff = solve_budget_constrained_bellman(0.0, 0.0, R_max=12.0, n_R=n_R, n_x=n_x, n_alpha=n_a, tol=1e-9, n_iter=300)
        vals = np.interp(R_eval, Rg, Bg)
        conv_rows.append({"n_R": n_R, "n_x": n_x, "n_alpha": n_a, "iters": nit, "diff": diff, "B_eval": vals.tolist()})
        print(f"  chi=0 (N_R={n_R:4d}, N_x={n_x:3d}, N_a={n_a:3d}, it={nit:2d}, diff={diff:.1e}): " +
              " ".join(f"B({r:.2f})={v:.5f}" for r, v in zip(R_eval, vals)))

    budget_curves = {}
    dp_store = {}
    f_dense = np.concatenate([np.geomspace(1e-4, 0.05, 20), np.linspace(0.06, 0.95, 30)])
    R_dense = np.concatenate([np.linspace(1.001, 1.35, 300), np.linspace(1.36, 5.0, 200)])
    for chi in [-0.998, 0.0, 0.5, 0.7, 0.9]:
        Rg, Bg, xg, nit, diff = solve_budget_constrained_bellman(chi, chi, R_max=12.0, n_R=800, n_x=400, n_alpha=61, tol=1e-9, n_iter=300)
        dp_store[chi] = (Rg, Bg)
        vals = np.interp(R_eval, Rg, Bg)
        xvals = np.interp(R_eval, Rg, xg)
        _, _, B_env = upper_concave_envelope(Rg, Bg)
        max_nc = float(np.max(B_env - Bg))
        R_nc = float(Rg[int(np.argmax(B_env - Bg))])
        # Dense internal-accretion check: (1-f)^{5/3} B(1 + (R-1)/(1-f)) <= B(R) across 25,000 (f, R) pairs
        B_inf_c = unconstrained[f"eq_spin_{chi}"]["B_inf"]
        max_acc_excess = -1e9
        for fv in f_dense:
            R_arg = 1.0 + (R_dense - 1.0) / (1.0 - fv)
            lhs = ((1.0 - fv)**(5.0 / 3.0)) * np.interp(R_arg, Rg, Bg, right=B_inf_c)
            rhs = np.interp(R_dense, Rg, Bg)
            max_acc_excess = max(max_acc_excess, float(np.max(lhs - rhs)))
        budget_curves[f"chi_{chi}"] = {
            "R_eval": R_eval.tolist(), "B_eval": vals.tolist(), "x_opt_eval": xvals.tolist(),
            "iters": nit, "diff": diff,
            "max_nonconcavity": max_nc, "R_at_max_nonconcavity": R_nc,
            "max_internal_accretion_excess": max(0.0, max_acc_excess),
            "signed_max_internal_accretion_diff": max_acc_excess,
        }
        print(f"  Budget curve chi={chi:+.3f} (it={nit:2d}, diff={diff:.1e}, max_nc={max_nc:.5f}@R={R_nc:.3f}, acc_diff={max_acc_excess:+.1e}): " +
              " ".join(f"B({r:.2f})={v:.4f}(x={xo:.2f})" for r, v, xo in zip(R_eval, vals, xvals)))

    # Theorem 1C Monte Carlo stress test (200k random wet+dry trees per spin) + independent Bellman residual check
    print("\n=== THEOREM 1C: 200,000-TREE WET+DRY MC STRESS TEST & BELLMAN RESIDUAL CHECK ===")
    rng_1c = np.random.default_rng(20261231)
    mc_1c = {}
    R_probes = np.array([1.005, 1.02, 1.05, 1.08, 1.12, 1.20, 1.35, 1.60, 2.50, 5.0])
    for chi in [-0.998, 0.0, 0.5, 0.7, 0.9]:
        Rg, Bg = dp_store[chi]
        B_inf_c = unconstrained[f"eq_spin_{chi}"]["B_inf"]
        _, _, B_hat = upper_concave_envelope(Rg, Bg)
        n_mc = 20_000
        W_mc, R_mc = np.zeros(n_mc), np.ones(n_mc)
        max_exc_B, max_exc_Bhat, viol_B, viol_Bhat = -1e9, -1e9, 0, 0
        for _ in range(10):
            p1, p2 = rng_1c.permutation(n_mc), rng_1c.permutation(n_mc)
            W1, R1, W2, R2 = W_mc[p1], R_mc[p1], W_mc[p2], R_mc[p2]
            u_x = rng_1c.random(n_mc)
            x_mc = np.where(u_x < 0.35, 10.0**rng_1c.uniform(-4.5, -1.0, n_mc),
                            np.where(u_x < 0.7, rng_1c.uniform(0.1, 0.45, n_mc), rng_1c.uniform(0.45, 0.5, n_mc)))
            f_mc = np.where(rng_1c.random(n_mc) < 0.5, 0.0, rng_1c.uniform(0.0, 0.6, n_mc))
            s_mc = 1.0 - f_mc
            eps_mc = eps_gw_bmr12(x_mc, chi, chi)
            R_new = (1.0 - s_mc) + s_mc * (x_mc * R1 + (1.0 - x_mc) * R2) / (1.0 - eps_mc)
            W_new = ((s_mc / (1.0 - eps_mc))**(5.0 / 3.0)) * (
                4.0 * x_mc * (1.0 - x_mc) + (x_mc**(5.0 / 3.0)) * W1 + ((1.0 - x_mc)**(5.0 / 3.0)) * W2
            )
            keep = rng_1c.random(n_mc) > 0.05
            W_mc, R_mc = np.where(keep, W_new, 0.0), np.where(keep, R_new, 1.0)
            eB = W_mc - np.interp(R_mc, Rg, Bg, right=B_inf_c)
            eBh = W_mc - np.interp(R_mc, Rg, B_hat, right=B_inf_c)
            max_exc_B = max(max_exc_B, float(np.max(eB)))
            max_exc_Bhat = max(max_exc_Bhat, float(np.max(eBh)))
            viol_B += int(np.sum(eB > 1e-3))
            viol_Bhat += int(np.sum(eBh > 1e-3))

        max_res = -1e9
        for Rp in R_probes:
            xp = np.concatenate([10.0**rng_1c.uniform(-6.0, -1.0, 10_000), rng_1c.uniform(0.1, 0.5, 10_000)])
            ap = rng_1c.uniform(0.0, 1.0, 20_000)
            ep = eps_gw_bmr12(xp, chi, chi)
            Reff = (1.0 - ep) * Rp
            ok = Reff >= 1.0
            if not np.any(ok):
                continue
            xo, ao, eo, deff = xp[ok], ap[ok], ep[ok], Reff[ok] - 1.0
            b1 = np.interp(1.0 + ao * deff / xo, Rg, Bg, right=B_inf_c)
            b2 = np.interp(1.0 + (1.0 - ao) * deff / (1.0 - xo), Rg, Bg, right=B_inf_c)
            rhs = ((1.0 - eo)**(-5.0 / 3.0)) * (4.0 * xo * (1.0 - xo) + (xo**(5.0 / 3.0)) * b1 + ((1.0 - xo)**(5.0 / 3.0)) * b2)
            max_res = max(max_res, float(np.max(rhs)) - float(np.interp(Rp, Rg, Bg)))
        mc_1c[f"chi_{chi}"] = {
            "n_trees": n_mc * 10, "max_exc_B": max_exc_B, "max_exc_Bhat": max_exc_Bhat,
            "violations_B": viol_B, "violations_Bhat": viol_Bhat, "max_bellman_residual_20k": max_res,
        }
        print(f"  chi={chi:+.3f}: 200k wet+dry trees max(W-B)={max_exc_B:+.2e} (viol={viol_B}), max(W-B_hat)={max_exc_Bhat:+.2e} | 20k-probe res={max_res:+.2e}")

    # Numerical single-remnant spin-crossover budgets in R on the sampled DP curves
    R_fine = np.linspace(1.001, 2.5, 5000)
    B_fine = {c: np.interp(R_fine, dp_store[c][0], dp_store[c][1]) for c in [-0.998, 0.0, 0.5, 0.7, 0.9]}
    spin_crossovers = {}
    print("\n=== SINGLE-REMNANT B(R; chi) SPIN CROSSOVERS ===")
    for c1, c2 in [(-0.998, 0.0), (0.0, 0.5), (0.0, 0.7), (0.0, 0.9), (0.5, 0.7), (0.7, 0.9)]:
        idx = np.where(B_fine[c2] > B_fine[c1])[0]
        if len(idx) > 0:
            r_x, b_x = float(R_fine[idx[0]]), float(B_fine[c2][idx[0]])
            spin_crossovers[f"chi_{c2}_over_chi_{c1}"] = {"R_cross": r_x, "B_cross": b_x}
            print(f"  chi={c2:+.3f} overtakes chi={c1:+.3f} at R = {r_x:.4f} (B = {b_x:.4f})")

    # Small-R mass-efficiency & linear upper-bound constant C(chi) = sup_x 4 x (1-x)^{1/3} / eps_GW(x)
    xs_eff = np.unique(np.concatenate([np.geomspace(1e-12, 1e-4, 2000), np.geomspace(1e-4, 0.5, 10000)]))
    eff_peaks = {}
    for chi in [-0.998, 0.0, 0.5, 0.7, 0.9, 0.95, 0.998]:
        eps = eps_gw_bmr12(xs_eff, chi, chi)
        eff = 4.0 * xs_eff * (1.0 - xs_eff) / eps
        lin_ratio = 4.0 * xs_eff * ((1.0 - xs_eff)**(1.0 / 3.0)) / eps
        im = int(np.argmax(eff))
        ir = int(np.argmax(lin_ratio))
        e1 = float(eps_isco_kerr(chi))
        eff_peaks[f"chi_{chi}"] = {
            "eff_0plus": float(4.0 / e1),
            "max_eff": float(eff[im]), "x_eff": float(xs_eff[im]),
            "C_linear_bound": float(lin_ratio[ir]), "x_at_C_linear_bound": float(xs_eff[ir]),
            "max_eps_over_x": float(np.max(eps / xs_eff)),
        }

    # Verify suboptimality of W_minor(R; chi) strictly below R_sat(chi):
    # (i) explicit fresh-leaf chain at chi=0.9 (3,000 steps at x=0.0015 + 1 step at x=0.04)
    # (ii) one-step Bellman excess T[W_minor](R) - W_minor(R) at and below R_sat across all 5 benchmark spins
    print("\n=== MINOR-CHAIN SUBOPTIMALITY BELOW R_sat VERIFICATION ===")
    c_ce = 0.9
    e1_ce = float(eps_isco_kerr(c_ce))
    R_sat_ce = 1.0 + e1_ce / (1.0 - e1_ce)
    W_ce, R_ce = 0.0, 1.0
    eps_0015 = float(eps_gw_bmr12(0.0015, c_ce, c_ce))
    for _ in range(3000):
        R_ce = (0.0015 + 0.9985 * R_ce) / (1.0 - eps_0015)
        W_ce = ((1.0 - eps_0015)**(-5.0 / 3.0)) * (4.0 * 0.0015 * 0.9985 + (0.9985**(5.0 / 3.0)) * W_ce)
    eps_04 = float(eps_gw_bmr12(0.04, c_ce, c_ce))
    R_ce = (0.04 + 0.96 * R_ce) / (1.0 - eps_04)
    W_ce = ((1.0 - eps_04)**(-5.0 / 3.0)) * (4.0 * 0.04 * 0.96 + (0.96**(5.0 / 3.0)) * W_ce)
    W_min_ce = float(W_minor_analytic(R_ce, c_ce))
    fresh_leaf_ce = {
        "chi": c_ce, "steps_x0015": 3000, "final_x": 0.04,
        "R": R_ce, "R_sat": R_sat_ce, "W": W_ce,
        "W_minor_at_R": W_min_ce, "W_minor_at_Rsat": float(W_minor_analytic(R_sat_ce, c_ce)),
        "excess_over_W_minor": W_ce - W_min_ce,
    }
    print(f"  chi=0.9 fresh-leaf chain (3000x0.0015 + 1x0.04): R={R_ce:.9f} < R_sat={R_sat_ce:.9f}, "
          f"W={W_ce:.9f} > W_minor={W_min_ce:.9f} (excess={W_ce - W_min_ce:+.9f})")

    xs_sub = np.concatenate([np.geomspace(1e-5, 0.05, 250), np.linspace(0.05, 0.5, 250)])
    alphas_sub = np.linspace(0.0, 1.0, 101)
    minor_subopt = {
        "fresh_leaf_chi09_example": fresh_leaf_ce,
        "T_Wminor_below_Rsat": {},
        "dual_tangent_chord_transition": {},
        "certified_wminor_optimality_range": {},
    }
    xs_dual = np.unique(np.concatenate([np.geomspace(1e-7, 0.05, 500), np.linspace(0.05, 0.5, 500)]))
    for chi in [-0.998, 0.0, 0.5, 0.7, 0.9]:
        e1 = float(eps_isco_kerr(chi))
        Rs = 1.0 + e1 / (1.0 - e1)
        eps_s = eps_gw_bmr12(xs_sub, chi, chi)

        def _t_wmin_exc(Rv):
            Reff = (1.0 - eps_s) * Rv
            ok = Reff >= 1.0
            if not np.any(ok):
                return -1.0
            xv, ev, deff = xs_sub[ok], eps_s[ok], Reff[ok] - 1.0
            S = 1.0 - ((1.0 - e1) / e1) * deff
            u1_eq = np.clip(S / (2.0 * xv), 0.0, 1.0)
            a_eq = np.clip(xv * (e1 / (1.0 - e1)) * (1.0 - u1_eq) / np.maximum(deff, 1e-18), 0.0, 1.0)
            a_mat = np.vstack([np.broadcast_to(alphas_sub[:, None], (len(alphas_sub), len(xv))), a_eq[None, :]])
            R1 = 1.0 + a_mat * deff[None, :] / xv[None, :]
            R2 = 1.0 + (1.0 - a_mat) * deff[None, :] / (1.0 - xv[None, :])
            vals = ((1.0 - ev)**(-5.0 / 3.0))[None, :] * (
                4.0 * xv * (1.0 - xv) + (xv**(5.0 / 3.0)) * W_minor_analytic(R1, chi) + ((1.0 - xv)**(5.0 / 3.0)) * W_minor_analytic(R2, chi)
            )
            return float(np.max(vals) - W_minor_analytic(Rv, chi))

        u_lo, u_hi = 0.0, 0.05
        while _t_wmin_exc(1.0 + (e1 / (1.0 - e1)) * (1.0 - u_hi)) > 1e-11 and u_hi < 0.5:
            u_hi *= 2.0
        for _ in range(25):
            u_m = 0.5 * (u_lo + u_hi)
            if _t_wmin_exc(1.0 + (e1 / (1.0 - e1)) * (1.0 - u_m)) > 1e-11:
                u_lo = u_m
            else:
                u_hi = u_m
        R_brk = 1.0 + (e1 / (1.0 - e1)) * (1.0 - u_lo)
        exc_rs = _t_wmin_exc(Rs)
        minor_subopt["T_Wminor_below_Rsat"][f"chi_{chi}"] = {
            "R_sat": Rs, "R_break": R_brk, "u_break": u_lo, "excess_at_Rsat": exc_rs,
        }

        # Dual Bellman minor-to-major tangent chord slope lam_opt and tangent point R_opt < R_sat
        lam_max_c = 4.0 / e1
        eps_d = eps_gw_bmr12(xs_dual, chi, chi)
        ome_d = 1.0 - eps_d
        pref_d = ome_d**(-5.0 / 3.0)
        w0_d = 4.0 * xs_dual * (1.0 - xs_dual)
        c_lam_d = (ome_d**(2.0 / 3.0)) * eps_d
        x53_d, omx53_d = xs_dual**(5.0 / 3.0), (1.0 - xs_dual)**(5.0 / 3.0)
        m1_d, m2_d = (ome_d / xs_dual)**(2.0 / 3.0), (ome_d / (1.0 - xs_dual))**(2.0 / 3.0)

        def _wm_star(lv):
            la = np.asarray(lv, dtype=float)
            t = np.minimum(1.0, e1 * la / 4.0)
            return np.where(la < lam_max_c, (1.0 / (1.0 - e1)) * (2.4 - e1 * la + 1.6 * (t**2.5)), 0.0)

        def _d_wm_exc(lv):
            vals = pref_d * (w0_d - lv * c_lam_d + x53_d * _wm_star(lv * m1_d) + omx53_d * _wm_star(lv * m2_d))
            j = int(np.argmax(vals))
            return float(vals[j] - _wm_star(lv)), float(xs_dual[j])

        l_scan = np.linspace(0.5, 10.0, 400)
        pos_l = np.where(np.array([_d_wm_exc(lv)[0] for lv in l_scan]) > 1e-13)[0]
        llo, lhi = l_scan[pos_l[-1]], l_scan[pos_l[-1] + 1]
        for _ in range(35):
            lm = 0.5 * (llo + lhi)
            if _d_wm_exc(lm)[0] > 0.0:
                llo = lm
            else:
                lhi = lm
        _, x_crit = _d_wm_exc(llo)
        u_opt = (e1 * lhi / 4.0)**1.5
        R_opt = 1.0 + (e1 / (1.0 - e1)) * (1.0 - u_opt)
        eps_half = float(eps_gw_bmr12(0.5, chi, chi))
        l_child = lhi * ((1.0 - eps_half) / 0.5)**(2.0 / 3.0)
        R_child = 1.0 + (e1 / (1.0 - e1)) * (1.0 - (e1 * l_child / 4.0)**1.5)
        R_b_chord = R_child / (1.0 - eps_half)
        minor_subopt["dual_tangent_chord_transition"][f"chi_{chi}"] = {
            "lam_opt": float(lhi), "x_at_tangent": x_crit, "R_opt": float(R_opt),
            "R_b_chord": float(R_b_chord), "R_sat": Rs,
            "frac_of_Rsat_minus_1": float((R_opt - 1.0) / (Rs - 1.0)),
        }
        # Outward-rounded 1D interval certificate of exact optimality B(R) = W_minor(R) on [1, R_opt_cert]
        wcert = None
        for eps_add in [1e-3, 5e-3, 1e-2, 5e-2]:
            try:
                wcert = certify_wminor_optimality_range(chi, float(lhi) + eps_add, n_x=6000)
                break
            except AssertionError:
                continue
        assert wcert is not None, f"Failed to certify W_minor optimality range for chi={chi}"
        minor_subopt["certified_wminor_optimality_range"][f"chi_{chi}"] = wcert
        print(f"  chi={chi:+.3f}: R_sat={Rs:.6f}, T[W_minor]>W_minor for R>{R_brk:.6f} (excess@R_sat={exc_rs:+.6f}) | "
              f"CERTIFIED exact W_minor on [1, {wcert['R_opt_cert']:.6f}] ({100*wcert['frac_of_Rsat_minus_1']:.2f}% of R_sat-1, lam_c={wcert['lam_c_cert']:.4f}); "
              f"tangent chord lam_opt={lhi:.4f} (x={x_crit:.3f}) -> R_b={R_b_chord:.6f}")

    print("\n=== THEOREM 1D: SPIN-COUPLED SOLTAN-PTA RESERVOIR TABLE ===")
    soltan_rows = soltan_coupled_bounds()
    for r in soltan_rows:
        print(f"  chi={r['chi']:+.3f}: eps_NT={r['eps_r_NT']:.4f}, eps_GW={r['eps_GW_eq']:.4f}, rho_acc_NT={r['rho_acc_NT_med']/1e5:.2f}e5 (R_B10={r['R_max_B10_MM13']:.2f}, R_LM24={r['R_max_LM24']:.2f}), eps_r_req(LM24 K=0/1/3)={r['eps_r_req_LM24_K0']:.4f}/{r['eps_r_req_LM24_K1']:.4f}/{r['eps_r_req_LM24_K3']:.4f}")

    out = {
        "unconstrained": unconstrained,
        "mc_stress_test": mc_results,
        "mc_1c_wet_dry_stress_test": mc_1c,
        "dp_convergence": conv_rows,
        "budget_curves": budget_curves,
        "spin_crossovers": spin_crossovers,
        "small_R_efficiency_peaks": eff_peaks,
        "minor_chain_suboptimality": minor_subopt,
        "soltan_tradeoff": soltan_rows,
    }
    with open(BASE_DIR / "theorem1_results.json", "w") as f:
        json.dump(out, f, indent=2)
    return out


if __name__ == "__main__":
    run()
