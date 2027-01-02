"""
PC-000999 Part 2: Exact Multi-Component Convex Variational ("Water-Filling")
Upper Bounds on the Solar-BCZ Mixture Rosseland Mean Opacity kappa_R (with
Pauli-Blocked K-to-(L+M) Oscillator-Strength Budget) and Z-Machine vs. NIF
Burn-Through vs. Helioseismology Reconciliation.

Generalizes Bernstein & Dyson (2003, PASP 115, 1383) from an unconstrained
single-element bound to an exact background-constrained multi-component solar
mixture theorem under the exact LTE thermal Thomas-Reiche-Kuhn (TRK) sum rule:
  int_0^{u_K} kappa_{Fe,net}(u) du = S_TRK(N_eff),
where kappa_{Fe,net}(u) = kappa_{Fe,abs}(u) * (1 - exp(-u)) is the
stimulated-emission-corrected bound opacity, u_K ~ 34 (E_K ~ 6.4 keV, below Fe
K-alpha where W_R < 1e-9), and the effective L+M oscillator-strength budget
includes exact Pauli-blocked K-shell transfer:
  N_eff = N_{LM} + (2 - F_K^{allowed}) = N_{LM} + sum_{n>=2} n_{np} |f_{np->1s}|.

Maximizing kappa_R[kappa_{Fe,net}] subject to kappa_{Fe,net}(u) >= 0 and
int_0^inf kappa_{Fe,net}(u) du <= S_TRK(N_eff) yields the unique globally
optimal water-filling profile:
  kappa_tot*(u) = max( kappa_0(u), C* sqrt(W_R(u)) ).

For full comparability with both exact thermal TRK and raw-absorption
stimulated-emission weighting, every charge-state case reports:
  - Exact thermal-TRK ceiling kappa_R*(thermal TRK),
  - Tighter stimulated-emission-weighted bound kappa_R*(stim-weighted),
  - Relative increases over BOTH the original (N=7.5) synthetic baseline and
    the Pauli-consistent thermal-TRK baseline (N_eff=8.044).

Independently cross-checked by:
  1. Exact analytical Euler-Lagrange Lagrange multiplier root (brentq to 1e-13),
  2. Independent convex optimization via CVXPY (CLARABEL) at N_eff = 8.044 and 8.653,
  3. Exact Bernstein-Dyson (2003) limiting-case recovery as kappa_0 -> 0 (<1e-12),
  4. 4-level frequency-grid convergence table (+1 size beyond baseline).

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 rosseland_variational_bounds.py
"""
import os
import json
import time
import numpy as np
from scipy.optimize import brentq, minimize_scalar
import cvxpy as cp

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
P1_JSON = os.path.join(SCRIPT_DIR, "part1_atomic_audit.json")
OUT_JSON = os.path.join(SCRIPT_DIR, "part2_rosseland_bounds.json")

# Physical constants (cgs)
C_LIGHT = 2.99792458e10
H_PLANCK = 6.62607015e-27
K_B = 1.380649e-16
M_E = 9.1093837015e-28
M_U = 1.66053906660e-24
E_CHG = 4.80320471257e-10
SIGMA_T = 6.6524587321e-25
EV_ERG = 1.602176634e-12
RY_EV = 13.605693122994


def trk_budget_cm2g(A_mass, T_eV, N_eff):
    """Exact TRK f-sum integral int_0^inf kappa_net(u) du in cm^2/g for pure element A."""
    return (np.pi * E_CHG**2 * H_PLANCK) / (M_E * C_LIGHT * A_mass * M_U * (T_eV * EV_ERG)) * N_eff


def rosseland_weight(u):
    """Exact normalized Rosseland weighting function W_R(u), int_0^inf W_R(u) du = 1."""
    u = np.asarray(u, dtype=np.float64)
    ex = np.exp(-u)
    denom = np.where(u < 1e-6, u * (1.0 - 0.5 * u), 1.0 - ex)
    return (15.0 / (4.0 * np.pi**4)) * (u**4) * ex / (denom**2)


def exact_water_filling(u, W_R, kappa_0, budget_X_S):
    """
    Exact Euler-Lagrange solution of the thermal-TRK variational problem:
      min_{dk >= 0, int dk du <= budget_X_S} int W_R(u) / (kappa_0(u) + dk(u)) du
    Unique global optimum: kappa*(u) = max(kappa_0(u), C* sqrt(W_R(u))), where C* > 0
    satisfies int_0^inf max(0, C* sqrt(W_R(u)) - kappa_0(u)) du = budget_X_S.
    """
    sqrtW = np.sqrt(np.maximum(W_R, 0.0))
    if budget_X_S <= 0.0:
        return kappa_0.copy(), 1.0 / float(np.trapezoid(W_R / kappa_0, u)), 0.0

    def excess_int(C):
        dk = np.maximum(0.0, C * sqrtW - kappa_0)
        return float(np.trapezoid(dk, u)) - budget_X_S

    C_lo = 0.0
    C_hi = max(float(np.max(kappa_0 / np.maximum(sqrtW, 1e-30))), budget_X_S / float(np.trapezoid(sqrtW, u))) * 2.0
    while excess_int(C_hi) < 0.0:
        C_hi *= 2.0
    C_star = brentq(excess_int, C_lo, C_hi, xtol=1e-13, rtol=1e-13)
    kappa_star = np.maximum(kappa_0, C_star * sqrtW)
    kappa_R_star = 1.0 / float(np.trapezoid(W_R / kappa_star, u))
    return kappa_star, kappa_R_star, float(C_star)


def exact_water_filling_stim_weighted(u, W_R, kappa_0, stim, X_Fe, S_pure):
    """
    Stimulated-emission-weighted variant constraining raw absorption int dk_raw du <= S_pure
    while placing X_Fe * stim * dk_raw in the Rosseland denominator:
      kappa*(u) = max(kappa_0(u), C* sqrt(W_R(u) * stim(u))).
    """
    sw = np.sqrt(np.maximum(W_R * stim, 0.0))
    if S_pure <= 0.0:
        return kappa_0.copy(), 1.0 / float(np.trapezoid(W_R / kappa_0, u)), 0.0

    def exc(C):
        dk_raw = np.maximum(0.0, C * sw - kappa_0) / (X_Fe * stim)
        return float(np.trapezoid(dk_raw, u)) - S_pure

    C_hi = max(float(np.max(kappa_0 / np.maximum(sw, 1e-30))), 50.0) * 2.0
    while exc(C_hi) < 0.0:
        C_hi *= 2.0
    Cs = brentq(exc, 0.0, C_hi, xtol=1e-13, rtol=1e-13)
    kt = np.maximum(kappa_0, Cs * sw)
    return kt, 1.0 / float(np.trapezoid(W_R / kt, u)), float(Cs)


def solve_kkt_pareto_certified(u, W_R, k0, k_fe_nonabs, X_Fe, S_Fe_pure, kR_fe_target):
    """
    Exact 2-multiplier KKT solver WITH exact Lagrangian strong-duality certificate for
    maximizing solar-BCZ kappa_R subject to BOTH the Pauli-corrected Fe TRK sum rule AND
    a pure-Fe NIF burn-through lower bound kappa_{R,Fe} >= kR_fe_target:
      min_{x >= 0}  int W_R / (k0 + x) du
      s.t. int x du <= X_Fe * S_Fe_pure,  int W_R / (k_fe_nonabs + x / X_Fe) du <= 1 / kR_fe_target.
    """
    S_mix = X_Fe * S_Fe_pure
    a_fe = X_Fe * k_fe_nonabs
    w_t = np.empty_like(u)
    w_t[0] = 0.5 * (u[1] - u[0])
    w_t[-1] = 0.5 * (u[-1] - u[-2])
    w_t[1:-1] = 0.5 * (u[2:] - u[:-2])
    W_t = W_R * w_t

    def solve_x(lam, mu):
        c2 = mu * X_Fe
        rhs0 = W_R / (k0 * k0) + c2 * W_R / (a_fe * a_fe)
        active = rhs0 > lam
        x = np.zeros_like(u)
        if not np.any(active):
            return x
        k0a, afa, Wa = k0[active], a_fe[active], W_R[active]
        xa = np.maximum(np.sqrt(Wa / lam) - k0a, np.sqrt(max(c2, 0.0) * Wa / lam) - afa)
        xa = np.maximum(xa, 1e-12)
        for _ in range(30):
            d1 = k0a + xa
            d2 = afa + xa
            g = Wa / (d1 * d1) + c2 * Wa / (d2 * d2) - lam
            gp = -2.0 * Wa / (d1 * d1 * d1) - 2.0 * c2 * Wa / (d2 * d2 * d2)
            xa_new = np.maximum(0.0, xa - g / gp)
            if np.max(np.abs(xa_new - xa)) <= 1e-14 * (1.0 + np.max(xa_new)):
                xa = xa_new
                break
            xa = xa_new
        x[active] = xa
        return x

    def solve_lam(mu):
        def resid_S(log_lam):
            return float(np.sum(solve_x(np.exp(log_lam), mu) * w_t) - S_mix)
        lo, hi = -25.0, 20.0
        while resid_S(lo) < 0.0:
            lo -= 10.0
        while resid_S(hi) > 0.0:
            hi += 10.0
        lam = np.exp(brentq(resid_S, lo, hi, xtol=1e-14, rtol=1e-14))
        return lam, solve_x(lam, mu)

    lam0, x0 = solve_lam(0.0)
    kR_fe_0 = 1.0 / float(np.sum(W_t / (k_fe_nonabs + x0 / X_Fe)))
    if kR_fe_target <= kR_fe_0:
        lam_star, mu_star, x_star = lam0, 0.0, x0
    else:
        h_target = 1.0 / kR_fe_target
        def resid_h(log_mu):
            _, x_t = solve_lam(np.exp(log_mu))
            return float(np.sum(W_t / (k_fe_nonabs + x_t / X_Fe)) - h_target)
        lo_m, hi_m = -25.0, 15.0
        while resid_h(lo_m) < 0.0:
            lo_m -= 10.0
        while resid_h(hi_m) > 0.0:
            hi_m += 10.0
        mu_star = np.exp(brentq(resid_h, lo_m, hi_m, xtol=1e-13, rtol=1e-13))
        lam_star, x_star = solve_lam(mu_star)

    f_primal = float(np.sum(W_t / (k0 + x_star)))
    h_val = float(np.sum(W_t / (k_fe_nonabs + x_star / X_Fe)))
    S_val = float(np.sum(x_star * w_t))
    grad_L = -W_R / ((k0 + x_star) ** 2) - mu_star * X_Fe * W_R / ((a_fe + x_star) ** 2) + lam_star
    pos = x_star > 0.0
    kkt_stat_err = max(
        float(np.max(np.abs(grad_L[pos]) / lam_star)) if np.any(pos) else 0.0,
        float(np.max(np.maximum(0.0, -grad_L[~pos]) / lam_star)) if np.any(~pos) else 0.0,
    )
    h_tgt_use = 1.0 / max(kR_fe_target, 1e-30) if mu_star > 0.0 else h_val
    g_dual = f_primal + lam_star * (S_val - S_mix) + mu_star * (h_val - h_tgt_use)
    return {
        "kappa_R_mix": float(1.0 / f_primal),
        "kappa_R_pureFe": float(1.0 / h_val),
        "lambda_TRK": float(lam_star),
        "mu_NIF": float(mu_star),
        "S_rel_err": float(abs(S_val - S_mix) / S_mix),
        "h_rel_err": float(abs(h_val - h_tgt_use) / h_tgt_use) if mu_star > 0.0 else 0.0,
        "kkt_stationarity_err": float(kkt_stat_err),
        "duality_gap": float(abs(f_primal - g_dual) / f_primal),
    }


def exact_water_filling_weighted(w_u, W_R_sub, k0_sub, budget):
    """Exact water-filling on any (possibly gapped) subset using exact quadrature weights w_u."""
    sw = np.sqrt(np.maximum(W_R_sub, 0.0))
    if budget <= 1e-15:
        return k0_sub.copy()
    def exc(C):
        return float(np.sum(np.maximum(0.0, C * sw - k0_sub) * w_u)) - budget
    C_hi = max(float(np.max(k0_sub / np.maximum(sw, 1e-30))), budget / max(float(np.sum(sw * w_u)), 1e-30)) * 2.0
    while exc(C_hi) < 0.0:
        C_hi *= 2.0
    Cs = brentq(exc, 0.0, C_hi, xtol=1e-13, rtol=1e-13)
    return np.maximum(k0_sub, Cs * sw)


def solve_joint_z_nif_bcz_kkt(u, W_R, k0, kfe_na, X, k_base, S_Fe_budget, kR_fe_base, mask_Z, dZ, lock_tail_mask=None, nif_floor=0.85):
    """
    Exact 3-multiplier KKT solver with exact Lagrangian strong-duality certification for
    maximizing solar-BCZ kappa_R (and maximum feasible pure-Fe kappa_{R,Fe}) subject to:
      (1) Pauli-corrected Fe TRK budget int dk du <= X * S_Fe_budget,
      (2) Z-machine 7-13 A integrated Fe strength int_{mask_Z} dk du >= (1 + dZ) * S_Z_base,
      (3) Optional immutable high-E BF tail lock dk(E) >= X * k_base(E) on lock_tail_mask,
      (4) NIF pure-Fe burn-through floor kappa_{R,Fe} >= nif_floor * kR_fe_base.
    """
    du = np.empty_like(u)
    du[0] = 0.5 * (u[1] - u[0])
    du[-1] = 0.5 * (u[-1] - u[-2])
    du[1:-1] = 0.5 * (u[2:] - u[:-2])
    w_eff = W_R * du

    S_tot = X * S_Fe_budget
    S_Z_base = float(np.sum((X * k_base * du)[mask_Z]))
    S_Z_req = (1.0 + dZ) * S_Z_base
    dk_min = np.where(lock_tail_mask, X * k_base, 0.0) if lock_tail_mask is not None else np.zeros_like(u)
    S_lock = float(np.sum(dk_min * du))
    S_rem_tot = S_tot - S_lock
    k0_eff = k0 + dk_min
    a_fe_eff = X * kfe_na + dk_min

    if S_Z_req > S_rem_tot + 1e-12:
        return {
            "dZ_pct": float(100.0 * dZ),
            "feasible_trk": False,
            "feasible_nif": False,
            "Z_plus_tail_frac_pct": float(100.0 * (S_Z_req + S_lock) / S_tot),
        }

    # 1. Exact maximum achievable pure-Fe kappa_{R,Fe}
    kt_fe_u = exact_water_filling_weighted(du, W_R, a_fe_eff, S_rem_tot)
    if float(np.sum(((kt_fe_u - a_fe_eff) * du)[mask_Z])) >= S_Z_req:
        kt_fe_opt = kt_fe_u
    else:
        kt_fe_opt = np.empty_like(u)
        kt_fe_opt[mask_Z] = exact_water_filling_weighted(du[mask_Z], W_R[mask_Z], a_fe_eff[mask_Z], S_Z_req)
        kt_fe_opt[~mask_Z] = exact_water_filling_weighted(du[~mask_Z], W_R[~mask_Z], a_fe_eff[~mask_Z], max(0.0, S_rem_tot - S_Z_req))
    kR_fe_max = 1.0 / (X * float(np.sum(w_eff / kt_fe_opt)))

    # 2. Exact maximum solar-BCZ kappa_R (Z-constraint + tail lock, no NIF floor)
    kt_m_u = exact_water_filling_weighted(du, W_R, k0_eff, S_rem_tot)
    if float(np.sum(((kt_m_u - k0_eff) * du)[mask_Z])) >= S_Z_req:
        kt_m_z = kt_m_u
    else:
        kt_m_z = np.empty_like(u)
        kt_m_z[mask_Z] = exact_water_filling_weighted(du[mask_Z], W_R[mask_Z], k0_eff[mask_Z], S_Z_req)
        kt_m_z[~mask_Z] = exact_water_filling_weighted(du[~mask_Z], W_R[~mask_Z], k0_eff[~mask_Z], max(0.0, S_rem_tot - S_Z_req))
    kR_mix_Zonly = 1.0 / float(np.sum(w_eff / kt_m_z))

    # 3. Exact 3-multiplier KKT with NIF floor kappa_{R,Fe} >= nif_floor * kR_fe_base
    feasible_nif = bool(kR_fe_max >= nif_floor * kR_fe_base - 1e-6)
    kR_mix_joint = None
    kkt_gap = None
    if feasible_nif:
        def solve_x_sub(W_s, k0_s, af_s, lam_s, mu):
            c2 = mu * X
            rhs0 = W_s / (k0_s * k0_s) + c2 * W_s / (af_s * af_s)
            act = rhs0 > lam_s
            xs = np.zeros_like(k0_s)
            if not np.any(act):
                return xs
            k0a, afa, Wa = k0_s[act], af_s[act], W_s[act]
            xa = np.maximum(np.sqrt(Wa / lam_s) - k0a, np.sqrt(max(c2, 0.0) * Wa / lam_s) - afa)
            xa = np.maximum(xa, 1e-12)
            for _ in range(30):
                d1, d2 = k0a + xa, afa + xa
                g = Wa / (d1 * d1) + c2 * Wa / (d2 * d2) - lam_s
                gp = -2.0 * Wa / (d1 ** 3) - 2.0 * c2 * Wa / (d2 ** 3)
                xn = np.maximum(0.0, xa - g / gp)
                if np.max(np.abs(xn - xa)) <= 1e-14 * (1.0 + np.max(xn)):
                    xa = xn
                    break
                xa = xn
            xs[act] = xa
            return xs

        def solve_lam_sub(du_s, W_s, k0_s, af_s, bud_s, mu):
            if bud_s <= 1e-15:
                return 1e30, np.zeros_like(k0_s)
            def rS(ll):
                return float(np.sum(solve_x_sub(W_s, k0_s, af_s, np.exp(ll), mu) * du_s)) - bud_s
            lo, hi = -25.0, 20.0
            while rS(lo) < 0.0:
                lo -= 10.0
            while rS(hi) > 0.0:
                hi += 10.0
            lam_s = np.exp(brentq(rS, lo, hi, xtol=1e-14, rtol=1e-14))
            return lam_s, solve_x_sub(W_s, k0_s, af_s, lam_s, mu)

        def solve_given_mu(mu):
            lam_all, x_all = solve_lam_sub(du, W_R, k0_eff, a_fe_eff, S_rem_tot, mu)
            if float(np.sum(x_all[mask_Z] * du[mask_Z])) >= S_Z_req - 1e-13:
                return x_all, lam_all, 0.0
            lam_in, x_in = solve_lam_sub(du[mask_Z], W_R[mask_Z], k0_eff[mask_Z], a_fe_eff[mask_Z], S_Z_req, mu)
            lam_out, x_out = solve_lam_sub(du[~mask_Z], W_R[~mask_Z], k0_eff[~mask_Z], a_fe_eff[~mask_Z], max(0.0, S_rem_tot - S_Z_req), mu)
            xc = np.empty_like(u)
            xc[mask_Z] = x_in
            xc[~mask_Z] = x_out
            return xc, lam_out, max(0.0, lam_out - lam_in)

        h_tgt = 1.0 / (nif_floor * kR_fe_base)
        x0, l0, nu0 = solve_given_mu(0.0)
        h0 = X * float(np.sum(w_eff / (a_fe_eff + x0)))
        if h0 <= h_tgt:
            xs, lams, nus, mus = x0, l0, nu0, 0.0
        else:
            def rh(lm):
                xt, _, _ = solve_given_mu(np.exp(lm))
                return X * float(np.sum(w_eff / (a_fe_eff + xt))) - h_tgt
            lo_m, hi_m = -25.0, 20.0
            while rh(lo_m) < 0.0:
                lo_m -= 10.0
            while rh(hi_m) > 0.0:
                hi_m += 10.0
            mus = np.exp(brentq(rh, lo_m, hi_m, xtol=1e-13, rtol=1e-13))
            xs, lams, nus = solve_given_mu(mus)
        f_p = float(np.sum(w_eff / (k0_eff + xs)))
        h_v = X * float(np.sum(w_eff / (a_fe_eff + xs)))
        S_v = float(np.sum(xs * du))
        SZ_v = float(np.sum(xs[mask_Z] * du[mask_Z]))
        g_d = f_p + lams * (S_v - S_rem_tot) + nus * (S_Z_req - SZ_v) + mus * (h_v - (h_tgt if mus > 0.0 else h_v))
        kR_mix_joint = float(1.0 / f_p)
        kkt_gap = float(abs(f_p - g_d) / f_p)

    return {
        "dZ_pct": float(100.0 * dZ),
        "feasible_trk": True,
        "feasible_nif": feasible_nif,
        "Z_plus_tail_frac_pct": float(100.0 * (S_Z_req + S_lock) / S_tot),
        "kappa_R_pureFe_max": float(kR_fe_max),
        "pureFe_max_ratio": float(kR_fe_max / kR_fe_base),
        "kappa_R_mix_Zonly": float(kR_mix_Zonly),
        "kappa_R_mix_Z_plus_NIF": kR_mix_joint,
        "duality_gap": kkt_gap,
    }


def exact_box_water_filling(du, W_R, k0, lb, ub, budget):
    """
    Exact single-multiplier KKT solver for box-constrained water-filling:
      min_{lb <= x <= ub, sum(x * du) <= budget} sum(W_R * du / (k0 + x)).
    Unique global optimum: x*(u) = clip(C* sqrt(W_R(u)) - k0(u), lb(u), ub(u)).
    """
    sqrtW = np.sqrt(np.maximum(W_R, 0.0))

    def x_of_C(C):
        return np.clip(C * sqrtW - k0, lb, ub)

    def resid(C):
        return float(np.sum(x_of_C(C) * du)) - budget

    if resid(0.0) >= 0.0:
        return lb.copy(), 0.0
    if np.all(np.isfinite(ub)) and float(np.sum(ub * du)) <= budget:
        return ub.copy(), np.inf
    C_hi = max(float(np.max((k0 + np.where(np.isfinite(ub), ub, lb)) / np.maximum(sqrtW, 1e-30))) * 0.01, 100.0)
    while resid(C_hi) < 0.0:
        C_hi *= 2.0
    C_star = brentq(resid, 0.0, C_hi, xtol=1e-14, rtol=1e-14)
    return x_of_C(C_star), float(C_star)


def solve_box_kkt_2mult(du, W_R, k0, a_fe, X, lb, ub, budget, kR_fe_target=0.0):
    """
    Exact 2-multiplier KKT solver with exact KKT stationarity and strong-duality
    certificate for box-constrained solar-BCZ optimization with an optional pure-Fe
    NIF floor kappa_{R,Fe} >= kR_fe_target:
      min_{lb <= x <= ub} sum(W_R * du / (k0 + x))
      s.t. sum(x * du) <= budget,
           X * sum(W_R * du / (a_fe + x)) <= 1 / kR_fe_target (if kR_fe_target > 0).
    """
    w_eff = W_R * du
    fin_ub = np.isfinite(ub)
    ub_safe = np.where(fin_ub, ub, 0.0)

    def solve_x(lam, mu):
        c2 = mu * X
        g_lb = W_R / ((k0 + lb) ** 2) + c2 * W_R / ((a_fe + lb) ** 2) - lam
        x = lb.copy()
        need_up = g_lb > 0.0
        if not np.any(need_up):
            return x
        at_ub = np.zeros_like(W_R, dtype=bool)
        idx_f = fin_ub & need_up
        if np.any(idx_f):
            g_ub = W_R[idx_f] / ((k0[idx_f] + ub_safe[idx_f]) ** 2) + c2 * W_R[idx_f] / ((a_fe[idx_f] + ub_safe[idx_f]) ** 2) - lam
            hit = g_ub >= 0.0
            where_f = np.where(idx_f)[0]
            at_ub[where_f[hit]] = True
            x[at_ub] = ub_safe[at_ub]
        interior = need_up & (~at_ub)
        if not np.any(interior):
            return x
        k0a, afa, Wa, lba = k0[interior], a_fe[interior], W_R[interior], lb[interior]
        fin_a, uba_safe = fin_ub[interior], ub_safe[interior]
        xa = np.maximum(np.sqrt(Wa / lam) - k0a, np.sqrt(max(c2, 0.0) * Wa / lam) - afa)
        xa = np.where(fin_a, np.clip(xa, lba, uba_safe), np.maximum(xa, lba))
        lo_n = lba.copy()
        hi_n = np.where(fin_a, uba_safe, np.maximum(xa * 2.0 + 1.0, np.sqrt(Wa * (1.0 + c2) / lam) + 1.0))
        for _ in range(25):
            g_hi = Wa / ((k0a + hi_n) ** 2) + c2 * Wa / ((afa + hi_n) ** 2) - lam
            still = (~fin_a) & (g_hi > 0.0)
            if not np.any(still):
                break
            hi_n[still] *= 2.0
        for _ in range(80):
            d1, d2 = k0a + xa, afa + xa
            g = Wa / (d1 * d1) + c2 * Wa / (d2 * d2) - lam
            gp = -2.0 * Wa / (d1 ** 3) - 2.0 * c2 * Wa / (d2 ** 3)
            lo_n = np.where(g > 0.0, xa, lo_n)
            hi_n = np.where(g < 0.0, xa, hi_n)
            xn = xa - g / gp
            bad = (xn <= lo_n) | (xn >= hi_n)
            xn = np.where(bad, 0.5 * (lo_n + hi_n), xn)
            if np.all(np.abs(xn - xa) <= 1e-15 * np.maximum(1e-30, np.minimum(d1, d2))):
                xa = xn
                break
            xa = xn
        x[interior] = xa
        return x

    def solve_lam(mu):
        def rS(ll):
            return float(np.sum(solve_x(np.exp(ll), mu) * du)) - budget
        lo, hi = -25.0, 20.0
        while rS(lo) < 0.0:
            lo -= 10.0
        while rS(hi) > 0.0:
            hi += 10.0
        lam = np.exp(brentq(rS, lo, hi, xtol=1e-14, rtol=1e-14))
        return lam, solve_x(lam, mu)

    lam0, x0 = solve_lam(0.0)
    h0 = X * float(np.sum(w_eff / (a_fe + x0)))
    if kR_fe_target <= 0.0 or h0 <= 1.0 / kR_fe_target:
        lams, mus, xs = lam0, 0.0, x0
    else:
        h_tgt = 1.0 / kR_fe_target
        def rh(lm):
            _, xt = solve_lam(np.exp(lm))
            return X * float(np.sum(w_eff / (a_fe + xt))) - h_tgt
        lo_m, hi_m = -25.0, 20.0
        while rh(lo_m) < 0.0:
            lo_m -= 10.0
        while rh(hi_m) > 0.0:
            hi_m += 10.0
        mus = np.exp(brentq(rh, lo_m, hi_m, xtol=1e-13, rtol=1e-13))
        lams, xs = solve_lam(mus)

    f_p = float(np.sum(w_eff / (k0 + xs)))
    h_v = X * float(np.sum(w_eff / (a_fe + xs)))
    S_v = float(np.sum(xs * du))
    grad_L = -W_R / ((k0 + xs) ** 2) - mus * X * W_R / ((a_fe + xs) ** 2) + lams
    at_lb = xs <= lb + 1e-15 * np.maximum(1e-30, np.minimum(k0 + lb, a_fe + lb))
    at_ub = fin_ub & (xs >= ub_safe - 1e-15 * np.maximum(1e-30, np.minimum(k0 + ub_safe, a_fe + ub_safe)))
    free = (~at_lb) & (~at_ub)
    stat_err = max(
        float(np.max(np.abs(grad_L[free]) / lams)) if np.any(free) else 0.0,
        float(np.max(np.maximum(0.0, -grad_L[at_lb & (~at_ub)]) / lams)) if np.any(at_lb & (~at_ub)) else 0.0,
        float(np.max(np.maximum(0.0, grad_L[at_ub & (~at_lb)]) / lams)) if np.any(at_ub & (~at_lb)) else 0.0,
    )
    h_tgt_use = 1.0 / kR_fe_target if mus > 0.0 else h_v
    g_d = f_p + lams * (S_v - budget) + mus * (h_v - h_tgt_use)
    return {
        "x": xs,
        "kappa_R_mix": float(1.0 / f_p),
        "kappa_R_pureFe": float(1.0 / h_v),
        "lambda_TRK": float(lams),
        "mu_NIF": float(mus),
        "S_rel_err": float(abs(S_v - budget) / budget),
        "kkt_stationarity_err": float(stat_err),
        "duality_gap": float(abs(f_p - g_d) / f_p),
    }


def cvxpy_box_check(du, W_R, k0, lb, ub, budget):
    """Independent CVXPY (CLARABEL) cross-check for box-constrained solar-BCZ water-filling."""
    w_eff = W_R * du
    fixed = np.isfinite(ub) & (np.abs(ub - lb) <= 1e-15 * (1.0 + np.abs(lb)))
    free = ~fixed
    bud_free = budget - float(np.sum(lb[fixed] * du[fixed]))
    const_obj = float(np.sum(w_eff[fixed] / (k0[fixed] + lb[fixed])))
    xf = cp.Variable(int(np.sum(free)))
    cons = [du[free] @ xf <= bud_free, xf >= lb[free]]
    fin_f = np.isfinite(ub[free])
    if np.any(fin_f):
        cons.append(xf[fin_f] <= ub[free][fin_f])
    prob = cp.Problem(cp.Minimize(cp.sum(cp.multiply(w_eff[free], cp.inv_pos(k0[free] + xf)))), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    return float(1.0 / (const_obj + prob.value)), prob.status


def cvxpy_water_filling_check(u, W_R, kappa_0, budget_X_S):
    """Independent convex optimization cross-check using CVXPY (CLARABEL) on trapezoidal weights."""
    du = np.zeros_like(u)
    du[0] = 0.5 * (u[1] - u[0])
    du[-1] = 0.5 * (u[-1] - u[-2])
    du[1:-1] = 0.5 * (u[2:] - u[:-2])
    w_eff = W_R * du
    dk = cp.Variable(len(u), nonneg=True)
    obj = cp.Minimize(cp.sum(cp.multiply(w_eff, cp.inv_pos(kappa_0 + dk))))
    prob = cp.Problem(obj, [du @ dk <= budget_X_S])
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    return float(1.0 / prob.value), dk.value


def load_pauli_f2p1s_from_part1():
    """
    Load exact Pauli-blocked |f(2p->1s)| and |f(3p->1s)| values computed in Part 1
    (part1_atomic_audit.json), with fallback constants verified against Part 1.
    """
    vals = {
        "Fe17_core_f2p1s": 0.10882146467976074,
        "Fe17_core_f3p1s": 0.01915095,
        "Fe15_Na_3s_f2p1s": 0.1047710,
        "Fe15_Na_3p_f2p1s": 0.1046640,
        "Fe15_Na_3p_f3p1s": 0.0170230,
        "Fe16_Ne_full_f2p1s": 0.1043600,
        "Fe17_F_full_f2p1s": 0.1074660,
        "Fe17_F_2s12p6_f2p1s": 0.1065620,
        "Fe18_O_full_f2p1s": 0.1105410,
        "Fe19_N_full_f2p1s": 0.1135680,
        "Fe20_C_full_f2p1s": 0.1165280,
        "Hyd_Z26_f2p1s": 0.13873223930932488,
        "source": "fallback",
    }
    if os.path.isfile(P1_JSON):
        with open(P1_JSON) as f:
            d1 = json.load(f)
        if "pauli_k_to_lm_budget" in d1:
            tbl = {row["config"]: row for row in d1["pauli_k_to_lm_budget"]["charge_state_table"]}
            vals["Fe17_core_f2p1s"] = float(tbl["Fe16+_Ne_core9"]["abs_f_2p_1s_L"])
            vals["Fe17_core_f3p1s"] = float(tbl["Fe16+_Ne_core9"]["abs_f_3p_1s_L"])
            vals["Fe15_Na_3s_f2p1s"] = float(tbl["Fe15+_Na_3s_full"]["abs_f_2p_1s_L"])
            vals["Fe15_Na_3p_f2p1s"] = float(tbl["Fe15+_Na_3p_full"]["abs_f_2p_1s_L"])
            vals["Fe15_Na_3p_f3p1s"] = float(tbl["Fe15+_Na_3p_full"]["abs_f_3p_1s_L"])
            vals["Fe16_Ne_full_f2p1s"] = float(tbl["Fe16+_Ne_full"]["abs_f_2p_1s_L"])
            vals["Fe17_F_full_f2p1s"] = float(tbl["Fe17+_F_full"]["abs_f_2p_1s_L"])
            vals["Fe17_F_2s12p6_f2p1s"] = float(tbl["Fe17+_F_2s12p6"]["abs_f_2p_1s_L"])
            vals["Fe18_O_full_f2p1s"] = float(tbl["Fe18+_O_full"]["abs_f_2p_1s_L"])
            vals["Fe19_N_full_f2p1s"] = float(tbl["Fe19+_N_full"]["abs_f_2p_1s_L"])
            vals["Fe20_C_full_f2p1s"] = float(tbl["Fe20+_C_full"]["abs_f_2p_1s_L"])
            vals["Hyd_Z26_f2p1s"] = float(tbl["Hydrogenic_Z26"]["abs_f_2p_1s_L"])
            vals["source"] = "part1_atomic_audit.json"
    return vals


def saha_fe_ionization_bcz(T_eV, ne_cm3, pauli_vals):
    """
    Saha ionization equilibrium for Fe (Fe14+..Fe21+) using NIST ionization potentials,
    Stewart-Pyatt IPD in a solar H/He plasma (z* ~ 1.15), and thermal 2s -> 2p L-shell
    excitation weights, returning <Zbar>, <N_LM>, <n_2p>, and Pauli-corrected <N_eff>.
    """
    I_fe = [456.2, 489.3, 1262.7, 1357.8, 1456.0, 1582.0, 1687.0]  # Fe14+ -> Fe21+ (NIST eV)
    q_vals = [14, 15, 16, 17, 18, 19, 20, 21]
    g_fe = [
        1.0,                                                      # Fe14+ (3s2)
        2.0 + 6.0 * np.exp(-36.0 / T_eV) + 10.0 * np.exp(-85.0 / T_eV),  # Fe15+ (Na-like)
        1.0,                                                      # Fe16+ (Ne-like)
        6.0 + 2.0 * np.exp(-132.0 / T_eV),                        # Fe17+ (F-like)
        15.0 + 12.0 * np.exp(-135.0 / T_eV) + 1.0 * np.exp(-270.0 / T_eV),  # Fe18+ (O-like)
        20.0 + 30.0 * np.exp(-140.0 / T_eV) + 6.0 * np.exp(-280.0 / T_eV),  # Fe19+ (N-like)
        15.0 + 40.0 * np.exp(-145.0 / T_eV) + 15.0 * np.exp(-290.0 / T_eV), # Fe20+ (C-like)
        6.0 + 30.0 * np.exp(-150.0 / T_eV),                       # Fe21+ (B-like)
    ]
    n2p_per_q = [
        6.0, 6.0, 6.0,
        (5.0 * 6.0 + 6.0 * 2.0 * np.exp(-132.0 / T_eV)) / g_fe[3],
        (4.0 * 15.0 + 5.0 * 12.0 * np.exp(-135.0 / T_eV) + 6.0 * np.exp(-270.0 / T_eV)) / g_fe[4],
        (3.0 * 20.0 + 4.0 * 30.0 * np.exp(-140.0 / T_eV) + 5.0 * 6.0 * np.exp(-280.0 / T_eV)) / g_fe[5],
        (2.0 * 15.0 + 3.0 * 40.0 * np.exp(-145.0 / T_eV) + 4.0 * 15.0 * np.exp(-290.0 / T_eV)) / g_fe[6],
        (1.0 * 6.0 + 2.0 * 30.0 * np.exp(-150.0 / T_eV)) / g_fe[7],
    ]
    n3p_per_q = [0.0, (6.0 * np.exp(-36.0 / T_eV)) / g_fe[1], 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    f2p1s_per_q = [
        pauli_vals["Fe15_Na_3s_f2p1s"],
        pauli_vals["Fe15_Na_3s_f2p1s"],
        pauli_vals["Fe16_Ne_full_f2p1s"],
        pauli_vals["Fe17_F_full_f2p1s"],
        pauli_vals["Fe18_O_full_f2p1s"],
        pauli_vals["Fe19_N_full_f2p1s"],
        pauli_vals["Fe20_C_full_f2p1s"],
        pauli_vals["Fe20_C_full_f2p1s"],
    ]

    lam_e3 = (H_PLANCK**2 / (2.0 * np.pi * M_E * T_eV * EV_ERG)) ** 1.5
    zstar = 1.15  # H/He solar mixture average z* = <Z^2>/<Z>
    lam_D = np.sqrt(T_eV * EV_ERG / (4.0 * np.pi * ne_cm3 * E_CHG**2 * (zstar + 1.0)))
    ratios = [1.0]
    for idx, q in enumerate(q_vals[:-1]):
        Z_eff = q + 1.0
        K_sp = Z_eff * E_CHG**2 / (lam_D * T_eV * EV_ERG)
        ipd_sp = (T_eV / (2.0 * (zstar + 1.0))) * ((3.0 * (zstar + 1.0) * K_sp + 1.0) ** (2.0 / 3.0) - 1.0)
        I_eff = max(0.0, I_fe[idx] - ipd_sp)
        fac = (2.0 * g_fe[idx + 1] / g_fe[idx]) / (ne_cm3 * lam_e3) * np.exp(-I_eff / T_eV)
        ratios.append(ratios[-1] * fac)
    fracs = np.array(ratios) / np.sum(ratios)

    zbar = float(sum(q * f for q, f in zip(q_vals, fracs)))
    nlm_bar = 24.0 - zbar
    n2p_bar = float(sum(n2p * f for n2p, f in zip(n2p_per_q, fracs)))
    n3p_bar = float(sum(n3p * f for n3p, f in zip(n3p_per_q, fracs)))
    dN_pauli_2p = float(sum(f * n2p * f2 for f, n2p, f2 in zip(fracs, n2p_per_q, f2p1s_per_q)))
    dN_pauli_3p = float(sum(f * n3p * pauli_vals["Fe15_Na_3p_f3p1s"] for f, n3p in zip(fracs, n3p_per_q)))
    dN_pauli = dN_pauli_2p + dN_pauli_3p
    return {
        "T_eV": float(T_eV),
        "ne_cm3": float(ne_cm3),
        "Zbar": zbar,
        "N_LM_avg": float(nlm_bar),
        "n_2p_avg": n2p_bar,
        "n_3p_avg": n3p_bar,
        "f2p1s_weighted_avg": float(dN_pauli_2p / max(n2p_bar, 1e-30)),
        "dN_Pauli_avg": dN_pauli,
        "N_eff_avg": float(nlm_bar + dN_pauli),
        "ion_fractions": {f"Fe{q}+": float(f) for q, f in zip(q_vals, fracs)},
    }


def build_solar_bcz_mixture(u, T_eV=187.9, rho_gcc=0.187, abundance_set="AGSS09", N_eff_pauli_base=8.044107):
    """
    Construct a calibrated monochromatic opacity model of the solar convection-zone
    boundary (T = 2.18 MK = 187.9 eV, rho = 0.187 g/cm^3, n_e ~ 9.7e22 cm^-3) for all
    10 dominant elements (H, He, C, N, O, Ne, Mg, Si, S, Fe) using AGSS09 or AAG21 mass
    fractions (Buldgen et al. 2025, arXiv:2504.06891).

    Returns BOTH:
      - kappa_tot_base_orig75: original Round 1 synthetic baseline (N=7.5 raw Fe budget),
      - kappa_tot_base_pauli:  Pauli-consistent thermal-TRK synthetic baseline whose
        stimulated-emission-corrected Fe bound opacity satisfies
        int_0^inf kappa_Fe_net_base(u) du = S_TRK(N_eff_pauli_base).
    """
    if abundance_set == "AGSS09":
        elements = [
            ("H",   1,  1.0079, 0.7381),
            ("He",  2,  4.0026, 0.2485),
            ("C",   6, 12.0110, 2.36e-3),
            ("N",   7, 14.0070, 6.93e-4),
            ("O",   8, 15.9990, 5.73e-3),
            ("Ne", 10, 20.1800, 1.26e-3),
            ("Mg", 12, 24.3050, 7.08e-4),
            ("Si", 14, 28.0850, 6.65e-4),
            ("S",  16, 32.0600, 3.09e-4),
            ("Fe", 26, 55.8450, 1.24e-3),
        ]
    else:  # AAG21
        elements = [
            ("H",   1,  1.0079, 0.7438),
            ("He",  2,  4.0026, 0.2423),
            ("C",   6, 12.0110, 2.53e-3),
            ("N",   7, 14.0070, 7.11e-4),
            ("O",   8, 15.9990, 5.78e-3),
            ("Ne", 10, 20.1800, 1.78e-3),
            ("Mg", 12, 24.3050, 6.46e-4),
            ("Si", 14, 28.0850, 6.72e-4),
            ("S",  16, 32.0600, 3.16e-4),
            ("Fe", 26, 55.8450, 1.32e-3),
        ]

    ne_cm3 = 0.0
    for name, Z, A, Xi in elements:
        ni = rho_gcc * Xi / (A * M_U)
        Zbar = Z if Z <= 2 else (Z - 0.5 if Z <= 10 else (Z - 1.5 if Z <= 16 else 16.8))
        ne_cm3 += Zbar * ni

    E_eV = u * T_eV
    stim = -np.expm1(-u)  # 1 - exp(-u)

    # 1. Collective-corrected Thomson scattering (Boercker 1987 factor ~0.87 at BCZ)
    kappa_scatt = 0.87 * (ne_cm3 / rho_gcc) * SIGMA_T * np.ones_like(u)

    # 2. Free-free absorption + K-shell BF/BB for C..S
    nu = (E_eV * EV_ERG) / H_PLANCK
    ff_pref = (4.0 * E_CHG**6 / (3.0 * M_E * H_PLANCK * C_LIGHT)) * np.sqrt(2.0 * np.pi / (3.0 * M_E * T_eV * EV_ERG))
    g_ff = np.maximum(1.0, (np.sqrt(3.0) / np.pi) * np.log(4.0 / (1.781 * np.maximum(u, 1e-4)) + np.e))

    kappa_ff_bg = np.zeros_like(u)
    kappa_ff_fe = np.zeros_like(u)
    kappa_bf_bg = np.zeros_like(u)

    metal_shells = {
        "C":  ([392.1, 490.0], [1, 2, 1], 11.0),
        "N":  ([552.1, 667.0], [1, 2, 1], 14.0),
        "O":  ([739.3, 871.4], [1, 2, 1], 18.0),
        "Ne": ([1195.8, 1362.2], [1, 2, 1], 28.0),
        "Mg": ([1761.8, 1962.7], [1, 2, 1], 40.0),
        "Si": ([2437.6, 2673.2], [1, 2, 1], 55.0),
        "S":  ([3223.8, 3494.2], [1, 2, 1], 72.0),
    }
    SIG_K_PREF = (64.0 * np.pi * (1.0 / 137.035999) * (5.291772e-9)**2) / (3.0 * np.sqrt(3.0))

    for name, Z, A, Xi in elements:
        ni_over_rho = Xi / (A * M_U)
        if name == "Fe":
            Zbar_fe = 16.8
            kappa_ff_fe = ni_over_rho * ff_pref * ne_cm3 * (Zbar_fe**2) * g_ff / (nu**3) * stim
            continue
        if name in ["H", "He"]:
            Zbar = float(Z)
            kappa_ff_bg += ni_over_rho * ff_pref * ne_cm3 * (Zbar**2) * g_ff / (nu**3) * stim
            continue

        I_pair, _, _ = metal_shells[name]
        a_ion = (3.0 * (Z - 1.0) / (4.0 * np.pi * ne_cm3)) ** (1.0 / 3.0)
        ipd_K = 1.5 * (Z - 1.0) * (E_CHG**2 / a_ion) / EV_ERG
        lam_e3 = (H_PLANCK**2 / (2.0 * np.pi * M_E * T_eV * EV_ERG)) ** 1.5
        r1 = (2.0 * 2.0 / 1.0) / (ne_cm3 * lam_e3) * np.exp(-max(0.0, I_pair[0] - ipd_K) / T_eV)
        r2 = r1 * (2.0 * 1.0 / 2.0) / (ne_cm3 * lam_e3) * np.exp(-max(0.0, I_pair[1] - ipd_K) / T_eV)
        f_he = 1.0 / (1.0 + r1 + r2)
        f_h  = r1 / (1.0 + r1 + r2)
        f_bare = r2 / (1.0 + r1 + r2)

        Zbar = (Z - 2.0) * f_he + (Z - 1.0) * f_h + Z * f_bare
        kappa_ff_bg += ni_over_rho * ff_pref * ne_cm3 * (Zbar**2) * g_ff / (nu**3) * stim

        I_he_eff = max(10.0, I_pair[0] - ipd_K)
        I_h_eff  = max(10.0, I_pair[1] - ipd_K)
        sig_bf = np.zeros_like(u)
        m_he = E_eV >= I_he_eff
        sig_bf[m_he] += 2.0 * f_he * SIG_K_PREF * (0.82 / ((Z - 0.3)**2)) * ((I_he_eff / E_eV[m_he]) ** 3)
        m_h = E_eV >= I_h_eff
        sig_bf[m_h]  += 1.0 * f_h  * SIG_K_PREF * (0.80 / (Z**2)) * ((I_h_eff / E_eV[m_h]) ** 3)

        def add_lorentz_line(E0_eV, f_osc, width_eV):
            phi_nu = (H_PLANCK / (np.pi * width_eV * EV_ERG)) / (1.0 + ((E_eV - E0_eV) / width_eV) ** 2)
            return (np.pi * E_CHG**2 / (M_E * C_LIGHT)) * f_osc * phi_nu

        w_line = 3.5 * (Z / 8.0) ** 0.5
        sig_bb = f_h * add_lorentz_line(0.75 * I_pair[1], 0.4162, w_line) \
               + f_h * add_lorentz_line(0.889 * I_pair[1], 0.0791, w_line * 1.6) \
               + f_he * add_lorentz_line(0.76 * I_pair[0], 0.72, w_line)
        kappa_bf_bg += ni_over_rho * (sig_bf + sig_bb) * stim

    # 3. Baseline Fe XVI-XIX L+M spectrum (M-shell 6%, L-shell UTA BB 52%, L-shell BF 42%)
    X_Fe = [Xi for n, _, _, Xi in elements if n == "Fe"][0]
    A_Fe = 55.845
    S_Fe_75 = trk_budget_cm2g(A_Fe, T_eV, 7.5)
    S_Fe_pauli = trk_budget_cm2g(A_Fe, T_eV, N_eff_pauli_base)

    shape_M = np.where(E_eV >= 240.0, (240.0 / np.maximum(E_eV, 240.0)) ** 3, 0.0)
    shape_M /= np.trapezoid(shape_M, u)

    shape_BB = (
        0.55 * np.exp(-0.5 * ((E_eV - 855.0) / 48.0) ** 2)
        + 0.25 * np.exp(-0.5 * ((E_eV - 995.0) / 55.0) ** 2)
        + 0.20 * np.exp(-0.5 * ((E_eV - 1135.0) / 55.0) ** 2)
    )
    shape_BB /= np.trapezoid(shape_BB, u)

    shape_BF = (
        0.45 * np.where(E_eV >= 1170.0, (1170.0 / np.maximum(E_eV, 1170.0)) ** 3.1, 0.0)
        + 0.35 * np.where(E_eV >= 1300.0, (1300.0 / np.maximum(E_eV, 1300.0)) ** 3.1, 0.0)
        + 0.20 * np.where(E_eV >= 1450.0, (1450.0 / np.maximum(E_eV, 1450.0)) ** 3.1, 0.0)
    )
    shape_BF /= np.trapezoid(shape_BF, u)

    shape_tot = 0.06 * shape_M + 0.52 * shape_BB + 0.42 * shape_BF

    # Original Round-1 synthetic baseline (raw absorption normalized to N_LM = 7.5)
    kappa_Fe_abs_orig75 = S_Fe_75 * shape_tot
    kappa_Fe_net_orig75 = kappa_Fe_abs_orig75 * stim

    # Pauli-consistent thermal-TRK synthetic baseline: int kappa_Fe_net_pauli du = S_TRK(N_eff_pauli_base)
    shape_net = shape_tot * stim
    shape_net /= np.trapezoid(shape_net, u)
    kappa_Fe_net_pauli = S_Fe_pauli * shape_net

    kappa_fe_nonabs_pure = (kappa_ff_fe / X_Fe) + (0.87 * (16.5 / (A_Fe * M_U)) * SIGMA_T)
    kappa_Fe_pure_orig75 = kappa_fe_nonabs_pure + kappa_Fe_net_orig75
    kappa_Fe_pure_pauli = kappa_fe_nonabs_pure + kappa_Fe_net_pauli

    kappa_bg = kappa_scatt + kappa_ff_bg + kappa_bf_bg
    kappa_0 = kappa_bg + kappa_ff_fe
    kappa_tot_base_orig75 = kappa_0 + X_Fe * kappa_Fe_net_orig75
    kappa_tot_base_pauli = kappa_0 + X_Fe * kappa_Fe_net_pauli

    return {
        "abundance_set": abundance_set,
        "T_eV": T_eV,
        "rho_gcc": rho_gcc,
        "ne_cm3": float(ne_cm3),
        "X_Fe": float(X_Fe),
        "N_eff_pauli_base": float(N_eff_pauli_base),
        "S_Fe_75_pure": float(S_Fe_75),
        "S_Fe_pauli_pure": float(S_Fe_pauli),
        "kappa_bg": kappa_bg,
        "kappa_0": kappa_0,
        "kappa_fe_nonabs_pure": kappa_fe_nonabs_pure,
        "kappa_Fe_abs_orig75": kappa_Fe_abs_orig75,
        "kappa_Fe_net_orig75": kappa_Fe_net_orig75,
        "kappa_Fe_net_pauli": kappa_Fe_net_pauli,
        "kappa_Fe_pure_orig75": kappa_Fe_pure_orig75,
        "kappa_Fe_pure_pauli": kappa_Fe_pure_pauli,
        "kappa_tot_base_orig75": kappa_tot_base_orig75,
        "kappa_tot_base_pauli": kappa_tot_base_pauli,
        "stim": stim,
    }


def run_all_part2():
    t0 = time.time()
    results = {}
    pauli = load_pauli_f2p1s_from_part1()
    f2p1s_core = pauli["Fe17_core_f2p1s"]
    N_eff_nom_5 = 7.5 + 5.0 * f2p1s_core
    N_eff_nom_55 = 7.5 + 5.5 * f2p1s_core
    N_eff_Ne_core = 8.0 + 6.0 * f2p1s_core
    N_eff_Ne_full = 8.0 + 6.0 * pauli["Fe16_Ne_full_f2p1s"]
    N_eff_Ne_hyd = 8.0 + 6.0 * pauli["Hyd_Z26_f2p1s"]
    N_eff_F_full = 7.0 + 5.0 * pauli["Fe17_F_full_f2p1s"]
    N_eff_F_exc = 7.0 + 6.0 * pauli["Fe17_F_2s12p6_f2p1s"]
    N_eff_O_full = 6.0 + 4.0 * pauli["Fe18_O_full_f2p1s"]
    N_eff_Na_3p = 9.0 + 6.0 * pauli["Fe15_Na_3p_f2p1s"] + pauli["Fe15_Na_3p_f3p1s"]

    print(f"[2.0] Loaded Pauli |f(2p->1s)| from {pauli['source']}: Fe17+ core = {f2p1s_core:.6f}, "
          f"Ne fullSCF = {pauli['Fe16_Ne_full_f2p1s']:.6f}, F fullSCF = {pauli['Fe17_F_full_f2p1s']:.6f}, "
          f"O fullSCF = {pauli['Fe18_O_full_f2p1s']:.6f}")
    results["pauli_inputs"] = pauli

    # 1. Exact Bernstein & Dyson (2003) limiting-case check (kappa_0 -> 0)
    print("\n[2.1] Verifying Bernstein & Dyson (2003) exact limit...")
    u = np.linspace(0.02, 40.0, 2000)
    W_R = rosseland_weight(u)
    int_W = float(np.trapezoid(W_R, u))
    int_sqrtW = float(np.trapezoid(np.sqrt(W_R), u))
    S_test = 100.0
    _, kR_wf, _ = exact_water_filling(u, W_R, np.full_like(u, 1e-12), S_test)
    kR_bd_exact = S_test / (int_sqrtW ** 2)
    bd_err = abs(kR_wf - kR_bd_exact) / kR_bd_exact
    print(f"  int W_R du = {int_W:.12f}, (int sqrt(W_R))^2 = {int_sqrtW**2:.10f}, BD rel_err = {bd_err:.2e}")
    results["bernstein_dyson_limit"] = {
        "int_W_R": int_W,
        "int_sqrt_W_R": int_sqrtW,
        "BD_denom_sq": float(int_sqrtW ** 2),
        "wf_kappa_R": float(kR_wf),
        "exact_BD_kappa_R": float(kR_bd_exact),
        "rel_err": float(bd_err),
    }

    # 2. Saha Fe charge-state check at solar BCZ & Z-machine reference densities
    print("\n[2.2] Computing Saha Fe ionization balance (T=187.9 eV) with thermal 2s->2p excitation...")
    saha_bcz = saha_fe_ionization_bcz(187.9, 9.71e22, pauli)
    saha_z = saha_fe_ionization_bcz(187.9, 3.10e22, pauli)
    print(f"  Solar BCZ (ne=9.71e22): Zbar={saha_bcz['Zbar']:.2f}, <N_LM>={saha_bcz['N_LM_avg']:.2f}, "
          f"<n_2p>={saha_bcz['n_2p_avg']:.2f}, dN_Pauli={saha_bcz['dN_Pauli_avg']:.3f}, <N_eff>={saha_bcz['N_eff_avg']:.3f}")
    print(f"  Z-ref     (ne=3.10e22): Zbar={saha_z['Zbar']:.2f}, <N_LM>={saha_z['N_LM_avg']:.2f}, "
          f"<n_2p>={saha_z['n_2p_avg']:.2f}, dN_Pauli={saha_z['dN_Pauli_avg']:.3f}, <N_eff>={saha_z['N_eff_avg']:.3f}")
    results["saha_fe_bcz"] = {"solar_bcz_ne9p7e22": saha_bcz, "z_ref_ne3p1e22": saha_z}

    # 3. Solar-BCZ Multi-Component Variational Water-Filling Bounds (AGSS09 & AAG21)
    print("\n[2.3] Computing Pauli-corrected solar-BCZ variational ceilings (AGSS09 & AAG21)...")
    budget_cases = [
        ("O_like_Fe18+_fullSCF",         6.0, 4.0, pauli["Fe18_O_full_f2p1s"], N_eff_O_full,  "O-like Fe18+ (1s2 2s2 2p4)"),
        ("Round1_uncorr_N7.5",           7.5, 0.0, 0.0,                        7.5,           "Legacy Round-1 (omitted Pauli blocking)"),
        ("F_like_Fe17+_fullSCF",         7.0, 5.0, pauli["Fe17_F_full_f2p1s"], N_eff_F_full,  "F-like Fe17+ (1s2 2s2 2p5)"),
        ("F_like_Fe17+_2s12p6",          7.0, 6.0, pauli["Fe17_F_2s12p6_f2p1s"], N_eff_F_exc, "F-like Fe17+ excited (1s2 2s 2p6)"),
        ("Saha_BCZ_mix_ne9p7e22",        saha_bcz["N_LM_avg"], saha_bcz["n_2p_avg"], saha_bcz["f2p1s_weighted_avg"], saha_bcz["N_eff_avg"], "Saha BCZ mix (ne=9.7e22)"),
        ("BCZ_nom_7.5_n2p5.0_Fe17core",  7.5, 5.0, f2p1s_core,                 N_eff_nom_5,   "Nominal BCZ (N_LM=7.5, n_2p=5.0, Fe17+ core)"),
        ("BCZ_nom_7.5_n2p5.5_Fe17core",  7.5, 5.5, f2p1s_core,                 N_eff_nom_55,  "Nominal BCZ (N_LM=7.5, n_2p=5.5, Fe17+ core)"),
        ("Ne_like_Fe16+_fullSCF",        8.0, 6.0, pauli["Fe16_Ne_full_f2p1s"], N_eff_Ne_full, "Ne-like Fe16+ (1s2 2s2 2p6, full SCF)"),
        ("Ne_like_Fe16+_Fe17core",       8.0, 6.0, f2p1s_core,                 N_eff_Ne_core, "Ne-like Fe16+ (1s2 2s2 2p6, Fe17+ core)"),
        ("Ne_like_Fe16+_HydZ26_UB",      8.0, 6.0, pauli["Hyd_Z26_f2p1s"],     N_eff_Ne_hyd,  "Ne-like Fe16+ (unscreened Hyd Z=26 UB)"),
        ("Na_like_Fe15+_3p_fullSCF",     9.0, 6.0, pauli["Fe15_Na_3p_f2p1s"],  N_eff_Na_3p,   "Na-like Fe15+ (1s2 2s2 2p6 3p)"),
    ]

    mix_results = {}
    for ab in ["AGSS09", "AAG21"]:
        m = build_solar_bcz_mixture(u, T_eV=187.9, rho_gcc=0.187, abundance_set=ab, N_eff_pauli_base=N_eff_nom_5)
        kR_noFe = 1.0 / float(np.trapezoid(W_R / m["kappa_0"], u))
        kR_base_orig = 1.0 / float(np.trapezoid(W_R / m["kappa_tot_base_orig75"], u))
        kR_base_pauli = 1.0 / float(np.trapezoid(W_R / m["kappa_tot_base_pauli"], u))
        fe_frac_orig = (kR_base_orig - kR_noFe) / kR_base_orig
        fe_frac_pauli = (kR_base_pauli - kR_noFe) / kR_base_pauli

        shape_net_unit = m["kappa_Fe_net_pauli"] / float(np.trapezoid(m["kappa_Fe_net_pauli"], u))
        wf_scan = []
        for tag, nlm, n2p, f21, neff, desc in budget_cases:
            S_p = trk_budget_cm2g(55.845, m["T_eV"], neff)
            kR_base_sameN = 1.0 / float(np.trapezoid(W_R / (m["kappa_0"] + m["X_Fe"] * S_p * shape_net_unit), u))
            kt_th, kR_th, _ = exact_water_filling(u, W_R, m["kappa_0"], m["X_Fe"] * S_p)
            kt_st, kR_st, _ = exact_water_filling_stim_weighted(u, W_R, m["kappa_0"], m["stim"], m["X_Fe"], S_p)
            # Check K-shell cutoff at BOTH u >= 34.0 (E >= 6.39 keV, Fe K-alpha) and u >= 37.8 (E >= 7.1 keV, Fe K-edge)
            kR_Ka = 1.0 / float(np.trapezoid(W_R / (kt_th + np.where(u >= 34.0, 1e6, 0.0)), u))
            kR_Ke = 1.0 / float(np.trapezoid(W_R / (kt_th + np.where(u >= 37.8, 1e6, 0.0)), u))
            wf_scan.append({
                "tag": tag,
                "description": desc,
                "N_LM": float(nlm),
                "n_2p": float(n2p),
                "abs_f_2p_1s_used": float(f21),
                "dN_Pauli": float(neff - nlm),
                "N_eff": float(neff),
                "S_Fe_pure": float(S_p),
                "kappa_R_base_same_Neff": float(kR_base_sameN),
                "kappa_R_max_thermal_trk": float(kR_th),
                "delta_pct_thermal_vs_orig_base": float(100.0 * (kR_th - kR_base_orig) / kR_base_orig),
                "delta_pct_thermal_vs_pauli_base": float(100.0 * (kR_th - kR_base_pauli) / kR_base_pauli),
                "delta_pct_same_Neff_reshaping": float(100.0 * (kR_th - kR_base_sameN) / kR_base_sameN),
                "kappa_R_max_stim_weighted": float(kR_st),
                "delta_pct_stim_vs_orig_base": float(100.0 * (kR_st - kR_base_orig) / kR_base_orig),
                "delta_pct_stim_vs_pauli_base": float(100.0 * (kR_st - kR_base_pauli) / kR_base_pauli),
                "K_alpha_u_gt_34_shift_pct": float(100.0 * (kR_Ka - kR_th) / kR_th),
                "K_edge_u_gt_37p8_shift_pct": float(100.0 * (kR_Ke - kR_th) / kR_th),
            })

        # Independent CVXPY/CLARABEL cross-check at BOTH nominal BCZ (N_eff=8.044) and Ne-like (N_eff=8.653)
        cvx_checks = {}
        for label_c, neff_c in [("BCZ_nom_8.044", N_eff_nom_5), ("Ne_like_8.653", N_eff_Ne_core)]:
            Sc = trk_budget_cm2g(55.845, m["T_eV"], neff_c)
            _, kR_wf_c, _ = exact_water_filling(u, W_R, m["kappa_0"], m["X_Fe"] * Sc)
            kR_cvx_c, _ = cvxpy_water_filling_check(u, W_R, m["kappa_0"], m["X_Fe"] * Sc)
            cvx_checks[label_c] = {
                "N_eff": float(neff_c),
                "wf_kappa_R": float(kR_wf_c),
                "cvxpy_kappa_R": float(kR_cvx_c),
                "rel_diff": float(abs(kR_wf_c - kR_cvx_c) / kR_wf_c),
            }

        # Band-limited Z-machine vs Pure-Fe NIF scenarios on the Pauli-consistent thermal-TRK baseline!
        E_eV = u * m["T_eV"]
        mask_z_all = (E_eV >= 953.0) & (E_eV <= 1771.0)
        mask_z_bf  = (E_eV >= 1200.0) & (E_eV <= 1771.0)
        mask_subL  = (E_eV >= 250.0) & (E_eV < 953.0)

        kR_Fe_base = 1.0 / float(np.trapezoid(W_R / m["kappa_Fe_pure_pauli"], u))
        K_mix = (W_R / m["kappa_tot_base_pauli"]**2) / float(np.trapezoid(W_R / m["kappa_tot_base_pauli"]**2, u))
        K_fe  = (W_R / m["kappa_Fe_pure_pauli"]**2) / float(np.trapezoid(W_R / m["kappa_Fe_pure_pauli"]**2, u))
        lev_mix = (W_R * (m["X_Fe"] * m["kappa_Fe_net_pauli"]) / m["kappa_tot_base_pauli"]**2) * kR_base_pauli
        lev_fe  = (W_R * m["kappa_Fe_net_pauli"] / m["kappa_Fe_pure_pauli"]**2) * kR_Fe_base

        band_scenarios = []
        S_pauli_target = float(np.trapezoid(m["kappa_Fe_net_pauli"], u))
        for s_name, mask, mult, conserve_trk in [
            ("Zhou26_plus27pct_1200_1771_uncomp",    mask_z_bf,  1.27, False),
            ("Zhou26_plus27pct_1200_1771_TRKcons",   mask_z_bf,  1.27, True),
            ("Bailey15_plus10pct_7_13A_TRKcons",     mask_z_all, 1.10, True),
            ("Bailey15_plus50pct_7_13A_uncomp",      mask_z_all, 1.50, False),
            ("Bailey15_plus50pct_7_13A_TRKcons",     mask_z_all, 1.50, True),
            ("Bailey15_plus100pct_7_13A_uncomp",     mask_z_all, 2.00, False),
            ("Bailey15_plus100pct_7_13A_TRKcons",    mask_z_all, 2.00, True),
            ("Uniform_Fe_plus30pct_allE_uncomp",     np.ones_like(u, dtype=bool), 1.30, False),
            ("Uniform_Fe_plus50pct_allE_uncomp",     np.ones_like(u, dtype=bool), 1.50, False),
        ]:
            k_fe_mod = m["kappa_Fe_net_pauli"].copy()
            k_fe_mod[mask] *= mult
            if conserve_trk:
                k_only_in = np.where(mask, k_fe_mod, 0.0)
                k_only_out = np.where(~mask, k_fe_mod, 0.0)
                alpha_sc = max(0.0, (S_pauli_target - float(np.trapezoid(k_only_in, u))) / max(float(np.trapezoid(k_only_out, u)), 1e-30))
                k_fe_mod[~mask] *= alpha_sc
            kt_mod = m["kappa_0"] + m["X_Fe"] * k_fe_mod
            kfe_pure_mod = m["kappa_fe_nonabs_pure"] + k_fe_mod
            kR_mix_mod = 1.0 / float(np.trapezoid(W_R / kt_mod, u))
            kR_fe_mod  = 1.0 / float(np.trapezoid(W_R / kfe_pure_mod, u))
            band_scenarios.append({
                "scenario": s_name,
                "conserve_TRK": conserve_trk,
                "TRK_ratio": float(np.trapezoid(k_fe_mod, u) / S_pauli_target),
                "d_kR_mix_pct": float(100.0 * (kR_mix_mod - kR_base_pauli) / kR_base_pauli),
                "d_kR_pureFe_pct": float(100.0 * (kR_fe_mod - kR_Fe_base) / kR_Fe_base),
            })

        # Add the reviewer's halfway-blended 1.5x in-band profile (uniform out-of-band rescaling)
        du_loc = np.empty_like(u)
        du_loc[0] = 0.5 * (u[1] - u[0])
        du_loc[-1] = 0.5 * (u[-1] - u[-2])
        du_loc[1:-1] = 0.5 * (u[2:] - u[:-2])
        S_Z_loc = float(np.sum(m["kappa_Fe_net_pauli"][mask_z_all] * du_loc[mask_z_all]))
        S_out_loc = S_pauli_target - S_Z_loc
        kt_in_wf15 = exact_water_filling_weighted(du_loc[mask_z_all], W_R[mask_z_all], m["kappa_0"][mask_z_all], m["X_Fe"] * 1.50 * S_Z_loc)
        k_fe_in_wf15 = (kt_in_wf15 - m["kappa_0"][mask_z_all]) / m["X_Fe"]
        k_fe_half15 = ((S_pauli_target - 1.50 * S_Z_loc) / S_out_loc) * m["kappa_Fe_net_pauli"]
        k_fe_half15[mask_z_all] = 0.5 * (1.50 * m["kappa_Fe_net_pauli"][mask_z_all]) + 0.5 * k_fe_in_wf15
        kR_mix_h15 = 1.0 / float(np.trapezoid(W_R / (m["kappa_0"] + m["X_Fe"] * k_fe_half15), u))
        kR_fe_h15 = 1.0 / float(np.trapezoid(W_R / (m["kappa_fe_nonabs_pure"] + k_fe_half15), u))
        band_scenarios.append({
            "scenario": "Halfway_WF_1p5x_7_13A_TRKcons",
            "conserve_TRK": True,
            "TRK_ratio": float(np.trapezoid(k_fe_half15, u) / S_pauli_target),
            "d_kR_mix_pct": float(100.0 * (kR_mix_h15 - kR_base_pauli) / kR_base_pauli),
            "d_kR_pureFe_pct": float(100.0 * (kR_fe_h15 - kR_Fe_base) / kR_Fe_base),
        })

        # Background-opacity sensitivity scan (bg_scale = 0.80..1.60) for N_eff = 8.044 (BCZ nom) & 8.653 (Ne-like)
        bg_sens = []
        S_nom = trk_budget_cm2g(55.845, m["T_eV"], N_eff_nom_5)
        S_ne  = trk_budget_cm2g(55.845, m["T_eV"], N_eff_Ne_core)
        for bg_sc in [0.80, 1.00, 1.20, 1.40, 1.60]:
            k0_sc = bg_sc * m["kappa_0"]
            kR_0_sc = 1.0 / float(np.trapezoid(W_R / k0_sc, u))
            kR_b_orig = 1.0 / float(np.trapezoid(W_R / (k0_sc + m["X_Fe"] * m["kappa_Fe_net_orig75"]), u))
            kR_b_pauli = 1.0 / float(np.trapezoid(W_R / (k0_sc + m["X_Fe"] * m["kappa_Fe_net_pauli"]), u))
            _, kR_th_nom, _ = exact_water_filling(u, W_R, k0_sc, m["X_Fe"] * S_nom)
            _, kR_st_nom, _ = exact_water_filling_stim_weighted(u, W_R, k0_sc, m["stim"], m["X_Fe"], S_nom)
            _, kR_th_ne, _  = exact_water_filling(u, W_R, k0_sc, m["X_Fe"] * S_ne)
            _, kR_st_ne, _  = exact_water_filling_stim_weighted(u, W_R, k0_sc, m["stim"], m["X_Fe"], S_ne)
            bg_sens.append({
                "bg_scale": float(bg_sc),
                "kappa_R_noFe": float(kR_0_sc),
                "kappa_R_base_orig75": float(kR_b_orig),
                "kappa_R_base_pauli": float(kR_b_pauli),
                "Fe_share_pauli_pct": float(100.0 * (kR_b_pauli - kR_0_sc) / kR_b_pauli),
                "kappa_R_max_nom8p04_thermal": float(kR_th_nom),
                "pct_nom8p04_thermal_vs_orig": float(100.0 * (kR_th_nom - kR_b_orig) / kR_b_orig),
                "pct_nom8p04_thermal_vs_pauli": float(100.0 * (kR_th_nom - kR_b_pauli) / kR_b_pauli),
                "pct_nom8p04_stim_vs_orig": float(100.0 * (kR_st_nom - kR_b_orig) / kR_b_orig),
                "kappa_R_max_Ne8p65_thermal": float(kR_th_ne),
                "pct_Ne8p65_thermal_vs_orig": float(100.0 * (kR_th_ne - kR_b_orig) / kR_b_orig),
                "pct_Ne8p65_thermal_vs_pauli": float(100.0 * (kR_th_ne - kR_b_pauli) / kR_b_pauli),
                "pct_Ne8p65_stim_vs_orig": float(100.0 * (kR_st_ne - kR_b_orig) / kR_b_orig),
            })

        print(f"\n  === {ab} (ne={m['ne_cm3']:.2e} cm^-3, X_Fe={m['X_Fe']:.2e}) ===")
        print(f"    kR_noFe={kR_noFe:.3f} | kR_base_orig75={kR_base_orig:.3f} (Fe {100*fe_frac_orig:.1f}%) | "
              f"kR_base_pauli(8.044)={kR_base_pauli:.3f} (Fe {100*fe_frac_pauli:.1f}%) | kR_pureFe={kR_Fe_base:.1f}")
        for ck_k, ck_v in cvx_checks.items():
            print(f"    CVXPY check {ck_k}: WF={ck_v['wf_kappa_R']:.8f}, CVXPY={ck_v['cvxpy_kappa_R']:.8f}, rel_diff={ck_v['rel_diff']:.2e}")
        for w in wf_scan:
            print(f"    {w['tag']:30s} N_eff={w['N_eff']:6.3f} | th={w['kappa_R_max_thermal_trk']:6.3f} "
                  f"({w['delta_pct_thermal_vs_orig_base']:+6.2f}% orig | {w['delta_pct_thermal_vs_pauli_base']:+6.2f}% pauli) | "
                  f"st={w['kappa_R_max_stim_weighted']:6.3f} ({w['delta_pct_stim_vs_orig_base']:+6.2f}% orig)")
        print(f"    Spectral kernels (sub-L 250-953 | Z 953-1771 | >1200 eV):")
        print(f"      Solar-BCZ K_mix: ({100*np.trapezoid(K_mix[mask_subL],u[mask_subL]):.1f}% | "
              f"{100*np.trapezoid(K_mix[mask_z_all],u[mask_z_all]):.1f}% | {100*np.trapezoid(K_mix[mask_z_bf],u[mask_z_bf]):.1f}%)")
        print(f"      Pure-Fe   K_fe : ({100*np.trapezoid(K_fe[mask_subL],u[mask_subL]):.1f}% | "
              f"{100*np.trapezoid(K_fe[mask_z_all],u[mask_z_all]):.1f}% | {100*np.trapezoid(K_fe[mask_z_bf],u[mask_z_bf]):.1f}%)")
        for b in band_scenarios:
            print(f"    Scenario {b['scenario']:34s} (TRK={b['TRK_ratio']:.5f}): d_mix={b['d_kR_mix_pct']:+6.2f}% | d_pureFe={b['d_kR_pureFe_pct']:+6.2f}%")

        mix_results[ab] = {
            "ne_cm3": m["ne_cm3"],
            "X_Fe": m["X_Fe"],
            "kappa_R_noFe": float(kR_noFe),
            "kappa_R_base_orig75": float(kR_base_orig),
            "kappa_R_base_pauli": float(kR_base_pauli),
            "Fe_contribution_orig75_pct": float(100.0 * fe_frac_orig),
            "Fe_contribution_pauli_pct": float(100.0 * fe_frac_pauli),
            "kappa_R_pureFe_base_pauli": float(kR_Fe_base),
            "cvxpy_checks": cvx_checks,
            "water_filling_ceiling": wf_scan,
            "bg_opacity_sensitivity": bg_sens,
            "spectral_sensitivity": {
                "solar_mix_subL_pct": float(100.0 * np.trapezoid(K_mix[mask_subL], u[mask_subL])),
                "solar_mix_Zband_pct": float(100.0 * np.trapezoid(K_mix[mask_z_all], u[mask_z_all])),
                "solar_mix_gt1200_pct": float(100.0 * np.trapezoid(K_mix[mask_z_bf], u[mask_z_bf])),
                "pureFe_subL_pct": float(100.0 * np.trapezoid(K_fe[mask_subL], u[mask_subL])),
                "pureFe_Zband_pct": float(100.0 * np.trapezoid(K_fe[mask_z_all], u[mask_z_all])),
                "pureFe_gt1200_pct": float(100.0 * np.trapezoid(K_fe[mask_z_bf], u[mask_z_bf])),
                "Fe_leverage_mix_Zband": float(np.trapezoid(lev_mix[mask_z_all], u[mask_z_all])),
                "Fe_leverage_mix_subL": float(np.trapezoid(lev_mix[mask_subL], u[mask_subL])),
            },
            "band_scenarios": band_scenarios,
        }

    # 4. Frequency-structured 16-element background check (Al, Ar, Ca, Cr, Mn, Ni + Li-like L-shell of O..S)
    #    & baseline Fe spectral-shape sensitivity (UTA widths 12..80 eV + Part-1-derived 3-ion quantum baseline)
    print("\n[2.4] Running structured 16-element background check and baseline Fe spectral-shape sensitivity...")
    E_eV = u * 187.9
    stim = -np.expm1(-u)
    nu = (E_eV * EV_ERG) / H_PLANCK
    ff_pref = (4.0 * E_CHG**6 / (3.0 * M_E * H_PLANCK * C_LIGHT)) * np.sqrt(2.0 * np.pi / (3.0 * M_E * 187.9 * EV_ERG))
    g_ff = np.maximum(1.0, (np.sqrt(3.0) / np.pi) * np.log(4.0 / (1.781 * np.maximum(u, 1e-4)) + np.e))
    lam_e3 = (H_PLANCK**2 / (2.0 * np.pi * M_E * 187.9 * EV_ERG)) ** 1.5

    # Free-electron degeneracy check at solar BCZ
    ne_bcz_ref = mix_results["AGSS09"]["ne_cm3"]
    lam_th = H_PLANCK / np.sqrt(2.0 * np.pi * M_E * 187.9 * EV_ERG)
    E_F_eV = ((H_PLANCK / (2.0 * np.pi))**2 / (2.0 * M_E)) * (3.0 * np.pi**2 * ne_bcz_ref)**(2.0 / 3.0) / EV_ERG
    results["free_electron_degeneracy_check"] = {
        "ne_cm3": float(ne_bcz_ref),
        "ne_lam_th_cubed": float(ne_bcz_ref * (lam_th ** 3)),
        "E_F_eV": float(E_F_eV),
        "E_F_over_kT": float(E_F_eV / 187.9),
        "max_f_FD_zero": float(0.5 * ne_bcz_ref * (lam_th ** 3)),
    }

    structured_16 = {}
    k0_16_map = {}
    shape_sens = {}
    # Load HNC_ASD ne=9e22 Fe16+ lines from Part 1 if available for Part-1-derived 3-ion baseline
    hnc9_p1 = None
    if os.path.isfile(P1_JSON):
        d1_tmp = json.load(open(P1_JSON))
        hits = [s for s in d1_tmp.get("screened_audits", []) if s["label"] == "HNC_ASD_ne9.0e+22"]
        if hits:
            hnc9_p1 = hits[0]

    for ab in ["AGSS09", "AAG21"]:
        m10 = build_solar_bcz_mixture(u, T_eV=187.9, rho_gcc=0.187, abundance_set=ab, N_eff_pauli_base=N_eff_nom_5)
        ne = m10["ne_cm3"]
        X_map = (
            {"O": 5.73e-3, "Ne": 1.26e-3, "Mg": 7.08e-4, "Si": 6.65e-4, "S": 3.09e-4,
             "Al": 5.56e-5, "Ar": 7.34e-5, "Ca": 6.41e-5, "Cr": 1.66e-5, "Mn": 1.08e-5, "Ni": 7.13e-5}
            if ab == "AGSS09" else
            {"O": 5.78e-3, "Ne": 1.78e-3, "Mg": 6.46e-4, "Si": 6.72e-4, "S": 3.16e-4,
             "Al": 5.60e-5, "Ar": 7.30e-5, "Ca": 6.40e-5, "Cr": 1.66e-5, "Mn": 1.08e-5, "Ni": 7.13e-5}
        )
        dk_extra = np.zeros_like(u)
        zstar = 1.15
        lam_D = np.sqrt(187.9 * EV_ERG / (4.0 * np.pi * ne * E_CHG**2 * (zstar + 1.0)))
        for name, Z, A, I_Li, I_He in [
            ("O",  8, 15.999, 138.1,  739.3),
            ("Ne", 10, 20.180, 239.1, 1195.8),
            ("Mg", 12, 24.305, 367.5, 1761.8),
            ("Si", 14, 28.085, 523.4, 2437.6),
            ("S",  16, 32.060, 707.2, 3223.8),
        ]:
            K_sp = (Z - 2.0) * E_CHG**2 / (lam_D * 187.9 * EV_ERG)
            ipd_L = (187.9 / (2.0 * (zstar + 1.0))) * ((3.0 * (zstar + 1.0) * K_sp + 1.0) ** (2.0 / 3.0) - 1.0)
            I_Li_eff = max(10.0, I_Li - ipd_L)
            a_ion = (3.0 * (Z - 1.0) / (4.0 * np.pi * ne)) ** (1.0 / 3.0)
            ipd_K = 1.5 * (Z - 1.0) * (E_CHG**2 / a_ion) / EV_ERG
            r1 = 4.0 / (ne * lam_e3) * np.exp(-max(0.0, I_He - ipd_K) / 187.9)
            f_he = 1.0 / (1.0 + r1 + 0.5 * r1)
            r_Li = (ne * lam_e3 / 2.0) * 7.5 * np.exp(I_Li_eff / 187.9)
            f_Li = f_he * r_Li / (1.0 + r_Li)
            S_L = trk_budget_cm2g(A, 187.9, 1.0) * X_map[name] * f_Li
            sh_bf = np.where(E_eV >= I_Li_eff, (I_Li_eff / np.maximum(E_eV, I_Li_eff)) ** 3, 0.0)
            sh_bf /= max(np.trapezoid(sh_bf, u), 1e-30)
            E_23 = 0.56 * I_Li
            sh_bb = np.exp(-0.5 * ((E_eV - E_23) / (0.04 * E_23)) ** 2)
            sh_bb /= max(np.trapezoid(sh_bb, u), 1e-30)
            dk_extra += S_L * (0.5 * sh_bb + 0.5 * sh_bf) * stim

        for name, Z, A, N_L_avg, E_edge_L, E_uta_L in [
            ("Al", 13, 26.982, 0.3,  420.0,  260.0),
            ("Ar", 18, 39.948, 1.8,  880.0,  580.0),
            ("Ca", 20, 40.078, 3.0, 1120.0,  750.0),
            ("Cr", 24, 51.996, 6.2, 1080.0,  790.0),
            ("Mn", 25, 54.938, 7.0, 1180.0,  860.0),
            ("Ni", 28, 58.693, 9.2, 1480.0, 1060.0),
        ]:
            Xi = X_map[name]
            ni_rho = Xi / (A * M_U)
            Zbar = Z - 2.0 - N_L_avg
            dk_extra += ni_rho * ff_pref * ne * (Zbar ** 2) * g_ff / (nu ** 3) * stim
            S_el = trk_budget_cm2g(A, 187.9, N_L_avg * 1.07) * Xi
            sh_bf = np.where(E_eV >= E_edge_L, (E_edge_L / np.maximum(E_eV, E_edge_L)) ** 3.1, 0.0)
            sh_bf /= np.trapezoid(sh_bf, u)
            sh_bb = np.exp(-0.5 * ((E_eV - E_uta_L) / (0.07 * E_uta_L)) ** 2)
            sh_bb /= np.trapezoid(sh_bb, u)
            dk_extra += S_el * (0.55 * sh_bb + 0.45 * sh_bf) * stim

        k0_16 = m10["kappa_0"] + dk_extra
        k0_16_map[ab] = k0_16
        kR_noFe_10 = 1.0 / float(np.trapezoid(W_R / m10["kappa_0"], u))
        kR_noFe_16 = 1.0 / float(np.trapezoid(W_R / k0_16, u))
        bg_eq = kR_noFe_16 / kR_noFe_10
        k0_unif = bg_eq * m10["kappa_0"]
        S_nom = trk_budget_cm2g(55.845, 187.9, N_eff_nom_5)
        S_ne = trk_budget_cm2g(55.845, 187.9, N_eff_Ne_core)

        kR_b16 = 1.0 / float(np.trapezoid(W_R / (k0_16 + m10["X_Fe"] * m10["kappa_Fe_net_pauli"]), u))
        _, kR_wf_nom_16, _ = exact_water_filling(u, W_R, k0_16, m10["X_Fe"] * S_nom)
        _, kR_wf_ne_16, _ = exact_water_filling(u, W_R, k0_16, m10["X_Fe"] * S_ne)
        kR_bu = 1.0 / float(np.trapezoid(W_R / (k0_unif + m10["X_Fe"] * m10["kappa_Fe_net_pauli"]), u))
        _, kR_wf_nom_u, _ = exact_water_filling(u, W_R, k0_unif, m10["X_Fe"] * S_nom)
        _, kR_wf_ne_u, _ = exact_water_filling(u, W_R, k0_unif, m10["X_Fe"] * S_ne)
        structured_16[ab] = {
            "kappa_R_noFe_10elem": float(kR_noFe_10),
            "kappa_R_noFe_16elem": float(kR_noFe_16),
            "equiv_uniform_bg_scale": float(bg_eq),
            "structured_kappa_R_base_pauli": float(kR_b16),
            "structured_kappa_R_max_nom8p04": float(kR_wf_nom_16),
            "structured_pct_nom8p04_vs_pauli": float(100.0 * (kR_wf_nom_16 / kR_b16 - 1.0)),
            "structured_kappa_R_max_Ne8p65": float(kR_wf_ne_16),
            "structured_pct_Ne8p65_vs_pauli": float(100.0 * (kR_wf_ne_16 / kR_b16 - 1.0)),
            "uniform_equiv_kappa_R_base_pauli": float(kR_bu),
            "uniform_equiv_pct_nom8p04_vs_pauli": float(100.0 * (kR_wf_nom_u / kR_bu - 1.0)),
            "uniform_equiv_pct_Ne8p65_vs_pauli": float(100.0 * (kR_wf_ne_u / kR_bu - 1.0)),
        }
        print(f"  16-elem {ab}: kR_noFe {kR_noFe_10:.2f}->{kR_noFe_16:.2f} (bg_eq={bg_eq:.3f}) | "
              f"struct nom={100*(kR_wf_nom_16/kR_b16-1):+.2f}% (unif {100*(kR_wf_nom_u/kR_bu-1):+.2f}%) | "
              f"struct Ne={100*(kR_wf_ne_16/kR_b16-1):+.2f}% (unif {100*(kR_wf_ne_u/kR_bu-1):+.2f}%)")

        # Baseline Fe spectral-shape sensitivity at fixed kappa_0 (invariant kappa_R*!)
        _, kR_wf_nom_base, _ = exact_water_filling(u, W_R, m10["kappa_0"], m10["X_Fe"] * S_nom)
        _, kR_wf_ne_base, _ = exact_water_filling(u, W_R, m10["kappa_0"], m10["X_Fe"] * S_ne)
        sh_M = np.where(E_eV >= 240.0, (240.0 / np.maximum(E_eV, 240.0)) ** 3, 0.0)
        sh_M /= np.trapezoid(sh_M, u)
        sh_BF = (
            0.45 * np.where(E_eV >= 1170.0, (1170.0 / np.maximum(E_eV, 1170.0)) ** 3.1, 0.0)
            + 0.35 * np.where(E_eV >= 1300.0, (1300.0 / np.maximum(E_eV, 1300.0)) ** 3.1, 0.0)
            + 0.20 * np.where(E_eV >= 1450.0, (1450.0 / np.maximum(E_eV, 1450.0)) ** 3.1, 0.0)
        )
        sh_BF /= np.trapezoid(sh_BF, u)
        rows_sh = []
        for s_lab, w_sc, fM, fBB, fBF in [
            ("Very_sharp_UTAs_12eV", 0.25, 0.06, 0.52, 0.42),
            ("Sharp_UTAs_25eV",      0.50, 0.06, 0.52, 0.42),
            ("Nominal_UTAs_50eV",    1.00, 0.06, 0.52, 0.42),
            ("Broad_UTAs_80eV",      1.60, 0.06, 0.52, 0.42),
            ("Higher_Mshell_12pct",  1.00, 0.12, 0.48, 0.40),
            ("Lower_Mshell_2pct",    1.00, 0.02, 0.56, 0.42),
        ]:
            sh_BB = (
                0.55 * np.exp(-0.5 * ((E_eV - 855.0) / (48.0 * w_sc)) ** 2)
                + 0.25 * np.exp(-0.5 * ((E_eV - 995.0) / (55.0 * w_sc)) ** 2)
                + 0.20 * np.exp(-0.5 * ((E_eV - 1135.0) / (55.0 * w_sc)) ** 2)
            )
            sh_BB /= np.trapezoid(sh_BB, u)
            sh_net = (fM * sh_M + fBB * sh_BB + fBF * sh_BF) * stim
            sh_net /= np.trapezoid(sh_net, u)
            kR_bs = 1.0 / float(np.trapezoid(W_R / (m10["kappa_0"] + m10["X_Fe"] * S_nom * sh_net), u))
            rows_sh.append({
                "shape": s_lab,
                "kappa_R_base": float(kR_bs),
                "kappa_R_max_nom8p04": float(kR_wf_nom_base),
                "pct_nom8p04": float(100.0 * (kR_wf_nom_base / kR_bs - 1.0)),
                "kappa_R_max_Ne8p65": float(kR_wf_ne_base),
                "pct_Ne8p65": float(100.0 * (kR_wf_ne_base / kR_bs - 1.0)),
            })
        if hnc9_p1 is not None:
            I_16 = -hnc9_p1["E_2p_eV"]
            def ion_spec(shift_bb, shift_bf, w_uta):
                sp = np.zeros_like(u)
                for b in hnc9_p1["bb_d_lines"]:
                    E0 = b["dE_eV"] + shift_bb
                    g = np.exp(-0.5 * ((E_eV - E0) / w_uta) ** 2)
                    g /= max(np.trapezoid(g, u), 1e-30)
                    sp += b["f_L"] * g
                Ie = I_16 + shift_bf
                bf = np.where(E_eV >= Ie, (Ie / np.maximum(E_eV, Ie)) ** 2.85, 0.0)
                bf /= max(np.trapezoid(bf, u), 1e-30)
                sp += (hnc9_p1["F_bf_d"] + hnc9_p1["F_bf_s"]) * bf
                return sp
            for w_u in [15.0, 25.0, 40.0]:
                sm = 0.25 * ion_spec(0.0, 0.0, w_u * 0.7) + 0.45 * ion_spec(65.0, 100.0, w_u) + 0.30 * ion_spec(130.0, 200.0, w_u * 1.1)
                s2 = 0.25 * ion_spec(125.0, 130.0, w_u) + 0.45 * ion_spec(190.0, 230.0, w_u) + 0.30 * ion_spec(255.0, 330.0, w_u)
                sL = 0.75 * (sm / np.trapezoid(sm, u)) + 0.25 * (s2 / np.trapezoid(s2, u))
                st = (0.06 * sh_M + 0.94 * sL) * stim
                st /= np.trapezoid(st, u)
                kR_ab = 1.0 / float(np.trapezoid(W_R / (m10["kappa_0"] + m10["X_Fe"] * S_nom * st), u))
                rows_sh.append({
                    "shape": f"Part1_HNC_3ion_wUTA_{int(w_u)}eV",
                    "kappa_R_base": float(kR_ab),
                    "kappa_R_max_nom8p04": float(kR_wf_nom_base),
                    "pct_nom8p04": float(100.0 * (kR_wf_nom_base / kR_ab - 1.0)),
                    "kappa_R_max_Ne8p65": float(kR_wf_ne_base),
                    "pct_Ne8p65": float(100.0 * (kR_wf_ne_base / kR_ab - 1.0)),
                })
        shape_sens[ab] = rows_sh

    results["structured_16elem_background_check"] = structured_16
    results["baseline_fe_shape_sensitivity"] = shape_sens

    # Band-restricted water-filling diagnostic: hold E < E_cut fixed at baseline Fe opacity
    # and water-fill only the remaining TRK budget in E >= E_cut (E_cut = 0, 700, 953, 1200 eV).
    band_wf = {}
    for ab in ["AGSS09", "AAG21"]:
        m_b = build_solar_bcz_mixture(u, T_eV=187.9, rho_gcc=0.187, abundance_set=ab, N_eff_pauli_base=N_eff_nom_5)
        kR_o = 1.0 / float(np.trapezoid(W_R / m_b["kappa_tot_base_orig75"], u))
        kR_p = 1.0 / float(np.trapezoid(W_R / m_b["kappa_tot_base_pauli"], u))
        S_nom = trk_budget_cm2g(55.845, 187.9, N_eff_nom_5)
        S_ne = trk_budget_cm2g(55.845, 187.9, N_eff_Ne_core)
        rows_b = []
        for E_cut in [0.0, 700.0, 953.0, 1200.0]:
            mask = E_eV >= E_cut
            S_fix = float(np.trapezoid(np.where(~mask, m_b["kappa_Fe_net_pauli"], 0.0), u))
            k0_fix = m_b["kappa_0"] + np.where(~mask, m_b["X_Fe"] * m_b["kappa_Fe_net_pauli"], 0.0)
            kt_nom_hi, _, _ = exact_water_filling(u[mask], W_R[mask], k0_fix[mask], m_b["X_Fe"] * max(0.0, S_nom - S_fix))
            kt_nom = k0_fix.copy()
            kt_nom[mask] = kt_nom_hi
            kR_nom_b = 1.0 / float(np.trapezoid(W_R / kt_nom, u))
            kt_ne_hi, _, _ = exact_water_filling(u[mask], W_R[mask], k0_fix[mask], m_b["X_Fe"] * max(0.0, S_ne - S_fix))
            kt_ne = k0_fix.copy()
            kt_ne[mask] = kt_ne_hi
            kR_ne_b = 1.0 / float(np.trapezoid(W_R / kt_ne, u))
            rows_b.append({
                "E_cut_eV": float(E_cut),
                "fixed_S_frac_of_nom_pct": float(100.0 * S_fix / S_nom),
                "kappa_R_max_nom8p04": float(kR_nom_b),
                "pct_nom8p04_vs_orig": float(100.0 * (kR_nom_b / kR_o - 1.0)),
                "pct_nom8p04_vs_pauli": float(100.0 * (kR_nom_b / kR_p - 1.0)),
                "kappa_R_max_Ne8p65": float(kR_ne_b),
                "pct_Ne8p65_vs_orig": float(100.0 * (kR_ne_b / kR_o - 1.0)),
                "pct_Ne8p65_vs_pauli": float(100.0 * (kR_ne_b / kR_p - 1.0)),
            })
        band_wf[ab] = rows_b
        print(f"  Band-restricted WF ({ab}, nom8.04 vs Pauli): " +
              ", ".join(f">={int(r['E_cut_eV'])}eV:{r['pct_nom8p04_vs_pauli']:+.2f}%" for r in rows_b))
    results["band_restricted_water_filling"] = band_wf

    # 4b. Joint Convex Pareto Frontier (Solar-BCZ kappa_R vs Pure-Fe NIF kappa_{R,Fe}) with exact KKT strong duality
    print("\n[2.4b] Computing exact 2-multiplier KKT Pareto frontier (Solar-BCZ vs Pure-Fe NIF burn-through)...")
    pareto_res = {}
    for ab in ["AGSS09", "AAG21"]:
        m_p = build_solar_bcz_mixture(u, T_eV=187.9, rho_gcc=0.187, abundance_set=ab, N_eff_pauli_base=N_eff_nom_5)
        kR_o = 1.0 / float(np.trapezoid(W_R / m_p["kappa_tot_base_orig75"], u))
        kR_p = 1.0 / float(np.trapezoid(W_R / m_p["kappa_tot_base_pauli"], u))
        kR_fe_b = 1.0 / float(np.trapezoid(W_R / m_p["kappa_Fe_pure_pauli"], u))
        pareto_res[ab] = {}
        for tag_p, neff_p in [("nom8.044", N_eff_nom_5), ("Ne8.653", N_eff_Ne_core)]:
            S_p = trk_budget_cm2g(55.845, 187.9, neff_p)
            rows_p = []
            for fe_ratio in [0.0, 0.50, 0.85, 1.00, 1.15, 2.00]:
                pt = solve_kkt_pareto_certified(u, W_R, m_p["kappa_0"], m_p["kappa_fe_nonabs_pure"], m_p["X_Fe"], S_p, fe_ratio * kR_fe_b)
                pt["pureFe_min_ratio"] = float(fe_ratio)
                pt["pct_mix_vs_orig"] = float(100.0 * (pt["kappa_R_mix"] / kR_o - 1.0))
                pt["pct_mix_vs_pauli"] = float(100.0 * (pt["kappa_R_mix"] / kR_p - 1.0))
                rows_p.append(pt)
            pareto_res[ab][tag_p] = rows_p
            r0, r1 = rows_p[0], rows_p[3]
            print(f"  Pareto {ab} {tag_p}: unconst={r0['pct_mix_vs_orig']:+.2f}% orig ({r0['pct_mix_vs_pauli']:+.2f}% pauli, kR_Fe={r0['kappa_R_pureFe']:.1f}) -> "
                  f"Fe>=1.00x={r1['pct_mix_vs_orig']:+.2f}% orig ({r1['pct_mix_vs_pauli']:+.2f}% pauli, kR_Fe={r1['kappa_R_pureFe']:.1f}, "
                  f"stat={r1['kkt_stationarity_err']:.1e}, gap={r1['duality_gap']:.1e})")
    results["nif_compatible_pareto_frontier"] = pareto_res

    # 4c. Solar-Interior T-rho Scan across the BCZ transition (rho/rho_BCZ = (T/T_BCZ)^3)
    print("\n[2.4c] Running solar-interior T-rho scan across the BCZ transition (T=170, 187.9, 210 eV)...")
    trho_res = {}
    for ab in ["AGSS09", "AAG21"]:
        rows_tr = []
        for tag_t, T_t, rho_t in [
            ("r_0p725_Rsun_above_BCZ", 170.0, 0.187 * (170.0 / 187.9) ** 3),
            ("r_0p713_Rsun_solar_BCZ", 187.9, 0.187),
            ("r_0p695_Rsun_below_BCZ", 210.0, 0.187 * (210.0 / 187.9) ** 3),
        ]:
            m_t = build_solar_bcz_mixture(u, T_eV=T_t, rho_gcc=rho_t, abundance_set=ab, N_eff_pauli_base=N_eff_nom_5)
            saha_t = saha_fe_ionization_bcz(T_t, m_t["ne_cm3"], pauli)
            S_noP = trk_budget_cm2g(55.845, T_t, saha_t["N_LM_avg"])
            S_wP = trk_budget_cm2g(55.845, T_t, saha_t["N_eff_avg"])
            sh_u = m_t["kappa_Fe_net_pauli"] / float(np.trapezoid(m_t["kappa_Fe_net_pauli"], u))
            kR_b_noP = 1.0 / float(np.trapezoid(W_R / (m_t["kappa_0"] + m_t["X_Fe"] * S_noP * sh_u), u))
            kR_b_wP = 1.0 / float(np.trapezoid(W_R / (m_t["kappa_0"] + m_t["X_Fe"] * S_wP * sh_u), u))
            _, kR_wf_noP, _ = exact_water_filling(u, W_R, m_t["kappa_0"], m_t["X_Fe"] * S_noP)
            _, kR_wf_wP, _ = exact_water_filling(u, W_R, m_t["kappa_0"], m_t["X_Fe"] * S_wP)
            rows_tr.append({
                "location": tag_t,
                "T_eV": float(T_t),
                "rho_gcc": float(rho_t),
                "ne_cm3": float(m_t["ne_cm3"]),
                "Zbar_Fe": float(saha_t["Zbar"]),
                "N_LM_avg": float(saha_t["N_LM_avg"]),
                "n_2p_avg": float(saha_t["n_2p_avg"]),
                "dN_Pauli_avg": float(saha_t["dN_Pauli_avg"]),
                "N_eff_avg": float(saha_t["N_eff_avg"]),
                "kappa_R_base_noPauli": float(kR_b_noP),
                "kappa_R_base_withPauli": float(kR_b_wP),
                "kappa_R_max_noPauli": float(kR_wf_noP),
                "kappa_R_max_withPauli": float(kR_wf_wP),
                "pauli_ceiling_shift_pct": float(100.0 * (kR_wf_wP / kR_wf_noP - 1.0)),
                "pct_withPauli_vs_noPauli_base": float(100.0 * (kR_wf_wP / kR_b_noP - 1.0)),
                "pct_same_Neff_reshaping": float(100.0 * (kR_wf_wP / kR_b_wP - 1.0)),
            })
        trho_res[ab] = rows_tr
        print(f"  T-rho scan {ab}: " + ", ".join(
            f"T={r['T_eV']:.0f}eV(N_eff={r['N_eff_avg']:.2f}, Pauli={r['pauli_ceiling_shift_pct']:+.2f}%, sameN={r['pct_same_Neff_reshaping']:+.2f}%)"
            for r in rows_tr
        ))
    results["solar_bcz_T_rho_scan"] = trho_res

    # 4d. High-Energy Born/Kramers Tail-Locked Ceilings & Exact 3-Constraint Joint Z-Machine + NIF + Solar-BCZ Feasibility
    print("\n[2.4d] Computing high-E tail-locked ceilings and exact 3-multiplier KKT Z+NIF+BCZ feasibility...")
    mask_Z_band = (E_eV >= 953.0) & (E_eV <= 1771.0)
    mask_tail_2k = E_eV >= 2000.0
    du_g = np.empty_like(u)
    du_g[0] = 0.5 * (u[1] - u[0])
    du_g[-1] = 0.5 * (u[-1] - u[-2])
    du_g[1:-1] = 0.5 * (u[2:] - u[:-2])

    tail_lock_res = {}
    joint_feas_res = {}
    for ab in ["AGSS09", "AAG21"]:
        m_j = build_solar_bcz_mixture(u, T_eV=187.9, rho_gcc=0.187, abundance_set=ab, N_eff_pauli_base=N_eff_nom_5)
        kR_o = 1.0 / float(np.trapezoid(W_R / m_j["kappa_tot_base_orig75"], u))
        kR_p = 1.0 / float(np.trapezoid(W_R / m_j["kappa_tot_base_pauli"], u))
        kR_fe_b = 1.0 / float(np.trapezoid(W_R / m_j["kappa_Fe_pure_pauli"], u))

        # Tail-locked water-filling ceilings at N_eff = 8.044 & 8.653
        S_nom = trk_budget_cm2g(55.845, 187.9, N_eff_nom_5)
        S_ne = trk_budget_cm2g(55.845, 187.9, N_eff_Ne_core)
        kt_unc_nom, _, _ = exact_water_filling(u, W_R, m_j["kappa_0"], m_j["X_Fe"] * S_nom)
        dk_unc_nom = kt_unc_nom - m_j["kappa_0"]
        tl_rows = []
        for E_c in [1771.0, 2000.0, 2500.0, 6400.0]:
            mt = E_eV >= E_c
            S_t = float(np.sum((m_j["X_Fe"] * m_j["kappa_Fe_net_pauli"] * du_g)[mt]))
            k0_l = m_j["kappa_0"] + np.where(mt, m_j["X_Fe"] * m_j["kappa_Fe_net_pauli"], 0.0)
            _, kR_l_nom, _ = exact_water_filling(u, W_R, k0_l, m_j["X_Fe"] * S_nom - S_t)
            _, kR_l_ne, _ = exact_water_filling(u, W_R, k0_l, m_j["X_Fe"] * S_ne - S_t)
            tl_rows.append({
                "E_cut_eV": float(E_c),
                "base_tail_frac_nom_pct": float(100.0 * S_t / (m_j["X_Fe"] * S_nom)),
                "unc_wf_tail_frac_nom_pct": float(100.0 * float(np.sum((dk_unc_nom * du_g)[mt])) / (m_j["X_Fe"] * S_nom)),
                "kappa_R_max_nom8p04": float(kR_l_nom),
                "pct_nom8p04_vs_orig": float(100.0 * (kR_l_nom / kR_o - 1.0)),
                "pct_nom8p04_vs_pauli": float(100.0 * (kR_l_nom / kR_p - 1.0)),
                "kappa_R_max_Ne8p65": float(kR_l_ne),
                "pct_Ne8p65_vs_orig": float(100.0 * (kR_l_ne / kR_o - 1.0)),
                "pct_Ne8p65_vs_pauli": float(100.0 * (kR_l_ne / kR_p - 1.0)),
            })
        tail_lock_res[ab] = tl_rows
        r2k = tl_rows[1]
        print(f"  Tail-lock E>=2.0keV ({ab}, base={r2k['base_tail_frac_nom_pct']:.1f}% vs unc={r2k['unc_wf_tail_frac_nom_pct']:.1f}%): "
              f"nom8.04={r2k['kappa_R_max_nom8p04']:.3f} ({r2k['pct_nom8p04_vs_orig']:+.2f}% orig | {r2k['pct_nom8p04_vs_pauli']:+.2f}% pauli) | "
              f"Ne8.65={r2k['kappa_R_max_Ne8p65']:.3f} ({r2k['pct_Ne8p65_vs_orig']:+.2f}% orig | {r2k['pct_Ne8p65_vs_pauli']:+.2f}% pauli)")

        # 3-constraint Z + NIF (>=0.85x) + BCZ convex feasibility scan
        joint_feas_res[ab] = {}
        for tag_j, neff_j in [("nom8.044", N_eff_nom_5), ("Ne8.653", N_eff_Ne_core)]:
            S_j = trk_budget_cm2g(55.845, 187.9, neff_j)
            joint_feas_res[ab][tag_j] = {}
            for l_key, l_mask in [("no_tail_lock", None), ("lock_E_ge_2keV", mask_tail_2k)]:
                j_rows = []
                for dZ in [0.0, 0.25, 0.50, 0.75, 1.00]:
                    pt = solve_joint_z_nif_bcz_kkt(u, W_R, m_j["kappa_0"], m_j["kappa_fe_nonabs_pure"], m_j["X_Fe"],
                                                   m_j["kappa_Fe_net_pauli"], S_j, kR_fe_b, mask_Z_band, dZ,
                                                   lock_tail_mask=l_mask, nif_floor=0.85)
                    if pt["feasible_trk"]:
                        pt["pct_Zonly_vs_orig"] = float(100.0 * (pt["kappa_R_mix_Zonly"] / kR_o - 1.0))
                        pt["pct_Zonly_vs_pauli"] = float(100.0 * (pt["kappa_R_mix_Zonly"] / kR_p - 1.0))
                    if pt["feasible_nif"]:
                        pt["pct_joint_vs_orig"] = float(100.0 * (pt["kappa_R_mix_Z_plus_NIF"] / kR_o - 1.0))
                        pt["pct_joint_vs_pauli"] = float(100.0 * (pt["kappa_R_mix_Z_plus_NIF"] / kR_p - 1.0))
                    j_rows.append(pt)
                joint_feas_res[ab][tag_j][l_key] = j_rows
            r50 = joint_feas_res[ab][tag_j]["lock_E_ge_2keV"][2]
            r75 = joint_feas_res[ab][tag_j]["lock_E_ge_2keV"][3]
            r100 = joint_feas_res[ab][tag_j]["lock_E_ge_2keV"][4]
            s100 = "TRK-INFEAS" if not r100["feasible_trk"] else ("NIF-INFEAS" if not r100["feasible_nif"] else f"{r100['pct_joint_vs_pauli']:+.2f}%")
            print(f"  Joint Z+NIF+2keV ({ab} {tag_j}): dZ=+50%->{r50['pct_joint_vs_pauli']:+.2f}% Pauli | "
                  f"dZ=+75%->{r75['pct_joint_vs_pauli']:+.2f}% Pauli (Fe_max={r75['pureFe_max_ratio']:.2f}x) | dZ=+100%->{s100}")

    results["high_energy_tail_locked_ceilings"] = tail_lock_res
    results["joint_z_nif_bcz_feasibility"] = joint_feas_res

    # 4e. Exact Maxima and Ranges for Defined Classes of TRK-Conserving 7-13 A Redistributions
    print("\n[2.4e] Computing exact KKT maxima and ranges for defined 7-13 A TRK-conserving redistribution classes...")
    w_eff_g = W_R * du_g
    band_classes_res = {}
    for ab in ["AGSS09", "AAG21"]:
        m_c = build_solar_bcz_mixture(u, T_eV=187.9, rho_gcc=0.187, abundance_set=ab, N_eff_pauli_base=N_eff_nom_5)
        k0, X, kf_b, kfe_na = m_c["kappa_0"], m_c["X_Fe"], m_c["kappa_Fe_net_pauli"], m_c["kappa_fe_nonabs_pure"]
        xb = X * kf_b
        a_fe = X * kfe_na
        kR_base = 1.0 / float(np.sum(w_eff_g / (k0 + xb)))
        kR_fe_base = 1.0 / float(np.sum(w_eff_g / (kfe_na + kf_b)))
        S_tot = float(np.sum(kf_b * du_g))
        S_mix = X * S_tot
        S_Z = float(np.sum(kf_b[mask_Z_band] * du_g[mask_Z_band]))
        S_out = S_tot - S_Z
        m_max = S_tot / S_Z

        # Class 1: Uniform in-band scaling x m (m >= 1) with uniform out-of-band compensatory rescaling alpha(m)
        def eval_c1(mv):
            alpha = (S_tot - mv * S_Z) / S_out
            km = np.where(mask_Z_band, mv * kf_b, alpha * kf_b)
            dm = 100.0 * (1.0 / float(np.sum(w_eff_g / (k0 + X * km))) / kR_base - 1.0)
            df = 100.0 * (1.0 / float(np.sum(w_eff_g / (kfe_na + km))) / kR_fe_base - 1.0)
            return dm, df, alpha

        r_c1 = minimize_scalar(lambda mv: -eval_c1(mv)[0], bounds=(1.0, m_max - 1e-8), method="bounded")
        c1_peak_m = float(r_c1.x)
        c1_peak_dm, c1_peak_df, c1_peak_a = eval_c1(c1_peak_m)
        c1_scan = []
        for mv in [1.0, 1.1, 1.25, 1.5, 1.75, 2.0, m_max]:
            dm, df, al = eval_c1(mv)
            c1_scan.append({"m": float(mv), "alpha_out": float(al), "d_mix_pct": float(dm), "d_pureFe_pct": float(df)})

        # Class 2a: Arbitrary nonnegative in-band profile of strength m*S_Z, uniform out-of-band rescaling alpha(m)
        def eval_c2a(mv):
            alpha = (S_tot - mv * S_Z) / S_out
            kt_in = exact_water_filling_weighted(du_g[mask_Z_band], W_R[mask_Z_band], k0[mask_Z_band], X * mv * S_Z)
            km = alpha * kf_b
            km[mask_Z_band] = (kt_in - k0[mask_Z_band]) / X
            dm_max = 100.0 * (1.0 / float(np.sum(w_eff_g / (k0 + X * km))) / kR_base - 1.0)
            df_at_mixmax = 100.0 * (1.0 / float(np.sum(w_eff_g / (kfe_na + km))) / kR_fe_base - 1.0)
            kt_fe = exact_water_filling_weighted(du_g[mask_Z_band], W_R[mask_Z_band], kfe_na[mask_Z_band], mv * S_Z)
            kf_opt = alpha * kf_b
            kf_opt[mask_Z_band] = kt_fe - kfe_na[mask_Z_band]
            df_max = 100.0 * (1.0 / float(np.sum(w_eff_g / (kfe_na + kf_opt))) / kR_fe_base - 1.0)
            k_inf = np.where(mask_Z_band, 0.0, alpha * kf_b)
            dm_inf = 100.0 * (1.0 / float(np.sum(w_eff_g / (k0 + X * k_inf))) / kR_base - 1.0)
            df_inf = 100.0 * (1.0 / float(np.sum(w_eff_g / (kfe_na + k_inf))) / kR_fe_base - 1.0)
            return dm_max, dm_inf, df_max, df_inf, df_at_mixmax, alpha

        r_c2a = minimize_scalar(lambda mv: -eval_c2a(mv)[0], bounds=(1.0, m_max - 1e-8), method="bounded")
        c2a_peak_m = float(r_c2a.x)
        c2a_p = eval_c2a(c2a_peak_m)
        c2a_scan = []
        for mv in [1.0, 1.1, 1.25, 1.5, 1.75, 2.0, m_max]:
            dm_max, dm_inf, df_max, df_inf, df_mm, al = eval_c2a(mv)
            c2a_scan.append({
                "m": float(mv), "alpha_out": float(al),
                "d_mix_max_pct": float(dm_max), "d_mix_inf_pct": float(dm_inf),
                "d_pureFe_max_pct": float(df_max), "d_pureFe_inf_pct": float(df_inf),
                "d_pureFe_at_mix_max_pct": float(df_mm),
            })

        # Class 2a at m=1.5 with pure-Fe pinhole guard (pure-Fe >= uniform 1.5x pure-Fe) & halfway blend
        alpha15 = (S_tot - 1.5 * S_Z) / S_out
        k_u15 = np.where(mask_Z_band, 1.5 * kf_b, alpha15 * kf_b)
        kR_fe_u15 = 1.0 / float(np.sum(w_eff_g / (kfe_na + k_u15)))
        lb_2a15 = np.where(mask_Z_band, 0.0, alpha15 * xb)
        ub_2a15 = np.where(mask_Z_band, np.inf, alpha15 * xb)
        c2a_15_guard = solve_box_kkt_2mult(du_g, W_R, k0, a_fe, X, lb_2a15, ub_2a15, S_mix, kR_fe_u15)
        kR_cvx_2a15, st_cvx_2a15 = cvxpy_box_check(du_g, W_R, k0, lb_2a15, ub_2a15, S_mix)
        c2a_15_unconst_dm = eval_c2a(1.5)[0]
        c2a_15_cvx_diff = abs((100.0 * (kR_cvx_2a15 / kR_base - 1.0)) - c2a_15_unconst_dm) / (100.0 + c2a_15_unconst_dm)

        # Class 2b: Monotone in-band enhancement (kf >= kf_base on Z) of strength m*S_Z, uniform out-of-band rescaling alpha(m)
        def eval_c2b(mv):
            alpha = (S_tot - mv * S_Z) / S_out
            kt_in = exact_water_filling_weighted(du_g[mask_Z_band], W_R[mask_Z_band], k0[mask_Z_band] + xb[mask_Z_band], X * (mv - 1.0) * S_Z)
            km = alpha * kf_b
            km[mask_Z_band] = (kt_in - k0[mask_Z_band]) / X
            dm_max = 100.0 * (1.0 / float(np.sum(w_eff_g / (k0 + X * km))) / kR_base - 1.0)
            df_at_mm = 100.0 * (1.0 / float(np.sum(w_eff_g / (kfe_na + km))) / kR_fe_base - 1.0)
            kt_fe = exact_water_filling_weighted(du_g[mask_Z_band], W_R[mask_Z_band], kfe_na[mask_Z_band] + kf_b[mask_Z_band], (mv - 1.0) * S_Z)
            kf_opt = alpha * kf_b
            kf_opt[mask_Z_band] = kt_fe - kfe_na[mask_Z_band]
            df_max = 100.0 * (1.0 / float(np.sum(w_eff_g / (kfe_na + kf_opt))) / kR_fe_base - 1.0)
            k_inf = np.where(mask_Z_band, kf_b, alpha * kf_b)
            dm_inf = 100.0 * (1.0 / float(np.sum(w_eff_g / (k0 + X * k_inf))) / kR_base - 1.0)
            df_inf = 100.0 * (1.0 / float(np.sum(w_eff_g / (kfe_na + k_inf))) / kR_fe_base - 1.0)
            return dm_max, dm_inf, df_max, df_inf, df_at_mm, alpha

        r_c2b = minimize_scalar(lambda mv: -eval_c2b(mv)[0], bounds=(1.0, m_max - 1e-8), method="bounded")
        c2b_peak_m = float(r_c2b.x)
        c2b_p = eval_c2b(c2b_peak_m)
        c2b_scan = []
        for mv in [1.0, 1.1, 1.25, 1.5, 1.75, 2.0, m_max]:
            dm_max, dm_inf, df_max, df_inf, df_mm, al = eval_c2b(mv)
            c2b_scan.append({
                "m": float(mv), "alpha_out": float(al),
                "d_mix_max_pct": float(dm_max), "d_mix_inf_pct": float(dm_inf),
                "d_pureFe_max_pct": float(df_max), "d_pureFe_inf_pct": float(df_inf),
                "d_pureFe_at_mix_max_pct": float(df_mm),
            })

        # Class 3: Strictly in-band reshaping (outside 7-13 A fixed at baseline, m = 1)
        lb_3 = np.where(mask_Z_band, 0.0, xb)
        ub_3 = np.where(mask_Z_band, np.inf, xb)
        c3_unconst = solve_box_kkt_2mult(du_g, W_R, k0, a_fe, X, lb_3, ub_3, S_mix, 0.0)
        c3_nif = solve_box_kkt_2mult(du_g, W_R, k0, a_fe, X, lb_3, ub_3, S_mix, kR_fe_base)
        kR_cvx_3, st_cvx_3 = cvxpy_box_check(du_g, W_R, k0, lb_3, ub_3, S_mix)
        c3_dm_inf, c3_df_max, c3_df_inf = eval_c2a(1.0)[1], eval_c2a(1.0)[2], eval_c2a(1.0)[3]

        # Class 4: No opacity increase outside 7-13 A (0 <= kf <= kf_base outside, kf >= 0 inside), with/without E >= 2 keV lock
        c4_dict = {}
        ub_4 = np.where(mask_Z_band, np.inf, xb)
        ub_4_fe = np.where(mask_Z_band, np.inf, kf_b)
        for tkey, lb_4, lb_4_fe in [
            ("no_tail_lock", np.zeros_like(u), np.zeros_like(u)),
            ("lock_E_ge_2keV", np.where(mask_tail_2k, xb, 0.0), np.where(mask_tail_2k, kf_b, 0.0)),
        ]:
            p_unc = solve_box_kkt_2mult(du_g, W_R, k0, a_fe, X, lb_4, ub_4, S_mix, 0.0)
            p_085 = solve_box_kkt_2mult(du_g, W_R, k0, a_fe, X, lb_4, ub_4, S_mix, 0.85 * kR_fe_base)
            p_100 = solve_box_kkt_2mult(du_g, W_R, k0, a_fe, X, lb_4, ub_4, S_mix, 1.00 * kR_fe_base)
            kR_cvx_4, st_cvx_4 = cvxpy_box_check(du_g, W_R, k0, lb_4, ub_4, S_mix)
            # Max pure-Fe & exact infima (putting all excess budget on a measure-zero spike in Z) in Class 4
            kf_fe_opt, _ = exact_box_water_filling(du_g, W_R, kfe_na, lb_4_fe, ub_4_fe, S_tot)
            kR_fe_max4 = 1.0 / float(np.sum(w_eff_g / (kfe_na + kf_fe_opt)))
            mZ_fe4 = float(np.sum(kf_fe_opt[mask_Z_band] * du_g[mask_Z_band])) / S_Z
            dm_inf4 = 100.0 * (1.0 / float(np.sum(w_eff_g / (k0 + lb_4))) / kR_base - 1.0)
            df_inf4 = 100.0 * (1.0 / float(np.sum(w_eff_g / (kfe_na + lb_4_fe))) / kR_fe_base - 1.0)
            # Fixed-m slices in Class 4
            S_lock_4 = float(np.sum(lb_4 * du_g))
            fixed_m_4 = []
            for mv in [1.1, 1.5, 1.75, 2.0]:
                if mv * X * S_Z + S_lock_4 > S_mix + 1e-12:
                    fixed_m_4.append({"m": float(mv), "feasible_trk": False})
                    continue
                x_in = exact_water_filling_weighted(du_g[mask_Z_band], W_R[mask_Z_band], k0[mask_Z_band], mv * X * S_Z) - k0[mask_Z_band]
                x_out, _ = exact_box_water_filling(du_g[~mask_Z_band], W_R[~mask_Z_band], k0[~mask_Z_band],
                                                   lb_4[~mask_Z_band], ub_4[~mask_Z_band], S_mix - mv * X * S_Z)
                xs_m = np.empty_like(u)
                xs_m[mask_Z_band] = x_in
                xs_m[~mask_Z_band] = x_out
                dm_m = 100.0 * (1.0 / float(np.sum(w_eff_g / (k0 + xs_m))) / kR_base - 1.0)
                fe_in = exact_water_filling_weighted(du_g[mask_Z_band], W_R[mask_Z_band], kfe_na[mask_Z_band], mv * S_Z) - kfe_na[mask_Z_band]
                fe_out, _ = exact_box_water_filling(du_g[~mask_Z_band], W_R[~mask_Z_band], kfe_na[~mask_Z_band],
                                                    lb_4_fe[~mask_Z_band], ub_4_fe[~mask_Z_band], S_tot - mv * S_Z)
                kfe_m = np.empty_like(u)
                kfe_m[mask_Z_band] = fe_in
                kfe_m[~mask_Z_band] = fe_out
                df_m = 100.0 * (1.0 / float(np.sum(w_eff_g / (kfe_na + kfe_m))) / kR_fe_base - 1.0)
                fixed_m_4.append({"m": float(mv), "feasible_trk": True, "d_mix_max_pct": float(dm_m), "d_pureFe_max_pct": float(df_m)})

            c4_dict[tkey] = {
                "unconstrained_pureFe": {
                    "d_mix_max_pct": float(100.0 * (p_unc["kappa_R_mix"] / kR_base - 1.0)),
                    "m_Z_at_opt": float(np.sum(p_unc["x"][mask_Z_band] * du_g[mask_Z_band]) / (X * S_Z)),
                    "d_pureFe_at_opt_pct": float(100.0 * (p_unc["kappa_R_pureFe"] / kR_fe_base - 1.0)),
                    "kkt_stationarity_err": p_unc["kkt_stationarity_err"],
                    "duality_gap": p_unc["duality_gap"],
                    "cvxpy_rel_diff": float(abs(p_unc["kappa_R_mix"] - kR_cvx_4) / p_unc["kappa_R_mix"]),
                    "cvxpy_status": st_cvx_4,
                },
                "pureFe_ge_0p85x": {
                    "d_mix_max_pct": float(100.0 * (p_085["kappa_R_mix"] / kR_base - 1.0)),
                    "m_Z_at_opt": float(np.sum(p_085["x"][mask_Z_band] * du_g[mask_Z_band]) / (X * S_Z)),
                    "d_pureFe_at_opt_pct": float(100.0 * (p_085["kappa_R_pureFe"] / kR_fe_base - 1.0)),
                    "kkt_stationarity_err": p_085["kkt_stationarity_err"],
                    "duality_gap": p_085["duality_gap"],
                },
                "pureFe_ge_1p00x": {
                    "d_mix_max_pct": float(100.0 * (p_100["kappa_R_mix"] / kR_base - 1.0)),
                    "m_Z_at_opt": float(np.sum(p_100["x"][mask_Z_band] * du_g[mask_Z_band]) / (X * S_Z)),
                    "d_pureFe_at_opt_pct": float(100.0 * (p_100["kappa_R_pureFe"] / kR_fe_base - 1.0)),
                    "kkt_stationarity_err": p_100["kkt_stationarity_err"],
                    "duality_gap": p_100["duality_gap"],
                },
                "pureFe_max_pct": float(100.0 * (kR_fe_max4 / kR_fe_base - 1.0)),
                "pureFe_inf_pct": float(df_inf4),
                "d_mix_inf_pct": float(dm_inf4),
                "m_Z_at_pureFe_max": float(mZ_fe4),
                "fixed_m_slices": fixed_m_4,
            }

        band_classes_res[ab] = {
            "baseline_S_Z_frac": float(S_Z / S_tot),
            "m_max_trk": float(m_max),
            "class1_uniform_in_uniform_out": {
                "peak_m": c1_peak_m,
                "d_mix_max_pct": float(c1_peak_dm),
                "d_pureFe_at_peak_pct": float(c1_peak_df),
                "range_d_mix_m_1_to_2_pct": [float(c1_scan[5]["d_mix_pct"]), float(c1_peak_dm)],
                "range_d_pureFe_m_1_to_2_pct": [float(c1_scan[5]["d_pureFe_pct"]), 0.0],
                "range_d_mix_full_m_pct": [float(c1_scan[6]["d_mix_pct"]), float(c1_peak_dm)],
                "range_d_pureFe_full_m_pct": [float(c1_scan[6]["d_pureFe_pct"]), 0.0],
                "scan": c1_scan,
            },
            "class2a_arbitrary_in_uniform_out": {
                "peak_m": c2a_peak_m,
                "d_mix_max_pct": float(c2a_p[0]),
                "d_pureFe_at_peak_pct": float(c2a_p[4]),
                "m1p5_pureFe_ge_unif1p5_guard": {
                    "d_mix_max_pct": float(100.0 * (c2a_15_guard["kappa_R_mix"] / kR_base - 1.0)),
                    "d_pureFe_pct": float(100.0 * (c2a_15_guard["kappa_R_pureFe"] / kR_fe_base - 1.0)),
                    "kkt_stationarity_err": c2a_15_guard["kkt_stationarity_err"],
                    "duality_gap": c2a_15_guard["duality_gap"],
                },
                "m1p5_cvxpy_rel_diff": float(c2a_15_cvx_diff),
                "m1p5_cvxpy_status": st_cvx_2a15,
                "scan": c2a_scan,
            },
            "class2b_monotone_in_uniform_out": {
                "peak_m": c2b_peak_m,
                "d_mix_max_pct": float(c2b_p[0]),
                "d_pureFe_at_peak_pct": float(c2b_p[4]),
                "scan": c2b_scan,
            },
            "class3_strictly_in_band_fixed_outside": {
                "d_mix_max_unconstrained_pct": float(100.0 * (c3_unconst["kappa_R_mix"] / kR_base - 1.0)),
                "d_pureFe_at_unconstrained_pct": float(100.0 * (c3_unconst["kappa_R_pureFe"] / kR_fe_base - 1.0)),
                "d_mix_max_pureFe_ge_1p00x_pct": float(100.0 * (c3_nif["kappa_R_mix"] / kR_base - 1.0)),
                "d_mix_inf_pct": float(c3_dm_inf),
                "d_pureFe_max_pct": float(c3_df_max),
                "d_pureFe_inf_pct": float(c3_df_inf),
                "kkt_stationarity_err_nif": c3_nif["kkt_stationarity_err"],
                "duality_gap_nif": c3_nif["duality_gap"],
                "cvxpy_rel_diff": float(abs(c3_unconst["kappa_R_mix"] - kR_cvx_3) / c3_unconst["kappa_R_mix"]),
                "cvxpy_status": st_cvx_3,
            },
            "class4_no_increase_outside_selective_depletion": c4_dict,
            "background_sensitivity_class4_2keV_nif1x": {
                "bg_scale_1p40_d_mix_max_pct": float(100.0 * (
                    solve_box_kkt_2mult(du_g, W_R, 1.40 * k0, a_fe, X, np.where(mask_tail_2k, xb, 0.0), ub_4, S_mix, kR_fe_base)["kappa_R_mix"]
                    / (1.0 / float(np.sum(w_eff_g / (1.40 * k0 + xb)))) - 1.0
                )),
                "structured_16elem_d_mix_max_pct": float(100.0 * (
                    solve_box_kkt_2mult(du_g, W_R, k0_16_map[ab], a_fe, X, np.where(mask_tail_2k, xb, 0.0), ub_4, S_mix, kR_fe_base)["kappa_R_mix"]
                    / (1.0 / float(np.sum(w_eff_g / (k0_16_map[ab] + xb)))) - 1.0
                )),
            },
        }
        print(f"  7-13A classes ({ab}): C1={c1_peak_dm:+.2f}% (m*={c1_peak_m:.2f}) | "
              f"C2a={c2a_p[0]:+.2f}% (m=1.5 guard={100*(c2a_15_guard['kappa_R_mix']/kR_base-1):+.2f}%) | "
              f"C2b={c2b_p[0]:+.2f}% | C3={100*(c3_unconst['kappa_R_mix']/kR_base-1):+.2f}% (Fe>=1x:{100*(c3_nif['kappa_R_mix']/kR_base-1):+.2f}%) | "
              f"C4={c4_dict['no_tail_lock']['unconstrained_pureFe']['d_mix_max_pct']:+.2f}% "
              f"(Fe>=1x:{c4_dict['no_tail_lock']['pureFe_ge_1p00x']['d_mix_max_pct']:+.2f}%; "
              f"2keV:{c4_dict['lock_E_ge_2keV']['unconstrained_pureFe']['d_mix_max_pct']:+.2f}%, "
              f"2keV+Fe>=1x:{c4_dict['lock_E_ge_2keV']['pureFe_ge_1p00x']['d_mix_max_pct']:+.2f}%)")

    results["band_7_13A_redistribution_classes"] = band_classes_res

    # 5. Frequency-grid convergence table (+1 beyond baseline) at Pauli-corrected N_eff = 8.044 & 8.653 (AGSS09)
    print("\n[2.5] Running frequency-grid convergence table (+1 beyond baseline, AGSS09, N_eff=8.044 & 8.653)...")
    conv_u = []
    for (nu_c, umax_c) in [(500, 30.0), (1000, 35.0), (2000, 40.0), (4000, 50.0)]:
        uc = np.linspace(0.02, umax_c, nu_c)
        Wc = rosseland_weight(uc)
        mc = build_solar_bcz_mixture(uc, T_eV=187.9, rho_gcc=0.187, abundance_set="AGSS09", N_eff_pauli_base=N_eff_nom_5)
        kR_b_orig = 1.0 / float(np.trapezoid(Wc / mc["kappa_tot_base_orig75"], uc))
        kR_b_pauli = 1.0 / float(np.trapezoid(Wc / mc["kappa_tot_base_pauli"], uc))
        S_nom = trk_budget_cm2g(55.845, 187.9, N_eff_nom_5)
        S_ne  = trk_budget_cm2g(55.845, 187.9, N_eff_Ne_core)
        _, kR_th_nom, _ = exact_water_filling(uc, Wc, mc["kappa_0"], mc["X_Fe"] * S_nom)
        _, kR_th_ne, _  = exact_water_filling(uc, Wc, mc["kappa_0"], mc["X_Fe"] * S_ne)
        conv_u.append({
            "N_u": nu_c,
            "u_max": umax_c,
            "kappa_R_base_orig75": float(kR_b_orig),
            "kappa_R_base_pauli": float(kR_b_pauli),
            "kappa_R_max_nom8p04": float(kR_th_nom),
            "pct_nom_vs_orig": float(100.0 * (kR_th_nom - kR_b_orig) / kR_b_orig),
            "pct_nom_vs_pauli": float(100.0 * (kR_th_nom - kR_b_pauli) / kR_b_pauli),
            "kappa_R_max_Ne8p65": float(kR_th_ne),
            "pct_Ne_vs_orig": float(100.0 * (kR_th_ne - kR_b_orig) / kR_b_orig),
            "pct_Ne_vs_pauli": float(100.0 * (kR_th_ne - kR_b_pauli) / kR_b_pauli),
        })
        print(f"  N_u={nu_c:4d}, u_max={umax_c:4.1f}: kR_orig={kR_b_orig:.6f}, kR_pauli={kR_b_pauli:.6f} | "
              f"nom8.04={kR_th_nom:.6f} (+{100*(kR_th_nom/kR_b_orig-1):.3f}% orig / +{100*(kR_th_nom/kR_b_pauli-1):.3f}% pauli) | "
              f"Ne8.65={kR_th_ne:.6f} (+{100*(kR_th_ne/kR_b_orig-1):.3f}% orig)")

    results["solar_bcz_mixtures"] = mix_results
    results["convergence"] = conv_u
    results["elapsed_sec"] = float(time.time() - t0)
    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\n[DONE Part 2] Saved {OUT_JSON} in {results['elapsed_sec']:.1f} s.")


if __name__ == "__main__":
    run_all_part2()
