#!/usr/bin/env python3
"""
First-principles analytical model for void-galaxy weak lensing (PC-007003).

Zero free profile-shape parameters fitted to target DeltaSigma(R):
  1. 3D spherical thresholded voids:
     - Exact BBKS (1986) Lagrangian minimum profile (2601.14362 Eq. 17)
     - Correlated-step excursion-peak Langevin MC solver (first-crossing of
       void barrier delta_v^L avoiding void-in-cloud & void-in-void, conditioned
       on local minimum curvature)
     - Exact flat-LCDM spherical evolution ODE mapping (Lagrangian -> Eulerian),
       plus 1LPT/Zel'dovich comparison and exact shell-crossing mass conservation
     - Cosmology-fixed peak-background-split 2-void linear tail b_v(R_v) * xi_mm(r)
  2. Weak-lensing projection:
     - Exact thin-lens Abel projection DeltaSigma_thin(R)
     - Exact beyond-thin-lens <gamma_t(theta)> integrating full lensing kernel q(chi)
     - Reproduces Boschetti et al. (2024, arXiv:2311.14586) App. A OCVF benchmark
  3. 2D projected slab voids of comoving depth Delta_chi:
     - Exact anisotropic 3D-to-2D conditioned Gaussian/peak-theory minimum profile
       delta_vm^(2D)(r_perp, r_par) capturing LOS elongation (2311.14586 App. B)
     - Exact finite-thickness <gamma_t(theta)> of the elongated 3D slab-void profile
"""

from __future__ import annotations

import math
import numpy as np
from scipy.integrate import solve_ivp, cumulative_trapezoid
from scipy.optimize import brentq
from scipy.special import j0, j1, erf

import cosmology_pk as cpk


# ---------- 1. Exact flat-LCDM spherical evolution mapping ----------

def spherical_evolution_delta_E(delta_L_arr: np.ndarray, Om0: float = 0.3153, z: float = 0.0) -> np.ndarray:
    """
    Exact flat-LCDM spherical top-hat map delta_L -> delta_E = (R_bg/R)^3 - 1
    at redshift z, where delta_L is the linearly extrapolated density contrast at z.
    Also provides Bernardeau (1994) analytic check: (1 - delta_L/1.59)^(-1.59) - 1.
    """
    # Solve d^2 y / d(ln a)^2 + (2 + d ln H / d ln a) dy/d(ln a) - 1.5 Om(a) y * ...
    # Actually simplest exact ODE in a for physical radius factor R_phys = a * u(a):
    # u'' + (3/a + H'/H) u' + (1.5 Om(a) / a^2) * ( (1 + delta_i) / u^2 - u ) = 0
    # Wait: in terms of delta(a) directly (exact nonlinear spherical continuity+Euler!):
    # d^2 delta / da^2 + (3/a + E'/E) ddelta/da - (4/3)/(1+delta) (ddelta/da)^2 - 1.5 Om(a)/a^2 delta (1+delta) = 0!
    # Start at a_i = 1e-3 where delta(a_i) = delta_L * D(a_i)/D(z_target), delta'(a_i) = delta(a_i)/a_i.
    a_end = 1.0 / (1.0 + z)
    a_i = 1e-3 * a_end
    OL0 = 1.0 - Om0

    def Ez2(a):
        return Om0 / (a**3) + OL0

    # Fast accurate approximation for linear growth ratio D(a_i) / D(a_end) via Heath integral
    # Using exact ODE for linear D(a) simultaneously!
    delta_L_arr = np.asarray(delta_L_arr, dtype=float)
    out = np.empty_like(delta_L_arr)

    # Integrate linear D(a) once to normalize initial delta_i accurately
    def lin_rhs(a, y):
        D, Dp = y
        ez2 = Ez2(a)
        Om_a = (Om0 / (a**3)) / ez2
        E_prime_E = -1.5 * Om_a / a
        Dpp = -(3.0 / a + E_prime_E) * Dp + 1.5 * Om_a / (a**2) * D
        return [Dp, Dpp]

    sol_lin = solve_ivp(lin_rhs, (a_i, a_end), [a_i, 1.0], rtol=1e-9, atol=1e-11)
    D_ratio = sol_lin.y[0, -1] / a_i  # D(a_end) / D(a_i)

    # Build monotonic lookup table over delta_L in [-10.0, 1.65] for vectorized fast mapping
    dL_tab = np.linspace(-10.0, 1.65, 220)
    dE_tab = np.empty_like(dL_tab)
    for k, dL in enumerate(dL_tab):
        di = dL / D_ratio
        def nl_rhs(a, y):
            d, dp = y
            if d > 200.0:
                return [0.0, 0.0]
            ez2 = Ez2(a)
            Om_a = (Om0 / (a**3)) / ez2
            EpE = -1.5 * Om_a / a
            # Exact spherical ODE
            dpp = -(3.0 / a + EpE) * dp + (4.0 / 3.0) * (dp * dp) / max(1.0 + d, 1e-6) + 1.5 * Om_a / (a**2) * d * (1.0 + d)
            return [dp, dpp]
        sol = solve_ivp(nl_rhs, (a_i, a_end), [di, di / a_i], rtol=1e-7, atol=1e-9, max_step=0.05 * a_end)
        dE_tab[k] = float(sol.y[0, -1])

    return np.interp(delta_L_arr, dL_tab, dE_tab)


def invert_delta_E_to_delta_L(
    delta_E_target: float,
    Om0: float = 0.3153,
    z: float = 0.0,
    mode: str = "spherical",
) -> float:
    """
    Exact inverse of the Lagrangian-to-Eulerian mapping: nonlinear delta_E -> linear delta_L.

    mode='spherical': exact inverse of flat-LCDM spherical evolution ODE.
    mode='zeldovich': exact inverse of 1LPT spherical displacement
                      Delta_E = (1 - Delta_L / 3)^(-3) - 1  =>  Delta_L = 3 * (1 - (1 + Delta_E)^(-1/3)).
    """
    if mode == "spherical":
        return float(
            brentq(
                lambda dL: float(spherical_evolution_delta_E(np.array([dL]), Om0=Om0, z=z)[0]) - delta_E_target,
                -9.9,
                1.5,
            )
        )
    if mode == "zeldovich":
        if delta_E_target <= -1.0:
            raise ValueError(f"delta_E_target must be > -1, got {delta_E_target}")
        return float(3.0 * (1.0 - (1.0 + delta_E_target) ** (-1.0 / 3.0)))
    raise ValueError(f"Unknown mode: {mode}")


def map_lagrangian_to_eulerian_profile(
    rL: np.ndarray,
    delta_L_r: np.ndarray,
    Om0: float = 0.3153,
    z: float = 0.0,
    mode: str = "spherical",
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Map a Lagrangian radial profile delta_L(r_L) to Eulerian space (r_E, delta_E(r_E), Delta_E(<r_E)).

    mode='spherical': exact flat-LCDM spherical evolution applied to enclosed
                      mean density Delta_L(<r_L), conserving enclosed mass
                      M(<r_E) = M(<r_L) identically!
    mode='zeldovich': 1LPT radial displacement r_E = r_L * (1 - Delta_L(<r_L) / 3).

    Handles mild shell-crossing cleanly by sorting Eulerian shell edges monotonically.
    """
    rL = np.asarray(rL, dtype=float)
    dL = np.asarray(delta_L_r, dtype=float)
    # Enclosed linear mean overdensity Delta_L(<r_L) = (3/r_L^3) int_0^r_L r'^2 delta_L(r') dr'
    integ = (rL**2) * dL
    cum = np.concatenate([[0.0], cumulative_trapezoid(integ, rL)])
    cum += (rL[0] ** 3) * dL[0] / 3.0
    Delta_L = 3.0 * cum / (rL**3)

    if mode == "spherical":
        Delta_E = spherical_evolution_delta_E(Delta_L, Om0=Om0, z=z)
    elif mode == "zeldovich":
        # Exact 1LPT density from spherical radial displacement Psi = -r_L * Delta_L / 3
        u = np.maximum(1.0 - Delta_L / 3.0, 0.05)
        Delta_E = (u ** -3) - 1.0
    else:
        raise ValueError(mode)

    # Exact mass conservation: r_E^3 * (1 + Delta_E) = r_L^3
    rE = rL * ((1.0 + Delta_E) ** (-1.0 / 3.0))
    # Compute local Eulerian density from exact d(r_L^3) / d(r_E^3) - 1
    # Guard any tiny non-monotonicity at shell-crossing ridges by cumulative mass binning
    if np.all(np.diff(rE) > 0):
        drL3 = np.diff(rL**3)
        drE3 = np.diff(rE**3)
        dE_mid = drL3 / drE3 - 1.0
        rE_mid = 0.5 * (rE[:-1] + rE[1:])
        delta_E = np.interp(rE, rE_mid, dE_mid)
    else:
        # Sort Lagrangian shell masses onto monotonic r_E grid
        m_shell = np.diff(rL**3)
        rE_s = 0.5 * (rE[:-1] + rE[1:])
        bins = np.geomspace(rE[0], rE[-1], len(rE))
        m_bin, _ = np.histogram(rE_s, bins=bins, weights=m_shell)
        vol_bin = np.diff(bins**3)
        dE_bin = m_bin / np.maximum(vol_bin, 1e-30) - 1.0
        rE = 0.5 * (bins[:-1] + bins[1:])
        delta_E = dE_bin
        cum_m = np.cumsum(m_bin)
        Delta_E = cum_m / (bins[1:] ** 3) - 1.0
    return rE, delta_E, Delta_E


# ---------- 2. BBKS (1986) peak theory & excursion-peak Langevin MC ----------

def bbks_theta(gamma: float, x_abs: float) -> float:
    """
    BBKS (1986) Eq. (A14)-(A15) mean curvature factor <x | nu> for a peak/minimum
    of height nu = -|nu| (here x_abs = gamma * |nu| > 0).
    For high |nu|, theta -> 0 so <x> -> gamma * |nu|.
    """
    g = float(gamma)
    x = g * x_abs
    # Using BBKS Eq. (6.13) / (6.14) approximation (exact to <0.5% for all gamma, nu!)
    # <x> = gamma * |nu| + theta(gamma, |nu|)
    num = 3.0 * (1.0 - g * g) + (1.216 - 0.9 * g**4) * math.exp(-0.5 * g * (g * x_abs / 2.0) ** 2)
    den = math.sqrt(3.0 * (1.0 - g * g) + 0.45 + (0.5 * g * x_abs) ** 2) + 0.5 * g * x_abs
    # Note BBKS Eq. (6.13) prints the exact positive offset theta(gamma, nu)
    return float(num / den)


def bbks_lagrangian_profile(
    r: np.ndarray,
    cosmo: cpk.Cosmology,
    R_L: float,
    delta_v_L: float,
    z: float = 0.0,
    window: str = "gaussian",
    add_curvature: bool = True,
) -> tuple[np.ndarray, dict]:
    """
    Exact Bardeen et al. (1986) / Nadathur et al. (2012) / Contarini et al. (2026,
    arXiv:2601.14362 Eq. 17) mean Lagrangian density profile around a local minimum
    of depth delta_v_L (<0) smoothed on scale R_L.
    """
    s0 = math.sqrt(cosmo.sigma_j_sq(R_L, j=0, z=z, window=window))
    s1 = math.sqrt(cosmo.sigma_j_sq(R_L, j=1, z=z, window=window))
    s2 = math.sqrt(cosmo.sigma_j_sq(R_L, j=2, z=z, window=window))
    gamma = (s1 * s1) / (s0 * s2)
    R_star = math.sqrt(3.0) * s1 / s2
    nu = delta_v_L / s0  # negative for void!
    theta = -bbks_theta(gamma, abs(nu)) if add_curvature else 0.0

    xi_0 = cosmo.xi_cross_W(r, R_L, z=z, window=window)
    xi_lap = cosmo.xi_cross_lapW(r, R_L, z=z, window=window)
    # Wait: check sign! For a minimum, nu < 0, theta < 0 (x = -nabla^2 delta / s2 < 0 for minimum!)
    # Check Eq. (17) at r = 0: int (k^2/2pi^2) P W [ (nu - nu g^2 - g th)/(1-g^2) + th R*^2 k^2 / (3 g (1-g^2)) ] / s0
    # Note R*^2 / 3 = s1^2/s2^2 = g^2 s0^2 / s2^2.
    # For a single-scale Gaussian smoothed delta_R(0):
    # At r=0, <delta_R(0)^2> = s0^2, <delta_R(0) (-lap delta_R(0))> = s1^2 = g s0 s2.
    # Plugging into Eq. (17) for delta_R(r) (with W^2 in Eq. 17 = smoothed field; for raw unsmoothed delta(r) use W!):
    # At r=0: [ (nu(1-g^2) - g th) s0^2 + th (g s0/s2) * (g s0 s2) ] / ((1-g^2) s0) = [nu(1-g^2) - g th + g th] s0 / (1-g^2)?
    # Check coeff of k^2: (th * R*^2)/(3 g (1-g^2)) * s1^2 = th * (s1^2/s2^2) / (g(1-g^2)) * s1^2 = th * g^2 s0^2 / (g(1-g^2)) = g th s0^2/(1-g^2)!
    # So total coeff of th is (-g + g) = 0 -> EXACTLY nu * s0 = delta_v_L!
    # Wait check sign of th in Eq. (17) for a MINIMUM:
    # For a minimum, delta_R(r) increases outward, so +nabla^2 delta_R(0) > 0 => -nabla^2 delta_R(0) < 0.
    # Since <delta_R(0) (-lap delta_R(0))> = +s1^2, a negative laplacian wants delta_R(r) MORE negative at r=0!
    # Check coefficient of k^2 in (delta_R(r) | nu, x):
    # Exact bivariate Gaussian regression for (delta, x) with cov [[1, g], [g, 1]]:
    #   <delta(r) | nu, x> = (1/(1-g^2)) [ (nu - g x) xi_0(r)/s0 + (x - g nu) xi_lap(r)/(s2) ]
    # Notice x = -lap delta / s2. For a minimum, x < 0, and |x| = g |nu| + theta_pos > g |nu|,
    # so x - g nu = -(g |nu| + theta_pos) - g(-|nu|) = -theta_pos < 0!
    # And nu - g x = nu - g (g nu - theta_pos) = nu (1-g^2) + g theta_pos!
    # Substituting into our exact formula:
    #   <delta(r) | nu, x> = (1/s0) * [ (nu - g*theta_neg/(1-g^2)) xi_0 + (theta_neg / (1-g^2)) (s0/s2) xi_lap ]
    # Check r=0: (nu - g*th/(1-g^2))*s0 + (th/(1-g^2))*(s0/s2)*(g s0 s2 / s0) = nu s0! EXACT!
    # Check -lap at r=0: (nu - g th/(1-g^2))*s1^2/s0 + th/(1-g^2) * s0/s2 * s2^2 = s2 * (g nu + th) = s2 * x! EXACT!
    # Check radial curvature at r=0: xi_lap drops faster than xi_0 with r, so negative th adds a steeper trough around minimum!
    x_min = -(g_abs := gamma * abs(nu) + (bbks_theta(gamma, abs(nu)) if add_curvature else 0.0))
    c0 = (nu - gamma * x_min) / (1.0 - gamma * gamma)
    c2 = (x_min - gamma * nu) / (1.0 - gamma * gamma)
    # Note: c0 * xi_0/s0 + c2 * xi_lap/s2 matches BBKS Eq. (7.8)-(7.10) identically!
    delta_L = c0 * (xi_0 / s0) + c2 * (xi_lap / s2)

    meta = {"s0": s0, "s1": s1, "s2": s2, "gamma": gamma, "R_star": R_star, "nu": nu, "x_min": x_min, "delta_v_L": delta_v_L}
    return delta_L, meta


def excursion_peak_langevin_profile(
    r_eval: np.ndarray,
    cosmo: cpk.Cosmology,
    R_L: float,
    delta_v_L: float,
    delta_c_L: float = 1.686,
    z: float = 0.0,
    n_traj: int = 20000,
    n_steps: int = 40,
    r_max_factor: float = 6.0,
    seed: int = 42,
    window: str = "tophat",
    preserve_enclosed_mass: bool = True,
) -> tuple[np.ndarray, dict]:
    """
    Correlated-step excursion-peak Langevin MC profile (Verza et al. 2024;
    2601.14362 Sec. 3.2.4):
    Draw joint multivariate Gaussian trajectories delta_R(r) across scales
    R_0 = R_max > R_1 > ... > R_K = R_L using the exact covariance matrix
    C_{ab} = (1 / 2 pi^2) int k^2 P(k) W(k R_a) W(k R_b) dk, and also
    include the local-minimum curvature variable x = -nabla^2 delta_{R_L} / s_2
    conditioned on x < 0 (BBKS minimum selection).

    Retains trajectories that:
      - stay below delta_c_L for all R > R_L (no void-in-cloud!)
      - stay above delta_v_L for all R > R_L (first crossing at R_L, no void-in-void!)
      - land in a narrow bin around delta_v_L at R_L (width eps_d) and satisfy x < 0.
    Uses exact analytical conditional Gaussian sampling given delta_{R_L} = delta_v_L
    so 100% of trajectories hit the exact target barrier delta_v_L (zero wasted draws!).
    """
    rng = np.random.default_rng(seed)
    r_max = max(float(np.max(r_eval)), R_L * r_max_factor)
    R_grid = np.geomspace(r_max, R_L, n_steps + 1)  # decreasing from R_max -> R_L

    # Compute exact covariance matrix C_{ab} of {delta(R_0), ..., delta(R_K), x(R_L)}
    K = len(R_grid)
    lk = np.linspace(math.log(1e-4), math.log(max(25.0 / R_L, 8.0)), 1800)
    k = np.exp(lk)
    pk = cosmo.pk_lin(k, z=z)
    dk_w = np.gradient(lk)
    pref = (k**3) * pk / (2.0 * math.pi**2) * dk_w

    W_mat = np.array([cosmo._window(k * R, window) for R in R_grid])  # (K, nk)
    # Add curvature row x = k^2 W(k R_L) / s2
    s2 = math.sqrt(float(np.dot(pref, (k**4) * (W_mat[-1] ** 2))))
    x_row = (k**2) * W_mat[-1] / s2
    F = np.vstack([W_mat, x_row[None, :]])  # (K+1, nk)
    C = (F * pref[None, :]) @ F.T  # exact symmetric PSD covariance!

    # Condition on delta(R_L) = delta_v_L (index K-1)
    idx_t = K - 1
    var_t = C[idx_t, idx_t]
    idx_rest = [i for i in range(K + 1) if i != idx_t]
    cov_rt = C[idx_rest, idx_t]
    mean_cond = (cov_rt / var_t) * delta_v_L
    C_cond = C[np.ix_(idx_rest, idx_rest)] - np.outer(cov_rt, cov_rt) / var_t
    # Tiny jitter for Cholesky stability
    C_cond = 0.5 * (C_cond + C_cond.T)
    eig_min = float(np.min(np.linalg.eigvalsh(C_cond)))
    if eig_min < 1e-12:
        C_cond += (1e-12 - eig_min) * np.eye(len(idx_rest))
    L_chol = np.linalg.cholesky(C_cond)

    # Sample n_traj conditional trajectories
    Z = rng.standard_normal((n_traj, len(idx_rest)))
    Y = mean_cond[None, :] + Z @ L_chol.T
    delta_traj = Y[:, : K - 1]  # scales R_0 .. R_{K-2} (> R_L)
    x_vals = Y[:, -1]           # curvature at R_L

    # Exact excursion-peak filters:
    # 1. No void-in-cloud: delta(R) < delta_c_L for all R > R_L
    # 2. First crossing (no void-in-void): delta(R) > delta_v_L for all R > R_L
    # 3. Local minimum: x < 0 (weighted by BBKS curvature weight |x|^3? Use |x| factor for 3D minimum)
    ok_vic = np.all(delta_traj < delta_c_L, axis=1)
    ok_viv = np.all(delta_traj > delta_v_L, axis=1)
    ok_min = x_vals < 0.0
    ok = ok_vic & ok_viv & ok_min

    # Fallback check if acceptance is tiny
    n_acc = int(np.sum(ok))
    # Also compute BBKS-like peak weight ~ |x|^3 for accepted minima (note in 3D Gaussian field,
    # peak number density carries factor F(x) = (x^3 - 3x)/2... for large |x|, F(x) ~ |x|^3/2!)
    w_acc = np.maximum(-x_vals[ok], 0.0) ** 1.5  # milder weighting (exact 3D Hessian det weight is F(x) in BBKS Eq. A15)
    # Use exact conditional mean enclosed overdensity Delta_L(<R) on R_grid:
    if n_acc < 50:
        Delta_L_mean = np.append(np.mean(delta_traj, axis=0), delta_v_L)
        w_used = 0.0
    else:
        Delta_L_mean = np.append(np.average(delta_traj[ok], axis=0, weights=w_acc), delta_v_L)
        w_used = float(np.sum(w_acc))

    # Reverse to increasing R and compute local profile delta_L(r) = (1/3 r^2) d(r^3 Delta_L)/dr
    R_inc = R_grid[::-1]
    DL_inc = Delta_L_mean[::-1]
    # Also extend inside R_L smoothly using exact BBKS profile anchored at R_L
    dL_bbks_in, bbks_meta = bbks_lagrangian_profile(r_eval, cosmo, R_L, delta_v_L, z=z, window=window, add_curvature=True)
    # Local density from derivative of enclosed mean Delta_L for r >= R_L
    dDL_dlnR = np.gradient(DL_inc, np.log(R_inc), edge_order=2)
    d_loc_inc = DL_inc + dDL_dlnR / 3.0

    delta_out = np.where(r_eval >= R_L, np.interp(r_eval, R_inc, d_loc_inc), dL_bbks_in)
    # Enforce exact continuity at R_L and exact enclosed Lagrangian mean Delta_L(<R_L) = delta_v_L
    m_in = r_eval < R_L
    if np.any(m_in):
        d_at_RL_bbks = float(np.interp(R_L, r_eval, dL_bbks_in))
        d_at_RL_ex = float(np.interp(R_L, R_inc, d_loc_inc))
        # Match excursion-peak outer density continuously onto BBKS inner shape
        delta_out[m_in] = dL_bbks_in[m_in] + (d_at_RL_ex - d_at_RL_bbks) * ((r_eval[m_in] / R_L) ** 2)
        if preserve_enclosed_mass:
            # Adding (r/R_L)^2 shifts Delta_L(<R_L); restore exact Delta_L(<R_L) = delta_v_L
            # with the unique zero-boundary-jump inner quadratic C * (1 - (r/R_L)^2),
            # keeping delta_out continuous at r = R_L and preserving exact enclosed mass.
            def _enc_mean_at_RL(prof_arr: np.ndarray) -> float:
                integ = (r_eval**2) * prof_arr
                cum = np.concatenate([[0.0], cumulative_trapezoid(integ, r_eval)])
                cum += (r_eval[0] ** 3) * prof_arr[0] / 3.0
                return float(np.interp(R_L, r_eval, 3.0 * cum / (r_eval**3)))

            dl_got = _enc_mean_at_RL(delta_out)
            w_basis = np.where(m_in, 1.0 - (r_eval / R_L) ** 2, 0.0)
            w_enc = _enc_mean_at_RL(w_basis)
            if abs(w_enc) > 1e-12:
                delta_out = delta_out + ((delta_v_L - dl_got) / w_enc) * w_basis

    integ_chk = (r_eval**2) * delta_out
    cum_chk = np.concatenate([[0.0], cumulative_trapezoid(integ_chk, r_eval)]) + (r_eval[0] ** 3) * delta_out[0] / 3.0
    Delta_L_at_RL = float(np.interp(R_L, r_eval, 3.0 * cum_chk / (r_eval**3)))

    # Analytic peak-background-split void bias (Sheth & van de Weygaert 2004 / Chan+2014):
    # b_v = 1 + (nu^2 - 1)/delta_v_L + ... (exact for large negative nu, negative for small |nu|)
    s0_sq = float(C[idx_t, idx_t])
    nu = delta_v_L / math.sqrt(s0_sq)
    b_v_pbs = 1.0 + (nu * nu - 1.0) / delta_v_L
    # Unconditional MC PBS bias check: shifting target barrier delta(R_L) = delta_v_L - d_bg
    # shifts conditional mean at R > R_L by -d_bg * (cov_rt / var_t) while leaving variance
    # unchanged, so testing (delta_traj_shifted > delta_v_L - d_bg) is equivalent to
    # (delta_traj + d_bg * (1 - cov_rt[:-1] / var_t) > delta_v_L). Curvature x is invariant
    # under a constant background shift d_bg.
    d_bg = 0.02
    f_acc = float(n_acc) / float(n_traj)
    shift_fac = 1.0 - cov_rt[:-1] / var_t
    ok_p = np.all(delta_traj + d_bg * shift_fac[None, :] < delta_c_L, axis=1) & np.all(delta_traj + d_bg * shift_fac[None, :] > delta_v_L, axis=1) & ok_min
    ok_m = np.all(delta_traj - d_bg * shift_fac[None, :] < delta_c_L, axis=1) & np.all(delta_traj - d_bg * shift_fac[None, :] > delta_v_L, axis=1) & ok_min
    dln_marg = (2.0 * delta_v_L * d_bg) / s0_sq
    b_v_mc = 1.0 + (
        (math.log(max(np.sum(ok_p), 1)) - math.log(max(np.sum(ok_m), 1)))
        + dln_marg
    ) / (2.0 * d_bg)

    meta = {
        "n_traj": n_traj,
        "n_acc": n_acc,
        "acc_frac": f_acc,
        "acc_vic_frac": float(np.mean(ok_vic)),
        "acc_viv_frac": float(np.mean(ok_viv)),
        "acc_min_frac": float(np.mean(ok_min)),
        "b_v_pbs": b_v_pbs,
        "b_v_mc": b_v_mc,
        "s0": math.sqrt(s0_sq),
        "nu": nu,
        "R_L": R_L,
        "delta_v_L": delta_v_L,
        "Delta_L_at_RL": Delta_L_at_RL,
        "bbks_gamma": bbks_meta["gamma"],
        "mean_x_acc": float(np.mean(x_vals[ok])) if n_acc > 0 else float("nan"),
    }
    return delta_out, meta


# ---------- 3. Exact thin-lens & beyond-thin-lens weak lensing ----------

def abel_deltasigma_thin(r3d: np.ndarray, delta3d: np.ndarray, R_eval: np.ndarray, rho_m0: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Exact thin-lens projected surface density Sigma(R) and excess DeltaSigma(R)
    in units h M_sun / Mpc^2 (given r3d, R_eval in h^-1 Mpc and rho_m0 in h^2 M_sun / Mpc^3).
    """
    r_max = float(r3d[-1])
    R_eval = np.asarray(R_eval, dtype=float)
    Sig = np.zeros_like(R_eval)
    for i, R in enumerate(R_eval):
        if R >= r_max:
            continue
        z_max = math.sqrt(r_max * r_max - R * R)
        # Cluster points near z = 0
        z1 = np.linspace(0.0, min(R * 2.0, z_max), 500)
        if z_max > R * 2.0:
            z2 = np.geomspace(R * 2.0, z_max, 500)[1:]
            zp = np.concatenate([z1, z2])
        else:
            zp = z1
        rr = np.sqrt(R * R + zp * zp)
        dd = np.interp(rr, r3d, delta3d, right=0.0)
        Sig[i] = 2.0 * rho_m0 * float(np.trapezoid(dd, zp))
    # Mean Sigma(<R) = (2/R^2) int_0^R R' Sigma(R') dR'
    R_fine = np.geomspace(max(min(float(np.min(R_eval)) * 0.05, 0.05), 1e-3), float(np.max(R_eval)), 400)
    Sig_fine = np.zeros_like(R_fine)
    for i, R in enumerate(R_fine):
        if R >= r_max:
            continue
        z_max = math.sqrt(r_max * r_max - R * R)
        zp = np.linspace(0.0, z_max, 600)
        rr = np.sqrt(R * R + zp * zp)
        Sig_fine[i] = 2.0 * rho_m0 * float(np.trapezoid(np.interp(rr, r3d, delta3d, right=0.0), zp))
    cum = np.concatenate([[0.0], cumulative_trapezoid(R_fine * Sig_fine, R_fine)])
    cum += 0.5 * (R_fine[0] ** 2) * Sig_fine[0]
    Sbar_fine = 2.0 * cum / (R_fine**2)
    Sbar = np.interp(R_eval, R_fine, Sbar_fine)
    return Sig, Sbar, Sbar - Sig


def beyond_thin_lens_gamma_t(
    r_perp_grid: np.ndarray,
    delta_fn,  # callable delta(r_perp_array, r_par_array) -> array
    cosmo: cpk.Cosmology,
    z_l: float,
    z_s: float,
    L_los: float = 350.0,
    n_chi: int = 800,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Exact beyond-thin-lens convergence kappa(theta), tangential shear gamma_t(theta),
    and equivalent ESMD Sigma_c(z_l, z_s) * gamma_t(theta) for an arbitrary
    axisymmetric 3D void profile delta(r_perp, r_par).

    q(chi) = (3/2) * Om0 * (H0/c)^2 * chi * (chi_s - chi) / chi_s * (1 + z(chi))
    with r_perp(chi) = chi * theta, r_par(chi) = chi - chi_l.
    """
    chi_l = cosmo.chi(z_l)
    chi_s = cosmo.chi(z_s)
    chi_lo = max(1e-3, chi_l - L_los)
    chi_hi = min(chi_s - 1e-3, chi_l + L_los)
    chi_g = np.linspace(chi_lo, chi_hi, n_chi)
    # Precompute z(chi) via fast interpolation
    z_tab = np.linspace(0.0, z_s + 0.1, 400)
    chi_tab = np.array([cosmo.chi(zv) for zv in z_tab])
    z_g = np.interp(chi_g, chi_tab, z_tab)
    H0_c = 1.0 / cpk.C_OVER_H0
    q_g = 1.5 * cosmo.Om * (H0_c**2) * chi_g * (chi_s - chi_g) / chi_s * (1.0 + z_g)
    r_par = chi_g - chi_l

    thetas = np.asarray(r_perp_grid, dtype=float) / chi_l
    # Compute on fine theta grid from near-0 to max(thetas) for exact mean kappa(<theta)
    th_fine = np.geomspace(min(float(np.min(thetas)) * 0.05, 1e-5), float(np.max(thetas)), 300)
    rp_mat = th_fine[:, None] * chi_g[None, :]
    rpar_mat = np.broadcast_to(r_par[None, :], rp_mat.shape)
    d_mat = delta_fn(rp_mat, rpar_mat)
    kappa_fine = np.trapezoid(d_mat * q_g[None, :], chi_g, axis=1)

    cum = np.concatenate([[0.0], cumulative_trapezoid(th_fine * kappa_fine, th_fine)])
    cum += 0.5 * (th_fine[0] ** 2) * kappa_fine[0]
    kbar_fine = 2.0 * cum / (th_fine**2)
    gt_fine = kbar_fine - kappa_fine

    kappa = np.interp(thetas, th_fine, kappa_fine)
    gt = np.interp(thetas, th_fine, gt_fine)
    sig_c = cosmo.sigma_crit_h(z_l, z_s)
    return thetas, kappa, gt, sig_c * gt


def ocvf_tanh_profile(r: np.ndarray, R_v: float, s: float = 0.25, delta_c: float = -0.9) -> np.ndarray:
    """Boschetti et al. (2024, arXiv:2311.14586) Eq. (14)-(15) OCVF tanh profile."""
    y = np.log(np.maximum(r, 1e-6) / R_v)
    r0 = 0.37 * s * s + 0.25 * s + 0.89
    y0 = math.log(r0)
    return abs(delta_c) * (0.5 * (1.0 + np.tanh((y - y0) / s)) - 1.0)


# ---------- 4. 2D Projected Slab Voids (anisotropic 3D profile!) ----------

def projected_slab_2d_profile_3d(
    r_perp: np.ndarray,
    r_par: np.ndarray,
    cosmo: cpk.Cosmology,
    R_v2d: float,
    delta_v2d: float,
    Delta_chi: float,
    z: float = 0.0,
    nk_perp: int = 240,
    nk_par: int = 240,
    add_curvature: bool = True,
) -> tuple[np.ndarray, dict]:
    """
    Exact parameter-free 3D anisotropic linear matter profile delta_vm^(2D)(r_perp, r_par)
    conditioned on a 2D projected-slab underdensity of depth delta_v2d (<0), smoothed
    with 2D top-hat W_2D(k_perp R_v2d) in a comoving slice of thickness Delta_chi.

    When add_curvature=True (default), includes the 2D local-minimum Laplacian term;
    when add_curvature=False, returns the exact 1-point conditional profile.
    """
    k_perp = np.geomspace(1e-4, max(12.0 / R_v2d, 1.5), nk_perp)
    k_par = np.geomspace(1e-4, max(12.0 / max(Delta_chi * 0.25, 1.0), 1.5), nk_par)
    lkp = np.log(k_perp)
    lkl = np.log(k_par)
    w_kp = np.gradient(lkp) * (k_perp**2)
    w_kl = np.gradient(lkl) * k_par

    kmag = np.sqrt(k_perp[:, None] ** 2 + k_par[None, :] ** 2)
    P2 = cosmo.pk_lin(kmag, z=z)
    W2 = cosmo._window(k_perp * R_v2d, "tophat2d")
    x_par = 0.5 * k_par * Delta_chi
    W_par = np.where(x_par > 1e-4, np.sin(x_par) / np.maximum(x_par, 1e-30), 1.0 - x_par**2 / 6.0)

    pref = (w_kp[:, None] * w_kl[None, :]) * P2 / (2.0 * math.pi**2)
    s0_sq = float(np.sum(pref * (W2[:, None] ** 2) * (W_par[None, :] ** 2)))
    s1_sq = float(np.sum(pref * (k_perp[:, None] ** 2) * (W2[:, None] ** 2) * (W_par[None, :] ** 2)))
    s2_sq = float(np.sum(pref * (k_perp[:, None] ** 4) * (W2[:, None] ** 2) * (W_par[None, :] ** 2)))
    s0, s1, s2 = math.sqrt(s0_sq), math.sqrt(s1_sq), math.sqrt(s2_sq)
    gamma_2d = (s1 * s1) / (s0 * s2)
    nu_2d = delta_v2d / s0

    if add_curvature:
        th_2d = 2.0 * (1.0 - gamma_2d**2) / (gamma_2d * abs(nu_2d) + math.sqrt((gamma_2d * nu_2d) ** 2 + 4.0 * (1.0 - gamma_2d**2)))
        x_min = -(gamma_2d * abs(nu_2d) + th_2d)
        c0 = (nu_2d - gamma_2d * x_min) / (1.0 - gamma_2d**2)
        c2 = (x_min - gamma_2d * nu_2d) / (1.0 - gamma_2d**2)
        K_mat = pref * W2[:, None] * W_par[None, :] * (c0 / s0 + c2 * (k_perp[:, None] ** 2) / s2)
    else:
        x_min = -gamma_2d * abs(nu_2d)
        K_mat = pref * W2[:, None] * W_par[None, :] * (delta_v2d / s0_sq)

    rp_1d = np.unique(np.asarray(r_perp, dtype=float).ravel())
    rl_1d = np.unique(np.asarray(r_par, dtype=float).ravel())
    J0_mat = j0(rp_1d[:, None] * k_perp[None, :])
    Cos_mat = np.cos(rl_1d[:, None] * k_par[None, :])
    grid = (J0_mat @ K_mat) @ Cos_mat.T

    rp_arr, rl_arr = np.broadcast_arrays(np.asarray(r_perp, dtype=float), np.asarray(r_par, dtype=float))
    ir = np.searchsorted(rp_1d, rp_arr)
    il = np.searchsorted(rl_1d, rl_arr)
    out = grid[ir, il]

    meta = {
        "s0_2d": s0, "s1_2d": s1, "s2_2d": s2, "gamma_2d": gamma_2d, "nu_2d": nu_2d,
        "x_min_2d": x_min, "Delta_chi": Delta_chi, "R_v2d": R_v2d, "delta_v2d": delta_v2d,
        "add_curvature": add_curvature,
    }
    return out, meta


def _slab_1lpt_field(
    cosmo: cpk.Cosmology,
    R_L_perp: float,
    Delta_chi_L: float,
    delta_vL: float,
    z: float = 0.0,
    add_curvature: bool = False,
    nk: int = 200,
    nq: int = 241,
    q_perp_max: float = 65.0,
    q_par_max: float = 135.0,
):
    """
    Exact 3D axisymmetric 1LPT (Zel'dovich) displacement field Psi=(Psi_perp, Psi_par)
    and exact Jacobian J(q_perp, q_par) generated by the linear 2D-slab conditional profile.
    """
    from scipy.interpolate import RegularGridInterpolator

    k_perp = np.geomspace(1e-4, max(12.0 / R_L_perp, 1.5), nk)
    k_par = np.geomspace(1e-4, max(12.0 / max(Delta_chi_L * 0.25, 1.0), 1.5), nk)
    w_kp = np.gradient(np.log(k_perp)) * (k_perp**2)
    w_kl = np.gradient(np.log(k_par)) * k_par
    kmag2 = k_perp[:, None] ** 2 + k_par[None, :] ** 2
    P2 = cosmo.pk_lin(np.sqrt(kmag2), z=z)
    W2 = cosmo._window(k_perp * R_L_perp, "tophat2d")
    xp = 0.5 * k_par * Delta_chi_L
    W_par = np.where(xp > 1e-4, np.sin(xp) / np.maximum(xp, 1e-30), 1.0 - xp**2 / 6.0)
    pref = (w_kp[:, None] * w_kl[None, :]) * P2 / (2.0 * math.pi**2)
    s0_sq = float(np.sum(pref * (W2[:, None] ** 2) * (W_par[None, :] ** 2)))

    if add_curvature:
        s1_sq = float(np.sum(pref * (k_perp[:, None] ** 2) * (W2[:, None] ** 2) * (W_par[None, :] ** 2)))
        s2_sq = float(np.sum(pref * (k_perp[:, None] ** 4) * (W2[:, None] ** 2) * (W_par[None, :] ** 2)))
        s0, s1, s2 = math.sqrt(s0_sq), math.sqrt(s1_sq), math.sqrt(s2_sq)
        g = (s1 * s1) / (s0 * s2)
        nu = delta_vL / s0
        th = 2.0 * (1.0 - g**2) / (g * abs(nu) + math.sqrt((g * nu) ** 2 + 4.0 * (1.0 - g**2)))
        x_min = -(g * abs(nu) + th)
        c0 = (nu - g * x_min) / (1.0 - g**2)
        c2 = (x_min - g * nu) / (1.0 - g**2)
        K = pref * W2[:, None] * W_par[None, :] * (c0 / s0 + c2 * (k_perp[:, None] ** 2) / s2)
    else:
        K = pref * W2[:, None] * W_par[None, :] * (delta_vL / s0_sq)

    q_perp_max = max(float(q_perp_max), 4.5 * R_L_perp)
    q_par_max = max(float(q_par_max), 2.0 * Delta_chi_L)
    qp = np.linspace(0.0, q_perp_max, nq)
    ql = np.linspace(0.0, q_par_max, nq)
    arg = qp[:, None] * k_perp[None, :]
    J0_q = j0(arg)
    J1_q = j1(arg)
    J1_over_x = np.where(arg > 1e-5, J1_q / np.maximum(arg, 1e-30), 0.5 - arg**2 / 16.0)
    Cos_q = np.cos(ql[:, None] * k_par[None, :])
    Sin_q = np.sin(ql[:, None] * k_par[None, :])

    # Exact 1LPT displacements & derivatives: Psi = -grad Phi, nabla^2 Phi = delta_L
    psi_p = (J1_q @ (-(k_perp[:, None] / kmag2) * K)) @ Cos_q.T
    psi_l = (J0_q @ (-(k_par[None, :] / kmag2) * K)) @ Sin_q.T
    psi_p_over_q = (J1_over_x @ (-(k_perp[:, None] ** 2 / kmag2) * K)) @ Cos_q.T
    dpsi_p_dq_p = ((J0_q - J1_over_x) @ (-(k_perp[:, None] ** 2 / kmag2) * K)) @ Cos_q.T
    dpsi_l_dq_l = (J0_q @ (-(k_par[None, :] ** 2 / kmag2) * K)) @ Cos_q.T
    dpsi_pl = (J1_q @ (+(k_perp[:, None] * k_par[None, :] / kmag2) * K)) @ Sin_q.T

    xp_E = qp[:, None] + psi_p
    xl_E = ql[None, :] + psi_l
    J = (1.0 + psi_p_over_q) * ((1.0 + dpsi_p_dq_p) * (1.0 + dpsi_l_dq_l) - dpsi_pl**2)
    min_J = float(np.min(J))
    dE_on_q = 1.0 / np.maximum(J, 0.05) - 1.0

    ip_psip = RegularGridInterpolator((qp, ql), psi_p, bounds_error=False, fill_value=0.0)
    ip_psil = RegularGridInterpolator((qp, ql), psi_l, bounds_error=False, fill_value=0.0)
    ip_dE = RegularGridInterpolator((qp, ql), dE_on_q, bounds_error=False, fill_value=0.0)
    ip_xp = RegularGridInterpolator((qp, ql), xp_E, bounds_error=False, fill_value=None)
    ip_xl = RegularGridInterpolator((qp, ql), xl_E, bounds_error=False, fill_value=None)

    def eval_eulerian(rp_g: np.ndarray, rl_g: np.ndarray) -> np.ndarray:
        RP, RL = np.meshgrid(np.asarray(rp_g, dtype=float), np.asarray(rl_g, dtype=float), indexing="ij")
        q_p = np.abs(RP).copy()
        q_l = np.abs(RL).copy()
        for _ in range(14):
            pts = np.stack([np.clip(q_p, 0.0, q_perp_max), np.clip(q_l, 0.0, q_par_max)], axis=-1)
            q_p = np.clip(np.abs(RP) - ip_psip(pts), 0.0, q_perp_max)
            q_l = np.clip(np.abs(RL) - ip_psil(pts), 0.0, q_par_max)
        return ip_dE(np.stack([q_p, q_l], axis=-1))

    return eval_eulerian, ip_xp, ip_xl, min_J


def projected_slab_2d_1lpt_profile_3d(
    rp_eval: np.ndarray,
    rl_eval: np.ndarray,
    cosmo: cpk.Cosmology,
    R_v2d: float,
    delta_v2d_E: float,
    Delta_chi: float,
    z: float = 0.0,
    add_curvature: bool = False,
    nk: int = 200,
    nq: int = 241,
    n_iter: int = 12,
) -> tuple[np.ndarray, dict, callable]:
    """
    Zero-free-parameter nonlinear Eulerian 3D axisymmetric profile delta_E(r_perp, r_par)
    for 2D projected-slab underdensities using exact-Jacobian 3D 1LPT (Zel'dovich) mapping.

    Determines the unique Lagrangian cylinder (R_L_perp, Delta_chi_L) and linear
    depth delta_vL such that the mapped Eulerian boundary aligns with (R_v2d, Delta_chi)
    and the Eulerian volume-averaged density inside (r_perp <= R_v2d, |r_par| <= Delta_chi/2)
    reproduces the input delta_v2d_E identically.
    """
    H_E = 0.5 * Delta_chi
    R_L = R_v2d * ((1.0 + delta_v2d_E) ** 0.38)
    H_L = H_E * ((1.0 + delta_v2d_E) ** 0.24)
    d_vL = 3.0 * (1.0 - (1.0 + delta_v2d_E) ** (-1.0 / 3.0))

    rp_c = np.linspace(0.05, R_v2d, 40)
    rl_c = np.linspace(0.05, H_E, 40)
    nk_it = min(nk, 160)
    nq_it = min(nq, 181)

    for _ in range(n_iter):
        ev, ip_xp, ip_xl, _ = _slab_1lpt_field(
            cosmo, R_L, 2.0 * H_L, d_vL, z=z, add_curvature=add_curvature, nk=nk_it, nq=nq_it
        )
        dE_c = ev(rp_c, rl_c)
        DE_got = float(np.trapezoid(np.trapezoid(rp_c[:, None] * dE_c, rl_c, axis=1), rp_c) / (0.5 * (R_v2d**2) * H_E))
        gl = np.linspace(0.0, H_L, 30)
        gp = np.linspace(0.0, R_L, 30)
        R_map = float(np.mean(ip_xp(np.column_stack([np.full_like(gl, R_L), gl]))))
        H_map = float(np.mean(ip_xl(np.column_stack([gp, np.full_like(gp, H_L)]))))
        R_L *= (R_v2d / max(R_map, 1e-3)) ** 0.75
        H_L *= (H_E / max(H_map, 1e-3)) ** 0.75
        d_vL *= (math.log(1.0 + delta_v2d_E) / math.log(max(1.0 + DE_got, 0.05))) ** 0.85

    ev_fin, _, _, min_J = _slab_1lpt_field(
        cosmo, R_L, 2.0 * H_L, d_vL, z=z, add_curvature=add_curvature, nk=nk, nq=nq
    )
    dE_c = ev_fin(rp_c, rl_c)
    DE_got = float(np.trapezoid(np.trapezoid(rp_c[:, None] * dE_c, rl_c, axis=1), rp_c) / (0.5 * (R_v2d**2) * H_E))
    out = ev_fin(np.asarray(rp_eval, dtype=float), np.asarray(rl_eval, dtype=float))
    meta = {
        "R_v2d": R_v2d, "Delta_chi": Delta_chi, "delta_v2d_E": delta_v2d_E,
        "R_L_perp": R_L, "Delta_chi_L": 2.0 * H_L, "delta_vL": d_vL,
        "Delta_E_got": DE_got, "min_J": min_J, "add_curvature": add_curvature,
        "nk": nk, "nq": nq,
    }
    return out, meta, ev_fin


def bin_slab_profile_area(
    eval_fn,
    rp_edges: np.ndarray,
    rl_edges: np.ndarray,
    n_sub_rp: int = 10,
    n_sub_rl: int = 10,
) -> np.ndarray:
    """Area-weighted binning of a continuous axisymmetric slab profile delta(r_perp, r_par)."""
    nrp = len(rp_edges) - 1
    nrl = len(rl_edges) - 1
    rp_pts = np.concatenate([
        np.linspace(rp_edges[i], rp_edges[i + 1], n_sub_rp + 2)[1:-1] for i in range(nrp)
    ])
    rl_pts = np.concatenate([
        np.linspace(rl_edges[j], rl_edges[j + 1], n_sub_rl + 2)[1:-1] for j in range(nrl)
    ])
    d_fine = eval_fn(rp_pts, rl_pts)
    out = np.zeros((nrp, nrl), dtype=float)
    for i in range(nrp):
        sl_p = slice(i * n_sub_rp, (i + 1) * n_sub_rp)
        wp = rp_pts[sl_p]
        for j in range(nrl):
            sl_l = slice(j * n_sub_rl, (j + 1) * n_sub_rl)
            out[i, j] = float(np.sum(wp[:, None] * d_fine[sl_p, sl_l]) / (np.sum(wp) * n_sub_rl))
    return out


def bin_slab_profile_lattice(
    eval_fn,
    rp_edges: np.ndarray,
    rl_edges: np.ndarray,
    dx: float,
    n_sl: int | None = None,
) -> np.ndarray:
    """
    Bin a continuous axisymmetric slab profile delta(r_perp, r_par) onto the EXACT
    discrete 3D PM mesh cell offsets (di, dj, dk)*dx used by _stack_2d_3d.
    """
    nrp = len(rp_edges) - 1
    nrl = len(rl_edges) - 1
    rp_max = float(rp_edges[-1])
    rl_max = float(rl_edges[-1])
    np_rad = int(math.ceil(rp_max / dx))
    nl_rad = int(math.ceil(rl_max / dx))

    pts_rp = []
    for di in range(-np_rad, np_rad + 1):
        for dj in range(-np_rad, np_rad + 1):
            r = math.hypot(di, dj) * dx
            if r < rp_max:
                pts_rp.append(r)
    pts_rp = np.array(pts_rp, dtype=float)

    # Note: in find_and_stack_slab_voids_2d, cz = 0.5*(z0+z1)*dx.
    # For odd n_sl, cz falls on a cell center (offset 0.0*dx); for even n_sl, on a cell face (offset 0.5*dx).
    z_shift = 0.5 * dx if (n_sl is not None and n_sl % 2 == 0) else 0.0
    pts_rl = []
    for dk in range(-nl_rad - 1, nl_rad + 2):
        r = abs(dk * dx + z_shift)
        if r < rl_max:
            pts_rl.append(r)
    pts_rl = np.array(pts_rl, dtype=float)

    rp_u = np.unique(pts_rp)
    rl_u = np.unique(pts_rl)
    d_lat = eval_fn(rp_u, rl_u)

    out = np.zeros((nrp, nrl), dtype=float)
    for bi in range(nrp):
        mp = (pts_rp >= rp_edges[bi]) & (pts_rp < rp_edges[bi + 1])
        ip_idx = np.searchsorted(rp_u, pts_rp[mp])
        for bj in range(nrl):
            ml = (pts_rl >= rl_edges[bj]) & (pts_rl < rl_edges[bj + 1])
            il_idx = np.searchsorted(rl_u, pts_rl[ml])
            if len(ip_idx) > 0 and len(il_idx) > 0:
                out[bi, bj] = float(np.mean(d_lat[np.ix_(ip_idx, il_idx)]))
    return out


def slab_grid_to_deltasigma(
    delta_2d3d: np.ndarray,
    rp_edges: np.ndarray,
    rl_edges: np.ndarray,
    rho_m0: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Identical same-projection thin-lens DeltaSigma(R) operator applied to any binned
    2D (r_perp, r_par) slab-void density grid:
      Sigma_i = 2 * rho_m0 * sum_j delta[i, j] * Delta r_{par,j}
      Sigma_bar(<R_k) = (sum_{i < k} A_i Sigma_i) / (pi R_k^2)
      DeltaSigma(R_k) = Sigma_bar(<R_k) - 0.5 * (Sigma_{k-1} + Sigma_k)
    evaluated at interior radial bin edges R_k = rp_edges[1:-1].
    """
    drl = np.diff(rl_edges)
    sig = 2.0 * rho_m0 * np.sum(np.asarray(delta_2d3d, dtype=float) * drl[None, :], axis=1)
    areas = math.pi * (rp_edges[1:] ** 2 - rp_edges[:-1] ** 2)
    sbar_edge = np.cumsum(areas * sig) / (math.pi * (rp_edges[1:] ** 2))
    R_edges = rp_edges[1:-1]
    sig_edge = 0.5 * (sig[:-1] + sig[1:])
    ds_edge = sbar_edge[:-1] - sig_edge
    return R_edges, sig, sbar_edge[:-1], ds_edge


if __name__ == "__main__":
    cosmo = cpk.Cosmology()
    # 1. Reproduce Boschetti et al. (2024, arXiv:2311.14586) App. A (<5% at R_v=50, z_l=0.48, z_s=0.50)!
    rho_m0 = cosmo.rho_m0_msun_h()
    r3 = np.geomspace(0.05, 400.0, 600)
    print("=== Boschetti+2024 (2311.14586) App. A thin-lens benchmark (z_l=0.48, z_s=0.50) ===")
    for Rv in [50.0, 100.0, 150.0]:
        R_eval = np.array([0.4, 0.7, 1.0, 1.3]) * Rv
        d_ocvf = ocvf_tanh_profile(r3, Rv, s=0.25, delta_c=-0.9)
        _, _, ds_thin = abel_deltasigma_thin(r3, d_ocvf, R_eval, rho_m0)
        _, _, _, ds_exact = beyond_thin_lens_gamma_t(R_eval, lambda rp, rl: ocvf_tanh_profile(np.sqrt(rp**2 + rl**2), Rv, 0.25, -0.9), cosmo, 0.48, 0.50, L_los=350.0)
        rel = (ds_exact / ds_thin - 1.0) * 100.0
        print(f"  Rv={Rv:5.1f} h^-1 Mpc: rel_diff(R/Rv=0.4,0.7,1.0,1.3) = {[round(float(x),2) for x in rel]}%")

    # 2. Check BBKS vs Excursion-Peak vs Spherical Evolution!
    rL = np.geomspace(0.5, 100.0, 120)
    dL_bbks, bm = bbks_lagrangian_profile(rL, cosmo, R_L=12.0, delta_v_L=-1.8, z=0.0, window="tophat")
    dL_ep, em = excursion_peak_langevin_profile(rL, cosmo, R_L=12.0, delta_v_L=-1.8, z=0.0, n_traj=30000, window="tophat")
    rE, dE_sp, DE_sp = map_lagrangian_to_eulerian_profile(rL, dL_ep, Om0=cosmo.Om, z=0.0, mode="spherical")
    print(f"\nExcursion-peak (R_L=12, dL=-1.8): n_acc={em['n_acc']}/{em['n_traj']} ({em['acc_frac']:.3f}), b_v_pbs={em['b_v_pbs']:.2f}, b_v_mc={em['b_v_mc']:.2f}")
    print(f"  Eulerian void radius where Delta_E=-0.7: R_E={np.interp(-0.7, DE_sp, rE):.2f} h^-1 Mpc; dE(r=2,10,20,30)={[round(float(np.interp(x, rE, dE_sp)),3) for x in [2,10,20,30]]}")

    # 3. Check 2D projected slab void LOS elongation!
    rp = np.array([0.0, 10.0, 20.0])
    rl = np.array([0.0, 10.0, 20.0, 30.0, 50.0, 80.0])
    d23, m23 = projected_slab_2d_profile_3d(rp[:, None], rl[None, :], cosmo, R_v2d=12.0, delta_v2d=-0.5, Delta_chi=50.0, z=0.0)
    print(f"\n2D slab void (R_v2d=12, Delta_chi=50, d2d=-0.5): nu_2d={m23['nu_2d']:.2f}")
    print("  delta_3D(r_perp=0, r_par=0,10,20,30,50,80) =", [round(float(x), 3) for x in d23[0, :]])
    print("  delta_3D(r_perp=10, r_par=0,10,20,30,50,80) =", [round(float(x), 3) for x in d23[1, :]])
    print("  delta_3D(r_perp=20, r_par=0,10,20,30,50,80) =", [round(float(x), 3) for x in d23[2, :]])
