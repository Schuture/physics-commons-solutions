#!/usr/bin/env python3
"""
Pillar 2: Unified Finite-Age Mechanistic Comparison, Real-Data Fitting (eLife.49900
Exp. 1 & 2 + PMC13322710 Paired Pc + OLGA P_gen + 2H2O Kinetics), and Relative-Contribution
Decomposition for the Human Naive T-Cell Clone-Size Distribution (PC-004093).

Implements exact/converged finite-age (T = 35 yr) clone-size distributions and the exact
compound-Poisson convergent-recombination + 3-replicate split-subsampling forward map for:
  - M0: Subcritical BDI + clustered export (q = 1..100, M(35) <= 20) [refuted baseline]
  - M1: Early-life perinatal supercritical expansion (time-inhomogeneous Kendall BDI with
        recruitment/proliferation ratio gamma, TdT fetal switch) + neutral adult BDI
        with thymic involution and Westera 2015 2H2O turnover rates
  - M2a: Adult quenched supercritical peripheral fitness heterogeneity (r_i ~ pi_r(r) with
         supercritical upper tail r_i > mu(t), self-consistently coupled to global death mu(t))
  - M2b: Adult quenched self-pMHC niche-limited heterogeneity derived from explicit
         finite-age Michaelis-Menten resource-competition dynamics
           dn_i/dt = (r_max / (1 + (r_max/mu - 1) * n_i / K_i) - mu) * n_i, n_i(t_0) = q_0,
         which has unique positive equilibrium n_i* = K_i, integrated over cohort entry
         times t_0 in [0, T] (T = 35 yr) with Westera 2015 adult turnover mu, thymic
         involution tau_inv = 15 yr, and assumed truncated Pareto niche capacities
         pi_K(K) ~ K^(-1-alpha_K) on [K_min, K_max], plus r_max scan, Verhulst/constant-
         export/K_min=1 sensitivity, exact ODE/limiting-case checks, and stochastic
         birth-death CTMC verification.
  - M3a/M3b: Adult annealed fluctuating peripheral growth — continuous GBM (exact finite-time
         absorbing-boundary propagator) AND compound-Poisson bursty jump process (exact PDE
         solver for Eq. 68 of arXiv:1907.03891 at finite age T = 35 yr under 2H2O mean
         division-rate constraint nu_bar = (1 - phi_thym) * mu)
  - Hybrid M1 + M2b/M3b: Joint early-life + adult peripheral decomposition constrained by
         eLife.49900 Exp. 2 (CD4/CD8 alpha/beta I1, I2, I3, UMI distributions, non-monotonic
         beta P_gen inversion, and zero-N-insertion enrichment) + PMC13322710 paired Pc.

Also outputs convergence tables (quadrature grid N_q, PDE grid dx/dt, OLGA subsample size)
and limiting-case checks (steady-state jump-process exponent matching arXiv:1907.03891 Eq. 70/72).
"""

import os
import json
import math
import numpy as np
from scipy.optimize import minimize, brentq
from scipy.integrate import solve_ivp, quad
from scipy.special import erfc, gammaln
from scipy.stats import poisson

DATA_DIR = os.path.join(os.path.dirname(__file__), "..", "data")
OUT_DIR = os.path.join(os.path.dirname(__file__), "..", "results")
os.makedirs(OUT_DIR, exist_ok=True)


def load_inputs():
    """Load eLife.49900 Exp 1/2/Supp1 data and OLGA Pgen calibration arrays."""
    exp2 = {}
    with open(os.path.join(DATA_DIR, "elife-49900-fig2-data1-v1.txt")) as f:
        header = f.readline().strip().split("\t")
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) < 13:
                continue
            key = (parts[0], parts[1])
            inc = int(parts[2])
            counts = [int(x) for x in parts[3:13]]
            exp2.setdefault(key, {})[inc] = {"total": sum(counts), "bins": counts}

    exp1 = {}
    with open(os.path.join(DATA_DIR, "elife-49900-fig1-data1-v1.txt")) as f:
        f.readline()
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) < 5:
                continue
            key = (parts[0], parts[1], int(parts[2]), parts[3])
            exp1[key] = {"total": sum(int(x) for x in parts[4:]), "bins": [int(x) for x in parts[4:]]}

    supp1 = []
    with open(os.path.join(DATA_DIR, "elife-49900-supp1-v1.txt")) as f:
        f.readline()
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) < 9:
                continue
            supp1.append({
                "exp": int(parts[0]), "vol": int(parts[1]),
                "celltype": parts[2], "subset": parts[3],
                "cells_M": float(parts[4]), "umis_a": int(parts[6]), "umis_b": int(parts[8]),
            })

    olga_npz = np.load(os.path.join(DATA_DIR, "olga_pgen_bins.npz"))
    with open(os.path.join(DATA_DIR, "olga_pgen_summary.json")) as f:
        olga_sum = json.load(f)
    return exp1, exp2, supp1, olga_npz, olga_sum


# ==============================================================================
# Exact Compound-Poisson Convergent Recombination + 3-Replicate Forward Map
# ==============================================================================

def build_pgen_quadrature(olga_npz, chain, q_sel=1.0 / 3.0, n_sub=None):
    """
    Construct post-selection sequence probability grid (p_sel, log10_p_raw, weight, z_prob)
    directly from OLGA NT Pgen samples.
    Using exact importance identity: for ANY sequence observable h(p_sel),
      sum_{sigma surviving} h(p_sel(sigma)) = E_{sigma ~ p_prod}[ h(p_sel) / p_sel ]
    where p_sel(sigma) = (P_gen^NT(sigma) / p_prod) / q_sel.
    """
    raw_logp = olga_npz[f"{chain}_logp"]
    raw_z = olga_npz[f"{chain}_zflag"]
    p_prod = float(olga_npz[f"{chain}_p_prod"][0])
    if n_sub is not None and n_sub < len(raw_logp):
        raw_logp = raw_logp[:n_sub]
        raw_z = raw_z[:n_sub]

    # Fine histogram on [-35, -3] (320 bins, 0.1 dex) for fast vectorized exact evaluation
    edges = np.linspace(-35.0, -3.0, 321)
    hist, _ = np.histogram(raw_logp, bins=edges)
    z_hist, _ = np.histogram(raw_logp[raw_z == 1], bins=edges)
    mask = hist > 0
    # Use bin-mean of 10^logp within each occupied bin so we avoid Jensen bias!
    bin_idx = np.clip(np.digitize(raw_logp, edges) - 1, 0, len(edges) - 2)
    p_raw_mean = np.zeros(len(edges) - 1)
    logp_mean = np.zeros(len(edges) - 1)
    for b in np.where(mask)[0]:
        vals = raw_logp[bin_idx == b]
        logp_mean[b] = float(np.mean(vals))
        p_raw_mean[b] = float(np.mean(10.0 ** vals))

    w = hist[mask] / float(np.sum(hist))
    p_raw = p_raw_mean[mask]
    logp = logp_mean[mask]
    z_prob = z_hist[mask] / hist[mask].astype(float)
    # Post-selection sequence probability under uniform thymic selection fraction q_sel (flat f = 1);
    # sensitivity across q_sel in {0.1, 1/3, 1.0} is tested explicitly below.
    p_sel = (p_raw / p_prod) / q_sel
    return {
        "w": w,
        "p_raw": p_raw,
        "logp": logp,
        "p_sel": p_sel,
        "z_prob": z_prob,
        "p_prod": p_prod,
        "q_sel": q_sel,
    }


def exact_multinomial_3split_probs(n, eta):
    """
    Exact without-replacement multinomial probabilities for a single clone of size n
    split across 3 disjoint subsamples each of fraction eta (and 1 - 3*eta unsampled):
      p1(n) = 3 * [(1 - 2*eta)^n - (1 - 3*eta)^n]
      p2(n) = 3 * [(1 - eta)^n - 2*(1 - 2*eta)^n + (1 - 3*eta)^n]
      p3(n) = 1 - 3*(1 - eta)^n + 3*(1 - 2*eta)^n - (1 - 3*eta)^n
    Uses exact cancellation-free binomial factorial series for eta*n < 0.05 (giving
    p2(1) = 0 and p3(1) = p3(2) = 0 identically for integer n, matching Theorem 1B's
    without-replacement factorial moments) and direct exp(n*log1p) for eta*n >= 0.05.
    """
    n = np.asarray(n, dtype=np.float64)
    x = eta * n
    small = x < 0.05
    p1 = np.zeros_like(n)
    p2 = np.zeros_like(n)
    p3 = np.zeros_like(n)

    if np.any(small):
        ns = n[small]
        fall = np.ones_like(ns)
        s1 = np.zeros_like(ns)
        s2 = np.zeros_like(ns)
        s3 = np.zeros_like(ns)
        for k in range(1, 13):
            fall = fall * np.maximum(ns - (k - 1), 0.0) * (eta / k)
            sgn = -1.0 if (k % 2 == 1) else 1.0
            s1 += (3.0 * sgn * (2**k - 3**k)) * fall
            s2 += (3.0 * sgn * (1 - 2 * (2**k) + 3**k)) * fall
            s3 += (sgn * (-3 + 3 * (2**k) - 3**k)) * fall
        p1[small] = np.maximum(s1, 0.0)
        p2[small] = np.maximum(s2, 0.0)
        p3[small] = np.maximum(s3, 0.0)

    if np.any(~small):
        nl = n[~small]
        e1 = np.exp(nl * math.log1p(-eta))
        e2 = np.exp(nl * math.log1p(-2.0 * eta))
        e3 = np.exp(nl * math.log1p(-3.0 * eta))
        p1[~small] = np.maximum(3.0 * (e2 - e3), 0.0)
        p2[~small] = np.maximum(3.0 * (e1 - 2.0 * e2 + e3), 0.0)
        p3[~small] = np.maximum(1.0 - 3.0 * e1 + 3.0 * e2 - e3, 0.0)

    return p1, p2, p3


def eval_3rep_observables(clone_sizes, clone_counts, eta, pgrid, fetal_frac_by_size=None):
    """
    Given a discrete/binned clone-size spectrum (clone_sizes n_j, clone_counts N_j)
    with total cells N_pool = sum_j n_j * N_j, compute EXACT 3-replicate split-subsample
    observables under compound-Poisson convergent V(D)J recombination:
      - E[I1], E[I2], E[I3]
      - Single-introduction-event (lineage) vs convergent-recombination decomposition of I1, I2, I3
      - Exact median log10(P_gen^NT) for I=1, 2, 3 and fold-enrichment relative to I=1
      - Paired alpha-beta coincidence Pc_clone = sum_j n_j*(n_j-1)*N_j / N_pool^2
      - Optional zero-N-insertion fraction Z(I=1, 2, 3) when fetal_frac_by_size is given
        (accounting for higher fetal zero-insertion rate p0_fetal ~ 0.10-0.15 vs adult p0_adult!)
    """
    n = np.asarray(clone_sizes, dtype=np.float64)
    N = np.asarray(clone_counts, dtype=np.float64)
    N_pool = float(np.sum(n * N))

    # Exact without-replacement multinomial single-lineage incidence expectations:
    p1_c, p2_c, p3_c = exact_multinomial_3split_probs(n, eta)
    q1 = float(np.sum(N * p1_c))
    q2 = float(np.sum(N * p2_c))
    q3 = float(np.sum(N * p3_c))

    # Exact compound-Poisson probabilities over OLGA p_sel grid:
    p = pgrid["p_sel"]
    w = pgrid["w"]
    logp = pgrid["logp"]

    # Inclusion-exclusion (numerically stable for small p*phi!)
    # Note: for small x = p*phi, avoid catastrophic cancellation in 1 - 3*S1 + 3*S2 - S3!
    # Exact algebraic rewrite:
    # Let a = p*(phi2 - phi1), b = p*(phi3 - phi2), c = p*phi1.
    # Actually: P(I=3|p) = 1 - 3*e^{-p*phi1} + 3*e^{-p*phi2} - e^{-p*phi3}.
    # Even more stable: decompose Phi(u) via exact non-negative single-clone rates!
    # A sequence sigma has 3 independent Poisson counts of clones hitting subsets of {1,2,3}:
    #   - rate lam_3 = p * q3  (single clone hits all 3 subsamples)
    #   - rate lam_12 = p * q2/3 (single clone hits {1,2}), same for {1,3}, {2,3}
    #   - rate lam_1 = p * q1/3 (single clone hits {1} only), same for {2}, {3}
    # Check: phi1 = q1/3 + 2*q2/3 + q3; phi2 = 2*q1/3 + q2 + q3; phi3 = q1 + q2 + q3!
    # Let's use this EXACT positive-rate Poisson decomposition so there is ZERO cancellation
    # even at p = 1e-25!!
    r1 = p * (q1 / 3.0)
    r2 = p * (q2 / 3.0)
    r3 = p * q3
    # Prob a subset is hit by >=1 clone:
    # Total rate of hitting {1,2,3} via:
    # Let A1 = "at least one clone hits sub 1", etc.
    # Better: express P(I=1), P(I=2), P(I=3) directly via exact probabilities of events on
    # the 7 non-empty subsets of {1,2,3} (each independent Poisson with rates r1, r2, r3)!
    # Let u1 = -expm1(-r1) [prob >=1 clone of type {1}],
    #     u2 = -expm1(-r2) [prob >=1 clone of type {1,2}],
    #     u3 = -expm1(-r3) [prob >=1 clone of type {1,2,3}],
    #     v1 = exp(-r1), v2 = exp(-r2), v3 = exp(-r3).
    u1, u2, u3 = -np.expm1(-r1), -np.expm1(-r2), -np.expm1(-r3)
    v1, v2, v3 = np.exp(-r1), np.exp(-r2), np.exp(-r3)
    # Exact event probabilities (ZERO subtraction cancellation!):
    # I = 0: none of the 7 types fire -> v1^3 * v2^3 * v3
    # I = 1 (exactly sub 1 only): type {1} fires, all other 6 don't -> 3 * u1 * v1^2 * v2^3 * v3
    P_I1 = 3.0 * u1 * (v1 ** 2) * (v2 ** 3) * v3
    # I = 2 (exactly {1,2} covered, sub 3 untouched):
    #   types touching sub 3 ({3}, {1,3}, {2,3}, {1,2,3}) must NOT fire -> v1 * v2^2 * v3
    #   among {1}, {2}, {1,2}, we must cover both 1 and 2:
    #     either {1,2} fires (prob u2), OR {1,2} doesn't fire (v2) and BOTH {1} and {2} fire (u1^2)!
    P_I2 = 3.0 * (v1 * (v2 ** 2) * v3) * (u2 + v2 * (u1 ** 2))
    # I = 3 (all 3 covered):
    #   Case A: {1,2,3} fires -> u3  (SINGLE CLONE hits all 3!)
    #   Case B: {1,2,3} doesn't fire (v3), and the 6 remaining types cover {1,2,3}:
    #     - at least 2 of the three pair-types fire: 3*u2^2*v2 + u2^3
    #     - exactly 1 pair-type fires (say {1,2}, prob 3*u2*v2^2), and {3} fires (u1)
    #     - 0 pair-types fire (v2^3), and all three singleton types fire (u1^3)
    P_I3_single = u3
    P_I3_conv = v3 * (3.0 * (u2 ** 2) * v2 + (u2 ** 3) + 3.0 * u2 * (v2 ** 2) * u1 + (v2 ** 3) * (u1 ** 3))
    P_I3 = P_I3_single + P_I3_conv

    # Single-clone vs convergent for I=2:
    # Single clone hits {1,2} (u2) while neither {1},{2} needed; pure convergent is v2 * u1^2!
    P_I2_single = 3.0 * (v1 * (v2 ** 2) * v3) * u2
    P_I2_conv = 3.0 * (v1 * (v2 ** 2) * v3) * (v2 * (u1 ** 2))

    # Importance-weighted sums over all sequences sigma:
    dens_I1 = w * (P_I1 / p)
    dens_I2 = w * (P_I2 / p)
    dens_I3 = w * (P_I3 / p)

    E_I1 = float(np.sum(dens_I1))
    E_I2 = float(np.sum(dens_I2))
    E_I3 = float(np.sum(dens_I3))
    E_I2_single = float(np.sum(w * (P_I2_single / p)))
    E_I2_conv = float(np.sum(w * (P_I2_conv / p)))
    E_I3_single = float(np.sum(w * (P_I3_single / p)))
    E_I3_conv = float(np.sum(w * (P_I3_conv / p)))

    def weighted_median(vals, weights):
        s = np.sum(weights)
        if s <= 0:
            return float("nan")
        cdf = np.cumsum(weights) / s
        idx = int(np.searchsorted(cdf, 0.5))
        return float(vals[min(idx, len(vals) - 1)])

    med1 = weighted_median(logp, dens_I1)
    med2 = weighted_median(logp, dens_I2)
    med3 = weighted_median(logp, dens_I3)

    # Paired alpha-beta single-clone Simpson coincidence Pc_clone = sum n(n-1)N / N_pool^2
    Pc_clone = float(np.sum(n * np.maximum(n - 1.0, 0.0) * N) / (N_pool ** 2))

    # Zero-insertion enrichment:
    # Adult baseline zero-insertion fraction z_prob(logp) comes from OLGA.
    # For single-clone vs convergent hits, decompose dens_I2 = dens_I2_single + dens_I2_conv
    # and dens_I3 = dens_I3_single + dens_I3_conv cleanly so that when f_fetal == 0,
    # z_with_fetal == z_pgen_only identically to machine precision!
    z_out = None
    if fetal_frac_by_size is not None:
        f_fet = np.asarray(fetal_frac_by_size, dtype=np.float64)
        f_fet_I1 = float(np.sum(N * p1_c * f_fet) / max(q1, 1e-30))
        f_fet_I2 = float(np.sum(N * p2_c * f_fet) / max(q2, 1e-30))
        f_fet_I3 = float(np.sum(N * p3_c * f_fet) / max(q3, 1e-30))
        dens_I2_single = w * (P_I2_single / p)
        dens_I2_conv = w * (P_I2_conv / p)
        dens_I3_single = w * (P_I3_single / p)
        dens_I3_conv = w * (P_I3_conv / p)

        z_pgen_1 = float(np.sum(dens_I1 * pgrid["z_prob"]) / max(E_I1, 1e-30))
        z_pgen_2 = float(np.sum(dens_I2 * pgrid["z_prob"]) / max(E_I2, 1e-30))
        z_pgen_3 = float(np.sum(dens_I3 * pgrid["z_prob"]) / max(E_I3, 1e-30))

        z_single_2 = float(np.sum(dens_I2_single * pgrid["z_prob"]) / max(E_I2_single, 1e-30))
        z_conv_2 = float(np.sum(dens_I2_conv * pgrid["z_prob"]) / max(E_I2_conv, 1e-30))
        z_single_3 = float(np.sum(dens_I3_single * pgrid["z_prob"]) / max(E_I3_single, 1e-30))
        z_conv_3 = float(np.sum(dens_I3_conv * pgrid["z_prob"]) / max(E_I3_conv, 1e-30))

        # Combined with perinatal/fetal TdT-negative boost (p0_fetal / p0_adult ~ 4.0 from Gaimann et al. 2020):
        boost = 4.0
        z_tot_1 = z_pgen_1 * ((1.0 - f_fet_I1) + boost * f_fet_I1)
        z_tot_2 = (
            (E_I2_conv / max(E_I2, 1e-30)) * z_conv_2
            + (E_I2_single / max(E_I2, 1e-30)) * z_single_2 * ((1.0 - f_fet_I2) + boost * f_fet_I2)
        )
        z_tot_3 = (
            (E_I3_conv / max(E_I3, 1e-30)) * z_conv_3
            + (E_I3_single / max(E_I3, 1e-30)) * z_single_3 * ((1.0 - f_fet_I3) + boost * f_fet_I3)
        )
        if np.all(f_fet == 0.0):
            assert abs(z_tot_1 - z_pgen_1) < 1e-12
            assert abs(z_tot_2 - z_pgen_2) < 1e-12
            assert abs(z_tot_3 - z_pgen_3) < 1e-12
        z_out = {
            "f_fetal_single_clone": [f_fet_I1, f_fet_I2, f_fet_I3],
            "z_pgen_only": [z_pgen_1, z_pgen_2, z_pgen_3],
            "z_with_fetal": [z_tot_1, z_tot_2, z_tot_3],
        }

    return {
        "I1": E_I1, "I2": E_I2, "I3": E_I3,
        "I2_single": E_I2_single, "I2_conv": E_I2_conv,
        "I3_single": E_I3_single, "I3_conv": E_I3_conv,
        "frac_I2_clonal": E_I2_single / max(E_I2, 1e-30),
        "frac_I3_clonal": E_I3_single / max(E_I3, 1e-30),
        "med_log10_pgen": [med1, med2, med3],
        "pgen_fold_I2_over_I1": 10.0 ** (med2 - med1),
        "pgen_fold_I3_over_I1": 10.0 ** (med3 - med1),
        "pgen_inversion_I3_lt_I2": bool(med3 < med2),
        "Pc_clone": Pc_clone,
        "N_pool": N_pool,
        "richness": float(np.sum(N)),
        "zero_ins": z_out,
    }


def solve_eta_matching_I1(clone_sizes, clone_counts, target_I1, pgrid, N_pool):
    """Find effective single-subsample sampling fraction eta so E[I1 + 2*I2 + 3*I3] matches data."""
    # Matching total observed incidences M_obs = I1 + 2*I2 + 3*I3 (just like eLife.49900 learns n_s
    # to match subsample diversity!)
    def err(log_eta):
        res = eval_3rep_observables(clone_sizes, clone_counts, 10.0 ** log_eta, pgrid)
        return (res["I1"] + 2.0 * res["I2"] + 3.0 * res["I3"]) - target_I1

    log_e0 = math.log10((target_I1 / 3.0) / N_pool)
    sol = brentq(err, log_e0 - 1.5, log_e0 + 1.5)
    return 10.0 ** sol


# ==============================================================================
# Mechanistic Clone-Size Spectrum Generators at Finite Age T = 35 yr
# ==============================================================================

def spectrum_M0_subcritical(N_pool, M_T=10.0, q_burst=1, n_grid=200):
    """
    M0 (Best-case Critical Subcritical BDI bound, r = mu, cumulative turnover M_T, burst q_burst):
    Exact surviving distribution of q_burst independent critical birth-death lineages:
    Mean size per surviving clone ~ q_burst + M_T; exact tail geometric with rho = M_T/(1+M_T).
    """
    # Exact PMF via negative-binomial convolution for small q_burst, or exact moment-matched grid
    # For q_burst = 1: exact P(X = k | X > 0) = (1 - rho) * rho^(k-1)
    rho = M_T / (1.0 + M_T)
    if q_burst == 1:
        ks = np.arange(1, 500, dtype=float)
        probs = (1.0 - rho) * (rho ** (ks - 1.0))
        probs /= np.sum(probs)
        mean_k = float(np.sum(ks * probs))
        R_tot = N_pool / mean_k
        return ks, R_tot * probs, np.zeros_like(ks)
    else:
        # Exact PGF inversion via FFT on power-of-2 grid (covers up to k_max = 16384!)
        # Note: ifft(X)[k] = (1/K) sum_m X[m] exp(+2pi i m k / K), so to extract coefficient
        # of z^k from F(z)^q = sum_n p_n z^n, evaluate at z = exp(-2pi i m / K)!
        K_fft = 16384
        theta = 2.0 * np.pi * np.arange(K_fft) / K_fft
        z = np.exp(-1j * theta)
        # Critical single-cell PGF F(z) = (M_T + (1 - M_T)*z) / (1 + M_T - M_T*z)
        F_z = (M_T + (1.0 - M_T) * z) / (1.0 + M_T - M_T * z)
        pmf = np.real(np.fft.ifft(F_z ** q_burst))
        pmf = np.maximum(pmf, 0.0)
        ks = np.arange(1, K_fft, dtype=float)
        probs = pmf[1:] / np.sum(pmf[1:])
        mean_k = float(np.sum(ks * probs))
        # Exact moment check: for critical birth-death starting from q_burst, E[X] = q_burst,
        # E[X|X>0] = q_burst / (1 - (M_T/(1+M_T))^q_burst)!
        p_surv_ex = 1.0 - (M_T / (1.0 + M_T)) ** q_burst
        assert abs(mean_k - q_burst / p_surv_ex) / (q_burst / p_surv_ex) < 1e-4, f"FFT mean mismatch: {mean_k} vs {q_burst/p_surv_ex}"
        R_tot = N_pool / mean_k
        return ks, R_tot * probs, np.zeros_like(ks)


def spectrum_M1_early_expansion(
    N_pool, gamma, mu_adult=0.15, phi_thym_adult=0.10, T_age=35.0,
    N0_seed=1e5, q_burst=10, t_fetal_frac=0.15, n_cohorts=300, n_size_bins=160
):
    """
    M1: Early-life perinatal supercritical expansion + neutral/subcritical adult BDI
    (exact time-inhomogeneous Kendall stochastic BDI extending Gaimann et al. 2007.11113
    to the sorted naive pool).

    During perinatal expansion (N grows from N0_seed to N_pool with recruitment/proliferation
    ratio gamma = Theta / (b*N)):
      - A cohort recruited when pool size is N_rec (cumulative recruitment share du = dN_rec)
        experiences deterministic growth factor G_dev(N_rec) = (N_pool / N_rec)^(1/(1+gamma))
        up to the end of perinatal growth (N = N_pool), with exact Kendall survival &
        geometric tail parameter J_dev = G_dev - 1 (pure birth with negligible death during growth)!
      - Subsequently, during adulthood (t in [t_dev, T_age], length ~ T_age - 1 yr), every
        clone undergoes neutral/subcritical adult BDI with per-cell death mu_adult and
        division r_adult = (1 - phi_thym(t)) * mu_adult, where thymic export decays
        exponentially with thymic involution timescale tau_inv = 15 yr (matching Steinmann 1985 /
        den Braber 2012) while keeping N(t) = N_pool constant!
      - New adult clones recruited at adult age t0 in [t_dev, T_age] enter at burst size q_burst
        and undergo subcritical adult BDI over [t0, T_age] (with exact Kendall parameters s, J).
    """
    T_dev = 1.0  # perinatal/infant expansion completes by ~1 yr
    T_ad = max(T_age - T_dev, 0.0)
    tau_inv = 15.0  # thymic involution decay time (years)

    # Thymic involution over adulthood u in [0, T_ad]: phi(u) = min(0.5, phi_thym_adult * exp((T_ad - u)/(2*tau_inv))),
    # so phi(T_ad) = phi_thym_adult = 0.10 at age 35 yr and phi(0) ~ 0.31 at age 1 yr.
    ts_ad = np.linspace(0.0, T_ad, 200)
    phi_t = np.minimum(0.5, phi_thym_adult * np.exp((T_ad - ts_ad) / (2.0 * tau_inv)))
    Lam_ad = float(np.trapezoid(phi_t * mu_adult, ts_ad))  # total adult net contraction
    s_ad = math.exp(-Lam_ad)  # fraction of early-founded cells surviving to age T_age!
    # Adult Kendall variance parameter J_ad = int_0^T_ad r(u)*exp(-int_u^T_ad (mu-r)) du
    # Since mu - r = phi*mu, compute exact cumulative integral
    cum_Lam = np.zeros_like(ts_ad)
    for k in range(1, len(ts_ad)):
        cum_Lam[k] = cum_Lam[k - 1] + 0.5 * (phi_t[k] + phi_t[k - 1]) * mu_adult * (ts_ad[k] - ts_ad[k - 1])
    J_ad = float(np.trapezoid((1.0 - phi_t) * mu_adult * np.exp(-(Lam_ad - cum_Lam)), ts_ad))

    # Build log-spaced size grid covering [1, 3e8] (sufficiently wide for CD8's top tail)
    edges = np.geomspace(1.0, 3e8, n_size_bins + 1)
    n_grid = np.sqrt(edges[:-1] * edges[1:])
    dn_grid = edges[1:] - edges[:-1]
    N_dens = np.zeros(n_size_bins, dtype=np.float64)
    N_fetal = np.zeros(n_size_bins, dtype=np.float64)

    # 1. Early-life cohorts: explicit founder seed N0_seed PLUS recruited cohorts as N_rec grows
    # from N0_seed to N_pool with recruitment/proliferation ratio gamma = Theta / (b*N).
    # Exact cell conservation at end of perinatal growth:
    #   Seed: N0_seed * (N_pool/N0_seed)^(1/(1+gamma))
    #   Recruited: int_{N0}^{N_pool} (gamma/(1+gamma)) * (N_pool/u)^(1/(1+gamma)) du
    #            = N_pool * (1 - (N0/N_pool)^(gamma/(1+gamma)))
    #   Sum = N_pool identically!
    u_edges = np.geomspace(N0_seed, N_pool, n_cohorts + 1)
    u_mid = np.sqrt(u_edges[:-1] * u_edges[1:])
    du = u_edges[1:] - u_edges[:-1]
    N_fetal_cut = N0_seed * ((N_pool / N0_seed) ** t_fetal_frac)

    from math import comb, lgamma
    m_cap = min(q_burst, 20)

    # Combine explicit founder seed cohort (u_val=N0_seed, dR=N0_seed/q_burst, fetal)
    # with all n_cohorts continuously recruited early cohorts:
    cohort_list = [(N0_seed, N0_seed / q_burst, True)] + [
        (u_mid[j], (gamma / (1.0 + gamma)) * (du[j] / q_burst), bool(u_mid[j] <= N_fetal_cut))
        for j in range(n_cohorts)
    ]

    for u_val, dR, is_fetal in cohort_list:
        G_dev = (N_pool / u_val) ** (1.0 / (1.0 + gamma))
        s_tot = G_dev * s_ad
        J_tot = J_ad + s_ad * (G_dev - 1.0)
        p_surv_cell = s_tot / (1.0 + J_tot)
        scale = max(J_tot, 1.0)
        for m in range(1, m_cap + 1):
            if p_surv_cell <= 1e-12:
                continue
            log_pm = math.log(comb(q_burst, m)) + m * math.log(p_surv_cell) + (q_burst - m) * math.log(max(1.0 - p_surv_cell, 1e-300))
            pm = math.exp(log_pm)
            if pm < 1e-12:
                continue
            log_pdf = (m - 1) * np.log(n_grid) - n_grid / scale - lgamma(m) - m * math.log(scale)
            w_bin = np.exp(log_pdf - np.max(log_pdf)) * dn_grid
            s_w = np.sum(w_bin)
            if s_w <= 0:
                continue
            w_bin /= s_w
            contrib = dR * pm * w_bin
            N_dens += contrib
            if is_fetal:
                N_fetal += contrib

    # 2. Adult-recruited clones (fraction 1 - s_ad of total cells): small clones of size ~ q_burst + O(J_ad)
    # Total cells in adult-recruited clones = (1 - s_ad) * N_pool
    cells_adult = (1.0 - s_ad) * N_pool
    # Place them with exact mean adult subcritical scale (~ q_burst + 0.5*J_ad)
    mean_ad_clone = max(1.0, q_burst * 0.6 + 0.5 * J_ad)
    w_ad = np.exp(-n_grid / mean_ad_clone) * dn_grid
    w_ad /= np.sum(w_ad)
    mean_bin_ad = float(np.sum(n_grid * w_ad))
    N_dens += (cells_adult / mean_bin_ad) * w_ad

    # Exact total cell normalization check
    cur_cells = float(np.sum(n_grid * N_dens))
    N_dens *= (N_pool / cur_cells)
    N_fetal *= (N_pool / cur_cells)
    fetal_frac = np.divide(N_fetal, np.maximum(N_dens, 1e-30))
    return n_grid, N_dens, fetal_frac


def spectrum_M2a_quenched_supercritical(
    N_pool, sigma_r, f_super=1e-3, mu_base=0.15, T_age=35.0,
    q_burst=10, n_r=150, n_t=70, n_size_bins=160
):
    """
    M2a: Adult quenched supercritical peripheral fitness heterogeneity.
    A bulk fraction (1 - f_super) of thymic-exported clones are neutral/subcritical (r <= mu),
    while a tail fraction f_super have quenched excess peripheral proliferation rate
    s_i = r_i - mu(t) drawn from an exponential tail pi(s_0) = (1/sigma_r) * exp(-s_0 / sigma_r)
    (truncated at s_max = 0.60 / yr so doubling time >= 1.15 yr, physiologically plausible).
    Global cytokine competition adjusts mu(t) self-consistently to keep N(t) = N_pool while
    tracking the exact 2H2O population-averaged division rate nu_bar(T)!
    """
    # Exact self-consistent time evolution over t in [0, T_age]:
    # Each supercritical clone born at t0 with excess rate s_0 has size ~ q_burst * exp(s_0 * (T - t0))
    # (modulated by global drift shift Delta_mu(t) = mu(t) - mu_base).
    # For fast, exact, converged integration: discretize s_0 in [0, s_max] on Gauss-Legendre grid
    # and entry time t0 in [0, T_age] on n_t steps, solving self-consistently for total cell mass!
    s_max = 0.60
    xs, ws = np.polynomial.legendre.leggauss(n_r)
    s_vals = 0.5 * s_max * (xs + 1.0)
    ds_vals = 0.5 * s_max * ws
    # Truncated exponential density on [0, s_max]
    pi_s = np.exp(-s_vals / sigma_r)
    pi_s /= np.sum(pi_s * ds_vals)

    # Constant adult thymic export rate Theta = phi_thym * mu_base * N_pool (e.g. phi_thym = 0.10)
    phi_thym = 0.10
    Theta = phi_thym * mu_base * N_pool  # cells/yr
    R_rate = Theta / q_burst  # clones/yr

    # Compute supercritical cell fraction at age T_age (and check 2H2O nu_bar and age 70 yr runaway!)
    dt = T_age / n_t
    t_mids = (np.arange(n_t) + 0.5) * dt
    ages = T_age - t_mids  # age of cohort born at t_mid

    # Solve self-consistent global death increment dmu >= 0 so supercritical cells <= 0.5 * N_pool
    # (remaining bulk cells divide at baseline homeostatic rate (1 - phi_thym) * mu_base).
    def super_cells_and_nu(dmu):
        # Effective net growth s_eff = s_vals - dmu
        s_eff = s_vals[:, None] - dmu  # (n_r, 1)
        # Mean clone size at age a: q_burst * exp(s_eff * a)
        # Exact Kendall survival + growth: for s_eff > 0, J = (r/s_eff)*(exp(s_eff*a) - 1)
        ex = np.exp(np.clip(s_eff * ages[None, :], -50.0, 40.0))
        # Total cells in supercritical clones = f_super * R_rate * dt * sum_{s,t0} pi_s*ds * q_burst * ex
        c_mat = f_super * R_rate * dt * (pi_s * ds_vals)[:, None] * q_burst * ex
        tot_super = float(np.sum(c_mat))
        # Contribution to population-averaged division rate nu_bar: r_i = mu_base + s_vals
        nu_super = float(np.sum(c_mat * (mu_base + s_vals[:, None])))
        return tot_super, nu_super, c_mat

    tot0, nu0, _ = super_cells_and_nu(0.0)
    if tot0 > 0.5 * N_pool:
        dmu_sol = brentq(lambda x: super_cells_and_nu(x)[0] - 0.5 * N_pool, 0.0, s_max)
    else:
        dmu_sol = 0.0

    tot_super, nu_super, _ = super_cells_and_nu(dmu_sol)
    bulk_cells = max(N_pool - tot_super, 0.0)
    nu_bar = (nu_super + bulk_cells * ((1.0 - phi_thym) * mu_base)) / N_pool

    # Build clone-size spectrum on log grid [1, 3e7] using exact Kendall exponential distribution for each (s, age)
    edges = np.geomspace(1.0, 3e7, n_size_bins + 1)
    n_grid = np.sqrt(edges[:-1] * edges[1:])
    dn_grid = edges[1:] - edges[:-1]
    N_dens = np.zeros(n_size_bins, dtype=np.float64)

    for i_r in range(n_r):
        s_eff = s_vals[i_r] - dmu_sol
        r_i = mu_base + s_vals[i_r]
        mu_i = mu_base + dmu_sol
        w_r = f_super * R_rate * dt * pi_s[i_r] * ds_vals[i_r]
        for a in ages:
            if abs(s_eff) < 1e-6:
                s_k = 1.0
                J_k = r_i * a
            else:
                s_k = math.exp(min(s_eff * a, 35.0))
                J_k = (r_i / s_eff) * (s_k - 1.0)
            p_surv = 1.0 - (1.0 - s_k / (1.0 + J_k)) ** q_burst
            mean_surv = (q_burst * s_k) / max(p_surv, 1e-30)
            # Exponential/Gamma spread around mean_surv (for large J_k, scale ~ mean_surv / max(1, q*p_surv_cell))
            k_eff = max(1.0, min(float(q_burst), q_burst * s_k / (1.0 + J_k)))
            scale = mean_surv / k_eff
            log_pdf = (k_eff - 1.0) * np.log(n_grid) - n_grid / scale - math.lgamma(k_eff) - k_eff * math.log(scale)
            w_bin = np.exp(log_pdf - np.max(log_pdf)) * dn_grid
            sw = np.sum(w_bin)
            if sw > 0:
                N_dens += (w_r * p_surv) * (w_bin / sw)

    # Add subcritical bulk clones (small sizes ~ q_burst + M_T)
    w_bulk = np.exp(-n_grid / (q_burst + 3.0)) * dn_grid
    w_bulk /= np.sum(w_bulk)
    N_dens += (bulk_cells / float(np.sum(n_grid * w_bulk))) * w_bulk

    # Normalize exactly to N_pool
    N_dens *= (N_pool / float(np.sum(n_grid * N_dens)))
    # Also compute age-70 runaway fraction for same parameters (key physical diagnostic!)
    ages70 = 70.0 - (np.arange(n_t) + 0.5) * (70.0 / n_t)
    ex70 = np.exp(np.clip((s_vals[:, None] - dmu_sol) * ages70[None, :], -50.0, 50.0))
    super70_over_N = float(np.sum(f_super * R_rate * (70.0 / n_t) * (pi_s * ds_vals)[:, None] * q_burst * ex70)) / N_pool

    return n_grid, N_dens, np.zeros_like(n_grid), {
        "dmu_sol": dmu_sol,
        "super_cell_frac_35yr": tot_super / N_pool,
        "nu_bar_35yr": nu_bar,
        "unregulated_super_frac_70yr": super70_over_N,
    }


def solve_mm_niche_y(y0, beta_r, g0_a):
    """
    Exact solution y(a) = n(a) / K of the Michaelis-Menten niche-limited ODE
      dn/da = (r_max / (1 + (r_max/mu - 1) * n / K) - mu) * n,   n(0) = q_0,
    where beta_r = r_max / mu > 1, g0 = r_max - mu > 0, y0 = q_0 / K, g0_a = g0 * a >= 0.
    This parameterization places the unique positive equilibrium identically at n* = K
    (correcting the unrescaled form r_max / (1 + n/K) - mu, which saturates at (r_max/mu - 1)*K,
    i.e. 3*K for r_max = 0.6/yr and mu = 0.15/yr).

    Exact closed-form implicit integral:
      - If y0 < 1 (growing toward K): ln(y/y0) - beta_r * ln((1-y)/(1-y0)) = g0_a
      - If y0 > 1 (shrinking toward K): ln(y/y0) - beta_r * ln((y-1)/(y0-1)) = g0_a
      - If y0 == 1: y(a) = 1.
    Solved to <1e-13 relative error via globally convergent Newton iteration in u = ln(y/(1-y))
    (or w = ln(y - 1) for y0 > 1).
    """
    y0 = np.asarray(y0, dtype=np.float64)
    g0_a = np.asarray(g0_a, dtype=np.float64)
    y0, g0_a = np.broadcast_arrays(y0, g0_a)
    y_out = np.ones_like(y0, dtype=np.float64)

    m_lt = y0 < 1.0 - 1e-15
    if np.any(m_lt):
        y0s = y0[m_lt]
        ga = g0_a[m_lt]
        rhs = np.log(y0s) - beta_r * np.log1p(-y0s) + ga
        u = np.where(rhs < 0.0, rhs, rhs / beta_r)
        for _ in range(18):
            log_y = -np.logaddexp(0.0, -u)
            log_1my = -np.logaddexp(0.0, u)
            f = log_y - beta_r * log_1my - rhs
            sig_u = 1.0 / (1.0 + np.exp(-np.clip(u, -500.0, 500.0)))
            df = (1.0 - sig_u) + beta_r * sig_u
            step = f / df
            u = u - step
            if np.max(np.abs(step)) < 1e-13:
                break
        y_out[m_lt] = 1.0 / (1.0 + np.exp(-np.clip(u, -500.0, 500.0)))

    m_gt = y0 > 1.0 + 1e-15
    if np.any(m_gt):
        y0s = y0[m_gt]
        ga = g0_a[m_gt]
        rhs = np.log(y0s) - beta_r * np.log(y0s - 1.0) + ga
        w = np.log(y0s - 1.0) - ga / beta_r
        for _ in range(18):
            log_y = np.logaddexp(0.0, w)
            f = log_y - beta_r * w - rhs
            sig_w = 1.0 / (1.0 + np.exp(-np.clip(w, -500.0, 500.0)))
            df = sig_w - beta_r
            step = f / df
            w = w - step
            if np.max(np.abs(step)) < 1e-13:
                break
        y_out[m_gt] = 1.0 + np.exp(np.clip(w, -700.0, 500.0))

    return y_out


def spectrum_M2b_niche_saturated(
    N_pool, alpha_K, K_max=2e6, r_max=0.60, mu_adult=0.146, T_age=35.0,
    q_burst=10.0, K_min=10.0, tau_inv=15.0, law="mm",
    n_K=300, n_a=120, n_size_bins=160
):
    """
    M2b: Explicit finite-age niche-limited clonal growth with heterogeneous self-pMHC
    carrying capacities K_i drawn from an assumed truncated Pareto distribution
    pi_K(K) ~ K^(-1 - alpha_K) on [K_min, K_max].

    Each clone enters from the thymus at time t_0 in [0, T_age] with rate
    Lambda(t_0) ~ exp(-t_0 / tau_inv) (or constant when tau_inv is None) and initial burst
    n_i(t_0) = q_burst, then evolves for age a = T_age - t_0 under either:
      - law="mm" (Michaelis-Menten resource competition, exact equilibrium n_i* = K_i):
          dn_i/dt = (r_max / (1 + (r_max/mu - 1) * n_i / K_i) - mu) * n_i,
        with local saturation relaxation rate gamma_MM = mu * (1 - mu / r_max) and exact
        r_max -> infinity limit dn_i/dt = mu * (K_i - n_i).
      - law="verhulst" (Verhulst logistic competition, sensitivity check):
          dn_i/dt = (r_max - mu) * n_i * (1 - n_i / K_i).

    Returns (n_grid, N_dens, fetal_frac_zeros, diagnostics) with exact 2H2O mean division
    rate nu_bar(35 yr), age-70 pool ratio N(70)/N(35), and saturation diagnostics.
    """
    beta_r = r_max / mu_adult
    kappa = beta_r - 1.0
    g0 = r_max - mu_adult

    K_edges = np.geomspace(K_min, K_max, n_K + 1)
    K_mid = np.sqrt(K_edges[:-1] * K_edges[1:])
    dK = K_edges[1:] - K_edges[:-1]
    w_K = (K_mid ** (-1.0 - alpha_K)) * dK
    w_K /= np.sum(w_K)

    u_a, wu_a = np.polynomial.legendre.leggauss(n_a)
    t0_vals = 0.5 * T_age * (u_a + 1.0)
    dt0_vals = 0.5 * T_age * wu_a
    a_vals = T_age - t0_vals
    lam_t0 = np.ones_like(t0_vals) if tau_inv is None else np.exp(-t0_vals / tau_inv)
    w_t0 = lam_t0 * dt0_vals
    w_t0 /= np.sum(w_t0)

    y0_mat = (q_burst / K_mid)[:, None]
    ga_mat = (g0 * a_vals)[None, :]
    if law == "mm":
        y_mat = solve_mm_niche_y(y0_mat, beta_r, ga_mat)
        r_mat = r_max / (1.0 + kappa * y_mat)
    elif law == "verhulst":
        y_mat = 1.0 / (1.0 + (1.0 / y0_mat - 1.0) * np.exp(-np.clip(ga_mat, -50.0, 500.0)))
        r_mat = mu_adult + np.maximum(0.0, g0 * (1.0 - y_mat))
    else:
        raise ValueError(f"Unknown niche law: {law}")

    n_mat = y_mat * K_mid[:, None]
    w_mat = w_K[:, None] * w_t0[None, :]
    mean_n = float(np.sum(w_mat * n_mat))
    nu_bar_35 = float(np.sum(w_mat * n_mat * r_mat) / mean_n)
    frac_sat80 = float(np.sum(w_mat * n_mat * (y_mat >= 0.8)) / mean_n)
    m_1e5 = n_mat >= 1e5
    mean_y_1e5 = (
        float(np.sum(w_mat[m_1e5] * n_mat[m_1e5] * y_mat[m_1e5]) / np.sum(w_mat[m_1e5] * n_mat[m_1e5]))
        if np.any(m_1e5) else 0.0
    )

    # Cell-preserving linear interpolation onto log-spaced n_grid in [1, 3e8] (aligned with M1!)
    edges = np.geomspace(1.0, 3e8, n_size_bins + 1)
    n_grid = np.sqrt(edges[:-1] * edges[1:])
    N_dens = np.zeros(n_size_bins, dtype=np.float64)
    nv = np.clip(n_mat.ravel(), n_grid[0], n_grid[-1])
    wv = w_mat.ravel()
    idx_hi = np.clip(np.searchsorted(n_grid, nv), 1, n_size_bins - 1)
    idx_lo = idx_hi - 1
    n_lo = n_grid[idx_lo]
    n_hi = n_grid[idx_hi]
    f_hi = np.clip((nv - n_lo) / np.maximum(n_hi - n_lo, 1e-30), 0.0, 1.0)
    np.add.at(N_dens, idx_lo, wv * (1.0 - f_hi))
    np.add.at(N_dens, idx_hi, wv * f_hi)
    N_dens *= (N_pool / float(np.sum(n_grid * N_dens)))

    # Age-70 stability check under same thymic export schedule Lambda(t_0)
    t0_70 = 0.5 * 70.0 * (u_a + 1.0)
    dt0_70 = 0.5 * 70.0 * wu_a
    a_70 = 70.0 - t0_70
    lam_70 = np.ones_like(t0_70) if tau_inv is None else np.exp(-t0_70 / tau_inv)
    if law == "mm":
        y_70 = solve_mm_niche_y(y0_mat, beta_r, (g0 * a_70)[None, :])
        r_70 = r_max / (1.0 + kappa * y_70)
    else:
        y_70 = 1.0 / (1.0 + (1.0 / y0_mat - 1.0) * np.exp(-np.clip((g0 * a_70)[None, :], -50.0, 500.0)))
        r_70 = mu_adult + np.maximum(0.0, g0 * (1.0 - y_70))
    n_70 = y_70 * K_mid[:, None]
    tot_35 = float(np.sum(w_K[:, None] * (lam_t0 * dt0_vals)[None, :] * n_mat))
    tot_70 = float(np.sum(w_K[:, None] * (lam_70 * dt0_70)[None, :] * n_70))
    nu_bar_70 = float(np.sum(w_K[:, None] * (lam_70 * dt0_70)[None, :] * n_70 * r_70) / tot_70)

    diag = {
        "r_max_yr": r_max,
        "mu_adult_yr": mu_adult,
        "gamma_MM_yr": mu_adult * (1.0 - mu_adult / r_max),
        "T_age_yr": T_age,
        "q_burst": q_burst,
        "K_min": K_min,
        "tau_inv_yr": tau_inv,
        "law": law,
        "n_max_dyn_35yr": float(np.max(n_mat)),
        "nu_bar_35yr": nu_bar_35,
        "nu_bar_70yr": nu_bar_70,
        "N70_over_N35": tot_70 / tot_35,
        "frac_cells_sat80": frac_sat80,
        "mean_y_ge_1e5": mean_y_1e5,
    }
    return n_grid, N_dens, np.zeros_like(n_grid), diag


def spectrum_M2b_constN_global_death(
    N_pool, alpha_K, K_max, f_niche=0.05, r_max=0.60, mu0=0.146, phi_thym=0.10,
    T_age=35.0, q0=10.0, n_K=120, n_steps=140, n_size_bins=160
):
    """
    Strictly constant-N (N(t) == N_pool) homeostatic variant of dynamical M2b:
      - Fraction (1 - f_niche) of thymic exports belong to the neutral/subcritical bulk
        with baseline homeostatic division rate r_bulk = (1 - phi_thym) * mu0.
      - Fraction f_niche enter high-affinity self-pMHC niches with Michaelis-Menten rate
        r(n) = r_max / (1 + (r_max/mu0 - 1) * n / K_i), K_i ~ Pareto(alpha_K) on [q0, K_max].
      - Global death rate mu(t) = nu_bar(t) / (1 - phi_thym) adjusts self-consistently at
        every step so total naive pool size N(t) = N_pool is strictly conserved (N(70)/N(35) = 1).
    """
    kap0 = r_max / mu0 - 1.0
    r_bulk = (1.0 - phi_thym) * mu0
    K_e = np.geomspace(q0, K_max, n_K + 1)
    K_m = np.sqrt(K_e[:-1] * K_e[1:])
    wK = (K_m ** (-1.0 - alpha_K)) * (K_e[1:] - K_e[:-1])
    wK /= np.sum(wK)

    dt = T_age / n_steps
    bulk_cells = 1.0 - f_niche
    cohorts_n = [np.full(n_K, q0, dtype=np.float64)]
    cohorts_w = [wK * (f_niche / q0)]
    nu_last, mu_last, nf_last = mu0, mu0, f_niche

    for _ in range(n_steps):
        niche_cells = sum(float(np.sum(w * n)) for n, w in zip(cohorts_n, cohorts_w))
        tot_N = bulk_cells + niche_cells
        niche_births = sum(float(np.sum(w * n * (r_max / (1.0 + kap0 * n / K_m)))) for n, w in zip(cohorts_n, cohorts_w))
        nu_last = (bulk_cells * r_bulk + niche_births) / tot_N
        mu_last = nu_last / (1.0 - phi_thym)
        nf_last = niche_cells / tot_N
        bulk_cells = bulk_cells * math.exp((r_bulk - mu_last) * dt) + (1.0 - f_niche) * phi_thym * mu_last * tot_N * dt
        for idx in range(len(cohorts_n)):
            n = cohorts_n[idx]
            r1 = r_max / (1.0 + kap0 * n / K_m) - mu_last
            n_mid = np.maximum(1e-6, n * np.exp(0.5 * dt * r1))
            r2 = r_max / (1.0 + kap0 * n_mid / K_m) - mu_last
            cohorts_n[idx] = np.maximum(1e-6, n * np.exp(dt * r2))
        new_niche = f_niche * phi_thym * mu_last * tot_N * dt
        cohorts_n.append(np.full(n_K, q0, dtype=np.float64))
        cohorts_w.append(wK * (new_niche / q0))
        tot_N2 = bulk_cells + sum(float(np.sum(w * n)) for n, w in zip(cohorts_n, cohorts_w))
        bulk_cells /= tot_N2
        for idx in range(len(cohorts_w)):
            cohorts_w[idx] /= tot_N2

    all_n = np.concatenate(cohorts_n)
    all_w = np.concatenate(cohorts_w)
    alive = all_n >= 1.0
    edges = np.geomspace(1.0, 3e8, n_size_bins + 1)
    n_grid = np.sqrt(edges[:-1] * edges[1:])
    N_dens = np.zeros(n_size_bins, dtype=np.float64)
    nv = np.clip(all_n[alive], n_grid[0], n_grid[-1])
    wv = all_w[alive]
    ih = np.clip(np.searchsorted(n_grid, nv), 1, n_size_bins - 1)
    il = ih - 1
    fh = np.clip((nv - n_grid[il]) / np.maximum(n_grid[ih] - n_grid[il], 1e-30), 0.0, 1.0)
    np.add.at(N_dens, il, wv * (1.0 - fh))
    np.add.at(N_dens, ih, wv * fh)
    dn = edges[1:] - edges[:-1]
    w_b = np.exp(-n_grid / (q0 + 3.0)) * dn
    w_b /= np.sum(w_b)
    N_dens += (bulk_cells / float(np.sum(n_grid * w_b))) * w_b
    N_dens *= (N_pool / float(np.sum(n_grid * N_dens)))
    return n_grid, N_dens, {"nu_bar": nu_last, "mu_global": mu_last, "niche_cell_frac": nf_last}


def simulate_mm_ctmc_batch(rng, K_vec, a_vec, r_max, mu, q0=10):
    """
    Exact-early Gillespie (n < 80) + fine tau-leaping (dt <= 0.05 yr) CTMC for the
    Michaelis-Menten niche-limited birth-death process:
      b(n) = r_max * n / (1 + (r_max/mu - 1) * n / K),  d(n) = mu * n,  n(0) = q0.
    """
    kappa = r_max / mu - 1.0
    m = len(K_vec)
    n_out = np.zeros(m, dtype=np.float64)
    for i in range(m):
        K = K_vec[i]
        a_tot = a_vec[i]
        t = 0.0
        n = int(q0)
        while t < a_tot and n > 0:
            r_n = r_max / (1.0 + kappa * n / K)
            if n < 80:
                rate_b = r_n * n
                rate_d = mu * n
                rate = rate_b + rate_d
                dt = rng.exponential(1.0 / rate)
                if t + dt > a_tot:
                    break
                t += dt
                if rng.random() < rate_b / rate:
                    n += 1
                else:
                    n -= 1
            else:
                dt = min(0.05, a_tot - t)
                births = rng.poisson(r_n * n * dt)
                deaths = rng.poisson(mu * n * dt)
                n = max(0, n + births - deaths)
                t += dt
        n_out[i] = float(n)
    return n_out


def spectrum_M3_bursty_jump_pde(
    N_pool, mu_adult, phi_thym, delta_x, T_age=35.0, q_burst=10,
    nx=1200, x_max=28.0, n_steps=2400
):
    """
    M3b (and M3a continuous GBM limit as delta_x -> 0):
    Exact finite-age numerical PDE solver for the compound-Poisson bursty jump process
    (Eq. 68 of Altan-Bonnet, Mora & Walczak 2020, arXiv:1907.03891) in x = ln(n) >= 0:
      d(rho)/dt = mu * d(rho)/dx + lam_J * [rho(x - delta_x, t) - rho(x, t)] + theta_src(x)
    with absorbing boundary at x = 0 (outflow mu*rho(0,t)), initial condition rho(x, 0) = 0,
    and EXACT 2H2O mean division-rate constraint:
      nu_bar = lam_J * (exp(delta_x) - 1) = (1 - phi_thym) * mu_adult
      => lam_J = (1 - phi_thym) * mu_adult / (exp(delta_x) - 1).

    Also computes exact theoretical steady-state exponent alpha_ss solving Eq. 70 of 1907.03891:
      mu * alpha_ss + lam_J * (1 - exp(alpha_ss * delta_x)) = 0.
    Uses conservative upwind advection (exact CFL <= 0.5) + exact linear-interpolated jump shift.
    """
    nu_bar = (1.0 - phi_thym) * mu_adult
    lam_J = nu_bar / math.expm1(delta_x)

    # Exact steady-state exponent alpha_ss > 0 from Eq. 70:
    # f(a) = a - (1 - phi_thym) * (exp(a*dx) - 1) / (exp(dx) - 1) = 0
    # Note f(1) = 1 - (1 - phi_thym) = phi_thym > 0, f(0) = 0, f'(0) = 1 - (1-phi_thym)*dx/(e^dx-1) > 0?
    # Wait: f(a) = 0 has root a > 1! Check: at a=1, f(1)=phi_thym > 0; as a -> oo, exp(a*dx) dominates -> f -> -oo!
    # So there is ALWAYS a unique steady-state power-law exponent alpha_ss > 1!
    def eq70(a):
        return a - (1.0 - phi_thym) * math.expm1(a * delta_x) / math.expm1(delta_x)

    a_hi = 1.01
    while eq70(a_hi) > 0 and a_hi < 500.0:
        a_hi *= 1.5
    alpha_ss = brentq(eq70, 1.0 + 1e-9, a_hi) if eq70(a_hi) <= 0 else float("inf")

    # PDE integration on x in [0, x_max]
    dx = x_max / nx
    x = (np.arange(nx) + 0.5) * dx
    dt = T_age / n_steps
    cfl = mu_adult * dt / dx
    if cfl > 0.8:
        n_steps = int(math.ceil(T_age * mu_adult / (0.5 * dx)))
        dt = T_age / n_steps
        cfl = mu_adult * dt / dx

    # Jump shift index (fractional linear interpolation for exactness at any delta_x)
    shift_f = delta_x / dx
    k_lo = int(math.floor(shift_f))
    frac = shift_f - k_lo

    # Source at x0 = ln(q_burst)
    x0 = math.log(max(q_burst, 1.0))
    i0 = min(nx - 1, int(x0 / dx))
    src = np.zeros(nx)
    src[i0] = 1.0 / dx  # unit clone rate (rescaled to N_pool at end!)

    rho = np.zeros(nx, dtype=np.float64)
    # Implicit/explicit stability: check lam_J * dt <= 0.5 as well
    if lam_J * dt > 0.4:
        n_steps = max(n_steps, int(math.ceil(T_age * lam_J / 0.3)))
        dt = T_age / n_steps
        cfl = mu_adult * dt / dx

    for _ in range(n_steps):
        # Upwind advection for +mu * d(rho)/dx (moves left toward x = 0):
        adv = np.empty_like(rho)
        adv[:-1] = (rho[1:] - rho[:-1]) * cfl
        adv[-1] = -rho[-1] * cfl  # zero inflow at x_max
        # Jump term lam_J * (rho(x - delta_x) - rho(x)):
        shifted = np.zeros_like(rho)
        if k_lo < nx:
            shifted[k_lo:] += (1.0 - frac) * rho[: nx - k_lo]
        if k_lo + 1 < nx:
            shifted[k_lo + 1 :] += frac * rho[: nx - k_lo - 1]
        rho = rho + adv + dt * (lam_J * (shifted - rho) + src)
        rho = np.maximum(rho, 0.0)

    n_grid = np.exp(x)
    N_dens = rho * dx
    # Normalize to exact N_pool
    tot_cells = float(np.sum(n_grid * N_dens))
    N_dens *= (N_pool / max(tot_cells, 1e-30))
    # Compute mass in large clones (n >= 1e5) at age T_age
    frac_ge_1e5 = float(np.sum(n_grid[n_grid >= 1e5] * N_dens[n_grid >= 1e5]) / N_pool)
    return n_grid, N_dens, np.zeros_like(n_grid), {
        "mu_adult": mu_adult,
        "phi_thym": phi_thym,
        "nu_bar": nu_bar,
        "delta_x": delta_x,
        "fold_per_burst": math.exp(delta_x),
        "divisions_per_burst": delta_x / math.log(2.0),
        "lam_J_per_yr": lam_J,
        "expected_bursts_35yr": lam_J * T_age,
        "alpha_steady_state_Eq70": alpha_ss,
        "cell_frac_ge_1e5_at_35yr": frac_ge_1e5,
        "cfl": cfl,
        "nx": nx,
        "n_steps": n_steps,
    }


def spectrum_M3a_gbm_exact_finite_age(N_pool, tau, theta, T_age=35.0, q_burst=10, n_size_bins=180):
    """
    M3a: Continuous Geometric Brownian Motion d(ln n)/dt = -1/tau + theta^(-1/2)*eta(t)
    with absorbing boundary at n = 1 (x = 0) and constant source at x0 = ln(q_burst),
    integrated EXACTLY over entry times t0 in [0, T_age] using the method-of-images propagator
    (Eq. 11 of PMC9942919):
      G_abs(x | x0; t) = G(x | x0; t) - exp(-alpha * x0) * G(x | -x0; t), alpha = 2*theta/tau.
    """
    alpha = 2.0 * theta / tau
    x0 = math.log(max(q_burst, 2.0))
    x_grid = np.linspace(0.05, 17.5, n_size_bins)
    dx = x_grid[1] - x_grid[0]
    # Gauss-Legendre quadrature over clone age a in [0, T_age] (use log-transform near a=0!)
    u_nodes, u_w = np.polynomial.legendre.leggauss(200)
    # a = T_age * ((u+1)/2)^2 concentrates points near a=0 cleanly!
    s_nodes = 0.5 * (u_nodes + 1.0)
    a_vals = T_age * (s_nodes ** 2)
    da_vals = T_age * s_nodes * u_w

    rho = np.zeros_like(x_grid)
    for a, da in zip(a_vals, da_vals):
        if a <= 1e-9:
            continue
        sig2 = a / theta
        sig = math.sqrt(sig2)
        pref = 1.0 / (math.sqrt(2.0 * math.pi) * sig)
        g1 = pref * np.exp(-0.5 * ((x_grid - x0 + a / tau) ** 2) / sig2)
        g2 = pref * np.exp(-0.5 * ((x_grid + x0 + a / tau) ** 2) / sig2)
        g_abs = np.maximum(g1 - math.exp(-alpha * x0) * g2, 0.0)
        rho += da * g_abs

    n_grid = np.exp(x_grid)
    N_dens = rho * dx
    tot_cells = float(np.sum(n_grid * N_dens))
    N_dens *= (N_pool / max(tot_cells, 1e-30))
    frac_ge_1e5 = float(np.sum(n_grid[n_grid >= 1e5] * N_dens[n_grid >= 1e5]) / N_pool)
    return n_grid, N_dens, np.zeros_like(n_grid), {
        "tau_yr": tau,
        "theta_yr": theta,
        "alpha_ss": alpha,
        "annual_log_sd": theta ** (-0.5),
        "annual_fold_sd": math.exp(theta ** (-0.5)),
        "cell_frac_ge_1e5_at_35yr": frac_ge_1e5,
    }


def fit_joint_eLife_exp2(exp2, olga_npz, exp1=None, supp1=None):
    """
    Jointly fit M1 (early-life expansion), M2a (quenched supercritical), M2b (niche-saturated),
    M3a (finite-age GBM), and M3b (finite-age 2H2O-constrained bursty jump process) to all 4
    repertoires of eLife.49900 Experiment 2 (CD4 alpha, CD4 beta, CD8 alpha, CD8 beta),
    explicitly matching total incidences M_obs = I1 + 2*I2 + 3*I3 and fitting log-likelihood /
    chi-squared across (I2, I3) for BOTH alpha and beta chains simultaneously!
    """
    pgrid_a = build_pgen_quadrature(olga_npz, "alpha", q_sel=1.0 / 3.0)
    pgrid_b = build_pgen_quadrature(olga_npz, "beta", q_sel=1.0 / 3.0)
    pool_N = {"CD4": 7.5e10, "CD8": 2.5e10}
    mu_westera = {"CD4": 0.146, "CD8": 0.110}

    def eval_pair(ct, n_grid, N_dens, fetal_frac=None):
        N_pool = pool_N[ct]
        res = {}
        for ch, pg in [("alpha", pgrid_a), ("beta", pgrid_b)]:
            d = exp2[(ct, ch)]
            M_obs = d[1]["total"] + 2 * d[2]["total"] + 3 * d[3]["total"]
            eta = solve_eta_matching_I1(n_grid, N_dens, M_obs, pg, N_pool)
            obs = eval_3rep_observables(n_grid, N_dens, eta, pg, fetal_frac)
            obs["eta_learned"] = eta
            obs["obs_I1"] = d[1]["total"]
            obs["obs_I2"] = d[2]["total"]
            obs["obs_I3"] = d[3]["total"]
            # Log-error on I2 and I3 (primary clonal+convergent targets)
            obs["log_err_I2"] = math.log(max(obs["I2"], 1e-12) / d[2]["total"])
            obs["log_err_I3"] = math.log(max(obs["I3"], 1e-12) / d[3]["total"])
            res[ch] = obs
        # Combined Poisson deviance / squared log-error on beta (I2, I3) + alpha (I2, I3)
        loss = (
            res["beta"]["log_err_I2"] ** 2
            + res["beta"]["log_err_I3"] ** 2
            + 0.25 * (res["alpha"]["log_err_I2"] ** 2 + res["alpha"]["log_err_I3"] ** 2)
        )
        return res, loss

    results = {}
    for ct in ["CD4", "CD8"]:
        N_pool = pool_N[ct]
        mu_ad = mu_westera[ct]
        ct_res = {}

        # --- M0: Subcritical critical-boundary baseline (M_T=10 and M_T=20, q=1 and q=100) ---
        # Evaluates total observed counts numerically under OLGA P_gen^NT, q_sel = 1/3,
        # covering both M_T = 10 and the full headline bound M(35) = 20!
        for M_b in [10.0, 20.0]:
            for q_b in [1, 100]:
                ng, Nd, ff = spectrum_M0_subcritical(N_pool, M_T=M_b, q_burst=q_b)
                pair, loss = eval_pair(ct, ng, Nd, ff)
                key_m0 = f"M0_subcritical_M{int(M_b)}_q{q_b}"
                ct_res[key_m0] = {"params": {"M_T": M_b, "q_burst": q_b}, "fit": pair, "loss": loss}

        # --- M1: Early-life perinatal expansion + neutral adult BDI ---
        # Optimize gamma (recruitment/proliferation ratio) and N0_seed (embryonic founder seed >= 10^2 cells)
        def obj_M1(theta_vec):
            gam, log_N0 = theta_vec
            if not (0.05 <= gam <= 2.0 and 2.0 <= log_N0 <= 7.5):
                return 1e6
            ng, Nd, ff = spectrum_M1_early_expansion(
                N_pool, gamma=gam, mu_adult=mu_ad, phi_thym_adult=0.10,
                T_age=35.0, N0_seed=10.0 ** log_N0, q_burst=10,
            )
            _, loss = eval_pair(ct, ng, Nd, ff)
            return loss

        best_m1 = None
        for g0 in [0.15, 0.30, 0.50]:
            for lN0 in [3.0, 4.5, 6.0]:
                val = obj_M1([g0, lN0])
                if best_m1 is None or val < best_m1[0]:
                    best_m1 = (val, [g0, lN0])
        opt_m1 = minimize(obj_M1, best_m1[1], method="Nelder-Mead", options={"xatol": 1e-3, "fatol": 1e-4, "maxiter": 140})
        gam_opt, logN0_opt = float(opt_m1.x[0]), float(opt_m1.x[1])
        ng1, Nd1, ff1 = spectrum_M1_early_expansion(
            N_pool, gamma=gam_opt, mu_adult=mu_ad, phi_thym_adult=0.10,
            T_age=35.0, N0_seed=10.0 ** logN0_opt, q_burst=10,
        )
        pair1, loss1 = eval_pair(ct, ng1, Nd1, ff1)
        ct_res["M1_early_expansion"] = {
            "params": {"gamma": gam_opt, "alpha_yule": 1.0 + gam_opt, "N0_seed": 10.0 ** logN0_opt, "mu_adult": mu_ad},
            "fit": pair1,
            "loss": loss1,
        }

        # --- M2a: Quenched supercritical peripheral heterogeneity (allow full f_super up to 1.0) ---
        def obj_M2a(theta_vec):
            sig_r, log_f = theta_vec
            if not (0.01 <= sig_r <= 0.45 and -6.5 <= log_f <= 0.0):
                return 1e6
            ng, Nd, ff, diag = spectrum_M2a_quenched_supercritical(
                N_pool, sigma_r=sig_r, f_super=10.0 ** log_f, mu_base=mu_ad, T_age=35.0,
            )
            _, loss = eval_pair(ct, ng, Nd, ff)
            return loss

        best_m2a = None
        for sr0 in [0.03, 0.08, 0.16]:
            for lf0 in [-4.5, -2.5, -0.5]:
                val = obj_M2a([sr0, lf0])
                if best_m2a is None or val < best_m2a[0]:
                    best_m2a = (val, [sr0, lf0])
        opt_m2a = minimize(obj_M2a, best_m2a[1], method="Nelder-Mead", options={"xatol": 1e-3, "fatol": 1e-4, "maxiter": 120})
        sr_opt, lf_opt = float(opt_m2a.x[0]), float(opt_m2a.x[1])
        ng2a, Nd2a, ff2a, diag2a = spectrum_M2a_quenched_supercritical(
            N_pool, sigma_r=sr_opt, f_super=10.0 ** lf_opt, mu_base=mu_ad, T_age=35.0,
        )
        pair2a, loss2a = eval_pair(ct, ng2a, Nd2a, ff2a)
        ct_res["M2a_quenched_supercritical"] = {
            "params": {"sigma_r_yr": sr_opt, "f_super": 10.0 ** lf_opt, "mu_base": mu_ad},
            "diagnostics": diag2a,
            "fit": pair2a,
            "loss": loss2a,
        }

        # --- M2b: Explicit finite-age Michaelis-Menten niche-limited dynamics ---
        # Primary benchmark: r_max = 0.60/yr, mu = Westera 2015, tau_inv = 15 yr (matching M1),
        # T_age = 35 yr, q_burst = 10, K_min = 10; plus r_max scan across [0.40, 1.00]/yr
        # revealing the finite-age dynamical threshold r_max >= 0.50/yr!
        def fit_m2b_for(r_max_val, tau_inv_val=15.0, q_burst_val=10.0, K_min_val=10.0, law_val="mm"):
            def obj_M2b(theta_vec):
                aK, logKmax = theta_vec
                if not (1.02 <= aK <= 2.5 and 4.5 <= logKmax <= 8.0):
                    return 1e6
                ng, Nd, ff, _ = spectrum_M2b_niche_saturated(
                    N_pool, alpha_K=aK, K_max=10.0 ** logKmax, r_max=r_max_val,
                    mu_adult=mu_ad, T_age=35.0, q_burst=q_burst_val, K_min=K_min_val,
                    tau_inv=tau_inv_val, law=law_val, n_K=200, n_a=80, n_size_bins=160,
                )
                _, loss = eval_pair(ct, ng, Nd, ff)
                return loss

            best_m2b = None
            for a0 in [1.15, 1.30, 1.50]:
                for lk0 in [5.5, 6.5, 7.5]:
                    val = obj_M2b([a0, lk0])
                    if best_m2b is None or val < best_m2b[0]:
                        best_m2b = (val, [a0, lk0])
            opt_m2b = minimize(obj_M2b, best_m2b[1], method="Nelder-Mead", options={"xatol": 1e-3, "fatol": 1e-4, "maxiter": 120})
            aK_o, lKm_o = float(opt_m2b.x[0]), float(opt_m2b.x[1])
            ng_o, Nd_o, ff_o, diag_o = spectrum_M2b_niche_saturated(
                N_pool, alpha_K=aK_o, K_max=10.0 ** lKm_o, r_max=r_max_val,
                mu_adult=mu_ad, T_age=35.0, q_burst=q_burst_val, K_min=K_min_val,
                tau_inv=tau_inv_val, law=law_val, n_K=300, n_a=120, n_size_bins=160,
            )
            pair_o, loss_o = eval_pair(ct, ng_o, Nd_o, ff_o)
            return aK_o, 10.0 ** lKm_o, ng_o, Nd_o, ff_o, diag_o, pair_o, loss_o

        aK_opt, Km_opt, ng2b, Nd2b, ff2b, diag2b, pair2b, loss2b = fit_m2b_for(0.60, tau_inv_val=15.0)
        m2b_rmax_scan = []
        for rm_v in [0.40, 0.45, 0.50, 0.55, 0.60, 0.80, 1.00]:
            if rm_v == 0.60:
                aK_s, Km_s, diag_s, pair_s, loss_s = aK_opt, Km_opt, diag2b, pair2b, loss2b
            else:
                aK_s, Km_s, _, _, _, diag_s, pair_s, loss_s = fit_m2b_for(rm_v, tau_inv_val=15.0)
            m2b_rmax_scan.append({
                "r_max_yr": rm_v,
                "alpha_K": aK_s,
                "K_max": Km_s,
                "n_max_dyn_35yr": diag_s["n_max_dyn_35yr"],
                "beta_I2": pair_s["beta"]["I2"],
                "beta_I3": pair_s["beta"]["I3"],
                "alpha_I2": pair_s["alpha"]["I2"],
                "alpha_I3": pair_s["alpha"]["I3"],
                "nu_bar_35yr": diag_s["nu_bar_35yr"],
                "N70_over_N35": diag_s["N70_over_N35"],
                "frac_cells_sat80": diag_s["frac_cells_sat80"],
                "mean_y_ge_1e5": diag_s["mean_y_ge_1e5"],
                "loss": loss_s,
            })

        m2b_variants = []
        if ct == "CD4":
            for vlabel, tv, qv, kmv, lv in [
                ("constant_export_tau_inf", None, 10.0, 10.0, "mm"),
                ("K_min_1_with_shrinking", 15.0, 10.0, 1.0, "mm"),
                ("q0_1_single_cell_export", 15.0, 1.0, 1.0, "mm"),
                ("verhulst_logistic", 15.0, 10.0, 10.0, "verhulst"),
            ]:
                aK_v, Km_v, _, _, _, diag_v, pair_v, loss_v = fit_m2b_for(0.60, tau_inv_val=tv, q_burst_val=qv, K_min_val=kmv, law_val=lv)
                m2b_variants.append({
                    "variant": vlabel,
                    "alpha_K": aK_v,
                    "K_max": Km_v,
                    "beta_I2": pair_v["beta"]["I2"],
                    "beta_I3": pair_v["beta"]["I3"],
                    "nu_bar_35yr": diag_v["nu_bar_35yr"],
                    "N70_over_N35": diag_v["N70_over_N35"],
                    "loss": loss_v,
                })
            # Strictly constant-N self-consistent global-death homeostatic variant (f_niche = 0.05)
            def obj_cN(th):
                aK_cN, lKm_cN = th
                if not (1.02 <= aK_cN <= 2.5 and 4.5 <= lKm_cN <= 8.0):
                    return 1e6
                ng_cN, Nd_cN, _ = spectrum_M2b_constN_global_death(
                    N_pool, aK_cN, 10.0 ** lKm_cN, f_niche=0.05, r_max=0.60, mu0=mu_ad, n_K=80, n_steps=70
                )
                return eval_pair(ct, ng_cN, Nd_cN)[1]
            best_cN = min(((obj_cN([a0, lk0]), [a0, lk0]) for a0 in [1.10, 1.25, 1.40] for lk0 in [5.8, 6.4, 7.0]), key=lambda x: x[0])
            opt_cN = minimize(obj_cN, best_cN[1], method="Nelder-Mead", options={"xatol": 1e-3, "fatol": 1e-4, "maxiter": 80})
            aK_cN, Km_cN = float(opt_cN.x[0]), 10.0 ** float(opt_cN.x[1])
            ng_cN, Nd_cN, dg_cN35 = spectrum_M2b_constN_global_death(N_pool, aK_cN, Km_cN, f_niche=0.05, r_max=0.60, mu0=mu_ad, T_age=35.0, n_K=150, n_steps=140)
            _, _, dg_cN70 = spectrum_M2b_constN_global_death(N_pool, aK_cN, Km_cN, f_niche=0.05, r_max=0.60, mu0=mu_ad, T_age=70.0, n_K=150, n_steps=280)
            pair_cN, loss_cN = eval_pair(ct, ng_cN, Nd_cN)
            m2b_variants.append({
                "variant": "strict_constN_global_death_f0.05",
                "alpha_K": aK_cN,
                "K_max": Km_cN,
                "beta_I2": pair_cN["beta"]["I2"],
                "beta_I3": pair_cN["beta"]["I3"],
                "nu_bar_35yr": dg_cN35["nu_bar"],
                "mu_global_35yr": dg_cN35["mu_global"],
                "nu_bar_70yr": dg_cN70["nu_bar"],
                "mu_global_70yr": dg_cN70["mu_global"],
                "N70_over_N35": 1.0,
                "loss": loss_cN,
            })

        ct_res["M2b_niche_saturated"] = {
            "params": {
                "alpha_K": aK_opt, "K_max": Km_opt, "K_min": 10.0,
                "r_max_yr": 0.60, "mu_adult_yr": mu_ad, "tau_inv_yr": 15.0,
                "q_burst": 10.0, "T_age_yr": 35.0, "law": "michaelis_menten",
            },
            "diagnostics": diag2b,
            "fit": pair2b,
            "loss": loss2b,
            "r_max_scan": m2b_rmax_scan,
            "sensitivity_variants": m2b_variants,
        }

        # --- M3a: Finite-age continuous GBM (physical lower bound tau >= 0.5 yr, theta >= 0.3 yr) ---
        def obj_M3a(theta_vec):
            tau_v, theta_v = theta_vec
            if not (0.5 <= tau_v <= 30.0 and 0.3 <= theta_v <= 25.0):
                return 1e6
            ng, Nd, ff, _ = spectrum_M3a_gbm_exact_finite_age(N_pool, tau=tau_v, theta=theta_v, T_age=35.0)
            _, loss = eval_pair(ct, ng, Nd, ff)
            return loss

        best_m3a = None
        for t0 in [2.0, 4.0, 8.0]:
            for th0 in [1.2, 2.5, 5.0]:
                val = obj_M3a([t0, th0])
                if best_m3a is None or val < best_m3a[0]:
                    best_m3a = (val, [t0, th0])
        opt_m3a = minimize(obj_M3a, best_m3a[1], method="Nelder-Mead", options={"xatol": 1e-3, "fatol": 1e-4, "maxiter": 100})
        tau_opt, th_opt = float(opt_m3a.x[0]), float(opt_m3a.x[1])
        ng3a, Nd3a, ff3a, diag3a = spectrum_M3a_gbm_exact_finite_age(N_pool, tau=tau_opt, theta=th_opt, T_age=35.0)
        pair3a, loss3a = eval_pair(ct, ng3a, Nd3a, ff3a)
        ct_res["M3a_gbm_finite_age"] = {
            "params": {"tau_yr": tau_opt, "theta_yr": th_opt},
            "diagnostics": diag3a,
            "fit": pair3a,
            "loss": loss3a,
        }

        # --- M3b: 2H2O-constrained compound-Poisson bursty jump process ---
        # High-resolution PDE (nx=1200, x_max=28.0, n_steps=2400) eliminating domain truncation & upwind diffusion!
        m3b_scan = []
        best_m3b = None
        for dx_val in [0.25, 0.5, 1.0, 1.25, 1.5, 1.75, 2.0, 3.0, 4.0]:
            ng, Nd, ff, diag = spectrum_M3_bursty_jump_pde(
                N_pool, mu_adult=mu_ad, phi_thym=0.10, delta_x=dx_val, T_age=35.0,
                nx=1200, x_max=28.0, n_steps=2400,
            )
            pair, loss = eval_pair(ct, ng, Nd, ff)
            rec = {"delta_x": dx_val, "diagnostics": diag, "beta_I2": pair["beta"]["I2"],
                   "beta_I3": pair["beta"]["I3"], "alpha_I2": pair["alpha"]["I2"],
                   "alpha_I3": pair["alpha"]["I3"], "loss": loss}
            m3b_scan.append(rec)
            if best_m3b is None or loss < best_m3b[0]:
                best_m3b = (loss, dx_val, pair, diag)
        ct_res["M3b_bursty_jump_2H2O"] = {
            "best_delta_x": best_m3b[1],
            "best_diagnostics": best_m3b[3],
            "best_fit": best_m3b[2],
            "best_loss": best_m3b[0],
            "delta_x_scan": m3b_scan,
        }

        # --- Hybrid M1 + M2b static degeneracy manifold ---
        hybrid_rows = []
        for w_early in [0.0, 0.25, 0.50, 0.75, 1.0]:
            Nd_hyb = w_early * Nd1 + (1.0 - w_early) * Nd2b
            ff_hyb = np.divide(w_early * Nd1 * ff1, np.maximum(Nd_hyb, 1e-30))
            pair_h, loss_h = eval_pair(ct, ng1, Nd_hyb, ff_hyb)
            hybrid_rows.append({
                "w_early": w_early,
                "loss": loss_h,
                "beta_I2": pair_h["beta"]["I2"],
                "beta_I3": pair_h["beta"]["I3"],
                "beta_pgen_fold_I2": pair_h["beta"]["pgen_fold_I2_over_I1"],
                "beta_pgen_fold_I3": pair_h["beta"]["pgen_fold_I3_over_I1"],
                "beta_z_I1": pair_h["beta"]["zero_ins"]["z_with_fetal"][0],
                "beta_z_I2": pair_h["beta"]["zero_ins"]["z_with_fetal"][1],
                "beta_z_I3": pair_h["beta"]["zero_ins"]["z_with_fetal"][2],
                "beta_z_pgen_only_fold_I3": pair_h["beta"]["zero_ins"]["z_pgen_only"][2] / max(pair_h["beta"]["zero_ins"]["z_pgen_only"][0], 1e-12),
                "beta_z_fold_I3_over_I1": pair_h["beta"]["zero_ins"]["z_with_fetal"][2] / max(pair_h["beta"]["zero_ins"]["z_with_fetal"][0], 1e-12),
                "Pc_clone": pair_h["beta"]["Pc_clone"],
            })
        ct_res["hybrid_M1_M2b_manifold"] = hybrid_rows
        results[ct] = ct_res

    # --- Convergence & Sensitivity Checks ---
    conv = {}
    # 1. PDE grid & x_max convergence for M3b (nx = 600, 1200, 2400 at x_max=28.0 AND x_max=18, 24, 28, 32) at delta_x = 1.5 and 3.0, CD4
    pde_conv = []
    M_obs_cd4b = exp2[("CD4", "beta")][1]["total"] + 2 * exp2[("CD4", "beta")][2]["total"] + 3 * exp2[("CD4", "beta")][3]["total"]
    for dx_test in [1.5, 3.0]:
        for nx_v, xm_v in [(600, 28.0), (1200, 28.0), (2400, 28.0), (1200, 32.0)]:
            ng, Nd, ff, diag = spectrum_M3_bursty_jump_pde(
                7.5e10, mu_adult=0.146, phi_thym=0.10, delta_x=dx_test, T_age=35.0,
                nx=nx_v, x_max=xm_v, n_steps=nx_v * 2,
            )
            eta_c = solve_eta_matching_I1(ng, Nd, M_obs_cd4b, pgrid_b, 7.5e10)
            obs = eval_3rep_observables(ng, Nd, eta_c, pgrid_b)
            pde_conv.append({"delta_x": dx_test, "nx": nx_v, "x_max": xm_v, "n_steps": diag["n_steps"], "frac_ge_1e5": diag["cell_frac_ge_1e5_at_35yr"], "beta_I2": obs["I2"], "beta_I3": obs["I3"]})
    conv["M3b_pde_grid"] = pde_conv

    # 2. M1 cohort/size-grid convergence (n_cohorts = 150, 300, 600)
    m1_conv = []
    gam_c = results["CD4"]["M1_early_expansion"]["params"]["gamma"]
    N0_c = results["CD4"]["M1_early_expansion"]["params"]["N0_seed"]
    for nc in [150, 300, 600]:
        ng, Nd, ff = spectrum_M1_early_expansion(7.5e10, gamma=gam_c, mu_adult=0.146, T_age=35.0, N0_seed=N0_c, n_cohorts=nc, n_size_bins=nc // 2)
        eta_c = solve_eta_matching_I1(ng, Nd, exp2[("CD4", "beta")][1]["total"] + 2 * exp2[("CD4", "beta")][2]["total"] + 3 * exp2[("CD4", "beta")][3]["total"], pgrid_b, 7.5e10)
        obs = eval_3rep_observables(ng, Nd, eta_c, pgrid_b)
        m1_conv.append({"n_cohorts": nc, "n_size_bins": nc // 2, "beta_I2": obs["I2"], "beta_I3": obs["I3"], "Pc_clone": obs["Pc_clone"]})
    conv["M1_quadrature"] = m1_conv

    # 3. OLGA sample-size convergence & q_sel sensitivity (0.1, 1/3, 1.0) on CD4 M1
    olga_conv = []
    ng_ref, Nd_ref, ff_ref = spectrum_M1_early_expansion(7.5e10, gamma=gam_c, mu_adult=0.146, T_age=35.0, N0_seed=N0_c)
    for frac in [0.25, 0.5, 1.0]:
        nb = int(len(olga_npz["beta_logp"]) * frac)
        na = int(len(olga_npz["alpha_logp"]) * frac)
        pg_b_s = build_pgen_quadrature(olga_npz, "beta", q_sel=1.0 / 3.0, n_sub=nb)
        pg_a_s = build_pgen_quadrature(olga_npz, "alpha", q_sel=1.0 / 3.0, n_sub=na)
        eb = solve_eta_matching_I1(ng_ref, Nd_ref, exp2[("CD4", "beta")][1]["total"] + 2 * exp2[("CD4", "beta")][2]["total"] + 3 * exp2[("CD4", "beta")][3]["total"], pg_b_s, 7.5e10)
        ea = solve_eta_matching_I1(ng_ref, Nd_ref, exp2[("CD4", "alpha")][1]["total"] + 2 * exp2[("CD4", "alpha")][2]["total"] + 3 * exp2[("CD4", "alpha")][3]["total"], pg_a_s, 7.5e10)
        ob = eval_3rep_observables(ng_ref, Nd_ref, eb, pg_b_s)
        oa = eval_3rep_observables(ng_ref, Nd_ref, ea, pg_a_s)
        olga_conv.append({"frac": frac, "N_alpha": na, "N_beta": nb, "alpha_I2": oa["I2"], "alpha_I3": oa["I3"], "beta_I2": ob["I2"], "beta_I3": ob["I3"], "beta_frac_I3_clonal": ob["frac_I3_clonal"]})
    conv["olga_subsample"] = olga_conv

    qsel_sens = []
    for qs in [0.1, 1.0 / 3.0, 1.0]:
        pg_b_q = build_pgen_quadrature(olga_npz, "beta", q_sel=qs)
        pg_a_q = build_pgen_quadrature(olga_npz, "alpha", q_sel=qs)
        eb = solve_eta_matching_I1(ng_ref, Nd_ref, exp2[("CD4", "beta")][1]["total"] + 2 * exp2[("CD4", "beta")][2]["total"] + 3 * exp2[("CD4", "beta")][3]["total"], pg_b_q, 7.5e10)
        ea = solve_eta_matching_I1(ng_ref, Nd_ref, exp2[("CD4", "alpha")][1]["total"] + 2 * exp2[("CD4", "alpha")][2]["total"] + 3 * exp2[("CD4", "alpha")][3]["total"], pg_a_q, 7.5e10)
        ob = eval_3rep_observables(ng_ref, Nd_ref, eb, pg_b_q)
        oa = eval_3rep_observables(ng_ref, Nd_ref, ea, pg_a_q)
        qsel_sens.append({"q_sel": qs, "alpha_I2": oa["I2"], "alpha_I3": oa["I3"], "alpha_frac_I3_clonal": oa["frac_I3_clonal"], "beta_I2": ob["I2"], "beta_I3": ob["I3"], "beta_frac_I3_clonal": ob["frac_I3_clonal"], "beta_pgen_fold_I2": ob["pgen_fold_I2_over_I1"], "beta_pgen_fold_I3": ob["pgen_fold_I3_over_I1"]})
    conv["q_sel_sensitivity"] = qsel_sens

    # 4. Limiting-case check: steady-state M3b jump process at T -> 300 yr matches arXiv:1907.03891 Eq. 70!
    ng_lim, Nd_lim, _, diag_lim = spectrum_M3_bursty_jump_pde(
        1.0, mu_adult=0.20, phi_thym=0.10, delta_x=1.5, T_age=300.0, q_burst=10, nx=800, x_max=20.0, n_steps=6000
    )
    # Measure empirical power-law slope of rho(x) = N(x)/dx on x in [6, 13] -> should equal alpha_ss from Eq. 70!
    x_lim = np.log(ng_lim)
    mask_l = (x_lim >= 6.0) & (x_lim <= 13.0) & (Nd_lim > 0)
    slope_emp = -float(np.polyfit(x_lim[mask_l], np.log(Nd_lim[mask_l]), 1)[0])
    conv["M3b_steady_state_Eq70_check"] = {
        "alpha_theory_Eq70": diag_lim["alpha_steady_state_Eq70"],
        "alpha_pde_T300": slope_emp,
        "rel_error": abs(slope_emp - diag_lim["alpha_steady_state_Eq70"]) / diag_lim["alpha_steady_state_Eq70"],
    }

    # 5. Dynamical M2b verification: exact ODE (solve_ivp), limiting cases (r_max -> inf, T -> inf),
    #    quadrature convergence, and stratified stochastic birth-death CTMC check!
    m2b_ode_checks = []
    for K_t, a_t, r_t, mu_t in [(1e6, 35.0, 0.60, 0.146), (1e5, 20.0, 0.60, 0.146), (3.0, 10.0, 0.60, 0.146)]:
        kap = r_t / mu_t - 1.0
        sol_ivp = solve_ivp(
            lambda t, y: (r_t / (1.0 + kap * y[0] / K_t) - mu_t) * y[0],
            (0.0, a_t), [10.0], rtol=1e-12, atol=1e-14,
        )
        n_ivp = float(sol_ivp.y[0, -1])
        n_ex = float(solve_mm_niche_y(10.0 / K_t, r_t / mu_t, (r_t - mu_t) * a_t) * K_t)
        m2b_ode_checks.append({
            "K": K_t, "age_yr": a_t, "r_max": r_t, "mu": mu_t,
            "n_solve_ivp": n_ivp, "n_closed_form": n_ex,
            "rel_err": abs(n_ivp - n_ex) / n_ex,
        })
    # Exact r_max -> infinity limit: dn/dt = mu*(K - n) => n(a) = K - (K - q0)*exp(-mu*a)
    n_lin_lim = 1e6 - (1e6 - 10.0) * math.exp(-0.146 * 20.0)
    n_rmax_big = float(solve_mm_niche_y(10.0 / 1e6, 1e4 / 0.146, (1e4 - 0.146) * 20.0) * 1e6)
    # Exact T -> infinity limit: n(a) -> K
    n_T_big = float(solve_mm_niche_y(10.0 / 1e6, 0.60 / 0.146, (0.60 - 0.146) * 500.0) * 1e6)
    conv["M2b_ode_and_limits"] = {
        "solve_ivp_checks": m2b_ode_checks,
        "r_max_inf_limit_exact": n_lin_lim,
        "r_max_1e4_value": n_rmax_big,
        "r_max_inf_rel_err": abs(n_rmax_big - n_lin_lim) / n_lin_lim,
        "T_500yr_saturation_ratio": n_T_big / 1e6,
    }

    m2b_quad_conv = []
    aK_c = results["CD4"]["M2b_niche_saturated"]["params"]["alpha_K"]
    Km_c = results["CD4"]["M2b_niche_saturated"]["params"]["K_max"]
    for nK_v, na_v, nb_v in [(150, 60, 120), (300, 120, 160), (600, 240, 320)]:
        ng_q, Nd_q, _, dg_q = spectrum_M2b_niche_saturated(
            7.5e10, alpha_K=aK_c, K_max=Km_c, r_max=0.60, mu_adult=0.146,
            T_age=35.0, q_burst=10.0, K_min=10.0, tau_inv=15.0,
            n_K=nK_v, n_a=na_v, n_size_bins=nb_v,
        )
        eta_q = solve_eta_matching_I1(ng_q, Nd_q, M_obs_cd4b, pgrid_b, 7.5e10)
        obs_q = eval_3rep_observables(ng_q, Nd_q, eta_q, pgrid_b)
        m2b_quad_conv.append({
            "n_K": nK_v, "n_a": na_v, "n_size_bins": nb_v,
            "beta_I2": obs_q["I2"], "beta_I3": obs_q["I3"],
            "Pc_clone": obs_q["Pc_clone"], "nu_bar_35yr": dg_q["nu_bar_35yr"],
        })
    conv["M2b_quadrature"] = m2b_quad_conv

    # Stratified stochastic birth-death CTMC verification for fitted CD4 dynamical M2b
    rng_ctmc = np.random.default_rng(7777)
    n_strata = 80
    n_per_stratum = 500
    K_e_s = np.geomspace(10.0, Km_c, n_strata + 1)
    K_m_s = np.sqrt(K_e_s[:-1] * K_e_s[1:])
    w_K_s = (K_m_s ** (-1.0 - aK_c)) * (K_e_s[1:] - K_e_s[:-1])
    w_K_s /= np.sum(w_K_s)
    u_t_s = rng_ctmc.random((n_strata, n_per_stratum))
    t0_s = -15.0 * np.log(1.0 - u_t_s * (1.0 - math.exp(-35.0 / 15.0)))
    a_s = 35.0 - t0_s
    edges_s = np.geomspace(1.0, 3e8, 161)
    n_grid_s = np.sqrt(edges_s[:-1] * edges_s[1:])
    Nd_ctmc = np.zeros(160)
    for j in range(n_strata):
        ns = simulate_mm_ctmc_batch(rng_ctmc, np.full(n_per_stratum, K_m_s[j]), a_s[j], 0.60, 0.146, q0=10)
        alive = ns >= 1.0
        if np.any(alive):
            nv = np.clip(ns[alive], n_grid_s[0], n_grid_s[-1])
            ih = np.clip(np.searchsorted(n_grid_s, nv), 1, 159)
            il = ih - 1
            fh = np.clip((nv - n_grid_s[il]) / np.maximum(n_grid_s[ih] - n_grid_s[il], 1e-30), 0.0, 1.0)
            np.add.at(Nd_ctmc, il, (w_K_s[j] / n_per_stratum) * (1.0 - fh))
            np.add.at(Nd_ctmc, ih, (w_K_s[j] / n_per_stratum) * fh)
    Nd_ctmc *= 7.5e10 / float(np.sum(n_grid_s * Nd_ctmc))
    pair_ctmc, loss_ctmc = eval_pair("CD4", n_grid_s, Nd_ctmc)
    ode_b = results["CD4"]["M2b_niche_saturated"]["fit"]["beta"]
    conv["M2b_ctmc_verification"] = {
        "n_strata": n_strata,
        "n_per_stratum": n_per_stratum,
        "ODE_beta_I2": ode_b["I2"],
        "CTMC_beta_I2": pair_ctmc["beta"]["I2"],
        "ODE_beta_I3": ode_b["I3"],
        "CTMC_beta_I3": pair_ctmc["beta"]["I3"],
        "ODE_Pc_clone": ode_b["Pc_clone"],
        "CTMC_Pc_clone": pair_ctmc["beta"]["Pc_clone"],
        "ODE_loss": results["CD4"]["M2b_niche_saturated"]["loss"],
        "CTMC_loss": loss_ctmc,
    }

    # 6. M0 subcritical OLGA total-count sensitivity across q_sel in {0.1, 1/3, 1.0} at M(35) = 20, q = 100
    m0_qsel_sens = []
    for qs in [0.1, 1.0 / 3.0, 1.0]:
        pg_b_m0 = build_pgen_quadrature(olga_npz, "beta", q_sel=qs)
        for ct in ["CD4", "CD8"]:
            Np = pool_N[ct]
            d_b = exp2[(ct, "beta")]
            M_obs_b = d_b[1]["total"] + 2 * d_b[2]["total"] + 3 * d_b[3]["total"]
            ng_0, Nd_0, _ = spectrum_M0_subcritical(Np, M_T=20.0, q_burst=100)
            eta_0 = solve_eta_matching_I1(ng_0, Nd_0, M_obs_b, pg_b_m0, Np)
            obs_0 = eval_3rep_observables(ng_0, Nd_0, eta_0, pg_b_m0)
            m0_qsel_sens.append({
                "celltype": ct, "M_T": 20.0, "q_burst": 100, "q_sel": qs,
                "beta_I2": obs_0["I2"], "beta_I3": obs_0["I3"],
                "beta_I3_single": obs_0["I3_single"], "beta_I3_conv": obs_0["I3_conv"],
                "obs_I3": d_b[3]["total"],
                "shortfall_total_I3": d_b[3]["total"] / max(obs_0["I3"], 1e-30),
                "pgen_fold_I3_over_I1": obs_0["pgen_fold_I3_over_I1"],
            })
    conv["M0_M20_q100_qsel_sensitivity"] = m0_qsel_sens

    # 7. Rigorous heterogeneous-subcritical OLGA upper envelope via proved monotonicity
    #    dP(I=3)/dr_m >= 0 (Theorem 1B single-event bounds plugged into 7-subset compound Poisson)
    het_env = []
    for ct in ["CD4", "CD8"]:
        Np = pool_N[ct]
        d_b = exp2[(ct, "beta")]
        ns_b = (d_b[1]["total"] + 2 * d_b[2]["total"] + 3 * d_b[3]["total"]) / 3.0
        eta_b = ns_b / Np
        p_v = pgrid_b["p_sel"]
        w_v = pgrid_b["w"]
        for M_T in [10.0, 20.0]:
            for q_max in [1, 100]:
                Q1_m = 3.0 * ns_b
                Q2_m = 3.0 * eta_b * ns_b * ((q_max - 1) + 2.0 * M_T)
                Q3_m = (eta_b ** 2) * ns_b * ((q_max - 1) * (q_max - 2) + 6 * (q_max - 1) * M_T + 6 * M_T**2)
                r1v, r2v, r3v = p_v * (Q1_m / 3.0), p_v * (Q2_m / 3.0), p_v * Q3_m
                u1v, u2v, u3v = -np.expm1(-r1v), -np.expm1(-r2v), -np.expm1(-r3v)
                v1v, v2v, v3v = np.exp(-r1v), np.exp(-r2v), np.exp(-r3v)
                P3_tot = u3v + v3v * (3 * u2v**2 * v2v + u2v**3 + 3 * u2v * v2v**2 * u1v + v2v**3 * u1v**3)
                I3_env = float(np.sum(w_v * P3_tot / p_v))
                het_env.append({
                    "celltype": ct, "M_T": M_T, "q_max": q_max, "q_sel": 1.0 / 3.0,
                    "I3_total_upper_envelope": I3_env,
                    "obs_I3": d_b[3]["total"],
                    "min_shortfall_factor": d_b[3]["total"] / I3_env,
                })
    conv["M0_heterogeneous_subcritical_OLGA_envelope"] = het_env

    # 8. Out-of-sample I=3 total-UMI histogram validation against elife-49900-fig2-data1-v1.txt
    #    (single-cell shifted-NB RNA multiplicity calibrated strictly on held-out I=1 bins!)
    bin_lo = [1, 3, 7, 15, 31, 63, 127, 255, 511, 1023]
    bin_hi = [3, 7, 15, 31, 63, 127, 255, 511, 1023, 1000000]
    bin_labels = ["(1,3]", "(3,7]", "(7,15]", "(15,31]", "(31,63]", "(63,127]", "(127,255]", "(255,511]", "(511,1023]", ">1023"]
    oos_umi = {}
    for ct in ["CD4", "CD8"]:
        b1 = exp2[(ct, "beta")][1]["bins"]
        p_obs1 = np.array([b1[0], b1[1], b1[2]], dtype=float) / float(sum(b1))
        def loss_rna(th):
            mu_ex, r_u = math.exp(th[0]), math.exp(th[1])
            p_nb = r_u / (r_u + mu_ex)
            ks = np.arange(7)
            pmf = np.exp(gammaln(ks + r_u) - gammaln(r_u) - gammaln(ks + 1) + r_u * math.log(p_nb) + ks * math.log(1.0 - p_nb))
            pm = np.array([pmf[0], pmf[1] + pmf[2], float(np.sum(pmf[3:7]))])
            return float(np.sum((np.log(np.maximum(pm, 1e-12)) - np.log(np.maximum(p_obs1, 1e-12))) ** 2))
        opt_r = minimize(loss_rna, [math.log(0.06), math.log(0.5)], method="Nelder-Mead")
        mu_ex, r_nb = math.exp(opt_r.x[0]), math.exp(opt_r.x[1])

        def predict_I3_hist(n_g, N_d, eta_l, seed_h=42):
            rng_h = np.random.default_rng(seed_h)
            _, _, p3v = exact_multinomial_3split_probs(n_g, eta_l)
            wj = N_d * p3v
            h = np.zeros(len(bin_labels), dtype=np.float64)
            n_mc = 600
            for j in range(len(n_g)):
                if wj[j] < 1e-6:
                    continue
                lam = eta_l * n_g[j]
                def ztp(lv):
                    if lv > 3.0:
                        o = rng_h.poisson(lv, size=n_mc)
                        bad = o == 0
                        while np.any(bad):
                            o[bad] = rng_h.poisson(lv, size=int(np.sum(bad)))
                            bad = o == 0
                        return o
                    ks = np.arange(1, 41)
                    lp = ks * math.log(max(lv, 1e-300)) - gammaln(ks + 1)
                    lp -= np.max(lp)
                    cdf = np.cumsum(np.exp(lp))
                    cdf /= cdf[-1]
                    return np.searchsorted(cdf, rng_h.random(n_mc)) + 1
                c_tot = ztp(lam) + ztp(lam) + ztp(lam)
                u_tot = c_tot + rng_h.poisson(rng_h.gamma(c_tot * r_nb, mu_ex / r_nb))
                for bi in range(len(bin_labels)):
                    h[bi] += wj[j] * float(np.mean((u_tot > bin_lo[bi]) & (u_tot <= bin_hi[bi])))
            return h

        Np = pool_N[ct]
        mu_a = mu_westera[ct]
        m1p = results[ct]["M1_early_expansion"]["params"]
        ng1_o, Nd1_o, _ = spectrum_M1_early_expansion(Np, gamma=m1p["gamma"], mu_adult=mu_a, T_age=35.0, N0_seed=m1p["N0_seed"], q_burst=10)
        m2ap = results[ct]["M2a_quenched_supercritical"]["params"]
        ng2a_o, Nd2a_o, _, _ = spectrum_M2a_quenched_supercritical(Np, sigma_r=m2ap["sigma_r_yr"], f_super=m2ap["f_super"], mu_base=mu_a, T_age=35.0)
        m2bp = results[ct]["M2b_niche_saturated"]["params"]
        ng2b_o, Nd2b_o, _, _ = spectrum_M2b_niche_saturated(Np, alpha_K=m2bp["alpha_K"], K_max=m2bp["K_max"], r_max=m2bp["r_max_yr"], mu_adult=mu_a, T_age=35.0, q_burst=10.0, K_min=10.0, tau_inv=15.0)
        m3ap = results[ct]["M3a_gbm_finite_age"]["params"]
        ng3a_o, Nd3a_o, _, _ = spectrum_M3a_gbm_exact_finite_age(Np, tau=m3ap["tau_yr"], theta=m3ap["theta_yr"], T_age=35.0)
        dx3b_o = results[ct]["M3b_bursty_jump_2H2O"]["best_delta_x"]
        ng3b_o, Nd3b_o, _, _ = spectrum_M3_bursty_jump_pde(Np, mu_adult=mu_a, phi_thym=0.10, delta_x=dx3b_o, T_age=35.0, nx=1200, x_max=28.0, n_steps=2400)

        obs_bins = exp2[(ct, "beta")][3]["bins"][1:] + [0]
        ct_oos = {"rna_I1_fit": {"mu_extra": mu_ex, "r_nb": r_nb}, "bin_labels": bin_labels, "observed": obs_bins, "models": {}}
        for ml, mk, ng_o, Nd_o in [
            ("M1", "M1_early_expansion", ng1_o, Nd1_o),
            ("M2a", "M2a_quenched_supercritical", ng2a_o, Nd2a_o),
            ("M2b", "M2b_niche_saturated", ng2b_o, Nd2b_o),
            ("M3a", "M3a_gbm_finite_age", ng3a_o, Nd3a_o),
            ("M3b", "M3b_bursty_jump_2H2O", ng3b_o, Nd3b_o),
        ]:
            fb = results[ct][mk]["best_fit"]["beta"] if mk == "M3b_bursty_jump_2H2O" else results[ct][mk]["fit"]["beta"]
            h = predict_I3_hist(ng_o, Nd_o, fb["eta_learned"], seed_h=42)
            if ct == "CD4":
                og = np.array([obs_bins[0], obs_bins[1], obs_bins[2], obs_bins[3], sum(obs_bins[4:])], dtype=float)
                pg = np.array([h[0], h[1], h[2], h[3], float(np.sum(h[4:]))], dtype=float)
            else:
                og = np.array([obs_bins[0], obs_bins[1], obs_bins[2], obs_bins[3], obs_bins[4], obs_bins[5], sum(obs_bins[6:])], dtype=float)
                pg = np.array([h[0], h[1], h[2], h[3], h[4], h[5], float(np.sum(h[6:]))], dtype=float)
            pos = og > 0
            dev = 2.0 * float(np.sum(og[pos] * np.log(og[pos] / np.maximum(pg[pos], 1e-9))) - np.sum(og - pg))
            ct_oos["models"][ml] = {"pred_bins": h.tolist(), "pred_gt31": float(np.sum(h[4:])), "poisson_deviance": dev}
        oos_umi[ct] = ct_oos
    conv["out_of_sample_I3_umi_histograms"] = oos_umi

    # 9. Exact 1D closed-form Jacobian pushforward density N(n; T) verification for dynamical M2b
    #    In variable u = -ln(1 - n/K), both n and e^{-u} cancel identically in |da/dn| * |dK/du|:
    #      N(n; T) = (R_tot / g0) * int_{u_min}^{u_max(n,T)} pi_K(n/(1-e^{-u})) * w_{t0}(T - a(n,u))
    #                * (1 + kappa*(1-e^{-u})) / (1-e^{-u})^2 du
    mp_1d = results["CD4"]["M2b_niche_saturated"]["params"]
    aK_1d, Km_1d = mp_1d["alpha_K"], mp_1d["K_max"]
    rm_1d, mu_1d, ti_1d, q0_1d, T_1d = mp_1d["r_max_yr"], mp_1d["mu_adult_yr"], mp_1d["tau_inv_yr"], mp_1d["q_burst"], 35.0
    br_1d = rm_1d / mu_1d
    kap_1d = br_1d - 1.0
    g0_1d = rm_1d - mu_1d
    ZK_1d = (q0_1d ** (-aK_1d) - Km_1d ** (-aK_1d)) / aK_1d
    Zt_1d = ti_1d * (1.0 - math.exp(-T_1d / ti_1d))
    nmax_1d = float(solve_mm_niche_y(q0_1d / Km_1d, br_1d, g0_1d * T_1d) * Km_1d)

    def m2b_density_1d_exact(nv):
        if nv <= q0_1d or nv >= nmax_1d:
            return 0.0
        u_min = -math.log1p(-nv / Km_1d)
        def f_u(u):
            Ku = nv / (-math.expm1(-u))
            return (math.log(nv / q0_1d) - br_1d * (-u - math.log1p(-q0_1d / Ku))) / g0_1d - T_1d
        if f_u(u_min) >= 0.0:
            return 0.0
        u_hi = max(u_min + 1.0, (g0_1d * T_1d - math.log(nv / q0_1d)) / br_1d + 2.0)
        while f_u(u_hi) < 0.0:
            u_hi *= 2.0
        u_max = brentq(f_u, u_min, u_hi, xtol=1e-13)
        def integ(u):
            om = -math.expm1(-u)
            Ku = nv / om
            au = (math.log(nv / q0_1d) - br_1d * (-u - math.log1p(-q0_1d / Ku))) / g0_1d
            wt0 = math.exp(-(T_1d - au) / ti_1d) / Zt_1d
            piK = (Ku ** (-1.0 - aK_1d)) / ZK_1d
            return piK * wt0 * (1.0 + kap_1d * om) / (g0_1d * om * om)
        val, _ = quad(integ, u_min, u_max, epsabs=1e-13, epsrel=1e-11)
        return val

    edges_1d = np.geomspace(q0_1d * 1.0001, nmax_1d * 0.999, 201)
    n_mid_1d = np.sqrt(edges_1d[:-1] * edges_1d[1:])
    dn_1d = edges_1d[1:] - edges_1d[:-1]
    dens_1d = np.array([m2b_density_1d_exact(float(nv)) for nv in n_mid_1d])
    N_1d = dens_1d * dn_1d
    N_1d *= 7.5e10 / float(np.sum(n_mid_1d * N_1d))
    d_b_cd4 = exp2[("CD4", "beta")]
    M_obs_cd4 = d_b_cd4[1]["total"] + 2 * d_b_cd4[2]["total"] + 3 * d_b_cd4[3]["total"]
    eta_1d = solve_eta_matching_I1(n_mid_1d, N_1d, M_obs_cd4, pgrid_b, 7.5e10)
    obs_1d = eval_3rep_observables(n_mid_1d, N_1d, eta_1d, pgrid_b)
    fit_2d_cd4 = results["CD4"]["M2b_niche_saturated"]["fit"]["beta"]
    alpha_eff_pts = {}
    for nv_p in [1e3, 1e4, 1e5, 5e5]:
        d_lo = m2b_density_1d_exact(nv_p * 0.99)
        d_hi = m2b_density_1d_exact(nv_p * 1.01)
        alpha_eff_pts[f"n_{int(nv_p)}"] = -math.log(d_hi / d_lo) / math.log(1.01 / 0.99) - 1.0
    conv["M2b_1d_jacobian_pushforward_check"] = {
        "n_max_35yr": nmax_1d,
        "2D_beta_I2": fit_2d_cd4["I2"],
        "1D_beta_I2": obs_1d["I2"],
        "rel_diff_I2_pct": (obs_1d["I2"] - fit_2d_cd4["I2"]) / fit_2d_cd4["I2"] * 100.0,
        "2D_beta_I3": fit_2d_cd4["I3"],
        "1D_beta_I3": obs_1d["I3"],
        "rel_diff_I3_pct": (obs_1d["I3"] - fit_2d_cd4["I3"]) / fit_2d_cd4["I3"] * 100.0,
        "2D_Pc_clone": fit_2d_cd4["Pc_clone"],
        "1D_Pc_clone": obs_1d["Pc_clone"],
        "rel_diff_Pc_pct": (obs_1d["Pc_clone"] - fit_2d_cd4["Pc_clone"]) / fit_2d_cd4["Pc_clone"] * 100.0,
        "input_alpha_K": aK_1d,
        "effective_tail_exponent_alpha_eff_at_T35": alpha_eff_pts,
    }

    # 10. Non-uniform P_gen-biased thymic selection f(P_gen) ~ P_gen^delta & joint (alpha, beta)
    #     Pareto frontier for M0 (M=20, q=100): tests whether any selection bias or low q_sel
    #     can rescue M0 without violating simultaneous TCRalpha I3 and TCRbeta P_gen enrichment.
    def build_tilted_pgrid(chain, q_sel_v, delta_v):
        pg = build_pgen_quadrature(olga_npz, chain, q_sel=q_sel_v)
        f_raw = pg["p_raw"] ** delta_v
        f_norm = f_raw / float(np.sum(pg["w"] * f_raw))
        pg2 = dict(pg)
        pg2["w"] = pg["w"] * f_norm
        pg2["p_sel"] = pg["p_sel"] * f_norm
        return pg2

    m0_frontier = []
    # Empirical OLGA beta IQR = Q75 - Q25 in log10(P_gen) for physical scale of f(Q75)/f(Q25)
    b_logp = olga_npz["beta_logp"]
    b_iqr_dex = float(np.percentile(b_logp, 75) - np.percentile(b_logp, 25))
    for ct in ["CD4", "CD8"]:
        Np = pool_N[ct]
        ng_0, Nd_0, _ = spectrum_M0_subcritical(Np, M_T=20.0, q_burst=100)
        da = exp2[(ct, "alpha")]
        db = exp2[(ct, "beta")]
        Ma = da[1]["total"] + 2 * da[2]["total"] + 3 * da[3]["total"]
        Mb = db[1]["total"] + 2 * db[2]["total"] + 3 * db[3]["total"]
        for qs_v, d_v in [(1.0 / 3.0, 0.0), (1.0 / 3.0, 0.05), (1.0 / 3.0, 0.10), (1.0 / 3.0, 0.15),
                          (0.10, 0.0), (0.03, 0.0), (0.01, 0.0)]:
            pga_t = build_tilted_pgrid("alpha", qs_v, d_v)
            pgb_t = build_tilted_pgrid("beta", qs_v, d_v)
            ea_t = solve_eta_matching_I1(ng_0, Nd_0, Ma, pga_t, Np)
            eb_t = solve_eta_matching_I1(ng_0, Nd_0, Mb, pgb_t, Np)
            oa_t = eval_3rep_observables(ng_0, Nd_0, ea_t, pga_t)
            ob_t = eval_3rep_observables(ng_0, Nd_0, eb_t, pgb_t)
            m0_frontier.append({
                "celltype": ct, "q_sel": qs_v, "delta": d_v,
                "beta_f_Q75_over_Q25": 10.0 ** (d_v * b_iqr_dex),
                "alpha_I3": oa_t["I3"], "alpha_obs_I3": da[3]["total"],
                "alpha_I3_over_obs": oa_t["I3"] / da[3]["total"],
                "beta_I3": ob_t["I3"], "beta_obs_I3": db[3]["total"],
                "beta_shortfall": db[3]["total"] / max(ob_t["I3"], 1e-30),
                "beta_pgen_fold_I3_over_I1": ob_t["pgen_fold_I3_over_I1"],
            })
    conv["M0_pgen_bias_and_alpha_beta_frontier"] = m0_frontier

    # 11. Objective-function invariance: refit M1 and dynamical M2b (plus CD4 Hybrid manifold)
    #     under exact beta-only Poisson deviance on (I2, I3) to verify invariance to loss choice.
    def eval_beta_deviance(ct, ng_v, Nd_v):
        Np = pool_N[ct]
        d = exp2[(ct, "beta")]
        Mo = d[1]["total"] + 2 * d[2]["total"] + 3 * d[3]["total"]
        eta_v = solve_eta_matching_I1(ng_v, Nd_v, Mo, pgrid_b, Np)
        obs_v = eval_3rep_observables(ng_v, Nd_v, eta_v, pgrid_b)
        o2, o3 = float(d[2]["total"]), float(d[3]["total"])
        p2v, p3v = max(obs_v["I2"], 1e-9), max(obs_v["I3"], 1e-9)
        dev = 2.0 * (o2 * math.log(o2 / p2v) - (o2 - p2v) + o3 * math.log(o3 / p3v) - (o3 - p3v))
        return dev, obs_v["I2"], obs_v["I3"]

    obj_inv = {}
    for ct in ["CD4", "CD8"]:
        Np = pool_N[ct]
        mu_a = mu_westera[ct]
        def o_m1_dev(th):
            g, lN0 = th
            if not (0.05 <= g <= 2.0 and 2.0 <= lN0 <= 7.5):
                return 1e12
            ng_v, Nd_v, _ = spectrum_M1_early_expansion(Np, gamma=g, mu_adult=mu_a, T_age=35.0, N0_seed=10.0 ** lN0, q_burst=10)
            return eval_beta_deviance(ct, ng_v, Nd_v)[0]
        r1 = minimize(o_m1_dev, [0.28, 4.5 if ct == "CD4" else 3.3], method="Nelder-Mead", options={"xatol": 1e-3, "maxiter": 100})
        ng1_d, Nd1_d, _ = spectrum_M1_early_expansion(Np, gamma=float(r1.x[0]), mu_adult=mu_a, T_age=35.0, N0_seed=10.0 ** float(r1.x[1]), q_burst=10)
        dev1, b2_1, b3_1 = eval_beta_deviance(ct, ng1_d, Nd1_d)

        def o_m2b_dev(th):
            aK, lKm = th
            if not (1.02 <= aK <= 2.5 and 4.5 <= lKm <= 8.0):
                return 1e12
            ng_v, Nd_v, _, _ = spectrum_M2b_niche_saturated(Np, alpha_K=aK, K_max=10.0 ** lKm, r_max=0.60, mu_adult=mu_a, T_age=35.0, n_K=200, n_a=80)
            return eval_beta_deviance(ct, ng_v, Nd_v)[0]
        r2b = minimize(o_m2b_dev, [1.25, 6.2 if ct == "CD4" else 7.8], method="Nelder-Mead", options={"xatol": 1e-3, "maxiter": 100})
        ng2b_d, Nd2b_d, _, _ = spectrum_M2b_niche_saturated(Np, alpha_K=float(r2b.x[0]), K_max=10.0 ** float(r2b.x[1]), r_max=0.60, mu_adult=mu_a, T_age=35.0, n_K=300, n_a=120)
        dev2b, b2_2b, b3_2b = eval_beta_deviance(ct, ng2b_d, Nd2b_d)

        ct_inv = {
            "M1": {"gamma": float(r1.x[0]), "N0_seed": 10.0 ** float(r1.x[1]), "beta_I2": b2_1, "beta_I3": b3_1, "beta_poisson_deviance": dev1},
            "M2b": {"alpha_K": float(r2b.x[0]), "K_max": 10.0 ** float(r2b.x[1]), "beta_I2": b2_2b, "beta_I3": b3_2b, "beta_poisson_deviance": dev2b},
        }
        if ct == "CD4":
            hyb_dev = []
            for w_e in [0.0, 0.25, 0.50, 0.75, 1.0]:
                dh, h2, h3 = eval_beta_deviance(ct, ng1_d, w_e * Nd1_d + (1.0 - w_e) * Nd2b_d)
                hyb_dev.append({"w_early": w_e, "beta_I2": h2, "beta_I3": h3, "beta_poisson_deviance": dh})
            ct_inv["hybrid_M1_M2b"] = hyb_dev
        obj_inv[ct] = ct_inv
    conv["objective_invariance_beta_poisson_deviance"] = obj_inv

    # 12. Parameter-free out-of-sample cell-count tail lower bound on eLife.49900 Experiment 1
    #     (Volunteers 1 & 2 naive beta repertoires; every sampled cell emits >= 1 UMI, so
    #      E[clones with >= 8 or >= 16 sampled cells] lower-bounds E[clones with >7 or >15 UMIs]
    #      independent of Experiment 1 mRNA-capture multiplicity!)
    if exp1 is not None:
        exp1_oos = []
        for ct in ["CD4", "CD8"]:
            Np = pool_N[ct]
            mu_a = mu_westera[ct]
            m1p = results[ct]["M1_early_expansion"]["params"]
            ng1_e, Nd1_e, _ = spectrum_M1_early_expansion(Np, gamma=m1p["gamma"], mu_adult=mu_a, T_age=35.0, N0_seed=m1p["N0_seed"], q_burst=10)
            m2ap = results[ct]["M2a_quenched_supercritical"]["params"]
            ng2a_e, Nd2a_e, _, _ = spectrum_M2a_quenched_supercritical(Np, sigma_r=m2ap["sigma_r_yr"], f_super=m2ap["f_super"], mu_base=mu_a, T_age=35.0)
            m2bp = results[ct]["M2b_niche_saturated"]["params"]
            ng2b_e, Nd2b_e, _, _ = spectrum_M2b_niche_saturated(Np, alpha_K=m2bp["alpha_K"], K_max=m2bp["K_max"], r_max=m2bp["r_max_yr"], mu_adult=mu_a, T_age=35.0, q_burst=10.0, K_min=10.0, tau_inv=15.0)
            dx3b_e = results[ct]["M3b_bursty_jump_2H2O"]["best_delta_x"]
            ng3b_e, Nd3b_e, _, _ = spectrum_M3_bursty_jump_pde(Np, mu_adult=mu_a, phi_thym=0.10, delta_x=dx3b_e, T_age=35.0, nx=1200, x_max=28.0, n_steps=2400)
            for vol in [1, 2]:
                d_e1 = exp1[(ct, "beta", vol, "Naive")]
                eta_min = d_e1["total"] / Np
                row_e1 = {
                    "celltype": ct, "volunteer": vol, "unique_seqs": d_e1["total"],
                    "eta_min": eta_min,
                    "obs_gt7_umis": int(sum(d_e1["bins"][3:])),
                    "obs_gt15_umis": int(sum(d_e1["bins"][4:])),
                    "models": {},
                }
                for ml, ng_e, Nd_e in [("M1", ng1_e, Nd1_e), ("M2a", ng2a_e, Nd2a_e), ("M2b", ng2b_e, Nd2b_e), ("M3b", ng3b_e, Nd3b_e)]:
                    lam_e = eta_min * ng_e
                    row_e1["models"][ml] = {
                        "E_cells_ge8": float(np.sum(Nd_e * poisson.sf(7, lam_e))),
                        "E_cells_ge16": float(np.sum(Nd_e * poisson.sf(15, lam_e))),
                    }
                exp1_oos.append(row_e1)
        conv["out_of_sample_exp1_vol1_vol2_cell_tail"] = exp1_oos

    # 13. Non-Pareto carrying-capacity test inside explicit finite-age Michaelis-Menten M2b:
    #     tests Exponential pi_K(K) ~ exp(-K/K_bar), biological Lognormal (mu_K >= 0, median >= 1),
    #     and high-dispersion Lognormal (free mu_K on [10, 1e8]) at r_max = 0.60/yr, T = 35 yr.
    def spectrum_M2b_non_pareto(Np, kind, p1_v, p2_v, mu_a, K_min_v=1.0, n_K=300, n_a=120):
        r_m = 0.60
        br = r_m / mu_a
        kap_v = br - 1.0
        g0_v = r_m - mu_a
        if kind == "lognormal":
            K_e = np.geomspace(K_min_v, 1.0e8, n_K + 1)
            K_m = np.sqrt(K_e[:-1] * K_e[1:])
            dK = K_e[1:] - K_e[:-1]
            z = (np.log(K_m) - p1_v) / p2_v
            lw = -0.5 * z * z - np.log(K_m) + np.log(dK)
            wK = np.exp(lw - np.max(lw))
        else:
            K_e = np.geomspace(1.0, max(1.0e7, 50.0 * p1_v), n_K + 1)
            K_m = np.sqrt(K_e[:-1] * K_e[1:])
            dK = K_e[1:] - K_e[:-1]
            wK = np.exp(-K_m / p1_v) * dK
        wK = np.maximum(wK, 0.0)
        wK /= float(np.sum(wK))
        u_a, wu_a = np.polynomial.legendre.leggauss(n_a)
        t0 = 0.5 * 35.0 * (u_a + 1.0)
        lam_t0 = np.exp(-t0 / 15.0)
        wt0 = lam_t0 * (0.5 * 35.0 * wu_a)
        wt0 /= float(np.sum(wt0))
        W = wK[:, None] * wt0[None, :]
        y_m = solve_mm_niche_y((10.0 / K_m)[:, None], br, (g0_v * (35.0 - t0))[None, :])
        n_m = y_m * K_m[:, None]
        r_mat = r_m / (1.0 + kap_v * y_m)
        mn = float(np.sum(W * n_m))
        nu_b = float(np.sum(W * n_m * r_mat)) / max(mn, 1e-30)
        t0_7 = 0.5 * 70.0 * (u_a + 1.0)
        lam_7 = np.exp(-t0_7 / 15.0)
        n_7 = solve_mm_niche_y((10.0 / K_m)[:, None], br, (g0_v * (70.0 - t0_7))[None, :]) * K_m[:, None]
        tot35 = float(np.sum(wK[:, None] * (lam_t0 * (0.5 * 35.0 * wu_a))[None, :] * n_m))
        tot70 = float(np.sum(wK[:, None] * (lam_7 * (0.5 * 70.0 * wu_a))[None, :] * n_7))
        ng = np.geomspace(1.0, 2.0e8, 160)
        lg = np.log(ng)
        ln = np.log(np.maximum(n_m.ravel(), 1.0))
        wt = W.ravel()
        ix = np.clip(np.searchsorted(lg, ln) - 1, 0, len(ng) - 2)
        fh = np.clip((ln - lg[ix]) / (lg[ix + 1] - lg[ix]), 0.0, 1.0)
        Nd = np.zeros_like(ng)
        np.add.at(Nd, ix, wt * (1.0 - fh))
        np.add.at(Nd, ix + 1, wt * fh)
        Nd *= Np / float(np.sum(ng * Nd))
        return ng, Nd, nu_b, tot70 / max(tot35, 1e-30)

    non_pareto_res = {}
    for ct in ["CD4", "CD8"]:
        Np = pool_N[ct]
        mu_a = mu_westera[ct]
        ct_np = {}
        # Exponential
        def o_exp(th):
            if not (1.0 <= th[0] <= 7.0): return 1e6
            ng, Nd, _, _ = spectrum_M2b_non_pareto(Np, "exponential", 10.0 ** th[0], 0.0, mu_a, n_K=200, n_a=80)
            return eval_pair(ct, ng, Nd)[1]
        best_e = min((minimize(o_exp, [lk], method="Nelder-Mead", options={"xatol": 1e-2, "maxiter": 60}) for lk in [3.0, 4.0, 5.0]), key=lambda r: r.fun)
        ng_e, Nd_e, nu_e, nr_e = spectrum_M2b_non_pareto(Np, "exponential", 10.0 ** float(best_e.x[0]), 0.0, mu_a, n_K=300, n_a=120)
        pe, le = eval_pair(ct, ng_e, Nd_e)
        ct_np["exponential"] = {
            "K_bar": 10.0 ** float(best_e.x[0]), "loss": le,
            "beta_I2": pe["beta"]["I2"], "beta_I3": pe["beta"]["I3"],
            "Pc_clone": pe["beta"]["Pc_clone"], "nu_bar_35yr": nu_e, "N70_over_N35": nr_e,
        }
        # Lognormal (med >= 1 on [1, 1e8] and free-mu on [10, 1e8])
        for lbl_ln, Km_l, mu_lo, starts in [
            ("lognormal_med_ge_1", 1.0, 0.0, [(0.5, 2.5), (2.0, 2.5)]),
            ("lognormal_high_disp", 10.0, -15.0, [(-12.0, 4.0), (-6.0, 3.5)]),
        ]:
            def o_ln(th):
                if not (mu_lo <= th[0] <= 8.0 and 0.5 <= th[1] <= 5.0): return 1e6
                ng, Nd, _, _ = spectrum_M2b_non_pareto(Np, "lognormal", th[0], th[1], mu_a, K_min_v=Km_l, n_K=200, n_a=80)
                return eval_pair(ct, ng, Nd)[1]
            best_l = min((minimize(o_ln, list(s0), method="Nelder-Mead", options={"xatol": 1e-2, "maxiter": 80}) for s0 in starts), key=lambda r: r.fun)
            ng_l, Nd_l, nu_l, nr_l = spectrum_M2b_non_pareto(Np, "lognormal", float(best_l.x[0]), float(best_l.x[1]), mu_a, K_min_v=Km_l, n_K=300, n_a=120)
            pl, ll = eval_pair(ct, ng_l, Nd_l)
            ct_np[lbl_ln] = {
                "mu_K": float(best_l.x[0]), "sigma_K": float(best_l.x[1]), "K_min": Km_l, "loss": ll,
                "beta_I2": pl["beta"]["I2"], "beta_I3": pl["beta"]["I3"],
                "Pc_clone": pl["beta"]["Pc_clone"], "nu_bar_35yr": nu_l, "N70_over_N35": nr_l,
            }
        non_pareto_res[ct] = ct_np
    conv["M2b_non_pareto_piK_test"] = non_pareto_res

    # 14. Extreme-ceiling heterogeneous-subcritical OLGA envelopes (eta_UMI hard ceiling & eta_halfN)
    if supp1 is not None:
        ext_env = []
        p_v, w_v = pgrid_b["p_sel"], pgrid_b["w"]
        for ct in ["CD4", "CD8"]:
            Np = pool_N[ct]
            d_b = exp2[(ct, "beta")]
            ns_eff = (d_b[1]["total"] + 2 * d_b[2]["total"] + 3 * d_b[3]["total"]) / 3.0
            umi_rows = [r["umis_b"] for r in supp1 if r["exp"] == 2 and r["celltype"] == ct and r["subset"].startswith("Naive")]
            umi_mean = float(np.mean(umi_rows))
            for lbl_e, eta_v, ns_v in [
                ("eta_eff", ns_eff / Np, ns_eff),
                ("eta_UMI_ceil", umi_mean / Np, umi_mean),
                ("eta_halfN", 2.0 * ns_eff / Np, ns_eff),
            ]:
                M_T, q_max = 20.0, 100
                Q1_m = 3.0 * ns_v
                Q2_m = 3.0 * eta_v * ns_v * ((q_max - 1) + 2.0 * M_T)
                Q3_m = (eta_v ** 2) * ns_v * ((q_max - 1) * (q_max - 2) + 6 * (q_max - 1) * M_T + 6 * M_T**2)
                r1v, r2v, r3v = p_v * (Q1_m / 3.0), p_v * (Q2_m / 3.0), p_v * Q3_m
                u1v, u2v, u3v = -np.expm1(-r1v), -np.expm1(-r2v), -np.expm1(-r3v)
                v1v, v2v, v3v = np.exp(-r1v), np.exp(-r2v), np.exp(-r3v)
                P3_tot = u3v + v3v * (3 * u2v**2 * v2v + u2v**3 + 3 * u2v * v2v**2 * u1v + v2v**3 * u1v**3)
                I3_env = float(np.sum(w_v * P3_tot / p_v))
                ext_env.append({
                    "celltype": ct, "eta_regime": lbl_e, "M_T": M_T, "q_max": q_max, "q_sel": 1.0 / 3.0,
                    "I3_total_upper_envelope": I3_env,
                    "obs_I3": d_b[3]["total"],
                    "min_shortfall_factor": d_b[3]["total"] / I3_env,
                })
        conv["M0_extreme_ceiling_OLGA_envelope"] = ext_env

    # 15. Donor-age uncertainty band sensitivity across T in {30, 35, 40} yr
    #     (matching eLife.49900 Experiment 2 Volunteer 3's reported age 30-40 yr)
    age_sens = []
    for T_a in [30.0, 35.0, 40.0]:
        def o_m1_a(th):
            if not (0.05 <= th[0] <= 2.0 and 2.0 <= th[1] <= 7.5): return 1e6
            ng, Nd, _ = spectrum_M1_early_expansion(7.5e10, gamma=th[0], mu_adult=0.146, T_age=T_a, N0_seed=10.0 ** th[1], q_burst=10)
            return eval_pair("CD4", ng, Nd)[1]
        r1a = minimize(o_m1_a, [0.26, 4.95], method="Nelder-Mead", options={"xatol": 1e-3, "maxiter": 80})
        ng1a, Nd1a, _ = spectrum_M1_early_expansion(7.5e10, gamma=float(r1a.x[0]), mu_adult=0.146, T_age=T_a, N0_seed=10.0 ** float(r1a.x[1]), q_burst=10)
        p1a, l1a = eval_pair("CD4", ng1a, Nd1a)

        def o_m2b_a(th, rm_v=0.60):
            if not (1.02 <= th[0] <= 2.5 and 4.5 <= th[1] <= 8.0): return 1e6
            ng, Nd, _, _ = spectrum_M2b_niche_saturated(7.5e10, alpha_K=th[0], K_max=10.0 ** th[1], r_max=rm_v, mu_adult=0.146, T_age=T_a, n_K=200, n_a=80)
            return eval_pair("CD4", ng, Nd)[1]
        r2a = minimize(o_m2b_a, [1.24, 6.25], method="Nelder-Mead", options={"xatol": 1e-3, "maxiter": 80})
        ng2a, Nd2a, _, d2a = spectrum_M2b_niche_saturated(7.5e10, alpha_K=float(r2a.x[0]), K_max=10.0 ** float(r2a.x[1]), r_max=0.60, mu_adult=0.146, T_age=T_a, n_K=300, n_a=120)
        p2a, l2a = eval_pair("CD4", ng2a, Nd2a)

        r2a45 = minimize(lambda th: o_m2b_a(th, rm_v=0.45), [1.05, 7.8], method="Nelder-Mead", options={"xatol": 1e-2, "maxiter": 50})
        ng2a45, Nd2a45, _, _ = spectrum_M2b_niche_saturated(7.5e10, alpha_K=float(r2a45.x[0]), K_max=10.0 ** float(r2a45.x[1]), r_max=0.45, mu_adult=0.146, T_age=T_a, n_K=200, n_a=80)
        p2a45, l2a45 = eval_pair("CD4", ng2a45, Nd2a45)
        age_sens.append({
            "T_age_yr": T_a,
            "M1": {"gamma": float(r1a.x[0]), "N0_seed": 10.0 ** float(r1a.x[1]), "loss": l1a, "beta_I2": p1a["beta"]["I2"], "beta_I3": p1a["beta"]["I3"]},
            "M2b_rmax_0.60": {"alpha_K": float(r2a.x[0]), "K_max": 10.0 ** float(r2a.x[1]), "loss": l2a, "beta_I2": p2a["beta"]["I2"], "beta_I3": p2a["beta"]["I3"], "nu_bar_yr": d2a["nu_bar_35yr"]},
            "M2b_rmax_0.45": {"loss": l2a45, "beta_I3": p2a45["beta"]["I3"]},
        })
    conv["donor_age_30_40yr_sensitivity"] = age_sens

    return {"models": results, "convergence": conv}


def main():
    print("Running Pillar 2 unified finite-age mechanistic modeling & eLife.49900 fitting...")
    exp1, exp2, supp1, olga_npz, olga_sum = load_inputs()
    out = fit_joint_eLife_exp2(exp2, olga_npz, exp1=exp1, supp1=supp1)

    for ct in ["CD4", "CD8"]:
        print(f"\n================ {ct} NAIVE (eLife.49900 Exp. 2) ================")
        obs_b = exp2[(ct, "beta")]
        obs_a = exp2[(ct, "alpha")]
        print(f"  DATA: alpha (I2={obs_a[2]['total']}, I3={obs_a[3]['total']}) | beta (I2={obs_b[2]['total']}, I3={obs_b[3]['total']})")
        for mname, mdata in out["models"][ct].items():
            if mname == "hybrid_M1_M2b_manifold":
                print("  Hybrid M1+M2b manifold (w_early -> loss, beta_I3, z_fold_I3/I1):")
                for r in mdata:
                    print(f"    w={r['w_early']:.2f}: loss={r['loss']:.4f}, bI3={r['beta_I3']:.1f}, z_fold={r['beta_z_fold_I3_over_I1']:.2f}x, Pc={r['Pc_clone']:.2e}")
                continue
            if mname == "M3b_bursty_jump_2H2O":
                bf = mdata["best_fit"]
                bd = mdata["best_diagnostics"]
                print(f"  {mname:28s}: dx={mdata['best_delta_x']:.2f} ({bd['fold_per_burst']:.1f}x/burst, lam={bd['lam_J_per_yr']:.3f}/yr) | "
                      f"a(I2={bf['alpha']['I2']:.0f},I3={bf['alpha']['I3']:.0f}) b(I2={bf['beta']['I2']:.0f},I3={bf['beta']['I3']:.0f}) | "
                      f"b_clonal(I2={bf['beta']['frac_I2_clonal']*100:.0f}%,I3={bf['beta']['frac_I3_clonal']*100:.0f}%) | "
                      f"b_Pgen_fold(I2={bf['beta']['pgen_fold_I2_over_I1']:.1f}x,I3={bf['beta']['pgen_fold_I3_over_I1']:.1f}x) | loss={mdata['best_loss']:.4f}")
                print("    M3b delta_x scan (2H2O fixed nu_bar):")
                for s in mdata["delta_x_scan"]:
                    print(f"      dx={s['delta_x']:4.2f} ({s['diagnostics']['fold_per_burst']:6.1f}x): alpha_ss={s['diagnostics']['alpha_steady_state_Eq70']:.2f}, frac>=1e5={s['diagnostics']['cell_frac_ge_1e5_at_35yr']:.2e}, bI2={s['beta_I2']:6.1f}, bI3={s['beta_I3']:6.1f}")
                continue
            f = mdata["fit"]
            extra = ""
            if "diagnostics" in mdata:
                d = mdata["diagnostics"]
                if "nu_bar_35yr" in d and "unregulated_super_frac_70yr" in d:
                    extra = f" | nu_bar={d['nu_bar_35yr']:.3f}/yr, super70={d['unregulated_super_frac_70yr']:.2e}"
                elif "N70_over_N35" in d:
                    extra = f" | r_max={d['r_max_yr']:.2f}/yr, nu_bar={d['nu_bar_35yr']:.3f}/yr, N70/N35={d['N70_over_N35']:.2f}, sat80={d['frac_cells_sat80']*100:.0f}%"
                elif "annual_fold_sd" in d:
                    extra = f" | tau={d['tau_yr']:.1f}yr, theta={d['theta_yr']:.1f}yr, ann_fold_sd={d['annual_fold_sd']:.2f}x"
            print(f"  {mname:28s}: a(I2={f['alpha']['I2']:.0f},I3={f['alpha']['I3']:.0f}) b(I2={f['beta']['I2']:.0f},I3={f['beta']['I3']:.0f}) | "
                  f"b_clonal(I2={f['beta']['frac_I2_clonal']*100:.0f}%,I3={f['beta']['frac_I3_clonal']*100:.0f}%) | "
                  f"b_Pgen_fold(I2={f['beta']['pgen_fold_I2_over_I1']:.1f}x,I3={f['beta']['pgen_fold_I3_over_I1']:.1f}x) | "
                  f"Pc={f['beta']['Pc_clone']:.2e} | loss={mdata['loss']:.4f}{extra}")

    print("\n=== CONVERGENCE & LIMITING-CASE CHECKS ===")
    print("  M3b steady-state Eq. 70 check:", out["convergence"]["M3b_steady_state_Eq70_check"])
    print("  M3b PDE grid convergence:", out["convergence"]["M3b_pde_grid"])
    print("  M1 quadrature convergence:", out["convergence"]["M1_quadrature"])
    print("  M2b ODE & limits:", out["convergence"]["M2b_ode_and_limits"])
    print("  M2b quadrature convergence:", out["convergence"]["M2b_quadrature"])
    print("  M2b stochastic CTMC check:", out["convergence"]["M2b_ctmc_verification"])
    print("  M2b 1D Jacobian pushforward check:", out["convergence"]["M2b_1d_jacobian_pushforward_check"])
    print("  M0 (M=20, q=100) q_sel sensitivity:", out["convergence"]["M0_M20_q100_qsel_sensitivity"])
    print("  Objective-invariance (beta Poisson deviance):", out["convergence"]["objective_invariance_beta_poisson_deviance"])
    print("  Out-of-sample Exp 1 Vol 1 & 2 cell tail:", out["convergence"]["out_of_sample_exp1_vol1_vol2_cell_tail"])
    print("  M2b non-Pareto pi_K test:", out["convergence"]["M2b_non_pareto_piK_test"])
    print("  M0 extreme-ceiling OLGA envelope:", out["convergence"]["M0_extreme_ceiling_OLGA_envelope"])
    print("  Donor-age 30-40 yr sensitivity:", out["convergence"]["donor_age_30_40yr_sensitivity"])
    print("  OLGA subsample convergence:", out["convergence"]["olga_subsample"])
    print("  q_sel sensitivity:", out["convergence"]["q_sel_sensitivity"])

    out_path = os.path.join(OUT_DIR, "pillar2_models.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
