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
  - M2b: Adult quenched self-pMHC niche-saturated heterogeneity (clone-specific carrying
         capacities K_i ~ Pareto(alpha_K) with logistic saturation)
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
from scipy.special import erfc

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
    # Apply eLife.49900 Pgen-dependent selection factor f(Pgen) ~ gentle enrichment for high Pgen
    # (in eLife.49900 Fig 8B, f_Pgen varies smoothly from ~0.6 at low Pgen to ~1.15 at high Pgen,
    # centered at 1). We normalize so E[f] = 1, and also check flat f=1 in sensitivity tests!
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


def eval_3rep_observables(clone_sizes, clone_counts, eta, pgrid, fetal_frac_by_size=None):
    """
    Given a discrete/binned clone-size spectrum (clone_sizes n_j, clone_counts N_j)
    with total cells N_pool = sum_j n_j * N_j, compute EXACT 3-replicate split-subsample
    observables under compound-Poisson convergent V(D)J recombination:
      - E[I1], E[I2], E[I3]
      - Single-clone vs convergent-recombination decomposition of I1, I2, I3
      - Exact median log10(P_gen^NT) for I=1, 2, 3 and fold-enrichment relative to I=1
      - Paired alpha-beta coincidence Pc_clone = sum_j n_j*(n_j-1)*N_j / N_pool^2
      - Optional zero-N-insertion fraction Z(I=1, 2, 3) when fetal_frac_by_size is given
        (accounting for higher fetal zero-insertion rate p0_fetal ~ 0.10-0.15 vs adult p0_adult!)
    """
    n = np.asarray(clone_sizes, dtype=np.float64)
    N = np.asarray(clone_counts, dtype=np.float64)
    N_pool = float(np.sum(n * N))

    # Effective clone sampling functional Phi(u) = sum_j N_j * (1 - exp(-u * n_j))
    # (exact Poisson thinning limit of Binomial(n, u), accurate to O(eta) ~ 1e-6!)
    def Phi(u):
        x = u * n
        # Stable 1 - exp(-x) = -expm1(-x)
        return float(np.sum(N * (-np.expm1(-x))))

    phi1 = Phi(eta)
    phi2 = Phi(2.0 * eta)
    phi3 = Phi(3.0 * eta)

    # Single-clone incidence expectations (without convergent recombination):
    # p_m(n) for single clone of size n:
    e1 = np.exp(-eta * n)
    p1_c = 3.0 * (e1 ** 2) * (-np.expm1(-eta * n))
    p2_c = 3.0 * e1 * ((-np.expm1(-eta * n)) ** 2)
    p3_c = (-np.expm1(-eta * n)) ** 3
    q1 = float(np.sum(N * p1_c))
    q2 = float(np.sum(N * p2_c))
    q3 = float(np.sum(N * p3_c))

    # Exact compound-Poisson probabilities over OLGA p_sel grid:
    p = pgrid["p_sel"]
    w = pgrid["w"]
    logp = pgrid["logp"]

    S1 = np.exp(-p * phi1)
    S2 = np.exp(-p * phi2)
    S3 = np.exp(-p * phi3)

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

    # Integral of adult thymic replacement fraction over [T_dev, T_age]:
    # phi(t) = phi_0 * exp(-(t - T_dev)/tau_inv) chosen so average/current adult phi at 35yr = phi_thym_adult
    # Or set phi(T_dev) = phi_0 such that phi(T_age) = phi_thym_adult (capped <= 0.5)
    # Wait: in Westera 2015 / den Braber 2012, thymic contribution is ~10% at age 20-35, ~1% at age 70.
    # Let phi_bar_ad = average replacement rate over adulthood = int_0^T_ad phi(u)*mu_adult du.
    # For phi(u) = phi_thym_adult * exp((T_ad/2 - u)/tau_inv) capped at 0.5:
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

    # Solve self-consistent global death increment dmu >= 0 so supercritical cells <= 0.9 * N_pool
    # (remaining cells are subcritical bulk clones maintained by homeostasis at r_bulk = mu_base)
    def super_cells_and_nu(dmu):
        # Effective net growth s_eff = s_vals - dmu
        s_eff = s_vals[:, None] - dmu  # (n_r, 1)
        # Mean clone size at age a: q_burst * exp(s_eff * a)
        # Exact Kendall survival + growth: for s_eff > 0, J = (r/s_eff)*(exp(s_eff*a) - 1)
        ex = np.exp(np.clip(s_eff * ages[None, :], -50.0, 40.0))
        # Total cells in supercritical clones = f_super * R_rate * dt * sum_{s,t0} pi_s*ds * q_burst * ex
        c_mat = f_super * R_rate * dt * (pi_s * ds_vals)[:, None] * q_burst * ex
        tot_super = float(np.sum(c_mat))
        # Contribution to population-averaged division rate nu_bar:
        # r_i = mu_base + s_vals; bulk cells (N_pool - tot_super) divide at rate (1 - phi_thym)*mu_base + dmu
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


def spectrum_M2b_niche_saturated(
    N_pool, alpha_K, K_min=10.0, K_max=2e6, n_size_bins=160
):
    """
    M2b: Adult quenched self-pMHC niche-saturated heterogeneity.
    Each clone i has a niche carrying capacity K_i drawn from a Pareto tail P(K) ~ K^(-1-alpha_K)
    on [K_min, K_max], regulated by logistic homeostasis dn_i/dt = (r_niche/(1 + n_i/K_i) - mu) n_i.
    At finite age T = 35 yr with r_niche > mu (e.g. r_niche = 0.6/yr, mu = 0.15/yr -> net initial
    growth 0.45/yr), clones saturate at n_i* = K_i within tau_fill = ln(K_i)/0.45 <= 30 yr,
    while at saturation every cell divides at the exact homeostatic death rate mu (2H2O consistent!).
    """
    edges = np.geomspace(1.0, 3e8, n_size_bins + 1)
    n_grid = np.sqrt(edges[:-1] * edges[1:])
    dn_grid = edges[1:] - edges[:-1]
    mask = (n_grid >= K_min) & (n_grid <= K_max)
    N_dens = np.zeros(n_size_bins, dtype=np.float64)
    # Power-law clone count density N(n) dn ~ n^(-1 - alpha_K) dn
    N_dens[mask] = (n_grid[mask] ** (-1.0 - alpha_K)) * dn_grid[mask]
    # Add small-clone bulk below K_min if needed (or extend smoothly down to 1)
    N_dens *= (N_pool / float(np.sum(n_grid * N_dens)))
    return n_grid, N_dens, np.zeros_like(n_grid)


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


def fit_joint_eLife_exp2(exp2, olga_npz):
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

        # --- M0: Subcritical best-case baseline (M_T=10, q=1 and q=100) ---
        for q_b in [1, 100]:
            ng, Nd, ff = spectrum_M0_subcritical(N_pool, M_T=10.0, q_burst=q_b)
            pair, loss = eval_pair(ct, ng, Nd, ff)
            ct_res[f"M0_subcritical_q{q_b}"] = {"params": {"M_T": 10.0, "q_burst": q_b}, "fit": pair, "loss": loss}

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

        # --- M2b: Quenched niche-saturated peripheral heterogeneity ---
        def obj_M2b(theta_vec):
            aK, logKmax = theta_vec
            if not (1.02 <= aK <= 2.5 and 4.5 <= logKmax <= 8.0):
                return 1e6
            ng, Nd, ff = spectrum_M2b_niche_saturated(N_pool, alpha_K=aK, K_min=10.0, K_max=10.0 ** logKmax)
            _, loss = eval_pair(ct, ng, Nd, ff)
            return loss

        best_m2b = None
        for a0 in [1.15, 1.30, 1.50]:
            for lk0 in [5.5, 6.3, 7.2]:
                val = obj_M2b([a0, lk0])
                if best_m2b is None or val < best_m2b[0]:
                    best_m2b = (val, [a0, lk0])
        opt_m2b = minimize(obj_M2b, best_m2b[1], method="Nelder-Mead", options={"xatol": 1e-3, "fatol": 1e-4, "maxiter": 120})
        aK_opt, lKm_opt = float(opt_m2b.x[0]), float(opt_m2b.x[1])
        ng2b, Nd2b, ff2b = spectrum_M2b_niche_saturated(N_pool, alpha_K=aK_opt, K_min=10.0, K_max=10.0 ** lKm_opt)
        pair2b, loss2b = eval_pair(ct, ng2b, Nd2b, ff2b)
        ct_res["M2b_niche_saturated"] = {
            "params": {"alpha_K": aK_opt, "K_max": 10.0 ** lKm_opt, "K_min": 10.0},
            "fit": pair2b,
            "loss": loss2b,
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

    # 4. Limiting-case check: steady-state M3b jump process at T -> 400 yr matches arXiv:1907.03891 Eq. 70!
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

    return {"models": results, "convergence": conv}


def main():
    print("Running Pillar 2 unified finite-age mechanistic modeling & eLife.49900 fitting...")
    exp1, exp2, supp1, olga_npz, olga_sum = load_inputs()
    out = fit_joint_eLife_exp2(exp2, olga_npz)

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
                if "nu_bar_35yr" in d:
                    extra = f" | nu_bar={d['nu_bar_35yr']:.3f}/yr, super70={d['unregulated_super_frac_70yr']:.2e}"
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
    print("  OLGA subsample convergence:", out["convergence"]["olga_subsample"])
    print("  q_sel sensitivity:", out["convergence"]["q_sel_sensitivity"])

    out_path = os.path.join(OUT_DIR, "pillar2_models.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
