#!/usr/bin/env python3
"""Exact analytical & numerical checks for:
1. Homogeneous Poisson control (AI limit) under mean-ISI binning (E[lam]=1):
   P(T) = e^{-1} (1 - e^{-1})^{T-1}, generating function G_S(z) = (e^z - 1)/((e-1)(e+1-e^z)).
2. Slow-rate inhomogeneous Poisson theorem for flank/exponential/gamma rate densities rho(lambda):
   Verifies asymptotic alpha, tau, gamma, and crackling relation (alpha-1)/(tau-1) = gamma!
3. Periodic-burst inhomogeneous Poisson finite-size scaling (K_N = f * N * r_bar -> inf):
   Shows exact crossover between saturating cutoff (exp(lam_max) < K_N * tau_b) vs
   linearly diverging burst peak (exp(lam_max) > K_N * tau_b) and flank scaling.
"""
import numpy as np
import json
import os


def exact_homog_poisson_PT(T_max=40):
    T = np.arange(1, T_max + 1, dtype=np.float64)
    p0 = np.exp(-1.0)
    return T, p0 * ((1.0 - p0) ** (T - 1.0))


def exact_homog_poisson_PS(S_max=60):
    """Exact coefficients of G_S(z) = (e^z - 1) / ((e - 1)(e + 1 - e^z)) via Cauchy FFT."""
    # Evaluate on circle |z| = r < ln(e+1) ~ 1.31326
    r = 1.0
    M = 1024
    theta = 2.0 * np.pi * np.arange(M) / M
    z = r * np.exp(1j * theta)
    ez = np.exp(z)
    G = (ez - 1.0) / ((np.e - 1.0) * (np.e + 1.0 - ez))
    coeffs = np.real(np.fft.fft(G)) / M
    # Wait: numpy fft computes sum G_k exp(-2pi i k n / M), which gives coeff of z^n!
    S = np.arange(1, S_max + 1, dtype=np.float64)
    return S, coeffs[1:S_max + 1]


def check_slow_rate_theorem(seed=0):
    """Monte Carlo verification of slow-rate inhomogeneous Poisson exact P(T), P(S), <S|T>
    for rho(lambda) ~ lambda^{-1} (exponential burst flank), exp(-c*lambda), and bounded peak.
    """
    rng = np.random.default_rng(seed)
    results = {}

    def sim_constant_rate_avalanches(lams, name):
        # Sample exact (T, S) given constant rate lam: T ~ Geom(e^{-lam}), S = sum_{i=1}^T ZTP(lam)
        # To resolve large T, S cleanly without simulating 10^8 events, evaluate exact P(T), <S|T>,
        # and P(S) directly by quadrature over lams!
        lam = np.asarray(lams, dtype=np.float64)
        # Note: rate of avalanche starts per bin is e^{-lam} * (1 - e^{-lam})
        p0 = np.exp(-lam)
        p1 = 1.0 - p0
        starts = p0 * p1  # weight of starting an avalanche at rate lam
        norm_st = np.mean(starts)

        T_grid = np.array([2, 4, 8, 16, 32, 64, 128, 256, 512, 1024], dtype=np.float64)
        PT = np.array([np.mean(p0 * p0 * p1 * (p1 ** (T - 1.0))) / norm_st for T in T_grid])
        ztp_mean = np.where(lam > 1e-6, lam / np.maximum(1e-12, p1), 1.0)
        ST = np.array([T * np.mean(ztp_mean * p0 * p0 * p1 * (p1 ** (T - 1.0))) /
                       max(1e-300, np.mean(p0 * p0 * p1 * (p1 ** (T - 1.0)))) for T in T_grid])

        # Exact P(S) via conditional FFT? Better: for each lam, P(S=s | lam) = p0 * sum_{T=1}^s p1^T P(sum_{k=1}^T X_k = s)
        # Generating function of S | lam: G(z|lam) = p0 * g_X(z) / (1 - p1 * g_X(z)) where g_X(z) = (e^{lam z} - 1)/(e^{lam} - 1)
        # For large S, use exact saddlepoint / direct simulation of 300k avalanches drawn proportional to starts!
        probs = starts / np.sum(starts)
        n_mc = 400000
        idx = rng.choice(len(lam), size=n_mc, p=probs)
        lam_s = lam[idx]
        p0_s = np.exp(-lam_s)
        # T ~ Geom(p0_s) starting at 1:
        T_s = rng.geometric(np.clip(p0_s, 1e-12, 1.0))
        # Given T_s and lam_s, S_s = sum_{j=1}^{T_s} ZTP(lam_s)
        # For large lam_s * T_s (> 50), CLT is exact to 1e-3; for small, direct ZTP sum
        S_s = np.empty(n_mc, dtype=np.float64)
        mu_x = np.where(lam_s > 1e-6, lam_s / np.maximum(1e-12, 1.0 - p0_s), 1.0)
        var_x = np.where(lam_s > 1e-6, mu_x * (1.0 + lam_s - mu_x), 0.0)
        fast = (T_s >= 20) & (T_s * mu_x >= 80)
        S_s[fast] = np.maximum(T_s[fast], np.round(rng.normal(T_s[fast] * mu_x[fast],
                                                              np.sqrt(np.maximum(1e-9, T_s[fast] * var_x[fast])))))
        slow_idx = np.where(~fast)[0]
        # Exact ZTP sum via Poisson(lam) rejection or Knuth? Vectorize batch!
        for i in slow_idx:
            li = lam_s[i]
            Ti = int(T_s[i])
            if li < 1e-4:
                S_s[i] = Ti
            else:
                # Sample ZTP(li) using u ~ U(e^{-li}, 1) -> Poisson inverse CDF; fast batch via Poisson >= 1
                tot = 0
                rem = Ti
                while rem > 0:
                    x = rng.poisson(li, size=max(4, int(rem / max(0.05, 1.0 - np.exp(-li)) + 3)))
                    pos = x[x > 0]
                    take = min(rem, len(pos))
                    tot += int(np.sum(pos[:take]))
                    rem -= take
                S_s[i] = tot

        # Log-binned slopes on [16, 256] and [64, 512]
        def eff_slope(arr, a, b):
            edges = np.array([a, np.sqrt(a * b), b])
            c1 = np.sum((arr >= edges[0]) & (arr < edges[1])) / (edges[1] - edges[0])
            c2 = np.sum((arr >= edges[1]) & (arr < edges[2])) / (edges[2] - edges[1])
            if c1 <= 0 or c2 <= 0:
                return np.nan
            m1 = np.sqrt(edges[0] * edges[1])
            m2 = np.sqrt(edges[1] * edges[2])
            return float(-np.log(c2 / c1) / np.log(m2 / m1))

        # Analytic P(T) slope and <S|T> slope at [64, 256] and [256, 1024]
        i64, i256, i1024 = 5, 7, 9
        alpha_64_256 = float(-np.log(PT[i256] / PT[i64]) / np.log(256 / 64))
        alpha_256_1024 = float(-np.log(PT[i1024] / PT[i256]) / np.log(1024 / 256))
        gamma_64_256 = float(np.log(ST[i256] / ST[i64]) / np.log(256 / 64))
        gamma_256_1024 = float(np.log(ST[i1024] / ST[i256]) / np.log(1024 / 256))
        tau_64_256 = eff_slope(S_s, 64, 512)
        tau_256_2048 = eff_slope(S_s, 256, 2048)
        # Also exact crack check on [64, 256]
        pred_64_256 = (alpha_64_256 - 1.0) / (tau_64_256 - 1.0) if (np.isfinite(tau_64_256) and tau_64_256 > 1.05) else np.nan
        pred_hi = (alpha_256_1024 - 1.0) / (tau_256_2048 - 1.0) if (np.isfinite(tau_256_2048) and tau_256_2048 > 1.05) else np.nan

        res = {
            "mean_lam": float(np.mean(lam)),
            "T_grid": T_grid.tolist(), "PT": PT.tolist(), "ST": ST.tolist(),
            "alpha_64_256": alpha_64_256, "alpha_256_1024": alpha_256_1024,
            "tau_64_512": tau_64_256, "tau_256_2048": tau_256_2048,
            "gamma_64_256": gamma_64_256, "gamma_256_1024": gamma_256_1024,
            "pred_64_256": pred_64_256, "pred_hi": pred_hi,
        }
        results[name] = res
        print(f"{name:24s}: alpha=[{alpha_64_256:.3f},{alpha_256_1024:.3f}] "
              f"tau=[{tau_64_256:.3f},{tau_256_2048:.3f}] "
              f"gamma=[{gamma_64_256:.3f},{gamma_256_1024:.3f}] "
              f"pred=[{pred_64_256:.3f},{pred_hi:.3f}]")

    # 1. Exponential flank: lam = 0.01 * exp(u), u ~ U(0, ln(1000)) -> rho(lam) ~ 1/lam on [0.01, 10]
    u = np.linspace(0.0, np.log(1200.0), 4000)
    lam_flank = 0.01 * np.exp(u)
    lam_flank /= np.mean(lam_flank)
    sim_constant_rate_avalanches(lam_flank, "ExpFlank_1/lam")

    # 2. Pure Exp(1)
    sim_constant_rate_avalanches(rng.exponential(1.0, 20000), "Exp(1)")

    # 3. Gamma(k=0.2) (mean=1)
    sim_constant_rate_avalanches(rng.gamma(0.2, 5.0, 20000), "Gamma(0.2)")

    # 4. LogNormal(sig=1.5) (mean=1)
    sim_constant_rate_avalanches(rng.lognormal(-1.5**2 / 2, 1.5, 20000), "LogNorm(sig=1.5)")

    # 5. Sinusoidal burst r(t) = c * (0.01 + (1 + sin(wt))^4) (bounded lam_max)
    th = np.linspace(0, 2 * np.pi, 4000, endpoint=False)
    lam_sin = 0.01 + (1.0 + np.sin(th)) ** 4
    lam_sin /= np.mean(lam_sin)
    sim_constant_rate_avalanches(lam_sin, "Sin4_bounded")

    return results


def periodic_burst_fss(seed=0):
    """Simulate inhomogeneous Poisson with a periodic Brunel-SI-like burst profile
    lambda(t) = A * exp(-((t mod P0) - P0/2)^2 / (2 * sig^2)) + eps_bg (mean=1)
    at increasing K_N = f * N * r_bar = bins/sec, with bin width = mean ISI!
    """
    rng = np.random.default_rng(seed)
    P0 = 0.030  # 30 ms oscillation period (~33 Hz Brunel SI_slow!)
    sig = 0.0025  # 2.5 ms Gaussian burst width
    out = []
    for label, eps_bg in [("moderate_contrast", 0.05), ("deep_silence", 0.005)]:
        print(f"\n--- Periodic burst FSS: {label} ---")
        for K_N in [500, 1000, 2000, 4000, 8000, 16000]:
            # Simulate 600 cycles = 18 s
            n_cycles = 400 if K_N <= 4000 else 200
            n_bins = int(round(n_cycles * P0 * K_N))
            t = (np.arange(n_bins) / K_N) % P0
            raw = eps_bg + np.exp(-0.5 * ((t - 0.5 * P0) / sig) ** 2)
            lam = raw / np.mean(raw)
            counts = rng.poisson(lam)
            # Extract avalanches (runs of nonempty bins)
            nz = counts > 0
            # Pad with False
            pad = np.concatenate([[False], nz, [False]])
            starts = np.where(pad[1:] & ~pad[:-1])[0]
            ends = np.where(~pad[1:] & pad[:-1])[0]
            avT = ends - starts
            cs = np.concatenate([[0], np.cumsum(counts)])
            avS = cs[ends] - cs[starts]
            lam_max = float(np.max(lam))
            rec = {
                "label": label, "K_N": K_N, "lam_max": lam_max,
                "exp_lam_max": float(np.exp(lam_max)),
                "n_av": int(len(avS)),
                "S_q99": float(np.percentile(avS, 99)),
                "S_q999": float(np.percentile(avS, 99.9)),
                "S_max": int(np.max(avS)),
                "T_q99": float(np.percentile(avT, 99)),
                "T_q999": float(np.percentile(avT, 99.9)),
                "T_max": int(np.max(avT)),
            }
            out.append(rec)
            print(f"  K_N={K_N:5d} (lam_max={lam_max:.2f}, e^lam={np.exp(lam_max):6.0f}): n={len(avS):6d} "
                  f"S_q99={rec['S_q99']:6.1f} S_q999={rec['S_q999']:6.1f} | "
                  f"T_q99={rec['T_q99']:5.1f} T_q999={rec['T_q999']:5.1f} T_max={rec['T_max']:4d}")
    return out


if __name__ == "__main__":
    print("=== Homog Poisson exact check ===")
    T, PT = exact_homog_poisson_PT(10)
    S, PS = exact_homog_poisson_PS(10)
    print("P(T=1..5):", np.round(PT[:5], 4), "sum(1..40):", exact_homog_poisson_PT(40)[1].sum())
    print("P(S=1..5):", np.round(PS[:5], 4), "sum(1..60):", exact_homog_poisson_PS(60)[1].sum())
    print("Theoretical asymptotic slopes: T_c =", -1.0 / np.log(1 - np.exp(-1)),
          "S_c =", 1.0 / np.log(np.log(np.e + 1)))
    print("\n=== Slow-rate theorem check ===")
    sr = check_slow_rate_theorem()
    pb = periodic_burst_fss()
    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "burst_theory.json"), "w") as f:
        json.dump({"slow_rate": sr, "periodic_burst_fss": pb}, f, indent=1)
