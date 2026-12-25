"""Exact continuous-time Lyapunov + matrix-exponential verification of Theorem 2
and analytical covariance formulas for Theorem 1 & Corollary 2a.

Saves submission/PC-010838/results/theorem2_exact.json.
"""

from __future__ import annotations

import json
import os
import numpy as np
from scipy.linalg import expm, solve_continuous_lyapunov


def exact_ou_covs(mode: str, N: int, n_rec: int, g0: float, g: float, sig: float, dt: float, lags: tuple[int, ...]) -> list[np.ndarray]:
    ge = g0 - g
    if mode == "A":
        # Coupled symmetric all-to-all linear OU (Model A)
        out = []
        for k in lags:
            t = k * dt
            cij = (sig * sig / (2.0 * N)) * (np.exp(-ge * t) / ge - np.exp(-g0 * t) / g0)
            cii = cij + (sig * sig / (2.0 * g0)) * np.exp(-g0 * t)
            M = np.full((n_rec, n_rec), cij, dtype=np.float64)
            np.fill_diagonal(M, cii)
            out.append(M)
        return out
    elif mode == "B":
        # Uncoupled neurons driven by a single membrane-filtered shared OU input (Model B)
        sig_c = sig * np.sqrt((g0 * g0 - ge * ge) / N)
        F = np.zeros((n_rec + 1, n_rec + 1), dtype=np.float64)
        for i in range(n_rec):
            F[i, i] = -g0
            F[i, n_rec] = 1.0
        F[n_rec, n_rec] = -ge
        Q = np.zeros((n_rec + 1, n_rec + 1), dtype=np.float64)
        for i in range(n_rec):
            Q[i, i] = sig * sig
        Q[n_rec, n_rec] = sig_c * sig_c
        C0 = solve_continuous_lyapunov(F, -Q)
        return [(expm(F * (k * dt)) @ C0)[:n_rec, :n_rec] for k in lags]
    elif mode == "C":
        # Uncoupled neurons driven by private colored OU inputs (Model C, matched pop spectrum)
        f = n_rec / N
        sig_p = sig * np.sqrt(f * (g0 * g0 - ge * ge))
        F = np.array([[-g0, 1.0], [0.0, -ge]], dtype=np.float64)
        Q = np.array([[sig * sig, 0.0], [0.0, sig_p * sig_p]], dtype=np.float64)
        C0 = solve_continuous_lyapunov(F, -Q)
        out = []
        for k in lags:
            cii = float((expm(F * (k * dt)) @ C0)[0, 0])
            out.append(np.eye(n_rec, dtype=np.float64) * cii)
        return out
    raise ValueError(mode)


def main() -> None:
    N, n_rec, g0, g, sig, dt = 100, 25, 1.0, 0.9, 1.0, 0.25
    lags = tuple(range(50))
    cA = exact_ou_covs("A", N, n_rec, g0, g, sig, dt, lags)
    cB = exact_ou_covs("B", N, n_rec, g0, g, sig, dt, lags)
    cC = exact_ou_covs("C", N, n_rec, g0, g, sig, dt, lags)

    max_diff_AB = max(float(np.max(np.abs(a - b))) for a, b in zip(cA, cB))
    max_diff_pop_AC = max(float(abs(a.sum() - c.sum())) for a, c in zip(cA, cC))
    # Also check exact joint-trajectory Gaussian KL divergence for n=5, T=20 (100x100 block Toeplitz)
    n_sub, T_sub = 5, 20
    lags_sub = tuple(range(T_sub))
    sA = exact_ou_covs("A", N, n_sub, g0, g, sig, dt, lags_sub)
    sB = exact_ou_covs("B", N, n_sub, g0, g, sig, dt, lags_sub)
    sC = exact_ou_covs("C", N, n_sub, g0, g, sig, dt, lags_sub)

    def build_block_toeplitz(mats):
        d = mats[0].shape[0]
        T = len(mats)
        G = np.empty((T * d, T * d), dtype=np.float64)
        for t in range(T):
            for s in range(T):
                if s >= t:
                    G[t * d : (t + 1) * d, s * d : (s + 1) * d] = mats[s - t].T
                else:
                    G[t * d : (t + 1) * d, s * d : (s + 1) * d] = mats[t - s]
        return G

    GA = build_block_toeplitz(sA)
    GB = build_block_toeplitz(sB)
    GC = build_block_toeplitz(sC)
    # KL(N(0, GA) || N(0, GB)) = 0.5 * (tr(GB^-1 GA) - dim + ln(det GB / det GA))
    dim = GA.shape[0]
    kl_AB = 0.5 * (np.trace(np.linalg.solve(GB, GA)) - dim + np.linalg.slogdet(GB)[1] - np.linalg.slogdet(GA)[1])
    kl_AC = 0.5 * (np.trace(np.linalg.solve(GC, GA)) - dim + np.linalg.slogdet(GC)[1] - np.linalg.slogdet(GA)[1])
    # Univariate population sum covariance (T_sub x T_sub)
    pA = np.array([[sA[abs(s - t)].sum() for s in range(T_sub)] for t in range(T_sub)])
    pC = np.array([[sC[abs(s - t)].sum() for s in range(T_sub)] for t in range(T_sub)])
    kl_pop_AC = 0.5 * (np.trace(np.linalg.solve(pC, pA)) - T_sub + np.linalg.slogdet(pC)[1] - np.linalg.slogdet(pA)[1])

    # Also test exact spectral density check & discrete-time non-symmetric vs symmetric
    res = {
        "params": {"N": N, "n_rec": n_rec, "gamma_0": g0, "g": g, "gamma_e": g0 - g, "sigma": sig, "dt": dt, "n_lags": len(lags)},
        "max_abs_cov_diff_AB_all_lags": max_diff_AB,
        "max_abs_pop_cov_diff_AC_all_lags": max_diff_pop_AC,
        "joint_KL_AB_nats_n5_T20": float(kl_AB),
        "joint_KL_AC_nats_n5_T20": float(kl_AC),
        "univariate_pop_KL_AC_nats_T20": float(kl_pop_AC),
        "sample_lags": [
            {
                "k": int(k),
                "c_ii_A": float(cA[k][0, 0]),
                "c_ii_B": float(cB[k][0, 0]),
                "c_ij_A": float(cA[k][0, 1]),
                "c_ij_B": float(cB[k][0, 1]),
                "c_pop_A": float(cA[k].sum()),
                "c_pop_C": float(cC[k].sum()),
            }
            for k in [0, 1, 2, 5, 10, 20, 40]
        ],
    }
    os.makedirs("submission/PC-010838/results", exist_ok=True)
    out_p = "submission/PC-010838/results/theorem2_exact.json"
    with open(out_p, "w") as f:
        json.dump(res, f, indent=2)
    print(f"max|C_A - C_B| = {max_diff_AB:.3e}")
    print(f"max|C_pop_A - C_pop_C| = {max_diff_pop_AC:.3e}")
    print(f"KL(A || B) joint (n=5,T=20) = {kl_AB:.3e} nats")
    print(f"KL(A || C) joint (n=5,T=20) = {kl_AC:.3f} nats")
    print(f"KL(A_pop || C_pop) univariate (T=20) = {kl_pop_AC:.3e} nats")


if __name__ == "__main__":
    main()
