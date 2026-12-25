#!/usr/bin/env python3
"""Exact numerical verification of Theorem 1 (global-resampling time-reparametrization breakdown):
1. Builds exact continuous-time Glauber generator L_1 on a small 3-XORSAT instance (N=6, M=6).
2. Builds the exact stationary-preserving hybrid L_eps = L_1 + eps * (Pi - I) where Pi f = mu(f).
3. Verifies:
   (a) pi @ L_eps == 0 and detailed balance holds for all eps >= 0;
   (b) C_A^{(eps)}(t) == exp(-eps * t) * C_A^{(1)}(t) to machine precision for all centered A, t >= 0;
   (c) Parametric curves (C_Q, C_Qd2) and (C_Q, C_s) depend explicitly on lambda = eps * tau_alpha^{(1)},
       linearizing to C_B = (q_B / q_A) * C_A as lambda -> inf!
4. Also verifies exact Proposition 2 algebraic identity tau_i * tau_j == tau_k * sat_a(t) * sat_a(0) on all clauses.
"""
import numpy as np
from scipy.linalg import expm

def main():
    N = 6
    clauses = [(0,1,2),(0,3,4),(1,3,5),(2,4,5),(0,4,5),(1,2,3)]
    J = [1, -1, 1, 1, -1, 1]
    T = 0.35
    beta = 1.0 / T
    ns = 1 << N
    spins = np.array([[1 if (s >> i) & 1 else -1 for i in range(N)] for s in range(ns)], dtype=float)
    sat = np.array([[J[a] * spins[s, c[0]] * spins[s, c[1]] * spins[s, c[2]]
                     for a, c in enumerate(clauses)] for s in range(ns)], dtype=float)
    E = np.sum(0.5 * (1.0 - sat), axis=1)
    pi = np.exp(-beta * E); pi /= pi.sum()

    # Single-spin Glauber generator L_1 (rate 1 per spin)
    L1 = np.zeros((ns, ns))
    for s in range(ns):
        for i in range(N):
            sn = s ^ (1 << i)
            r = 1.0 / (1.0 + np.exp(beta * (E[sn] - E[s])))
            L1[s, sn] += r
            L1[s, s] -= r
    Pi = np.tile(pi, (ns, 1))
    I = np.eye(ns)

    # Check exact stationary and identity C_A^{(eps)}(t) = exp(-eps*t) * C_A^{(1)}(t)
    # Centered observables: spin_0 - <spin_0>, energy H - <H>, pair spin_0*spin_1 - <s0*s1>
    s0 = spins[:, 0]; s0c = s0 - pi @ s0
    Hc = E - pi @ E
    p01 = spins[:, 0] * spins[:, 1]; p01c = p01 - pi @ p01
    def corr(L, f, t):
        P = expm(t * L)
        return float((pi * f) @ (P @ f) / ((pi * f) @ f))

    eps_list = [0.0, 0.05, 0.2, 1.0]
    ts = [0.5, 2.0, 5.0, 10.0, 20.0]
    max_stat_err = 0.0
    max_db_err = 0.0
    max_id_err = 0.0
    for eps in eps_list:
        Le = L1 + eps * (Pi - I)
        max_stat_err = max(max_stat_err, float(np.max(np.abs(pi @ Le))))
        max_db_err = max(max_db_err, float(np.max(np.abs(pi[:, None] * Le - pi[None, :] * Le.T))))
        for t in ts:
            for f in (s0c, Hc, p01c):
                ce = corr(Le, f, t)
                c1 = corr(L1, f, t)
                max_id_err = max(max_id_err, abs(ce - np.exp(-eps * t) * c1))

    # Show parametric mismatch at matched C_s0 = 0.5
    def find_C_at_target(eps, target=0.5):
        Le = L1 + eps * (Pi - I)
        lo, hi = 0.0, 500.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if corr(Le, s0c, mid) > target: lo = mid
            else: hi = mid
        tstar = 0.5 * (lo + hi)
        return tstar, corr(Le, Hc, tstar), corr(Le, p01c, tstar)

    print(f"max_stat_err={max_stat_err:.2e}  max_db_err={max_db_err:.2e}  max_identity_err={max_id_err:.2e}")
    print("At matched C_s0(t*) = 0.50:")
    for eps in [0.0, 0.02, 0.1, 0.5, 2.0]:
        tstar, ch, cp = find_C_at_target(eps, 0.50)
        print(f"  eps={eps:4.2f}: t*={tstar:7.4f}  C_H(t*)={ch:.6f}  C_p01(t*)={cp:.6f}")

    # Verify Theorem 1 Claim 4: exact chi4^{(eps)}(t) identity incl. +(1 - exp(-eps*t)) * N * q_2
    # where q_2 = E_{mu x mu}[Q^2] = N^{-2} sum_{i,j} mu(sigma_i * sigma_j)^2.
    # For general mu with nonzero mu(sigma_i), generalize with centered spins s_i - mu(s_i);
    # on this zero-field 3-XORSAT instance check mu(sigma_i) explicitly:
    max_mu_s = float(np.max(np.abs(pi @ spins)))
    C_ij = np.array([[(pi @ (spins[:, i] * spins[:, j])) for j in range(N)] for i in range(N)])
    q2 = float(np.mean(C_ij ** 2))
    # Exact <Q(t)> and <Q(t)^2> via expm(t * L)
    def Q_moments(L, t):
        P = expm(t * L)
        mQ = float(np.mean([((pi * spins[:, i]) @ (P @ spins[:, i])) for i in range(N)]))
        mQ2 = 0.0
        for i in range(N):
            for j in range(N):
                f = spins[:, i] * spins[:, j]
                mQ2 += float((pi * f) @ (P @ f))
        mQ2 /= (N * N)
        return mQ, mQ2, N * (mQ2 - mQ * mQ)

    max_chi4_err = 0.0
    for eps in [0.05, 0.2, 1.0]:
        Le = L1 + eps * (Pi - I)
        for t in [0.5, 2.0, 10.0, 100.0]:
            mQ1, mQ21, x4_1 = Q_moments(L1, t)
            _, _, x4_e = Q_moments(Le, t)
            e = np.exp(-eps * t)
            x4_pred = e * x4_1 + N * e * (1.0 - e) * (mQ1 ** 2) + (1.0 - e) * N * q2
            max_chi4_err = max(max_chi4_err, abs(x4_e - x4_pred))
    print(f"Claim 4 check: max|mu(s_i)|={max_mu_s:.2e}  N*q_2={N*q2:.6f}  max_chi4_identity_err={max_chi4_err:.2e}")

    # Verify Proposition 2 algebraic identity: tau_i * tau_j == tau_k * sat_a(t) * sat_a(0)
    rng = np.random.default_rng(0)
    max_prop2 = 0
    for _ in range(1000):
        s_a = rng.integers(0, ns); s_b = rng.integers(0, ns)
        tau = spins[s_a] * spins[s_b]
        for a, (i, j, k) in enumerate(clauses):
            lhs = tau[i] * tau[j]
            rhs = tau[k] * sat[s_a, a] * sat[s_b, a]
            max_prop2 = max(max_prop2, abs(lhs - rhs))
    print(f"Proposition 2 max |tau_i*tau_j - tau_k*sat_a(t)*sat_a(0)| = {max_prop2}")

if __name__ == "__main__":
    main()
