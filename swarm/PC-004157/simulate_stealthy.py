#!/usr/bin/env python3
"""
Direct canonical HMC & L-BFGS numerical tests for PC-004157.

Tests:
  1. Pinned two-replica canonical HMC in d = 2, 4, 6 (with center-of-mass subtracted),
     measuring yt = K^2/(d*(N-1)) <|r_a - r_0 - ubar_a|^2>, y12 = K^2/(d*(N-1)) <|r_1 - r_2 - ubar_12|^2>,
     excess kurtosis of y12 (unimodality / no RSB check), and comparing with:
       - exact finite-d shell theory: eps_hat = 2/y - (2*chi/M) sum_m k2_m / (exp(k2_m y/2) - 1), yt = y/2,
       - exact d -> inf theory:       eps_hat = 2/y - 2*chi / (exp(y/2) - 1), yt = y/2.
     Includes convergence table across T, N (with one larger N beyond the baseline),
     and trajectory length (2x steps).
  2. Unpinned two-replica canonical HMC at high chi (chi ~ 0.36-0.42 in d = 2, 4, 6),
     starting from identical ground-state configurations to test for caging / glass arrest.
  3. Constraint Gram/Hessian spectrum H = (2/K^2) J J^T moments (m1..m4) and lambda_min
     across d = 2, 3, 4, 6, 8 (including high chi ~ 0.35-0.41) vs exact finite-d Poisson-S=1
     formula and Marchenko-Pastur law [(1 - sqrt(2*chi))^2, (1 + sqrt(2*chi))^2].
  4. Canonical T -> 0 pair statistics:
       - d = 1 S(k > K) vs 1 + chi*alpha(k; K) (and vs 1 + 2*chi*alpha(k; K)),
       - d = 2, 4, 6 canonical HMC g2(r) vs exp(-w_exact(r)) and 1 - w_exact(r).
"""

import json
import math
import time
import numpy as np
from scipy.optimize import brentq, minimize
from scipy.special import gamma as gamma_fn, jv


def make_kvecs(d, L, K):
    """Enumerate integer reciprocal vectors 0 < |k| <= K keeping one from each {k, -k}."""
    ks = []
    r2max = (K * L / (2.0 * math.pi)) ** 2 + 1e-12
    def rec(dim, cur, r2_rem):
        if dim == d:
            for v in cur:
                if v != 0:
                    if v > 0:
                        ks.append(tuple(cur))
                    return
            return
        m = int(math.floor(math.sqrt(max(0.0, r2_rem))))
        for v in range(-m, m + 1):
            cur.append(v)
            rec(dim + 1, cur, r2_rem - v * v)
            cur.pop()
    rec(0, [], r2max)
    return (2.0 * math.pi / L) * np.array(ks, dtype=float)


def pred_shell_y(k2_arr, chi, eps_hat):
    """Solve eps_hat = 2/y - (2*chi) * mean(k2 / (exp(k2*y/2) - 1))."""
    def f(y):
        z = np.minimum(0.5 * k2_arr * y, 500.0)
        return 2.0 / y - 2.0 * chi * float(np.mean(k2_arr / np.expm1(z))) - eps_hat
    y = brentq(f, 1e-6, 1e4)
    return float(y), float(0.5 * y)


def minimize_ground_state(kvecs, N, d, L, rng):
    r0 = rng.uniform(0.0, L, size=(N, d))
    def fg(x):
        r = x.reshape(N, d)
        ang = r @ kvecs.T
        cs = np.cos(ang); sn = np.sin(ang)
        A = cs.sum(axis=0); B = sn.sum(axis=0)
        val = 0.5 * (A @ A + B @ B) / N
        g = (((-sn * A + cs * B) / N) @ kvecs).ravel()
        return float(val), g
    res = minimize(fg, r0.ravel(), jac=True, method="L-BFGS-B",
                   options={"gtol": 1e-13, "ftol": 1e-30, "maxiter": 2500})
    return res.x.reshape(N, d), float(res.fun)


def blocking_se(x, n_blocks=16):
    """Block-averaged standard error (accounts for autocorrelation)."""
    x = np.asarray(x, dtype=float)
    n = len(x) // n_blocks
    if n < 2:
        return float(np.std(x, ddof=1) / math.sqrt(max(1, len(x))))
    bmeans = x[:n * n_blocks].reshape(n_blocks, n).mean(axis=1)
    return float(np.std(bmeans, ddof=1) / math.sqrt(n_blocks))


def run_hmc_two_replica(kvecs, r_ref, N, d, K, eps_hat, T, n_burn, n_steps, sample_every, rng,
                        dt_factor=0.35, n_leap=8, remove_cm=True, init_identical=True, L=1.0):
    """Run two independent canonical HMC replicas pinned to r_ref (or unpinned if eps_hat=0)."""
    eps = eps_hat * (K ** 2)
    dt = dt_factor / K
    v_s = math.sqrt(T)

    def fg(x):
        r = x.reshape(N, d)
        ang = r @ kvecs.T
        cs = np.cos(ang); sn = np.sin(ang)
        A = cs.sum(axis=0); B = sn.sum(axis=0)
        val = 0.5 * (A @ A + B @ B) / N
        g = ((-sn * A + cs * B) / N) @ kvecs
        if eps > 0.0:
            dr = r - r_ref
            if remove_cm:
                dr = dr - dr.mean(axis=0, keepdims=True)
            val += 0.5 * eps * T * float(np.sum(dr * dr))
            g = g + eps * T * dr
        return float(val), g.ravel()

    x1 = r_ref.ravel().copy()
    if init_identical:
        x2 = r_ref.ravel().copy()
    else:
        x2, _ = minimize_ground_state(kvecs, N, d, L, rng)
        x2 = x2.ravel()
    E1, g1 = fg(x1)
    E2, g2 = fg(x2)
    acc1 = acc2 = 0
    yt1_list = []; yt2_list = []; y12_list = []; s_mean_list = []

    def step_one(x, E, g):
        p = rng.normal(0.0, v_s, size=N * d)
        K0 = 0.5 * float(p @ p)
        xn, pn, gn = x.copy(), p.copy(), g.copy()
        for _ in range(n_leap):
            pn -= 0.5 * dt * gn
            xn += dt * pn
            En, gn = fg(xn)
            pn -= 0.5 * dt * gn
        K1 = 0.5 * float(pn @ pn)
        dH = (En - E + K1 - K0) / T
        if dH < 0.0 or rng.random() < math.exp(-dH):
            return xn, En, gn, 1
        return x, E, g, 0

    for st in range(n_burn + n_steps):
        x1, E1, g1, a1 = step_one(x1, E1, g1)
        x2, E2, g2, a2 = step_one(x2, E2, g2)
        acc1 += a1; acc2 += a2
        if st >= n_burn and (st - n_burn) % sample_every == 0:
            r1 = x1.reshape(N, d)
            r2 = x2.reshape(N, d)
            u1 = r1 - r_ref
            u2 = r2 - r_ref
            u12 = r1 - r2
            if remove_cm:
                u1 = u1 - u1.mean(axis=0, keepdims=True)
                u2 = u2 - u2.mean(axis=0, keepdims=True)
                u12 = u12 - u12.mean(axis=0, keepdims=True)
            norm = (K ** 2) / (d * (N - 1))
            yt1_list.append(norm * float(np.sum(u1 * u1)))
            yt2_list.append(norm * float(np.sum(u2 * u2)))
            y12_list.append(norm * float(np.sum(u12 * u12)))
            # Mean S(k) for constrained modes
            ang1 = r1 @ kvecs.T
            S1 = (np.cos(ang1).sum(axis=0) ** 2 + np.sin(ang1).sum(axis=0) ** 2) / N
            s_mean_list.append(float(S1.mean()))

    yt_all = np.concatenate([yt1_list, yt2_list])
    y12_arr = np.array(y12_list)
    mu = float(y12_arr.mean())
    sig = float(y12_arr.std(ddof=1))
    kurt = float(np.mean(((y12_arr - mu) / max(sig, 1e-12)) ** 4) - 3.0)
    return {
        "acc": float(0.5 * (acc1 + acc2) / (n_burn + n_steps)),
        "yt_mean": float(yt_all.mean()),
        "yt_se": blocking_se(np.array(yt1_list) * 0.5 + np.array(yt2_list) * 0.5),
        "y12_mean": mu,
        "y12_se": blocking_se(y12_arr),
        "y12_std": sig,
        "y12_excess_kurt": kurt,
        "S_constrained_mean": float(np.mean(s_mean_list)),
        "y12_trace_end": float(y12_arr[-max(1, len(y12_arr)//5):].mean()),
        "y12_trace_start": float(y12_arr[:max(1, len(y12_arr)//5)].mean()),
    }


def test_pinned_and_convergence():
    """Test 1: Pinned two-replica canonical HMC across d=2,4,6 + T, N, steps convergence."""
    rng = np.random.default_rng(101)
    L = 1.0
    main_runs = []
    # Main runs across d=2, 4, 6 (including higher chi ~ 0.37-0.42!)
    configs = [
        (2, 60, 3.6, [0.5, 1.0, 2.0, 5.0]),
        (4, 40, 2.0, [0.5, 1.0, 2.0, 5.0]),
        (4, 52, 2.15, [0.5, 1.0, 2.0]),
        (6, 35, 1.45, [0.5, 1.0, 2.0, 5.0]),
        (6, 26, 1.45, [0.5, 1.0, 2.0]), # Wait: M=36, d*(N-1)=150 -> chi=0.24
    ]
    # Also add high-chi d=6: M=36, N=16 -> d*(N-1)=90, chi=0.40! (and larger N=28? M=66?)
    # Check d=6 K_box=1.45: M=36! For N=16, chi=36/90=0.40!
    # Check d=4 K_box=2.0: M=44! For N=29, chi=44/112=0.3929!
    # Check d=2 K_box=3.6: M=18! For N=23, chi=18/44=0.4091!
    configs = [
        (2, 60, 3.6, [0.5, 1.0, 2.0, 5.0]),
        (2, 23, 3.6, [0.5, 1.0, 2.0]),
        (4, 40, 2.0, [0.5, 1.0, 2.0, 5.0]),
        (4, 29, 2.0, [0.5, 1.0, 2.0]),
        (6, 35, 1.45, [0.5, 1.0, 2.0, 5.0]),
        (6, 16, 1.45, [0.5, 1.0, 2.0]),
    ]
    for d, N, K_box, eps_list in configs:
        K = 2.0 * math.pi * K_box
        kvecs = make_kvecs(d, L, K)
        M = len(kvecs)
        chi = M / (d * (N - 1))
        k2 = (kvecs ** 2).sum(axis=1) / (K ** 2)
        r_ref, phi0 = minimize_ground_state(kvecs, N, d, L, rng)
        for eps_hat in eps_list:
            res = run_hmc_two_replica(kvecs, r_ref, N, d, K, eps_hat, T=0.005,
                                      n_burn=3000, n_steps=10000, sample_every=10, rng=rng)
            y_fd, yt_fd = pred_shell_y(k2, chi, eps_hat)
            y_inf, yt_inf = pred_shell_y(np.ones(1), chi, eps_hat)
            row = {
                "d": d, "N": N, "M": M, "chi": chi, "k2_mean": float(k2.mean()),
                "eps_hat": eps_hat, "T": 0.005, "phi0": phi0,
                "yt_fd": yt_fd, "y_fd": y_fd, "yt_inf": yt_inf, "y_inf": y_inf,
                **res,
            }
            main_runs.append(row)
            print(f"PIN d={d} N={N:2d} M={M:2d} chi={chi:.4f} eps={eps_hat:3.1f} | "
                  f"yt={res['yt_mean']:.4f}+-{res['yt_se']:.4f} (fd:{yt_fd:.4f}, inf:{yt_inf:.4f}) | "
                  f"y12={res['y12_mean']:.4f}+-{res['y12_se']:.4f} (fd:{y_fd:.4f}) kurt={res['y12_excess_kurt']:+.2f}")

    # Convergence table on d=6, M=36, eps_hat=1.0: vary T, N (35 -> 70 with K_box=1.8 -> wait, keep chi fixed by using 2*M or same box? Scaling N at fixed chi in d=6: M=36->72 or compare N=16->32? Let's check exact lattice shells in d=6: K_box=1.45 has M=36 (1^2*6 + 2*C(6,2)=6+30=36), K_box=1.75 has 36 + 20*4 = 116!).
    # So do N-convergence in d=4 (K_box=2.0 M=44 N=40 chi=0.282, vs K_box=2.3 M=88? Let's check M!) AND in d=2 (exact 2x scaling: N=40,60,120 with matching chi!) AND T/steps convergence in d=6!
    conv_T = []
    K = 2.0 * math.pi * 1.45
    kvecs = make_kvecs(6, L, K); M = len(kvecs); N = 35; chi = M / (6 * (N - 1))
    k2 = (kvecs ** 2).sum(axis=1) / (K ** 2)
    r_ref, _ = minimize_ground_state(kvecs, N, 6, L, rng)
    y_fd, yt_fd = pred_shell_y(k2, chi, 1.0)
    for T, n_burn, n_steps in [(0.02, 3000, 10000), (0.005, 3000, 10000), (0.002, 4000, 14000), (0.005, 6000, 20000)]:
        res = run_hmc_two_replica(kvecs, r_ref, N, 6, K, eps_hat=1.0, T=T,
                                  n_burn=n_burn, n_steps=n_steps, sample_every=10, rng=rng)
        conv_T.append({"d": 6, "N": N, "M": M, "chi": chi, "eps_hat": 1.0, "T": T,
                       "n_steps": n_steps, "yt_fd": yt_fd, "y_fd": y_fd, **res})
        print(f"CONV-T d=6 T={T:.3f} steps={n_steps:5d} | yt={res['yt_mean']:.4f}+-{res['yt_se']:.4f} (fd:{yt_fd:.4f}) y12={res['y12_mean']:.4f}+-{res['y12_se']:.4f}")

    # Convergence in N (fixed d=4, similar chi ~ 0.28, scaling M and N up, including larger N beyond 40!)
    conv_N = []
    for N_t, K_box_t in [(28, 1.75), (40, 2.0), (80, 2.46)]:
        Kt = 2.0 * math.pi * K_box_t
        kv = make_kvecs(4, L, Kt); Mt = len(kv); chit = Mt / (4 * (N_t - 1))
        k2t = (kv ** 2).sum(axis=1) / (Kt ** 2)
        rr, _ = minimize_ground_state(kv, N_t, 4, L, rng)
        y_f, yt_f = pred_shell_y(k2t, chit, 1.0)
        ns = 10000 if N_t <= 40 else 6000
        res = run_hmc_two_replica(kv, rr, N_t, 4, Kt, eps_hat=1.0, T=0.005,
                                  n_burn=2500, n_steps=ns, sample_every=10, rng=rng)
        conv_N.append({"d": 4, "N": N_t, "M": Mt, "chi": chit, "k2_mean": float(k2t.mean()),
                       "eps_hat": 1.0, "yt_fd": yt_f, "y_fd": y_f, "yt_inf": pred_shell_y(np.ones(1), chit, 1.0)[1], **res})
        print(f"CONV-N d=4 N={N_t:2d} M={Mt:3d} chi={chit:.4f} | yt={res['yt_mean']:.4f}+-{res['yt_se']:.4f} (fd:{yt_f:.4f}) y12={res['y12_mean']:.4f}+-{res['y12_se']:.4f}")

    return {"main_runs": main_runs, "conv_T_d6": conv_T, "conv_N_d4": conv_N}


def test_unpinned_ergodicity():
    """Test 2: Unpinned canonical HMC at high chi ~ 0.35-0.41 in d=2, 4, 6.
    Start two replicas from the SAME ground state; verify y12(t) grows freely to liquid box scale."""
    rng = np.random.default_rng(202)
    L = 1.0
    out = []
    for d, N, K_box in [(2, 23, 3.6), (4, 29, 2.0), (6, 16, 1.45)]:
        K = 2.0 * math.pi * K_box
        kvecs = make_kvecs(d, L, K); M = len(kvecs); chi = M / (d * (N - 1))
        r_ref, _ = minimize_ground_state(kvecs, N, d, L, rng)
        # Expected ideal-gas periodic-box MSD (unwrapped grows linearly in time; wrapped saturates at L^2/6 per coord)
        # Here we track unwrapped y12(t): grows freely without a glass plateau!
        res = run_hmc_two_replica(kvecs, r_ref, N, d, K, eps_hat=0.0, T=0.005,
                                  n_burn=0, n_steps=8000, sample_every=20, rng=rng, init_identical=True)
        row = {"d": d, "N": N, "M": M, "chi": chi, "box_scale_y": (K ** 2) * (L ** 2) / 6.0, **res}
        out.append(row)
        print(f"UNPIN d={d} N={N:2d} M={M:2d} chi={chi:.4f} | y12_start={res['y12_trace_start']:.2f} -> y12_end={res['y12_trace_end']:.2f} (box_y={row['box_scale_y']:.1f}, acc={res['acc']:.3f})")
    return out


def test_hessian_spectrum():
    """Test 3: Constraint Gram matrix H = (2/K^2) J J^T moments m1..m4 and lambda_min vs
    exact finite-d Poisson-S=1 formula and Marchenko-Pastur law."""
    rng = np.random.default_rng(303)
    L = 1.0
    out = []
    cases = [
        (2, 120, 4.5), (2, 46, 4.5),
        (3, 120, 2.8),
        (4, 100, 2.1), (4, 30, 2.0),
        (6, 80, 1.5),  (6, 17, 1.45),
        (8, 80, 1.5),  (8, 22, 1.5),
    ]
    for d, N, K_box in cases:
        K = 2.0 * math.pi * K_box
        kvecs = make_kvecs(d, L, K); M = len(kvecs); chi = M / (d * (N - 1))
        if chi >= 0.48:
            continue
        k2 = (kvecs ** 2).sum(axis=1) / (K ** 2)
        kall = np.vstack([kvecs, -kvecs])
        dots = (kall @ kall.T) / (K ** 2)
        diff = kall[:, None, :] - kall[None, :, :]
        dnorm = np.sqrt((diff ** 2).sum(axis=-1))
        mask = dnorm > K + 1e-9
        m1_ex = float(k2.mean())
        m2_ex = float((k2 ** 2).mean() + (dots[mask] ** 2).sum() / (2 * M * N))
        n_cfg = 4 if N <= 80 else 3
        evs = []
        for _ in range(n_cfg):
            r, _ = minimize_ground_state(kvecs, N, d, L, rng)
            ang = r @ kvecs.T; cs = np.cos(ang); sn = np.sin(ang)
            JA = np.einsum("nm,md->mnd", -sn, kvecs).reshape(M, N * d) / math.sqrt(N)
            JB = np.einsum("nm,md->mnd", cs, kvecs).reshape(M, N * d) / math.sqrt(N)
            J = np.vstack([JA, JB])
            ev = np.linalg.eigvalsh((2.0 / (K ** 2)) * (J @ J.T))
            evs.append(ev)
        ev_all = np.concatenate(evs)
        gamma_mp = 2.0 * chi
        row = {
            "d": d, "N": N, "M": M, "chi": chi, "n_cfg": n_cfg,
            "m1_obs": float(ev_all.mean()), "m1_k2": m1_ex,
            "m2_obs": float((ev_all ** 2).mean()), "m2_exact_S1": m2_ex,
            "m2_MP": float(1.0 + gamma_mp),
            "m3_obs": float((ev_all ** 3).mean()), "m3_MP": float(1.0 + 3.0 * gamma_mp + gamma_mp ** 2),
            "lmin_obs": float(ev_all.min()), "lmin_MP": float((1.0 - math.sqrt(gamma_mp)) ** 2),
            "lmax_obs": float(ev_all.max()), "lmax_MP": float((1.0 + math.sqrt(gamma_mp)) ** 2),
        }
        out.append(row)
        print(f"HESS d={d} N={N:3d} M={M:2d} chi={chi:.4f} | m1={row['m1_obs']:.4f} m2={row['m2_obs']:.4f}(S1:{m2_ex:.4f},MP:{row['m2_MP']:.4f}) lmin={row['lmin_obs']:.4f}(MP:{row['lmin_MP']:.4f})")
    return out


def w_exact(r, K, d, chi):
    x = K * r
    out = np.empty_like(x, dtype=float)
    small = x < 1e-3
    out[small] = 2.0 * d * chi * (1.0 - (x[small] ** 2) / (2.0 * (d + 2)))
    xs = x[~small]
    out[~small] = 2.0 * d * chi * gamma_fn(1.0 + 0.5 * d) * ((2.0 / xs) ** (0.5 * d)) * jv(0.5 * d, xs)
    return out


def test_pair_stats():
    """Test 4: Canonical HMC d=1 S(k>K) (confirming 1 + chi*alpha, not 1 + 2*chi*alpha)
    and d=2, 4, 6 canonical HMC g2(r) vs exp(-w(r)) and 1 - w(r)."""
    rng = np.random.default_rng(404)
    # 4a. d=1 S(k > K) via canonical HMC at T = 0.005
    d1_out = []
    for N, M in [(80, 4), (80, 8), (80, 12)]:
        ks = np.arange(1, M + 1, dtype=float)
        ks_meas = np.arange(1, 2 * M + 4, dtype=float)
        x = rng.uniform(0.0, 2.0 * math.pi, size=N)
        def fg(xv):
            ang = np.outer(xv, ks); cs = np.cos(ang); sn = np.sin(ang)
            A = cs.sum(axis=0); B = sn.sum(axis=0)
            return 0.5 * float(A @ A + B @ B) / N, ((-sn * A + cs * B) @ ks) / N
        x = minimize(fg, x, jac=True, method="L-BFGS-B", options={"gtol": 1e-13, "ftol": 1e-30}).x % (2.0 * math.pi)
        T = 0.005; dt = 0.45 / M; n_leap = 10; v_s = math.sqrt(T)
        E, g = fg(x)
        n_burn = 10000; n_steps = 60000; every = 10
        S_list = []; acc = 0
        for st in range(n_burn + n_steps):
            p = rng.normal(0.0, v_s, size=N)
            K0 = 0.5 * float(p @ p)
            xn, pn, gn = x.copy(), p.copy(), g.copy()
            for _ in range(n_leap):
                pn -= 0.5 * dt * gn; xn += dt * pn; En, gn = fg(xn); pn -= 0.5 * dt * gn
            K1 = 0.5 * float(pn @ pn)
            dH = (En - E + K1 - K0) / T
            if dH < 0.0 or rng.random() < math.exp(-dH):
                x, E, g = xn % (2.0 * math.pi), En, gn; acc += 1
            if st >= n_burn and (st - n_burn) % every == 0:
                ang = np.outer(x, ks_meas)
                S_list.append((np.cos(ang).sum(axis=0) ** 2 + np.sin(ang).sum(axis=0) ** 2) / N)
        S_arr = np.array(S_list)
        S_mean = S_arr.mean(axis=0)
        S_se = np.array([blocking_se(S_arr[:, j]) for j in range(S_arr.shape[1])])
        chi = M / (N - 1)
        k_check = np.arange(M + 1, 2 * M + 1)
        alpha_k = 1.0 - k_check / (2.0 * M)
        p1 = 1.0 + chi * alpha_k
        p2 = 1.0 + 2.0 * chi * alpha_k
        obs_k = S_mean[M:2 * M]; se_k = S_se[M:2 * M]
        chi2_1 = float(np.sum(((obs_k - p1) / se_k) ** 2))
        chi2_2 = float(np.sum(((obs_k - p2) / se_k) ** 2))
        d1_out.append({
            "N": N, "M": M, "chi": chi, "T": T, "acc": acc / (n_burn + n_steps),
            "S_constrained_mean": float(S_mean[:M].mean()),
            "k_unconstrained": k_check.tolist(),
            "S_obs": obs_k.tolist(), "S_se": se_k.tolist(),
            "pred_1_chi_alpha": p1.tolist(), "pred_2_chi_alpha": p2.tolist(),
            "chi2_pred1": chi2_1, "chi2_pred2": chi2_2,
        })
        print(f"D1-SK N={N} M={M:2d} chi={chi:.4f} | chi2(1+chi*a)={chi2_1:.2f} vs chi2(1+2chi*a)={chi2_2:.2f} (dof={M}) | S(K+1)={obs_k[0]:.4f}+-{se_k[0]:.4f} (p1:{p1[0]:.4f}, p2:{p2[0]:.4f})")

    # 4b. Canonical HMC g2(r) in d = 2, 4, 6 vs exp(-w_exact(r)) and 1 - w_exact(r)
    gd_out = []
    for d, N, K_box in [(2, 80, 4.0), (4, 50, 2.0), (6, 40, 1.45)]:
        L = 1.0; K = 2.0 * math.pi * K_box
        kvecs = make_kvecs(d, L, K); M = len(kvecs); chi = M / (d * (N - 1))
        r, _ = minimize_ground_state(kvecs, N, d, L, rng)
        T = 0.005; dt = 0.35 / K; n_leap = 8; v_s = math.sqrt(T)
        def fg_d(xv):
            rr = xv.reshape(N, d); ang = rr @ kvecs.T; cs = np.cos(ang); sn = np.sin(ang)
            A = cs.sum(axis=0); B = sn.sum(axis=0)
            return 0.5 * float(A @ A + B @ B) / N, (((-sn * A + cs * B) / N) @ kvecs).ravel()
        xv = r.ravel(); E, g = fg_d(xv)
        v_d = (math.pi ** (0.5 * d)) / gamma_fn(1.0 + 0.5 * d)
        r_bins = np.linspace(0.0, 0.45, 25)
        hist = np.zeros(len(r_bins) - 1)
        iu = np.triu_indices(N, k=1)
        n_burn = 4000; n_steps = 12000; every = 40; n_samp = 0
        for st in range(n_burn + n_steps):
            p = rng.normal(0.0, v_s, size=N * d)
            K0 = 0.5 * float(p @ p)
            xn, pn, gn = xv.copy(), p.copy(), g.copy()
            for _ in range(n_leap):
                pn -= 0.5 * dt * gn; xn += dt * pn; En, gn = fg_d(xn); pn -= 0.5 * dt * gn
            K1 = 0.5 * float(pn @ pn)
            dH = (En - E + K1 - K0) / T
            if dH < 0.0 or rng.random() < math.exp(-dH):
                xv, E, g = xn, En, gn
            if st >= n_burn and (st - n_burn) % every == 0:
                rr = xv.reshape(N, d) % L
                diff = rr[:, None, :] - rr[None, :, :]
                diff -= np.round(diff / L) * L
                dist = np.sqrt((diff ** 2).sum(axis=-1))
                h, _ = np.histogram(dist[iu], bins=r_bins)
                hist += h; n_samp += 1
        shell_vol = v_d * (r_bins[1:] ** d - r_bins[:-1] ** d) / (L ** d)
        g2 = hist / (n_samp * 0.5 * N * (N - 1) * shell_vol)
        rc = 0.5 * (r_bins[1:] + r_bins[:-1])
        w_rc = w_exact(rc, K, d, chi)
        good = (hist >= 25) & (rc * K < 10.0)
        rows = []
        for i in np.where(good)[0][:8]:
            rows.append({
                "Kr": float(rc[i] * K), "g2": float(g2[i]),
                "exp_neg_w": float(math.exp(-w_rc[i])), "one_minus_w": float(1.0 - w_rc[i]),
                "counts": int(hist[i]),
            })
        gd_out.append({"d": d, "N": N, "M": M, "chi": chi, "two_d_chi": 2.0 * d * chi,
                       "exp_neg_2dchi": float(math.exp(-2.0 * d * chi)), "bins": rows})
        print(f"G2 d={d} N={N} M={M} chi={chi:.4f} (2dchi={2*d*chi:.2f}): first bin Kr={rows[0]['Kr']:.2f} g2={rows[0]['g2']:.4f} exp(-w)={rows[0]['exp_neg_w']:.4f} 1-w={rows[0]['one_minus_w']:.4f}")
    return {"d1_Sk": d1_out, "gd_g2": gd_out}


def main():
    t0 = time.time()
    out = {
        "pinned_fp": test_pinned_and_convergence(),
        "unpinned_ergodicity": test_unpinned_ergodicity(),
        "hessian_spectrum": test_hessian_spectrum(),
        "pair_stats": test_pair_stats(),
        "runtime_sec": None,
    }
    out["runtime_sec"] = round(time.time() - t0, 2)
    with open("submission/PC-004157/sim_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved submission/PC-004157/sim_results.json in {out['runtime_sec']} s")


if __name__ == "__main__":
    main()
