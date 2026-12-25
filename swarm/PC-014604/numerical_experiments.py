#!/usr/bin/env python3
"""Numerical experiments and mpmath Newton-Kantorovich certification for PC-014604.

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    <path> submission/PC-014604/numerical_experiments.py
"""
import json
import math
import os
import numpy as np
import mpmath as mp
from scipy.stats import unitary_group


def L_star(n, d):
    return math.ceil((2 * n * d - d * d - 1) / (n - 1))


def dft(m):
    j = np.arange(m)
    return np.exp(-2j * np.pi * np.outer(j, j) / m) / np.sqrt(m)


def forward_only(V, th, Sin):
    X = V[:, Sin].copy()
    for l in range(th.shape[0]):
        X = V @ (np.exp(1j * th[l])[:, None] * X)
    return X


def forward_and_J(V, th, Sin, d):
    L, n = th.shape
    ph_all = np.exp(1j * th)
    pref = [None] * L
    X = V[:, Sin].copy()
    for l in range(L):
        pref[l] = X
        X = V @ (ph_all[l][:, None] * X)
    suff = [None] * L
    S = V.copy()
    for l in range(L - 1, -1, -1):
        suff[l] = S
        S = (S * ph_all[l][None, :]) @ V
    J_c = np.empty((n * d, L * n), dtype=complex)
    for l in range(L):
        A = suff[l] * (1j * ph_all[l])[None, :]
        B = pref[l]
        T = A[:, :, None] * B[None, :, :]
        J_c[:, l * n:(l + 1) * n] = T.transpose(0, 2, 1).reshape(n * d, n)
    return X, np.vstack([J_c.real, J_c.imag])


def solve_LM(V, L, T, Sin, Sout, rng, n_restarts=15, max_iter=100, tol=1e-12):
    n = V.shape[0]
    d = T.shape[0]
    Y = np.zeros((n, d), dtype=complex)
    Y[Sout, :] = T
    yv = np.concatenate([Y.real.ravel(), Y.imag.ravel()])
    best = (1e9, None, None, -1)
    for r in range(n_restarts):
        th = rng.uniform(0, 2 * np.pi, size=(L, n))
        lam = 1e-3
        X, J = forward_and_J(V, th, Sin, d)
        rv = np.concatenate([X.real.ravel(), X.imag.ravel()]) - yv
        err = float(np.linalg.norm(rv))
        for _ in range(max_iter):
            if err < tol:
                break
            A = J.T @ J + lam * np.eye(L * n)
            g = J.T @ rv
            try:
                step = -np.linalg.solve(A, g)
            except np.linalg.LinAlgError:
                lam *= 10.0
                continue
            tn = th + step.reshape(L, n)
            Xn = forward_only(V, tn, Sin)
            rn = np.concatenate([Xn.real.ravel(), Xn.imag.ravel()]) - yv
            en = float(np.linalg.norm(rn))
            if en < err:
                th, err = tn, en
                lam = max(lam * 0.25, 1e-15)
                X, J = forward_and_J(V, th, Sin, d)
                rv = np.concatenate([X.real.ravel(), X.imag.ravel()]) - yv
            else:
                lam = min(lam * 5.0, 1e7)
                if lam >= 1e7:
                    break
        if err < best[0]:
            best = (err, th, J, r)
        if err < tol:
            break
    s = np.linalg.svd(best[2], compute_uv=False)
    dim_st = 2 * n * d - d * d
    smin = float(s[min(dim_st, len(s)) - 1])
    return best[0], best[1], best[3], smin, float(s[0])


def mp_project_unitary(U_np):
    """Project a complex numpy matrix onto U(n) at current mpmath precision via polar Newton."""
    n = U_np.shape[0]
    U = mp.matrix([[mp.mpc(float(U_np[r, c].real), float(U_np[r, c].imag)) for c in range(n)] for r in range(n)])
    tol = mp.mpf(10) ** (-(mp.mp.dps - 5))
    for _ in range(6):
        Uh_inv = (U.H) ** (-1)
        U = mp.mpf("0.5") * (U + Uh_inv)
        err = max(abs((U.H * U - mp.eye(n))[i, j]) for i in range(n) for j in range(n))
        if err < tol:
            break
    return U


def mp_forward_and_J(V_mp, th_mp, Sin, d):
    """High-precision mpmath evaluation of Psi_V(th) and real Jacobian J (fast list ops)."""
    L = len(th_mp)
    n = V_mp.rows
    V_l = [[V_mp[r, c] for c in range(n)] for r in range(n)]
    ph = [[mp.expj(th_mp[l][k]) for k in range(n)] for l in range(L)]
    pref = []
    X = [[V_l[r][Sin[c]] for c in range(d)] for r in range(n)]
    for l in range(L):
        pref.append(X)
        DX = [[ph[l][r] * X[r][c] for c in range(d)] for r in range(n)]
        X = [[sum(V_l[r][m] * DX[m][c] for m in range(n)) for c in range(d)] for r in range(n)]
    suff = [None] * L
    S = [row[:] for row in V_l]
    for l in range(L - 1, -1, -1):
        suff[l] = S
        SD = [[S[r][m] * ph[l][m] for m in range(n)] for r in range(n)]
        S = [[sum(SD[r][m] * V_l[m][c] for m in range(n)) for c in range(n)] for r in range(n)]
    J_cols = []
    for l in range(L):
        Sl = suff[l]
        Pl = pref[l]
        for k in range(n):
            fac = 1j * ph[l][k]
            re_col = [mp.mpf(0)] * (2 * n * d)
            for r in range(n):
                sv = fac * Sl[r][k]
                for c in range(d):
                    val = sv * Pl[k][c]
                    idx = r * d + c
                    re_col[idx] = val.real
                    re_col[n * d + idx] = val.imag
            J_cols.append(re_col)
    X_mp = mp.matrix(X)
    return X_mp, J_cols


def mp_certify_solution(V_np, T_np, th_np, Sin, Sout, dps=45):
    """Refine to ~1e-40 in mpmath and compute rigorous Newton-Kantorovich certificate!"""
    with mp.workdps(dps):
        n = V_np.shape[0]
        d = T_np.shape[0]
        L = th_np.shape[0]
        dim_st = 2 * n * d - d * d
        V_mp = mp_project_unitary(V_np)
        T_mp = mp_project_unitary(T_np)
        Y_mp = mp.zeros(n, d)
        for r in range(d):
            for c in range(d):
                Y_mp[Sout[r], c] = T_mp[r, c]
        u_err = max(abs((V_mp.H * V_mp - mp.eye(n))[i, j]) for i in range(n) for j in range(n))
        t_err = max(abs((T_mp.H * T_mp - mp.eye(d))[i, j]) for i in range(d) for j in range(d))
        Q_Y_mp = _mp_stiefel_tangent_basis(Y_mp, n, d)  # (2nd, dim_st), computed ONCE
        Q_rows = [[Q_Y_mp[i, j] for i in range(2 * n * d)] for j in range(dim_st)]
        # Exploit sparsity of Q_Y! Store nonzero entries per tangent vector.
        Q_nz = [[(i, Q_rows[j][i]) for i in range(2 * n * d) if Q_rows[j][i] != 0] for j in range(dim_st)]

        th_mp = [[mp.mpf(float(th_np[l, k])) for k in range(n)] for l in range(L)]
        for it in range(3):
            X_mp, J_cols = mp_forward_and_J(V_mp, th_mp, Sin, d)
            rv = [mp.mpf(0)] * (2 * n * d)
            for r in range(n):
                for c in range(d):
                    diff = X_mp[r, c] - Y_mp[r, c]
                    idx = r * d + c
                    rv[idx] = diff.real
                    rv[n * d + idx] = diff.imag
            err = mp.sqrt(sum(v * v for v in rv))
            if err < mp.mpf("1e-35"):
                break
            # Jg = Q_Y^T J (dim_st x L*n) using Q_nz
            Jg_l = [[sum(qval * J_cols[col][idx] for idx, qval in Q_nz[j]) for col in range(L * n)] for j in range(dim_st)]
            rg_l = [sum(qval * rv[idx] for idx, qval in Q_nz[j]) for j in range(dim_st)]
            # Build symmetric G = Jg Jg^T
            G = mp.zeros(dim_st, dim_st)
            for i in range(dim_st):
                ri = Jg_l[i]
                for j in range(i, dim_st):
                    val = sum(ri[c] * Jg_l[j][c] for c in range(L * n))
                    G[i, j] = val
                    G[j, i] = val
            w = mp.lu_solve(G, mp.matrix([-x for x in rg_l]))
            for col in range(L * n):
                step_c = sum(Jg_l[i][col] * w[i] for i in range(dim_st))
                th_mp[col // n][col % n] += step_c

        # Final rigorous certification!
        X_mp, J_cols = mp_forward_and_J(V_mp, th_mp, Sin, d)
        rv = [mp.mpf(0)] * (2 * n * d)
        for r in range(n):
            for c in range(d):
                diff = X_mp[r, c] - Y_mp[r, c]
                idx = r * d + c
                rv[idx] = diff.real
                rv[n * d + idx] = diff.imag
        res_F = mp.sqrt(sum(v * v for v in rv))
        Jg_l = [[sum(qval * J_cols[col][idx] for idx, qval in Q_nz[j]) for col in range(L * n)] for j in range(dim_st)]
        rg_l = [sum(qval * rv[idx] for idx, qval in Q_nz[j]) for j in range(dim_st)]
        rg_norm = mp.sqrt(sum(x * x for x in rg_l))
        G = mp.zeros(dim_st, dim_st)
        for i in range(dim_st):
            ri = Jg_l[i]
            for j in range(i, dim_st):
                val = sum(ri[c] * Jg_l[j][c] for c in range(L * n))
                G[i, j] = val
                G[j, i] = val
        G_inv = G ** (-1)
        R_mat = mp.eye(dim_st) - G * G_inv
        R_F = mp.sqrt(sum(abs(R_mat[i, j]) ** 2 for i in range(dim_st) for j in range(dim_st)))
        assert R_F < mp.mpf("0.5")
        G_inv_F = mp.sqrt(sum(abs(G_inv[i, j]) ** 2 for i in range(dim_st) for j in range(dim_st)))
        # Rigorous exact spectral norm bound: ||G_exact^{-1}||_op <= ||G_inv||_F / (1 - ||R||_F)
        sigma_lb = mp.mpf(1) / mp.sqrt(G_inv_F / (mp.mpf(1) - R_F))
        eta_ub = rg_norm / sigma_lb
        beta = mp.mpf(L) * mp.sqrt(d)
        h = beta * eta_ub / sigma_lb
        r_star = 2 * eta_ub
        max_X_err = res_F + mp.sqrt(L * d) * r_star
        assert h < mp.mpf("0.5") and max_X_err < mp.mpf("0.5")
        return {
            "d": d, "n": n, "L": L, "dim_st": dim_st, "dps": dps,
            "V_unit_err": float(u_err), "T_unit_err": float(t_err),
            "G_inv_R_F": mp.nstr(R_F, 4),
            "res_F_mp": mp.nstr(res_F, 6),
            "sigma_min_lb": mp.nstr(sigma_lb, 6),
            "beta_exact_ub": mp.nstr(beta, 6),
            "kantorovich_h": mp.nstr(h, 6),
            "ball_radius": mp.nstr(r_star, 6),
            "max_X_err_in_ball": mp.nstr(max_X_err, 6),
            "certified": bool(h < mp.mpf("0.5") and max_X_err < mp.mpf("0.5")),
        }


def _mp_stiefel_tangent_basis(Y_mp, n, d):
    """Exact orthonormal basis Q_Y in R^{2nd x (2nd - d^2)} for T_Y St(d, n)."""
    # Find complement Y_perp via Gram-Schmidt on standard basis vectors
    cols = [[Y_mp[r, c] for r in range(n)] for c in range(d)]
    perp_cols = []
    for k in range(n):
        if len(perp_cols) == n - d:
            break
        v = [mp.mpc(1 if r == k else 0) for r in range(n)]
        for u in cols + perp_cols:
            ip = sum(mp.conj(u[r]) * v[r] for r in range(n))
            v = [v[r] - ip * u[r] for r in range(n)]
        nrm = mp.sqrt(sum(abs(v[r]) ** 2 for r in range(n)))
        if nrm > mp.mpf("1e-5"):
            perp_cols.append([v[r] / nrm for r in range(n)])
    Yp = mp.matrix([[perp_cols[c][r] for c in range(n - d)] for r in range(n)])
    basis = []
    def add_mat(M):
        v = mp.zeros(2 * n * d, 1)
        for r in range(n):
            for c in range(d):
                idx = r * d + c
                v[idx, 0] = mp.re(M[r, c])
                v[n * d + idx, 0] = mp.im(M[r, c])
        basis.append(v)
    # 1) Y K with K skew-Hermitian: diag i E_aa (d), off-diag (E_ab - E_ba)/sqrt(2) and i(E_ab + E_ba)/sqrt(2)
    for a in range(d):
        K = mp.zeros(d, d); K[a, a] = 1j
        add_mat(Y_mp * K)
    isq2 = mp.mpf(1) / mp.sqrt(2)
    for a in range(d):
        for b in range(a + 1, d):
            K1 = mp.zeros(d, d); K1[a, b] = isq2; K1[b, a] = -isq2
            K2 = mp.zeros(d, d); K2[a, b] = 1j * isq2; K2[b, a] = 1j * isq2
            add_mat(Y_mp * K1)
            add_mat(Y_mp * K2)
    # 2) Y_perp B with B in C^{(n-d) x d}
    for a in range(n - d):
        for b in range(d):
            B1 = mp.zeros(n - d, d); B1[a, b] = 1
            B2 = mp.zeros(n - d, d); B2[a, b] = 1j
            add_mat(Yp * B1)
            add_mat(Yp * B2)
    dim_st = 2 * n * d - d * d
    assert len(basis) == dim_st
    Q = mp.zeros(2 * n * d, dim_st)
    for j, v in enumerate(basis):
        for i in range(2 * n * d):
            Q[i, j] = v[i, 0]
    return Q


def pinching_iteration(V, th0, Y, d, gain=0.8, n_iter=30):
    L, n = th0.shape
    th = th0.copy()
    errs = []
    u0_inf = 0.0
    for it in range(n_iter):
        ph = np.exp(1j * th)
        X = V[:, :d].copy()
        for l in range(L):
            X = V @ (ph[l][:, None] * X)
        S = [None] * L
        W = V.copy()
        for l in range(L - 1, -1, -1):
            S[l] = W
            W = (W * ph[l][None, :]) @ V
        E = Y - X
        err = float(np.linalg.norm(E))
        errs.append(err)
        if err < 1e-12:
            break
        A = X.conj().T @ E
        K = 0.5 * (A - A.conj().T)
        B = E - X @ A
        H = -1j * (X @ K @ X.conj().T + B @ X.conj().T - X @ B.conj().T)
        H = 0.5 * (H + H.conj().T)
        trH = float(np.trace(H).real)
        H0 = H - (trH / n) * np.eye(n)
        u = np.empty((L, n))
        for l in range(L):
            d_l = np.sum(S[l].conj() * (H0 @ S[l]), axis=0).real
            u[l] = gain * (((n + 1) / L) * d_l + trH / (n * L))
        if it == 0:
            u0_inf = float(np.max(np.abs(u)))
        th = th + u
    X_end = forward_only(V, th, np.arange(d))
    end_err = float(np.linalg.norm(X_end - Y))
    return errs, end_err, u0_inf, float(np.max(np.abs(th - th0))), float(np.linalg.norm(th - th0))


def main():
    rng = np.random.default_rng(2026)
    results = {}

    # === Experiment A: Threshold & reachability sweep ===
    print("Running Exp A: threshold & reachability sweep...")
    exp_a = []
    configs = [
        (2, [3, 4, 6, 8, 12, 16, 24, 32], 5, 3),
        (3, [4, 5, 6, 8, 12, 18, 24], 4, 3),
        (4, [6, 9, 10, 11, 14, 18], 3, 2),
    ]
    for d, ns, nV, nT in configs:
        for n in ns:
            ls = L_star(n, d)
            Vs = [unitary_group.rvs(n, random_state=rng) for _ in range(nV)]
            for L in [ls - 1, ls, ls + 1]:
                succ, tot, worst, smins, rsts = 0, 0, 0.0, [], []
                for V in Vs:
                    for it in range(nT):
                        T = np.eye(d, dtype=complex) if it == 0 else unitary_group.rvs(d, random_state=rng)
                        err, _, rst, smin, _ = solve_LM(V, L, T, np.arange(d), np.arange(d), rng, n_restarts=12, max_iter=100)
                        tot += 1
                        worst = max(worst, err)
                        if err < 1e-10:
                            succ += 1
                            smins.append(smin)
                            rsts.append(rst)
                rec = {
                    "d": d, "n": n, "L_star": ls, "L": L, "eff": L * (n - 1) + 1, "dim_st": 2 * n * d - d * d,
                    "succ": succ, "tot": tot, "worst_res": worst,
                    "smin_med": float(np.median(smins)) if smins else 0.0,
                    "avg_rst": float(np.mean(rsts)) if rsts else -1.0,
                }
                exp_a.append(rec)
                print(f"  d={d} n={n:2d} L={L} (L*={ls}) | {succ:2d}/{tot:2d} | worst={worst:.1e} | smin_med={rec['smin_med']:.2e} | rst={rec['avg_rst']:.2f}", flush=True)
    results["exp_a_threshold"] = exp_a

    # Also disjoint S_in, S_out check
    exp_a_disj = []
    for d, n in [(2, 8), (2, 16), (3, 10), (3, 16)]:
        ls = L_star(n, d)
        for L in [ls - 1, ls, ls + 1]:
            succ, tot, worst = 0, 0, 0.0
            for _ in range(3):
                V = unitary_group.rvs(n, random_state=rng)
                for _ in range(2):
                    T = unitary_group.rvs(d, random_state=rng)
                    err, _, _, _, _ = solve_LM(V, L, T, np.arange(d), np.arange(d, 2 * d), rng, n_restarts=12, max_iter=100)
                    tot += 1
                    worst = max(worst, err)
                    if err < 1e-10:
                        succ += 1
            exp_a_disj.append({"d": d, "n": n, "L": L, "succ": succ, "tot": tot, "worst_res": worst})
    results["exp_a_disjoint"] = exp_a_disj

    # === Experiment B: Small-n failure rate at L = 2d vs L = 2d + 1 ===
    print("Running Exp B: small-n failure rate (d=2, n=3,4,5,6,8)...")
    exp_b = []
    for n in [3, 4, 5, 6, 8]:
        nV = 40 if n <= 4 else 25
        for L in [4, 5]:
            fails = 0
            fail_examples = []
            for iv in range(nV):
                V = unitary_group.rvs(n, random_state=rng)
                # Test T = I_2 with 60 restarts (80 for n=3)
                rsts = 80 if n == 3 else 40
                err, _, _, smin, _ = solve_LM(V, L, np.eye(2, dtype=complex), np.arange(2), np.arange(2), rng, n_restarts=rsts, max_iter=150)
                if err > 1e-10:
                    fails += 1
                    fail_examples.append({"iv": iv, "err": err, "max_abs_V": float(np.max(np.abs(V))), "min_abs_V": float(np.min(np.abs(V)))})
            exp_b.append({"d": 2, "n": n, "L": L, "nV": nV, "fails": fails, "examples": fail_examples[:5]})
            print(f"  d=2 n={n} L={L} T=I_2: fails={fails}/{nV}", flush=True)
    results["exp_b_small_n"] = exp_b

    # === Experiment C: High-precision mpmath Kantorovich certification ===
    print("Running Exp C: 45-digit mpmath Newton-Kantorovich certificates...", flush=True)
    exp_c = []
    cert_configs = [
        (2, 4, 4), (2, 8, 4), (2, 12, 4), (2, 12, 5),
        (3, 5, 5), (3, 6, 6), (3, 8, 6), (3, 8, 7),
        (4, 10, 7),
    ]
    for d, n, L in cert_configs:
        V = unitary_group.rvs(n, random_state=rng)
        T = unitary_group.rvs(d, random_state=rng)
        err, th, _, _, _ = solve_LM(V, L, T, np.arange(d), np.arange(d), rng, n_restarts=20, max_iter=120, tol=1e-13)
        assert err < 1e-11, f"Float64 LM failed for cert config {(d,n,L)}: {err}"
        cert = mp_certify_solution(V, T, th, np.arange(d), np.arange(d), dps=45)
        exp_c.append(cert)
        print(f"  CERT (d={d},n={n:2d},L={L}): res={cert['res_F_mp']}, smin_lb={cert['sigma_min_lb']}, h={cert['kantorovich_h']}", flush=True)
    results["exp_c_certificates"] = exp_c

    # === Experiment D: Random-phase Jacobian spectrum scaling at L=2d, 2d+1, 16d ===
    print("Running Exp D: Jacobian spectrum scaling...")
    exp_d = []
    for d in [2, 3, 4]:
        for n in [8, 12, 16, 24, 32, 48]:
            for tag, L in [("2d", 2 * d), ("2d+1", 2 * d + 1), ("16d", 16 * d)]:
                if d >= 3 and n >= 48 and tag == "16d":
                    continue
                if d == 4 and n >= 32 and tag == "16d":
                    continue
                n_samp = 6 if n <= 24 else 3
                smins, s2s, smaxs = [], [], []
                for _ in range(n_samp):
                    V = unitary_group.rvs(n, random_state=rng)
                    th = rng.uniform(0, 2 * np.pi, size=(L, n))
                    _, J = forward_and_J(V, th, np.arange(d), d)
                    s = np.linalg.svd(J, compute_uv=False)
                    dim_st = 2 * n * d - d * d
                    smins.append(s[dim_st - 1])
                    s2s.append(s[1])
                    smaxs.append(s[0])
                rec = {
                    "d": d, "n": n, "tag": tag, "L": L,
                    "smin_med": float(np.median(smins)),
                    "smin_scaled": float(np.median(smins) * math.sqrt(n / L)),
                    "s2_scaled": float(np.median(s2s) * math.sqrt(n / L)),
                    "smax_scaled": float(np.median(smaxs) * math.sqrt(n / L)),
                }
                exp_d.append(rec)
    results["exp_d_spectrum"] = exp_d

    # === Experiment E: Explicit pinching iteration scaling (d=2..10, n=16..256) ===
    print("Running Exp E: explicit pinching iteration...")
    exp_e = []
    pinch_cfgs = [
        (2, 16, 8, "Haar"), (2, 16, 16, "Haar"), (2, 16, 32, "Haar"),
        (2, 32, 16, "Haar"), (2, 64, 16, "Haar"), (2, 128, 16, "Haar"),
        (2, 64, 16, "DFT"), (2, 128, 16, "DFT"), (2, 256, 16, "DFT"),
        (3, 24, 16, "Haar"), (4, 24, 16, "Haar"), (6, 24, 16, "Haar"),
        (8, 32, 16, "Haar"), (8, 32, 24, "Haar"), (10, 40, 20, "Haar"),
    ]
    for d, n, C, kind in pinch_cfgs:
        L = C * d
        V = unitary_group.rvs(n, random_state=rng) if kind == "Haar" else dft(n)
        th0 = rng.uniform(0, 2 * np.pi, size=(L, n))
        T = unitary_group.rvs(d, random_state=rng)
        Y = np.zeros((n, d), dtype=complex)
        Y[:d, :] = T
        errs, end_err, u0_inf, dth_inf, dth_2 = pinching_iteration(V, th0, Y, d, gain=0.8, n_iter=35)
        rec = {
            "d": d, "n": n, "C": C, "L": L, "mixer": kind,
            "iters": len(errs), "err0": errs[0], "err1": errs[1] if len(errs) > 1 else errs[0],
            "err_end": end_err, "u0_inf": u0_inf, "dth_inf": dth_inf,
            "dth_2_norm": dth_2 / math.sqrt(d * n / L),
        }
        exp_e.append(rec)
        print(f"  {kind:4s} d={d:2d} n={n:3d} C={C:2d} L={L:3d}: {errs[0]:.2f} -> {end_err:.2e} ({len(errs)} it), u0_inf={u0_inf:.3f}, dth_inf={dth_inf:.3f}", flush=True)
    results["exp_e_pinching"] = exp_e

    # === Experiment F: Re-check small-n failing V instances with 200 restarts ===
    print("Running Exp F: 200-restart stress test of small-n failing instances...", flush=True)
    exp_f = []
    for n in [3, 4]:
        nV = 20
        for iv in range(nV):
            V = unitary_group.rvs(n, random_state=rng)
            err, _, _, smin, _ = solve_LM(V, 4, np.eye(2, dtype=complex), np.arange(2), np.arange(2), rng, n_restarts=40, max_iter=120)
            if err > 1e-10:
                err200, _, _, smin200, _ = solve_LM(V, 4, np.eye(2, dtype=complex), np.arange(2), np.arange(2), rng, n_restarts=200, max_iter=180)
                exp_f.append({
                    "d": 2, "n": n, "L": 4, "iv": iv, "err_40": err, "err_200": err200,
                    "smin_200": smin200, "max_abs_V": float(np.max(np.abs(V))), "min_abs_V": float(np.min(np.abs(V))),
                    "persisted": bool(err200 > 1e-8),
                })
                print(f"  n={n} iv={iv}: err_40={err:.2e} -> err_200={err200:.2e} (persisted={err200>1e-8})", flush=True)
    results["exp_f_stress_fails"] = exp_f

    # === Experiment G: DFT F_n vs Haar on random Haar T for d=2,3 ===
    print("Running Exp G: DFT F_n subspace reachability on Haar T...", flush=True)
    exp_g = []
    for d, ns in [(2, [4, 6, 8, 12]), (3, [6, 8, 12])]:
        for n in ns:
            F = dft(n)
            for L in [2 * d - 1, 2 * d, 2 * d + 1]:
                errs = [solve_LM(F, L, unitary_group.rvs(d, random_state=rng), np.arange(d), np.arange(d), rng, n_restarts=15, max_iter=120)[0] for _ in range(5)]
                rec = {"d": d, "n": n, "L": L, "succ": int(sum(e < 1e-10 for e in errs)), "tot": 5, "max_err": float(max(errs))}
                exp_g.append(rec)
                print(f"  DFT F_{n:2d} d={d} L={L}: {rec['succ']}/5 max_err={rec['max_err']:.2e}", flush=True)
    results["exp_g_dft"] = exp_g

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "numerical_experiments_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved all results to {out_path}")


if __name__ == "__main__":
    main()
