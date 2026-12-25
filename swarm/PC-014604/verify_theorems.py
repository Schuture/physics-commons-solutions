#!/usr/bin/env python3
"""Verify Theorems 1-5 for PC-014604: Exact subspace universality with fixed random optical mode mixers.

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    <path> submission/PC-014604/verify_theorems.py
"""
import json
import math
import os
import numpy as np
import mpmath as mp
from scipy.linalg import expm
from scipy.stats import unitary_group


def build_U(V, th):
    """U = V D_L V ... V D_1 V, th has shape (L, n)."""
    U = V.copy()
    for l in range(th.shape[0]):
        U = V @ (np.exp(1j * th[l])[:, None] * U)
    return U


def forward_and_J(V, th, Sin, d):
    """Compute Psi_V(th) = U_V(th) P_in and its real Jacobian J in R^{2nd x Ln}."""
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


def L_star(n, d):
    """Exact parameter-counting threshold ceil((2nd - d^2 - 1)/(n - 1))."""
    return math.ceil((2 * n * d - d * d - 1) / (n - 1))


def dft(m):
    j = np.arange(m)
    return np.exp(-2j * np.pi * np.outer(j, j) / m) / np.sqrt(m)


def run_word(Fd, masks):
    cur = Fd.copy()
    As = [cur.copy()]
    for m in masks:
        cur = Fd @ (np.exp(1j * m)[:, None] * cur)
        As.append(cur.copy())
    return cur, As


def invert_word(masks):
    """Length 3s + 4 word mapping A_s -> A_0 = F_d (with F_d^4 = I_d)."""
    z = np.zeros_like(masks[0])
    out = [z, z, z, -masks[-1]]
    for m in reversed(masks[:-1]):
        out.extend([z, z, -m])
    out.extend([z, z, z])
    return out


def word_jacobian(Fd, masks):
    s = len(masks)
    d = Fd.shape[0]
    ph = [np.exp(1j * m) for m in masks]
    As = [Fd.copy()]
    cur = Fd.copy()
    for l in range(s):
        cur = Fd @ (ph[l][:, None] * cur)
        As.append(cur.copy())
    Lf = [None] * s
    cur = Fd.copy()
    for l in range(s - 1, -1, -1):
        Lf[l] = cur.copy()
        cur = (cur * ph[l][None, :]) @ Fd
    cols = []
    for l in range(s):
        R = ph[l][:, None] * As[l]
        for k in range(d):
            dm = 1j * np.outer(Lf[l][:, k], R[k, :])
            cols.append(np.concatenate([dm.real.ravel(), dm.imag.ravel()]))
    return As[-1], np.column_stack(cols)


def verify_thm1_and_thm2(rng):
    out = {"thm1_Lstar_check": [], "thm1_L1_modulus": [], "thm2_ball_bound": []}
    # Verify L*(n, d) = 2d iff n >= d^2 - 2d + 3
    for d in range(2, 12):
        n_crit = (d - 1) ** 2 + 2
        assert L_star(n_crit, d) == 2 * d
        assert L_star(n_crit - 1, d) == 2 * d - 1 or d == 2
        out["thm1_Lstar_check"].append({"d": d, "n_crit": n_crit, "L_star_at_crit": L_star(n_crit, d)})
    # Verify exact L=1 modulus obstruction: |V_{rc}| = |(V^H P_out T)_{rc}| fails for Haar V
    for n in [3, 6, 12]:
        V = unitary_group.rvs(n, random_state=rng)
        T = np.eye(2, dtype=complex)
        lhs = np.abs(V[:, :2])
        rhs = np.abs(V.conj().T[:, :2] @ T)
        out["thm1_L1_modulus"].append({"n": n, "max_abs_diff": float(np.max(np.abs(lhs - rhs)))})
    # Verify Theorem 2 quantitative ball around I_n for S_in = S_out = {0,...,d-1}
    # For X_d cyclic shift, any diagonal U_{I_n}(th) has ||M - X_d||_F >= sqrt(2d),
    # and ||U_V(th) - U_{I_n}(th)||_op <= (L+1) ||V - I_n||_op,
    # so ||M_V(th) - X_d||_F >= sqrt(d) * (sqrt(2) - (L+1) ||V - I_n||_op).
    for d, n, L in [(2, 4, 4), (2, 8, 5), (3, 6, 6)]:
        Xd = np.roll(np.eye(d, dtype=complex), 1, axis=0)
        eps = 0.5 / (L + 1)  # strictly inside sqrt(2)/(L+1)
        A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        H = 0.5 * (A + A.conj().T)
        H /= np.linalg.norm(H, 2)
        V = expm(1j * eps * H)
        op_d = np.linalg.norm(V - np.eye(n), 2)
        lb = math.sqrt(d) * (math.sqrt(2.0) - (L + 1) * op_d)
        min_obs = 1e9
        for _ in range(200):
            th = rng.uniform(0, 2 * np.pi, size=(L, n))
            U = build_U(V, th)
            min_obs = min(min_obs, float(np.linalg.norm(U[:d, :d] - Xd)))
        assert min_obs >= lb - 1e-12
        out["thm2_ball_bound"].append({
            "d": d, "n": n, "L": L, "op_dist": float(op_d),
            "certified_lb": float(lb), "min_observed_200": float(min_obs)
        })
    return out


def verify_thm3_witness_and_generic(rng):
    out = {"witness_top_and_anc": [], "generic_haar_ranks": []}
    # Analytical witness A = F_d Lambda F_d^H, D_{d+1} = diag(exp(i beta), 1, ..., 1), L = 2d
    # alpha_p = (p+1)^2 / d^2, p = 0..d-1 ensures 0 < alpha_0 < ... < alpha_{d-1} = 1 < pi
    for d in [2, 3, 4, 5, 6, 7]:
        Fd = dft(d)
        theta0 = 1.0 / (d * d)
        alphas = np.array([(p + 1) * (p + 1) * theta0 for p in range(d)])
        # Ensure all 2d nodes {exp(+/- i alpha_p)} are distinct
        assert np.all(alphas > 0) and np.all(alphas < np.pi)
        nodes = [np.exp(1j * a) for a in alphas] + [np.exp(-1j * a) for a in alphas]
        node_gap = min(abs(nodes[i] - nodes[j]) for i in range(2 * d) for j in range(i + 1, 2 * d))
        assert node_gap > 1e-6, f"Node collision at d={d}"
        # Check exact distinctness of ratios for each r in 1..d-1
        for r in range(1, d):
            vals = [np.exp(1j * (alphas[p] - alphas[(p - r) % d])) for p in range(d)]
            rgap = min(abs(vals[i] - vals[j]) for i in range(d) for j in range(i + 1, d))
            assert rgap > 1e-6, f"Ratio collision at d={d}, r={r}"

        A = Fd @ np.diag(np.exp(1j * alphas)) @ Fd.conj().T
        L = 2 * d
        # Top block at beta = pi/2
        masks_A = [np.zeros(d) for _ in range(L)]
        masks_A[d][0] = np.pi / 2
        _, J_top = word_jacobian(A, masks_A)
        s_top = np.linalg.svd(J_top, compute_uv=False)
        rk_top = int(np.sum(s_top > 1e-10 * s_top[0]))
        assert rk_top == d * d

        # Ancilla 2d x 2d block at beta = 0 (exact Vandermonde) and beta = 0.05 (perturbed)
        b = np.arange(1, d + 1, dtype=complex)  # all Fourier coeffs nonzero!
        # Check Fourier coeffs of b
        b_hat = Fd.conj().T @ b
        assert np.min(np.abs(b_hat)) > 1e-6

        s_anc = {}
        for label, beta in [("beta_0", 0.0), ("beta_0p05", 0.05)]:
            m_tmp = [np.zeros(d) for _ in range(L)]
            m_tmp[d][0] = beta
            _, As = run_word(A, m_tmp)
            vs = np.array([b.conj() @ Am for Am in As[:L]])
            Jc = (1j * vs).T
            Jr = np.vstack([Jc.real, Jc.imag])
            sv = np.linalg.svd(Jr, compute_uv=False)
            rk_a = int(np.sum(sv > 1e-12 * sv[0]))
            s_anc[label] = {"rk": rk_a, "smin": float(sv[-1])}
            assert rk_a == 2 * d, f"ancilla rank {rk_a} != {2*d} at d={d}, {label}"

        # Verify actual embedded V(t) = exp(i t H) (A oplus I_{n-d}) at n = d+2, t = 1e-3
        n = d + 2
        V0 = np.eye(n, dtype=complex)
        V0[:d, :d] = A
        H = np.zeros((n, n), dtype=complex)
        B = np.column_stack([b, b])
        H[:d, d:] = B
        H[d:, :d] = B.conj().T
        t = 1e-3
        Vt = expm(1j * t * H) @ V0
        th_full = np.zeros((L, n))
        th_full[d, 0] = 0.05
        _, J_full = forward_and_J(Vt, th_full, np.arange(d), d)
        sf = np.linalg.svd(J_full, compute_uv=False)
        dim_st = 2 * n * d - d * d
        rk_full = int(np.sum(sf > 1e-11 * sf[0]))
        assert rk_full == dim_st

        # Verify exact embedded W0 in pure F_d word of length 8d + 3
        z = np.zeros(d)
        masks_W0 = [z, z, alphas]
        for l in range(2 * d):
            ml = np.zeros(d)
            if l == d:
                ml[0] = np.pi / 2
            masks_W0.append(ml)
            masks_W0.extend([z, z, alphas])
        W0, J_w0 = word_jacobian(Fd, masks_W0)
        W0_ref, _ = run_word(A, masks_A)
        sw0 = np.linalg.svd(J_w0, compute_uv=False)
        assert len(masks_W0) == 8 * d + 3
        assert np.linalg.norm(W0 - W0_ref) < 1e-11
        assert int(np.sum(sw0 > 1e-10 * sw0[0])) == d * d

        out["witness_top_and_anc"].append({
            "d": d, "L": L, "theta0": theta0, "node_gap": float(node_gap),
            "top_rk": rk_top, "top_smin": float(s_top[d * d - 1]),
            "anc_beta0_smin": s_anc["beta_0"]["smin"],
            "anc_beta0p05_smin": s_anc["beta_0p05"]["smin"],
            "embedded_Vt_rk": rk_full, "embedded_Vt_dimSt": dim_st,
            "W0_len": len(masks_W0), "W0_smin": float(sw0[d * d - 1]),
        })

    # Verify generic Haar rank for both S_in = S_out and disjoint S_in, S_out
    for d, n in [(2, 4), (2, 6), (2, 8), (3, 5), (3, 6), (3, 8), (4, 10), (4, 12)]:
        V = unitary_group.rvs(n, random_state=rng)
        dim_st = 2 * n * d - d * d
        for L in [L_star(n, d) - 1, L_star(n, d), L_star(n, d) + 1]:
            th = rng.uniform(0, 2 * np.pi, size=(L, n))
            _, J = forward_and_J(V, th, np.arange(d), d)
            s = np.linalg.svd(J, compute_uv=False)
            rk = int(np.sum(s > 1e-10 * s[0]))
            eff = L * (n - 1) + 1
            assert rk == min(dim_st, eff)
            entry = {"d": d, "n": n, "L": L, "dim_St": dim_st, "eff": eff, "rk_same": rk, "smin_same": float(s[rk - 1])}
            if n >= 2 * d:
                _, Jd = forward_and_J(V, th, np.arange(d, 2 * d), d)
                sd = np.linalg.svd(Jd, compute_uv=False)
                rkd = int(np.sum(sd > 1e-10 * sd[0]))
                assert rkd == min(dim_st, eff)
                entry["rk_disjoint"] = rkd
                entry["smin_disjoint"] = float(sd[rkd - 1])
            out["generic_haar_ranks"].append(entry)
    return out


def verify_thm4_palindrome(rng):
    out = {"even_d": [], "odd_d_check": []}
    for d, n in [(2, 4), (2, 6), (4, 6), (6, 8)]:
        Fd = dft(d)
        z = np.zeros(d)
        theta0 = 1.0 / (d * d)
        alphas = np.array([(p + 1) * (p + 1) * theta0 for p in range(d)])
        masks_W0 = [z, z, alphas]
        for l in range(2 * d):
            ml = np.zeros(d)
            if l == d:
                ml[0] = np.pi / 2
            masks_W0.append(ml)
            masks_W0.extend([z, z, alphas])
        W0, _ = run_word(Fd, masks_W0)
        T = unitary_group.rvs(d, random_state=rng)
        T_rem = T @ W0.conj().T
        k = 2 * d + 5
        th_k = rng.uniform(0, 2 * np.pi, size=(k, d))
        lam = 1e-3
        for _ in range(200):
            M, J = word_jacobian(Fd, list(th_k))
            err = M - T_rem
            en = np.linalg.norm(err)
            if en < 1e-13:
                break
            rv = np.concatenate([err.real.ravel(), err.imag.ravel()])
            step = -np.linalg.solve(J.T @ J + lam * np.eye(k * d), J.T @ rv)
            tn = th_k + step.reshape(k, d)
            if np.linalg.norm(run_word(Fd, list(tn))[0] - T_rem) < en:
                th_k = tn
                lam = max(lam * 0.3, 1e-14)
            else:
                lam = min(lam * 5.0, 1e6)
        masks_WT = masks_W0 + [z] + list(th_k)
        assert np.linalg.norm(run_word(Fd, masks_WT)[0] - T) < 1e-11
        lam0 = -2 * np.pi * np.arange(d) / d
        masks_X = []
        for _ in range(d):
            masks_X.extend([z, z, z, lam0])
        masks_B = masks_WT + masks_X
        s = len(masks_B)
        assert s == 14 * d + 9
        B_end, As_B = run_word(Fd, masks_B)
        assert np.linalg.norm(B_end - T) < 1e-11
        X = np.roll(np.eye(d), -1, axis=0)
        found_X = sum(any(np.linalg.norm(A - (np.linalg.matrix_power(X, r) @ T)) < 1e-10 for A in As_B) for r in range(d))
        assert found_X == d
        Binv = invert_word(masks_B)
        assert len(Binv) == 3 * s + 4
        masks_5 = masks_B + Binv + masks_B + Binv + masks_B
        L = len(masks_5)
        assert L == 9 * s + 8 == 126 * d + 89
        U_top, As_5 = run_word(Fd, masks_5)
        assert np.linalg.norm(U_top - T) < 1e-10
        groups = []
        for idx, A in enumerate(As_5):
            placed = False
            for g in groups:
                if np.linalg.norm(A - As_5[g[0]]) < 1e-9:
                    g.append(idx)
                    placed = True
                    break
            if not placed:
                groups.append([idx])
        mults = sorted(set(len(g) for g in groups))
        assert min(mults) >= 2
        phi = np.zeros(L + 1)
        for g in groups:
            sg = len(g)
            for p, idx in enumerate(g):
                phi[idx] = 2 * np.pi * p / sg
        phi = (phi - phi[-1]) % (2 * np.pi)
        S_sum = sum(np.exp(1j * phi[m]) * As_5[m] for m in range(L + 1))
        assert np.linalg.norm(S_sum) < 1e-9
        _, J_top = word_jacobian(Fd, masks_5)
        st = np.linalg.svd(J_top, compute_uv=False)
        rk_top = int(np.sum(st > 1e-10 * st[0]))
        assert rk_top == d * d
        vs = np.array([As_5[m][0, :] for m in range(L)])
        Jc = (1j * np.exp(1j * phi[:-1])[:, None] * vs).T
        Jr = np.vstack([Jc.real, Jc.imag])
        sl = np.linalg.svd(Jr, compute_uv=False)
        rk_leak = int(np.sum(sl > 1e-10))
        assert rk_leak == 2 * d

        rec = {
            "d": d, "n": n, "s": s, "L": L,
            "top_err_t0": float(np.linalg.norm(U_top - T)),
            "cancel_norm": float(np.linalg.norm(S_sum)),
            "found_X": found_X, "min_mult": int(min(mults)),
            "top_rk": rk_top, "top_smin": float(st[d * d - 1]),
            "leak_rk": rk_leak, "leak_smin": float(sl[-1]),
        }

        if d == 2 and n in (4, 6):
            th_anc = np.array([phi[l] - phi[l + 1] for l in range(L)])
            V0 = np.eye(n, dtype=complex)
            V0[:d, :d] = Fd
            H = np.zeros((n, n), dtype=complex)
            Bmat = np.zeros((d, n - d), dtype=complex)
            Bmat[0, :] = 1.0
            H[:d, d:] = Bmat
            H[d:, :d] = Bmat.conj().T
            th = np.zeros((L, n))
            for l in range(L):
                th[l, :d] = masks_5[l]
                th[l, d:] = th_anc[l]
            scaling = []
            for t in [1e-5, 1e-4, 1e-3]:
                Vt = expm(1j * t * H) @ V0
                U = build_U(Vt, th)
                scaling.append({
                    "t": t,
                    "top_err": float(np.linalg.norm(U[:d, :d] - T)),
                    "leak_err": float(np.linalg.norm(U[d:, :d])),
                })
            # Live Newton convergence at t = 1e-3
            Vt = expm(1j * 1e-3 * H) @ V0
            Y = np.zeros((n, d), dtype=complex)
            Y[:d, :] = T
            th_t = th.copy()
            for _ in range(8):
                Xcur, Jcur = forward_and_J(Vt, th_t, np.arange(d), d)
                rv = np.concatenate([(Xcur - Y).real.ravel(), (Xcur - Y).imag.ravel()])
                if np.linalg.norm(rv) < 1e-13:
                    break
                step, *_ = np.linalg.lstsq(Jcur, -rv, rcond=1e-10)
                th_t += step.reshape(L, n)
            Xend = build_U(Vt, th_t)[:, :d]
            rec["t_scaling"] = scaling
            rec["live_t1e3_res"] = float(np.linalg.norm(Xend - Y))
            rec["live_t1e3_max_dth"] = float(np.max(np.abs(th_t - th)))

        out["even_d"].append(rec)

    # Quick check for odd d = 3, n = 4 (direct F_4 with L = 11) and n = 6 (embed T oplus 1 in F_4 oplus I_2)
    T3 = unitary_group.rvs(3, random_state=rng)
    T4 = np.eye(4, dtype=complex)
    T4[:3, :3] = T3
    F4 = dft(4)
    k4 = 2 * 4 + 5  # 13
    th_k = rng.uniform(0, 2 * np.pi, size=(k4, 4))
    lam = 1e-3
    for _ in range(150):
        M, J = word_jacobian(F4, list(th_k))
        err = M - T4
        en = np.linalg.norm(err)
        if en < 1e-13:
            break
        rv = np.concatenate([err.real.ravel(), err.imag.ravel()])
        step = -np.linalg.solve(J.T @ J + lam * np.eye(k4 * 4), J.T @ rv)
        tn = th_k + step.reshape(k4, 4)
        if np.linalg.norm(run_word(F4, list(tn))[0] - T4) < en:
            th_k = tn
            lam = max(lam * 0.3, 1e-14)
        else:
            lam = min(lam * 5.0, 1e6)
    res_34 = float(np.linalg.norm(run_word(F4, list(th_k))[0][:3, :3] - T3))
    assert res_34 < 1e-12
    out["odd_d_check"].append({"d": 3, "n": 4, "L": k4, "mixer": "F_4", "res": res_34})
    return out


def verify_thm5_identities(rng):
    out = {"gram_identity": [], "cond_exp_check": [], "GV_scaling": []}
    # 1. Exact Jacobian Gram identity: <Z, J J^T Z> = sum_l ||diag(S_l^H H_Z S_l)||_2^2
    for d, n, L in [(2, 6, 4), (3, 8, 6), (4, 12, 8)]:
        V = unitary_group.rvs(n, random_state=rng)
        th = rng.uniform(0, 2 * np.pi, size=(L, n))
        X, J = forward_and_J(V, th, np.arange(d), d)
        # Build random tangent vector Z = X K + (I - X X^H) G
        G = rng.normal(size=(n, d)) + 1j * rng.normal(size=(n, d))
        A = X.conj().T @ G
        K = 0.5 * (A - A.conj().T)
        Z = X @ K + (G - X @ A)
        Z /= np.linalg.norm(Z)
        zv = np.concatenate([Z.real.ravel(), Z.imag.ravel()])
        lhs = float(np.sum((J.T @ zv) ** 2))
        # RHS
        HZ = 0.5j * (Z @ X.conj().T - X @ Z.conj().T)
        HZ = 0.5 * (HZ + HZ.conj().T)
        ph = np.exp(1j * th)
        S = V.copy()
        rhs = 0.0
        for l in range(L - 1, -1, -1):
            dvec = np.sum(S.conj() * (HZ @ S), axis=0).real
            rhs += float(np.sum(dvec ** 2))
            S = (S * ph[l][None, :]) @ V
        rel = abs(lhs - rhs) / max(lhs, 1e-30)
        assert rel < 1e-12
        # Check rank(HZ) <= 2d and 1/2 <= ||HZ||_F^2 <= 1
        hnorm2 = float(np.linalg.norm(HZ) ** 2)
        sH = np.linalg.svd(HZ, compute_uv=False)
        rkH = int(np.sum(sH > 1e-12 * sH[0]))
        assert 0.5 - 1e-12 <= hnorm2 <= 1.0 + 1e-12 and rkH <= 2 * d
        out["gram_identity"].append({"d": d, "n": n, "L": L, "lhs": lhs, "rhs": rhs, "rel_err": rel, "HZ_norm2": hnorm2, "HZ_rk": rkH})

    # 2. Exact martingale pinching conditional expectation for Haar V and DFT F_n
    n = 6
    S_l = unitary_group.rvs(n, random_state=rng)
    G = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    H = 0.5 * (G + G.conj().T)
    H -= (np.trace(H).real / n) * np.eye(n)
    M = S_l.conj().T @ H @ S_l
    n_mc = 30000
    for name, V in [("Haar_U6", unitary_group.rvs(n, random_state=rng)), ("DFT_F6", dft(n))]:
        GV = (np.abs(V) ** 2) @ (np.abs(V) ** 2).T
        dM = np.diag(M)
        GV_off = GV - np.diag(np.diag(GV))
        M_off = M - np.diag(dM)
        exact = S_l @ (np.diag(GV @ dM) + GV_off * M_off) @ S_l.conj().T
        mc = np.zeros((n, n), dtype=complex)
        for _ in range(n_mc):
            dph = np.exp(1j * rng.uniform(0, 2 * np.pi, size=n))
            Sp = (S_l * dph[None, :]) @ V
            dv = np.sum(Sp.conj() * (H @ Sp), axis=0).real
            mc += (Sp * dv[None, :]) @ Sp.conj().T
        mc /= n_mc
        rel = float(np.linalg.norm(mc - exact) / np.linalg.norm(exact))
        assert rel < 0.03
        out["cond_exp_check"].append({"mixer": name, "n_mc": n_mc, "rel_err": rel})

    # 3. Scaling of G_V, sigma_2(|V|^2), and E_V = (n+1) G_V - (11^T + I) for Haar V
    for n in [8, 16, 32, 64, 128]:
        n_trials = 20 if n <= 64 else 10
        s2_list, eop_list, eoff_list, gv_diag_list, gv_off_list = [], [], [], [], []
        for _ in range(n_trials):
            V = unitary_group.rvs(n, random_state=rng)
            M2 = np.abs(V) ** 2
            s2 = np.linalg.svd(M2, compute_uv=False)[1]
            GV = M2 @ M2.T
            E = (n + 1) * GV - (np.ones((n, n)) + np.eye(n))
            s2_list.append(s2 * math.sqrt(n))
            eop_list.append(np.linalg.norm(E, 2))
            eoff_list.append(np.max(np.abs(E - np.diag(np.diag(E)))))
            gv_diag_list.append(np.mean(np.diag(GV)) * (n + 1))
            gv_off_list.append((np.sum(GV) - np.trace(GV)) / (n * (n - 1)) * (n + 1))
        out["GV_scaling"].append({
            "n": n, "trials": n_trials,
            "mean_s2_sqn": float(np.mean(s2_list)), "max_s2_sqn": float(np.max(s2_list)),
            "mean_E_op": float(np.mean(eop_list)), "max_E_op": float(np.max(eop_list)),
            "mean_Eoff_max": float(np.mean(eoff_list)),
            "mean_GV_diag_x_np1": float(np.mean(gv_diag_list)),
            "mean_GV_off_x_np1": float(np.mean(gv_off_list)),
        })
    return out


def main():
    rng = np.random.default_rng(20261225)
    results = {
        "thm1_and_thm2": verify_thm1_and_thm2(rng),
        "thm3": verify_thm3_witness_and_generic(rng),
        "thm4": verify_thm4_palindrome(rng),
        "thm5": verify_thm5_identities(rng),
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "verify_theorems_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print("ALL THEOREM CHECKS PASSED! Summary:")
    print("  Thm 1 L=1 modulus diff:", [round(x["max_abs_diff"], 3) for x in results["thm1_and_thm2"]["thm1_L1_modulus"]])
    print("  Thm 2 ball bounds:", [(x["d"], x["n"], x["L"], round(x["certified_lb"], 3), round(x["min_observed_200"], 3)) for x in results["thm1_and_thm2"]["thm2_ball_bound"]])
    print("  Thm 3 witness d=2..7 all full rank:", [(x["d"], x["top_rk"], x["embedded_Vt_rk"], x["W0_len"]) for x in results["thm3"]["witness_top_and_anc"]])
    print("  Thm 3 generic Haar ranks checked:", len(results["thm3"]["generic_haar_ranks"]))
    print("  Thm 4 palindrome:", [(x["d"], x["n"], x["L"], f"{x['cancel_norm']:.1e}", x["top_rk"], x["leak_rk"]) for x in results["thm4"]["even_d"]])
    print("  Thm 4 d=2 n=4 live t=1e-3 res:", f"{results['thm4']['even_d'][0]['live_t1e3_res']:.2e}")
    print("  Thm 5 Gram rel errs:", [f"{x['rel_err']:.1e}" for x in results["thm5"]["gram_identity"]])
    print("  Thm 5 cond exp rel errs:", [(x["mixer"], round(x["rel_err"], 4)) for x in results["thm5"]["cond_exp_check"]])
    print("  Thm 5 GV scaling:", [(x["n"], round(x["mean_s2_sqn"], 3), round(x["mean_E_op"], 3), round(x["mean_Eoff_max"], 3)) for x in results["thm5"]["GV_scaling"]])


if __name__ == "__main__":
    main()
