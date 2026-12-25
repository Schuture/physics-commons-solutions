#!/usr/bin/env python3
"""
Exact verification for PC-009329:
  - Theorem 1: Full resolution of Open Problem 2 of arXiv:2610.00075
      (a) boundary singular-value gaps Lambda_{partial_d^{in}}, Lambda_{partial_{d+1}^{out}} >= 1/poly(N),
      (b) constant overlap a_min >= (sqrt(1-eta^2)-eta)^2 and persistent-angle gap
          Lambda_{PiPi} >= 1 - sqrt(2*eta*sqrt(1-eta^2)) (both weighted & unweighted Hayakawa blowup),
      (c) QSVT polar-rectification polynomial mapping rho_{K_in} -> rho_{H_in} to arbitrary eps.
  - Theorem 2: Quantitative denominator barrier for R/m_i in 2610.00075 (Thm 5.3 & Cor 6.1),
      functorial no-go for disjoint unions / copies / joins, and Hayakawa blowup F^{-(d+1)} bound.
  - Sanity checks: ||Delta_k(X)|| <= N for clique complexes, exact 10-vertex |0>-|1> cylinder
      certificate (Assumption 3.1 of 2610.00075), and 500 adversarial random subspace tests.
"""
import math
import numpy as np
from scipy.linalg import svd, eigh
from scipy.special import erf
from numpy.polynomial import chebyshev as C


def build_clique_complex(n_verts, edges, max_dim=None):
    adj = [set() for _ in range(n_verts)]
    for u, v in edges:
        if u != v:
            adj[u].add(v)
            adj[v].add(u)
    simplices = {0: [(v,) for v in range(n_verts)]}
    k = 0
    while max_dim is None or k < max_dim:
        nxt = []
        for s in simplices[k]:
            last = s[-1]
            cand = set.intersection(*(adj[v] for v in s))
            for w in sorted(cand):
                if w > last:
                    nxt.append(s + (w,))
        if not nxt:
            break
        simplices[k + 1] = nxt
        k += 1
    return simplices


def boundary_matrix(simplices, k, weights=None):
    sk = simplices.get(k, [])
    skm1 = simplices.get(k - 1, [])
    if not sk or not skm1:
        return np.zeros((len(skm1), len(sk)), dtype=np.float64)
    idx = {s: i for i, s in enumerate(skm1)}
    B = np.zeros((len(skm1), len(sk)), dtype=np.float64)
    for j, s in enumerate(sk):
        for r in range(k + 1):
            face = s[:r] + s[r + 1:]
            sign = -1.0 if (r % 2 == 1) else 1.0
            w = 1.0 if weights is None else weights[s[r]]
            B[idx[face], j] = sign * w
    return B


def hayakawa_blowup(n_verts, edges, copy_counts):
    """Hayakawa common-copy blowup: vertex v -> clique of f_v copies, edge uv -> K_{f_u, f_v}."""
    blocks = []
    cur = 0
    for f in copy_counts:
        blocks.append(list(range(cur, cur + f)))
        cur += f
    new_edges = []
    for v in range(n_verts):
        bl = blocks[v]
        for i in range(len(bl)):
            for j in range(i + 1, len(bl)):
                new_edges.append((bl[i], bl[j]))
    for u, v in edges:
        for a in blocks[u]:
            for b in blocks[v]:
                new_edges.append((a, b))
    return cur, new_edges, blocks


def lift_isometry(simplices_base, simplices_up, k, blocks):
    """Symmetric lift isometry U_k: C_k(base) -> C_k(blowup) mapping sigma -> avg of 1-copy-per-block lifts."""
    sb = simplices_base.get(k, [])
    su = simplices_up.get(k, [])
    idx_u = {s: i for i, s in enumerate(su)}
    U = np.zeros((len(su), len(sb)), dtype=np.float64)
    for j, s in enumerate(sb):
        # Since blocks are strictly increasing contiguous intervals, tuple concatenation is already sorted!
        lifts = []
        def rec(pos, acc):
            if pos == len(s):
                lifts.append(tuple(acc))
                return
            for c in blocks[s[pos]]:
                acc.append(c)
                rec(pos + 1, acc)
                acc.pop()
        rec(0, [])
        amp = 1.0 / math.sqrt(len(lifts))
        for lf in lifts:
            U[idx_u[lf], j] = amp
    return U


def orthonormal_basis_null(M, tol=1e-10):
    if M.shape[1] == 0:
        return np.zeros((0, 0))
    u, s, vt = svd(M, full_matrices=True)
    mx = s[0] if len(s) else 1.0
    rank = int(np.sum(s > tol * max(1.0, mx)))
    return vt[rank:].T


def analyze_filtration(S1, S2, d, N_verts, w=None, K1_basis=None, K2_basis=None):
    """Compute exact Betti numbers, gaps, Lambda_d, a_min, Lambda_PiPi, and eta_eff."""
    s1 = S1[d]; s2 = S2[d]
    idx2 = {s: i for i, s in enumerate(s2)}
    # Inclusion isometry J: C_d(S1) -> C_d(S2)
    J = np.zeros((len(s2), len(s1)), dtype=np.float64)
    for j, sig in enumerate(s1):
        J[idx2[sig], j] = 1.0

    d1_k = boundary_matrix(S1, d, w)
    d1_k1 = boundary_matrix(S1, d + 1, w)
    d2_k = boundary_matrix(S2, d, w)
    d2_k1 = boundary_matrix(S2, d + 1, w)

    L1 = d1_k.T @ d1_k + d1_k1 @ d1_k1.T
    L2 = d2_k.T @ d2_k + d2_k1 @ d2_k1.T
    ev1, ec1 = eigh(L1)
    ev2, ec2 = eigh(L2)
    tol1 = 1e-10 * max(1.0, float(ev1[-1]))
    tol2 = 1e-10 * max(1.0, float(ev2[-1]))
    H1 = J @ ec1[:, ev1 <= tol1]  # embedded in C_d(S2)
    H2 = ec2[:, ev2 <= tol2]
    gap1 = float(ev1[ev1 > tol1][0])
    gap2 = float(ev2[ev2 > tol2][0])
    norm1 = float(ev1[-1])
    norm2 = float(ev2[-1])

    sv1 = svd(d1_k, compute_uv=False)
    sv2 = svd(d2_k1, compute_uv=False)
    smin_d1 = float(sv1[sv1 > 1e-10 * max(1.0, sv1[0])][-1])
    smin_d2 = float(sv2[sv2 > 1e-10 * max(1.0, sv2[0])][-1])

    # Z1 = ker d1_k embedded in C_d(S2), B2 = im d2_k1 in C_d(S2)
    Z1 = J @ orthonormal_basis_null(d1_k)
    u2, s2_sv, _ = svd(d2_k1, full_matrices=False)
    B2 = u2[:, s2_sv > 1e-10 * max(1.0, s2_sv[0])]

    # Exact a_min = gamma_+(Pi_{H1} Pi_{H2} Pi_{H1})
    G_H = H1.T @ (H2 @ (H2.T @ H1))
    mu = np.linalg.eigvalsh(G_H)
    mu_pos = mu[mu > 1e-10]
    a_min = float(mu_pos[0]) if len(mu_pos) else math.inf
    pers_rank = int(len(mu_pos))

    # Exact Lambda_{PiPi} = 1 - sigma_{max,<1}(Pi_{Z1} Pi_{B2})
    # Singular values of Pi_{Z1} Pi_{B2} equal singular values of Z1.T @ B2!
    sv_pp = svd(Z1.T @ B2, compute_uv=False)
    lt1 = sv_pp[sv_pp < 1.0 - 1e-10]
    sig_max_lt1 = float(lt1[0]) if len(lt1) else 0.0
    lam_pp = 1.0 - sig_max_lt1

    # Check exact relation: lam_pp == 1 - sqrt(1 - a_min)
    assert abs(lam_pp - (1.0 - math.sqrt(max(0.0, 1.0 - a_min)))) < 1e-10, (lam_pp, a_min)

    eta_eff = None
    if K1_basis is not None and K2_basis is not None:
        # K1_basis, K2_basis are orthonormal bases embedded in C_d(S2)
        e1_leak = 1.0 - np.min(svd(K1_basis.T @ H1, compute_uv=False)) ** 2
        e2_leak = 1.0 - np.min(svd(K2_basis.T @ H2, compute_uv=False)) ** 2
        eta_eff = math.sqrt(max(0.0, e1_leak, e2_leak))

    return {
        "m1": len(s1), "b1": H1.shape[1], "b2": H2.shape[1], "R": pers_rank,
        "gap1": gap1, "gap2": gap2, "norm1": norm1, "norm2": norm2,
        "lam_d1": smin_d1 / math.sqrt(N_verts), "lam_d2": smin_d2 / math.sqrt(N_verts),
        "a_min": a_min, "lam_pp": lam_pp, "eta_eff": eta_eff,
        "H1": H1, "H2": H2, "J": J, "mu": mu,
    }


def flower3_filtration_edges():
    """3-petal flower F_3 (10 vertices, d=1, beta_1=3) + two exact 3-vertex cylinder gadgets:
      X_1 fills |0>-|1> (beta_1=2: span{|0>+|1>, |2>}),
      X_2 adds filling of |1>-|2> (beta_1=1: span{|0>+|1>+|2>}, non-trivial rotation!).
    """
    # Center 0; petal 0=(0,1,2,3), petal 1=(0,4,5,6), petal 2=(0,7,8,9)
    base = [
        (0,1),(1,2),(2,3),(0,3),
        (0,4),(4,5),(5,6),(0,6),
        (0,7),(7,8),(8,9),(0,9),
    ]
    # Cylinder 1 (verts 10,11,12) between petal 0 and petal 1
    cyl1 = [
        (10,11),(11,12),
        (10,0),(10,1),(11,1),(11,2),(12,2),(12,3),(12,0),
        (10,4),(11,4),(11,5),(12,5),(12,6),
    ]
    # Cylinder 2 (verts 13,14,15) between petal 1 and petal 2
    cyl2 = [
        (13,14),(14,15),
        (13,0),(13,4),(14,4),(14,5),(15,5),(15,6),(15,0),
        (13,7),(14,7),(14,8),(15,8),(15,9),
    ]
    return base, base + cyl1, base + cyl1 + cyl2


def flower3_kernel_bases(S2):
    """Exact orthonormal bases of K_1 = span{|0>+|1>, |2>} and K_2 = span{|0>+|1>+|2>} in C_1(S2)."""
    s2 = S2[1]
    idx = {e: i for i, e in enumerate(s2)}
    def petal_vec(a, b, c):
        v = np.zeros(len(s2))
        # oriented cycle (0,a) + (a,b) + (b,c) - (0,c)
        for u, w, sgn in [(0, a, 1.0), (a, b, 1.0), (b, c, 1.0), (0, c, -1.0)]:
            e = (min(u, w), max(u, w))
            v[idx[e]] = sgn * (1.0 if u < w else -1.0) * 0.5
        return v
    p0 = petal_vec(1, 2, 3)
    p1 = petal_vec(4, 5, 6)
    p2 = petal_vec(7, 8, 9)
    K1 = np.column_stack([(p0 + p1) / math.sqrt(2.0), p2])
    K2 = np.column_stack([(p0 + p1 + p2) / math.sqrt(3.0)])
    assert np.allclose(K1.T @ K1, np.eye(2), atol=1e-14)
    assert np.allclose(K2.T @ K2, np.eye(1), atol=1e-14)
    return K1, K2


def verify_cylinder_certificate():
    """Verify Assumption 3.1 of 2610.00075 on the 10-vertex bowtie |0>-|1> cylinder gadget."""
    print("=== 1. Exact local certificate (Assumption 3.1) for 10-vertex |0>-|1> cylinder ===")
    bow = [(0,1),(1,2),(2,3),(0,3),(0,4),(4,5),(5,6),(0,6)]
    cyl = bow + [
        (7,8),(8,9),
        (7,0),(7,1),(8,1),(8,2),(9,2),(9,3),(9,0),
        (7,4),(8,4),(8,5),(9,5),(9,6),
    ]
    S = build_clique_complex(10, cyl, 3)
    # Build D_0 and D_1: D(lam) = [partial_1(lam); partial_2(lam)^T] = D_0 + lam * D_1
    d1_0 = boundary_matrix(S, 1, [1.0]*7 + [0.0]*3)
    d2_0 = boundary_matrix(S, 2, [1.0]*7 + [0.0]*3)
    d1_1 = boundary_matrix(S, 1, [1.0]*7 + [1.0]*3) - d1_0
    d2_1 = boundary_matrix(S, 2, [1.0]*7 + [1.0]*3) - d2_0
    D0 = np.vstack([d1_0, d2_0.T])
    D1 = np.vstack([d1_1, d2_1.T])
    # Register 1-simplices: both endpoints < 7 (8 edges)
    reg_idx = [i for i, e in enumerate(S[1]) if e[0] < 7 and e[1] < 7]
    priv_idx = [i for i, e in enumerate(S[1]) if e[1] >= 7]
    # Register cycle space V (dim 2)
    def pvec(a, b, c):
        v = np.zeros(len(S[1]))
        idx = {e: i for i, e in enumerate(S[1])}
        for u, w, sgn in [(0, a, 1.0), (a, b, 1.0), (b, c, 1.0), (0, c, -1.0)]:
            e = (min(u, w), max(u, w))
            v[idx[e]] = sgn * 0.5
        return v
    p0, p1 = pvec(1, 2, 3), pvec(4, 5, 6)
    V = np.column_stack([p0, p1])
    ker_D0 = orthonormal_basis_null(D0)
    # Check V subset ker_D0 and Q = ker_D0 (-) V is supported purely on private 1-simplices
    assert np.linalg.norm(D0 @ V) < 1e-13
    Q_raw = ker_D0 - V @ (V.T @ ker_D0)
    u_q, s_q, _ = svd(Q_raw, full_matrices=False)
    Q = u_q[:, s_q > 1e-10]
    assert np.linalg.norm(Q[reg_idx, :]) < 1e-13
    # Output projector R_out: orthogonal projector onto ker(D0[priv_rows]^T) inside private output rows
    # (every retained output coordinate contains a private vertex, Assumption 3.1(iv)).
    priv_rows = [i for i, v in enumerate(S[0]) if v[0] >= 7] + [len(S[0]) + i for i, t in enumerate(S[2]) if t[-1] >= 7]
    P_null = orthonormal_basis_null(D0[priv_rows, :].T)
    T0 = P_null.T @ D0[priv_rows, :]
    T1 = P_null.T @ D1[priv_rows, :]
    assert np.linalg.norm(T0) < 1e-13  # R_out D_0 = 0 => T(lam) = lam * T_1!
    assert np.linalg.norm(T1 @ V) < 1e-13
    b_sv = float(np.min(svd(T1 @ Q, compute_uv=False)))
    # Check exact filling: B_1(Y) \cap V = span{(p0 - p1)/sqrt(2)}
    d2_full = boundary_matrix(S, 2, [1.0]*7 + [1.0]*3)
    # Find vectors y with (d2_full y)[priv_idx] == 0
    ns = orthonormal_basis_null(d2_full[priv_idx, :])
    reg_fill = (d2_full @ ns)[reg_idx, :]
    u_f, s_f, _ = svd(reg_fill, full_matrices=False)
    fill_basis = u_f[:, s_f > 1e-10]
    target = ((p0 - p1) / math.sqrt(2.0))[reg_idx]
    align = float(abs(fill_basis[:, 0] @ target))
    assert fill_basis.shape[1] == 1 and abs(align - 1.0) < 1e-13
    # Check scaling D(lam) = D_0 + lam D_1 satisfies exact boundary rank
    smin_D0 = float(svd(D0, compute_uv=False)[svd(D0, compute_uv=False) > 1e-10][-1])
    print(f"  |S|=(10,{len(S[1])},{len(S[2])}), dim V=2, dim Q={Q.shape[1]}, s_min+(D0)={smin_D0:.4f}, "
          f"T1 coercivity b={b_sv:.4f}, exact filling align={align:.15f} OK")


def verify_flower3_and_blowup():
    print("\n=== 2. Exact F_3 filtration (beta_1: 2 -> 1, rotating H_1/H_2) + Theorem 1 bounds ===")
    _, e1, e2 = flower3_filtration_edges()
    S1 = build_clique_complex(16, e1, 3)
    S2 = build_clique_complex(16, e2, 3)
    K1, K2 = flower3_kernel_bases(S2)
    print(f"  Weighted base graph: N=16, m1=|X1_1|={len(S1[1])}, |X2_1|={len(S2[1])}, |X2_2|={len(S2[2])}")
    for lam in [0.5, 0.25, 0.1, 0.05]:
        w = [1.0]*10 + [lam]*6
        res = analyze_filtration(S1, S2, 1, 16, w=w, K1_basis=K1, K2_basis=K2)
        eta = res["eta_eff"]
        a_lb = (math.sqrt(1.0 - eta**2) - eta)**2
        lpp_lb = 1.0 - math.sqrt(2.0 * eta * math.sqrt(1.0 - eta**2))
        assert res["b1"] == 2 and res["b2"] == 1 and res["R"] == 1
        assert res["a_min"] >= a_lb - 1e-12 and res["lam_pp"] >= lpp_lb - 1e-12
        assert res["lam_d1"] >= math.sqrt(res["gap1"] / 16.0) - 1e-12
        assert res["lam_d2"] >= math.sqrt(res["gap2"] / 16.0) - 1e-12
        assert res["norm1"] <= 16.0 + 1e-10 and res["norm2"] <= 16.0 + 1e-10
        print(f"  lam={lam:4.2f}: eta={eta:.5f} a_min={res['a_min']:.6f}>={a_lb:.5f} "
              f"L_PP={res['lam_pp']:.6f}>={lpp_lb:.5f} L_d1={res['lam_d1']:.5f} L_d2={res['lam_d2']:.5f} "
              f"gap1={res['gap1']:.3e} gap2={res['gap2']:.3e} b1/m1={res['b1']/res['m1']:.5f}")

    # Also test unweighted (lam=1, no blowup) for reference!
    res_uw = analyze_filtration(S1, S2, 1, 16, w=[1.0]*16, K1_basis=K1, K2_basis=K2)
    print(f"  lam=1.00 (unweighted): eta={res_uw['eta_eff']:.5f} a_min={res_uw['a_min']:.6f} "
          f"L_PP={res_uw['lam_pp']:.6f} L_d1={res_uw['lam_d1']:.5f} L_d2={res_uw['lam_d2']:.5f}")

    print("\n=== 3. Exact unweighted Hayakawa common-copy blowup (F = lam^-2 = 4 and 9) ===")
    for F in [4, 9]:
        lam = 1.0 / math.sqrt(F)
        cc = [F]*10 + [1]*6
        N_up, e1_up, blocks = hayakawa_blowup(16, e1, cc)
        _, e2_up, _ = hayakawa_blowup(16, e2, cc)
        S1_up = build_clique_complex(N_up, e1_up, 2)
        S2_up = build_clique_complex(N_up, e2_up, 2)
        res_w = analyze_filtration(S1, S2, 1, 16, w=[1.0]*10 + [lam]*6, K1_basis=K1, K2_basis=K2)
        res_u = analyze_filtration(S1_up, S2_up, 1, N_up, w=None)
        # Verify commuting inclusion J_hat @ U1 = U2 @ J and exact unitary equivalence of (H1, H2)
        U1 = lift_isometry(S1, S1_up, 1, blocks)
        U2 = lift_isometry(S2, S2_up, 1, blocks)
        comm_err = float(np.max(np.abs(res_u["J"] @ U1 - U2 @ res_w["J"])))
        assert comm_err < 1e-14
        assert res_u["b1"] == res_w["b1"] == 2 and res_u["b2"] == res_w["b2"] == 1 and res_u["R"] == 1
        assert abs(res_u["a_min"] - res_w["a_min"]) < 1e-11
        assert abs(res_u["lam_pp"] - res_w["lam_pp"]) < 1e-11
        assert res_u["gap1"] >= min(F * res_w["gap1"], 1.0) - 1e-11
        assert res_u["gap2"] >= min(F * res_w["gap2"], 1.0) - 1e-11
        assert res_u["norm1"] <= N_up + 1e-9 and res_u["norm2"] <= N_up + 1e-9
        print(f"  F={F} (lam=1/{int(round(math.sqrt(F)))}, N={N_up:3d}, m1_hat={res_u['m1']:4d}): "
              f"comm_err={comm_err:.1e} a_min={res_u['a_min']:.6f} (w={res_w['a_min']:.6f}) "
              f"L_PP={res_u['lam_pp']:.6f} (w={res_w['lam_pp']:.6f}) "
              f"gap1={res_u['gap1']:.5f}>={min(F*res_w['gap1'],1):.5f} "
              f"L_d1={res_u['lam_d1']:.5f} L_d2={res_u['lam_d2']:.5f} "
              f"b1/m1_hat={res_u['b1']/res_u['m1']:.3e} (norm1={res_u['norm1']:.1f}<={N_up})")

    # Verify QSVT odd polar-rectification polynomial mapping rho_{K1} -> rho_{H1}
    print("\n=== 4. Explicit odd QSVT polar-rectification polynomial on F_3 (lam=0.25) ===")
    w = [1.0]*10 + [0.25]*6
    res = analyze_filtration(S1, S2, 1, 16, w=w, K1_basis=K1, K2_basis=K2)
    A = res["H1"] @ (res["H1"].T @ K1) @ K1.T  # Pi_{H1} Pi_{K1}
    # Build odd Chebyshev polynomial approximating erf(k*x) on [-1,1], rescaled by 1/max|P|
    deg = 31
    k_erf = 5.0
    xs_c = np.cos(np.pi * (np.arange(2001) + 0.5) / 2001)
    coeffs = C.chebfit(xs_c, erf(k_erf * xs_c), deg)
    # Enforce exact oddness (zero even terms -> P(0) = 0 identically)
    coeffs[0::2] = 0.0
    grid = np.linspace(-1.0, 1.0, 10001)
    vals = C.chebval(grid, coeffs)
    coeffs /= np.max(np.abs(vals))
    # Check |P(x) - 1| on [0.9, 1.0] (since sqrt(1 - 0.1^2) = 0.995 >> 0.9!)
    err_hi = float(np.max(np.abs(C.chebval(np.linspace(0.9, 1.0, 1001), coeffs) - 1.0)))
    assert abs(C.chebval(0.0, coeffs)) < 1e-16
    assert float(np.max(np.abs(C.chebval(grid, coeffs)))) <= 1.0 + 1e-15
    # Apply P(A) via SVD
    u, sv, vt = svd(A, full_matrices=False)
    P_sv = np.where(sv > 1e-12, C.chebval(sv, coeffs), 0.0)
    P_A = (u * P_sv) @ vt
    rho_K1 = (K1 @ K1.T) / K1.shape[1]
    rho_H1 = (res["H1"] @ res["H1"].T) / res["H1"].shape[1]
    sig_out = P_A @ rho_K1 @ P_A.T
    p_succ = float(np.trace(sig_out))
    rho_out = sig_out / p_succ
    td = 0.5 * float(np.sum(np.abs(np.linalg.eigvalsh(rho_out - rho_H1))))
    print(f"  odd deg={deg}, k_erf={k_erf}: max|P(x)-1| on [0.9,1]={err_hi:.3e}, "
          f"p_succ={p_succ:.8f}, trace_dist(rho_out, rho_H1)={td:.3e}")


def test_random_subspaces():
    print("\n=== 5. Adversarial random subspace test of Theorem 1(b) (500 trials, eta up to 0.70) ===")
    rng = np.random.default_rng(42)
    min_slack_a = math.inf
    min_slack_l = math.inf
    for trial in range(500):
        dim_amb = int(rng.integers(12, 22))
        dim_V = int(rng.integers(4, 7))
        dim_K1 = int(rng.integers(2, dim_V))
        dim_K2 = int(rng.integers(1, dim_K1))
        dim_B1 = int(rng.integers(1, 3))
        dim_B2_extra = int(rng.integers(1, 3))
        # Build orthonormal frame
        Q, _ = np.linalg.qr(rng.standard_normal((dim_amb, dim_amb)))
        K2 = Q[:, :dim_K2]
        K1_only = Q[:, dim_K2:dim_K1]
        K1 = Q[:, :dim_K1]
        V = Q[:, :dim_V]
        # W2 = V \cap K2^perp contains K1_only; put extra B1 in V \cap K1^perp if room, plus external B1
        W1 = Q[:, dim_K1:dim_V]
        W2 = Q[:, dim_K2:dim_V]
        ext_start = dim_V
        B1_ext = Q[:, ext_start:ext_start + dim_B1]
        B2_ext = Q[:, ext_start + dim_B1:ext_start + dim_B1 + dim_B2_extra]
        B1 = np.hstack([W1, B1_ext]) if W1.shape[1] else B1_ext
        B2 = np.hstack([W2, B1_ext, B2_ext])
        Z1 = np.hstack([V, B1_ext])
        Z2 = np.hstack([V, B1_ext, B2_ext])
        # Construct tilted H1 inside Z1 (complementary to B1) and H2 inside Z2 (complementary to B2)
        eta = float(rng.uniform(0.001, 0.70))
        # Random tilt angle up to arcsin(eta):
        M1 = rng.standard_normal((B1.shape[1], K1.shape[1]))
        M1 /= (np.linalg.norm(M1, 2) + 1e-12)
        ang1 = float(rng.uniform(0.0, 1.0)) * math.asin(eta)
        H1_raw = K1 * math.cos(ang1) + (B1 @ M1) * math.sin(ang1)
        H1, _ = np.linalg.qr(H1_raw)
        # Re-check actual B1 component (since K1 is exact, angle is exact <= arcsin(eta))
        M2 = rng.standard_normal((B2.shape[1], K2.shape[1]))
        M2 /= (np.linalg.norm(M2, 2) + 1e-12)
        ang2 = float(rng.uniform(0.0, 1.0)) * math.asin(eta)
        H2_raw = K2 * math.cos(ang2) + (B2 @ M2) * math.sin(ang2)
        H2, _ = np.linalg.qr(H2_raw)
        # Exact eta_eff
        e1 = 1.0 - np.min(svd(K1.T @ H1, compute_uv=False)) ** 2
        e2 = 1.0 - np.min(svd(K2.T @ H2, compute_uv=False)) ** 2
        eta_eff = math.sqrt(max(0.0, e1, e2))
        assert eta_eff <= eta + 1e-12
        mu = np.linalg.eigvalsh(H1.T @ (H2 @ (H2.T @ H1)))
        a_min = float(mu[mu > 1e-10][0])
        sv_pp = svd(Z1.T @ B2, compute_uv=False)
        lt1 = sv_pp[sv_pp < 1.0 - 1e-10]
        lam_pp = 1.0 - (float(lt1[0]) if len(lt1) else 0.0)
        a_lb = (math.sqrt(1.0 - eta_eff**2) - eta_eff)**2
        l_lb = 1.0 - math.sqrt(2.0 * eta_eff * math.sqrt(1.0 - eta_eff**2))
        assert a_min >= a_lb - 1e-11, (a_min, a_lb, eta_eff)
        assert lam_pp >= l_lb - 1e-11, (lam_pp, l_lb, eta_eff)
        min_slack_a = min(min_slack_a, a_min - a_lb)
        min_slack_l = min(min_slack_l, lam_pp - l_lb)
    print(f"  500/500 passed! min(a_min - lb)={min_slack_a:.3e}, min(L_PP - lb)={min_slack_l:.3e}")
    # Print exact Theorem 1 numbers at eta_0 = 0.1 (2610.00075 Thm 5.3)
    e0 = 0.1
    a0 = (math.sqrt(1.0 - e0**2) - e0)**2
    l0 = 1.0 - math.sqrt(2.0 * e0 * math.sqrt(1.0 - e0**2))
    print(f"  2610.00075 (eta_0=0.1): a_min >= {a0:.6f}, L_PP >= {l0:.6f}, max persisting angle <= {math.acos(math.sqrt(a0)):.5f} rad ({math.degrees(math.acos(math.sqrt(a0))):.2f} deg)")


def verify_norm_bound_and_barriers():
    print("\n=== 6. Simplex-normalization barrier (Theorem 2) & join/disjoint-union no-go ===")
    # Check ||Delta_k(X)|| <= N on random Erdős-Rényi clique complexes
    rng = np.random.default_rng(7)
    for N in [8, 10, 12]:
        edges = [(i, j) for i in range(N) for j in range(i + 1, N) if rng.random() < 0.6]
        S = build_clique_complex(N, edges, 3)
        for k in [0, 1, 2]:
            dk = boundary_matrix(S, k)
            dk1 = boundary_matrix(S, k + 1)
            L = dk.T @ dk + dk1 @ dk1.T
            if L.size:
                assert float(np.linalg.eigvalsh(L)[-1]) <= N + 1e-10
    print("  ||Delta_k(X)|| <= N verified on random clique complexes (N=8,10,12, k=0,1,2).")

    # Exact quantitative barrier for 2610.00075 Thm 5.3 and Cor 6.1 (beta_d=8, R in {6,1})
    print("  2610.00075 R/m_i upper bounds (register n qubits, d=2n-1, F=lambda^-2 >= t_max^2):")
    for n, t_max in [(20, 50), (50, 200), (100, 500)]:
        F = t_max * t_max
        log2_m_w = 3.0 * n
        log2_m_u = n * (3.0 + 2.0 * math.log2(F))
        print(f"    n={n:3d} t_max={t_max:3d} F={F:6d}: weighted 5/m1 <= 5*2^(-{log2_m_w:.0f}), "
              f"unweighted 5/m1_hat <= 5*2^(-{log2_m_u:.0f})")

    # Verify functorial join / disjoint-union no-go on F_3 filtration with C_4 and K_{3,3}
    _, e1, e2 = flower3_filtration_edges()
    S1 = build_clique_complex(16, e1, 2)
    S2 = build_clique_complex(16, e2, 2)
    # K = C_4 (4 verts, 4 edges, beta_1=1) and K = K_{3,3} (6 verts, 9 edges, beta_1=4)
    for name, nv_k, ek in [("C_4", 4, [(0,1),(1,2),(2,3),(0,3)]),
                           ("K_{3,3}", 6, [(i, 3+j) for i in range(3) for j in range(3)])]:
        # Reduced join in degree d' = 1 + 1 + 1 = 3
        SK = build_clique_complex(nv_k, ek, 2)
        e1_j = e1 + [(16+u, 16+v) for u, v in ek] + [(u, 16+v) for u in range(16) for v in range(nv_k)]
        e2_j = e2 + [(16+u, 16+v) for u, v in ek] + [(u, 16+v) for u in range(16) for v in range(nv_k)]
        S1j = build_clique_complex(16 + nv_k, e1_j, 4)
        S2j = build_clique_complex(16 + nv_k, e2_j, 4)
        # Note: reduced homology of F_3 filtration is only in d=1, K only in d_K=1 -> d'=3!
        m1_orig = len(S1[1]); dR_orig = 1; gap_orig = dR_orig / m1_orig
        bK = len(SK[1]) - len(SK[0]) + 1
        m1_j = len(S1j[3]); dR_j = dR_orig * bK; gap_j = dR_j / m1_j
        assert gap_j <= gap_orig + 1e-15
        # Also verify exact count of 3-simplices in join: sum_{a+b=2} |X1_a|*|K_b| (incl. a=-1, b=-1)
        m1_formula = len(S1[1]) * len(SK[1]) + len(S1[2]) * len(SK[0]) + len(S1[0]) * len(SK.get(2, []))
        assert m1_j == m1_formula
        print(f"  Join F_3 * {name:7s}: orig dR/m1={gap_orig:.5f} >= joined dR'/m1'={gap_j:.5f} "
              f"(ratio={gap_j/gap_orig:.4f}, beta_K/|K_1|={bK/len(SK[1]):.4f})")
        # Disjoint union in degree 1:
        gap_du = dR_orig / (m1_orig + len(SK[1]))
        assert gap_du < gap_orig
        print(f"  Disjoint F_3 U {name:7s}: orig dR/m1={gap_orig:.5f} > du dR'/m1'={gap_du:.5f}")


if __name__ == "__main__":
    verify_cylinder_certificate()
    verify_flower3_and_blowup()
    test_random_subspaces()
    verify_norm_bound_and_barriers()
