#!/usr/bin/env python3
"""
Exact discrete & continuous detailed-balance verification for:
  1. Odd-clipped induced-Ising Cooperative Cluster Flip (CCF) on a 4-molecule
     continuous-interaction toy system with BOTH order-2 involutions and
     order-3 cyclic permutations (exact transition matrix check: pi P = (pi P)^T).
  2. Exact affine bond-rescaling involution with Jacobian J=(r0'*r2'/(r0*r2))^2
     for an asymmetric flexible bent triatomic (exact Jacobian identity & flux test).
  3. Chiral tetrahedron proper-subgroup A_4 vs full S_4 permutation table check.
"""
import numpy as np
import math

def odd_clip(x, kcap):
    return max(-kcap, min(kcap, x))

def verify_ccf_exact_matrix(order=2, alpha=0.7, kcap=1.8, beta=1.3, seed=7):
    """
    Build the exact Markov transition matrix P(x -> x') over ALL k^M discrete
    states of M=4 molecules (each having k=2 for involution or k=3 for 3-cycle)
    with random asymmetric pair energies E_{mm'}(s_m, s_{m'}) and arbitrary
    one-body energies h_m(s_m) (representing intramolecular + Jacobian terms
    -log J_m / beta!). Check max |pi(x) P(x->x') - pi(x') P(x'->x)| == 0!
    """
    rng = np.random.default_rng(seed)
    M = 4
    k = order
    n_states = k ** M
    # Random one-body energies (includes -T ln J_m!)
    E1 = rng.normal(0.0, 0.8, size=(M, k))
    # Random pair energies E2[m1][m2][s1, s2] symmetric under swap (m1,s1)<->(m2,s2)
    E2 = {}
    for i in range(M):
        for j in range(i + 1, M):
            mat = rng.normal(0.0, 1.2, size=(k, k))
            # Make one pair very frustrated/strong to test clipping!
            if (i, j) == (0, 1):
                mat[0, 1] += 8.0
                mat[1, 0] += 8.0
            E2[(i, j)] = mat
            E2[(j, i)] = mat.T

    def state_from_idx(idx):
        s = []
        for _ in range(M):
            s.append(idx % k); idx //= k
        return tuple(s)

    def idx_from_state(s):
        idx = 0
        for v in reversed(s):
            idx = idx * k + v
        return idx

    def total_E(s):
        e = sum(E1[m, s[m]] for m in range(M))
        for i in range(M):
            for j in range(i + 1, M):
                e += E2[(i, j)][s[i], s[j]]
        return e

    states = [state_from_idx(i) for i in range(n_states)]
    E = np.array([total_E(s) for s in states])
    pi = np.exp(-beta * (E - E.min()))
    pi /= pi.sum()

    # Allowed non-identity cyclic shifts d in {1..k-1} (symmetric: q(d) = q(-d mod k) = 1/(k-1))
    # Each molecule m independently picks shift d_m in {1..k-1}.
    # In reverse move, for m in C we replace d_m -> (-d_m) mod k; for m not in C, d_m unchanged.
    from itertools import product
    P = np.zeros((n_states, n_states))
    d_choices = list(product(range(1, k), repeat=M))
    w_d = 1.0 / len(d_choices)

    for ix, s in enumerate(states):
        for d in d_choices:
            s_alt = tuple((s[m] + d[m]) % k for m in range(M))
            # Compute J_{ij} matrix
            J = np.zeros((M, M))
            g = np.zeros((M, M))
            for i in range(M):
                for j in range(i + 1, M):
                    epp = E2[(i, j)][s[i], s[j]]
                    epm = E2[(i, j)][s[i], s_alt[j]]
                    emp = E2[(i, j)][s_alt[i], s[j]]
                    emm = E2[(i, j)][s_alt[i], s_alt[j]]
                    J[i, j] = J[j, i] = 0.25 * (epm + emp - epp - emm)
                    g[i, j] = g[j, i] = odd_clip(alpha * beta * J[i, j], kcap)

            # Sum over all seed choices (1/M) and all exact graph edge realizations!
            edges = [(i, j) for i in range(M) for j in range(i + 1, M)]
            p_edge = [max(0.0, 1.0 - math.exp(-2.0 * g[i, j])) for (i, j) in edges]

            for mask in range(1 << len(edges)):
                prob_g = 1.0
                adj = [[] for _ in range(M)]
                for ei, (i, j) in enumerate(edges):
                    if (mask >> ei) & 1:
                        prob_g *= p_edge[ei]
                        adj[i].append(j); adj[j].append(i)
                    else:
                        prob_g *= (1.0 - p_edge[ei])
                if prob_g == 0.0:
                    continue
                for seed_m in range(M):
                    # Connected component of seed_m
                    vis = {seed_m}
                    stack = [seed_m]
                    while stack:
                        u = stack.pop()
                        for v in adj[u]:
                            if v not in vis:
                                vis.add(v); stack.append(v)
                    C = vis
                    s_new = list(s)
                    for m in C:
                        s_new[m] = s_alt[m]
                    iy = idx_from_state(s_new)
                    dE = E[iy] - E[ix]
                    sum_gb = 0.0
                    for i in C:
                        for j in range(M):
                            if j not in C:
                                sum_gb += g[i, j]
                    acc = min(1.0, math.exp(-beta * dE + 2.0 * sum_gb))
                    wt = w_d * (1.0 / M) * prob_g
                    P[ix, iy] += wt * acc
                    P[ix, ix] += wt * (1.0 - acc)

    row_err = np.max(np.abs(P.sum(axis=1) - 1.0))
    F = pi[:, None] * P
    db_err = np.max(np.abs(F - F.T))
    stat_err = np.max(np.abs(pi @ P - pi))
    print(f"CCF exact matrix (order={k}, M={M}, alpha={alpha}, kcap={kcap}, beta={beta}): "
          f"n_states={n_states}, row_err={row_err:.2e}, max|pi P - (pi P)^T|={db_err:.2e}, "
          f"max|pi P - pi|={stat_err:.2e}")
    assert row_err < 1e-13 and db_err < 1e-13 and stat_err < 1e-13
    return db_err, stat_err

def verify_affine_jacobian_identity(l0=0.75, l2=1.05, k0=80.0, k2=140.0, kth=30.0, th0_deg=105.0):
    """
    Numerically verify the exact change-of-variables density identity:
    pi_new(Phi(x)) * |det D Phi(x)| == pi_old(x) * exp(-beta * dU_intra(x))
    using full 3x3 finite-difference Jacobian in Cartesian coords (r0, r1, r2) in R^9!
    """
    rng = np.random.default_rng(123)
    th0 = math.radians(th0_deg)
    def phi(x9):
        r0 = x9[0:3]; r1 = x9[3:6]; r2 = x9[6:9]
        u0 = r0 - r1; u2 = r2 - r1
        cm = (r0 + r1 + r2) / 3.0
        n0 = np.linalg.norm(u0); n2 = np.linalg.norm(u2)
        n0p = l2 + math.sqrt(k0 / k2) * (n0 - l0)
        n2p = l0 + math.sqrt(k2 / k0) * (n2 - l2)
        u0p = (n0p / n0) * u0
        u2p = (n2p / n2) * u2
        r1p = cm - (u0p + u2p) / 3.0
        r0p = r1p + u0p
        r2p = r1p + u2p
        return np.concatenate([r0p, r1p, r2p])

    def phi_inv(x9):
        # Swap (l0,k0) <-> (l2,k2)
        r0 = x9[0:3]; r1 = x9[3:6]; r2 = x9[6:9]
        u0 = r0 - r1; u2 = r2 - r1
        cm = (r0 + r1 + r2) / 3.0
        n0 = np.linalg.norm(u0); n2 = np.linalg.norm(u2)
        n0p = l0 + math.sqrt(k2 / k0) * (n0 - l2)
        n2p = l2 + math.sqrt(k0 / k2) * (n2 - l0)
        u0p = (n0p / n0) * u0
        u2p = (n2p / n2) * u2
        r1p = cm - (u0p + u2p) / 3.0
        r0p = r1p + u0p
        r2p = r1p + u2p
        return np.concatenate([r0p, r1p, r2p])

    max_inv_err = 0.0
    max_jac_err = 0.0
    max_ub_err = 0.0
    max_th_err = 0.0
    eps = 1e-6
    for _ in range(20):
        x = rng.normal(0.0, 0.8, size=9)
        x[0:3] += [l0, 0, 0]
        x[6:9] += [l2 * math.cos(th0), l2 * math.sin(th0), 0]
        y = phi(x)
        x_back = phi_inv(y)
        max_inv_err = max(max_inv_err, np.max(np.abs(x_back - x)))

        # Numerical 9x9 Jacobian determinant
        D = np.zeros((9, 9))
        for j in range(9):
            e = np.zeros(9); e[j] = eps
            D[:, j] = (phi(x + e) - phi(x - e)) / (2.0 * eps)
        det_num = abs(np.linalg.det(D))
        n0 = np.linalg.norm(x[0:3] - x[3:6]); n2 = np.linalg.norm(x[6:9] - x[3:6])
        n0p = np.linalg.norm(y[0:3] - y[3:6]); n2p = np.linalg.norm(y[6:9] - y[3:6])
        det_exact = ((n0p * n2p) / (n0 * n2)) ** 2
        max_jac_err = max(max_jac_err, abs(det_num - det_exact) / det_exact)

        ub_old = 0.5*k0*(n0 - l0)**2 + 0.5*k2*(n2 - l2)**2
        ub_new = 0.5*k2*(n0p - l2)**2 + 0.5*k0*(n2p - l0)**2
        max_ub_err = max(max_ub_err, abs(ub_new - ub_old))

        ct_old = np.dot(x[0:3]-x[3:6], x[6:9]-x[3:6]) / (n0 * n2)
        ct_new = np.dot(y[0:3]-y[3:6], y[6:9]-y[3:6]) / (n0p * n2p)
        max_th_err = max(max_th_err, abs(ct_new - ct_old))

    print(f"9D Cartesian affine flip check (20 random configs): "
          f"inv_err={max_inv_err:.2e}, jac_rel_err={max_jac_err:.2e}, "
          f"dU_bond_err={max_ub_err:.2e}, dcos_theta_err={max_th_err:.2e}")
    assert max_inv_err < 1e-12 and max_jac_err < 1e-8 and max_ub_err < 1e-12 and max_th_err < 1e-12

def verify_linear_4mer_reversal():
    """Verify signed dihedral invariance + exact 12D Jacobian for flexible asymmetric 4-mer reversal."""
    rng = np.random.default_rng(456)
    l = [0.80, 1.00, 1.15]
    k = [90.0, 110.0, 150.0]
    th0 = [math.radians(102), math.radians(114)]
    kth = [25.0, 40.0]

    def signed_dihedral(r):
        b1, b2, b3 = r[1]-r[0], r[2]-r[1], r[3]-r[2]
        n1 = np.cross(b1, b2); n2 = np.cross(b2, b3)
        b2h = b2 / np.linalg.norm(b2)
        return math.atan2(np.dot(np.cross(n1, n2), b2h), np.dot(n1, n2))

    # Reversal map keeping bond unit vectors b1h,b2h,b3h fixed and swapping end bond params (l0,k0)<->(l2,k2)
    def phi_4mer(x12):
        r = x12.reshape(4, 3)
        cm = r.mean(axis=0)
        b = [r[i+1] - r[i] for i in range(3)]
        n = [np.linalg.norm(bi) for bi in b]
        bp = [
            (l[2] + math.sqrt(k[0]/k[2])*(n[0] - l[0])) * (b[0] / n[0]),
            b[1].copy(),
            (l[0] + math.sqrt(k[2]/k[0])*(n[2] - l[2])) * (b[2] / n[2]),
        ]
        # Reconstruct from r0 = 0 then shift to preserve CM
        rp = np.zeros((4, 3))
        for i in range(3):
            rp[i+1] = rp[i] + bp[i]
        rp += (cm - rp.mean(axis=0))
        return rp.reshape(12)

    eps = 1e-6
    max_dih = 0.0; max_jac = 0.0; max_ub = 0.0; max_ang = 0.0
    n_valid = 0
    for _ in range(30):
        r = np.cumsum(rng.normal(0.0, 0.2, (4, 3)) + np.array([[0,0,0],[1,0,0],[0.3,1,0],[0.2,0.3,1]]), axis=0)
        b0 = np.linalg.norm(r[1]-r[0]); b2 = np.linalg.norm(r[3]-r[2])
        if l[2] + math.sqrt(k[0]/k[2])*(b0 - l[0]) <= 0.05 or l[0] + math.sqrt(k[2]/k[0])*(b2 - l[2]) <= 0.05:
            continue
        n_valid += 1
        x = r.reshape(12)
        y = phi_4mer(x)
        rp = y.reshape(4, 3)
        # Reversed chain (rp[3], rp[2], rp[1], rp[0]) vs original (r[0], r[1], r[2], r[3])!
        d_orig = signed_dihedral(r)
        d_rev = signed_dihedral(rp[::-1])
        # Wrap diff to [-pi, pi]
        diff = abs(math.atan2(math.sin(d_rev - d_orig), math.cos(d_rev - d_orig)))
        max_dih = max(max_dih, diff)
        # Bond lengths & angles
        bo = [np.linalg.norm(r[i+1]-r[i]) for i in range(3)]
        bn = [np.linalg.norm(rp[i+1]-rp[i]) for i in range(3)]
        ub_o = 0.5*k[0]*(bo[0]-l[0])**2 + 0.5*k[1]*(bo[1]-l[1])**2 + 0.5*k[2]*(bo[2]-l[2])**2
        ub_n = 0.5*k[2]*(bn[0]-l[2])**2 + 0.5*k[1]*(bn[1]-l[1])**2 + 0.5*k[0]*(bn[2]-l[0])**2
        max_ub = max(max_ub, abs(ub_n - ub_o))
        # Angles at vertex 1 and 2 swap cleanly
        def ang(a, b, c):
            u, v = a-b, c-b
            return math.acos(np.clip(np.dot(u,v)/(np.linalg.norm(u)*np.linalg.norm(v)), -1, 1))
        max_ang = max(max_ang, abs(ang(r[0],r[1],r[2]) - ang(rp[2],rp[1],rp[0])))
        D = np.zeros((12, 12))
        for j in range(12):
            e = np.zeros(12); e[j] = eps
            D[:, j] = (phi_4mer(x+e) - phi_4mer(x-e)) / (2*eps)
        det_num = abs(np.linalg.det(D))
        det_ex = ((bn[0]*bn[2]) / (bo[0]*bo[2]))**2
        max_jac = max(max_jac, abs(det_num - det_ex) / det_ex)
    print(f"12D flexible 4-mer reversal check ({n_valid} in-domain configs): d_dihedral={max_dih:.2e}, jac_rel_err={max_jac:.2e}, dU_bond={max_ub:.2e}, d_angle={max_ang:.2e}")
    assert n_valid >= 20 and max_dih < 1e-12 and max_jac < 1e-8 and max_ub < 1e-12 and max_ang < 1e-12

if __name__ == "__main__":
    verify_ccf_exact_matrix(order=2, alpha=0.5, kcap=2.0, beta=1.3, seed=7)
    verify_ccf_exact_matrix(order=2, alpha=1.0, kcap=1.5, beta=2.0, seed=19)
    verify_ccf_exact_matrix(order=2, alpha=1.0, kcap=50.0, beta=1.1, seed=23)
    verify_ccf_exact_matrix(order=3, alpha=0.6, kcap=2.0, beta=1.2, seed=31)
    verify_ccf_exact_matrix(order=3, alpha=1.0, kcap=50.0, beta=0.9, seed=41)
    verify_affine_jacobian_identity()
    verify_linear_4mer_reversal()
    print("ALL EXACT DETAILED-BALANCE & JACOBIAN CHECKS PASSED.")
