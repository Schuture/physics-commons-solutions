#!/usr/bin/env python3
"""Independent verification of the unweighted Rayudu blow-up theorem (PC-009331 partial).

Verifies on concrete finite instances (single-threaded, stdlib + numpy only):
1. Exact convention match between Lowe-Kim-Bondesan-Hayakawa (arXiv:2607.03278v3 App. B)
   weighted fermion hardcore Hamiltonian H_{G_ind}(u) and Hayakawa (arXiv:2608.02726 Sec. 2.1)
   coboundary-first weighted clique Laplacian Delta_{u, m-1}(Cl(bar(G_ind))).
2. Symmetric reduction Phi Delta_hat|_{T} Phi^{-1} = Delta_{sqrt(m), m-1} for arbitrary
   positive integer block sizes (including unequal mediator multiplicities).
3. Block-commutation of Delta_hat with A_v (v in V_tri) and A_x (x in V_med), and the
   exact orthogonal decomposition C_{m-1}(G_hat) = T oplus T_tri^perp oplus bigoplus_{S!=empty} W_S.
4. Term-by-term matrix checks of the custom decoupling proof on every W_S (|S| >= 1):
   - H_hat_0|_{W_S} >= |S| * M_tri * I (in fact >= q * M_tri * I >= M_tri * I),
   - V_hat_{x,v}|_{W_S} = 0 identically for every x in S,
   - ||V_hat_main|_{W_S}|| <= 2 * sqrt(M_tri) * sum_{x not in S} sqrt(M_med(x)),
   - V_hat_extra >= 0,
   - Delta_hat|_{T_tri^perp} >= M_tri * I,
   - Delta_hat|_{W_S} >= M_tri - 2 * sqrt(M_tri) * sum_{x not in S} sqrt(M_med(x)),
   plus the explicit upper bound ||Delta_hat|| <= N < 2N.
5. Exact rounding-error bound ||Delta_{u'} - Delta_u|| <= 6*k_int*sqrt(Delta)*L^{-1/2} + 3*k_int*L^{-1}
   (using actual non-integer mu_{i,j} rounded to M_med = ceil(L * mu_{i,j})).
6. Exact explicit state-preparation isometry |x_1...x_m> -> S_hat_{1,x_1}...S_hat_{m,x_m}|vac>
   in the canonical ascending-order compact simplex basis matches Phi(V |x_1...x_m>).
"""

import math
from itertools import combinations, product
import numpy as np


def build_rayudu_base(m_qubits, interactions):
    """Build Rayudu's independence graph G_ind on V = V_tri (3m) + V_med (3k)."""
    n_tri = 3 * m_qubits
    n_med = 3 * len(interactions)
    edges = []
    # Triangle vertices for qubit i: 3i, 3i+1, 3i+2  (labeled i1, i2, i3)
    for i in range(m_qubits):
        a, b, c = 3 * i, 3 * i + 1, 3 * i + 2
        edges.extend([(a, b), (b, c), (a, c)])
    med_neighbors = {}
    med_pair = {}
    for idx, (i, j) in enumerate(interactions):
        assert 0 <= i < j < m_qubits
        # z connects i1 (3i) - j1 (3j); x connects i2 (3i+1) - j2 (3j+1); y connects i3 (3i+2) - j3 (3j+2)
        for r in range(3):
            x = n_tri + 3 * idx + r
            u, v = 3 * i + r, 3 * j + r
            edges.extend([(x, u), (x, v)])
            med_neighbors[x] = (u, v)
            med_pair[x] = (i, j)
    return n_tri, n_med, edges, med_neighbors, med_pair


def build_indep_sets(n_verts, adj, size):
    out = []
    for c in combinations(range(n_verts), size):
        ok = True
        for a in range(size):
            ca = c[a]
            for b in range(a + 1, size):
                if adj[ca, c[b]]:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            out.append(c)
    return out


def build_weighted_clique_laplacian(n_verts, edges, weights, k_ferm):
    """Coboundary-first Delta_{w, k_ferm-1}(Cl(bar(G_ind))) from arXiv:2608.02726 Sec. 2.1."""
    adj = np.zeros((n_verts, n_verts), dtype=bool)
    for u, v in edges:
        adj[u, v] = adj[v, u] = True
    S_km1 = build_indep_sets(n_verts, adj, k_ferm - 1)
    S_k = build_indep_sets(n_verts, adj, k_ferm)
    S_kp1 = build_indep_sets(n_verts, adj, k_ferm + 1)
    idx_km1 = {s: i for i, s in enumerate(S_km1)}
    idx_k = {s: i for i, s in enumerate(S_k)}
    # <tau'| d |sigma'> = [tau:sigma] * w(v) where tau = sigma cup {v}
    d_down = np.zeros((len(S_k), len(S_km1)))
    for ri, t in enumerate(S_k):
        for pos in range(k_ferm):
            f = t[:pos] + t[pos + 1:]
            sign = 1.0 if pos % 2 == 0 else -1.0
            d_down[ri, idx_km1[f]] = sign * weights[t[pos]]
    d_up = np.zeros((len(S_kp1), len(S_k)))
    for ri, t in enumerate(S_kp1):
        for pos in range(k_ferm + 1):
            f = t[:pos] + t[pos + 1:]
            sign = 1.0 if pos % 2 == 0 else -1.0
            d_up[ri, idx_k[f]] = sign * weights[t[pos]]
    Delta = d_down @ d_down.T + d_up.T @ d_up
    return Delta, S_k, adj


def build_hardcore_hamiltonian(n_verts, edges, weights, k_ferm, edge_mask=None, vert_mask=None):
    """Fermion hardcore H_G = sum_{(i,j) in E} w_i w_j P_i a_i^dag a_j P_j + sum_i w_i^2 P_i."""
    adj = np.zeros((n_verts, n_verts), dtype=bool)
    for u, v in edges:
        adj[u, v] = adj[v, u] = True
    S_k = build_indep_sets(n_verts, adj, k_ferm)
    idx_k = {s: i for i, s in enumerate(S_k)}
    dim = len(S_k)
    H = np.zeros((dim, dim))
    for col, s in enumerate(S_k):
        sset = set(s)
        # Diagonal: P_v(s) = 1 iff no neighbor of v in G_ind is in s
        diag = 0.0
        for v in range(n_verts):
            if vert_mask is not None and not vert_mask[v]:
                continue
            if not any(adj[v, u] for u in s):
                diag += weights[v] ** 2
        H[col, col] += diag
        # Off-diagonal: P_i a_i^dag a_j P_j for (i, j) in E_ind (both orientations)
        for pos, j in enumerate(s):
            rest = s[:pos] + s[pos + 1:]
            for i in range(n_verts):
                if i == j or not adj[i, j] or i in sset:
                    continue
                if edge_mask is not None and not edge_mask(i, j):
                    continue
                # Check hardcore constraint for i relative to rest (and j relative to rest is already true)
                if any(adj[i, u] for u in rest):
                    continue
                # Fermionic sign: a_j removes from pos -> (-1)^pos; a_i^dag inserts at ins_pos -> (-1)^ins_pos
                t = tuple(sorted(rest + (i,)))
                ins_pos = t.index(i)
                sign = 1.0 if (pos + ins_pos) % 2 == 0 else -1.0
                H[idx_k[t], col] += sign * weights[i] * weights[j]
    return H, S_k, adj


def test_convention_and_rounding():
    print("=== [1] Convention match & rounding error check ===")
    rng = np.random.default_rng(42)
    # 2 qubits, 1 interaction, random positive weights
    n_tri, n_med, edges, _, _ = build_rayudu_base(2, [(0, 1)])
    n_v = n_tri + n_med
    w = rng.uniform(0.3, 2.5, size=n_v)
    D_cl, S_cl, _ = build_weighted_clique_laplacian(n_v, edges, w, k_ferm=2)
    H_hc, S_hc, _ = build_hardcore_hamiltonian(n_v, edges, w, k_ferm=2)
    assert S_cl == S_hc
    err = np.max(np.abs(D_cl - H_hc))
    print(f"  m=2, k_int=1 random weights: max|Delta_{{w,1}} - H_G| = {err:.2e}")
    assert err < 1e-13

    # 3 qubits, 2 interactions, random positive weights
    n_tri3, n_med3, edges3, _, _ = build_rayudu_base(3, [(0, 1), (1, 2)])
    w3 = rng.uniform(0.3, 2.0, size=n_tri3 + n_med3)
    D_cl3, S_cl3, _ = build_weighted_clique_laplacian(n_tri3 + n_med3, edges3, w3, k_ferm=3)
    H_hc3, S_hc3, _ = build_hardcore_hamiltonian(n_tri3 + n_med3, edges3, w3, k_ferm=3)
    assert S_cl3 == S_hc3
    err3 = np.max(np.abs(D_cl3 - H_hc3))
    print(f"  m=3, k_int=2 random weights: max|Delta_{{w,2}} - H_G| = {err3:.2e}")
    assert err3 < 1e-13

    # Rounding error check with non-integer mu_{i,j} and integer Delta
    Delta_int = 25
    k_int = 2
    for L in [10, 100, 1000, 10000]:
        mus = [0.37, 1.42]
        mus_r = [math.ceil(L * mu) / L for mu in mus]
        u = np.array([math.sqrt(Delta_int)] * n_tri3 + [math.sqrt(mus[0])] * 3 + [math.sqrt(mus[1])] * 3)
        u_p = np.array([math.sqrt(Delta_int)] * n_tri3 + [math.sqrt(mus_r[0])] * 3 + [math.sqrt(mus_r[1])] * 3)
        Du, _, _ = build_hardcore_hamiltonian(n_tri3 + n_med3, edges3, u, k_ferm=3)
        Dup, _, _ = build_hardcore_hamiltonian(n_tri3 + n_med3, edges3, u_p, k_ferm=3)
        diff_norm = np.linalg.norm(Dup - Du, ord=2)
        bound = 6 * k_int * math.sqrt(Delta_int) / math.sqrt(L) + 3 * k_int / L
        print(f"  rounding L={L:5d}: ||Delta_u' - Delta_u|| = {diff_norm:.6f} <= bound {bound:.6f}")
        assert diff_norm <= bound + 1e-12


def build_block_averaging_projectors(S_k, blocks, n_base):
    """Build exact orthogonal projectors A_v for each base vertex v via orbit averaging."""
    dim = len(S_k)
    v2b = {}
    bpos = {}
    for bi, bl in enumerate(blocks):
        for loc, u in enumerate(bl):
            v2b[u] = bi
            bpos[u] = loc
    # A_v acts by projecting onto states invariant under permutations of block v:
    # A simplex with >=2 copies from block v is mapped to 0 (orientation reversal);
    # a simplex with 0 copies from block v is fixed;
    # a simplex with 1 copy from block v maps to uniform avg over block v (preserving sign).
    A_list = []
    for bi, bl in enumerate(blocks):
        groups = {}
        for ci, s in enumerate(S_k):
            in_bl = [u for u in s if v2b[u] == bi]
            if len(in_bl) >= 2:
                continue
            rest = tuple(u for u in s if v2b[u] != bi)
            # Since block bl is contiguous in vertex numbering, position of in_bl[0] in s
            # is identical for every replacement copy u' in bl!
            groups.setdefault((rest, len(in_bl)), []).append(ci)
        P = np.zeros((dim, dim))
        for (rest, cnt), cis in groups.items():
            if cnt == 0:
                for ci in cis:
                    P[ci, ci] = 1.0
            else:
                inv = 1.0 / len(cis)
                for a in cis:
                    for b in cis:
                        P[a, b] = inv
        # Verify projector properties
        assert np.max(np.abs(P - P.T)) < 1e-14
        assert np.max(np.abs(P @ P - P)) < 1e-14
        A_list.append(P)
    return A_list, v2b


def project_to_subspace(P):
    w, U = np.linalg.eigh(P)
    return U[:, w > 0.5]


def verify_blowup_case(name, m_qubits, interactions, M_tri, M_med_list):
    print(f"\n=== [{name}] m={m_qubits}, interactions={interactions}, M_tri={M_tri}, M_med={M_med_list} ===")
    n_tri, n_med, base_edges, med_neighbors, _ = build_rayudu_base(m_qubits, interactions)
    n_base = n_tri + n_med
    assert len(M_med_list) == len(interactions)
    sizes = [M_tri] * n_tri
    for mm in M_med_list:
        sizes.extend([mm] * 3)
    blocks = []
    cur = 0
    for sz in sizes:
        blocks.append(list(range(cur, cur + sz)))
        cur += sz
    N = cur
    hat_edges = []
    for u, v in base_edges:
        for a in blocks[u]:
            for b in blocks[v]:
                hat_edges.append((a, b))
    v2b = [bi for bi, bl in enumerate(blocks) for _ in bl]
    is_tri = [b < n_tri for b in v2b]

    # Build unweighted Delta_hat via coboundary-first AND verify equals H_G_hat
    ones = np.ones(N)
    Delta_hat, S_k, adj = build_weighted_clique_laplacian(N, hat_edges, ones, k_ferm=m_qubits)
    H_hat_0, _, _ = build_hardcore_hamiltonian(
        N, hat_edges, ones, k_ferm=m_qubits,
        edge_mask=lambda i, j: is_tri[i] and is_tri[j],
        vert_mask=np.array(is_tri, dtype=bool),
    )
    V_hat_main, _, _ = build_hardcore_hamiltonian(
        N, hat_edges, ones, k_ferm=m_qubits,
        edge_mask=lambda i, j: is_tri[i] != is_tri[j],
        vert_mask=np.zeros(N, dtype=bool),
    )
    V_hat_extra, _, _ = build_hardcore_hamiltonian(
        N, hat_edges, ones, k_ferm=m_qubits,
        edge_mask=lambda i, j: False,
        vert_mask=np.array([not t for t in is_tri], dtype=bool),
    )
    decomp_err = np.max(np.abs(Delta_hat - (H_hat_0 + V_hat_main + V_hat_extra)))
    assert decomp_err < 1e-13, decomp_err

    # Also build per-mediator V_hat_{x} terms
    V_hat_by_med = {}
    for x in range(n_tri, n_base):
        def em(i, j, bx=x):
            bi, bj = v2b[i], v2b[j]
            return (bi == bx and bj < n_tri) or (bj == bx and bi < n_tri)
        Vx, _, _ = build_hardcore_hamiltonian(
            N, hat_edges, ones, k_ferm=m_qubits,
            edge_mask=em,
            vert_mask=np.zeros(N, dtype=bool),
        )
        V_hat_by_med[x] = Vx
    assert np.max(np.abs(V_hat_main - sum(V_hat_by_med.values()))) < 1e-13

    # Check global norm bound ||Delta_hat|| <= N < 2N
    lmax = float(np.linalg.eigvalsh(Delta_hat)[-1])
    assert lmax <= N + 1e-12
    print(f"  N={N}, |C_{m_qubits-1}|={len(S_k)}, decomp_err={decomp_err:.1e}, lambda_max={lmax:.4f} <= N={N} (norm/(2N)={lmax/(2*N):.4f})")

    # Build A_v projectors and check exact commutation
    A_list, _ = build_block_averaging_projectors(S_k, blocks, n_base)
    max_comm = max(np.max(np.abs(Delta_hat @ A - A @ Delta_hat)) for A in A_list)
    assert max_comm < 1e-12
    P_Ttri = np.eye(len(S_k))
    for v in range(n_tri):
        P_Ttri = P_Ttri @ A_list[v]
    P_T = P_Ttri.copy()
    for x in range(n_tri, n_base):
        P_T = P_T @ A_list[x]

    # Symmetric reduction check against weighted base Laplacian with w(v) = sqrt(m_v)
    w_base = np.sqrt(np.array(sizes, dtype=float))
    Delta_w, _, _ = build_weighted_clique_laplacian(n_base, base_edges, w_base, k_ferm=m_qubits)
    BT = project_to_subspace(P_T)
    evals_T = np.linalg.eigvalsh(BT.T @ Delta_hat @ BT)
    evals_w = np.linalg.eigvalsh(Delta_w)
    sym_err = np.max(np.abs(evals_T - evals_w))
    assert sym_err < 1e-12
    print(f"  max_comm={max_comm:.1e}, dim(T)={BT.shape[1]}, sym_err={sym_err:.2e}")

    # T_tri^perp bound: >= M_tri
    P_Ttri_perp = np.eye(len(S_k)) - P_Ttri
    B1 = project_to_subspace(P_Ttri_perp)
    emin_tri_perp = float(np.linalg.eigvalsh(B1.T @ Delta_hat @ B1)[0])
    assert emin_tri_perp >= M_tri - 1e-11
    print(f"  T_tri^perp (dim={B1.shape[1]}): min_eig={emin_tri_perp:.4f} >= M_tri={M_tri}")

    # Exhaustively check every nonempty S subseteq V_med!
    I = np.eye(len(S_k))
    dim_sum = BT.shape[1] + B1.shape[1]
    for bits in product([0, 1], repeat=n_med):
        if sum(bits) == 0:
            continue
        S_set = [n_tri + r for r, b in enumerate(bits) if b == 1]
        P_WS = P_Ttri.copy()
        for r, b in enumerate(bits):
            x = n_tri + r
            P_WS = P_WS @ ((I - A_list[x]) if b == 1 else A_list[x])
        tr = float(np.trace(P_WS))
        dim_WS = int(round(tr))
        assert abs(tr - dim_WS) < 1e-10
        if dim_WS == 0:
            continue
        dim_sum += dim_WS
        BW = project_to_subspace(P_WS)
        # Check H_hat_0 >= |S| * M_tri
        emin_H0 = float(np.linalg.eigvalsh(BW.T @ H_hat_0 @ BW)[0])
        assert emin_H0 >= len(S_set) * M_tri - 1e-11, (S_set, emin_H0)
        # Check V_hat_{x,v}|_{W_S} == 0 for every x in S
        max_VS = max(np.max(np.abs(BW.T @ V_hat_by_med[x] @ BW)) for x in S_set)
        assert max_VS < 1e-12, (S_set, max_VS)
        # Check ||V_hat_main|_{W_S}|| <= 2 * sqrt(M_tri) * sum_{x not in S} sqrt(M_med(x))
        norm_Vm = float(np.linalg.norm(BW.T @ V_hat_main @ BW, ord=2))
        bound_Vm = 2.0 * math.sqrt(M_tri) * sum(
            math.sqrt(sizes[x]) for x in range(n_tri, n_base) if x not in S_set
        )
        assert norm_Vm <= bound_Vm + 1e-11, (S_set, norm_Vm, bound_Vm)
        # Check V_hat_extra >= 0
        emin_Ve = float(np.linalg.eigvalsh(BW.T @ V_hat_extra @ BW)[0])
        assert emin_Ve >= -1e-12
        # Check Delta_hat|_{W_S} >= |S|*M_tri - bound_Vm
        emin_D = float(np.linalg.eigvalsh(BW.T @ Delta_hat @ BW)[0])
        assert emin_D >= len(S_set) * M_tri - bound_Vm - 1e-11
        if len(S_set) <= 2:
            print(f"  W_{S_set} (dim={dim_WS:3d}): H0>={emin_H0:5.2f} (>={len(S_set)*M_tri}), "
                  f"max|V_S|={max_VS:.1e}, ||V_main||={norm_Vm:5.2f} (<={bound_Vm:5.2f}), "
                  f"Ve>={emin_Ve:5.2f}, D>={emin_D:5.2f}")
    assert dim_sum == len(S_k), (dim_sum, len(S_k))
    print(f"  Partition check OK: sum of sector dims = {dim_sum} == |C_{m_qubits-1}|")

    # Verify explicit compact state-preparation encoding |x_1...x_m> -> S_hat_{1,x_1}...S_hat_{m,x_m}|vac>
    # In our contiguous ordering, blocks for triangle 0 < triangle 1 < ... < triangle m-1 < mediators.
    c0 = np.array([-2.0, 1.0 + math.sqrt(3.0), 1.0 - math.sqrt(3.0)]) / (2.0 * math.sqrt(3.0))
    c1 = np.array([-2.0, 1.0 - math.sqrt(3.0), 1.0 + math.sqrt(3.0)]) / (2.0 * math.sqrt(3.0))
    coeffs = [c0, c1]
    idx_k = {s: i for i, s in enumerate(S_k)}
    V_states = []
    for xs in product([0, 1], repeat=m_qubits):
        psi = np.zeros(len(S_k))
        # Product over qubits i=0..m-1, choosing vertex r in {0,1,2} and copy s in blocks[3i+r]
        inv_norm = M_tri ** (-m_qubits / 2.0)
        for rs in product([0, 1, 2], repeat=m_qubits):
            amp_r = inv_norm
            for i in range(m_qubits):
                amp_r *= coeffs[xs[i]][rs[i]]
            copy_lists = [blocks[3 * i + rs[i]] for i in range(m_qubits)]
            for tup in product(*copy_lists):
                assert tup == tuple(sorted(tup))  # strictly ascending canonical order -> sign +1!
                psi[idx_k[tup]] += amp_r
        V_states.append(psi)
    V_mat = np.column_stack(V_states)
    gram = V_mat.T @ V_mat
    assert np.max(np.abs(gram - np.eye(2 ** m_qubits))) < 1e-13
    # Confirm images lie strictly in T_{m-1} AND in ker(H_hat_0) (exact zero energy of H_hat_0!)
    assert np.max(np.abs(P_T @ V_mat - V_mat)) < 1e-13
    assert np.max(np.abs(H_hat_0 @ V_mat)) < 1e-13
    print(f"  Explicit compact state-prep encoding OK: V^T V = I_{2**m_qubits}, im(V) <= T cap ker(H_hat_0)")


def main():
    test_convention_and_rounding()
    # Case A: m=2, k_int=1, unequal mediator multiplicities (testing rounded mu_{i,j})
    verify_blowup_case("2-qubit unequal meds", 2, [(0, 1)], M_tri=4, M_med_list=[2])
    verify_blowup_case("2-qubit large M_tri", 2, [(0, 1)], M_tri=10, M_med_list=[1])
    # Case B: m=2, k_int=1, M_tri=6, M_med=2 (larger asymmetric W_S)
    verify_blowup_case("2-qubit M_tri=6 M_med=2", 2, [(0, 1)], M_tri=6, M_med_list=[2])
    # Case C: m=3, k_int=2, unequal mediator multiplicities, testing |S|=1..6!
    verify_blowup_case("3-qubit chain unequal meds", 3, [(0, 1), (1, 2)], M_tri=2, M_med_list=[1, 2])
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
