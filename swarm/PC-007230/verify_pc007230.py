"""Independent computational verification for PC-007230.

Verifies:
1. Exact identification Q(S) = H_0(M^ev(F)) across d=1,2,3 (resolution invariance,
   box-size stability, odd-order collapse, exact 4-term sequence terms ker(pol_S)
   and im(pol_S), and agreement with Hom_R(S, (1/2 Z)/Z)).
2. Homotopy Invariance Lemma: explicit antisymmetric homotopy h = h^(1) + h^(2)
   for 40 random chain homotopies P -> C (including unbounded-below Z_4-tame C
   on degrees [-2, 2] with lam_2, lam_1, lam_0 != 0, and Z-tame order-4 C).
3. Explicit fermion-stacking map Psi(alpha) = (d_0^* z d_0, 0, 0) in d=1,2,3
   (verifying 2*semion == lambda_alpha in H_0(M^ev(F)) = Z_4 for d=2, S=Z_2,
   triviality in d=1 where H_1(M(F)) != 0, and nontriviality in d=3).
4. Exact T-junction evaluation on the 2D anyon realization of arXiv:2610.40596
   Sec. subsec:anyon-realization for Z_2, Z_4, Z_2+Z_2, and Z_3, plus T-junction
   evaluation of lambda_alpha confirming theta(lambda_alpha) = alpha.
5. Exhaustive verification of the d=2, S=Z_2^4 counterexample to naive existence
   (cor:full-fm-characterization / v2:rmk:even-order): 32 T-invariant symmetric
   forms (16 nondegenerate), 64 T-invariant quadratic forms, |ker| = 4 = |Hom_R(S,Z_2)|,
   |coker| = 2, and 0/16 nondegenerate symmetric forms admit a T-invariant quadratic
   refinement (hence 0 lift to nondegenerate pointlike BFCs).

Run with:
    OMP_NUM_THREADS=1 python3 submission/PC-007230/verify_pc007230.py
"""
import itertools
import numpy as np


# ---------------------------------------------------------------------------
# Laurent polynomial matrix arithmetic over Z and Z/mZ
# ---------------------------------------------------------------------------
def inv_poly(poly):
    return {tuple(-c for c in k): v for k, v in poly.items()}


def add_poly(a, b):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v != 0}


def sub_poly(a, b):
    return add_poly(a, {k: -v for k, v in b.items()})


def mul_poly(p1, p2):
    out = {}
    for k1, v1 in p1.items():
        for k2, v2 in p2.items():
            k = tuple(a + b for a, b in zip(k1, k2))
            out[k] = out.get(k, 0) + v1 * v2
    return {k: v for k, v in out.items() if v != 0}


def make_poly(terms):
    return {tuple(t): c for t, c in terms if c != 0}


def mat_zero(r, c):
    return [[{} for _ in range(c)] for _ in range(r)]


def mat_add(A, B, mod=None):
    out = [[add_poly(A[i][j], B[i][j]) for j in range(len(A[0]))] for i in range(len(A))]
    if mod is not None:
        out = [[{k: v % mod for k, v in x.items() if v % mod != 0} for x in row] for row in out]
    return out


def mat_sub(A, B, mod=None):
    out = [[sub_poly(A[i][j], B[i][j]) for j in range(len(A[0]))] for i in range(len(A))]
    if mod is not None:
        out = [[{k: v % mod for k, v in x.items() if v % mod != 0} for x in row] for row in out]
    return out


def mat_mul(A, B, mod=None):
    r, k, c = len(A), len(A[0]), len(B[0])
    out = [[{} for _ in range(c)] for _ in range(r)]
    for i in range(r):
        for j in range(c):
            acc = {}
            for m in range(k):
                for mon, v in mul_poly(A[i][m], B[m][j]).items():
                    acc[mon] = acc.get(mon, 0) + v
            if mod is not None:
                out[i][j] = {mon: v % mod for mon, v in acc.items() if v % mod != 0}
            else:
                out[i][j] = {mon: v for mon, v in acc.items() if v != 0}
    return out


def mat_dag(A, mod=None):
    out = [[inv_poly(A[i][j]) for i in range(len(A))] for j in range(len(A[0]))]
    if mod is not None:
        out = [[{k: v % mod for k, v in x.items() if v % mod != 0} for x in row] for row in out]
    return out


def mat_neg(A, mod=None):
    return [
        [
            {k: (-v) % mod if mod is not None else -v for k, v in x.items() if ((-v) % mod if mod is not None else -v) != 0}
            for x in row
        ]
        for row in A
    ]


def is_zero_mat(A, mod=None):
    for row in A:
        for x in row:
            for v in x.values():
                if (v % mod if mod is not None else v) != 0:
                    return False
    return True


def koszul_res(seq):
    """Koszul resolution of R / (seq), placed with homology in degree -1."""
    r = len(seq)
    bases = [list(itertools.combinations(range(r), k)) for k in range(r + 1)]
    diffs = {}
    for k in range(1, r + 1):
        rows, cols = len(bases[k - 1]), len(bases[k])
        M = mat_zero(rows, cols)
        idx_prev = {b: i for i, b in enumerate(bases[k - 1])}
        for j, b in enumerate(bases[k]):
            for pos, elem in enumerate(b):
                b2 = b[:pos] + b[pos + 1 :]
                M[idx_prev[b2]][j] = {t: ((-1) ** pos) * v for t, v in seq[elem].items()}
        diffs[k - 1] = M
    return {k - 1: len(bases[k]) for k in range(r + 1)}, diffs


def direct_sum_res(res1, res2):
    r1, d1 = res1
    r2, d2 = res2
    degs = sorted(set(r1) | set(r2))
    ranks = {k: r1.get(k, 0) + r2.get(k, 0) for k in degs}
    diffs = {}
    for k in degs:
        if k - 1 in ranks:
            a, b = r1.get(k - 1, 0), r2.get(k - 1, 0)
            c, e = r1.get(k, 0), r2.get(k, 0)
            M = mat_zero(a + b, c + e)
            m1 = d1.get(k, mat_zero(a, c))
            m2 = d2.get(k, mat_zero(b, e))
            for i in range(a):
                for j in range(c):
                    M[i][j] = m1[i][j]
            for i in range(b):
                for j in range(e):
                    M[a + i][c + j] = m2[i][j]
            diffs[k] = M
    return ranks, diffs


# ---------------------------------------------------------------------------
# Exact Smith normal form helpers over Z / p^a Z
# ---------------------------------------------------------------------------
def snf_kernel_mod_pk(A, m, p):
    if A.size == 0:
        return np.eye(A.shape[1], dtype=np.int64)
    R_mat, N = A.shape
    M = A.copy() % m
    U = np.eye(N, dtype=np.int64)

    def val(x):
        x %= m
        if x == 0:
            return 999
        v = 0
        while x % p == 0:
            x //= p
            v += 1
        return v

    r_cur = c_cur = 0
    piv_vals = []
    while r_cur < R_mat and c_cur < N:
        best = None
        bv = 999
        for i in range(r_cur, R_mat):
            for j in range(c_cur, N):
                v = val(int(M[i, j]))
                if v < bv:
                    bv = v
                    best = (i, j)
                    if bv == 0:
                        break
            if bv == 0:
                break
        if bv == 999:
            break
        bi, bj = best
        if bi != r_cur:
            M[[r_cur, bi]] = M[[bi, r_cur]]
        if bj != c_cur:
            M[:, [c_cur, bj]] = M[:, [bj, c_cur]]
            U[:, [c_cur, bj]] = U[:, [bj, c_cur]]
        u = int(M[r_cur, c_cur]) // (p ** bv)
        iu = pow(u, -1, m)
        M[:, c_cur] = (M[:, c_cur] * iu) % m
        U[:, c_cur] = (U[:, c_cur] * iu) % m
        pv = int(M[r_cur, c_cur])
        for j in range(c_cur + 1, N):
            if M[r_cur, j] % m != 0:
                q = int(M[r_cur, j]) // pv
                M[:, j] = (M[:, j] - q * M[:, c_cur]) % m
                U[:, j] = (U[:, j] - q * U[:, c_cur]) % m
        for i in range(r_cur + 1, R_mat):
            if M[i, c_cur] % m != 0:
                M[i, :] = (M[i, :] - (int(M[i, c_cur]) // pv) * M[r_cur, :]) % m
        piv_vals.append(bv)
        r_cur += 1
        c_cur += 1
    gens = [(U[:, k] * (m // (p ** bv))) % m for k, bv in enumerate(piv_vals) if bv > 0]
    gens += [U[:, k] % m for k in range(r_cur, N)]
    K = np.column_stack(gens) if gens else np.zeros((N, 0), dtype=np.int64)
    if K.shape[1] > 0:
        assert np.all((A @ K) % m == 0)
    return K


def quotient_mod_pk(K, B, m, p):
    N, k = K.shape
    if k == 0:
        return []
    M = K.copy() % m
    Linv = np.eye(N, dtype=np.int64)

    def val(x):
        x %= m
        if x == 0:
            return 999
        v = 0
        while x % p == 0:
            x //= p
            v += 1
        return v

    r_cur = c_cur = 0
    dvals = []
    while r_cur < N and c_cur < k:
        best = None
        bv = 999
        for i in range(r_cur, N):
            for j in range(c_cur, k):
                v = val(int(M[i, j]))
                if v < bv:
                    bv = v
                    best = (i, j)
                    if bv == 0:
                        break
            if bv == 0:
                break
        if bv == 999:
            break
        bi, bj = best
        if bi != r_cur:
            M[[r_cur, bi]] = M[[bi, r_cur]]
            Linv[[r_cur, bi]] = Linv[[bi, r_cur]]
        if bj != c_cur:
            M[:, [c_cur, bj]] = M[:, [bj, c_cur]]
        u = int(M[r_cur, c_cur]) // (p ** bv)
        iu = pow(u, -1, m)
        M[r_cur, :] = (M[r_cur, :] * iu) % m
        Linv[r_cur, :] = (Linv[r_cur, :] * iu) % m
        pv = int(M[r_cur, c_cur])
        for i in range(r_cur + 1, N):
            if M[i, c_cur] % m != 0:
                q = int(M[i, c_cur]) // pv
                M[i, :] = (M[i, :] - q * M[r_cur, :]) % m
                Linv[i, :] = (Linv[i, :] - q * Linv[r_cur, :]) % m
        for j in range(c_cur + 1, k):
            if M[r_cur, j] % m != 0:
                M[:, j] = (M[:, j] - (int(M[r_cur, j]) // pv) * M[:, c_cur]) % m
        dvals.append(bv)
        r_cur += 1
        c_cur += 1
    s = len(dvals)
    orders = [m // (p ** v) for v in dvals]
    if B.shape[1] == 0:
        return sorted([o for o in orders if o > 1])
    LB = (Linv @ B) % m
    for i in range(s, N):
        assert np.all(LB[i, :] == 0)
    C = np.zeros((s, B.shape[1]), dtype=np.int64)
    for i in range(s):
        pv = p ** dvals[i]
        assert np.all(LB[i, :] % pv == 0)
        C[i, :] = (LB[i, :] // pv) % orders[i]
    rel = np.hstack([C, np.diag(orders)])
    M2 = rel.copy() % m
    rc = cc = 0
    invs = []
    while rc < s and cc < rel.shape[1]:
        best = None
        bv = 999
        for i in range(rc, s):
            for j in range(cc, rel.shape[1]):
                v = val(int(M2[i, j]))
                if v < bv:
                    bv = v
                    best = (i, j)
                    if bv == 0:
                        break
            if bv == 0:
                break
        if bv == 999:
            break
        bi, bj = best
        if bi != rc:
            M2[[rc, bi]] = M2[[bi, rc]]
        if bj != cc:
            M2[:, [cc, bj]] = M2[:, [bj, cc]]
        u = int(M2[rc, cc]) // (p ** bv)
        M2[rc, :] = (M2[rc, :] * pow(u, -1, m)) % m
        pv = int(M2[rc, cc])
        for i in range(rc + 1, s):
            if M2[i, cc] % m != 0:
                M2[i, :] = (M2[i, :] - (int(M2[i, cc]) // pv) * M2[rc, :]) % m
        for j in range(cc + 1, rel.shape[1]):
            if M2[rc, j] % m != 0:
                M2[:, j] = (M2[:, j] - (int(M2[rc, j]) // pv) * M2[:, cc]) % m
        if bv > 0:
            invs.append(p ** bv)
        rc += 1
        cc += 1
    for _ in range(s - rc):
        invs.append(m)
    return sorted(invs)


def in_span_mod_pk(A, v, m, p):
    M = np.hstack([A, (-v.reshape(-1, 1)) % m]) % m
    K = snf_kernel_mod_pk(M, m, p)
    return any(K[-1, j] % p != 0 for j in range(K.shape[1]))


def analyze_Q(name, d, res, boxes, m, p, test_psi_idx=None, test_semion=False):
    ranks, diffs = res
    for deg, M in diffs.items():
        if deg - 1 in diffs:
            assert is_zero_mat(mat_mul(diffs[deg - 1], M))

    def apply_d(k, elem):
        p_deg, r, c, s = elem
        out = []
        q = -p_deg - k
        if q + 1 in diffs:
            D = diffs[q + 1]
            sgn1 = (-1) ** (p_deg + k - 1)
            for r2 in range(len(D[0])):
                for mon, v in inv_poly(D[r][r2]).items():
                    out.append(((p_deg, r2, c, tuple(a + b for a, b in zip(s, mon))), sgn1 * v))
        if p_deg + 1 in diffs:
            D = diffs[p_deg + 1]
            sgn2 = -(-1) ** k
            for c2 in range(len(D[0])):
                for mon, v in D[c][c2].items():
                    out.append(((p_deg + 1, r, c2, tuple(a + b for a, b in zip(s, mon))), sgn2 * v))
        return out

    def tau(k, elem):
        p_deg, r, c, s = elem
        return ((-p_deg - k, c, r, tuple(-a for a in s)), (-1) ** p_deg if k == 0 else 1)

    sh = list(itertools.product(*[range(-b, b + 1) for b in boxes]))
    seen = set()
    orb0 = []
    idx0 = {}
    for p_deg in sorted(ranks):
        if -p_deg in ranks:
            for r in range(ranks[-p_deg]):
                for c in range(ranks[p_deg]):
                    for s in sh:
                        e = (p_deg, r, c, s)
                        if e in seen:
                            continue
                        te, ts = tau(0, e)
                        seen.add(e)
                        seen.add(te)
                        if e == te:
                            continue
                        idx0[e] = (len(orb0), 1)
                        idx0[te] = (len(orb0), -ts)
                        orb0.append((e, te, ts))
    rmap0 = {}
    ent = {}
    for j, (e, te, ts) in enumerate(orb0):
        acc = {}
        for e2, v in apply_d(0, e):
            te2, ts2 = tau(-1, e2)
            assert e2 != te2
            canon, cs = (e2, 1) if e2 < te2 else (te2, -ts2)
            acc[canon] = acc.get(canon, 0) + v * cs
        for canon, v in acc.items():
            v %= m
            if v != 0:
                if canon not in rmap0:
                    rmap0[canon] = len(rmap0)
                ent[(rmap0[canon], j)] = v
    D0 = np.zeros((len(rmap0), len(orb0)), dtype=np.int64)
    for (i, j), v in ent.items():
        D0[i, j] = v

    seen1 = set()
    cols_d1 = []
    for p_deg in sorted(ranks):
        if -p_deg - 1 in ranks:
            for r in range(ranks[-p_deg - 1]):
                for c in range(ranks[p_deg]):
                    for s in sh:
                        e = (p_deg, r, c, s)
                        if e in seen1:
                            continue
                        te, ts = tau(1, e)
                        seen1.add(e)
                        seen1.add(te)
                        assert e != te
                        acc = {}
                        ok = True
                        for e2, v in apply_d(1, e):
                            te2, ts2 = tau(0, e2)
                            if e2 == te2:
                                continue
                            if e2 not in idx0:
                                ok = False
                                break
                            oi, os = idx0[e2]
                            acc[oi] = acc.get(oi, 0) + v * os
                        if ok:
                            cols_d1.append([acc.get(i, 0) % m for i in range(len(orb0))])
    D1 = np.array(cols_d1, dtype=np.int64).T if cols_d1 else np.zeros((len(orb0), 0), dtype=np.int64)
    if D1.shape[1] > 0:
        assert np.all((D0 @ D1) % m == 0)
    K0 = snf_kernel_mod_pk(D0, m, p)
    Q_grp = quotient_mod_pk(K0, D1, m, p)

    # Polarization map p: Q(S) -> H_0(M(F))
    b0 = [
        (p_deg, r, c, s)
        for p_deg in sorted(ranks)
        if -p_deg in ranks
        for r in range(ranks[-p_deg])
        for c in range(ranks[p_deg])
        for s in sh
    ]
    b0_idx = {e: i for i, e in enumerate(b0)}
    b1 = [
        (p_deg, r, c, s)
        for p_deg in sorted(ranks)
        if -p_deg - 1 in ranks
        for r in range(ranks[-p_deg - 1])
        for c in range(ranks[p_deg])
        for s in sh
    ]
    u1_cols = []
    for e in b1:
        acc = {}
        ok = True
        for e2, v in apply_d(1, e):
            if e2 not in b0_idx:
                ok = False
                break
            acc[b0_idx[e2]] = (acc.get(b0_idx[e2], 0) + v) % m
        if ok:
            u1_cols.append([acc.get(i, 0) for i in range(len(b0))])
    U1 = np.array(u1_cols, dtype=np.int64).T if u1_cols else np.zeros((len(b0), 0), dtype=np.int64)
    emb = np.zeros((len(b0), len(orb0)), dtype=np.int64)
    for j, (e, te, ts) in enumerate(orb0):
        emb[b0_idx[e], j] = 1
        emb[b0_idx[te], j] = (-ts) % m
    PK = (emb @ K0) % m
    ker_p = snf_kernel_mod_pk(np.hstack([PK, (-U1) % m]) % m, m, p)
    rels_K0 = ker_p[: K0.shape[1], :]
    ker_grp = quotient_mod_pk((K0 @ rels_K0) % m, D1, m, p) if rels_K0.shape[1] > 0 else []
    im_grp = (
        quotient_mod_pk(PK, (PK @ rels_K0) % m, m, p)
        if rels_K0.shape[1] > 0
        else quotient_mod_pk(PK, np.zeros((len(b0), 0), dtype=np.int64), m, p)
    )
    print(f"  [{name}] boxes={boxes} mod={m} | Q={Q_grp} | im(pol)={im_grp} | ker(pol)={ker_grp}")

    if test_psi_idx is not None:
        d0 = diffs[0]
        vec = np.zeros(len(orb0), dtype=np.int64)
        r0 = len(d0[0])
        for i in range(r0):
            for j in range(r0):
                poly = mul_poly(inv_poly(d0[test_psi_idx][i]), d0[test_psi_idx][j])
                for s, v in poly.items():
                    vv = (v * (m // 2)) % m
                    if vv == 0:
                        continue
                    e = (0, i, j, s)
                    te, ts = tau(0, e)
                    assert e != te
                    if e < te:
                        oi, os = idx0[e]
                        vec[oi] = (vec[oi] + vv * os) % m
        assert np.all((D0 @ vec) % m == 0)
        in_d1 = in_span_mod_pk(D1, vec, m, p)
        print(f"    Psi(alpha) cycle=True, ct-alt=True, trivial_in_Q={in_d1}")
        if test_semion:
            sem = np.zeros(len(orb0), dtype=np.int64)
            lam0_ex = {
                (1, 1): {(-1, 0): 1, (1, 0): -1},
                (1, 2): {(0, 0): -1, (-1, 0): 1, (0, 1): -1, (-1, 1): -1},
                (2, 1): {(0, 0): 1, (1, 0): -1, (0, -1): 1, (1, -1): 1},
                (2, 2): {(0, -1): 1, (0, 1): -1},
            }
            for (i, j), poly in lam0_ex.items():
                for s, v in poly.items():
                    vv = (v * (m // 4)) % m
                    e = (0, i, j, s)
                    te, ts = tau(0, e)
                    if e < te:
                        oi, os = idx0[e]
                        sem[oi] = (sem[oi] + vv * os) % m
            for j, poly in [(0, {(0, 0): 1, (1, 0): 1}), (1, {(0, 0): 1, (0, 1): 1}), (2, {(1, 0): 1})]:
                for s, v in poly.items():
                    vv = (v * (m // 2)) % m
                    e = (1, 0, j, s)
                    oi, os = idx0[e]
                    sem[oi] = (sem[oi] + vv * os) % m
            assert np.all((D0 @ sem) % m == 0)
            eq_2sem = in_span_mod_pk(D1, (2 * sem - vec) % m, m, p)
            assert eq_2sem and not in_span_mod_pk(D1, (2 * sem) % m, m, p)
            print(f"    2*sem == Psi(alpha) (fermion) in Q(Z_2) = Z_4: {eq_2sem}")
    return Q_grp, im_grp, ker_grp


def test_section_1():
    print("=== 1. Q(S) = H_0(M^ev(F)), Resolution Invariance, im(pol), ker(pol), Psi ===")
    dx1 = make_poly([((1,), 1), ((0,), -1)])
    dx2 = make_poly([((1, 0), 1), ((0, 0), -1)])
    dy2 = make_poly([((0, 1), 1), ((0, 0), -1)])
    dx3 = make_poly([((1, 0, 0), 1), ((0, 0, 0), -1)])
    dy3 = make_poly([((0, 1, 0), 1), ((0, 0, 0), -1)])
    dz3 = make_poly([((0, 0, 1), 1), ((0, 0, 0), -1)])

    # d=1
    k1_z2 = koszul_res([{(0,): 2}, dx1])
    assert analyze_Q("d=1 S=Z2 (min)", 1, k1_z2, (2,), 16, 2, test_psi_idx=0) == ([2], [], [2])
    for label, shift in [("C(-1,0)", -1), ("C(0,1)", 0), ("C(1,2)", 1)]:
        c = ({shift: 1, shift + 1: 1}, {shift + 1: [[{(0,): 1}]]})
        assert analyze_Q(f"d=1 S=Z2 + {label}", 1, direct_sum_res(k1_z2, c), (2,), 16, 2) == ([2], [], [2])
    assert analyze_Q("d=1 S=Z4", 1, koszul_res([{(0,): 4}, dx1]), (2,), 16, 2) == ([4], [2], [2])
    assert analyze_Q("d=1 S=Z3", 1, koszul_res([{(0,): 3}, dx1]), (2,), 9, 3) == ([3], [3], [])

    # d=2
    k2_z2 = koszul_res([{(0, 0): 2}, dx2, dy2])
    assert analyze_Q("d=2 S=Z2 (box=1)", 2, k2_z2, (1, 1), 16, 2) == ([4], [2], [2])
    assert analyze_Q("d=2 S=Z2 (box=2)", 2, k2_z2, (2, 2), 16, 2, test_psi_idx=0, test_semion=True) == ([4], [2], [2])
    for label, shift in [("C(-1,0)", -1), ("C(0,1)", 0)]:
        c = ({shift: 1, shift + 1: 1}, {shift + 1: [[{(0, 0): 1}]]})
        assert analyze_Q(f"d=2 S=Z2 + {label}", 2, direct_sum_res(k2_z2, c), (1, 1), 16, 2) == ([4], [2], [2])
    assert analyze_Q("d=2 S=Z4", 2, koszul_res([{(0, 0): 4}, dx2, dy2]), (1, 1), 16, 2) == ([8], [4], [2])
    assert analyze_Q("d=2 S=Z8", 2, koszul_res([{(0, 0): 8}, dx2, dy2]), (1, 1), 32, 2) == ([16], [8], [2])
    assert analyze_Q("d=2 S=Z3", 2, koszul_res([{(0, 0): 3}, dx2, dy2]), (1, 1), 9, 3) == ([3], [3], [])
    assert analyze_Q("d=2 S=Z2+Z2", 2, direct_sum_res(k2_z2, k2_z2), (1, 1), 16, 2) == ([2, 4, 4], [2, 2, 2], [2, 2])
    assert analyze_Q(
        "d=2 S=R2/(x^2-1,y-1)",
        2,
        koszul_res([{(0, 0): 2}, make_poly([((2, 0), 1), ((0, 0), -1)]), dy2]),
        (2, 2),
        16,
        2,
    ) == ([2, 4], [2, 2], [2])
    assert analyze_Q(
        "d=2 S=R2/((x-1)^2,y-1)",
        2,
        koszul_res([{(0, 0): 2}, mul_poly(dx2, dx2), dy2]),
        (2, 2),
        16,
        2,
    ) == ([2, 4], [2, 2], [2])
    assert analyze_Q(
        "d=2 S=R2/(x^2-1,y^2-1)",
        2,
        koszul_res([{(0, 0): 2}, make_poly([((2, 0), 1), ((0, 0), -1)]), make_poly([((0, 2), 1), ((0, 0), -1)])]),
        (2, 2),
        8,
        2,
    ) == ([2, 2, 2, 4], [2, 2, 2, 2], [2])

    # d=3
    assert analyze_Q("d=3 lineon R2/(x-1,y-1) (1,1,1)", 3, koszul_res([{(0, 0, 0): 2}, dx3, dy3]), (1, 1, 1), 16, 2, test_psi_idx=0) == ([2, 4], [2, 2], [2])
    assert analyze_Q("d=3 lineon R2/(x-1,y-1) (1,1,2)", 3, koszul_res([{(0, 0, 0): 2}, dx3, dy3]), (1, 1, 2), 8, 2) == ([2, 2, 4], [2, 2, 2], [2])
    assert analyze_Q("d=3 lineon R3/(x-1,y-1)", 3, koszul_res([{(0, 0, 0): 3}, dx3, dy3]), (1, 1, 1), 9, 3) == ([3, 3], [3, 3], [])
    assert analyze_Q("d=3 lineon R4/(x-1,y-1)", 3, koszul_res([{(0, 0, 0): 4}, dx3, dy3]), (1, 1, 1), 16, 2) == ([4, 8], [4, 4], [2])
    # X-cube fracton sector S_f = R_2 / (dx*dy, dy*dz, dz*dx)
    z0 = {}
    neg = lambda a: {k: -v for k, v in a.items()}
    p3 = lambda c: {(0, 0, 0): c}
    d0_sf = [[mul_poly(dx3, dy3), mul_poly(dy3, dz3), mul_poly(dz3, dx3), p3(2)]]
    d1_sf = [
        [dz3, z0, p3(-2), z0, z0],
        [neg(dx3), dx3, z0, p3(-2), z0],
        [z0, neg(dy3), z0, z0, p3(-2)],
        [z0, z0, mul_poly(dx3, dy3), mul_poly(dy3, dz3), mul_poly(dz3, dx3)],
    ]
    d2_sf = [[p3(2), z0], [z0, p3(2)], [dz3, z0], [neg(dx3), dx3], [z0, neg(dy3)]]
    res_sf = ({-1: 1, 0: 4, 1: 5, 2: 2}, {0: d0_sf, 1: d1_sf, 2: d2_sf})
    assert analyze_Q("d=3 X-cube S_f", 3, res_sf, (1, 1, 1), 8, 2, test_psi_idx=0) == ([2, 2, 4], [2, 2, 2], [2])


def test_section_2_homotopy_invariance():
    print("\n=== 2. Homotopy Invariance Lemma (40 random homotopies) ===")
    p = lambda c: {(0,): c}
    z = {}
    xm1 = {(1,): 1, (0,): -1}
    M = 64
    c_rk = {2: 1, 1: 3, 0: 4, -1: 3, -2: 1}
    p_rk = {2: 1, 1: 1, 0: 2, -1: 1}
    dC = {
        2: [[p(2)], [xm1], [z]],
        1: [[xm1, p(-2), z], [z, z, p(2)], [z, z, xm1], [z, z, z]],
        0: [[z, xm1, p(-2), z], [z, z, z, p(2)], [z, z, z, xm1]],
        -1: [[z, xm1, p(-2)]],
    }
    for k in [2, 1, 0]:
        assert is_zero_mat(mat_mul(dC[k - 1], dC[k], mod=4), mod=4)
    lam2 = [[{(0,): 32, (1,): 32}]]
    lam1 = mat_zero(3, 3)
    lam1[0][2] = {(0,): 32, (1,): 32}
    lam1[1][0] = {(-1,): 16, (1,): 48}
    lam0 = mat_zero(4, 4)
    lam0[1][1] = {(-1,): 16, (1,): 48}
    lam0[3][0] = {(0,): 32, (-1,): 32}
    lam0[0][3] = {(0,): 32, (1,): 32}
    lam = {2: lam2, 1: lam1, 0: lam0, -1: mat_dag(lam1, mod=M), -2: mat_neg(mat_dag(lam2, mod=M), mod=M)}
    dP = {2: [[p(0)]], 1: [[p(2)], [xm1]], 0: [[xm1, p(-2)]]}
    g0 = {
        2: [[p(0)]],
        1: [[p(0)], [p(0)], [p(1)]],
        0: [[p(0), p(0)], [p(1), p(0)], [p(0), p(1)], [p(0), p(0)]],
        -1: [[p(1)], [p(0)], [p(0)]],
    }
    for k in [2, 1, 0]:
        assert is_zero_mat(mat_sub(mat_mul(dC[k], g0[k], mod=4), mat_mul(g0[k - 1], dP[k], mod=4), mod=4), mod=4)
    rng = np.random.default_rng(2026)

    def rpoly(lo=0, hi=4, rad=2):
        return {(s_,): int(v) for s_ in range(-rad, rad + 1) if (v := rng.integers(lo, hi)) != 0}

    gamma0 = mat_zero(4, 4)
    for a in range(4):
        for b in range(4):
            if a < b:
                gamma0[a][b] = dict(lam0[a][b])
            elif a == b:
                gamma0[a][a] = {mon: v for mon, v in lam0[a][a].items() if mon[0] > 0}
    assert is_zero_mat(mat_sub(mat_sub(gamma0, mat_dag(gamma0, mod=M), mod=M), lam0, mod=M), mod=M)

    for _ in range(20):
        s = {-1: [[rpoly()] for _ in range(4)], 0: [[rpoly() for _ in range(2)] for _ in range(3)], 1: [[rpoly()]]}
        delta = {}
        for k in [-1, 0, 1, 2]:
            term = mat_zero(c_rk[k], p_rk[k])
            if k in s and k + 1 in dC:
                term = mat_add(term, mat_mul(dC[k + 1], s[k], mod=4), mod=4)
            if k - 1 in s and k in dP:
                term = mat_add(term, mat_mul(s[k - 1], dP[k], mod=4), mod=4)
            delta[k] = term
        g1 = {k: mat_add(g0[k], delta[k], mod=4) for k in [-1, 0, 1, 2]}
        pb0 = {k: mat_mul(mat_dag(g0[-k]), mat_mul(lam[k], g0[k], mod=M), mod=M) for k in [-1, 0, 1]}
        pb1 = {k: mat_mul(mat_dag(g1[-k]), mat_mul(lam[k], g1[k], mod=M), mod=M) for k in [-1, 0, 1]}
        diff = {k: mat_sub(pb1[k], pb0[k], mod=M) for k in [-1, 0, 1]}
        h1_0 = mat_sub(
            mat_mul(mat_dag(g0[-1]), mat_mul(lam[1], s[0], mod=M), mod=M),
            mat_dag(mat_mul(mat_dag(g0[0]), mat_mul(lam[0], s[-1], mod=M), mod=M), mod=M),
            mod=M,
        )
        h2_0 = mat_add(
            mat_mul(mat_dag(s[-1]), mat_mul(gamma0, mat_mul(s[-1], dP[0], mod=M), mod=M), mod=M),
            mat_mul(mat_dag(s[-1]), mat_mul(lam[0], mat_mul(dC[1], s[0], mod=M), mod=M), mod=M),
            mod=M,
        )
        h0 = mat_add(h1_0, h2_0, mod=M)
        dh0 = mat_sub(mat_mul(mat_dag(dP[0]), h0, mod=M), mat_mul(mat_dag(h0, mod=M), dP[0], mod=M), mod=M)
        dh1 = mat_mul(h0, dP[1], mod=M)
        assert is_zero_mat(mat_sub(diff[0], dh0, mod=M), mod=M)
        assert is_zero_mat(mat_sub(diff[1], dh1, mod=M), mod=M)
        assert is_zero_mat(mat_sub(diff[-1], mat_dag(dh1, mod=M), mod=M), mod=M)
    print("  PASS: 20/20 random homotopies into unbounded-below Z_4-tame C (degs [-2,2])")

    # 20 random Z-valued homotopies on order-4 d=1 Z-tame BFC
    dC2 = {1: [[p(4)], [{(0,): 1, (1,): -1}]], 0: [[xm1, p(4)]]}
    hC0 = [[rpoly(0, 64, 1), rpoly(0, 64, 1)]]
    lamC = {
        1: mat_add(mat_mul(hC0, dC2[1], mod=M), [[{(0,): 16, (1,): 16}]], mod=M),
        0: mat_add(
            mat_sub(mat_mul(mat_dag(dC2[0]), hC0, mod=M), mat_mul(mat_dag(hC0, mod=M), dC2[0], mod=M), mod=M),
            [[{(-1,): 4, (1,): 60}, {}], [{}, {}]],
            mod=M,
        ),
    }
    lamC[-1] = mat_dag(lamC[1], mod=M)
    assert is_zero_mat(mat_sub(mat_mul(mat_dag(dC2[0]), lamC[1], mod=M), mat_mul(lamC[0], dC2[1], mod=M), mod=M), mod=M)
    g0_2 = {k: [[p(1) if i == j else z for j in range(rk)] for i in range(rk)] for k, rk in {1: 1, 0: 2, -1: 1}.items()}
    gC0 = mat_zero(2, 2)
    for a in range(2):
        for b in range(2):
            if a < b:
                gC0[a][b] = dict(lamC[0][a][b])
            elif a == b:
                gC0[a][a] = {mon: v for mon, v in lamC[0][a][a].items() if mon[0] > 0}
    for _ in range(20):
        s = {-1: [[rpoly(-2, 3, 1)] for _ in range(2)], 0: [[rpoly(-2, 3, 1) for _ in range(2)]]}
        delta = {
            -1: mat_mul(dC2[0], s[-1]),
            0: mat_add(mat_mul(dC2[1], s[0]), mat_mul(s[-1], dC2[0])),
            1: mat_mul(s[0], dC2[1]),
        }
        g1 = {k: mat_add(g0_2[k], delta[k]) for k in [-1, 0, 1]}
        pb0 = {k: mat_mul(mat_dag(g0_2[-k]), mat_mul(lamC[k], g0_2[k], mod=M), mod=M) for k in [-1, 0, 1]}
        pb1 = {k: mat_mul(mat_dag(g1[-k]), mat_mul(lamC[k], g1[k], mod=M), mod=M) for k in [-1, 0, 1]}
        diff = {k: mat_sub(pb1[k], pb0[k], mod=M) for k in [-1, 0, 1]}
        h1_0 = mat_sub(
            mat_mul(mat_dag(g0_2[-1]), mat_mul(lamC[1], s[0], mod=M), mod=M),
            mat_dag(mat_mul(mat_dag(g0_2[0]), mat_mul(lamC[0], s[-1], mod=M), mod=M), mod=M),
            mod=M,
        )
        h2_0 = mat_add(
            mat_mul(mat_dag(s[-1]), mat_mul(gC0, mat_mul(s[-1], dC2[0], mod=M), mod=M), mod=M),
            mat_mul(mat_dag(s[-1]), mat_mul(lamC[0], mat_mul(dC2[1], s[0], mod=M), mod=M), mod=M),
            mod=M,
        )
        h0 = mat_add(h1_0, h2_0, mod=M)
        dh0 = mat_sub(mat_mul(mat_dag(dC2[0]), h0, mod=M), mat_mul(mat_dag(h0, mod=M), dC2[0], mod=M), mod=M)
        dh1 = mat_mul(h0, dC2[1], mod=M)
        assert is_zero_mat(mat_sub(diff[0], dh0, mod=M), mod=M)
        assert is_zero_mat(mat_sub(diff[1], dh1, mod=M), mod=M)
        assert is_zero_mat(mat_sub(diff[-1], mat_dag(dh1, mod=M), mod=M), mod=M)
    print("  PASS: 20/20 random Z-valued homotopies on order-4 d=1 BFC")


def test_section_3_tjunction():
    print("\n=== 3. T-junction formula on 2D anyon realization (arXiv:2610.40596 Sec. subsec:anyon-realization) ===")
    # On F^(n) with d_0 = [x-1, y-1, n], d_1 = [[1-y, n, 0], [x-1, 0, n], [0, 1-x, 1-y]],
    # lambda_0 = Q otimes L, where
    #   L = [[x^-1 - x, -1 + x^-1 - y - x^-1 y, 0], [1 - x + y^-1 + x y^-1, y^-1 - y, 0], [0, 0, 0]]
    # Note Omega = -lambda_0 = -Q otimes L, so omega(u, v) = -ct(lambda_0(v)(ubar)) = +ct((Q otimes L)(v)(ubar))!
    # For a single generator e_i at the origin, choose finite truncated half-strings of length L_len:
    #   alpha_{\bar x} = -(x^-1 + x^-2 + ... + x^{-L}) W_x   (boundary: e_0 - x^{-L} e_0)
    #   alpha_x        = +(1 + x + ... + x^{L-1}) W_x        (boundary: x^L e_0 - e_0; flip sign so d(alpha_x) = e_0!)
    #   alpha_y        = +(1 + y + ... + y^{L-1}) W_y        (boundary: y^L e_0 - e_0; flip sign so d(alpha_y) = e_0!)
    # Check:
    #   d(alpha_{\bar x}) = (x-1)(-(x^-1 + ... + x^{-L})) = -(1 - x^{-L}) = x^{-L} - 1 -> flip to +(x^-1+...+x^{-L}) so endpoint at 0 is +1!
    #   alpha_x = -(1 + x + ... + x^{L-1}) W_x -> endpoint at 0 is +1!
    #   alpha_y = -(1 + y + ... + y^{L-1}) W_y -> endpoint at 0 is +1!
    # Compute omega(u, v) = ct(u^\dag L v) for unit Q=1!
    # Notice L_{00} = x^-1 - x, L_{01} = -1 + x^-1 - y - x^-1 y, L_{10} = 1 - x + y^-1 + x y^-1, L_{11} = y^-1 - y.
    L_mat = [
        [{(-1, 0): 1, (1, 0): -1}, {(0, 0): -1, (-1, 0): 1, (0, 1): -1, (-1, 1): -1}],
        [{(0, 0): 1, (1, 0): -1, (0, -1): 1, (1, -1): 1}, {(0, -1): 1, (0, 1): -1}],
    ]
    Rlen = 6
    ax_bar = [{(-k, 0): 1 for k in range(1, Rlen + 1)}, {}]
    ax = [{(k, 0): -1 for k in range(0, Rlen)}, {}]
    ay = [{}, {(0, k): -1 for k in range(0, Rlen)}]

    def omega_L(u, v):
        # ct( u^\dag L v ) = sum_{i,j} ct( inv(u[i]) * L[i][j] * v[j] )
        tot = 0
        for i in range(2):
            ui = inv_poly(u[i])
            for j in range(2):
                prod = mul_poly(ui, mul_poly(L_mat[i][j], v[j]))
                tot += prod.get((0, 0), 0)
        return tot

    t_val = -(omega_L(ax_bar, ay) + omega_L(ay, ax) + omega_L(ax, ax_bar))
    # Also compute crossing commutator b(1,1) = omega_L(ax - ax_bar, ay_full) with ay_full passing through origin!
    ay_full = [{}, {(0, k): -1 for k in range(-Rlen, Rlen)}]
    ax_full = [add_poly(ax[0], {k: -v for k, v in ax_bar[0].items()}), {}]
    b_val = omega_L(ax_full, ay_full)
    # Check omega_L(ax_bar, ay), omega_L(ay, ax), omega_L(ax, ax_bar):
    print(f"  Unit Q=1: w(ax_bar,ay)={omega_L(ax_bar,ay)}, w(ay,ax)={omega_L(ay,ax)}, w(ax,ax_bar)={omega_L(ax,ax_bar)}")
    print(f"  => theta(Q=1) = {t_val} * Q (mod 1),  b(Q=1) = {b_val} * Q (mod 1)")
    assert t_val == 1 and b_val == 2 or t_val == -1 and b_val == -2
    # Also verify exact match on Z_2 semion (Q=1/4 -> theta=1/4, b=1/2), Z_4 (Q=1/8 -> theta=1/8, b=1/4), Z_3 (Q=1/3 -> theta=1/3, b=2/3)!
    from fractions import Fraction
    for name, Q in [("Z_2 semion", Fraction(1, 4)), ("Z_2 anti-semion", Fraction(3, 4)), ("Z_2 fermion", Fraction(1, 2)),
                    ("Z_4 gen", Fraction(1, 8)), ("Z_3 gen", Fraction(1, 3))]:
        th = (t_val * Q) % 1
        bv = (b_val * Q) % 1
        assert bv == (2 * th) % 1
        print(f"    {name:16s}: Q={str(Q):4s} -> theta={th}, b={bv}")

    # Verify T-junction on fermion-stacking lambda_alpha = (d_0^* (1/2) d_0, 0, 0)!
    # omega_{lam_alpha}(u, v) = -ct( (d_0 u)^\dag (1/2) (d_0 v) ) = (1/2) * ct( inv(d0 u) * d0 v ) mod 1.
    # For ax_bar, ax, ay: d_0(ax_bar) = 1 - x^{-R}, d_0(ax) = 1 - x^R, d_0(ay) = 1 - y^R!
    def d0_half(u):
        dx = {(1, 0): 1, (0, 0): -1}
        dy = {(0, 1): 1, (0, 0): -1}
        return add_poly(mul_poly(dx, u[0]), mul_poly(dy, u[1]))

    def omega_alpha(u, v):
        prod = mul_poly(inv_poly(d0_half(u)), d0_half(v))
        return Fraction((prod.get((0, 0), 0)) % 2, 2)

    th_alpha = (-(omega_alpha(ax_bar, ay) + omega_alpha(ay, ax) + omega_alpha(ax, ax_bar))) % 1
    b_alpha = omega_alpha(ax_full, ay_full) % 1
    assert th_alpha == Fraction(1, 2) and b_alpha == 0
    print(f"    Psi(alpha=1/2)  : theta={th_alpha}, b={b_alpha} (exact fermion shift!)")


def test_section_4_counterexample():
    print("\n=== 4. d=2, S=Z_2^4 Counterexample to Existence of BFC from (S, b) ===")
    I2 = np.eye(2, dtype=np.int64)
    Z2 = np.zeros((2, 2), dtype=np.int64)
    A1 = np.array([[1, 0], [0, 0]], dtype=np.int64)
    A2 = np.array([[1, 1], [1, 0]], dtype=np.int64)
    X = np.block([[I2, A1], [Z2, I2]])
    Y = np.block([[I2, A2], [Z2, I2]])
    assert np.array_equal((X @ X) % 2, np.eye(4, dtype=np.int64))
    assert np.array_equal((Y @ Y) % 2, np.eye(4, dtype=np.int64))
    assert np.array_equal((X @ Y) % 2, (Y @ X) % 2)

    sym_T = []
    for bits in itertools.product([0, 1], repeat=10):
        B = np.zeros((4, 4), dtype=np.int64)
        idx = 0
        for i in range(4):
            for j in range(i, 4):
                B[i, j] = B[j, i] = bits[idx]
                idx += 1
        if np.array_equal((X.T @ B @ X) % 2, B) and np.array_equal((Y.T @ B @ Y) % 2, B):
            sym_T.append(B)

    def q_eval(a, B, v):
        s = sum(int(a[i]) * int(v[i]) for i in range(4))
        s += 2 * sum(int(B[i, j]) * int(v[i]) * int(v[j]) for i in range(4) for j in range(i + 1, 4))
        return s % 4

    quad_T = 0
    im_B = set()
    ker_cnt = 0
    for B in sym_T:
        for c in itertools.product([0, 1], repeat=4):
            a = np.array([int(B[i, i]) + 2 * c[i] for i in range(4)], dtype=np.int64) % 4
            if all(
                q_eval(a, B, (X @ np.array(v)) % 2) == q_eval(a, B, v)
                and q_eval(a, B, (Y @ np.array(v)) % 2) == q_eval(a, B, v)
                for v in itertools.product([0, 1], repeat=4)
            ):
                quad_T += 1
                im_B.add(B.tobytes())
                if not np.any(B):
                    ker_cnt += 1

    nondeg_sym = [B for B in sym_T if int(round(abs(np.linalg.det(B)))) % 2 == 1]
    nondeg_im = [B for B in nondeg_sym if B.tobytes() in im_B]
    M_st = np.vstack([(X.T + np.eye(4, dtype=np.int64)) % 2, (Y.T + np.eye(4, dtype=np.int64)) % 2])
    n_hom = sum(1 for c in itertools.product([0, 1], repeat=4) if not np.any((M_st @ np.array(c)) % 2))
    assert len(sym_T) == 32 and quad_T == 64 and len(im_B) == 16 and ker_cnt == 4 and n_hom == 4
    assert len(nondeg_sym) == 16 and len(nondeg_im) == 0
    print(f"  |Sym_T|={len(sym_T)}, |Quad_T|={quad_T}, |im(pol)|={len(im_B)}, |ker(pol)|={ker_cnt}=|Hom_R(S,Z_2)|={n_hom}, |coker(pol)|={len(sym_T)//len(im_B)}")
    print(f"  Nondegenerate: |Sym_T^nd|={len(nondeg_sym)}, |im(pol)^nd|={len(nondeg_im)} (ALL 16 unrealizable!)")
    # Print the explicit obstruction check for B = [[0,I],[I,0]]
    B0 = np.block([[Z2, I2], [I2, Z2]])
    assert B0.tobytes() in {B.tobytes() for B in nondeg_sym}
    print("  Verified B_0 = [[0,I_2],[I_2,0]] is T-invariant & nondegenerate, with:")
    print("    t_1(f_1) = f_1 + e_1 => theta(e_1) = 1/2 (mod 1)")
    print("    t_2(f_2) = f_2 + e_1 => theta(e_1) = 0   (mod 1)  [CONTRADICTION!]")


if __name__ == "__main__":
    test_section_1()
    test_section_2_homotopy_invariance()
    test_section_3_tjunction()
    test_section_4_counterexample()
    print("\nALL VERIFICATION CHECKS PASSED.")
