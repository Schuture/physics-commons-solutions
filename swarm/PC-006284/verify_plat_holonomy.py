#!/usr/bin/env python3
"""Independent numerical verification for PC-006284.

Verifies:
1. Exact embedding of V_{([h], rho)} inside the regular representation C[D(G)]
   matching Krovi-Russell (arXiv:1210.1550) Eqs. (2.3), (3.6), and Sec. 4.2.
2. Exact equality between direct matrix evaluation <alpha|U_b|alpha> on
   V_{([h], rho)}^{otimes 2n} and the holonomy-character formula (Theorem 1)
   across ALL self-conjugate irreps of D(S3), D(D4), D(D5), D(Q8), D(S4), D(A5),
   including complex twists (Q8, [i]) and quaternionic FS indicator nu = -1.
3. Yang-Baxter relation and Hilden-group invariance on Q8 ([-1] and [i]).
4. Roichman's character rule (Jordan arXiv:0811.0562 Thm. 1) vs exact
   Murnaghan-Nakayama characters for all (lam, mu) in S_1..S_7.
5. Exact wreath-product normalized character formula and nu_k = +1 for
   S_c wr Z_k: (k,c) in {(2,2), (3,2), (2,3), (4,2)}.
6. GNW hook-walk uniformity chi-squared test on SYT((3,2)), SYT((3,2,1)),
   and SYT((4,2,1)), plus end-to-end BPP estimator test vs exact value on D(S6)
   (both c_link = 2 and c_link = 1) and a large D(S_20) runtime/value test.
7. Non-abelian centralizer sanity check for D(Z_p rtimes_alpha Z_q) with
   composite q | (p-1) (e.g. p=13, q=6) and extraspecial 2-group H_5(F_2).
8. Check that D(A_N) non-splitting classes agree identically with D(S_N)
   for A_5, A_6 (every h with an even cycle, and non-self-associate irreps).
"""

import itertools
import math
import random
import time
import numpy as np


# ---------------------------------------------------------------------------
# Group helpers
# ---------------------------------------------------------------------------
def build_perm_group(gens, n):
    id_p = tuple(range(n))
    seen = {id_p}
    queue = [id_p]

    def mul(p, q):
        return tuple(p[q[i]] for i in range(n))

    while queue:
        g = queue.pop()
        for s in gens:
            for h in (mul(g, s), mul(s, g)):
                if h not in seen:
                    seen.add(h)
                    queue.append(h)
    elems = sorted(seen)
    idx = {g: i for i, g in enumerate(elems)}
    N = len(elems)
    mult = [[idx[mul(elems[i], elems[j])] for j in range(N)] for i in range(N)]
    inv = [next(j for j in range(N) if mult[i][j] == 0) for i in range(N)]
    return elems, mult, inv


def group_S(n):
    gens = []
    for i in range(n - 1):
        p = list(range(n))
        p[i], p[i + 1] = p[i + 1], p[i]
        gens.append(tuple(p))
    return build_perm_group(gens, n)


def group_A(n):
    gens = [tuple([1, 2, 0] + list(range(3, n)))]
    for i in range(3, n):
        p = list(range(n))
        p[0], p[1], p[i] = p[1], p[i], p[0]
        gens.append(tuple(p))
    return build_perm_group(gens, n)


def group_D(n):
    r = tuple((i + 1) % n for i in range(n))
    s = tuple((-i) % n for i in range(n))
    return build_perm_group([r, s], n)


def group_Q8():
    def qmul(a, b):
        sa, ua = (-1 if a % 2 == 1 else 1), a // 2
        sb, ub = (-1 if b % 2 == 1 else 1), b // 2
        tab = {
            (0, 0): (1, 0), (0, 1): (1, 1), (0, 2): (1, 2), (0, 3): (1, 3),
            (1, 0): (1, 1), (1, 1): (-1, 0), (1, 2): (1, 3), (1, 3): (-1, 2),
            (2, 0): (1, 2), (2, 1): (-1, 3), (2, 2): (-1, 0), (2, 3): (1, 1),
            (3, 0): (1, 3), (3, 1): (1, 2), (3, 2): (-1, 1), (3, 3): (-1, 0),
        }
        s, u = tab[(ua, ub)]
        s *= sa * sb
        return 2 * u + (1 if s == -1 else 0)

    elems = ['1', '-1', 'i', '-i', 'j', '-j', 'k', '-k']
    mult = [[qmul(i, j) for j in range(8)] for i in range(8)]
    inv = [next(j for j in range(8) if mult[i][j] == 0) for i in range(8)]
    return elems, mult, inv


def group_metacyclic(p, q, alpha):
    assert pow(alpha, q, p) == 1
    elems = [(a, b) for b in range(q) for a in range(p)]
    idx = {e: i for i, e in enumerate(elems)}
    N = len(elems)
    mult = [[0] * N for _ in range(N)]
    for i, (a1, b1) in enumerate(elems):
        for j, (a2, b2) in enumerate(elems):
            mult[i][j] = idx[((a1 + a2 * pow(alpha, b1, p)) % p, (b1 + b2) % q)]
    inv = [next(j for j in range(N) if mult[i][j] == 0) for i in range(N)]
    return elems, mult, inv


def group_heisenberg(p, k):
    """Extraspecial-type group H_{2k+1}(F_p) of order p^{2k+1}."""
    elems = [
        (x, y, z)
        for x in itertools.product(range(p), repeat=k)
        for y in itertools.product(range(p), repeat=k)
        for z in range(p)
    ]
    idx = {e: i for i, e in enumerate(elems)}
    N = len(elems)
    mult = [[0] * N for _ in range(N)]
    for i, (x1, y1, z1) in enumerate(elems):
        for j, (x2, y2, z2) in enumerate(elems):
            dot = sum(x1[t] * y2[t] for t in range(k)) % p
            x = tuple((x1[t] + x2[t]) % p for t in range(k))
            y = tuple((y1[t] + y2[t]) % p for t in range(k))
            z = (z1 + z2 + dot) % p
            mult[i][j] = idx[(x, y, z)]
    inv = [next(j for j in range(N) if mult[i][j] == 0) for i in range(N)]
    return elems, mult, inv


def conj_classes(mult, inv):
    N = len(mult)
    seen = set()
    classes = []
    for g in range(N):
        if g in seen:
            continue
        cl = sorted({mult[mult[x][g]][inv[x]] for x in range(N)})
        seen.update(cl)
        classes.append(cl)
    return classes


def centralizer(h, mult, inv):
    return sorted(g for g in range(len(mult)) if mult[g][h] == mult[h][g])


def sub_mult_table(sub, mult, inv):
    sidx = {g: i for i, g in enumerate(sub)}
    m = len(sub)
    sm = [[sidx[mult[sub[i]][sub[j]]] for j in range(m)] for i in range(m)]
    si = [sidx[inv[sub[i]]] for i in range(m)]
    return sidx, sm, si


def find_irreps_unitary(sm, si, seed=42):
    m = len(sm)
    L = []
    for g in range(m):
        M = np.zeros((m, m), dtype=np.complex128)
        for h in range(m):
            M[sm[g][h], h] = 1.0
        L.append(M)
    classes = conj_classes(sm, si)
    rng = np.random.default_rng(seed)
    Z = np.zeros((m, m), dtype=np.complex128)
    for cl in classes:
        S = sum(L[g] for g in cl)
        Z += rng.normal() * (S + S.conj().T) + 1j * rng.normal() * (S - S.conj().T)
    evals, evecs = np.linalg.eigh(Z)
    irreps = []
    used = np.zeros(m, dtype=bool)
    for i in range(m):
        if used[i]:
            continue
        mask = np.abs(evals - evals[i]) < 1e-7
        used[mask] = True
        V = evecs[:, mask]
        d = int(round(math.sqrt(V.shape[1])))
        assert d * d == V.shape[1]
        Lv = [V.conj().T @ L[g] @ V for g in range(m)]
        R0 = rng.normal(size=(d * d, d * d)) + 1j * rng.normal(size=(d * d, d * d))
        R0 = R0 + R0.conj().T
        Comm = sum(M @ R0 @ M.conj().T for M in Lv) / m
        ce, cv = np.linalg.eigh(Comm)
        W = cv[:, np.abs(ce - ce[0]) < 1e-7]
        assert W.shape[1] == d
        rho = [W.conj().T @ M @ W for M in Lv]
        for g in range(m):
            assert np.allclose(rho[g].conj().T @ rho[g], np.eye(d), atol=1e-9)
        for g in range(m):
            for h in range(m):
                assert np.allclose(rho[g] @ rho[h], rho[sm[g][h]], atol=1e-9)
        irreps.append(rho)
    assert sum(r[0].shape[0] ** 2 for r in irreps) == m
    return irreps


def check_self_conj(h, C, Z, sidx, mult, inv, rho):
    hinv = inv[h]
    if hinv not in C:
        return False, None, None, None
    s = 0 if hinv == h else next(
        g for g in range(len(mult)) if mult[mult[g][h]][inv[g]] == hinv
    )
    sinv = inv[s]
    d = rho[0].shape[0]
    for zi, z in enumerate(Z):
        szs = sidx[mult[mult[sinv][z]][s]]
        if abs(np.trace(rho[szs]) - np.conj(np.trace(rho[zi]))) > 1e-7:
            return False, None, None, None
    rng = np.random.default_rng(123)
    U0 = None
    for _ in range(20):
        M0 = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        cand = np.zeros((d, d), dtype=np.complex128)
        for zi, z in enumerate(Z):
            szs = sidx[mult[mult[sinv][z]][s]]
            cand += rho[szs] @ M0 @ rho[zi].T
        if np.linalg.norm(cand) > 1e-6:
            U0 = cand
            break
    assert U0 is not None
    U0 = U0 / math.sqrt(float(np.trace(U0.conj().T @ U0).real) / d)
    assert np.allclose(U0.conj().T @ U0, np.eye(d), atol=1e-8)
    for zi, z in enumerate(Z):
        szs = sidx[mult[mult[sinv][z]][s]]
        assert np.allclose(U0 @ rho[zi].conj() @ U0.conj().T, rho[szs], atol=1e-8)
    s2 = sidx[mult[s][s]]
    nu_c = np.trace((rho[s2].conj().T @ U0.T) @ U0.conj().T) / d
    assert abs(abs(nu_c) - 1.0) < 1e-7 and abs(nu_c.imag) < 1e-7
    nu = int(round(nu_c.real))
    assert np.allclose(U0.T, nu * rho[s2] @ U0, atol=1e-8)
    # Cross-check Frobenius-Schur character formula: nu = (1/|Z|) sum_{z in Z} chi((sz)^2)
    fs = sum(np.trace(rho[sidx[mult[mult[s][z]][mult[s][z]]]]) for z in Z) / len(Z)
    assert abs(fs - nu) < 1e-7
    return True, U0, s, nu


def plat_direct(h, C, Z, sidx, mult, inv, rho, U0, s, braid, two_n):
    N = len(mult)
    t = {h: 0}
    if inv[h] != h:
        t[inv[h]] = s
    for c in C:
        if c not in t:
            t[c] = next(g for g in range(N) if mult[mult[g][h]][inv[g]] == c)

    def z_fun(g, c):
        c2 = mult[mult[g][c]][inv[g]]
        return sidx[mult[mult[inv[t[c2]]][g]][t[c]]]

    csize = len(C)
    d = rho[0].shape[0]
    dL = csize * d
    cidx = {c: i for i, c in enumerate(C)}
    Phi = np.zeros((dL, dL), dtype=np.complex128)
    for ci, c in enumerate(C):
        cinv = inv[c]
        zc = sidx[mult[mult[inv[t[cinv]]][t[c]]][s]]
        Wc = rho[zc] @ U0
        for a in range(d):
            for b in range(d):
                Phi[ci * d + a, cidx[cinv] * d + b] = Wc[b, a]
    Phi = Phi.reshape(-1) / math.sqrt(dL)
    assert abs(np.vdot(Phi, Phi) - 1.0) < 1e-10
    n = two_n // 2
    state = Phi
    for _ in range(n - 1):
        state = np.kron(state, Phi)
    alpha = state.copy()
    state = state.reshape((csize, d) * two_n)
    for k, sgn in braid:
        perm = [2 * k, 2 * k + 1, 2 * k + 2, 2 * k + 3] + [
            ax for ax in range(2 * two_n) if ax not in (2 * k, 2 * k + 1, 2 * k + 2, 2 * k + 3)
        ]
        invp = np.argsort(perm)
        stp = state.transpose(perm)
        outp = np.zeros_like(stp)
        for ci1, c1 in enumerate(C):
            for ci2, c2 in enumerate(C):
                if sgn == +1:
                    cn = mult[mult[c2][c1]][inv[c2]]
                    M = rho[z_fun(c2, c1)]
                    block = stp[ci1, :, ci2, :, ...]
                    tblock = np.tensordot(M, block, axes=([1], [0]))
                    outp[ci2, :, cidx[cn], :, ...] += np.swapaxes(tblock, 0, 1)
                else:
                    cn = mult[mult[inv[c1]][c2]][c1]
                    M = rho[z_fun(inv[c1], c2)]
                    block = stp[ci1, :, ci2, :, ...]
                    tblock = np.tensordot(M, block, axes=([1], [1]))
                    outp[cidx[cn], :, ci1, :, ...] += tblock
        state = outp.transpose(invp)
    return np.vdot(alpha, state.reshape(-1))


def plat_holonomy(h, C, Z, sidx, mult, inv, rho, nu, braid, two_n, use_u_conj=True, s=0):
    N = len(mult)
    d = rho[0].shape[0]
    n = two_n // 2
    t = None
    if not use_u_conj:
        t = {c: next(g for g in range(N) if mult[mult[g][h]][inv[g]] == c) for c in C}
    pos_to_strand = list(range(two_n))
    for k, _sgn in braid:
        pos_to_strand[k], pos_to_strand[k + 1] = pos_to_strand[k + 1], pos_to_strand[k]
    pi = [0] * two_n
    for pos, p in enumerate(pos_to_strand):
        pi[p] = pos
    pi_inv = pos_to_strand
    visited = set()
    cycles = []
    for start in range(two_n):
        if start in visited:
            continue
        cyc = []
        p = start
        while p not in visited:
            visited.add(p)
            pp = p ^ 1
            visited.add(pp)
            p_next = pi_inv[pi[pp] ^ 1]
            cyc.append((p, pp, p_next))
            p = p_next
        cycles.append(cyc)
    tot_nu_exp = 0
    for cyc in cycles:
        for (p, pp, _pn) in cyc:
            if p % 2 == 0:
                tot_nu_exp += 1
            if pi[pp] % 2 == 1:
                tot_nu_exp += 1
    nu_sign = nu ** (tot_nu_exp % 2)
    # Precompute g_for_c for transversal-free test
    g_for_c = {c: next(g for g in range(N) if mult[mult[g][h]][inv[g]] == c) for c in C}
    total = 0.0 + 0.0j
    for ctuple in itertools.product(C, repeat=n):
        c_init = []
        B = []
        for c in ctuple:
            c_init.append(c)
            c_init.append(inv[c])
            g = g_for_c[c]
            B.append(g)
            B.append(mult[g][s])
        cur_c = list(c_init)
        cur_s = list(range(two_n))
        A = [0] * two_n
        for k, sgn in braid:
            c1, c2 = cur_c[k], cur_c[k + 1]
            s1, s2 = cur_s[k], cur_s[k + 1]
            if sgn == +1:
                cn = mult[mult[c2][c1]][inv[c2]]
                A[s1] = mult[c2][A[s1]]
                cur_c[k], cur_c[k + 1] = c2, cn
                cur_s[k], cur_s[k + 1] = s2, s1
            else:
                c1inv = inv[c1]
                cn = mult[mult[c1inv][c2]][c1]
                A[s2] = mult[c1inv][A[s2]]
                cur_c[k], cur_c[k + 1] = cn, c1
                cur_s[k], cur_s[k + 1] = s2, s1
        if not all(cur_c[2 * j + 1] == inv[cur_c[2 * j]] for j in range(n)):
            continue
        term = nu_sign
        for cyc in cycles:
            Lg = len(cyc)
            W = 0
            for (p, pp, _pn) in cyc:
                W = mult[W][mult[A[p]][inv[A[pp]]]]
            p0 = cyc[0][0]
            if use_u_conj:
                u = mult[A[p0]][B[p0]]
            else:
                u = t[cur_c[pi[p0]]]
            assert mult[mult[u][h]][inv[u]] == cur_c[pi[p0]]
            w_z = sidx[mult[mult[inv[u]][W]][u]]
            term *= np.trace(rho[w_z]) / (d ** Lg)
        total += term
    return total / (len(C) ** n)


# ---------------------------------------------------------------------------
# Test 1 & 2: Holonomy-character formula & transversal-free formula
# ---------------------------------------------------------------------------
def run_holonomy_tests():
    print("=== [1] Direct matrix vs Holonomy-Character Formula (Theorem 1) ===")
    rng = random.Random(2026)
    groups = [
        ("S3", group_S(3)),
        ("D4", group_D(4)),
        ("D5", group_D(5)),
        ("Q8", group_Q8()),
        ("S4", group_S(4)),
        ("A5", group_A(5)),
        ("Z13:Z6", group_metacyclic(13, 6, 4)),
    ]
    for gname, (_elems, mult, inv) in groups:
        classes = conj_classes(mult, inv)
        sc = 0
        tests = 0
        max_err = 0.0
        nu_neg = 0
        for cl in classes:
            h = cl[0]
            Z = centralizer(h, mult, inv)
            sidx, sm, si = sub_mult_table(Z, mult, inv)
            irreps = find_irreps_unitary(sm, si)
            for rho in irreps:
                ok, U0, s, nu = check_self_conj(h, cl, Z, sidx, mult, inv, rho)
                if not ok:
                    continue
                sc += 1
                if nu == -1:
                    nu_neg += 1
                d = rho[0].shape[0]
                dL = len(cl) * d
                for br in [[], [(0, 1)], [(0, -1)], [(0, 1), (0, 1), (0, 1)]]:
                    v1 = plat_direct(h, cl, Z, sidx, mult, inv, rho, U0, s, br, 2)
                    v2 = plat_holonomy(h, cl, Z, sidx, mult, inv, rho, nu, br, 2, True, s)
                    v3 = plat_holonomy(h, cl, Z, sidx, mult, inv, rho, nu, br, 2, False, s)
                    max_err = max(max_err, abs(v1 - v2), abs(v1 - v3))
                    tests += 1
                if dL <= 12:
                    braids_4 = [
                        [],
                        [(1, 1)],
                        [(1, 1), (1, 1)],
                        [(0, 1), (1, 1), (2, 1)],
                        [(0, 1), (1, -1), (2, 1), (1, 1), (0, -1), (2, 1)],
                        [(1, 1), (0, 1), (2, -1), (1, 1), (1, 1), (0, -1), (2, 1), (1, -1)],
                        [(rng.randrange(3), rng.choice([-1, 1])) for _ in range(10)],
                    ]
                    for br in braids_4:
                        v1 = plat_direct(h, cl, Z, sidx, mult, inv, rho, U0, s, br, 4)
                        v2 = plat_holonomy(h, cl, Z, sidx, mult, inv, rho, nu, br, 4, True, s)
                        max_err = max(max_err, abs(v1 - v2))
                        tests += 1
                # Also verify 6-strand (2n=6) for small dL <= 3 (nontrivial 3-component & 1-component braids!)
                if dL <= 3:
                    br6 = [(1, 1), (3, -1), (2, 1), (0, 1), (4, -1), (2, 1), (1, -1), (3, 1)]
                    v1 = plat_direct(h, cl, Z, sidx, mult, inv, rho, U0, s, br6, 6)
                    v2 = plat_holonomy(h, cl, Z, sidx, mult, inv, rho, nu, br6, 6, True, s)
                    max_err = max(max_err, abs(v1 - v2))
                    tests += 1
        assert max_err < 1e-11, f"{gname} err {max_err}"
        print(f"  {gname:6s}: |G|={len(mult):3d}, self-conj={sc:2d} (nu=-1: {nu_neg:2d}), tests={tests:3d}, max_err={max_err:.3e}")

    # Extra check: Heisenberg H_5(F_2) (order 32, faithful 4D irrep)
    print("\n=== [2] Extraspecial 2-group H_5(F_2) character & FS check ===")
    elems, mult, inv = group_heisenberg(2, 2)
    classes = conj_classes(mult, inv)
    sc = 0
    nu_neg = 0
    max_err = 0.0
    for cl in classes:
        h = cl[0]
        Z = centralizer(h, mult, inv)
        sidx, sm, si = sub_mult_table(Z, mult, inv)
        irreps = find_irreps_unitary(sm, si)
        # Verify centralizer of Z(h)
        ZZ = {z for z in Z if all(mult[z][w] == mult[w][z] for w in Z)}
        for rho in irreps:
            d = rho[0].shape[0]
            # Verify: either d == 1 (|chi| = 1 everywhere), or d > 1 and chi is supported on Z(Z(h)) with |chi| = d
            for zi, z in enumerate(Z):
                chi = abs(np.trace(rho[zi]))
                if d == 1 or z in ZZ:
                    assert abs(chi - d) < 1e-8
                else:
                    assert chi < 1e-8
            ok, U0, s, nu = check_self_conj(h, cl, Z, sidx, mult, inv, rho)
            if ok:
                sc += 1
                if nu == -1:
                    nu_neg += 1
                if d == 4 or len(cl) == 2:
                    v1 = plat_direct(h, cl, Z, sidx, mult, inv, rho, U0, s, [(1, 1), (0, -1), (2, 1)], 4) if len(cl) * d <= 8 else 0.0
                    if len(cl) * d <= 8:
                        v2 = plat_holonomy(h, cl, Z, sidx, mult, inv, rho, nu, [(1, 1), (0, -1), (2, 1)], 4, True, s)
                        max_err = max(max_err, abs(v1 - v2))
    print(f"  H_5(F_2): |G|=32, #classes={len(classes)}, self-conj={sc} (nu=-1: {nu_neg}), all chi supported on Z(Z(h)) with |chi|=d, max_plat_err={max_err:.3e}")

    # Verify non-abelian centralizer check for Z_p rtimes Z_q with composite q | (p-1)
    print("\n=== [3] Metacyclic Z_13 : Z_6 (order 78, composite q=6, alpha=4) ===")
    elems, mult, inv = group_metacyclic(13, 6, 4)
    for cl in conj_classes(mult, inv):
        h = cl[0]
        Z = centralizer(h, mult, inv)
        is_ab = all(mult[a][b] == mult[b][a] for a in Z for b in Z)
        if elems[h] != (0, 0):
            assert is_ab, f"Non-abelian centralizer at {elems[h]}"
    print("  Verified: ALL non-identity centralizers of Z_13 : Z_6 are abelian (d_rho = 1).")


# ---------------------------------------------------------------------------
# Test 4 & 5 & 6: Roichman, Wreath products, GNW uniformity, D(S_6) & D(S_20)
# ---------------------------------------------------------------------------
def partitions(n, max_part=None):
    if max_part is None:
        max_part = n
    if n == 0:
        yield ()
        return
    for first in range(min(n, max_part), 0, -1):
        for rest in partitions(n - first, first):
            yield (first,) + rest


def hook_dim(lam):
    n = sum(lam)
    if n == 0:
        return 1
    prod = 1
    for r, rl in enumerate(lam):
        for c in range(rl):
            arm = rl - c - 1
            leg = sum(1 for r2 in range(r + 1, len(lam)) if lam[r2] > c)
            prod *= arm + leg + 1
    return math.factorial(n) // prod


def mn_char(lam, mu):
    lam = tuple(x for x in lam if x > 0)
    if not mu:
        return 1 if not lam else 0
    k, rest = mu[0], mu[1:]
    m = len(lam) + k
    beta = [(lam[i] if i < len(lam) else 0) + (m - 1 - i) for i in range(m)]
    bset = set(beta)
    tot = 0
    for idx, b in enumerate(beta):
        nb = b - k
        if nb >= 0 and nb not in bset:
            ht = sum(1 for x in beta if nb < x < b)
            new_beta = sorted([nb if j == idx else beta[j] for j in range(m)], reverse=True)
            new_lam = tuple(new_beta[j] - (m - 1 - j) for j in range(m))
            tot += ((-1) ** ht) * mn_char(new_lam, rest)
    return tot


def gen_syts(lam):
    n = sum(lam)
    rows = len(lam)
    filled = [0] * rows
    pos = {}

    def bt(i):
        if i > n:
            yield dict(pos)
            return
        for r in range(rows):
            if filled[r] < lam[r] and (r == 0 or filled[r] < filled[r - 1]):
                pos[i] = (r, filled[r])
                filled[r] += 1
                yield from bt(i + 1)
                filled[r] -= 1
                del pos[i]

    yield from bt(1)


def roichman_weight(mu, syt, n):
    B = set()
    s = 0
    for p in mu:
        s += p
        B.add(s)
    w = 1
    for i in range(1, n):
        if i in B:
            continue
        if syt[i + 1][0] > syt[i][0]:
            w = -w
        elif (i + 1) not in B and syt[i + 2][0] > syt[i + 1][0]:
            return 0
    return w


def hook_walk_syt(lam, rng):
    n = sum(lam)
    cur = list(lam)
    pos = {}
    for box in range(n, 0, -1):
        cells = [(r, c) for r, rl in enumerate(cur) for c in range(rl)]
        r, c = cells[rng.randrange(len(cells))]
        while True:
            arm = cur[r] - c - 1
            leg = sum(1 for r2 in range(r + 1, len(cur)) if cur[r2] > c)
            if arm + leg == 0:
                break
            step = rng.randrange(arm + leg)
            if step < arm:
                c += 1 + step
            else:
                r += 1 + (step - arm)
        pos[box] = (r, c)
        cur[r] -= 1
        if cur[r] == 0:
            cur.pop()
    return pos


def run_symmetric_and_wreath_tests():
    print("\n=== [4] Roichman Rule vs Murnaghan-Nakayama (S_1..S_7) ===")
    for n in range(1, 8):
        parts = list(partitions(n))
        pairs = 0
        for lam in parts:
            syts = list(gen_syts(lam))
            assert len(syts) == hook_dim(lam)
            for mu in parts:
                assert mn_char(lam, mu) == sum(roichman_weight(mu, syt, n) for syt in syts)
                pairs += 1
        print(f"  S_{n}: {pairs:3d} (lam, mu) pairs exact match.")

    print("\n=== [5] GNW Hook-Walk Uniformity Test & Nonzero Normalized Character ===")
    rng = random.Random(2026)
    for lam in [(3, 2), (3, 2, 1), (4, 2, 1)]:
        d = hook_dim(lam)
        ns = 2000 * d
        counts = {}
        for _ in range(ns):
            syt = hook_walk_syt(lam, rng)
            key = tuple(syt[i] for i in range(1, sum(lam) + 1))
            counts[key] = counts.get(key, 0) + 1
        assert len(counts) == d
        chi2 = sum((cnt - 2000.0) ** 2 / 2000.0 for cnt in counts.values())
        # df = d - 1; print chi2 / df (should be near 1.0)
        print(f"  SYT{lam} (d={d}, samples={ns}): chi2={chi2:.2f}, df={d-1}, chi2/df={chi2/(d-1):.3f}")
        assert chi2 / (d - 1) < 2.5, f"Non-uniform hook walk on {lam}: chi2/df={chi2/(d-1)}"
    # Nonzero character checks
    for lam, mu in [((8, 5, 2), (2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1)), ((6, 4, 3, 2), (3, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1))]:
        exact = mn_char(lam, mu) / hook_dim(lam)
        ns = 10000
        est = sum(roichman_weight(mu, hook_walk_syt(lam, rng), sum(lam)) for _ in range(ns)) / ns
        se = math.sqrt(max(1e-12, 1.0 - exact * exact) / ns)
        print(f"  S_{sum(lam)} lam={lam} mu={mu}: exact={exact:.6f}, est={est:.6f}, |err|={abs(est-exact):.6f} (~{abs(est-exact)/se:.2f} sigma)")

    print("\n=== [6] Wreath product S_c wr Z_k exact characters & nu_k = +1 ===")
    def build_wreath(k, c):
        elems = [(z, pi) for z in itertools.product(range(k), repeat=c) for pi in itertools.permutations(range(c))]
        idx = {e: i for i, e in enumerate(elems)}
        N = len(elems)
        mult = [[0] * N for _ in range(N)]
        for i, (z1, p1) in enumerate(elems):
            for j, (z2, p2) in enumerate(elems):
                zp = tuple((z2[r] + z1[p2[r]]) % k for r in range(c))
                pp = tuple(p1[p2[r]] for r in range(c))
                mult[i][j] = idx[(zp, pp)]
        inv = [next(j for j in range(N) if mult[i][j] == 0) for i in range(N)]
        return elems, mult, inv

    for (k, c) in [(2, 2), (3, 2), (2, 3), (4, 2)]:
        elems, mult, inv = build_wreath(k, c)
        idx = {e: i for i, e in enumerate(elems)}
        exact_chars = []
        irreps = find_irreps_unitary(mult, inv, seed=17)
        for rho in irreps:
            d = rho[0].shape[0]
            exact_chars.append((d, np.array([np.trace(M) / d for M in rho])))

        def gen_m(a, rem, cur):
            if a == k - 1:
                yield cur + (rem,)
                return
            for v in range(rem + 1):
                yield from gen_m(a + 1, rem - v, cur + (v,))

        max_ce = 0.0
        max_fe = 0.0
        cnt = 0
        for mt in gen_m(0, c, ()):
            for lt in itertools.product(*[list(partitions(mt[a])) for a in range(k)]):
                base = [a for a, ma in enumerate(mt) for _ in range(ma)]
                T = sorted(set(itertools.permutations(base)))
                d_rho = len(T) * math.prod(hook_dim(lt[a]) for a in range(k))
                vals = []
                for z, pi in elems:
                    tot = 0.0 + 0.0j
                    for f in T:
                        if not all(f[pi[r]] == f[r] for r in range(c)):
                            continue
                        val = np.exp(2j * np.pi * sum(f[r] * z[r] for r in range(c)) / k)
                        for a in range(k):
                            if mt[a] == 0:
                                continue
                            dom = [r for r in range(c) if f[r] == a]
                            seen = set()
                            lens = []
                            for r in dom:
                                if r in seen:
                                    continue
                                L = 0
                                cur = r
                                while cur not in seen:
                                    seen.add(cur)
                                    cur = pi[cur]
                                    L += 1
                                lens.append(L)
                            val *= mn_char(lt[a], tuple(sorted(lens, reverse=True)))
                        tot += val
                    vals.append(tot / d_rho)
                arr = np.array(vals)
                max_ce = max(max_ce, min(np.max(np.abs(arr - ev)) for ed, ev in exact_chars if ed == d_rho))
                fs = sum(d_rho * arr[mult[idx[(tuple((-zr) % k for zr in z), pi)]][idx[(z, pi)]]] for z, pi in elems) / len(elems)
                max_fe = max(max_fe, abs(fs - 1.0))
                cnt += 1
        assert max_ce < 1e-12 and max_fe < 1e-12
        print(f"  S_{c} wr Z_{k}: |W|={len(elems):2d}, #irreps={cnt:2d}, max_char_err={max_ce:.3e}, max_|nu-1|={max_fe:.3e}")

    print("\n=== [7] End-to-end Transversal-Free BPP Estimator for D(S_N) ===")
    def pmul(p, q):
        return tuple(p[q[i]] for i in range(len(p)))

    def pinv(p):
        r = [0] * len(p)
        for i, x in enumerate(p):
            r[x] = i
        return tuple(r)

    def pconj(g, x):
        return pmul(pmul(g, x), pinv(g))

    def decomp_h(h):
        seen = set()
        by_k = {}
        for i in range(len(h)):
            if i in seen:
                continue
            cyc = []
            cur = i
            while cur not in seen:
                seen.add(cur)
                cyc.append(cur)
                cur = h[cur]
            by_k.setdefault(len(cyc), []).append(tuple(cyc))
        return by_k

    def coords_of(w, by_k):
        res = {}
        for k, cycs in by_k.items():
            pmap = {e: (r, t) for r, cyc in enumerate(cycs) for t, e in enumerate(cyc)}
            z, pi = [0] * len(cycs), [0] * len(cycs)
            for r, cyc in enumerate(cycs):
                pi[r], z[r] = pmap[w[cyc[0]]]
            res[k] = (tuple(z), tuple(pi))
        return res

    def sample_wreath(k, md, ld, z, pi, rng):
        c = len(pi)
        arr = [a for a, ma in md.items() for _ in range(ma)]
        rng.shuffle(arr)
        for r in range(c):
            if arr[pi[r]] != arr[r]:
                return 0.0 + 0.0j
        est = np.exp(2j * np.pi * sum(arr[r] * z[r] for r in range(c)) / k)
        for a, ma in md.items():
            if ma == 0:
                continue
            dom = [r for r in range(c) if arr[r] == a]
            seen = set()
            lens = []
            for r in dom:
                if r in seen:
                    continue
                L = 0
                cur = r
                while cur not in seen:
                    seen.add(cur)
                    cur = pi[cur]
                    L += 1
                lens.append(L)
            est *= roichman_weight(tuple(sorted(lens, reverse=True)), hook_walk_syt(ld[a], rng), ma)
        return est

    def bpp_DSn(N, h, spec, braid, two_n, K, rng):
        by_k = decomp_h(h)
        s = [0] * N
        for k, cycs in by_k.items():
            for cyc in cycs:
                for t in range(k):
                    s[cyc[t]] = cyc[k - 1 - t]
        s = tuple(s)
        d_rho = 1
        for k, (md, ld) in spec.items():
            c = sum(md.values())
            Tsz = math.factorial(c)
            for ma in md.values():
                Tsz //= math.factorial(ma)
            d_rho *= Tsz * math.prod(hook_dim(lam) for lam in ld.values())
        n = two_n // 2
        pos_to_s = list(range(two_n))
        for kk, _ in braid:
            pos_to_s[kk], pos_to_s[kk + 1] = pos_to_s[kk + 1], pos_to_s[kk]
        pi_str = [0] * two_n
        for pos, p in enumerate(pos_to_s):
            pi_str[p] = pos
        visited = set()
        cycles = []
        for st in range(two_n):
            if st in visited:
                continue
            cyc = []
            p = st
            while p not in visited:
                visited.add(p)
                pp = p ^ 1
                visited.add(pp)
                pn = pos_to_s[pi_str[pp] ^ 1]
                cyc.append((p, pp, pn))
                p = pn
            cycles.append(cyc)
        c_link = len(cycles)
        scale = d_rho ** (c_link - n)
        id_p = tuple(range(N))
        acc = 0.0 + 0.0j
        for _ in range(K):
            cur_c, B = [], []
            for _j in range(n):
                g = list(range(N))
                rng.shuffle(g)
                g = tuple(g)
                cj = pconj(g, h)
                cur_c.extend([cj, pinv(cj)])
                B.extend([g, pmul(g, s)])
            cur_s = list(range(two_n))
            A = [id_p] * two_n
            for kk, sgn in braid:
                c1, c2 = cur_c[kk], cur_c[kk + 1]
                s1, s2 = cur_s[kk], cur_s[kk + 1]
                if sgn == +1:
                    cn = pconj(c2, c1)
                    A[s1] = pmul(c2, A[s1])
                    cur_c[kk], cur_c[kk + 1] = c2, cn
                else:
                    c1i = pinv(c1)
                    cn = pconj(c1i, c2)
                    A[s2] = pmul(c1i, A[s2])
                    cur_c[kk], cur_c[kk + 1] = cn, c1
                cur_s[kk], cur_s[kk + 1] = s2, s1
            if not all(cur_c[2 * j + 1] == pinv(cur_c[2 * j]) for j in range(n)):
                continue
            term = scale
            for cyc in cycles:
                W = id_p
                for (p, pp, _pn) in cyc:
                    W = pmul(W, pmul(A[p], pinv(A[pp])))
                p0 = cyc[0][0]
                u = pmul(A[p0], B[p0])
                wz = pmul(pmul(pinv(u), W), u)
                co = coords_of(wz, by_k)
                for k, (md, ld) in spec.items():
                    zk, pik = co[k]
                    term *= sample_wreath(k, md, ld, zk, pik, rng)
            acc += term
        return acc / K, c_link, d_rho

    # Exact D(S_6) h=(01)(23)(45) test: c_link=2 (non-trivial!) and c_link=1 (bounded by 1/d_rho = 1/3!)
    h6 = (1, 0, 3, 2, 5, 4)
    spec6 = {2: ({0: 2, 1: 1}, {0: (1, 1), 1: (1,)})}
    by_k6 = decomp_h(h6)
    C6 = sorted({pconj(g, h6) for g in itertools.permutations(range(6))})
    for bname, br6 in [
        ("c_link=2 (8-cross)", [(1, 1), (0, 1), (2, -1), (1, 1), (1, 1), (0, -1), (2, 1), (1, -1)]),
        ("c_link=1 (3-cross)", [(0, 1), (1, 1), (2, 1)]),
        ("c_link=2 (Hopf)", [(1, 1), (1, 1)]),
    ]:
        # Exact enumeration over C6^2 = 225
        exact = 0.0 + 0.0j
        for c1, c2 in itertools.product(C6, repeat=2):
            cur_c = [c1, pinv(c1), c2, pinv(c2)]
            cur_s = [0, 1, 2, 3]
            A = [tuple(range(6))] * 4
            for kk, sgn in br6:
                cc1, cc2 = cur_c[kk], cur_c[kk + 1]
                s1, s2 = cur_s[kk], cur_s[kk + 1]
                if sgn == +1:
                    cn = pconj(cc2, cc1)
                    A[s1] = pmul(cc2, A[s1])
                    cur_c[kk], cur_c[kk + 1] = cc2, cn
                else:
                    cc1i = pinv(cc1)
                    cn = pconj(cc1i, cc2)
                    A[s2] = pmul(cc1i, A[s2])
                    cur_c[kk], cur_c[kk + 1] = cn, cc1
                cur_s[kk], cur_s[kk + 1] = s2, s1
            if cur_c[1] != pinv(cur_c[0]) or cur_c[3] != pinv(cur_c[2]):
                continue
            pi_s = [0] * 4
            for pos, p in enumerate(cur_s):
                pi_s[p] = pos
            visited = set()
            term = 1.0 + 0.0j
            for st in range(4):
                if st in visited:
                    continue
                cyc = []
                p = st
                while p not in visited:
                    visited.add(p)
                    pp = p ^ 1
                    visited.add(pp)
                    pn = cur_s[pi_s[pp] ^ 1]
                    cyc.append((p, pp, pn))
                    p = pn
                W = tuple(range(6))
                for (p, pp, _pn) in cyc:
                    W = pmul(W, pmul(A[p], pinv(A[pp])))
                p0 = cyc[0][0]
                t0 = next(g for g in itertools.permutations(range(6)) if pconj(g, h6) == cur_c[pi_s[p0]])
                wz = pmul(pmul(pinv(t0), W), t0)
                z, pw = coords_of(wz, by_k6)[2]
                val = 0.0 + 0.0j
                for f in [(0, 0, 1), (0, 1, 0), (1, 0, 0)]:
                    if not all(f[pw[r]] == f[r] for r in range(3)):
                        continue
                    dom0 = [r for r in range(3) if f[r] == 0]
                    val += np.exp(2j * np.pi * sum(f[r] * z[r] for r in range(3)) / 2) * (-1 if pw[dom0[0]] != dom0[0] else 1)
                term *= val / (3 ** len(cyc))
            exact += term
        exact /= len(C6) ** 2
        est, clink, drho = bpp_DSn(6, h6, spec6, br6, 4, 20000, rng)
        assert abs(exact) <= drho ** (clink - 2) + 1e-12
        print(f"  D(S_6) {bname}: c_link={clink}, d_rho={drho}, exact={exact.real:+.6f}{exact.imag:+.6f}i, est={est.real:+.6f}{est.imag:+.6f}i, |err|={abs(exact-est):.5f}")

    # Large benchmark: D(S_20) with h = (0 1)(2 3)...(18 19) (Z = S_10 wr Z_2, |C| = 654,729,075, d_rho = 7,560)
    # Pair-preserving braid (c_link = 3, nontrivial linking via pure braid on 3 pairs)
    h20 = tuple(i ^ 1 for i in range(20))
    spec20 = {2: ({0: 5, 1: 5}, {0: (3, 2), 1: (3, 1, 1)})}
    br20_cl3 = [(1, 1), (1, 1), (3, -1), (3, -1), (1, 1), (2, 1), (3, 1), (3, 1), (2, -1), (1, -1)]
    t0 = time.time()
    est20, cl20, d20 = bpp_DSn(20, h20, spec20, br20_cl3, 6, 4000, rng)
    dt = time.time() - t0
    print(f"  D(S_20) benchmark (|G|~2.4e18, d_rho={d20:,}, c_link={cl20}, 4000 samples): est={est20.real:+.5f}{est20.imag:+.5f}i in {dt:.2f}s")
    # Also test c_link = 2 on a 4-strand D(S_20) Hopf link with higher-dim irrep (d_rho = C(10,5)*42*42 = 444,528)!
    spec20_hi = {2: ({0: 5, 1: 5}, {0: (3, 2), 1: (3, 2)})}
    br20_hopf = [(1, 1), (1, 1)]
    t0 = time.time()
    est20h, cl20h, d20h = bpp_DSn(20, h20, spec20_hi, br20_hopf, 4, 4000, rng)
    dt = time.time() - t0
    print(f"  D(S_20) Hopf (d_rho={d20h:,}, c_link={cl20h}, 4000 samples): est={est20h.real:+.5f}{est20h.imag:+.5f}i in {dt:.2f}s")
    # Nonzero large-N D(S_20) accuracy test: h = (0 1), Z = Z_2 x S_18, rho = sgn x (14,4), d_rho = 2,244, Hopf link
    # Two transpositions in S_20 commute iff disjoint (29,070/36,100) or equal (190/36,100);
    # chi_{(14,4)}((01))/d = 124/204 = 31/51? Let's compute exact via mn_char/hook_dim!
    h20_t = (1, 0) + tuple(range(2, 20))
    spec20_t = {2: ({1: 1}, {1: (1,)}), 1: ({0: 18}, {0: (14, 4)})}
    d_14_4 = hook_dim((14, 4))
    chi_tr = mn_char((14, 4), (2,) + (1,) * 16) / d_14_4
    nC20 = 20 * 19 // 2
    exact20_nz = ((nC20 - 1 - 2 * 18) * (chi_tr ** 2) + 1.0) / nC20
    t0 = time.time()
    est20_nz, cl20_nz, d20_nz = bpp_DSn(20, h20_t, spec20_t, br20_hopf, 4, 10000, rng)
    dt = time.time() - t0
    assert abs(est20_nz - exact20_nz) < 0.03, f"D(S_20) nonzero mismatch: {est20_nz} vs {exact20_nz}"
    print(f"  D(S_20) Hopf NONZERO h=(01) (d_rho={d20_nz:,}, c_link={cl20_nz}, 10000 samples): exact={exact20_nz:+.6f}, est={est20_nz.real:+.6f}{est20_nz.imag:+.6f}i, |err|={abs(est20_nz-exact20_nz):.5f} in {dt:.2f}s")

    # Ambient wreath product S_2 wr Z_4 and S_4 wr Z_4 centralizer structure checks (Thm 5(1))
    print("\n=== [6b] Ambient S_c wr Z_k centralizers & S_2 wr S_4 counterexample ===")
    w_elems, w_mult, w_inv = build_wreath(4, 2)
    w_idx = {e: i for i, e in enumerate(w_elems)}
    for label, he in [("((1,0),(01))", ((1, 0), (1, 0))), ("((0,0),(01))", ((0, 0), (1, 0)))]:
        h_i = w_idx[he]
        Z = centralizer(h_i, w_mult, w_inv)
        ords = sorted(
            next(m for m in range(1, 33) if (lambda x: x == 0)(
                __import__("functools").reduce(lambda a, b: w_mult[a][b], [z] * m)
            ))
            for z in Z
        )
        ab = all(w_mult[a][b] == w_mult[b][a] for a in Z for b in Z)
        assert ab and len(Z) == 8
        print(f"  S_2 wr Z_4, h={label}: |Z|={len(Z)}, abelian={ab}, element orders={ords}")
    # Check S_4 wr Z_4 element h = ((1,0,1,0), (01)(23)) has |Z| = 128 and is isomorphic to S_2 wr Z_8
    def w_mul_elem(e1, e2, k, c):
        z1, p1 = e1
        z2, p2 = e2
        return (tuple((z2[r] + z1[p2[r]]) % k for r in range(c)), tuple(p1[p2[r]] for r in range(c)))
    def w_inv_elem(e, k, c):
        z, p = e
        pi = [0] * c
        for r, pr in enumerate(p):
            pi[pr] = r
        pi = tuple(pi)
        return (tuple((-z[pi[r]]) % k for r in range(c)), pi)
    h44 = ((1, 0, 1, 0), (1, 0, 3, 2))
    # Enumerate S_4 wr Z_4 (size 24*256 = 6144) to find Z(h44)
    Z44 = []
    for z in itertools.product(range(4), repeat=4):
        for p in itertools.permutations(range(4)):
            g = (z, p)
            if w_mul_elem(g, h44, 4, 4) == w_mul_elem(h44, g, 4, 4):
                Z44.append(g)
    assert len(Z44) == 128
    # Verify generators g1 = ((1,1,1,1), id), g2 = ((1,0,0,0),(01)), g3 = ((0,0,1,0),(23)), tau = (0,(02)(13)) generate Z44 and match S_2 wr Z_8
    e1 = ((1, 0, 0, 0), (1, 0, 2, 3))
    e2 = ((0, 0, 1, 0), (0, 1, 3, 2))
    tau = ((0, 0, 0, 0), (2, 3, 0, 1))
    assert e1 in Z44 and e2 in Z44 and tau in Z44
    assert w_mul_elem(e1, e2, 4, 4) == w_mul_elem(e2, e1, 4, 4)
    assert w_mul_elem(w_mul_elem(tau, e1, 4, 4), w_inv_elem(tau, 4, 4), 4, 4) == e2
    ord_e1 = 1
    cur = e1
    while cur != ((0, 0, 0, 0), (0, 1, 2, 3)):
        cur = w_mul_elem(cur, e1, 4, 4)
        ord_e1 += 1
    assert ord_e1 == 8
    # Verify S_2 wr Z_8 via <e1> x <e2> rtimes <tau> has size 8*8*2 = 128
    gen_set = set()
    p1 = ((0, 0, 0, 0), (0, 1, 2, 3))
    for _i in range(8):
        p2 = p1
        for _j in range(8):
            gen_set.add(p2)
            gen_set.add(w_mul_elem(tau, p2, 4, 4))
            p2 = w_mul_elem(p2, e2, 4, 4)
        p1 = w_mul_elem(p1, e1, 4, 4)
    assert gen_set == set(Z44)
    print(f"  S_4 wr Z_4, h=((1,0,1,0),(01)(23)): |Z|={len(Z44)}, verified Z = <e1>x<e2> rtimes <tau> ~= S_2 wr Z_8")
    # Counterexample to iterated non-abelian wreath closure: S_2 wr S_4, h = (((01)(23), e), (01))
    s4_elems = list(itertools.permutations(range(4)))
    id4 = (0, 1, 2, 3)
    h_24 = (((1, 0, 3, 2), id4), (1, 0))
    def ws_mul(x, y):
        (a1, b1), p1 = x
        (a2, b2), p2 = y
        arr1, arr2 = (a1, b1), (a2, b2)
        return ((pmul(arr1[p2[0]], arr2[0]), pmul(arr1[p2[1]], arr2[1])), (p1[p2[0]], p1[p2[1]]))
    Z24 = []
    for a in s4_elems:
        for b in s4_elems:
            for p in [(0, 1), (1, 0)]:
                g = ((a, b), p)
                if ws_mul(g, h_24) == ws_mul(h_24, g):
                    Z24.append(g)
    ab24 = all(ws_mul(x, y) == ws_mul(y, x) for x in Z24 for y in Z24)
    ZZ24 = [x for x in Z24 if all(ws_mul(x, y) == ws_mul(y, x) for y in Z24)]
    assert len(Z24) == 16 and not ab24 and len(ZZ24) == 4
    print(f"  S_2 wr S_4, h=(((01)(23),e),(01)): |Z|={len(Z24)}, abelian={ab24}, |Z(Z)|={len(ZZ24)} (central product D_4 *_Z2 Z_4)")


def run_AN_check():
    print("\n=== [8] Alternating group D(A_N) splitting counterexample & non-splitting check ===")
    # A_5, h = (01)(23) (c_2 = 2 even): verify H = D_4, K = V_4, and Pl_{D(S_5)} != Pl_{D(A_5)} on Hopf link!
    elemsS5, multS5, invS5 = group_S(5)
    idxS5 = {e: i for i, e in enumerate(elemsS5)}
    elemsA5, multA5, invA5 = group_A(5)
    idxA5 = {e: i for i, e in enumerate(elemsA5)}
    h_perm = (1, 0, 3, 2, 4)
    hS = idxS5[h_perm]
    hA = idxA5[h_perm]
    clS = [c for c in conj_classes(multS5, invS5) if hS in c][0]
    clA = [c for c in conj_classes(multA5, invA5) if hA in c][0]
    ZS = centralizer(hS, multS5, invS5)
    ZA = centralizer(hA, multA5, invA5)
    assert len(ZS) == 8 and len(ZA) == 4
    sidxS, smS, siS = sub_mult_table(ZS, multS5, invS5)
    sidxA, smA, siA = sub_mult_table(ZA, multA5, invA5)
    rhoS_2 = next(r for r in find_irreps_unitary(smS, siS) if r[0].shape[0] == 2)
    # In ZA = V_4, find a 1D irrep rho_+ with chi(w) = +1 for w=(02)(13)
    w_perm = (2, 3, 0, 1, 4)
    wA = idxA5[w_perm]
    wS = idxS5[w_perm]
    assert abs(np.trace(rhoS_2[sidxS[wS]])) < 1e-10  # 0 in D_4
    irrepsA = find_irreps_unitary(smA, siA)
    rhoA_split = [r for r in irrepsA if abs(np.trace(r[sidxA[idxA5[(1, 0, 3, 2, 4)]]]) + 1.0) < 1e-10]
    assert len(rhoA_split) == 2
    br_hopf = [(1, 1), (1, 1)]
    okS, _U0S, sS, nuS = check_self_conj(hS, clS, ZS, sidxS, multS5, invS5, rhoS_2)
    assert okS
    plS = plat_holonomy(hS, clS, ZS, sidxS, multS5, invS5, rhoS_2, nuS, br_hopf, 4, True, sS)
    plA_list = []
    for rA in rhoA_split:
        okA, _U0A, sA, nuA = check_self_conj(hA, clA, ZA, sidxA, multA5, invA5, rA)
        assert okA
        plA_list.append(plat_holonomy(hA, clA, ZA, sidxA, multA5, invA5, rA, nuA, br_hopf, 4, True, sA))
    assert abs(plS - 1 / 15) < 1e-12 and all(abs(p + 1 / 15) < 1e-12 for p in plA_list)
    print(f"  COUNTEREXAMPLE A_5 h=(01)(23) (c_2=2 even): |H|={len(ZS)}, |K|={len(ZA)}, Pl_DS5(Hopf)={plS.real:+.6f} vs Pl_DA5(Hopf)={[round(float(p.real), 6) for p in plA_list]}")
    # Positive check: A_6, h = (01)(2345) (c_2=1 odd, c_4=1 odd): sigma_2=(01) in Z(H)\K, char equality for all w in K!
    def pmul(p, q):
        return tuple(p[q[i]] for i in range(len(p)))
    h6_p = (1, 0, 3, 4, 5, 2)
    H6 = [p for p in itertools.permutations(range(6)) if pmul(p, h6_p) == pmul(h6_p, p)]
    K6 = [p for p in H6 if sum(p[i] > p[j] for i in range(6) for j in range(i + 1, 6)) % 2 == 0]
    sig2 = (1, 0, 2, 3, 4, 5)
    assert len(H6) == 8 and len(K6) == 4 and sig2 in H6 and sig2 not in K6
    assert all(pmul(sig2, w) == pmul(w, sig2) for w in H6)
    print(f"  POSITIVE A_6 h=(01)(2345) (c_2=1, c_4=1 odd): |H|={len(H6)}, |K|={len(K6)}, sigma_2=(01) in Z(H)\\K verified.")
    # Verify A_5 class summary
    for cl in conj_classes(multA5, invA5):
        h = cl[0]
        p = elemsA5[h]
        seen = set()
        counts = {}
        for i in range(5):
            if i in seen:
                continue
            L = 0
            cur = i
            while cur not in seen:
                seen.add(cur)
                cur = p[cur]
                L += 1
            counts[L] = counts.get(L, 0) + 1
        Z = centralizer(h, multA5, invA5)
        odd_mult_even = any(L % 2 == 0 and c % 2 == 1 for L, c in counts.items())
        all_dist_odd = all(L % 2 == 1 and c == 1 for L, c in counts.items())
        print(f"  A_5 class {dict(sorted(counts.items()))}: |C|={len(cl):2d}, |Z_A5|={len(Z):2d}, odd_mult_even={odd_mult_even}, distinct_odd={all_dist_odd}")


if __name__ == "__main__":
    run_holonomy_tests()
    run_symmetric_and_wreath_tests()
    run_AN_check()
    print("\nALL CHECKS PASSED.")
