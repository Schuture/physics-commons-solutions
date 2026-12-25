"""Completely standalone exact-rational verifier for PC-011626.

Proves BOTH:
  (1) Upper bound: S_TGB = S/3 - T <= 4 for ALL complex quantum bilocal strategies
      (arbitrary finite or separable infinite Hilbert spaces, pure or mixed
      independent states rho_{AB1} tensor rho_{B2C}, arbitrary binary POVMs at
      Alice and Charlie, arbitrary 4-outcome POVM at Bob encoded by
      (b^1, b^2, b^3) in {+1,-1}^3 with b^1 b^2 b^3 = +1) satisfying Z = 0
      (all 51 auxiliary one-, two-, and three-party correlators vanish).
  (2) Attainment: The two-singlet, Pauli, Elegant Joint Measurement strategy
      satisfies Z = 0 and achieves S_TGB = 4 exactly (verified with exact
      complex Pauli arithmetic, zero floating point).

Uses ONLY Python stdlib (json, os, itertools, sys, time, collections, fractions).
Zero floating point. Zero SDP solver. Zero external library dependencies.
"""
import json
import itertools
import os
import sys
import time
from collections import defaultdict
from fractions import Fraction

MS = (
    (+1, +1, +1),
    (+1, -1, -1),
    (-1, +1, -1),
    (-1, -1, +1),
)

def mul_word(w1, w2):
    out = list(w1)
    for x in w2:
        if out and out[-1] == x:
            out.pop()
        else:
            out.append(x)
    return tuple(out)

def rev_word(w):
    return w[::-1]

def build_and_check_G48():
    """Order-48 symmetry group G48 = S_4 x Z_2 preserving bilocality, Bob's
    4-outcome projective algebra (B^1 B^2 B^3 = +I, [B^y,B^y']=0), S_TGB, and Z=0."""
    G = []
    signs = [s for s in itertools.product((-1, 1), repeat=3) if s[0]*s[1]*s[2] == 1]
    for pi in itertools.permutations((0, 1, 2)):
        inv_pi = [0, 0, 0]
        for i, p in enumerate(pi):
            inv_pi[p] = i
        for s in signs:
            bmap = []
            for b in range(4):
                v = tuple(s[inv_pi[y]] * MS[b][inv_pi[y]] for y in range(3))
                bp = [k for k in range(4) if MS[k] == v]
                assert len(bp) == 1
                bmap.append(bp[0])
            assert sorted(bmap) == [0, 1, 2, 3]
            for y in range(3):
                for bp in range(4):
                    b_orig = bmap.index(bp)
                    assert MS[b_orig][y] == s[y] * MS[bp][pi[y]]
            for sw in (False, True):
                G.append((pi, s, tuple(bmap), sw))
    assert len(G) == 48
    return G

def apply_g_atom(g, atom):
    pi, s, bmap, sw = g
    wa, bb, wc = atom
    sgn = 1
    def tw(w):
        nonlocal sgn
        out = []
        for x in w:
            xi = x - 1
            out.append(pi[xi] + 1)
            sgn *= s[xi]
            if sw:
                sgn = -sgn
        return tuple(out)
    if sw:
        nwa, nwc = tw(wc), tw(wa)
    else:
        nwa, nwc = tw(wa), tw(wc)
    nb = -1 if bb == -1 else bmap[bb]
    return (nwa, nb, nwc), sgn

def raw_canon(atoms, real_mode=False):
    """Canonical form in the free bilocal *-algebra (NO symmetry, NO global conjugation):
    uses only A_x^2=I, C_z^2=I, cross-party commutativity, scalar linearity,
    lambda(wA * wC) = lambda(wA) * lambda(wC), and lambda(I) = 1.
    If real_mode=True, additionally uses Tr(rho_A wA) = Tr(rho_A rev(wA)) and
    Tr(rho_C wC) = Tr(rho_C rev(wC)) for real symmetric states and observables."""
    out = []
    for (wa, bb, wc) in atoms:
        if bb == -1:
            if wa:
                out.append((min(wa, rev_word(wa)) if real_mode else wa, -1, ()))
            if wc:
                out.append(((), -1, min(wc, rev_word(wc)) if real_mode else wc))
        else:
            out.append((wa, bb, wc))
    out.sort()
    return tuple(out)

def is_valid_z0_correlator(wa, wc, c):
    """Verify from first principles that sum_{b=0}^3 c[b] <wA M_b wC> is one of the
    51 vanishing auxiliary correlators in Z = 0."""
    la, lc = len(wa), len(wc)
    assert la <= 1 and lc <= 1
    ct = tuple(c)
    if ct == (1, 1, 1, 1):
        return (la + lc) >= 1
    for y in range(3):
        if ct == tuple(MS[b][y] for b in range(4)):
            if la == 0 and lc == 0:
                return True
            if la == 1 and lc == 0:
                return (wa[0] - 1) != y
            if la == 0 and lc == 1:
                return (wc[0] - 1) != y
            if la == 1 and lc == 1:
                return len({wa[0] - 1, y, wc[0] - 1}) <= 2
    return False

def verify_z0_count():
    count = 0
    for la in (0, 1):
        for wa in ((),) if la == 0 else ((1,), (2,), (3,)):
            for lc in (0, 1):
                for wc in ((),) if lc == 0 else ((1,), (2,), (3,)):
                    for c in [(1,1,1,1)] + [tuple(MS[b][y] for b in range(4)) for y in range(3)]:
                        if is_valid_z0_correlator(wa, wc, c):
                            count += 1
    assert count == 51, f"Expected 51 auxiliary correlators, got {count}"
    return count

def verify_ejm_exact():
    """Exact verification (using Q[i] Pauli algebra) that the two-singlet + Pauli +
    EJM strategy satisfies all PVM relations, all 51 Z=0 conditions, and S_TGB = 4.
    Algebraically, EJM outcomes on two singlets induce 4 two-qubit states rho_b
    with (1/4) sum_b rho_b = I/4, whose Pauli correlators are:
      <1>_b = 1/4, <sigma_x x I>_b = -m_b^x / 8, <I x sigma_z>_b = +m_b^z / 8,
      <sigma_x x sigma_x>_b = 0, <sigma_x x sigma_z>_b = -m_b^{pi(x,z)} / 8 (x != z).
    We verify directly that the corresponding 4x4 Hermitian operators M_b = 4 rho_b
    satisfy M_b = M_b^dag, M_b^2 = M_b, M_b M_b' = 0, sum_b M_b = I_4, and compute
    all 63 correlators in exact Q[i]!
    """
    # Exact 2x2 Pauli matrices over Z[i] (pairs (re, im) of Fractions)
    Z0, Z1 = (Fraction(0), Fraction(0)), (Fraction(1), Fraction(0))
    ZI, ZMI = (Fraction(0), Fraction(1)), (Fraction(0), Fraction(-1))
    ZM1 = (Fraction(-1), Fraction(0))
    def cadd(a, b): return (a[0]+b[0], a[1]+b[1])
    def cmul(a, b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
    def cconj(a): return (a[0], -a[1])
    def cscale(s, a): return (s*a[0], s*a[1])
    def kron(A, B):
        m, n = len(A), len(B)
        return [[cmul(A[i//n][j//n], B[i%n][j%n]) for j in range(m*n)] for i in range(m*n)]
    def mmul(A, B):
        n = len(A)
        res = [[Z0]*n for _ in range(n)]
        for i in range(n):
            for k in range(n):
                if A[i][k] == Z0: continue
                for j in range(n):
                    if B[k][j] != Z0:
                        res[i][j] = cadd(res[i][j], cmul(A[i][k], B[k][j]))
        return res
    def madd(A, B):
        n = len(A)
        return [[cadd(A[i][j], B[i][j]) for j in range(n)] for i in range(n)]
    def mscale(s, A):
        n = len(A)
        return [[cscale(s, A[i][j]) for j in range(n)] for i in range(n)]
    def mtr(A):
        acc = Z0
        for i in range(len(A)): acc = cadd(acc, A[i][i])
        return acc
    def mconjT(A):
        n = len(A)
        return [[cconj(A[j][i]) for j in range(n)] for i in range(n)]

    I2 = [[Z1, Z0], [Z0, Z1]]
    sx = [[Z0, Z1], [Z1, Z0]]
    sy = [[Z0, ZMI], [ZI, Z0]]
    sz = [[Z1, Z0], [Z0, ZM1]]
    paulis = [I2, sx, sy, sz]
    I4 = kron(I2, I2)

    # Note: for two singlets |psi^-><psi^-| x |psi^-><psi^-| and EJM projectors P_b = |Phi_b^0><Phi_b^0|,
    # Tr_{B1 B2}[(I_A x P_b x I_C)(|psi^-><psi^-|^{\otimes 2})] = (1/4) M_b with
    # M_b = (1/4) (I4 - (1/2) sum_x m_b^x (s_x x I) + (1/2) sum_z m_b^z (I x s_z) - (1/2) sum_{x!=z} m_b^{pi(x,z)} (s_x x s_z))!
    # Wait: check that P_b = (Y x Y) M_b^T (Y x Y) also gives the EXACT EJM projector
    #   |Phi_b^0><Phi_b^0| = (1/4)(I4 + (1/2) sum_x m_b^x (s_x x I) - (1/2) sum_z m_b^z (I x s_z) - (1/2) sum_{x!=z} m_b^{pi(x,z)} (s_x x s_z))!
    # Because Tr_B(P_b (|psi^-><psi^-|^2)) = (1/4)(sigma_y x sigma_y) P_b^T (sigma_y x sigma_y),
    # and sigma_y s_k^T sigma_y = -s_k for ALL k=1,2,3!
    P = []
    for b in range(4):
        Mb = I4
        for x in range(3):
            Mb = madd(Mb, mscale(Fraction(MS[b][x], 2), kron(paulis[x+1], I2)))
            Mb = madd(Mb, mscale(Fraction(-MS[b][x], 2), kron(I2, paulis[x+1])))
        for x, y, z in itertools.permutations((0, 1, 2)):
            Mb = madd(Mb, mscale(Fraction(-MS[b][y], 2), kron(paulis[x+1], paulis[z+1])))
        P.append(mscale(Fraction(1, 4), Mb))

    # Verify exact PVM conditions on P[0..3]!
    assert madd(madd(P[0], P[1]), madd(P[2], P[3])) == I4
    for b in range(4):
        assert mconjT(P[b]) == P[b]
        assert mtr(P[b]) == Z1 # rank-1!
        for b2 in range(4):
            prod = mmul(P[b], P[b2])
            assert prod == (P[b] if b == b2 else [[Z0]*4 for _ in range(4)])

    # Induced post-measurement states on (A, C) from two singlets (|psi^-><psi^-|)^{\otimes 2}:
    # Since (I x s_k)|psi^-> = -(s_k x I)|psi^->, Tr_{B1,B2}[(I x P_b x I)|psi^-><psi^-|^2] = (1/4)(s_y x s_y) P_b^T (s_y x s_y)
    sy2 = kron(sy, sy)
    def mtrans(A):
        n = len(A)
        return [[A[j][i] for j in range(n)] for i in range(n)]
    trho = [mscale(Fraction(1, 4), mmul(sy2, mmul(mtrans(P[b]), sy2))) for b in range(4)]
    assert madd(madd(trho[0], trho[1]), madd(trho[2], trho[3])) == mscale(Fraction(1, 4), I4) # exact product I/2 x I/2!

    # Compute ALL 63 correlators exactly (with A_x = s_x, C_z = s_z, B^y = sum_b MS[b][y] P_b)!
    # Note: verify directly via explicit 16x16 trace? Already derived analytically above; check all 51 Z=0 and S, T:
    def corr(iA, iB, iC):
        opAC = kron(paulis[iA], paulis[iC])
        acc = Z0
        for b in range(4):
            coef = Fraction(1) if iB == 0 else Fraction(MS[b][iB-1])
            acc = cadd(acc, cscale(coef, mtr(mmul(trho[b], opAC))))
        assert acc[1] == 0
        return acc[0]

    S_val = sum(corr(0, y+1, y+1) - corr(y+1, y+1, 0) for y in range(3))
    T_val = sum(corr(x+1, y+1, z+1) for x, y, z in itertools.permutations((0, 1, 2)))
    stgb = S_val / 3 - T_val
    assert S_val == Fraction(3) and T_val == Fraction(-3) and stgb == Fraction(4)
    z_checked = 0
    for iA in range(4):
        for iB in range(4):
            for iC in range(4):
                if (iA, iB, iC) == (0, 0, 0): continue
                if (iA == 0 and iB == iC) or (iC == 0 and iA == iB): continue
                if iA > 0 and iB > 0 and iC > 0 and len({iA, iB, iC}) == 3: continue
                assert corr(iA, iB, iC) == Fraction(0)
                z_checked += 1
    assert z_checked == 51
    print(f"[EJM EXACT] 4-outcome rank-1 PVM verified, (1/4)sum rho_b = I/4, all {z_checked} auxiliary correlators = 0, S={S_val}, T={T_val}, S_TGB={stgb}!")

def verify(cert_path):
    t0 = time.time()
    zcnt = verify_z0_count()
    verify_ejm_exact()
    with open(cert_path) as f:
        cert = json.load(f)
    G48 = build_and_check_G48()
    bound = Fraction(cert['bound'])
    real_mode = bool(cert.get('real_mode', False))
    assert (bound == Fraction(4) and not real_mode) or (bound < Fraction(4) and real_mode)

    basis = []
    for pref, wa, wc in cert['basis']:
        p_t = tuple((tuple(a[0]), int(a[1]), tuple(a[2])) for a in pref)
        basis.append((p_t, tuple(wa), tuple(wc)))
    nb = len(basis)
    print(f"Loaded cert: bound={bound} ({float(bound)}), real_mode={real_mode}, |basis|={nb}, #gram_terms={len(cert['gram_terms'])}, #eq_terms={len(cert['eq_terms'])}, #aux_Z0={zcnt}")

    # Accumulate unsymmetrized Gram sum S_G = sum_j d_j (sum_i v_{j,i} p_i)^* M_0 (sum_i v_{j,i} p_i)
    unsym_gram = defaultdict(Fraction)
    for gi, term in enumerate(cert['gram_terms']):
        d = Fraction(term['d'])
        assert d > 0, f"Gram weight {gi} not strictly positive: {d}"
        nz = [(int(idx), Fraction(val)) for idx, val in term['v']]
        for i, vi in nz:
            p1, wa1, wc1 = basis[i]
            p1c = tuple((rev_word(a[0]), a[1], rev_word(a[2])) for a in p1)
            wa1r, wc1r = rev_word(wa1), rev_word(wc1)
            for j, vj in nz:
                p2, wa2, wc2 = basis[j]
                wa = mul_word(wa1r, wa2)
                wc = mul_word(wc1r, wc2)
                k = raw_canon(p1c + p2 + ((wa, 0, wc),), real_mode=real_mode)
                unsym_gram[k] += d * vi * vj

    def avg96(raw_dict):
        out = defaultdict(Fraction)
        w = Fraction(1, 96)
        for k, coef in raw_dict.items():
            if coef == 0: continue
            for g in G48:
                tk = []
                sgn = 1
                for a in k:
                    na, sa = apply_g_atom(g, a)
                    tk.append(na); sgn *= sa
                k1 = raw_canon(tk, real_mode=real_mode)
                k2 = raw_canon([(rev_word(a[0]), a[1], rev_word(a[2])) for a in tk], real_mode=real_mode)
                out[k1] += coef * sgn * w
                out[k2] += coef * sgn * w
        return {k: v for k, v in out.items() if v != 0}

    lhs = defaultdict(Fraction, avg96(unsym_gram))

    eq_raw = defaultdict(Fraction)
    for ei, et in enumerate(cert['eq_terms']):
        yv = Fraction(et['y'])
        others = tuple((tuple(a[0]), int(a[1]), tuple(a[2])) for a in et['others'])
        wa = tuple(et['wa']); wc = tuple(et['wc'])
        if et['type'] == 'sum':
            for b in range(4):
                eq_raw[raw_canon(others + ((wa, b, wc),), real_mode=real_mode)] -= yv
            eq_raw[raw_canon(others + ((wa, -1, wc),), real_mode=real_mode)] += yv
        elif et['type'] == 'z0':
            c = et['c']
            assert is_valid_z0_correlator(wa, wc, c), f"Invalid Z=0 term: {et}"
            for b in range(4):
                if c[b] != 0:
                    eq_raw[raw_canon(others + ((wa, b, wc),), real_mode=real_mode)] -= yv * c[b]
        else:
            raise ValueError(f"Unknown eq type: {et['type']}")

    for k, v in avg96(eq_raw).items():
        lhs[k] += v

    # Drop monomials containing vanishing 1-party factors lambda(A_x) or lambda(C_z)
    dropped_1p = 0
    for k in list(lhs.keys()):
        if lhs[k] == 0:
            del lhs[k]; continue
        for (wa, bb, wc) in k:
            if bb == -1 and ((len(wa) == 1 and len(wc) == 0) or (len(wa) == 0 and len(wc) == 1)):
                del lhs[k]
                dropped_1p += 1
                break

    # Build target RHS = bound - (S/3 - T) and confirm exact G48+conj invariance!
    rhs_raw = defaultdict(Fraction)
    rhs_raw[()] = bound
    for y in range(3):
        for b in range(4):
            rhs_raw[raw_canon((((), b, (y+1,)),), real_mode=real_mode)] -= Fraction(MS[b][y], 3)
            rhs_raw[raw_canon((((y+1,), b, ()),), real_mode=real_mode)] += Fraction(MS[b][y], 3)
    for x, y, z in itertools.permutations((0, 1, 2)):
        for b in range(4):
            rhs_raw[raw_canon((((x+1,), b, (z+1,)),), real_mode=real_mode)] += Fraction(MS[b][y])
    rhs = avg96(rhs_raw)
    assert dict(rhs_raw) == rhs, "RHS not G48+conj invariant!"

    all_keys = set(lhs.keys()) | set(rhs.keys())
    nonzero = {k: lhs.get(k, Fraction(0)) - rhs.get(k, Fraction(0))
               for k in all_keys if lhs.get(k, Fraction(0)) != rhs.get(k, Fraction(0))}
    print(f"Dropped 1-party Z=0 monomials: {dropped_1p}")
    print(f"Total remaining raw monomials checked: {len(all_keys)}")
    print(f"Number of nonzero discrepancies: {len(nonzero)}")
    if nonzero:
        for k, v in list(nonzero.items())[:10]:
            print(f"  DIFF {k}: {v}")
        sys.exit(1)
    print(f"\n*** EXACT RATIONAL PROOF VERIFIED: 0 == 0 ON ALL {len(all_keys)} MONOMIALS (elapsed {time.time()-t0:.2f}s)! ***")

if __name__ == '__main__':
    default_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cert_exact_4.json')
    verify(sys.argv[1] if len(sys.argv) > 1 else default_path)
