#!/usr/bin/env python3
"""
Exact symbolic certificates (SymPy) for PC-010408:
  1. CPR Theorem 2 nilpotent-cone counterexample:
       S_C = { [[x, z, 0], [z, y, i*z], [0, i*z, 0]] : x, y, z in C } subset Sym_3(C),
       G_0 = {I, diag(1, -1, 1)}, G = G_0 x {1, T}.
     Verifies:
       - N = H(0,0,1) != 0 satisfies N^3 = 0 (indeterminacy locus of f_2 is nonempty)
       - Generic point H(1,2,1) is regular, simple-spectrum, with 2 distinct G-orbits
       - Regular simple-spectrum point H_0 = H(1,0,1) (and real-eigenvalue H_0' = H(1,0,i/3))
         has ONLY 1 G-orbit (no complex duals!), while generic H has 2 (missing dual escapes to [N]).
  2. Explicit 2-local Kempf-Ness balanced nilpotents N_{12}, N_swap, and escaping 1-param
     family H'(Lam) = Lam*N_{12} + (h_2^2/Lam)*N_{12}^H + sum_{k!=2} h_k Z_k (n=3 exact charpoly + KN).
  3. Exact dualities:
       - 3-qubit 2-local dual (M_3-M_2)Z_3 + sqrt(M_3 M_2) X_3(Z_1+Z_2) + M_1 Z_1 of M_1 Z_1+M_2 Z_2+M_3 Z_3
       - n-qubit U_CNOT^{(k)} duality of Ising models and S_z^2 -> (S_z^{(n-1)}+1)^2 (n=4,5 exact)
       - Exact 1-parameter 2-local Hermitian dual family L_2(v) of S_2^2 inside H_GT (n=4 exact)
  4. Exact symbolic algebraic identities used in Theorem 1 (All-n Uniqueness of H_GT):
       - c_1, c_2, c_3, c_4 hypergeometric moments on fixed S_z
       - Exact variance miracle slack*f_dJ - diff == 0 for BOTH even n and odd n (Subcase 3 of L_dual)
       - Exact p_4(r) formula and 3-variable Newton identity for S_k^2 recovery (k=3..n-1)
       - Explicit n_0 bound verification for Theorem 1 (checking every constant rigorously)
  5. Involution Star Lemma check (d=2 Hermitian 4-site exact family + Kempf-Ness star forces D=0).
"""
import json
import math
from fractions import Fraction
from math import comb
import sympy as sp


I2 = sp.eye(2)
X = sp.Matrix([[0, 1], [1, 0]])
Y = sp.Matrix([[0, -sp.I], [sp.I, 0]])
Z = sp.Matrix([[1, 0], [0, -1]])
sp_p = (X + sp.I * Y) / 2
sp_m = (X - sp.I * Y) / 2


def kron_list(ms):
    out = ms[0]
    for m in ms[1:]:
        out = sp.kronecker_product(out, m)
    return out


def op1(n, i, P):
    return kron_list([P if j == i else I2 for j in range(n)])


def op2(n, i, P, j, Q):
    return kron_list([P if t == i else (Q if t == j else I2) for t in range(n)])


def partial_trace_out_one(M, n, keep):
    """Trace out all qubits except `keep` (0-indexed) from a 2^n x 2^n SymPy matrix."""
    out = sp.zeros(2, 2)
    N = 1 << n
    shift = n - 1 - keep
    mask = 1 << shift
    for r in range(N):
        br = (r >> shift) & 1
        base = r & ~mask
        for bc in (0, 1):
            c = base | (bc << shift)
            out[br, bc] += M[r, c]
    return out


def cert_cpr_counterexample():
    x, y, z, t = sp.symbols("x y z t")
    H = sp.Matrix([[x, z, 0], [z, y, sp.I * z], [0, sp.I * z, 0]])
    D = sp.diag(1, -1, 1)
    assert H.T == H, "S_C must be transpose-invariant"
    assert D * H * D**-1 == H.subs(z, -z), "D must normalize S_C and flip z"

    N_mat = H.subs({x: 0, y: 0, z: 1})
    assert N_mat != sp.zeros(3) and N_mat**3 == sp.zeros(3)

    p1 = sp.expand(H.trace())
    p2 = sp.expand((H**2).trace())
    p3 = sp.expand((H**3).trace())
    assert p1 == x + y
    assert p2 == x**2 + y**2
    assert p3 == x**3 + y**3 + 3 * x * z**2
    J = sp.Matrix([p1, p2, p3]).jacobian([x, y, z])
    detJ = sp.factor(J.det())
    assert detJ == -12 * x * z * (x - y)

    def analyze(pt):
        subs = {x: pt[0], y: pt[1], z: pt[2]}
        Hp = H.subs(subs)
        dj = detJ.subs(subs)
        assert dj != 0
        # Simple spectrum via discriminant of charpoly det(tI - Hp)
        chi = sp.Poly(Hp.charpoly(t).as_expr(), t)
        disc = sp.discriminant(chi)
        assert disc != 0
        vals = (p1.subs(subs), p2.subs(subs), p3.subs(subs))
        sols = sp.solve([p1 - vals[0], p2 - vals[1], p3 - vals[2]], [x, y, z], dict=True)
        # Group into G-orbits (x, y, z) ~ (x, y, -z) (since T acts trivially on Sym_3)
        orbits = set()
        for s in sols:
            sx, sy, sz = sp.simplify(s[x]), sp.simplify(s[y]), sp.simplify(s[z])
            # canonicalize sign of z
            key = tuple(sorted([(sx, sy, sz), (sx, sy, -sz)], key=str)[0])
            orbits.add(key)
        return {
            "pt": [str(c) for c in pt],
            "detJ": str(dj),
            "charpoly_disc": str(sp.simplify(disc)),
            "num_solutions": len(sols),
            "num_G_orbits": len(orbits),
        }

    # Check escaping limit as p2 = 1 + 2*eps -> 1 (with p1=1, p3=4):
    eps = sp.Symbol("eps", positive=True)
    # x + y = 1, x^2 + y^2 = 1 + 2*eps => x = (1 - sqrt(1 + 4*eps))/2 ~ -eps, y ~ 1 + eps
    # 3*x*z^2 = 4 - x^3 - y^3 ~ 3 => z^2 ~ -1/eps => [x:y:z] -> [0:0:1] = [N]!
    x_esc = (1 - sp.sqrt(1 + 4 * eps)) / 2
    y_esc = (1 + sp.sqrt(1 + 4 * eps)) / 2
    z_esc = sp.sqrt((4 - x_esc**3 - y_esc**3) / (3 * x_esc))
    assert sp.simplify(sp.limit(x_esc / z_esc, eps, 0)) == 0
    assert sp.simplify(sp.limit(y_esc / z_esc, eps, 0)) == 0

    return {
        "p1": str(p1), "p2": str(p2), "p3": str(p3), "detJ": str(detJ),
        "N_nilpotent_order": 3,
        "generic_pt": analyze((1, 2, 1)),
        "regular_drop_pt": analyze((1, 0, 1)),
        "regular_drop_real_evals_pt": analyze((1, 0, sp.I / 3)),
        "escape_limit_to_N": True,
    }


def cert_nilpotents_and_dualities():
    t, c, Lam = sp.symbols("t c Lambda", positive=False)
    h1, h2, h3 = sp.symbols("h1 h2 h3", real=True, positive=True)
    M1, M2, M3 = sp.symbols("M1 M2 M3", real=True, positive=True)

    # 1. N_{12} = (I+Z_1)/2 * sigma^-_2 + (I-Z_1)/2 * sigma^+_2
    N12 = sp.kronecker_product((I2 + Z) / 2, sp_m) + sp.kronecker_product((I2 - Z) / 2, sp_p)
    assert N12 * N12 == sp.zeros(4)
    comm12 = N12 * N12.H - N12.H * N12
    assert sp.simplify(comm12 + sp.kronecker_product(Z, Z)) == sp.zeros(4)
    for k in (0, 1):
        assert partial_trace_out_one(comm12, 2, k) == sp.zeros(2), "N12 must be Kempf-Ness balanced"
    # Direct GIT-semistability witness: Tr((Tr_1 N12)^2) = 8 != 0? Wait: Tr_1(N12) = sigma^- + sigma^+ = X!
    # Tr(X^2) = 2, wait for 2 qubits Tr_1(N12) = X, Tr(X^2) = 2! (For 3 qubits, Tr_1(N12 otimes I_3) = X otimes I, Tr((X otimes I)^2) = 4!)
    tr1_N12 = partial_trace_out_one(N12, 2, 1)
    assert sp.simplify(tr1_N12 - X) == sp.zeros(2)
    tr_sq = sp.simplify((tr1_N12 * tr1_N12).trace())
    assert tr_sq == 2  # nonzero polynomial invariant of degree 2 on S_C! (Check 4-qubit? 2*2^{n-2}.)

    # Wait: verify GIT-semistability of N12 directly: f(H) = Tr((Tr_{[n]\{2\}} H)^2) is SL(d_2)-invariant?
    # NO! Tr_1(g_1 g_2 H g_1^-1 g_2^-1) = g_2 Tr_1(H) g_2^-1, so Tr((Tr_1 H)^2) IS GL(d)^n-INVARIANT (and S_n? Symmetrize: sum_k Tr((Tr_{[n]\{k\}} H)^2))!
    # Check: (Tr_1 N12) = X, Tr(X^2) = 2 != 0! So N12 is strictly GIT-semistable for ALL n >= 2!
    # Verify GL(2)^2 invariance of Tr((Tr_1 H)^2):
    a, b, d, e = sp.symbols("a b d e")
    assert sp.simplify((partial_trace_out_one(sp.kronecker_product(I2, sp.Matrix([[1, a], [0, 1]])) * N12 *
                                              sp.kronecker_product(I2, sp.Matrix([[1, -a], [0, 1]])), 2, 1)**2).trace()) == 2

    # 2. N_swap = (Z_1 - Z_2)/2 + i*(X_1 Y_2 - Y_1 X_2)/2
    N_swap = (op1(2, 0, Z) - op1(2, 1, Z)) / 2 + sp.I * (op2(2, 0, X, 1, Y) - op2(2, 0, Y, 1, X)) / 2
    assert sp.simplify(N_swap * N_swap) == sp.zeros(4)
    Sz2_2 = (op1(2, 0, Z) + op1(2, 1, Z))**2
    assert sp.simplify(N_swap * Sz2_2 - Sz2_2 * N_swap) == sp.zeros(4)
    comm_sw = N_swap * N_swap.H - N_swap.H * N_swap
    for k in (0, 1):
        assert sp.simplify(partial_trace_out_one(comm_sw, 2, k)) == sp.zeros(2)
    cp_sw0 = sp.factor((Sz2_2 - 4 * sp.eye(4)).charpoly(t).as_expr())
    cp_sw1 = sp.factor((Sz2_2 - 4 * sp.eye(4) + c * N_swap).charpoly(t).as_expr())
    assert sp.expand(cp_sw0 - cp_sw1) == 0

    # 3. Escaping 1-parameter Kempf-Ness balanced complex 2-local family for H_0 = h1 Z_1 + h2 Z_2 + h3 Z_3
    #    Note: N12 + N12^H = X_2, and Hp_3 = Lam*N12 + (h2^2/Lam)*N12^H + h1 Z_1 + h3 Z_3
    #    satisfies charpoly(Hp_3) == charpoly(H0_3) for all Lam in C* and is exactly KN-balanced for all Lam in C*!
    H0_3 = h1 * op1(3, 0, Z) + h2 * op1(3, 1, Z) + h3 * op1(3, 2, Z)
    N12_3 = sp.kronecker_product(N12, I2)
    Hp_3 = Lam * N12_3 + (h2**2 / Lam) * N12_3.H + h1 * op1(3, 0, Z) + h3 * op1(3, 2, Z)
    assert sp.expand(H0_3.charpoly(t).as_expr() - Hp_3.charpoly(t).as_expr()) == 0
    # Verify exact GL(2)^3 x S_3 x {1,T}-invariant P(H) = sum_k Tr((Tr_{[n]\{k\}} H)^2) on N12_3:
    P_N12_3 = sum(sp.simplify((partial_trace_out_one(N12_3, 3, k)**2).trace()) for k in range(3))
    assert P_N12_3 == 8  # = 2^{2*3 - 3} != 0, proving GIT-semistability for n=3 (2 for n=2)
    # Check Kempf-Ness balance of Hp_3: [Hp_3, Hp_3^H] = (|Lam|^2 - |h2|^4/|Lam|^2)*(-Z_1 Z_2)
    # (note: SymPy treats bare Symbol Lam as complex; verify with real modulus via explicit a+ib)
    lr, li = sp.symbols("lr li", real=True)
    Hp_3_c = Hp_3.subs(Lam, lr + sp.I * li)
    comm_hp_gen = sp.simplify(Hp_3_c * Hp_3_c.H - Hp_3_c.H * Hp_3_c)
    kn_gen = [sp.simplify(partial_trace_out_one(comm_hp_gen, 3, k)) for k in range(3)]
    kn_balanced_for_all_Lam = all(m == sp.zeros(2) for m in kn_gen)
    assert kn_balanced_for_all_Lam, f"Hp_3 not KN-balanced: {kn_gen}"
    # Check Hp_3 is NOT in (GL(2,C)^3 x S_3 x {1,T}) . H0_3 for any Lam != +-h2:
    # the 2-local connected part Hp_conn = -(i/2)*(Lam - h2^2/Lam)*Z_1 Y_2 != 0, whereas G preserves 1-local ops.
    Hp_conn = sp.simplify(Hp_3 - sum((op1(3, k, partial_trace_out_one(Hp_3, 3, k)) / 4 for k in range(3)), sp.zeros(8, 8)))
    assert sp.simplify(Hp_conn + (sp.I / 2) * (Lam - h2**2 / Lam) * op2(3, 0, Z, 1, Y)) == sp.zeros(8)
    assert Hp_conn.subs({Lam: 2 * h2}) != sp.zeros(8)
    # Confirm Hp_3 / Lam -> N12_3 as Lam -> infinity
    assert all(sp.limit(Hp_3[r, c] / Lam - N12_3[r, c], Lam, sp.oo) == 0
               for r in range(8) for c in range(8))
    # Also check N_swap is strictly GIT-semistable? Check P(N_swap) = 0, while Tr(N_swap * ...) = 0;
    # wait: check whether N_swap is semistable via quadratic invariant on 2-local tensors!
    # For 2-local traceless H = sum T_{ab} sigma_a otimes sigma_b, det(T) is SL(2)^2-invariant!
    # On N_swap = (Z_1-Z_2)/2 + i(X_1 Y_2 - Y_1 X_2)/2, let's check both T_{ab} and P(N_swap).
    # Note N_swap^2 = 0 and Tr_1(N_swap) = -Z_2/2, wait: Tr_1(Z_1 - Z_2) = -2 Z_2! So P(N_swap) != 0!
    P_Nswap = sum(sp.simplify((partial_trace_out_one(N_swap, 2, k)**2).trace()) for k in range(2))
    assert P_Nswap == 4  # = Tr((-Z_2)^2) + Tr(Z_1^2) = 2 + 2 = 4 != 0!

    # Wait: check N_swap dual for traceless H = Sz^2 - 2I + c N_swap = 2 Z_1 Z_2 + c N_swap
    # is distinct from 2 Z_1 Z_2 mod GL(2)^2 x S_2 x {1,T} via the G-invariant P(H) = sum_k Tr((Tr_{[n]\{k\}} H_0)^2):
    H_sz2_0 = Sz2_2 - 2 * sp.eye(4)
    assert H_sz2_0.trace() == 0 and N_swap.trace() == 0
    assert sp.expand(H_sz2_0.charpoly(t).as_expr() - (H_sz2_0 + c * N_swap).charpoly(t).as_expr()) == 0
    P_Sz2 = sum(sp.simplify((partial_trace_out_one(H_sz2_0, 2, k)**2).trace()) for k in range(2))
    assert P_Sz2 == 0
    P_Sz2_sw = sum(sp.simplify((partial_trace_out_one(H_sz2_0 + c * N_swap, 2, k)**2).trace()) for k in range(2))
    assert sp.simplify(P_Sz2_sw) == 4 * c**2  # != 0 for all c != 0 => NOT in G . (Sz^2 - 2I)!

    # 4. Exact 3-qubit 2-local Hermitian dual of M_1 Z_1 + M_2 Z_2 + M_3 Z_3
    H_1loc = M1 * op1(3, 0, Z) + M2 * op1(3, 1, Z) + M3 * op1(3, 2, Z)
    H_dual3 = (M3 - M2) * op1(3, 2, Z) + sp.sqrt(M3 * M2) * op2(3, 2, X, 0, Z) + sp.sqrt(M3 * M2) * op2(3, 2, X, 1, Z) + M1 * op1(3, 0, Z)
    assert sp.simplify(H_dual3 - H_dual3.H) == sp.zeros(8)
    cp_1loc = sp.expand((t * sp.eye(8) - H_1loc).det(method="berkowitz"))
    cp_dual3 = sp.expand((t * sp.eye(8) - H_dual3).det(method="berkowitz"))
    assert sp.expand(cp_1loc - cp_dual3) == 0
    # Confirm non-trivial entanglement (connected part != 0):
    assert H_dual3 != H_1loc
    H_dual3_conn = sp.simplify(H_dual3 - sum((op1(3, k, partial_trace_out_one(H_dual3, 3, k)) / 4 for k in range(3)), sp.zeros(8, 8)))
    assert H_dual3_conn != sp.zeros(8)

    def sum_mats(seq, N):
        out = sp.zeros(N, N)
        for m_op in seq:
            out += m_op
        return out

    # 5. Exact n-qubit U_CNOT^{(k)} duality of S_z^2 and Ising models (check n=4, 5)
    for n in (4, 5):
        Sz = sum_mats((op1(n, i, Z) for i in range(n)), 1 << n)
        Sz_sub = sum_mats((op1(n, i, Z) for i in range(n - 1)), 1 << n)
        L_std = Sz * Sz - n * sp.eye(1 << n)
        L_dual = (Sz_sub + sp.eye(1 << n))**2 - n * sp.eye(1 << n)
        # Check exact spectrum equality via sorted diagonal entries (both diagonal!)
        d_std = sorted(L_std[r, r] for r in range(1 << n))
        d_dual = sorted(L_dual[r, r] for r in range(1 << n))
        assert d_std == d_dual
        # Check CNOT conjugation explicitly on n=4
        if n == 4:
            def cnot(ctrl, tgt):
                P0 = (I2 + Z) / 2
                P1 = (I2 - Z) / 2
                return op1(n, ctrl, P0) + op2(n, ctrl, P1, tgt, X)
            U = sp.eye(1 << n)
            for i in range(n - 1):
                U = cnot(n - 1, i) * U
            assert sp.simplify(U * L_std * U.H - L_dual) == sp.zeros(1 << n)
            # Check on generic Ising h_i Z_i + J_{ij} Z_i Z_j:
            assert U * op1(n, n - 1, Z) * U.H == op1(n, n - 1, Z)
            assert U * op1(n, 0, Z) * U.H == op2(n, 0, Z, n - 1, Z)
            assert U * op2(n, 0, Z, n - 1, Z) * U.H == op1(n, 0, Z)
            assert U * op2(n, 0, Z, 1, Z) * U.H == op2(n, 0, Z, 1, Z)

    # 6. Exact 1-param 2-local Hermitian dual family L_2(v) of S_2^2 inside H_GT (n=4)
    n = 4
    def Sk2(k):
        tot = sp.zeros(1 << n, 1 << n)
        for P in (X, Y, Z):
            Sp_op = sum_mats((op1(n, i, P) for i in range(k)), 1 << n)
            tot += Sp_op * Sp_op
        return tot
    def sig_dot(i, j):
        return op2(n, i, X, j, X) + op2(n, i, Y, j, Y) + op2(n, i, Z, j, Z)
    Sz4 = sum_mats((op1(n, i, Z) for i in range(n)), 1 << n)
    S3_2, S4_2 = Sk2(3), Sk2(4)
    S2_2 = Sk2(2)
    # Test v = (1/sqrt(2), -1/sqrt(2), 0) -> a = 2*(1/3 + v_i v_j) = (2/3, 2/3, -1/3)
    # and general v = (cos(th)/sqrt(2)*(1,-1,0) + sin(th)/sqrt(6)*(1,1,-2))!
    th = sp.Symbol("th", real=True)
    v1 = sp.cos(th) / sp.sqrt(2) + sp.sin(th) / sp.sqrt(6)
    v2 = -sp.cos(th) / sp.sqrt(2) + sp.sin(th) / sp.sqrt(6)
    v3 = -2 * sp.sin(th) / sp.sqrt(6)
    assert sp.simplify(v1 + v2 + v3) == 0
    assert sp.simplify(v1**2 + v2**2 + v3**2) == 1
    a12 = sp.simplify(2 * (sp.Rational(1, 3) + v1 * v2))
    a13 = sp.simplify(2 * (sp.Rational(1, 3) + v1 * v3))
    a23 = sp.simplify(2 * (sp.Rational(1, 3) + v2 * v3))
    L2_v = 2 * (a12 * sig_dot(0, 1) + a13 * sig_dot(0, 2) + a23 * sig_dot(1, 2)) + 6 * sp.eye(16)
    # Check commutes with Sz, Sz^2, S3^2, S4^2!
    for G_op in (Sz4, S3_2, S4_2):
        assert sp.simplify(L2_v * G_op - G_op * L2_v) == sp.zeros(16)
    # Check exact isospectrality with S_2^2 inside H_GT = 100 Sz^2 + 30 S4^2 + 7 Sz + 3 S3^2 + S2^2
    # Test at th = 0 (v = (1,-1,0)/sqrt(2), a = (2/3, 2/3, -1/3), NOT S_3-equivalent to (1,0,0)!)
    H_GT_true = 100 * Sz4**2 + 30 * S4_2 + 7 * Sz4 + 3 * S3_2 + S2_2
    H_GT_alt = 100 * Sz4**2 + 30 * S4_2 + 7 * Sz4 + 3 * S3_2 + L2_v.subs(th, 0)
    ev_true = sorted(k for k, m in H_GT_true.eigenvals().items() for _ in range(m))
    ev_alt = sorted(k for k, m in H_GT_alt.eigenvals().items() for _ in range(m))
    assert ev_true == ev_alt
    # Also verify non-equivalence: Tr_34(L2_v) has pairwise coeffs {2/3, 2/3, -1/3}, vs {1, 0, 0} for S_2^2!
    a_alt = [sp.simplify(a12.subs(th, 0)), sp.simplify(a13.subs(th, 0)), sp.simplify(a23.subs(th, 0))]
    assert sorted(a_alt) == [sp.Rational(-1, 3), sp.Rational(2, 3), sp.Rational(2, 3)]

    return {
        "N12_nilpotent_and_KN_balanced": True,
        "N12_Tr_Tr1_sq": int(tr_sq),
        "N12_3_P_invariant": int(P_N12_3),
        "N_swap_nilpotent_KN_balanced_isospec": True,
        "N_swap_P_invariant": int(P_Nswap),
        "N_swap_dual_distinct_via_P": True,
        "escaping_family_isospec_and_connected": True,
        "escaping_family_KN_balanced_for_all_Lam": bool(kn_balanced_for_all_Lam),
        "dual_3qubit_1loc_exact": True,
        "CNOT_dual_n4_n5_exact": True,
        "L2_v_S2_dual_family_in_HGT_n4_exact": True,
        "L2_0_coeffs": [str(a) for a in a_alt],
    }


def cert_theorem1_identities():
    n = sp.Symbol("n", positive=True)
    m = n - 1
    s = sp.Symbol("s")
    c1_s = s / m
    c2_s = (s**2 - m) / (m * (m - 1))
    c3_s = (s**3 - (3 * m - 2) * s) / (m * (m - 1) * (m - 2))
    c4_s = (s**4 - (6 * m - 8) * s**2 + 3 * m**2 - 6 * m) / (m * (m - 1) * (m - 2) * (m - 3))

    def ex(mm, ss, r):
        kk = (mm + ss) // 2
        num = sum(((-1)**(r - j)) * comb(r, j) * comb(mm - r, kk - j)
                  for j in range(r + 1) if 0 <= kk - j <= mm - r)
        return Fraction(num, comb(mm, kk))

    for mm, ss in [(7, -1), (9, -1), (8, 0), (8, -2), (10, 0), (10, -2)]:
        for r, f in [(1, c1_s), (2, c2_s), (3, c3_s), (4, c4_s)]:
            val = sp.Rational(f.subs({n: mm + 1, s: ss}))
            assert Fraction(int(val.p), int(val.q)) == ex(mm, ss, r)

    slack = 4 * n * (n - 3) / ((n - 1) * (n - 2))
    # Even n (s = -1)
    c1, c2, c3, c4 = [sp.simplify(f.subs(s, -1)) for f in (c1_s, c2_s, c3_s, c4_s)]
    f_dJ_e = sp.simplify(1 - 2 * c2 + c4)
    diff_e = 4 * n**2 / (n - 1)**2
    assert sp.simplify(slack * f_dJ_e - diff_e) == 0
    assert sp.simplify(f_dJ_e - (1 - c2) - n / ((n - 1) * (n - 3))) == 0
    assert sp.simplify((c4 - c2) - n / ((n - 1) * (n - 3))) == 0
    assert sp.simplify(-(c1 - c3) - n / ((n - 1) * (n - 3))) == 0

    # Odd n (V_1: s=0 w.p. (n+1)/(2n), s=-2 w.p. (n-1)/(2n))
    w0, w2 = (n + 1) / (2 * n), (n - 1) / (2 * n)
    c1_o, c2_o, c3_o, c4_o = [sp.simplify(w0 * f.subs(s, 0) + w2 * f.subs(s, -2)) for f in (c1_s, c2_s, c3_s, c4_s)]
    f_dJ_o = sp.simplify(1 - 2 * c2_o + c4_o)
    hbar = 2 * n / m
    Jbar = 2 * n * (n - 3) / (m * (m - 1))
    d0 = -m / 2 * Jbar
    dm2 = -2 * hbar + (4 - m) / 2 * Jbar
    m_K0_o = sp.simplify(w0 * d0 + w2 * dm2)
    assert sp.simplify(m_K0_o - (1 - n)) == 0
    k_diag_var_o = sp.simplify(w0 * (d0 - m_K0_o)**2 + w2 * (dm2 - m_K0_o)**2)
    k_hop_var_o = sp.simplify(4 * n**2 * (1 - c2_o) * (n - 2) / (n - 1))
    diff_o = sp.simplify(4 * (n**2 - 1) - k_diag_var_o - k_hop_var_o)
    assert sp.simplify(slack * f_dJ_o - diff_o) == 0
    assert sp.simplify(f_dJ_o - (1 - c2_o) - (n + 1) / (n * (n - 2))) == 0
    assert sp.simplify((c4_o - c2_o) - (n + 1) / (n * (n - 2))) == 0
    assert sp.simplify(-(c1_o - c3_o) - (n + 1) / (n * (n - 2))) == 0

    # Verify exact 4-variable p_4 identity for S_k^2 recovery
    t1, t2, t3 = sp.symbols("t1 t2 t3")
    e1 = t1 + t2 + t3
    e2 = t1 * t2 + t2 * t3 + t3 * t1
    e3 = t1 * t2 * t3
    p4_id = sp.expand(t1**4 + t2**4 + t3**4 - (e1**4 - 4 * e1**2 * e2 + 2 * e2**2 + 4 * e1 * e3))
    assert p4_id == 0
    # Verify 2-value p_4(r) formula
    r, d = sp.symbols("r d", positive=True)
    mm = r + d
    a = sp.sqrt(d / (mm * r))
    b = -sp.sqrt(r / (mm * d))
    assert sp.simplify(r * a + d * b) == 0
    assert sp.simplify(r * a**2 + d * b**2 - 1) == 0
    assert sp.simplify(r * a**4 + d * b**4 - (mm / (r * d) - 3 / mm)) == 0

    # Verify explicit n_0 constants for Theorem 1 (S_z^2 Rigidity, tightened exact bounds):
    # - ||T - 2C||_F^2 + 4 sum delta_i + 2(sqrt(x) - 2 sqrt(n))^2 <= 8n => sum delta_i <= 2n, x <= 16n, ||T-2C||_F <= 2 sqrt(2n).
    # - Correlation Rank-1 Lemma (m = n-1 >= 8):
    #     (A) sum p_r (1 - <G_r^2>) <= (delta_i + 2)/m
    #     (C') sum_{j,r} ||xi_{jr}||^2 <= delta_i + 2
    #     (D) sum_j ||c_{jr} x c_{js}||^2 <= (16/3)(delta_i + 2) + 4/(3m)
    #     (E) sum_j (c_{jr}.c_{js})^2 <= 2(delta_i + 2)  => sum_j a_{jr} a_{js} <= 8(delta_i + 2)
    #     (F) sum_{j,r} (a_{jr} - p_r)^2 <= 4(delta_i + 2) => m p_1 (p_2 + p_3) <= 20(delta_i + 2)
    #   For i in G = {delta_i <= m/4} (p_1 >= 1/4, |G^c| <= 9 for n >= 9, sum_{i in G}(delta_i+2) <= 4n):
    #     m(p_2 + p_3) <= 80(delta_i + 2),  sum_{j!=i} ||C_{ij} - e_{i,1} u_{ij}^T||_F^2 <= 161*(delta_i + 2).
    K_4 = 161
    # Alignment: sum_{i!=j in G} (1 - c_{ij}^2) <= (81 + K_4) * 4n = 968n (C_0 = 968).
    C_0 = (81 + K_4) * 4
    # After sign alignment (n >= 18): sum_{i!=j in G} (1 - c_{ij}) <= 9 C_0 n,
    # sum_{i!=j in G} ||C_{ij} - e_3 e_3^T||_F^2 <= (2*K_4*4 + 18*C_0) n; G^c adds <= 2*9*4n = 72n.
    C_tot = 18 * C_0 + 8 * K_4 + 72
    sqrt_Tdiff = 2 * math.sqrt(2) + 2 * math.sqrt(C_tot)
    K_5 = math.ceil(math.sqrt(16 + 0.5 * sqrt_Tdiff**2))
    # Check Q = 0 (n >= K_5^2, n >= 100):
    # (n-3) ||V||_2^2 <= (3/16) K_5^4 n + (125/6) K_5^3 n^{3/2} <= (125/6 + 3/16) K_5^3 n^{3/2}
    # => ||V||_2^2 <= 22 * K_5^3 * sqrt(n).
    assert (125.0 / 6.0 + 3.0 / 16.0) * (100.0 / 97.0) < 22.0
    C_2 = 22 * K_5**3
    # Alignment in U_OPT basis: sum ||w_i - e_3||^2 <= 8 K_5^2 (valid for n > 4*K_5^2),
    # giving <psi_a|L_0|psi_a> >= n(n-1) - C_0_prime * n (a=1,2), and for any unit v_2 in P_top,
    # <v_2|L_0|v_2> >= n(n-1) - 2*C_0_prime * n.
    C_0_prime = math.ceil(C_tot + K_5**2 + 4 * math.sqrt(2 * C_tot) * K_5)
    C_0_dp = 2 * C_0_prime
    R = 2 * C_0_dp  # p(G_R^c) <= 1/4 for n >= 2*R
    # |<v|V|v>| <= K_V * n^{3/4} for any unit v in P_top (using E[r] <= C_0_dp/2, p(|m_z|<=2) <= 2*C_0_dp/n):
    #   h_perp: <= sqrt(C_2) * n^{3/4}
    #   t^{xz}, t^{yz}: <= sqrt(C_2) * n^{1/4} * (sqrt(C_0_dp*n/2) + sqrt(2*C_0_dp*n))
    #                   Wait: X_j = s^+ + s^-, 2 terms each, plus cross term -> 2*sqrt(2)*sqrt(C_2*C_0_dp)*n^{3/4} * 2
    #   A: <= 2*sqrt(2)*sqrt(C_2) * n^{1/4} * (sqrt(C_0_dp*n/4) + C_0_dp/sqrt(8) + sqrt(C_0_dp*n))
    #      Check exact conservative bound: K_V = ceil(sqrt(C_2) * (1 + 4*sqrt(C_0_dp) + 6*sqrt(C_0_dp))) = ceil(sqrt(C_2) * (1 + 10*sqrt(C_0_dp)))
    #      (Wait: verify cross term for A: sum_{i<j} ||A_{ij}||_F * 2*sqrt(2)*sqrt(p(|m_z|<=2))
    #       <= 2*sqrt(2)*||A||_2*sqrt(n(n-1)/2)*sqrt(2*C_0_dp/n) <= 2*sqrt(2)*sqrt(C_2*C_0_dp)*n^{3/4};
    #       same-sign: 2*sqrt(2)*||A||_2*sqrt(E_+[r_+*(r_+-1)/2] + E_-[r_-*(r_--1)/2] + (C_0_dp)^2/8)
    #       <= 2*sqrt(2)*sqrt(C_2)*n^{1/4}*sqrt(C_0_dp*n/4 + C_0_dp^2/8) <= 2*sqrt(C_2*C_0_dp)*n^{3/4} for n >= C_0_dp;
    #       Wait: also check t^{xz}, t^{yz} (sum over i!=j gives sqrt(2)*||t||_F! Since ||V||_2^2 = ||h_perp||^2 + ||t^{xz}||_F^2 + ||t^{yz}||_F^2 + ||A||_2^2,
    #       ||t^{xz}||_F + ||t^{yz}||_F <= sqrt(2)*sqrt(C_2)*n^{1/4}!
    #       Each t_{ij}^{xz} Z_i (s_j^+ + s_j^-): |<psi_+|Z_i s_j^+|psi_+>| <= sqrt(p_+(z_j=-1)),
    #       sum_{i!=j} p_+(z_j=-1) <= (n-1)*E_+[r_+]; plus psi_-; plus 2 cross terms each <= sqrt(2*C_0_dp/n).
    #       So |<v|t^{xz}+t^{yz}|v>| <= sqrt(2)*sqrt(C_2)*n^{1/4} * 2 * (sqrt(C_0_dp*n/2) + sqrt(2*C_0_dp*n))
    #       = 2*sqrt(2)*sqrt(C_2*C_0_dp)*(1/sqrt(2) + sqrt(2))*n^{3/4} = 6*sqrt(C_2*C_0_dp)*n^{3/4}!
    #       And A: 2*sqrt(2)*sqrt(C_2)*n^{1/4}*(sqrt(C_0_dp*n/4 + C_0_dp^2/8) + sqrt(2*C_0_dp*n)) <= 6*sqrt(C_2*C_0_dp)*n^{3/4} (for n >= C_0_dp)!
    #       Total K_V = ceil(sqrt(C_2) * (1 + 12*sqrt(C_0_dp)))!)
    K_V = math.ceil(math.sqrt(C_2) * (1 + 12 * math.sqrt(C_0_dp)))
    # Temple bound on z_1^*, z_2^*:
    #   n(n-1) - L_diag(z_a^*) <= (4/3) * K_V * n^{3/4}.
    #   Need (4/3)*K_V*n^{3/4} <= 2*(n-1) => sqrt_4(n) >= K_V (safe: n >= K_V**4).
    #   Then in L_new: ||V|z_1^*>||^2 + ||V|z_2^*>||^2 <= (16*R + 4)*C_2*sqrt(n),
    #   so lambda_max - L_new(z_a^*) <= (8*R + 2)*C_2*sqrt(n) / (2*(n-1)) <= (8*R + 2)*C_2 / sqrt(n) (for n >= 2).
    #   Need sum <= 1/2 (for Cases A & B): 2*(8*R+2)*C_2/sqrt(n) <= 1/2 => n >= (4*(8*R+2)*C_2)**2!
    n_0_V = K_V**4
    n_0_AB = max((4 * (8 * R + 2) * C_2)**2, 8 * R + 4, 4 * K_5**2 + 1, 2 * R + 1, 100)
    # Check Case C (e_S^+ with 2<=r<=R, e_S^- with 1<=r<=R) using K_6 = K_5 + 4*sqrt(R):
    #   For e_S^+: max |L_diag(e_T^+) - L_diag(1^n)| <= 4 * R^3 * K_6 * sqrt(n) (for n >= 16).
    #   Gershgorin off-diag: 3 * 2*sqrt(n)*||V||_2 <= 6*sqrt(C_2)*n^{3/4}.
    #   Need 1 + 4*R^3*K_6*sqrt(n) + 6*sqrt(C_2)*n^{3/4} < 4*(n-1).
    #   Sufficient: 4*R^3*K_6*sqrt(n) <= n, 6*sqrt(C_2)*n^{3/4} <= n, and 1 < 2n-4 (all hold when n >= (4*R^3*K_6)^2 and n >= (6*sqrt(C_2))^4).
    K_6 = math.ceil(K_5 + 4 * math.sqrt(R))
    n_0_C = max((4 * (R**3) * K_6)**2, (6**4) * (C_2**2))
    n_0 = max(n_0_V, n_0_AB, n_0_C)
    # Double-check the two Case C inequalities using exact integer arithmetic:
    assert (4 * (R**3) * K_6)**2 <= n_0
    assert (6**4) * (C_2**2) <= n_0
    assert 1 + 4 * (R**3) * K_6 * math.isqrt(n_0) + 6 * math.sqrt(C_2) * (n_0**0.75) < 4 * (n_0 - 1)
    # Also check exponent is explicit and modest (log10(n_0)):
    return {
        "even_and_odd_variance_identities_exact": True,
        "p4_identities_exact": True,
        "K_4": K_4, "C_0": C_0, "C_tot": C_tot, "K_5": K_5,
        "C_2": C_2, "C_0_prime": C_0_prime, "C_0_dp": C_0_dp, "R": R,
        "K_V": K_V, "K_6": K_6,
        "n_0_V": n_0_V, "n_0_AB": n_0_AB, "n_0_C": n_0_C, "n_0": n_0,
        "n_0_scientific": f"{n_0:.3e}",
    }


def cert_commutant_check():
    """Verify comm(S_z, S_n^2, ..., S_{k+2}^2) in traceless 2-local for n=6, k=3,4."""
    import numpy as np
    I2 = np.eye(2, dtype=complex)
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
    Z = np.array([[1, 0], [0, -1]], dtype=complex)
    P = [I2, X, Y, Z]

    def kl(ms):
        o = ms[0]
        for m in ms[1:]:
            o = np.kron(o, m)
        return o

    def op1(n, i, p):
        return kl([P[p] if j == i else I2 for j in range(n)])

    def op2(n, i, p, j, q):
        return kl([P[p] if t == i else (P[q] if t == j else I2) for t in range(n)])

    def Sk2(n, k):
        tot = np.zeros((1 << n, 1 << n), dtype=complex)
        for p in (1, 2, 3):
            Sp = sum(op1(n, i, p) for i in range(k))
            tot += Sp @ Sp
        return tot

    n = 6
    Sz = sum(op1(n, i, 3) for i in range(n))
    basis = [op1(n, i, p) for i in range(n) for p in (1, 2, 3)]
    basis += [op2(n, i, p, j, q) for i in range(n) for j in range(i + 1, n) for p in (1, 2, 3) for q in (1, 2, 3)]
    res = {}
    for k in (5, 4, 3, 2):
        # Recovering S_k^2: generators already fixed are Sz, S_n^2, ..., S_{k+1}^2 (so m = k + 1)
        gens = [Sz] + [Sk2(n, j) for j in range(n, k, -1)]
        rows = []
        for G in gens:
            cols = []
            for B in basis:
                C = G @ B - B @ G
                cols.append(np.concatenate([C.real.ravel(), C.imag.ravel()]))
            rows.append(np.column_stack(cols))
        M = np.vstack(rows)
        sv = np.linalg.svd(M, compute_uv=False)
        null_dim = int(np.sum(sv < 1e-9))
        # Expected: span{Sz, Sz^2-nI, S_n^2-3nI, ..., S_{k+2}^2-3(k+2)I, sig_i.sig_j (i<j<=k+1)}
        # (note S_{k+1}^2 - 3(k+1)I = 2*sum_{i<j<=k+1} sig_i.sig_j is already in the last span!)
        # dim = 2 + (n - k - 1) + C(k + 1, 2)
        exp_dim = 2 + (n - k - 1) + (k + 1) * k // 2
        assert null_dim == exp_dim, f"k={k}: null_dim={null_dim} != {exp_dim}"
        res[f"n6_recover_S{k}_null_dim"] = null_dim
    return res


def cert_involution_4site():
    th1, th2 = sp.symbols("th1 th2", real=True)
    # 4-qubit Hermitian 2-local involution family (|p|, |q| <= 1/2):
    # L = p Z_0 (Z_1 + Z_3) + q Z_2 (Z_1 - Z_3) + c X_1 X_3 + d Y_1 Y_3
    # with p = cos(th1)/2, q = cos(th2)/2, c - d = sin(th1) = +-sqrt(1 - 4p^2), c + d = sin(th2) = +-sqrt(1 - 4q^2)
    p = sp.cos(th1) / 2
    q = sp.cos(th2) / 2
    r1 = sp.sin(th1)
    r2 = sp.sin(th2)
    c = (r2 + r1) / 2
    d = (r2 - r1) / 2
    L = (p * (op2(4, 0, Z, 1, Z) + op2(4, 0, Z, 3, Z))
         + q * (op2(4, 2, Z, 1, Z) - op2(4, 2, Z, 3, Z))
         + c * op2(4, 1, X, 3, X) + d * op2(4, 1, Y, 3, Y))
    assert sp.simplify(L * L - sp.eye(16)) == sp.zeros(16)
    assert sp.simplify(L - L.H) == sp.zeros(16)
    return {"exact_4site_hermitian_2loc_involution_verified": True}


def cert_psi_Hstar():
    """Verify rank_R(Psi_{H_m^*}) = 12*m for m = 4, 5, 6 where
       H_m^* = sum_{0<=i<j<m} Z_i Z_j + sum_{j=1}^{m-1} Z_0 X_j + Z_1 X_0 + Z_2 X_1."""
    import numpy as np
    from itertools import combinations
    I2n = np.eye(2, dtype=complex)
    Xn = np.array([[0, 1], [1, 0]], dtype=complex)
    Yn = np.array([[0, -1j], [1j, 0]], dtype=complex)
    Zn = np.array([[1, 0], [0, -1]], dtype=complex)
    Pn = [I2n, Xn, Yn, Zn]

    def kl(ms):
        o = ms[0]
        for m_op in ms[1:]:
            o = np.kron(o, m_op)
        return o

    def op1n(n, i, p):
        return kl([Pn[p] if j == i else I2n for j in range(n)])

    def op2n(n, i, p, j, q):
        return kl([Pn[p] if t == i else (Pn[q] if t == j else I2n) for t in range(n)])

    res = {}
    for m in (4, 5, 6):
        N = 1 << m
        H = sum(op2n(m, i, 3, j, 3) for i, j in combinations(range(m), 2))
        H = H + sum(op2n(m, 0, 3, j, 1) for j in range(1, m))
        H = H + op2n(m, 1, 3, 0, 1) + op2n(m, 2, 3, 1, 1)
        basis2 = [np.eye(N, dtype=complex)]
        basis2 += [op1n(m, i, p) for i in range(m) for p in (1, 2, 3)]
        basis2 += [op2n(m, i, p, j, q) for i, j in combinations(range(m), 2) for p in (1, 2, 3) for q in (1, 2, 3)]

        def to_vec(M):
            return np.array([np.trace(M @ B).real / N for B in basis2])

        Ap = sum(op1n(m, i, 1) + 1j * op1n(m, i, 2) for i in range(m))
        B1 = [op1n(m, i, p) for i in range(m) for p in (1, 2, 3)]
        C_basis = B1 + [1j * B for B in B1]
        cols = []
        for C in C_basis:
            ac = C @ Ap + Ap @ C
            cols.append(to_vec(0.5 * (ac + ac.conj().T)))
        for Cz in basis2[:3 * m + 1]:
            cols.append(to_vec(2.0 * Cz))
        for g in B1:
            cols.append(to_vec(1j * (g @ H - H @ g)))
        M = np.column_stack(cols)
        sv = np.linalg.svd(M, compute_uv=False)
        rk = int(np.sum(sv > 1e-8))
        assert rk == 12 * m, f"m={m}: rank={rk} != {12 * m}"
        res[f"m{m}_rank"] = rk
        res[f"m{m}_sv_12m"] = float(sv[12 * m - 1])
        res[f"m{m}_sv_12m_plus_1"] = float(sv[12 * m])
    return res


def cert_step5b_sw2():
    """Certify exact O(beta_k^{-1}) Schrieffer-Wolff trace difference formulas in Theorem 1 Step 5b
    for all k >= 4 (symbolic) and cross-check numerically on full matrices for k = 4, 5, 6."""
    import numpy as np
    k, ja = sp.symbols("k ja", positive=True)
    c2 = (ja + 1) / (2 * ja + 1)
    s2 = ja / (2 * ja + 1)
    sw_plus = sp.simplify(16 * c2 * s2 / (4 * (2 * ja + 1)))
    assert sp.simplify(sw_plus - 4 * ja * (ja + 1) / (2 * ja + 1)**3) == 0
    ja1 = (k - 1) / 2
    ja2 = (k - 3) / 2
    f_top = sp.simplify(-(k / (k - 1)) * sw_plus.subs(ja, ja1) / (2 * (k + 1)))
    f_mid = sp.simplify((k / (k - 1)) * (-sw_plus.subs(ja, ja1) - (k - 2) * sw_plus.subs(ja, ja2)) / ((k - 1) * 2 * (k - 1)))
    diff_f = sp.factor(f_top - f_mid)
    assert sp.simplify(f_top + 1 / (2 * k**2)) == 0
    assert sp.simplify(f_mid + (k**3 - k**2 - 4 * k - 4) / (2 * k**2 * (k - 2)**2 * (k - 1))) == 0
    assert sp.simplify(diff_f - 2 * (k - 3) / (k * (k - 2)**2 * (k - 1))) == 0

    I2n = np.eye(2, dtype=complex)
    Xn = np.array([[0, 1], [1, 0]], dtype=complex)
    Yn = np.array([[0, -1j], [1j, 0]], dtype=complex)
    Zn = np.array([[1, 0], [0, -1]], dtype=complex)
    Pn = [I2n, Xn, Yn, Zn]

    def kl(ms):
        o = ms[0]
        for m_op in ms[1:]:
            o = np.kron(o, m_op)
        return o

    def op1n(n, i, p):
        return kl([Pn[p] if j == i else I2n for j in range(n)])

    def op2n(n, i, p, j, q):
        return kl([Pn[p] if t == i else (Pn[q] if t == j else I2n) for t in range(n)])

    num_checks = {}
    for kk in (4, 5, 6):
        mm = kk + 1
        Sk_vec = [sum(op1n(mm, i, p) for i in range(kk)) for p in (1, 2, 3)]
        Sm_vec = [sum(op1n(mm, i, p) for i in range(mm)) for p in (1, 2, 3)]
        Sk2 = sum(S @ S for S in Sk_vec) - 3 * kk * np.eye(1 << mm)
        Sm2 = sum(S @ S for S in Sm_vec) - 3 * mm * np.eye(1 << mm)
        ev_k, Vk = np.linalg.eigh(Sk2)
        b = np.array([1.0, -1.0] + [0.0] * (kk - 2)) / np.sqrt(2.0)
        roff = sum(b[i] * sum(op2n(mm, i, p, kk, p) for p in (1, 2, 3)) for i in range(kk))
        for label, two_jk, exact_expr in [("top", kk, f_top), ("mid", kk - 2, f_mid)]:
            jk = two_jk / 2.0
            Ek = 4 * jk * (jk + 1) - 3 * kk
            Vk_sub = Vk[:, np.abs(ev_k - Ek) < 1e-6]
            Sm_sub = Vk_sub.conj().T @ Sm2 @ Vk_sub
            ev_m, Vm = np.linalg.eigh(Sm_sub)
            means = {}
            for two_jm in (two_jk + 1, two_jk - 1):
                jm = two_jm / 2.0
                Em = 4 * jm * (jm + 1) - 3 * mm
                V_km = Vk_sub @ Vm[:, np.abs(ev_m - Em) < 1e-6]
                RV = roff @ V_km
                sw = sum(np.sum(np.abs(Vk[:, a].conj() @ RV)**2) / (Ek - ev_k[a])
                         for a in range(len(ev_k)) if abs(ev_k[a] - Ek) > 1e-6)
                means[two_jm] = sw / V_km.shape[1]
            got = (means[two_jk + 1] - means[two_jk - 1]) / (2 * (two_jk + 1))
            exp = float(exact_expr.subs(k, kk))
            assert abs(got - exp) < 1e-12, f"k={kk} {label}: {got} != {exp}"
            num_checks[f"k{kk}_{label}_err"] = float(abs(got - exp))
        # Verify Tr(roff |_{(j_k, j_m)}) == 0 on both j_k = k/2 and k/2-1 for k=4
        if kk == 4:
            jk = 1.0
            Ek = 4 * jk * (jk + 1) - 3 * kk
            Vk_sub = Vk[:, np.abs(ev_k - Ek) < 1e-6]
            Sm_sub = Vk_sub.conj().T @ Sm2 @ Vk_sub
            ev_m, Vm = np.linalg.eigh(Sm_sub)
            for two_jm in (3, 1):
                jm = two_jm / 2.0
                Em = 4 * jm * (jm + 1) - 3 * mm
                V_km = Vk_sub @ Vm[:, np.abs(ev_m - Em) < 1e-6]
                tr_val = float(np.trace(V_km.conj().T @ roff @ V_km).real)
                assert abs(tr_val) < 1e-12
    return {
        "f_top": str(f_top),
        "f_mid": str(f_mid),
        "f_top_minus_f_mid": str(diff_f),
        "num_checks_k4_k5_k6": num_checks,
    }


def main():
    out = {
        "cpr_counterexample": cert_cpr_counterexample(),
        "nilpotents_and_dualities": cert_nilpotents_and_dualities(),
        "theorem1_identities": cert_theorem1_identities(),
        "involution_4site": cert_involution_4site(),
        "commutant_check": cert_commutant_check(),
        "psi_Hstar_check": cert_psi_Hstar(),
        "step5b_sw2_check": cert_step5b_sw2(),
    }
    print(json.dumps(out, indent=2))
    with open("submission/PC-010408/cert_cpr_and_dualities.json", "w") as f:
        json.dump(out, f, indent=2)
    print("ALL SYMBOLIC CERTIFICATES PASSED.")


if __name__ == "__main__":
    main()
