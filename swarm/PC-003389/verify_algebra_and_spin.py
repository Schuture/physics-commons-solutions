#!/usr/bin/env python3
"""Isospin, self-energy and spin checks for PC-003389.

Symbolic checks use exact Clebsch-Gordan coefficients, even/odd blocks,
and Dirac algebra for one and two insertions. Numerical tests cover spin
boosts, the displayed threshold structures and a pole-numerator example.
"""
import json
import os
import numpy as np
import sympy as sp
from scipy.special import sph_harm_y

OUT = {}


def test_cg_recoupling(C2, C10, vecs):
    """Build the isospin sums from product states without spectator tables.

    Columns of the intermediate five-dimensional matrices are (m1,m2,mN)
    at fixed Iz=+1/2. The signs of the external two-body basis use pi,N
    coupling order. The pion-spectator pair uses N,pi coupling order.
    """
    from sympy.physics.wigner import clebsch_gordan as cg
    h = sp.Rational(1, 2)
    states = [(1, 0, -h), (1, -1, h), (0, 1, -h), (0, 0, h), (-1, 1, h)]
    other = [states.index((r, l, t)) for l, r, t in states]
    two = sp.Matrix([[cg(1, h, I, h-t, t, h) for t in (h, -h)] for I in (3*h, h)])
    assert two == C2
    # Charge basis, HRS (A.3), separating N slots from pion slots.
    e = sp.eye(5)
    def unit(i):
        return e[i, :]
    root2 = sp.sqrt(2)
    chargeN = sp.Matrix.vstack((unit(1)+unit(4))/root2, (unit(1)-unit(4))/root2,
                               unit(3), (unit(0)+unit(2))/root2, (unit(0)-unit(2))/root2)
    chargePi = e[[4, 1, 3, 2, 0], :]
    reconstructed = sp.zeros(10)
    results = {}
    for I, ts, nr, pr in ((5*h, [2], [0], [1]),
                           (3*h, [2, 1], [2, 3], [4, 5]),
                           (h, [0, 1], [7, 6], [8, 9])):
        vals = [3*h, h][:len(ts)]
        N = sp.Matrix([[cg(1, 1, t, l, r, l+r)*cg(t, h, I, l+r, n, h)
                        for l, r, n in states] for t in ts])
        Pi1 = sp.Matrix([[cg(h, 1, a, n, r, n+r)*cg(a, 1, I, n+r, l, h)
                          for l, r, n in states] for a in vals])
        Pi2 = Pi1[:, other]
        eta = sp.diag(*[(-1)**t for t in ts])
        assert N[:, other] == eta*N
        for rows, cols, rot in ((nr, [0, 1, 4, 6, 7], N*chargeN.T),
                                (pr, [2, 3, 5, 8, 9], Pi1*chargePi.T)):
            for i, ii in enumerate(rows):
                for j, jj in enumerate(cols):
                    reconstructed[ii, jj] = rot[i, j]
        C = sp.simplify(N*Pi1.T)
        assert sp.simplify(N*Pi2.T-eta*C) == sp.zeros(len(ts))
        assert sp.simplify(Pi1*Pi2.T-C.T*eta*C) == sp.zeros(len(ts))
        assert sp.simplify(C*C.T) == sp.eye(len(ts))
        # Compare the independent charge recoupling to each of the X and Y
        # weights, including both spectator choices and the antisymmetric sign.
        for i, x in enumerate(['S', 'A'][:len(ts)]):
            xvec, yvec, sign = vecs[str(I)+','+x]
            assert sign == eta[i, i]
            for j in range(len(ts)):
                assert sp.simplify(xvec[len(ts)+j][1]-C[i,j]) == 0
                assert sp.simplify(xvec[len(ts)+j][2]-sign*C[i,j]) == 0
                assert sp.simplify(yvec[len(ts)+j][1]-C[i,j]) == 0
        results[str(I)] = [[str(t) for t in row] for row in C.tolist()]
    assert sp.simplify(reconstructed-C10) == sp.zeros(10)
    # No 2-body state projects onto I=5/2 at this Iz.
    assert all(cg(1, h, 5*h, h-t, t, h) == 0 for t in (h, -h))
    OUT["test1_cg_recoupling"] = {"C2_C10_and_exchange_signs": "PASS",
                                  "N_to_pi1_rows_S_A": results}


def test_isospin_algebra():
    print("=== [1] Isospin algebra & block-diagonalization ===")
    sq = sp.sqrt
    # 2-particle charge basis: {p pi0, n pi+} -> {(Npi)_{3/2}, (Npi)_{1/2}}
    C2 = sp.Matrix([
        [sq(sp.Rational(2, 3)), 1 / sq(3)],
        [-1 / sq(3), sq(sp.Rational(2, 3))],
    ])
    assert sp.simplify(C2 * C2.T - sp.eye(2)) == sp.zeros(2)

    # 3-particle 10-dim charge basis -> iso10 basis (HRS 2509.24778 Eq. A.6)
    C10 = sp.Matrix([
        [1/sq(5), 0, 0, 0, sq(sp.Rational(2, 5)), 0, sq(sp.Rational(2, 5)), 0, 0, 0],
        [0, 0, 1/sq(10), 1/sq(10), 0, sq(sp.Rational(2, 5)), 0, 0, 1/sq(5), 1/sq(5)],
        [-sq(sp.Rational(2, 15)), 0, 0, 0, -2/sq(15), 0, sq(sp.Rational(3, 5)), 0, 0, 0],
        [0, sq(sp.Rational(2, 3)), 0, 0, 0, 0, 0, 1/sq(3), 0, 0],
        [0, 0, sq(sp.Rational(2, 5)), -2*sq(sp.Rational(2, 5))/3, 0, sq(sp.Rational(2, 5))/3, 0, 0, 1/(3*sq(5)), -4/(3*sq(5))],
        [0, 0, 0, sq(2)/3, 0, sq(2)/3, 0, 0, -sp.Rational(2, 3), -sp.Rational(1, 3)],
        [0, -1/sq(3), 0, 0, 0, 0, 0, sq(sp.Rational(2, 3)), 0, 0],
        [sq(sp.Rational(2, 3)), 0, 0, 0, -1/sq(3), 0, 0, 0, 0, 0],
        [0, 0, 1/sq(2), 1/(3*sq(2)), 0, -sq(2)/3, 0, 0, -sp.Rational(1, 3), sp.Rational(1, 3)],
        [0, 0, 0, -sp.Rational(2, 3), 0, sp.Rational(1, 3), 0, 0, -sq(2)/3, sq(2)/3],
    ])
    assert sp.simplify(C10 * C10.T - sp.eye(10)) == sp.zeros(10)

    # Full 12-dim block orthogonal matrix
    C12 = sp.diag(C2, C10)
    assert sp.simplify(C12 * C12.T - sp.eye(12)) == sp.zeros(12)

    # Check K_2 in 2-particle channel and 10-dim 3-particle channel
    knp3, knp1, kpp2, kpp1, kpp0 = sp.symbols("knp3 knp1 kpp2 kpp1 kpp0")
    K2_2 = sp.Matrix([
        [(2*knp3 + knp1)/3, sq(2)*(knp3 - knp1)/3],
        [sq(2)*(knp3 - knp1)/3, (knp3 + 2*knp1)/3],
    ])
    K2_2_iso = sp.simplify(C2 * K2_2 * C2.T)
    assert K2_2_iso == sp.diag(knp3, knp1)

    K2ch = sp.zeros(10, 10)
    K2ch[0, 0] = (kpp2 + 2*kpp0)/6
    K2ch[1, 1] = kpp1/2
    K2ch[2, 2] = knp3
    K2ch[3, 3] = (knp3 + 2*knp1)/3
    K2ch[4, 4] = (2*kpp2 + kpp0)/6
    K2ch[5, 5] = (2*knp3 + knp1)/3
    K2ch[6, 6] = kpp2/2
    K2ch[7, 7] = kpp1/2
    K2ch[8, 8] = (knp3 + 2*knp1)/3
    K2ch[9, 9] = (2*knp3 + knp1)/3
    K2ch[0, 4] = K2ch[4, 0] = (kpp2 - kpp0)/(3*sq(2))
    K2ch[5, 8] = K2ch[8, 5] = sq(2)*(knp3 - knp1)/3
    K2ch[3, 9] = K2ch[9, 3] = sq(2)*(knp3 - knp1)/3
    K2iso = (C10 * K2ch * C10.T).applyfunc(sp.expand)
    expected_K2 = sp.diag(kpp2/2, knp3, kpp2/2, kpp1/2, knp3, knp1, kpp1/2, kpp0/2, knp3, knp1)
    assert K2iso == expected_K2

    # Even/odd blocks. Allow all four entries of each switch to differ.
    def set_2x2(M, i, j, B):
        M[2*i:2*i+2, 2*j:2*j+2] = B

    def arbitrary(name):
        return sp.Matrix(2, 2, sp.symbols(name+"0:4"))
    e, o = sp.diag(1,0), sp.diag(0,1)
    Fpi_b, Gnp, Gpn, Gpp = [arbitrary(t) for t in ("Fpi","Gnp","Gpn","Gpp")]
    FN_b, FNo_b = sp.Symbol("FN_e")*e, sp.Symbol("FN_o")*o
    Gnp_e, Gnp_o = e*Gnp, o*Gnp
    Gpn_e, Gpn_o = Gpn*e, Gpn*o
    Gpp_pl = (e-o)*Gpp*(e-o)

    Cfg = sp.zeros(20, 20)
    for base in (0, 6):
        set_2x2(Cfg, base+0, base+0, FN_b)
        set_2x2(Cfg, base+1, base+1, FNo_b)
        set_2x2(Cfg, base+0, base+2, Gnp_e)
        set_2x2(Cfg, base+0, base+3, Gnp_e)
        set_2x2(Cfg, base+1, base+2, -Gnp_o)
        set_2x2(Cfg, base+1, base+3, Gnp_o)
        set_2x2(Cfg, base+2, base+0, Gpn_e)
        set_2x2(Cfg, base+3, base+0, Gpn_e)
        set_2x2(Cfg, base+2, base+1, -Gpn_o)
        set_2x2(Cfg, base+3, base+1, Gpn_o)
        set_2x2(Cfg, base+2, base+2, Fpi_b)
        set_2x2(Cfg, base+3, base+3, Fpi_b)
        set_2x2(Cfg, base+2, base+3, Gpp_pl)
        set_2x2(Cfg, base+3, base+2, Gpp_pl)
    # 2+1 block (indices 4, 5)
    set_2x2(Cfg, 4, 4, FN_b)
    set_2x2(Cfg, 4, 5, sq(2)*Gnp_e)
    set_2x2(Cfg, 5, 4, sq(2)*Gpn_e)
    set_2x2(Cfg, 5, 5, Fpi_b + Gpp_pl)

    C10_2 = sp.kronecker_product(C10, sp.eye(2))
    Cfg_iso = C10_2 * Cfg * C10_2.T
    # Compare all 400 entries, including both mixed directions and every
    # block between different isospins, with the prescription of Eq. (5.5).
    expect = sp.zeros(20)
    set_2x2(expect, 0, 0, FN_b)
    set_2x2(expect, 0, 1, sq(2)*Gnp_e)
    set_2x2(expect, 1, 0, sq(2)*Gpn_e)
    set_2x2(expect, 1, 1, Fpi_b + Gpp_pl)
    for base, orient, mixed, pp in [
        (2, [e,o], sp.Matrix([[-1,-sq(5)],[-sq(5),1]])/sq(3),
         sp.Matrix([[-2,sq(5)],[sq(5),2]])/3),
        (6, [o,e], sp.Matrix([[sq(2),2],[2,-sq(2)]])/sq(3),
         sp.Matrix([[1,-2*sq(2)],[-2*sq(2),-1]])/3)]:
        for i in (0,1):
            proj = orient[i]
            set_2x2(expect,base+i,base+i,proj*(FN_b+FNo_b)*proj)
            for j in (0,1):
                set_2x2(expect,base+i,base+j+2,mixed[i,j]*proj*Gnp)
                set_2x2(expect,base+j+2,base+i,mixed[i,j]*Gpn*proj)
                set_2x2(expect,base+i+2,base+j+2,
                        int(i==j)*Fpi_b+pp[i,j]*Gpp_pl)
    assert (Cfg_iso-expect).applyfunc(sp.expand) == sp.zeros(20)

    # Check K_23 charge-basis -> isospin-basis block-diagonalization!
    # Underlying 2-body: 0: p(1)pi0(2), 1: n(1)pi+(2)
    # Underlying 3-body: 0: pi+(1)pi-(2)p(3), 1: pi0(1)pi0(2)p(3), 2: pi+(1)pi0(2)n(3)
    # Check that an isospin-invariant K_23 = sum_{I=1/2,3/2} |2,I> K23^{I;S} <3,I;S| + |2,I> K23^{I;A} <3,I;A|
    # has exact outer-product form Y_2 o K23^{I;y} o Y^{I;y,dag} in each isospin block.
    k23_12S, k23_12A, k23_32S, k23_32A = sp.symbols("k23_12S k23_12A k23_32S k23_32A")
    # Check X o Y^T = 3 delta_{xy} and (1/3) sum_i |Y_i|^2 = 1/2 (phase space)
    vecs = {
        "5/2,S": ([(sq(2), 0, 0), (0, 1, 1)], [(1/sq(2), 0), (0, 1)], +1),
        "3/2,S": ([(sq(2), 0, 0), (0, 0, 0), (0, -1/sq(6), -1/sq(6)), (0, -sq(sp.Rational(5, 6)), -sq(sp.Rational(5, 6)))],
                  [(1/sq(2), 0), (0, 0), (0, -1/sq(6)), (0, -sq(sp.Rational(5, 6)))], +1),
        "3/2,A": ([(0, 0, 0), (sq(2), 0, 0), (0, -sq(sp.Rational(5, 6)), sq(sp.Rational(5, 6))), (0, 1/sq(6), -1/sq(6))],
                  [(0, 0), (1/sq(2), 0), (0, -sq(sp.Rational(5, 6))), (0, 1/sq(6))], -1),
        "1/2,S": ([(0, 0, 0), (sq(2), 0, 0), (0, sq(sp.Rational(2, 3)), sq(sp.Rational(2, 3))), (0, -1/sq(3), -1/sq(3))],
                  [(0, 0), (1/sq(2), 0), (0, sq(sp.Rational(2, 3))), (0, -1/sq(3))], +1),
        "1/2,A": ([(sq(2), 0, 0), (0, 0, 0), (0, 1/sq(3), -1/sq(3)), (0, sq(sp.Rational(2, 3)), -sq(sp.Rational(2, 3)))],
                  [(1/sq(2), 0), (0, 0), (0, 1/sq(3)), (0, sq(sp.Rational(2, 3)))], -1),
    }
    test_cg_recoupling(C2, C10, vecs)
    for I_lbl, pairs in [("5/2", ["5/2,S"]), ("3/2", ["3/2,S", "3/2,A"]), ("1/2", ["1/2,S", "1/2,A"])]:
        for kx in pairs:
            Xlist, _, _ = vecs[kx]
            for ky in pairs:
                _, Ylist, sgn = vecs[ky]
                dot = sum(x312*y312 + (x132 + sgn*x231)*y132 for (x312, x132, x231), (y312, y132) in zip(Xlist, Ylist))
                assert sp.simplify(dot) == (3 if kx == ky else 0)
            # Check phase space weight: (1/3) sum_i |Y_i|^2 == 1/2
            _, Ylist, _ = vecs[kx]
            ps = sp.Rational(1, 3) * sum(y312**2 + y132**2 for (y312, y132) in Ylist)
            assert sp.simplify(ps) == sp.Rational(1, 2)

    # Check K_23 isospin symmetry relation directly in the 2x10 charge basis
    # For I=1/2, <2|K23|3> with |2> = -1/sqrt(3)|p pi0> + sqrt(2/3)|n pi+>,
    # and verify C2 * K23_ch * C10^T is block diagonal in I=1/2, 3/2 and zero in I=5/2!
    Y12S = sp.Matrix([0, 1/sq(2), sq(sp.Rational(2, 3)), -1/sq(3)])
    Y12A = sp.Matrix([1/sq(2), 0, 1/sq(3), sq(sp.Rational(2, 3))])
    Y32S = sp.Matrix([1/sq(2), 0, -1/sq(6), -sq(sp.Rational(5, 6))])
    Y32A = sp.Matrix([0, 1/sq(2), -sq(sp.Rational(5, 6)), 1/sq(6)])
    K23_iso = sp.zeros(2, 10)
    K23_iso[0, 2:6] = (k23_32S * Y32S + k23_32A * Y32A).T
    K23_iso[1, 6:10] = (k23_12S * Y12S + k23_12A * Y12A).T
    # Check it satisfies K23_ch = C2^T K23_iso C10 => K23_{5/2} = 0!
    K23_ch = (C2.T * K23_iso * C10).applyfunc(sp.expand)
    assert (C2 * K23_ch * C10.T - K23_iso).applyfunc(sp.expand) == sp.zeros(2, 10)

    # Verify exact relation between Y_{132} on 2+1 vs charged-basis 3->2 coupling for (pi0 pi0 p)
    # In I=1/2, S: <p pi0 | pi0 pi0 p> = (-1/sqrt(3)) * (-1/sqrt(3)) = +1/3;
    # in K23_ch[0, 4] (p pi0 <- (pi0 pi0) p):
    assert sp.simplify(K23_ch[0, 4] - (k23_12S/(3*sq(2)) - 2*k23_32S/(3*sq(5)))) == 0
    # And for I=1/2, A: <p pi0 | pi0 pi0 p> = 0 (pi0 pi0 cannot be antisymmetric!):
    assert K23_ch[0, 4].coeff(k23_12A) == 0 and K23_ch[0, 4].coeff(k23_32A) == 0

    print("  PASS: C2, C10, C12 orthogonal; F/G (with P_e, P_o, P_l) & K2_L block-diagonal;")
    print("        X^{I;x} o Y^{I;y} = 3 delta_{xy}; (1/3) sum |Y_i|^2 = 1/2; K23_{5/2}=0.")
    OUT["test1_isospin"] = "PASS"


def test_dirac_renorm():
    print("\n=== [2] Dirac self-energy double-pole cancellation (SymPy) ===")
    W, M = sp.symbols("W M", positive=True)
    # In the spectral basis Pi_+(p) = (1 + pslash/W)/2 with p^2 = W^2,
    # Sigma(p) = A(W^2) pslash + B(W^2) M acts as sigma_+(W) = A(W^2)*W + B(W^2)*M.
    a0, a1, a2, a3, b0, b1, b2, b3 = sp.symbols("a0 a1 a2 a3 b0 b1 b2 b3")
    x = W**2 - M**2
    A_fn = a0 + a1*x + a2*x**2 + a3*x**3
    B_fn = b0 + b1*x + b2*x**2 + b3*x**3
    sig_plus = A_fn * W + B_fn * M
    # Renormalization conditions:
    # (1) pole at W = M: A(M^2) + B(M^2) = 0 => b0 = -a0
    # (2) unit residue at W = M: A(M^2) + 2 M^2 (A'(M^2) + B'(M^2)) = 0 => b1 = -a1 - a0/(2*M^2)
    subs_ren = {b0: -a0, b1: -a1 - a0/(2*M**2)}
    sig_ren = sp.simplify(sig_plus.subs(subs_ren))
    # Verify sig_ren has exact double zero at W = M:
    assert sp.simplify(sig_ren.subs(W, M)) == 0
    assert sp.simplify(sp.diff(sig_ren, W).subs(W, M)) == 0
    c2 = sp.simplify(sp.diff(sig_ren, W, 2).subs(W, M) / 2)
    # Divide once in the polynomial ring rather than expanding powers of a
    # large rational expression before taking the limit.
    quotient, remainder = sp.div(sig_ren, (W-M)**2, W)
    assert sp.expand(remainder) == 0 and sp.expand(quotient.subs(W,M)-c2) == 0
    for n in (1, 2, 3):
        # S0 (Sigma S0)^n = (W-M)^(n-1) quotient^n in this eigenspace.
        at_pole = ((W-M)**(n-1)*quotient**n).subs(W, M)
        assert sp.expand(at_pole-(c2 if n == 1 else 0)) == 0

    # With the spatial axis along p, exact division as a polynomial in p0
    # tests BOTH energy poles. Independent insertions for the two-step chain.
    p0, pz = sp.symbols("p0 pz")
    I2, Z2 = sp.eye(2), sp.zeros(2)
    g0 = sp.diag(1, 1, -1, -1)
    sz = sp.diag(1, -1)
    g3 = sp.Matrix.vstack(sp.Matrix.hstack(Z2, sz), sp.Matrix.hstack(-sz, Z2))
    psl = p0*g0 - pz*g3
    I4 = sp.eye(4)
    delta = p0**2 - pz**2 - M**2
    pole = psl + M*I4

    def renormalized(a, b, c, d):
        # 2 M Sigma, clearing coefficient denominators before division.
        return (2*M*(a+b*delta+c*delta**2)*psl
                + (-2*M**2*a-(2*M**2*b+a)*delta+2*M**2*d*delta**2)*I4)

    def divisible(matrix, power):
        divisor = sp.expand(delta**power)
        for elem in set(matrix):
            if elem != 0 and sp.expand(sp.rem(sp.expand(elem), divisor, p0)) != 0:
                return False
        return True

    insert1 = renormalized(a0, a1, a2, b2)
    insert2 = renormalized(*sp.symbols("c0 c1 c2 d2"))
    num = (pole*insert1*pole).applyfunc(sp.expand)
    assert divisible(num, 2)
    assert divisible(num*insert2*pole, 3)
    # Control: spoil the derivative subtraction but leave the mass unchanged.
    assert not divisible(num+delta*pole*pole, 2)

    # Partial fractions: multiply both sides by (p0-omega)(p0+omega).
    om = sp.sqrt(pz**2 + M**2)
    apos, aneg = om*g0-pz*g3, -om*g0-pz*g3
    pf = ((apos+M*I4)*(p0+om) - (aneg+M*I4)*(p0-om))/(2*om)
    assert (pf - pole).applyfunc(sp.expand) == sp.zeros(4)

    print(f"  PASS: sigma_+(W) double zero at W=M (coeff c2 = {c2});")
    print("        4x4 (pslash+M) Sigma (pslash+M) divisible by (p^2-M^2)^2 (exact, rem=0);")
    print("        4x4 n=2 chain divisible by (p^2-M^2)^3 (exact, rem=0);")
    print("        Dirac propagator partial fraction exact with zero instantaneous term.")
    OUT["test2_dirac_renorm"] = {"status": "PASS", "c2_at_M": str(c2),
                                 "independent_insertions": 2, "spoiled_derivative_detected": True}


def test_wigner_and_bilinears():
    print("\n=== [3] Wigner rotations, D^(0) convergence, and P/PT/Hermiticity ===")
    I2 = np.eye(2, dtype=complex); Z2 = np.zeros((2, 2), dtype=complex)
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    sig = [sx, sy, sz]
    g0 = np.block([[I2, Z2], [Z2, -I2]])
    gi = [np.block([[Z2, s], [-s, Z2]]) for s in sig]
    gmu = [g0, gi[0], gi[1], gi[2]]
    g5 = 1j * g0 @ gi[0] @ gi[1] @ gi[2]
    metric = np.array([1.0, -1.0, -1.0, -1.0])

    def slash(p4):
        return sum(metric[mu]*p4[mu]*gmu[mu] for mu in range(4))

    def boost_4vec(p4, beta):
        b2 = np.dot(beta, beta)
        if b2 < 1e-30:
            return p4.copy()
        gam = 1.0 / np.sqrt(1.0 - b2)
        bhat = beta / np.sqrt(b2)
        bp = np.dot(bhat, p4[1:])
        return np.array([gam*(p4[0] + np.dot(beta, p4[1:])),
                         *(p4[1:] + (gam - 1)*bp*bhat + gam*beta*p4[0])])

    def spinor_u(p, M, ms):
        w = np.sqrt(np.dot(p, p) + M**2)
        chi = np.array([1, 0], dtype=complex) if ms == 0 else np.array([0, 1], dtype=complex)
        return np.sqrt(w + M) * np.concatenate([chi, (sum(p[i]*sig[i] for i in range(3)) @ chi)/(w + M)])

    def S_boost(beta):
        b = np.linalg.norm(beta)
        if b < 1e-15:
            return np.eye(4, dtype=complex)
        bhat = beta / b
        eta = np.arctanh(b)
        alpha = [g0 @ gi[i] for i in range(3)]
        return np.cosh(eta/2)*np.eye(4) + np.sinh(eta/2)*sum(bhat[i]*alpha[i] for i in range(3))

    def wigner_D(a, beta_pair, M):
        # Exact identity verified: S(beta_pair) u(a, ms) = sum_{ms*} u(a*, ms*) D_{ms*, ms}(a, p)
        wa = np.sqrt(np.dot(a, a) + M**2)
        ba = a / wa
        ga = wa / M
        gb = 1.0 / np.sqrt(1.0 - np.dot(beta_pair, beta_pair))
        gp = gb * ga * (1.0 + np.dot(beta_pair, ba))
        c = np.clip((1 + gb + ga + gp)**2 / ((1 + gb)*(1 + ga)*(1 + gp)) - 1.0, -1.0, 1.0)
        th = np.arccos(c)
        cr = np.cross(beta_pair, ba)
        cn = np.linalg.norm(cr)
        if cn < 1e-15:
            return I2.copy()
        nhat = cr / cn
        return np.cos(th/2)*I2 + 1j*np.sin(th/2)*sum(nhat[i]*sig[i] for i in range(3))

    # Random test over 20 kinematics
    rng = np.random.default_rng(3389)
    M_N, M_pi = 0.93892, 0.13957
    max_spinor_err = 0.0
    max_bilin_err = 0.0
    for _ in range(20):
        E = rng.uniform(1.25, 1.35)
        P = rng.uniform(-0.3, 0.3, 3)
        p_spec = rng.uniform(-0.2, 0.2, 3)
        beta = -(P - p_spec) / (E - np.sqrt(np.dot(p_spec, p_spec) + M_pi**2))
        a = rng.uniform(-0.4, 0.4, 3)
        ap = rng.uniform(-0.4, 0.4, 3)
        a4 = np.array([np.sqrt(np.dot(a, a) + M_N**2), *a])
        ap4 = np.array([np.sqrt(np.dot(ap, ap) + M_N**2), *ap])
        a4s = boost_4vec(a4, beta); ap4s = boost_4vec(ap4, beta)
        Sb = S_boost(beta)
        Da = wigner_D(a, beta, M_N); Dap = wigner_D(ap, beta, M_N)
        Ua = np.column_stack([spinor_u(a, M_N, m) for m in (0, 1)])
        Uas = np.column_stack([spinor_u(a4s[1:], M_N, m) for m in (0, 1)])
        Uap = np.column_stack([spinor_u(ap, M_N, m) for m in (0, 1)])
        Uaps = np.column_stack([spinor_u(ap4s[1:], M_N, m) for m in (0, 1)])
        max_spinor_err = max(max_spinor_err, np.max(np.abs(Sb @ Ua - Uas @ Da)))
        # Check Lorentz-invariant bilinear ubar(ap) (1 + i qslash g5) u(a)
        q4 = np.array([0.3, 0.1, -0.05, 0.12])
        q4s = boost_4vec(q4, beta)
        G_lab = np.eye(4) + 1j * slash(q4) @ g5
        G_star = np.eye(4) + 1j * slash(q4s) @ g5
        M_lab = Uap.conj().T @ g0 @ G_lab @ Ua
        M_star = Uaps.conj().T @ g0 @ G_star @ Uas
        max_bilin_err = max(max_bilin_err, np.max(np.abs(M_lab - Dap.conj().T @ M_star @ Da)) / np.max(np.abs(M_lab)))

    print(f"  max_spinor_err={max_spinor_err:.3e}, max_bilin_rel_err={max_bilin_err:.3e}")
    assert max_spinor_err < 1e-13 and max_bilin_err < 1e-12

    # Convergence table for ||D^(0)(p) Dbar^(0)(p) - I||_{l <= l_cut} as l_max increases
    # Use a relativistic moving Npi pair (e.g., E*=1.30 GeV, P=(0,0,0.4) GeV, physical masses)
    E_star = 1.30
    P_mag = 0.40
    E_lab = np.sqrt(E_star**2 + P_mag**2)
    beta_mag = P_mag / E_lab
    gam_b = 1.0 / np.sqrt(1.0 - beta_mag**2)
    qstar = np.sqrt(((E_star**2 - M_N**2 - M_pi**2)**2 - 4*M_N**2*M_pi**2) / (4*E_star**2))
    gam_a = np.sqrt(qstar**2 + M_N**2) / M_N
    C = np.sqrt((gam_b**2 - 1.0)*(gam_a**2 - 1.0))

    # Compute D^(0) up to L_BIG=6 using high-order Gauss-Legendre + azimuthal grid
    L_BIG = 6
    lms = [(l, m) for l in range(L_BIG + 1) for m in range(-l, l + 1)]
    n_lm = len(lms)
    xs, ws = np.polynomial.legendre.leggauss(48)
    n_phi = 32
    phis = np.linspace(0, 2*np.pi, n_phi, endpoint=False)
    dphi = 2*np.pi / n_phi
    D_big = np.zeros((2*n_lm, 2*n_lm), dtype=complex)
    Db_big = np.zeros((2*n_lm, 2*n_lm), dtype=complex)
    for x, w in zip(xs, ws):
        th = np.arccos(x); st = np.sqrt(1.0 - x**2)
        den = np.sqrt(2*(1+gam_b)*(1+gam_a)) * np.sqrt(1 + gam_b*gam_a + C*x)
        cbar = ((1+gam_b)*(1+gam_a) + C*x) / den
        sbar = C*st / den
        for phi in phis:
            # p_spec - P along -z => (p_spec - P) x a* / |...| = (sin phi, -cos phi, 0)
            nhat = np.array([np.sin(phi), -np.cos(phi), 0.0])
            Dm = cbar*I2 + 1j*sbar*(nhat[0]*sx + nhat[1]*sy)
            Di = Dm.conj().T
            Ys = np.array([sph_harm_y(l, m, th, phi) for l, m in lms])
            outer = np.outer(Ys.conj(), Ys) * (w * dphi)
            D_big += np.kron(outer, Di)
            Db_big += np.kron(outer, Dm)

    conv_D = []
    # Measure truncation error on the l_star <= 1 subspace! (i.e. top-left 8x8 block of D_big[:,:8]^dag @ D_big[:,:8] - I)
    for lmax in range(1, L_BIG + 1):
        dim = 2 * (lmax + 1)**2
        D_tr = D_big[:dim, :8]
        Db_tr = Db_big[:8, :dim]
        err_l1 = float(np.max(np.abs(Db_tr @ D_tr - np.eye(8))))
        # Also full square truncation ||D_tr^dag D_tr - I||
        err_full = float(np.max(np.abs(Db_big[:dim, :dim] @ D_big[:dim, :dim] - np.eye(dim))))
        conv_D.append({"l_max": lmax, "max_err_lstar_le_1": err_l1, "max_err_full": err_full})
        print(f"  D^(0) unitarity at l_max={lmax}: err(l*<=1)={err_l1:.3e}, err(full)={err_full:.3e}")

    # Verify Table 2 of HRS 2509.24778 (with I4, I5 -> -I4, -I5 matching our spinor sign!)
    A = 1 + gam_b*gam_a; B = gam_b + gam_a
    pref = 1.0 / (np.sqrt(2*(A+B)) * 3 * C)
    F1 = np.sqrt(A+C)*(A+3*B+C) - np.sqrt(A-C)*(A+3*B-C)
    F2 = (1/(5*C))*(np.sqrt(A-C)*(2*A*(A+5*B)+(A+5*B)*C-3*C**2) - np.sqrt(A+C)*(2*A*(A+5*B)-(A+5*B)*C-3*C**2))
    F3 = (1/(35*C**2))*(np.sqrt(A+C)*(8*A**2*(A+7*B)-4*C*A*(A+7*B)+3*C**2*(A+7*B)+15*C**3) - np.sqrt(A-C)*(8*A**2*(A+7*B)+4*C*A*(A+7*B)+3*C**2*(A+7*B)-15*C**3))
    F4 = (4/(5*C))*((2*A+3*C)*(A-C)**1.5 - (2*A-3*C)*(A+C)**1.5)
    F5 = (4/(35*C**2))*((A+C)**1.5*(12*A**2-18*A*C+5*C**2) - (A-C)**1.5*(12*A**2+18*A*C+5*C**2))
    i1, i2, i3, i4, i5 = [pref*f for f in (F1, F2, F3, F4, F5)]
    i4, i5 = -i4, -i5  # exact Dirac-spinor convention sign
    sp_p = sx + 1j*sy; sp_m = sx - 1j*sy
    D0_tab = np.block([
        [i1*I2, np.sqrt(3/8)*i4*sp_p, np.sqrt(3)*i2*I2, np.sqrt(3/8)*i4*sp_m],
        [-np.sqrt(3/8)*i4*sp_m, 1.5*(i1-i3)*I2, -3/np.sqrt(8)*i5*sp_m, Z2],
        [np.sqrt(3)*i2*I2, 3/np.sqrt(8)*i5*sp_p, 3*i3*I2, 3/np.sqrt(8)*i5*sp_m],
        [-np.sqrt(3/8)*i4*sp_p, Z2, -3/np.sqrt(8)*i5*sp_p, 1.5*(i1-i3)*I2],
    ])
    # Reorder lms from (0,0),(1,-1),(1,0),(1,1) to (0,0),(1,1),(1,0),(1,-1)
    perm = [0, 1, 6, 7, 4, 5, 2, 3]
    err_tab = float(np.max(np.abs(D_big[:8, :8][np.ix_(perm, perm)] - D0_tab)))
    print(f"  HRS Table 2 (I4,I5 -> -I4,-I5) max err = {err_tab:.3e}")
    assert err_tab < 1e-10

    # Check P, PT, Hermiticity of threshold expansion operators for K_23^{I;S} and K_23^{I;A}
    # Using exact T_mat = -g1 g3 = -i sy (x) I_2 (gives T u(p, ms)^* = (-1)^{1/2-ms} u(-p, -ms))
    T_mat = -gi[0] @ gi[2]
    p_test = np.array([0.12, -0.09, 0.15])
    assert np.allclose(T_mat @ spinor_u(p_test, M_N, 0).conj(), spinor_u(-p_test, M_N, 1))
    assert np.allclose(T_mat @ spinor_u(p_test, M_N, 1).conj(), -spinor_u(-p_test, M_N, 0))
    s_ms = np.array([1., -1.])

    def me(G, pf, pi):
        Uf = np.column_stack([spinor_u(pf[1:], M_N, m) for m in (0, 1)])
        Ui = np.column_stack([spinor_u(pi[1:], M_N, m) for m in (0, 1)])
        return Uf.conj().T @ g0 @ G @ Ui

    # All five external legs are on shell with the same total momentum.
    # Last two fields give pion interchange and Dirac-adjoint signs.
    operators = [
        ("i gamma_5", lambda k2,p1,p2: 1j*g5, 1, 1),
        ("i k2_slash gamma_5", lambda k2,p1,p2: 1j*slash(k2)@g5, 1, -1),
        ("i (p1-p2)_slash gamma_5", lambda k2,p1,p2: 1j*slash(p1-p2)@g5, -1, -1),
        ("i gamma_5 k2.(p1+p2)", lambda k2,p1,p2: 1j*g5*np.dot(metric*k2, p1+p2), 1, 1),
        ("sigma(k2,p1-p2) gamma_5", lambda k2,p1,p2:
         .5j*(slash(k2)@slash(p1-p2)-slash(p1-p2)@slash(k2))@g5, -1, -1)]
    sym_err = onshell = 0.
    def unit_vector():
        u = rng.standard_normal(3)
        return u/np.linalg.norm(u)
    for E in (1.24, 1.28, 1.32, 1.35):
        k0 = (E*E+M_N**2-M_pi**2)/(2*E)
        kvec = np.sqrt(k0*k0-M_N**2)*unit_vector()
        k1, k2 = np.r_[k0,kvec], np.r_[E-k0,-kvec]
        pmax = np.sqrt(((E*E+M_N**2-4*M_pi**2)/(2*E))**2-M_N**2)
        p3vec = .61*pmax*unit_vector()
        p3 = np.r_[np.sqrt(M_N**2+p3vec@p3vec),p3vec]
        pair = k1+k2-p3
        wp = .5*np.sqrt((metric*pair)@pair)
        qvec = np.sqrt(wp*wp-M_pi**2)*unit_vector()
        p1 = boost_4vec(np.r_[wp,qvec], pair[1:]/pair[0])
        p2 = boost_4vec(np.r_[wp,-qvec], pair[1:]/pair[0])
        onshell = max(onshell, np.max(np.abs(k1+k2-p3-p1-p2)),
                      *(abs((metric*x)@x-m*m) for x,m in
                        [(k1,M_N),(k2,M_pi),(p3,M_N),(p1,M_pi),(p2,M_pi)]))
        for name, op, exchange, dirac_sign in operators:
            G = op(k2,p1,p2)
            amp = me(G, k1, p3)
            assert np.max(np.abs(amp)) > 1.e-6, name
            parity = me(op(metric*k2,metric*p1,metric*p2),metric*k1,metric*p3)
            pt = np.outer(s_ms,s_ms)*amp[::-1,::-1].conj()
            reverse = me(dirac_sign*G, p3, k1)
            for diff in (parity+amp, pt-amp, reverse-amp.conj().T,
                         op(k2,p2,p1)-exchange*G, g0@G.conj().T@g0-dirac_sign*G):
                sym_err = max(sym_err, float(np.max(np.abs(diff))))
    assert onshell < 1e-14 and sym_err < 1e-13

    # Check K_23^{(0),S} = ubar(k1, ms') i g5 u(p3, ms) exact projection into (l2,m2,ms'; i,p,l,m,ms)
    # Case 1: N spectator in final state (p3 = p'), l2 <= 1, l = 0!
    # At P = 0, E = 1.32 GeV: k1 = (wk1, k* n_hat), so ubar(k1) i g5 u(p') =
    #   i sqrt((wk1+MN)(wp'+MN)) [ (sigma.p')/(wp'+MN) - (sigma.k1)/(wk1+MN) ]
    # Notice: l2 = 0 sees ONLY p' (proportional to sigma.p'), l2 = 1 sees ONLY k_hat (proportional to Y*_{1 m2}(k_hat))!
    E_cm = 1.32
    k_cm = np.sqrt(((E_cm**2 - M_N**2 - M_pi**2)**2 - 4*M_N**2*M_pi**2) / (4*E_cm**2))
    wk1_cm = np.sqrt(k_cm**2 + M_N**2)
    p_spec_N = np.array([0.04, -0.06, 0.05])
    wp_N = np.sqrt(np.dot(p_spec_N, p_spec_N) + M_N**2)
    # Analytic projection onto (l2, m2) with (p_spec_N, l=0, m=0):
    pref_NN = 1j * np.sqrt((wk1_cm + M_N)*(wp_N + M_N))
    sp_pN = sum(p_spec_N[i]*sig[i] for i in range(3))
    K_00_ana = pref_NN * sp_pN / (wp_N + M_N)
    # For l2=1: (-pref_NN * k_cm / (wk1_cm + M_N)) * (1/sqrt(4pi)) int dOmega Y*_{1 m2} (sigma . k_hat)
    # Recall sigma.k_hat = sqrt(4pi/3) [ -((sx-i sy)/sqrt(2)) Y_{1,1} + sz Y_{1,0} + ((sx+i sy)/sqrt(2)) Y_{1,-1} ]
    K_1m_ana = {
        -1: -pref_NN * k_cm / (wk1_cm + M_N) * (1/np.sqrt(3)) * (sx + 1j*sy) / np.sqrt(2),
         0: -pref_NN * k_cm / (wk1_cm + M_N) * (1/np.sqrt(3)) * sz,
         1: -pref_NN * k_cm / (wk1_cm + M_N) * (1/np.sqrt(3)) * (-(sx - 1j*sy) / np.sqrt(2)),
    }
    # Numerical 2D Gauss-Legendre projection:
    K_num = {(0, 0): Z2.copy(), (1, -1): Z2.copy(), (1, 0): Z2.copy(), (1, 1): Z2.copy()}
    for x, w in zip(xs, ws):
        th = np.arccos(x); st = np.sqrt(1 - x**2)
        for phi in phis:
            kvec = k_cm * np.array([st*np.cos(phi), st*np.sin(phi), x])
            Mval = me(1j*g5, np.array([wk1_cm, *kvec]), np.array([wp_N, *p_spec_N]))
            for (l2, m2) in K_num:
                K_num[(l2, m2)] += (1/np.sqrt(4*np.pi)) * w * dphi * np.conj(sph_harm_y(l2, m2, th, phi)) * Mval
    err_k23_proj = max(
        float(np.max(np.abs(K_num[(0, 0)] - K_00_ana))),
        *[float(np.max(np.abs(K_num[(1, m2)] - K_1m_ana[m2]))) for m2 in (-1, 0, 1)]
    )
    assert err_k23_proj < 1e-13

    # Also verify exact parity selection rule: at p_spec_N = 0 (threshold Npipi in S-wave, J^P=1/2+),
    # l2=0 (S11, 1/2^-) vanishes identically while l2=1 (P11, 1/2^+) is nonzero!
    M_s11_at_thr = Z2.copy()
    for x, w in zip(xs, ws):
        th = np.arccos(x); st = np.sqrt(1 - x**2)
        for phi in phis:
            kvec = k_cm * np.array([st*np.cos(phi), st*np.sin(phi), x])
            M_s11_at_thr += (1/np.sqrt(4*np.pi)) * w * dphi * np.conj(sph_harm_y(0, 0, th, phi)) * me(1j*g5, np.array([wk1_cm, *kvec]), np.array([M_N, 0, 0, 0]))
    assert np.max(np.abs(M_s11_at_thr)) < 1e-14

    # Spin projection of the positive-energy nucleon pole NUMERATOR.
    # Fixed k tests the angular selection rule, not analytic continuation to
    # a physical on-shell N-pi pair at E=M_N. The rest spinors divided by
    # sqrt(2 M_N) sum to P_+=(1+gamma^0)/2 in the squared vertex.
    kc = .2
    wk = np.sqrt(kc**2+M_N**2)
    wp = np.sqrt(kc**2+M_pi**2)
    V = np.zeros((8,2), complex)
    rest = np.array([M_N, 0., 0., 0.])
    for x, w in zip(xs, ws):
        st = np.sqrt(1-x*x)
        for phi in phis:
            k = kc*np.array([st*np.cos(phi), st*np.sin(phi), x])
            vertex = me(slash(np.r_[wp,-k])@g5, np.r_[wk,k], rest)/np.sqrt(2*M_N)
            for i, (l, m) in enumerate(lms[:4]):
                Y = sph_harm_y(l,m,np.arccos(x),phi)
                V[2*i:2*i+2] += (w*dphi/np.sqrt(4*np.pi))*Y.conj()*vertex
    # l=1 spin-1/2 Clebsch-Gordan columns in the order (m,s).
    v = np.zeros((8,2))
    v[4,0], v[7,0] = np.sqrt(1/3), -np.sqrt(2/3)
    v[2,1], v[5,1] = np.sqrt(2/3), -np.sqrt(1/3)
    P11 = v@v.T
    S11 = np.diag([1.,1.,0.,0.,0.,0.,0.,0.])
    P13 = np.eye(8)-P11-S11
    analytic = kc*np.sqrt(wk+M_N)*(1+wp/(wk+M_N))
    assert np.max(abs(V-analytic*v)) < 1e-13
    residue = V@V.conj().T
    s_res = float(np.max(abs(S11@residue)))
    p_res = float(np.max(abs(v.T@residue@v)))
    p13_res = float(np.max(abs(P13@residue)))
    assert s_res < 1e-13 and p13_res < 1e-13 and p_res > 1e-2

    print(f"  PASS: Spinor Wigner max err = {max_spinor_err:.2e}, bilinear = {max_bilin_err:.2e};")
    print(f"        HRS Table 2 (with I4,I5 -> -I4,-I5) max err = {err_tab:.2e};")
    print(f"        K23(i g5) proj max err = {err_k23_proj:.2e};")
    print(f"        Nucleon-pole numerator in S11 = {abs(s_res):.2e}, P11 = {abs(p_res):.4e}.")
    OUT["test3_wigner_and_bilinears"] = {
        "status": "PASS",
        "five_leg_kinematics_err": float(onshell),
        "threshold_symmetries_err": sym_err,
        "pole_positive_energy_P13_leakage": p13_res,
        "max_spinor_err": float(max_spinor_err),
        "max_bilin_err": float(max_bilin_err),
        "hrs_table2_err": err_tab,
        "k23_ig5_proj_err": err_k23_proj,
        "D0_unitarity_convergence": conv_D,
        "pole_positive_energy_S11_leakage": float(abs(s_res)),
        "pole_positive_energy_P11_component": float(abs(p_res)),
    }


if __name__ == "__main__":
    test_isospin_algebra()
    test_dirac_renorm()
    test_wigner_and_bilinears()
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "verify_part1_results.json")
    with open(out_path, "w") as f:
        json.dump(OUT, f, indent=2, allow_nan=False)
        f.write("\n")
    print(f"\nSaved {out_path}")
