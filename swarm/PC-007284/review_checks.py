#!/usr/bin/env python3
"""Exact checks for Theorem 2(3) and Theorem 3(5). Run with python3 review_checks.py.

Only SymPy is needed. The full verifier includes the same checks in results_summary.json.
"""

import json

import sympy as sp

I = sp.eye(2)
X = sp.Matrix([[0, 1], [1, 0]])
Y = sp.Matrix([[0, -sp.I], [sp.I, 0]])
Z = sp.diag(1, -1)


def pauli(v):
    """Convert a real three-vector to its traceless Hermitian matrix."""
    return v[0] * X + v[1] * Y + v[2] * Z


def comm(A, B):
    return A * B - B * A


def zero(A):
    """Check entrywise equality, using exact polynomial arithmetic."""
    assert all(sp.expand(entry) == 0 for entry in A), A


def feedback(H, L, phase, F):
    """Use the original homodyne formula, with phase = exp(-i theta) and H_c = 0."""
    M = phase * L
    MH = (M + M.H) / 2
    Lcl = phase.conjugate() * (M - sp.I * F)
    Hcl = H + (F * M + M.H * F) / 2
    return tuple(A.applyfunc(sp.expand) for A in (MH, Lcl, Hcl))


def record_check():
    # Order of fields is (Q1,Q2,P1,P2). The record is (Q1_out,P2_out).
    h, g = sp.eye(4)[:, 0], sp.eye(4)[:, 3]
    R = h.T.col_join(g.T)
    J = sp.zeros(2).row_join(I).col_join((-I).row_join(sp.zeros(2)))
    zero(R * J * R.T)
    assert h.dot(g) == 0 and R * g == sp.Matrix([0, 1])
    L1 = sp.kronecker_product(Z, I)
    L2 = sp.kronecker_product(I, Z)
    LH = L1 + L1.H
    zero(-sp.I * (L2 - L2.H))  # The auxiliary readout is pure phase noise.
    assert LH != sp.zeros(4)
    for L in (L1, L2):
        zero(comm(LH, L))
        zero(comm(LH, L.H))  # With H=0 the target signal stays static for all u.

    # A unit input shift along g, dz=dY_{2,2}, dx=z dt, zero initial differences.
    t, r = sp.symbols("t r", nonnegative=True)

    def integral(expr):
        return sp.integrate(expr.subs(t, r), (r, 0, t))

    dz = integral((R * g)[1])
    dx = integral(dz)

    def response(direction):
        # Neither control modulates port 2, so dz and dx above are common.
        assert g.dot(direction) == 0
        return integral(h.dot(g) + h.dot(direction) * dx)

    open_value = response(sp.zeros(4, 1))
    phase = response(sp.eye(4)[:, 2])
    amplitude = response(h)
    assert (dz, dx, open_value, phase, amplitude) == (t, t**2 / 2, 0, 0, t**3 / 6)
    return {
        "at_t_1": {
            name: str(value.subs(t, 1)) for name, value in [
                ("delta_aux", dz), ("delta_control", dx), ("delta_Yh_open", open_value),
                ("delta_Yh_phase_control", phase), ("delta_Yh_amplitude_control", amplitude)
            ]
        }
    }


def mediated_record_check():
    """No direct feedthrough into the record, but the auxiliary port still responds."""
    h, aux, g = (sp.eye(4)[:, j] for j in (0, 1, 3))
    R = h.T.col_join(aux.T)
    J = sp.zeros(2).row_join(I).col_join((-I).row_join(sp.zeros(2)))
    zero(R * J * R.T)
    zero(R * g)
    L1 = sp.kronecker_product(Z, I)
    L2 = sp.kronecker_product(I, (X - sp.I * Y) / 2)
    for L in (L1, L2):
        zero(comm(L1, L))
        zero(comm(L1, L.H))
    Q2, P2 = L2 + L2.H, -sp.I * (L2 - L2.H)
    # C_aux B_Q2 B_P2 X evaluated as two observable commutators.
    after_Q = -sp.I * comm(P2, Q2) / 2
    word = sp.I * comm(Q2, after_Q) / 2
    zero(word - sp.kronecker_product(I, Y))
    assert word.norm() == 2
    return {"direct_norm": str((R * g).norm()), "auxiliary_word_norm": str(word.norm())}


def projection_check():
    """Exercise both sides of the word test with a non-static target signal.

    Work directly with two-qubit operators. Removing the scalar term from a
    drift gives the row action of A on the traceless part of an observable.
    """
    kron = sp.kronecker_product
    sm = (X - sp.I * Y) / 2
    Ls = (kron(sm, I), kron(I, sm))
    basis = [kron(p, I) for p in (X, Y, Z)]
    target = Ls[0] + Ls[0].H
    Q = [L + L.H for L in Ls]
    P = [-sp.I * (L - L.H) for L in Ls]

    def noise(j, O):
        # Row acting on X followed on the right by B_j.
        gen = (-P[0], -P[1], Q[0], Q[1])[j]
        return sp.I * comm(gen, O) / 2

    def drift(H, O):
        R = sp.I * comm(H, O)
        for L in Ls:
            R += (L.H * comm(O, L) + comm(L.H, O) * L) / 2
        return R - sp.trace(R) * sp.eye(4) / 4

    # The first output is Q1 and the displacement is along P2 (index 3).
    # Span the three rows using words, then check closure and PB_g=0.
    rows = [target, noise(0, target), noise(2, noise(0, target))]
    assert rows == [basis[0], basis[2], basis[1]]
    rank = sp.Matrix.hstack(*(row.reshape(16, 1) for row in rows)).rank()
    assert rank == 3
    for O in basis:
        zero(noise(3, O))
        for image in [drift(sp.zeros(4), O)] + [noise(j, O) for j in range(4)]:
            projection = sum((sp.trace(B * image) * B / 4 for B in basis), sp.zeros(4))
            zero(image - projection)
    # With a ZZ term one drift step is enough to expose the disturbance.
    obstruction = noise(3, drift(kron(Z, Z), target))
    zero(obstruction + 2 * kron(Y, Y))
    assert obstruction.norm() == 4
    return {"closed_row_rank_uncoupled": int(rank),
            "ZZ_drift_word_norm": str(obstruction.norm())}


def trace_terms_check():
    # At an arbitrary angle, m and n are the rotated vectors and a+ib the rotated trace.
    a, b, s = sp.symbols("a b s", real=True)
    h = sp.Matrix(sp.symbols("h1:4", real=True))
    m = sp.Matrix(sp.symbols("m1:4", real=True))
    n = sp.Matrix(sp.symbols("n1:4", real=True))
    N = m.cross(n)
    MH, MA = a * I + pauli(m), b * I + pauli(n)
    M = MH + sp.I * MA
    zero(comm(M, M.H) - 4 * pauli(N))
    zero((MA * MH + MH * MA) / 2 -
         ((a * b + n.dot(m)) * I + pauli(a * n + b * m)))
    K = b * I + s * pauli(m)
    zero((K * MH + MH * K) / 2 -
         ((a * b + s * m.dot(m)) * I + (b + s * a) * pauli(m)))
    zero(sp.I * comm(MA, K) / 2 - s * pauli(N))
    F = MA - K
    _, Lrot, Hcl = feedback(pauli(h), M, sp.S.One, F)
    v = h + a * n - s * a * m + s * N
    zero(Lrot - ((a + sp.I * b) * I + (1 + sp.I * s) * pauli(m)))
    zero(comm(Lrot, Lrot.H))
    zero(comm(Lrot, MH))
    zero(Hcl - ((n - s * m).dot(m) * I + pauli(v)))
    # Compare with removing z I from the plant coupling. The measured
    # record still contains the offset 2a dt, hence the extra 2a F.
    z = a + sp.I * b
    R = M - z * I

    def shift(B):
        return (z * B.H - sp.conjugate(z) * B) / (2 * sp.I)

    zero(shift(R) - pauli(b * m - a * n))
    zero(shift(R - sp.I * F) - shift(R) - a * F)
    _, reduced_L, reduced_H = feedback(pauli(h) + shift(R) + 2 * a * F,
                                       R, sp.S.One, F)
    zero(reduced_L - (Lrot - z * I))
    zero(reduced_H - Hcl - shift(reduced_L))
    zero(comm(shift(reduced_L), MH))
    # Test the two orthogonal components which must vanish for [Hcl,MH]=0.
    assert sp.expand(N.dot(v) - (N.dot(h) + s * N.dot(N))) == 0
    D = N.dot(m.cross(h)) + a * N.dot(N)
    assert sp.expand(N.dot(m.cross(v)) - D) == 0
    assert sp.expand(N.dot(m.cross(h - (b * m - a * n))) - D) == 0
    assert sp.expand(N.dot((-m).cross(h + (-a) * (-n))) + D) == 0
    return "PASS"


def rotation_check():
    """Check the angle equation and the trace shift without choosing a plane."""
    c, t, r, j = sp.symbols("c t ell_R ell_I", real=True)
    p = sp.Matrix(sp.symbols("p1:4", real=True))
    q = sp.Matrix(sp.symbols("q1:4", real=True))
    h = sp.Matrix(sp.symbols("h1:4", real=True))
    N = p.cross(q)
    m, n = c * p + t * q, -t * p + c * q
    a, b = r * c + j * t, j * c - r * t
    # Retain c^2+t^2 as a factor so both polynomial identities are exact
    # before specializing to c=cos(theta), t=sin(theta).
    zero(m.cross(n) - (c**2 + t**2) * N)
    zero(a * n - b * m - (c**2 + t**2) * (r * q - j * p))
    D = N.dot(m.cross(h)) + a * N.dot(N)
    assert sp.expand(N.dot(m.cross(h + r * q - j * p)) - D) == 0
    d0 = N.dot(p.cross(h)) + r * N.dot(N)
    d90 = N.dot(q.cross(h)) + j * N.dot(N)
    assert sp.expand(D - c * d0 - t * d90) == 0
    assert sp.expand(D.subs({c: -c, t: -t}) + D) == 0
    return "PASS"


def shifted_example():
    # Nonorthogonal p,q and a genuinely complex trace. Compute the angle from D.
    p, q, h = (sp.Matrix(x) for x in ([1, 0, 0], [1, 1, 0], [1, 0, 1]))
    ell = 1 + sp.I
    L = ell * I + pauli(p) + sp.I * pauli(q)
    H = pauli(h)
    N = p.cross(q)
    assert comm(L, L.H) != sp.zeros(2)
    s = -h.dot(N) / N.dot(N)
    d0 = N.dot(p.cross(h)) + sp.re(ell) * N.dot(N)
    d90 = N.dot(q.cross(h)) + sp.im(ell) * N.dot(N)
    assert (s, d0, d90) == (-1, 1, 0)

    # Old projection points along p at theta=0. Its K was traceless.
    Fold = (L - L.H) / (2 * sp.I) - s * pauli(p)
    MH0, _, Hcl0 = feedback(H, L, sp.S.One, Fold)
    old_norm = comm(Hcl0, MH0).norm()
    assert old_norm == 2 * sp.sqrt(2)
    # Keeping the old angle still fails if only the scalar part of K is changed.
    _, _, Hcl0b = feedback(H, L, sp.S.One, pauli(q - s * p))
    assert comm(Hcl0b, MH0).norm() == old_norm

    c, t = -d90, d0  # Already a unit vector in this example
    assert c**2 + t**2 == 1
    m, n = c * p + t * q, -t * p + c * q
    F = pauli(n - s * m)
    MH, Lcl, Hcl = feedback(H, L, c - sp.I * t, F)
    zero(F - Y)
    zero(MH - (I + X + Y))
    zero(Hcl - MH)
    zero(Lcl - (1 + sp.I) * MH)
    O = pauli(m) / m.norm()
    for A in (Hcl, Lcl, Lcl.H):
        zero(comm(A, O))
    vis = sp.trace(O * 2 * MH).simplify()
    assert vis == 4 * sp.sqrt(2)
    assert comm(Hcl, MH).norm() == 0 and comm(Lcl, Lcl.H).norm() == 0
    return {
        "s": int(s), "D_0": int(d0), "D_pi_over_2": int(d90),
        "theta_old": "0", "theta_corrected": "pi/2",
        "old_commutator_norm": str(old_norm),
        "corrected_commutator_norm": str(comm(Hcl, MH).norm()),
        "normality_residual": str(comm(Lcl, Lcl.H).norm()),
        "visibility": str(vis),
    }


def angle_cases():
    """Compute rather than prescribe the phases and test the actual 2-by-2 matrices.

    The first example has a tilted plane and an interior angle. The second
    has D(0)=D(pi/2)=0. The third has an endpoint root with nonzero trace.
    """
    examples = [
        ([1, 1, 0], [0, 1, 1], [3, -1, 2], 2 - sp.I),
        ([1, 0, 0], [0, 1, 0], [1, -2, 3], 2 + sp.I),
        ([1, 0, 0], [0, -1, 0], [1, 2, -1], 2 - 2 * sp.I),
    ]
    results = []
    for idx, (p, q, h, ell) in enumerate(examples):
        p, q, h = (sp.Matrix(v) for v in (p, q, h))
        N = p.cross(q)
        nn = N.dot(N)
        assert nn != 0
        s = -h.dot(N) / nn
        d0 = N.dot(p.cross(h)) + sp.re(ell) * nn
        d90 = N.dot(q.cross(h)) + sp.im(ell) * nn
        if idx == 0:
            assert d0 != 0 and d90 != 0
        if idx == 1:
            assert d0 == d90 == 0
        if idx == 2:
            assert d0 == 0 and d90 != 0
        # Include a second, rational unit direction in the all-angle case.
        if d0 == d90 == 0:
            phases = [(sp.S.One, sp.S.Zero), (sp.Rational(3, 5), sp.Rational(4, 5))]
        elif d0 == 0:
            phases = [(sp.S.One, sp.S.Zero)]
        else:
            r = sp.sqrt(d0**2 + d90**2)
            phases = [(-sp.sign(d0) * d90 / r, abs(d0) / r)]
        for c, t in phases:
            assert c**2 + t**2 == 1 and t >= 0
            m, n = c * p + t * q, -t * p + c * q
            a = sp.re(ell * (c - sp.I * t))
            b = sp.im(ell * (c - sp.I * t))
            zero(m.cross(n) - N)
            zero(a * n - b * m - (sp.re(ell) * q - sp.im(ell) * p))
            assert sp.expand(N.dot(m.cross(h + a * n))) == 0
            L = ell * I + pauli(p) + sp.I * pauli(q)
            F = pauli(n - s * m)
            MH, Lcl, Hcl = feedback(pauli(h), L, c - sp.I * t, F)
            zero(comm(Hcl, MH))
            zero(comm(Lcl, Lcl.H))
            zero(comm(Lcl, MH))
            zero(Lcl - ell * I - (c + sp.I * t) * (1 + sp.I * s) * pauli(m))
            assert sp.simplify(sp.trace(pauli(m) * 2 * MH) - 4 * m.dot(m)) == 0
            assert m.dot(m) > 0
            results.append({"D_0": int(d0), "D_pi_over_2": int(d90),
                            "cos": str(c), "sin": str(t), "commutator_norm": str(comm(Hcl, MH).applyfunc(sp.expand).norm())})
    return results


def normal_trace_check():
    # At the blind angle a scalar M_H gives Hcl=H+a M_A, not generally H.
    L = (1 + 2 * sp.I) * I + Z
    H = X
    phase = -sp.I
    M = phase * L
    MA = (M - M.H) / (2 * sp.I)
    MH, Lcl, Hcl = feedback(H, L, phase, MA)
    zero(MH - 2 * I)
    zero(Lcl - 2 * sp.I * I)
    zero(Hcl - H - 2 * MA)
    assert Hcl != H
    return "PASS"


def run_checks():
    return {
        "type1_two_port": record_check(),
        "type1_mediated_auxiliary": mediated_record_check(),
        "type1_projection": projection_check(),
        "wm_pauli_expansion": trace_terms_check(),
        "wm_rotation": rotation_check(),
        "wm_shifted_non_normal": shifted_example(),
        "wm_shifted_normal": normal_trace_check(),
        "wm_angle_cases": angle_cases(),
    }


if __name__ == "__main__":
    print(json.dumps(run_checks(), indent=2))
