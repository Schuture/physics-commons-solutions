"""Symbolic checks of the current and contraction formulas in Sections 2.2–2.3.

This calculation uses 2-by-2 momentum matrices and the paper's square
bracket orientation. It is independent of the numerical seed generator.
"""
from itertools import product

from sympy import Matrix, cancel, eye, symbols, zeros

J = Matrix([[0, 1], [-1, 0]])


def det_pair(x, y):
    return (x.T * J * y)[0]


def adj(p):
    return J * p.T * J.T


def twice_dot(p, q):
    return (adj(p) * q).trace()


def equal(p, q):
    assert (p - q).applyfunc(cancel) == zeros(2)


def polarization(la, lt, sign, ref):
    r, rt = (Matrix([1, x]) for x in ref)
    if sign == "+":
        return r * lt.T / det_pair(r, la)
    return la * rt.T / det_pair(rt, lt)  # [ir] = det(rt, lt)


def currents():
    # For nonzero determinants A and B, the two independent SL(2) frame
    # choices put the a and c columns in this form, leaving b arbitrary.
    A, B, x, y, z, w = symbols("A B x y z w", nonzero=True)
    a, b, c = Matrix([1, 0]), Matrix([x, y]), Matrix([0, A])
    at, bt, ct = Matrix([1, 0]), Matrix([z, w]), Matrix([0, B])
    spinors = ((a, at), (b, bt), (c, ct))
    refs = tuple(zip(symbols("r0:3"), symbols("t0:3")))
    pa, pb, pc = (la * lt.T for la, lt in spinors)
    P = pa + pb + pc
    st = (pa + pb).det() * (pb + pc).det()
    u, v = det_pair(b, c) / A, -det_pair(a, b) / A
    ut, vt = det_pair(bt, ct) / B, -det_pair(at, bt) / B
    solutions = ((u * a * bt.T, v * c * bt.T), (ut * b * at.T, vt * b * ct.T))
    U = (det_pair(a, b)**2 * c*c.T + det_pair(b, c)**2 * a*a.T) / A**4
    Ut = (det_pair(at, bt)**2 * ct*ct.T + det_pair(bt, ct)**2 * at*at.T) / B**4
    for branch, (q2, q3) in enumerate(solutions, 1):
        q1, q4 = q2 + pa, q3 - pc
        equal(q2 - q3, pb)
        equal(q1 - q4, P)
        assert all(cancel(q.det()) == 0 for q in (q1, q2, q3, q4))
        for signs in product("+-", repeat=3):
            ea, eb, ec = (polarization(la, lt, h, ref)
                          for (la, lt), h, ref in zip(spinors, signs, refs))
            # In a chiral trace, the map back to a current matrix gives
            # a factor 2, which cancels the half in the cut average.
            left = right = eye(2)
            for k, p in enumerate((q1, ea, q2, eb, q3, ec, q4)):
                left = (left * (p if k % 2 else adj(p))).applyfunc(cancel)
                right = (right * (adj(p) if k % 2 else p)).applyfunc(cancel)
            left, right = adj(left) / st, right / st
            if branch == 1 and signs == tuple("+-+"):
                equal(left, det_pair(a, b)**2 * c * (at + u*bt).T / A**3)
                equal(right, det_pair(b, c)**2 * a * (v*bt - ct).T / A**3)
                equal(left + right, -U * J * P)
            elif branch == 2 and signs == tuple("-+-"):
                equal(left, det_pair(bt, ct)**2 * (vt*b - c) * at.T / B**3)
                equal(right, det_pair(at, bt)**2 * (a + ut*b) * ct.T / B**3)
                equal(left + right, P * J * Ut)
            else:
                equal(left, zeros(2))
                equal(right, zeros(2))
            assert cancel(twice_dot(P, left + right)) == 0


def contractions():
    # One rank-one term at a time, with bridge momenta P and -P.
    P = Matrix(2, 2, symbols("p0:4"))
    i, j = Matrix(symbols("i0:2")), Matrix(symbols("j0:2"))
    left = -i * i.T * J * P
    opposite = -P * J * j * j.T
    same = j * j.T * J * P
    assert cancel(twice_dot(left, opposite) - (i.T * J * P * J * j)[0]**2) == 0
    assert cancel(twice_dot(left, same) + det_pair(i, j)**2 * P.det()) == 0


if __name__ == "__main__":
    currents()
    contractions()
    print("Both cut branches, all helicity triples and both contractions passed.")
