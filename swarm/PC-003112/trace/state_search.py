"""A revision experiment, guided by the published state, not a historical log.

Search two odd spin-3/2 sign polynomials on a 1/40 grid suggested by
the published coefficient. Check the resulting witness, then some of the identities
used to reduce an uncountable filter and measurement problem.
"""
from itertools import combinations
import sympy as s


def zero(matrix):
    return s.simplify(matrix) == s.zeros(*matrix.shape)


def search():
    sx, sy, sz = s.Matrix([[0, 1], [1, 0]]), s.Matrix([[0, -s.I], [s.I, 0]]), s.diag(1, -1)
    plus = s.Matrix([[0, s.sqrt(3), 0, 0], [0, 0, 2, 0],
                     [0, 0, 0, s.sqrt(3)], [0, 0, 0, 0]])
    J = [(plus + plus.H)/2, (plus - plus.H)/(2*s.I), s.diag(3, 1, -1, -3)/2]
    a, b, t = s.symbols("a b t", real=True)
    f = a*t + b*t**3
    candidates = []
    for sign in [-1, 1]:
        ab = s.solve([f.subs(t, s.Rational(3, 2))-1, f.subs(t, s.Rational(1, 2))-sign], [a, b])
        tau = [s.simplify(ab[a]*j + ab[b]*j**3) for j in J]
        assert all(zero(w*w - s.eye(4)) and w.trace() == 0 for w in tau)
        st = sum((s.kronecker_product(q, h) for q, h in zip([sx, sy, sz], tau)), s.zeros(8))
        pt = sum((s.kronecker_product(q, h.T) for q, h in zip([sx, sy, sz], tau)), s.zeros(8))
        ev, ev_pt = st.eigenvals(), pt.eigenvals()
        peak = max(max(ev), max(ev_pt))
        # Squaring u.tau gives I plus a weighted sum of anticommutators.
        # Each of the three squares is q I and cross terms vanish. Thus
        # ||u.tau|| <= sqrt(1+sqrt(q/3)) for a unit vector u.
        ac = [s.simplify(u*v+v*u) for u, v in combinations(tau, 2)]
        q = s.simplify((ac[0]*ac[0])[0, 0])
        assert q >= 0 and all(zero(m*m-q*s.eye(4)) for m in ac)
        assert all(zero(u*v+v*u) for u, v in combinations(ac, 2))
        beta = s.sqrt(1+s.sqrt(q/3))
        # rho = (I - t S)/8. Seek strict positivity for both partial
        # transpose and state, and a negative expectation of I + S/beta.
        lower = s.simplify(8*beta/(st*st).trace())
        grid = [s.Rational(k, 40) for k in range(1, 41)]
        hits = [g for g in grid if g > lower and g*peak < 1]
        print("f(1/2) =", sign, " f(3/2) = 1  f(t) =", f.subs(ab))
        print("  S eigenvalue counts", sorted(ev.items()), "PT", sorted(ev_pt.items()))
        print("  product bound", beta, "strict interval", (lower, 1/peak), "grid hits", hits)
        for g in hits:
            rho = (s.eye(8)-g*st)/8
            witness = s.eye(8)+st/beta
            print("  expectation", s.simplify((witness*rho).trace()))
            print("  320 times the upper-right block", 320*rho[:4, 4:])
            candidates.append((sign, g))
    assert candidates == [(1, s.Rational(19,40))]


def identities():
    u, v, w = s.symbols("u v w", real=True)
    x, y = u/(1+w), v/(1+w)
    r2 = (1-u**2-v**2-w**2)/(1+w)**2
    gap = s.factor(2-r2-(1+x)**2-y**2)
    assert s.cancel(gap-2*(w-u)/(1+w)) == 0
    print("Wedge slack from the ordered Bloch coordinates", gap)
    # Variance identity used for triangle interpolation.
    p, q = s.symbols("p q", real=True)
    weights, points = [p, q, 1-p-q], [u, v, w]
    mean = sum(k*z for k,z in zip(weights,points))
    variance = sum(k*z*z for k,z in zip(weights,points)) - mean**2
    pair_sum = sum(weights[i]*weights[j]*(points[i]-points[j])**2
                   for i,j in combinations(range(3),2))
    assert s.expand(variance-pair_sum) == 0
    print("Three-vertex variance identity in each real coordinate passed")
    # Extreme-height variance bound in the new two-variable check.
    d, g, c = s.symbols("d g c", positive=True)
    bound = c - ((c+d*g)/(d+g))**2
    assert s.factor(bound - (c-d*d)*(g*g-c)/(d+g)**2) == 0
    print("Derivative with respect to upper endpoint", s.factor(s.diff(bound, g)))
    print("Derivative with respect to lower endpoint", s.factor(s.diff(bound, d)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    search()
    identities()
