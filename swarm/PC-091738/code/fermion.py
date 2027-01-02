"""Independent sector matrices as exterior derivatives of the spinless hopping.
One block of up sites precedes the block of down sites.  All inputs here are
rational. The diagnostic scripts convert some blocks to double precision.
"""
import itertools
import sympy as s


def wedge(h, k):
    """Differentiate wedge^k(I+t*h) at t=0 by replacing one column."""
    states = list(itertools.combinations(range(h.rows), k))
    index = {w: a for a, w in enumerate(states)}
    data = s.zeros(len(states))
    for j, w in enumerate(states):
        for i, p in enumerate(w):
            for q in range(h.rows):
                if h[q, p] == 0:
                    continue
                v = list(w)
                v[i] = q
                u = tuple(sorted(v))
                if u in index:
                    data[index[u], j] += (-1)**abs(i-u.index(q))*h[q,p]
    return states, data


def sector(n, edges, up, down):
    """Return off-diagonal kinetic matrix, double occupation and local Sz.
    For the centered problem the omitted scalar is n/4-(up+down)/2.
    """
    h = s.zeros(n)
    for i,j,w in edges:
        assert i != j and h[i,j] == 0
        h[i,j] = h[j,i] = -w
    U, ku = wedge(h, up)
    V, kd = wedge(h, down)
    A = s.kronecker_product(ku, s.eye(len(V))) + s.kronecker_product(s.eye(len(U)), kd)
    pairs = list(itertools.product(map(set,U),map(set,V)))
    D = s.diag(*[len(u & v) for u,v in pairs])
    Z = [s.diag(*[s.Rational(int(i in u)-int(i in v),2) for u,v in pairs])
         for i in range(n)]
    assert A == A.T
    return A,D,Z


def cycle(up,down,last=s.Rational(1,2)):
    return sector(4, [(i,(i+1)%4, 1 if i<3 else last) for i in range(4)],up,down)
