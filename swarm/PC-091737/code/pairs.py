"""Exact signed matching, marked-slot, and optical identities in Section 15."""
import itertools as it
from functools import lru_cache
from math import prod, factorial
import sympy as s

q = s.Rational


def edges(Y):
    return list(it.combinations(sorted(Y), 2))


def subsets(L):
    for r in range(len(L)+1):
        yield from it.combinations(L, r)


def match(Y, weights):
    """Condition on whether the least vertex is used."""
    @lru_cache(None)
    def rec(V):
        if not V:
            return 1
        a, *rest = V
        return rec(tuple(rest)) + sum(weights[a, b]*rec(tuple(c for c in rest if c != b)) for b in rest)
    return rec(tuple(sorted(Y)))


def connected_expansion():
    Y = range(5)
    E = edges(Y)
    weights = {e:q((-1)**i*(i+1), 11) for i, e in enumerate(E)}
    weights[E[2]] = q(-1)
    weights[E[7]] = q(-13, 11)
    w0 = {e:1+w+q(1,2)*abs(w) for e,w in weights.items()}
    assert all(w0[e] >= abs(1+weights[e]) and w0[e] > 0 for e in E)
    z = {e:w/w0[e] for e, w in weights.items()}
    total, nonzero = 0, 0
    for B in subsets(E):
        coefficient = sum((-1)**(len(B)-len(J)) for J in subsets(B)
                          if len(set(it.chain.from_iterable(J))) == 2*len(J))
        if any(not any(set(e)&set(f) for f in B if f != e) for e in B):
            assert coefficient == 0
        if coefficient:
            nonzero += 1
        total += (coefficient*prod(z[e] for e in B)
                  * prod((1+weights[e])/w0[e] for e in E if e not in B))
    assert match(Y, weights) == total*prod(w0.values())
    print("matching expansion:", 2**len(E), "sets,", nonzero, "nonzero coefficients")


def permanent(M):
    return sum(prod(M[i, a] for i, a in enumerate(p)) for p in it.permutations(range(M.rows)))


def edge_groups():
    Y = range(6)
    E = edges(Y)
    # Independent subset recursion, removing a permitted group using the
    # first edge. This checks all graphs on six labeled vertices.
    @lru_cache(None)
    def groups(B):
        if not B:
            return True
        for r in (1,2):
            for F in it.combinations(B[1:],r):
                T = (B[0],) + F
                if all(any(set(e)&set(f) for f in T if f != e) for e in T):
                    if groups(tuple(e for e in B if e not in T)):
                        return True
        return False
    for B in subsets(E):
        assert groups(B) == all(any(set(e)&set(f) for f in B if f != e) for e in B)
    print("edge group partitions:",2**len(E), "graphs checked")


def optics():
    # Two nontrivial complex rotations. Observe only two output ports.
    a, b, J = q(3, 5), q(4, 5), s.I
    U = s.Matrix([[a, J*b, 0], [J*b, a, 0], [0, 0, 1]])*s.Matrix([[1, 0, 0], [0, b, a], [0, -a, b]])
    assert U.H*U == s.eye(3)
    z = s.symbols("x y")
    eta, tau = q(1, 13), q(1, 11)
    P = [(U[i, :].H*U[i, :]) for i in range(2)]
    c = s.Matrix(2, 2, lambda i,j:(P[i]*P[j]).trace()-2*sum(P[i][k,k]*P[j][k,k] for k in range(3)))
    T = sum((eta*(z[i]-1)*P[i] for i in range(2)), s.zeros(3))
    # Independent Fock transitions, grouping the unobserved mode.
    ideal = 0
    t = s.symbols("t0:3")
    amps = s.Poly(prod(sum(U[i,j]*t[i] for i in range(3)) for j in range(3)), *t)
    for powers, amp in amps.terms():
        ideal += (amp*s.conjugate(amp)*prod(factorial(k) for k in powers)
                  *prod((1-eta+eta*z[i])**powers[i] for i in range(2)))
    optical = s.expand(permanent(s.eye(3)+T))
    assert s.expand(ideal-optical) == 0
    u = s.Symbol("u")
    hom = s.Poly(permanent(s.eye(3)+u*T), u)
    L1 = eta*sum(x-1 for x in z)
    L2 = eta**2/2*sum(c[i,j]*(z[i]-1)*(z[j]-1) for i,j in it.product(range(2),repeat=2))
    assert s.expand(hom.nth(1)-L1) == s.expand(hom.nth(2)-L2-L1**2/2) == 0
    # Construct H to degree 4 by division, independently of the slot rule.
    Q = [1, L1]
    for k in range(2,5):
        Q.append(s.expand((L1*Q[-1]+2*L2*Q[-2])/k))
    H = [1]
    for k in range(1,5):
        H.append(s.expand(hom.nth(k)-sum(Q[j]*H[k-j] for j in range(1,k+1))))
    assert H[1] == H[2] == 0
    H4 = sum(H)
    lam = [eta*tau]*2
    alpha = [eta*(1-tau-eta*sum(c[i,:])) for i in range(2)]
    b0 = [alpha[i]+lam[i] for i in range(2)]
    gamma = s.Matrix(2,2, lambda i,j:c[i,j]*eta**2/(alpha[i]*alpha[j]))
    S = sum(alpha[i]*alpha[j]*gamma[i,j]/2 for i,j in it.product(range(2),repeat=2))
    logQ = s.Poly(L1+L2, *z)
    assert logQ.nth(0,0) == -sum(b0)-S
    G = s.Poly(sum((L1+L2-logQ.nth(0,0))**j/s.factorial(j) for j in range(6)), *z)
    ref = G*s.Poly(H4, *z)
    forlabel = s.Poly(H4.subs({z[i]:z[i]+1 for i in range(2)}), *z).terms()
    @lru_cache(None)
    def R(y):
        def mon(i, k):
            return sum(s.binomial(k,j)*(-1)**(k-j)*s.ff(y[i],j)/lam[i]**j for j in range(k+1))
        return sum(val*mon(0, r)*mon(1, d) for (r,d),val in forlabel)
    tests = splits = 0
    for size in range(6):
        for count in range(size+1):
            y = (count, size-count)
            Y = set(range(size))
            label = [0]*count+[1]*(size-count)
            probs = [lam[i]/b0[i] for i in label]
            W = {(v,w):gamma[label[v],label[w]] for v,w in edges(Y)}
            # A chosen exceptional slot and a matching of 'strong' pairs.
            D = {0} if size >= 4 else set()
            regular = sorted(Y-D)
            strong = set(zip(regular[::2], regular[1::2]))
            weak = set(edges(regular))-strong
            Wref = {e:w+q(1,3)*abs(w) for e,w in W.items()}
            assert all(1+Wref[e] > 0 for e in edges(regular))
            d = [prod(max(1,1/(1+Wref[e])) for e in weak if v in e) for v in range(size)]
            pi2 = [p*d[v]/(1+p*(d[v]-1)) for v,p in enumerate(probs)]
            Z = (prod(1+Wref[e] for e in weak)*prod(1+p*(d[v]-1) for v,p in enumerate(probs))
                 *prod(1+Wref[v,w]*(1-pi2[v])*(1-pi2[w]) for v,w in strong))
            total, normalizer = 0, 0
            for marked in subsets(sorted(Y)):
                unmarked = Y-set(marked)
                B = (prod(1+Wref[e] for e in weak)*prod(1+Wref[e] for e in strong if set(e)<=unmarked)
                     *prod(d[v] for v in marked))
                assert B >= prod(1+Wref[e] for e in edges(unmarked-D))
                tilted = s.sympify(B)/Z*prod(p if v in marked else 1-p for v,p in enumerate(probs))
                normalizer += tilted
                y0 = tuple(sum(label[v] == i for v in marked) for i in range(2))
                total += tilted*Z/B*match(unmarked,W)*R(y0)
                splits += 1
            assert normalizer == 1
            assert total*prod(b0[i]**r/factorial(r) for i,r in enumerate(y)) == ref.nth(*y), (y,total,ref.nth(*y))
            tests += 1
    print("optical prefix and H through degree 4 passed")
    print("tilted Poisson splits:", splits, "for", tests, "count vectors")


if __name__ == '__main__':
    connected_expansion()
    edge_groups()
    optics()
