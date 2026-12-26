"""Small deterministic Gaussian trace and covariance tests (U12, P2)."""
import itertools
from math import pi
import numpy as np
from numpy.polynomial.hermite import hermgauss

rng = np.random.default_rng(103475)
mp = np.linalg.matrix_power
tr = lambda M: M.trace().real
worst_sym, worst_young, worst_ibp = 0., 0., 0.
def err(a, b):
    return (a-b) / max(1, abs(a), abs(b))
for dim, inputs in ((1, 1), (2, 2), (4, 3)):
    v = rng.normal(size=(inputs, dim, dim)) + 1j*rng.normal(size=(inputs, dim, dim))
    A = (v + v.conj().transpose(0, 2, 1))/4
    cov = sum(a@a for a in A)
    for m in range(1, 6):
        nodes, weights = hermgauss(m+1)
        nodes *= np.sqrt(2)
        weights /= np.sqrt(pi)
        total, ibp = 0., 0.
        bound = (2*m-1)**m * tr(mp(cov, m))
        for idx in itertools.product(range(m+1), repeat=inputs):
            H = sum(nodes[i]*a for (i, a) in zip(idx, A))
            w = np.prod(weights[list(idx)])
            hm, hp = mp(H, 2*m-2), mp(H, 2*m)
            total += w*tr(hp)
            for a in A:
                diag = tr(a@a@hm)
                for j in range(2*m-1):
                    dual = tr(a@mp(H,j)@a@mp(H,2*m-2-j))
                    worst_sym = max(worst_sym, err(dual, diag))
                    ibp += w*dual
            worst_young = max(worst_young,err(m*(2*m-1)*tr(cov@hm), (m-1)*tr(hp)+bound))
        worst_ibp = max(worst_ibp,abs(err(total,ibp)))
        assert err(total,bound) < 1e-10
        print('matrix size',dim,'inputs',inputs,'m',m,'moment / bound',round(total/bound,9))
assert max(worst_sym, worst_young, worst_ibp) < 1e-10
print('PASS. Pair comparison, Young bound and Gaussian integration by parts below tolerance 1e-10.')


for m,n in ((1,3),(4,2),(3,5)):
    X = rng.normal(size=(2,m,n)) + 1j*rng.normal(size=(2,m,n))
    X /= 4
    adj = lambda a: a.conj().T
    herm = lambda a: np.block([[np.zeros((m,m)),a],[adj(a),np.zeros((n,n))]])
    V = sum(a@adj(a) for a in X)
    W = sum(adj(a)@a for a in X)
    np.testing.assert_allclose(sum(herm(a)@herm(a) for a in X),
                               np.block([[V,np.zeros((m,n))],[np.zeros((n,m)),W]]))
    for k in range(1,6):
        nodes, weights = hermgauss(k+1)
        nodes *= np.sqrt(2)
        weights /= np.sqrt(pi)
        total = 0.
        for i,j in itertools.product(range(k+1), repeat=2):
            Y = X[0]*nodes[i] + X[1]*nodes[j]
            np.testing.assert_allclose(tr(mp(herm(Y),2*k)),2*tr(mp(adj(Y)@Y,k)))
            total += 2*tr(mp(adj(Y)@Y,k))*weights[i]*weights[j]
        bound = (2*k-1)**k * (tr(mp(V,k))+tr(mp(W,k)))
        assert err(total,bound) < 1e-10
print('PASS. Rectangular dilation and two covariance matrices.')

