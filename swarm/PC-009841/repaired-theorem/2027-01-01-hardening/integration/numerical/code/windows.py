"""Tiny W1/W2 diagnostics. These do not provide the production weights.

W1 uses a Fock cutoff and displaced one-mode thermal kernels. W2 inserts
both soft windows BEFORE the detector, rotating the three-mode Fock ket
explicitly. Both checks use the same pilot, fits and relation of axes as
the informative sampler. n=4 is enough to see interference after both gates.
"""
from math import sqrt
from pathlib import Path
import argparse
import numpy as np
from gates import gated, regular

from field import fit, parameters
from common import pair, indices, evaluate
from rect import frames
from informative import Weights, clip, warm_law
from reference import exact
from bench import circuit, DATA, write


def displaced(mu, v, cap):
    """Fock coefficients of a displaced thermal density, or coherent if v=0."""
    t = 1-v
    out = np.zeros((cap+1, cap+1), complex)
    out[0, 0] = t*np.exp(-t*abs(mu)**2)
    for j in range(1, cap+1):
        out[0, j] = t*mu.conjugate()*out[0, j-1]/sqrt(j)
    for i in range(1, cap+1):
        out[i] = t*mu*out[i-1]
        out[i, 1:] += v*np.sqrt(np.arange(1, cap+1))*out[i-1, :-1]
        out[i] /= sqrt(i)
    return out


def recentered(R, ix, nu, A, v, cap):
    """W1, h=2. A may be away from the root. All m coordinates enter G0."""
    assert len(ix) == 2
    m, k = R.shape
    t = 1-v
    K = np.sqrt(nu/(1+nu))*pair(R)
    r = t*np.exp(-t*abs(A)**2)
    P = r.copy()
    P[ix] = 1-r[ix]
    M = np.zeros(m, complex)
    M[ix] = A[ix]/P[ix]
    Y = K @ M.conj()
    b = (Y-v*M-t*A)[ix]/sqrt(v)
    c = (np.vdot(M, Y)-v*np.vdot(M, M)-2*t*np.vdot(A, M)+t*np.vdot(A, A)).real
    scale = (1+nu)**(-k/2)*np.exp(c)*np.prod(P/t)
    density = [(displaced(sqrt(v)*(A[i]-M[i]), v, cap)
                -r[i]*displaced(-sqrt(v)*M[i], 0., cap))/P[i] for i in ix]
    # Coefficients of the linear plus quadratic exponential by differentiation.
    X = K[np.ix_(ix, ix)]/v
    C = np.zeros((cap+1, cap+1), complex)
    C[0, 0] = 1.
    for j in range(1, cap+1):
        C[0, j] = (b[1]*C[0, j-1]+X[1, 1]*sqrt(j-1)*C[0, j-2])/sqrt(j)
    for i in range(1, cap+1):
        for j in range(cap-i+1):
            C[i, j] = (b[0]*C[i-1, j]+X[0, 0]*sqrt(i-1)*C[i-2, j]
                       +X[0, 1]*sqrt(j)*C[i-1, j-1])/sqrt(i)
    return scale*np.vdot(C, density[0] @ C @ density[1].T).real


def experiment(R, a, nu, rep):
    """Keep n=0,2,4. Cases failing regularity keep open windows."""
    m, k = R.shape
    N = 2
    tab = Weights(R, a, nu, N)
    P, click, _ = exact(R, nu, (m+1)//2)
    result = np.zeros((3, 1 << m, N+1))
    mass = diff = 0.
    for s in range(1 << m):
        ix = indices(s)
        if 2 <= len(ix) <= 2*N:
            x, y, diag = fit(R, tab.D, ix, tab.param)
            parts = frames(R, ix, x, y)
            if regular(x, y, parts, diag):
                mass += click[s]
                for j in range((len(ix)+1)//2, N+1):
                    result[:, s, j] = tab.scale[j]*gated(ix, R, x, y, tab.param, parts, 2*j)
                diff = max(diff, np.max(abs(result[0, s]-tab.raw(s)[0][-1])))
                continue
        result[:, s] = tab.raw(s)[0][-1]
    assert diff < 1.e-10
    rows = []
    for label, X in zip(("open", "L", "both"), result):
        q, _ = warm_law(clip(X), m, k, nu)
        rows.append(dict(m=m, k=k, nu=nu, rep=rep, window=label, eligible_mass=mass,
                         open_check=diff, weight_sum=X.sum(),
                         weight_shift=np.sum(abs(X-result[0])),
                         **evaluate(q, P, click)))
    return rows


def w1_example():
    U = circuit(8, 0)
    R = U[:, :4]
    ix = np.array([0, 1])
    param = parameters(.5, .5)
    a, b, info = fit(R, pair(R), ix, param)
    assert info["fitted"]
    v = info["v"]
    root = (param.lam*(R @ a.conj())-v*(R @ a+b))/(1-v)
    target = exact(R, .5, 2)[1][3]
    rows = []
    for shift in (0., .1):
        for cap in (2, 4, 8, 16, 32, 48):
            x = recentered(R, ix, .5, root+shift, v, cap)
            rows.append(dict(shift=shift, v=v, cap=cap, reference=target,
                             weight=x, error=abs(x-target)))
        assert rows[-1]["error"] < 1.e-9
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=DATA)
    args = ap.parse_args()
    write(args.data/"w1.csv", w1_example())
    rows = []
    for rep in range(3):
        for m, k, nu in [(6, 3, .5), (8, 4, .5), (8, 3, 1.)]:
            rows.extend(experiment(circuit(m, rep)[:, :k], k/m, nu, rep))
    write(args.data/"windows.csv", rows)

