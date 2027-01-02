"""ED via bit masks and a reduced-density eigenvalue calculation. Run from the run root."""
import os
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[name] = '1'
from itertools import combinations
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh
from scipy.special import entr


def draw(n, rng):
    # Axis order x,y,z and edges in lexicographic order. Each pair of sites
    # has a 3x3 block. The least significant bit below is spin 0.
    return dict(zip(combinations(range(n),2),
                    rng.normal(size=(n*(n-1)//2,3,3))/np.sqrt(n)))


def make(n, weights):
    ix = np.arange(1 << n)
    diag = {0: np.zeros(len(ix), dtype=complex)}
    for i in range(n):
        diag[1<<i] = diag[0].copy()
    z = [1 - 2*((ix>>i)&1) for i in range(n)]
    for (i,j),g in weights.items():
        # Evaluate the action on the incoming computational basis string.
        diag[0] += g[2,2]*z[i]*z[j]
        diag[1<<i] += (g[0,2]+1j*g[1,2]*z[i])*z[j]
        diag[1<<j] += (g[2,0]+1j*g[2,1]*z[j])*z[i]
        diag[(1<<i)|(1<<j)] = (g[0,0]-g[1,1]*z[i]*z[j]
                                 +1j*(g[0,1]*z[j]+g[1,0]*z[i]))
    rows = np.array([ix ^ key for key in diag])
    op = csr_matrix((np.concatenate(list(diag.values())),
                     (rows.flatten(),np.tile(ix,len(diag)))),shape=(len(ix),)*2)
    assert np.linalg.norm((op - op.getH()).data)<1e-10
    return op


def cuts(n):
    for a in range((n+2)//3,1+n//2):
        for group in combinations(range(n),a):
            if 2*a==n and n-1 in group:
                continue
            other = tuple(i for i in range(n) if i not in group)
            yield a,group+other


def compute(n, rng):
    op = make(n,draw(n,rng))
    v_init = np.exp(1j*np.arange(2**n)*np.sqrt(5.0))
    w, v = eigsh(op, k=1, which='SA', v0=v_init, tol=2e-13, ncv=32)
    v = v[:,0]
    residual = np.linalg.norm(op.dot(v)-w[0]*v)
    out = []
    tensor = v.reshape((2,)*n, order='F')
    for a, perm in cuts(n):
        mat = tensor.transpose(perm).reshape(1<<a,-1)
        rho = mat@mat.conj().T
        p = np.maximum(np.linalg.eigvalsh(rho),0)
        assert abs(np.sum(p)-1)<1e-10
        out.append([np.sum(entr(p))/np.log(2),-np.log2(p@p), -np.log2(p[-1])])
    return np.min(out,axis=0)/n, residual, len(out)


def table(seed,sample_count,expected=None):
    print('seed',seed,'samples per size',sample_count,flush=True)
    print('N #cuts   median S/N     min       max    max residual    median S2/N  median Sinf/N')
    rng = np.random.default_rng(seed)
    for n in (6,8,10,12):
        values,resids,counts = zip(*(compute(n,rng) for _ in range(sample_count)))
        assert len(set(counts)) == 1 and max(resids) < 1e-8
        med,renyi2,inf = np.median(values,axis=0)
        lo,hi = np.min(values,axis=0)[0],np.max(values,axis=0)[0]
        if expected is not None:
            assert np.max(abs(np.array([med,lo,hi])-expected[n])) <= 5.01e-7
        print(f'{n:2} {counts[0]:5}   {med:.8f}  {lo:.8f}  {hi:.8f}  {max(resids):.2e}      {renyi2:.8f}  {inf:.8f}',flush=True)


if __name__ == '__main__':
    table(380125,6,{6:[.201701,.176359,.238595],8:[.198306,.180511,.216564],
                    10:[.178128,.155450,.188997],12:[.163217,.145584,.200580]})
    table(5439876,6)
