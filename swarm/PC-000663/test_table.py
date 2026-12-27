"""Numerical checks for the translated polynomial rule of Part XXXI."""
from itertools import combinations
from math import ceil, log
import numpy as np
from numpy.linalg import norm, eigvalsh, eigh
from scipy.linalg import null_space

rng = np.random.default_rng(325176)

def jet_kernel(u, j, v, k):
    """Two polynomials for data at (u,j), evaluated at (v,k), X in [-1,1]."""
    blocks = np.array_split(np.delete(np.arange(len(u)), j), 3)
    A, B = 1., 0.
    for a,b in enumerate(blocks):
        if a == 2: 
            A2, B2 = A,B
        c = u[b]/(u[b] @ u[b])
        D = c @ v[b]
        E = u[k]/(u[b] @ u[b]) if k in b else 0.
        A, B = A*D, B*D + A*E
    diff = v[j] - u[j]
    return np.array([[A, A2*diff], [B, A2*(k == j)+B2*diff]])

def check_interpolation(n, l, copies):
    data = []
    for _ in range(copies):
        x = rng.uniform(-1,1,n)
        data.extend([(x[t:t+l], n//2-t) for t in range(n-l+1)])
    d = len(data)
    M = np.block([[jet_kernel(u,j,v,k) for u,j in data] for v,k in data])
    weights = np.tile([1.,l**.5],d)
    rel = norm((M-np.eye(2*d))*weights[:,None]/weights[None,:],1)
    res = norm(M @ np.linalg.inv(M)-np.eye(2*d),np.inf)
    print("interpolation",n,l,d,"one-norm defect",round(rel,6),
          "inverse residual",f"{res:.1e}")
    assert res < 1e-9
    if l > 1000:
        assert rel < .5
        for u,j in data:
            coeff = []
            for b in np.array_split(np.delete(np.arange(l), j), 3):
                assert u[b] @ u[b] >= l/20
                coeff.append(np.sum(abs(u[b]))/(u[b]@u[b]))
            assert np.prod(coeff)*2 < 2*20**3

def check_directions():
    l, n, copies = 5, 6, 2
    data = []
    xlist = [rng.uniform(-1,1,n) for _ in range(copies)]
    for x in xlist:
        data.extend([(x[t:t+l], n//2-t) for t in range(n-l+1)])
    d = len(data)
    bs = [b for r in range(4) for b in combinations(range(l),r)]
    def vals(u,j):
        return np.array([[np.prod(u[list(b)]) for b in bs],
                         [np.prod(u[[i for i in b if i!=j]]) if j in b else 0. for b in bs]])
    V = np.vstack([vals(u,j) for u,j in data])
    # These lengths predate diagonal dominance. Interpolate on the full cubic space.
    D = np.linalg.pinv(V)
    assert norm(V@D-np.eye(2*d),np.inf) < 1e-9
    H0 = np.zeros((2**n,2**n))
    z = np.array([[1-2*((s>>i)&1) for s in range(2**n)] for i in range(n)])
    for i in range(n-1):
        H0 += .03*np.diag(z[i]*z[i+1])
        for s in range(2**n):
            if z[i,s]!=z[i+1,s]:
                H0[s,s^(3<<i)] += .06
    G = rng.standard_normal(len(bs))
    amp = .014
    for copy, x in enumerate(xlist):
        def make(g):
            diag = ((x+2)/4) @ z
            tangent = z[n//2].astype(float)
            for t in range(n-l+1):
                rows = vals(x[t:t+l],n//2-t)
                zz = np.prod(z[t:t+l],axis=0)
                diag += amp*(rows[0]@g)*zz
                tangent += 4*amp*(rows[1]@g)*zz
            return H0+np.diag(diag), tangent
        H, dh = make(G)
        e, vec = eigh(H)
        for target in range(d):
            H1, _ = make(G+D[:,2*target])
            H2, dh2 = make(G+D[:,2*target+1]/4)
            t = target % (n-l+1)
            desired = amp*np.prod(z[t:t+l],axis=0)*(copy == target//(n-l+1))
            assert norm(H1-H-np.diag(desired)) < 3e-10
            assert norm(H2-H) < 3e-10
            assert norm(dh2-dh-desired) < 3e-10
            slope = ((vec**2).T @ desired)
            cross = ((vec**2).T @ (dh2-dh))
            assert np.max(abs(slope-cross)) < 1e-10
    # Density on affine Gaussian sections for one direction per copy
    L = D[:,[1,5]]/4
    U, R = np.linalg.qr(L,mode="reduced")
    Q = null_space(U.T)
    g = Q @ rng.normal(size=Q.shape[1])
    assert norm(g @ L) < 1e-9
    pref = abs(np.linalg.det(R))/(2*np.pi)
    assert pref <= np.prod(np.sum(abs(L),axis=0))/(2*np.pi)
    for _ in range(20):
        y = rng.normal(size=2)
        assert abs(norm(g+L@y)**2-norm(g)**2-norm(R@y)**2) < 1e-8
    print("translated jet test two H, section density peak", round(pref,8))

def check_cluster():
    # A small doublet can rotate by order one between adjacent grid points.
    n = 9
    D = np.diag([0.,1e-16,3e-8,.2,.8,1.,1.5,2.,3.])
    U, _ = np.linalg.qr(rng.normal(size=(n,n)))
    H = U @ D @ U.T
    E = rng.normal(size=(n,n))
    E = 1e-11*(E+E.T)
    J = np.diag([(-1.)**j for j in range(n)])
    eig,V = eigh(H+E)
    idx = np.flatnonzero(abs(eig)<=1e-7)
    P = V[:,idx] @ V[:,idx].T
    A = V[:,idx].T @ J @ V[:,idx]
    a = U[:,:2].T @ J @ U[:,:2]
    spread = max(abs(a[0,0]-a[1,1]), abs(a[0,1]))
    assert norm((np.eye(n)-P) @ U[:,:2],2) <= 2*norm(E,2)/1e-7
    assert norm(A-A[0,0]*np.eye(len(A)),2) >= spread/4
    assert np.max(abs(A-A[0,0]*np.eye(len(A)))) >= spread/(4*n)
    print("near-level cluster",len(idx),"original spread",round(spread,6))

def margins():
    s,K,a=1e-10,100,1e-8
    A=s*a/(4*K)
    X=s*a/(1e6*K)
    Y=X/(1e30*K*K*1e12)
    m=ceil(32/Y)
    assert A > 20*X and 3*X < 3.5*X < 4.5*X < 5*X
    assert 10*Y > 9*Y > 2*3*Y
    assert min(9*Y-6*Y,4.5*X-3.5*X,10*X-6*X) >= 2*Y
    assert m*Y >= 31 and 20*Y+10*X < .1
    for w in [20,50,200]:
        for n in [10**4,10**5,10**6]:
            expo = n*log(w)
            assert -(31-1)*expo+2*log(w) < -n
            assert n**.1 < n**.2
    print("net and replica margins",round(X/Y,3), round(m*Y,4))

check_interpolation(75,66,2)
check_interpolation(6025,6000,2)
check_directions()
check_cluster()
margins()
