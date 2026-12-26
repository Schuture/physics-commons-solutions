"""Test shape transfer, first-order pencils and a binary period marker."""
from itertools import product
import numpy as np
import scipy.linalg as la

rng = np.random.default_rng(82741894)
nrm = lambda a: np.linalg.norm(a, ord=2)
eye = np.eye
def cross(k):
    a,b,c=k
    return 1j*np.array([[0,-c,b],[c,0,-a],[-b,a,0]])

for d in [2,3]:
    z = np.zeros(5)
    for it in range(120):
        P = rng.normal(size=(d,d))
        B = rng.normal(size=(d,d))
        if max(np.linalg.cond(B),np.linalg.cond(P))>300:
            continue
        B /= nrm(B)
        sig = 1/nrm(np.linalg.inv(B))
        t = 10.**rng.uniform(-3.,-.01)
        R = 100*d*nrm(P)/(sig*t)
        A = np.rint(R*np.linalg.solve(P,B))
        F = R*B @ np.linalg.inv(A)
        H = F @ np.linalg.inv(P)
        a = nrm(H-eye(d))
        b = np.linalg.det(H)
        # Scalar, then electric and magnetic weights, old variables.
        G = np.linalg.inv(H)
        D = H.T @ H / b
        E = b * G @ G.T
        weight = max(abs(b-1),nrm(D-eye(d)),nrm(E-eye(d)))
        assert a < t/100 and weight < 10*a+1e-11
        assert 1/(R*sig) < 1/nrm(F)
        g = rng.normal(size=d)
        g1 = G.T @ g
        err = max(nrm(H.T@g1-g),nrm(F@A-R*B)/R)
        if d==3:
            err = max(err,nrm(b*G@cross(g1)@G.T-cross(g)))
        assert err < 1.e-10
        z = np.maximum(z,[a/t,weight/(a+1e-16),err,nrm(F)/(R*sig),
                          nrm(A-R*np.linalg.solve(P,B))/(d/2)])
    print('shape tests d',d,'max a/t, weight/a, pairing error, short ratio, rounding')
    print(' '.join('%.6g'%v for v in z))
# Finite plane-wave pencils and eigenvalues under a sheared cell.
for d, kind in ((2,'scalar'),(3,'scalar'),(3,'Maxwell')):
    m = np.array(list(product(range(-1,2),repeat=d)))
    k = len(m)
    diff = np.abs(m[:,None,:]-m[None,:,:]).sum(axis=2)
    rho = 1.2*eye(k)+.16/d*(diff==1)
    worst = 0.
    delta_direct = 0.
    for _ in range(6):
        p = m+rng.uniform(.05,.45,d)
        H = eye(d)+rng.normal(size=(d,d))*.0035
        G = np.linalg.inv(H)
        J = np.linalg.det(H)
        a = nrm(H-eye(d))
        def pencil(p):
            M = la.block_diag(*([q[:,None] for q in p] if kind=='scalar'
                                  else [cross(q) for q in p]))
            r,s=M.shape
            return np.block([[np.zeros((s,s)), M.conj().T],
                             [M,np.zeros((r,r))]])
        if kind=='scalar':
            B = la.block_diag(rho,eye(k*d))
            B2 = la.block_diag(J*rho,np.kron(eye(k),H.T@H/J))
        else:
            B = la.block_diag(np.kron(rho,eye(d)),eye(k*d))
            B2 = la.block_diag(np.kron(rho,J*G@G.T),np.kron(eye(k),J*G@G.T))
        x = la.eigvalsh(pencil(p),B)
        y = la.eigvalsh(pencil(p),B2)
        v = la.eigvalsh(pencil(p@G),B)
        err = np.max(np.abs(y-v))
        delta_direct = max(delta_direct,err)
        assert err < 1.e-10
        for f in v[v>1.e-7]:
            gap = np.min(abs(x-f))
            worst = max(worst,gap/(f*a))
            assert gap <= 10*a*f
    print(kind,d,'plane waves',k,'max relative frequency shift / a %.7g, pullback error %.7g'%(worst,delta_direct))
# Binary microstructure with 3 fine periods per supercell in each axis.
# Patch in the zero phase, all generator coefficients initially zero.
for d in (2,3):
    q = np.array(list(product(range(-2,3),repeat=d)))
    idx = np.sum(abs(q),axis=1)==1
    def box(indices,w):
        return (w*np.sinc(w*indices)).prod(axis=-1)
    for width in (.12,.06,.03,.015):
        coeff = box(q,width)
        assert np.min(abs(coeff[idx])) > .9*width**d
        diff = q[:,None,:]-q[None,:,:]
        norm = nrm(box(diff,width))
        assert norm<=len(q)*width**d+1e-13
        print('patch d=%d side %.3g generator %.6g low norm %.6g'%(d,width,np.min(abs(coeff[idx])),norm))
w = np.linspace(.0001,1.,300)
for t in [.001,.01,.1,.6,.99]:
    r = np.sqrt(1+(1-t)*w/2)
    l = np.sqrt(1-(1-t)*w/2)
    assert np.all(r*(1+t*w/10) < np.sqrt(1+w/2))
    assert np.all(l*(1-t*w/10) > np.sqrt(1-w/2))
    assert np.min((r-l)/r)>0
print('interval tests passed')
a = np.linspace(0,.01,501)
d = np.linspace(0,1,501)
for e in (a,-a):
    for s in (d,-d):
        rat = (1+e)**3*(1+2*s)
        assert np.max(abs(rat-1)-10*a-3*abs(s))<1.e-14
p = np.linspace(0,.1,1001)
assert np.all(1.5*((1-p)**-2-1) <= 4*p+1e-13)
print('profile and squared-frequency bounds passed')
