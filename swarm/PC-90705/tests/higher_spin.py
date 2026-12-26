"""Check the sign of Korepin v4 (19)-(20) by independent bond matrices."""
import numpy as np
from math import comb, log
from scipy.special import gammaln

def spin_x(n):
    s=n/2
    m=np.arange(n+1)-s
    up=np.diag(np.sqrt(s*(s+1)-m[:-1]*(m[:-1]+1)),-1)
    z=np.diag(m)
    return np.kron(z,z)+.5*(np.kron(up,up.T)+np.kron(up.T,up))

def poly(n,X):
    s=n/2
    y=[j*(j+1)/2-s*(s+1) for j in range(n+1)]
    f=[2*sum(1/k for k in range(j+1,n+1)) for j in range(n+1)]
    ans=0*X
    eye=np.eye(X.shape[0])
    for j in range(n+1):
        p=eye
        for k in range(n+1):
            if k!=j:
                p=p@(X-y[k]*eye)/(y[j]-y[k])
        ans+=f[j]*p
    return ans, np.repeat(f, 2*np.arange(n+1)+1)
print('s     lowest bond value   kernel dim   largest defect in predicted spectrum')
for n in range(1,9):
    X=spin_x(n)
    Y,ev=poly(n,X)
    w=np.linalg.eigvalsh(Y)
    assert np.max(abs(w-np.sort(ev)))<1.e-9
    assert np.max(abs(Y[:,0]))<1.e-10
    if n==2:
        assert np.max(abs(X-X@X+2*Y))<1e-11
    print(f'{n/2:3.1f}  {w[0]: .2e}              {(abs(w)<1e-9).sum():2}       {np.max(abs(w-np.sort(ev))):.2e}')
print('four spin-3/2 sites')
n=3
d=n+1
b=poly(n,spin_x(n))[0]
P=np.eye(d**4).reshape([d]*4+[d**4]).transpose(3,0,1,2,4).reshape(d**4,d**4)
bond=np.kron(b,np.eye(d**2))
H=0*bond
for _ in range(4):
    H+=bond
    bond=P@bond@P.T
w=np.linalg.eigvalsh(H)
assert w[0]>-1e-10 and np.sum(abs(w)<1e-9)==4*n+1
print('ground multiplicity',(abs(w)<1e-9).sum())
for R in (0,6):
    vals=np.indices([d]*4).reshape(4,-1)
    a=np.array([comb(n,k) for k in range(d)])
    v=np.sqrt(np.prod(a[vals],axis=0)/comb(4*n,R))*(vals.sum(axis=0)==R)
    assert np.linalg.norm(H@v)<1.e-10
    y=np.linalg.svd(v.reshape(d*d,d*d),compute_uv=False)**2
    expected=[comb(2*n,k)*comb(2*n,R-k)/comb(4*n,R) if k<=R else 0 for k in range(2*n+1)]
    assert np.max(abs(np.sort(y)[::-1][:2*n+1]-sorted(expected,reverse=True)))<1.e-10
    p=y[y>1.e-12]
    print(f'down qubits={R}  half-chain S={-p@np.log(p):.10f}')
print('limiting Dicke state, spin 3/2')
for l in [2,8,32,128,512,2048]:
    m=3*l
    j=np.arange(m+1)
    p=np.exp(gammaln(m+1)-gammaln(j+1)-gammaln(m-j+1)-m*log(2))
    p=p[p>0]
    S=-p@np.log(p)
    lower=-np.log(np.max(p))
    upper=.5*np.log(2*np.pi*np.e*(m/4+1/12))
    assert lower<=S+1e-10 and S<=upper+1e-10
    print(f'{l:4}  {lower:.9f} <= {S:.9f} <= {upper:.9f}')
print('PASS')
