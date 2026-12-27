"""Smoothing a field-dependent modification, finite examples and margin tests."""
from math import log,ceil,factorial
import numpy as np
from scipy.linalg import eigh
from test_chain import spins,hamiltonian,norm
from test_patch import X,Z,eye,pe
from test_transport import embed

def signed():
    # Real eigenbases on two different open neighborhoods with fixed labels.
    h=np.array([10.,21.,-51.,-170.]); n=len(h)
    s=spins(n)
    H=hamiltonian(h)[0]; l,A=eigh(H)
    v=np.argmax(abs(A),axis=1)
    assert len(set(v))==len(A)
    A=A[:,v]; A=A*np.sign(np.diag(A))
    j=2; N=len(A)
    z=np.diag(s[:,j]); gap=np.min(np.diff(l))
    rng=np.random.default_rng(1052)
    N1=rng.permutation(N)
    P=np.eye(N)[:,N1]*rng.choice([-1.,1.],size=N)
    # Exact power series normalization with transpose, checked on a complex point.
    rad=gap/10000
    for t in [rad,-rad,1j*rad,rad/2*(1+1j)]:
        e,R=np.linalg.eig(H+t*z*.5)
        R=R[:,np.argsort(e.real)[v]]
        R/=np.sqrt(np.sum(R*R,axis=0))
        R*=np.sign(np.diag(A.T@R).real)
        assert norm(A-R)<4*N*abs(t)/gap
        assert norm(R.T@R-np.eye(N))<1.e-10
        assert norm(R.T@(H+t*z*.5)@R-np.diag((e[np.argsort(e.real)])[v]))<1.e-9
        if np.imag(t)==0:
            S=R@P
            assert norm(A.T@S-P)<4*N*abs(t)/gap
    # Signed-permutation rigidity at a one-site radius.
    P0=np.diag(np.where((s[:,0]==1)&(s[:,1]==-1),1.,-1.))
    for W in [P,P0,np.eye(N)]:
        for i in range(n):
            I=list(range(max(0,i-1),min(n,i+2)))
            for f in [X,Z]:
                B=W.T@embed(f,i,n)@W
                err=norm(B-pe(B,I))
                if W is P0: assert err<1.e-10
                assert err<1.e-10 or err>=.5
    print("complex spectral charts, column alignment and discrete support passed")

def interpolation():
    rng=np.random.default_rng(9345)
    for n in [2,3,7,12]:
        x=rng.uniform(-1.,1.,size=n)
        for m in range(1,9):
            A=rng.normal(size=(m+1,4,4))
            good=rng.uniform(.1,.9)
            # Radial density (t^(n-1)) versus ordinary linear fraction.
            q=1-(1-good)**n
            assert good>=q/n-1.e-13
            dist=q/(4*n*m)
            t=1-good+dist*np.arange(m+1)
            v=np.vander(t,N=m+1,increasing=True)
            f=np.einsum("ab,bij->aij",v,A)
            b=max(norm(a) for a in f)
            assert norm(A[0])<=(m+1)*b*(4*n*m/q)**m
            for w in range(1,m):
                coeff=factorial(w)
                grid=np.arange(m+1)/m
                vals=np.einsum("ab,bij->aij",np.vander(grid,N=m+1,increasing=True),A)
                maxval=max(norm(a) for a in vals)
                assert norm(coeff*A[w])<=coeff*maxval*(m+1)*(2*m)**m
    print("line density and interpolation bounds passed")

def exponents():
    for k in [0,1,10,10000]:
        K=100.
        s=1.e-14/(1+k)**3
        for w in [1.e32*(k+1)**3,1.e40*(k+1)**3]:
            a=s*w; L=w/(16*K)
            m=ceil(L/a)
            assert 10*k*a<L/1000 and a>1.e6
            assert m*a>=L
            assert -L/96+4*k*a < -L/128
            assert -L/128+5*k*a+7*L/4096+7*log(4) < -L/4096
            for n in [max(10000.,1000.*(m+2)),1.e6*m]:
                z=1.e-10/m
                assert m*(log(2000*n*m)+2*z*n) < L*n*(1/64-1/96)
                assert (m+1)*(log(10*n)-2*a*n)+k*log(n) < -L*n
                assert log(n)<a*n/10
    print("cube, Cauchy and weighted-derivative exponents passed")

if __name__=='__main__':
    signed()
    interpolation()
    exponents()
