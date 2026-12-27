"""Small independent diagnostic cases. Numerical, no inputs to the proof."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent/"explore"))
from blocklp import coeff, calc, pairs
import numpy as np
from math import pi
from scipy.special import eval_gegenbauer,eval_legendre,roots_legendre

rng=np.random.default_rng(15765)
def gram(P,Q,p):
    # Centered product states of a generalized free field. Second is reflected.
    x,y=P
    a,b=Q
    def u(x,a):
        return np.sqrt(1-2*x@a+(x@x)*(a@a))
    norm=np.linalg.norm
    return (norm(x-y)*norm(a-b))**p*((u(x,a)*u(y,b))**(-p)+(u(x,b)*u(y,a))**(-p))
def mat(sets,t,p):
    return np.array([[gram(t*P,Q,p) for Q in sets] for P in sets])
sets=rng.normal(size=(12,2,3))
sets*=.72/np.linalg.norm(sets,axis=2).max()
I=np.eye(3)
for p in (1.,1.1,1.49):
    A=mat(sets,1,p)
    B=mat(sets,.6,p)
    eig=[np.linalg.eigvalsh(X)[0] for X in (A,B,A*.6**p-B)]
    assert min(eig)>0
    def d(P,Q,f,i):
        h=1.e-5
        return (gram(P+h*f(P,i),Q,p)-gram(P-h*f(P,i),Q,p))/(2*h)
    def special(Z,j):
        return np.array([2*z[j]*z-(z@z)*I[j] for z in Z])
    err=max(abs(d(P,Q,lambda z,i:I[i],j)-d(Q,P,special,j))
            for P in sets for Q in sets for j in range(3))
    assert err<2.e-8
    print(f"p={p:.2f} Gram, shrunken, contraction margin eigenvalues",*[f"{e:.5g}" for e in eig],
          f" P/K error {err:.3g}")
    # Divide H by 2*(4r)^p. Each level is now a single Gegenbauer polynomial.
    # Use angular quadrature to read its Legendre coefficients, subtract lower
    # families obtained by the recursion and check primary weights.
    x,w=roots_legendre(96)
    M=10
    other=[]
    free_massive=[]
    for n in range(M+1):
        trg=eval_gegenbauer(2*n,p,x)
        for j in range(0,2*n+1,2):
            fj=(j+.5)*np.dot(w,trg*eval_legendre(j,x))
            rem=fj-sum(a*bs.get((n-m,j),[0.])[0] for m,a,bs in other)
            assert rem>-1.e-9
            if j<2*n: free_massive.append(abs(rem))
            other.append((n,rem,coeff(j,np.array([p+2*n]),M-n)))
    if p==1:
        assert max(free_massive)<1.e-9
    # Reassemble and compare on a radius not used in the quadrature.
    r=.22
    theta=np.arange(1.,9.)*pi/11
    x=np.cos(theta)
    exact=(4*r)**p*((1+2*r*x+r*r)**(-p)+(1-2*r*x+r*r)**(-p))
    app=sum(2*(4*r)**p*a*r**(2*(n+k))*b[0]*eval_legendre(j,x)
            for n,a,bs in other for (k,j),b in bs.items())
    miss=np.max(abs(app-exact))
    assert miss<3.e-11
    print(f"  reconstruction error {miss:.2g}, largest new primary below top spin {max(free_massive):.3g}")
    # Crossing test, all odd Taylor derivatives through order nine.
    r0=3-2*np.sqrt(2)
    k=9
    total=calc(0,[0],p,k)[0]
    for n in range(20):
        trg=eval_gegenbauer(2*n,p,np.cos(theta))
        x=roots_legendre(96)[0]
        for j in range(0,2*n+1,2):
            fj=(j+.5)*np.dot(w,eval_gegenbauer(2*n,p,x)*eval_legendre(j,x))
            total+=2*(4*r0)**p*r0**(2*n)*fj*calc(j,[p+2*n],p,k)[0]
    print(f"  residual of {len(total)} odd crossing coefficients {max(abs(total)):.2g}")
    assert max(abs(total))<5.e-9
# Matrix trace formula for the Casimir on two symmetric pairs.
err=0.
for theta in (.41,1.6,2.84):
    u=np.array([1.,0.,0.])
    v=np.array([np.cos(theta),np.sin(theta),0.])
    U=2*np.outer(u,u)-I
    V=2*np.outer(v,v)-I
    a,b=rng.normal(size=2)
    B=2*(a*I+b*np.array([[0,1,0],[-1,0,0],[0,0,0]]))
    for k in range(1,15):
        B=V@B.T@U
        exact=2*(1+2*np.cos(2*k*theta))*a+4*np.sin(2*k*theta)*b
        err=max(err,abs(np.trace(B)-exact))
assert err<1.e-11
print("maximum trace error",f"{err:.2g}")
# Projection to the spin l-1 channel used for the primary unitarity test.
for l in (2,4,6,8):
    def vector(x):
        z=x[0]+1j*x[1]
        return x*z**(l-1)-(x@x)*(l-1)*z**(l-2)*np.array([1.,1j,0.])/(2*l-1)
    x=np.array([.8,.4,.3])
    h=1.e-5
    D=np.array([(vector(x+h*u)-vector(x-h*u))/(2*h) for u in I])
    z=x*np.trace(D)-D@x
    assert np.max(abs(z-(l+1)*vector(x)))<2.e-8
    print(f"l={l} vector identity error {np.max(abs(z-(l+1)*vector(x))):.2g}")
