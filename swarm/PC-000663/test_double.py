"""Two resonant bonds. Multiprecision probes of the coefficient after local
diagonalization and finite-box controls for the annealed limit."""
from math import prod
from itertools import product,combinations
from fractions import Fraction
import numpy as np
import mpmath as mp
from scipy.integrate import quad
from scipy.linalg import eigh
from test_matching import matching,leading
from test_chain import spins,hamiltonian,hs,norm

def resonant(d,s,W):
    # Open chain [-1,d+1], with exterior control spins absent.
    x=[1,16,4,32,2,8,64][:d+1]
    n=d+3
    signs=[(*[1,-1],*s,1,-1)]
    k=sum(signs[0])
    S=list(t for t in product([1,-1],repeat=n) if sum(t)==k)
    y=mp.mpf('.77'); v=mp.mpf('2.137')
    h=[W*x[0]+y,*[W*t for t in x],W*x[-1]-v]
    N=len(S)
    H=mp.matrix(N)
    for i,t in enumerate(S):
        H[i,i]=sum(h[j]*t[j]/2 for j in range(n))+mp.mpf('.25')*sum(a*b for a,b in zip(t,t[1:]))
        for r in range(n-1):
            if t[r]!=t[r+1]:
                q=(*t[:r],t[r+1],t[r],*t[r+2:])
                H[i,S.index(q)]=mp.mpf('.5')
    E,U=mp.eigsy(H)
    # endpoint signs in oriented inside order. For the left dimer, the
    # Z_0 bias has detuning h_0-h_{-1}+(s_1-0)/2.
    u1=-y+mp.mpf('.5')*s[0]
    u2=v+mp.mpf('.5')*s[-1]
    il=[S.index((-a,a,*s,b,-b)) for a,b in product([1,-1],repeat=2)]
    gap=lambda u: mp.sqrt(1+u**2)
    z1=u1/gap(u1); z2=u2/gap(u2)
    def f(a,u,t):
        q=mp.sqrt((1+t*u/gap(u))/2)
        return q if a==1 else t/(2*gap(u)*q)
    target=float(leading(x,s))*z1*z2/W**(2*d-matching(s)-2)
    near=[]
    mixed=mp.mpf('0')
    assign={}
    for c,r in product([1,-1],repeat=2):
        C=mp.matrix([f(a,u1,c)*f(b,u2,r) for a,b in product([1,-1],repeat=2)])
        overlap=[abs(sum(C[l]*U[il[l],i] for l in range(4))) for i in range(N)]
        i=max(range(N),key=lambda i:overlap[i])
        near.append(overlap[i])
        mixed+=c*r*E[i]
        assign[c,r]=i
    assert len(set(assign.values()))==4
    assert min(near)>.995
    for c,r in product([1,-1],repeat=2):
        a=abs(sum(t[1]*U[i,assign[c,r]]*U[i,assign[-c,r]] for i,t in enumerate(S)))
        b=abs(sum(t[-2]*U[i,assign[c,r]]*U[i,assign[c,-r]] for i,t in enumerate(S)))
        assert abs(a-1/gap(u1))<5/W and abs(b-1/gap(u2))<5/W
    err=abs(mixed/target-1)
    return float(err),N

def upper():
    rng=np.random.default_rng(4884)
    for n in [4,5,6]:
        E,U=eigh(hamiltonian(rng.uniform(-6.,6.,n))[0])
        Z=[(U.T*i)@U for i in spins(n).T]
        A,B=Z[0],Z[-1]
        P,Q=np.diag(np.diag(A)),np.diag(np.diag(B))
        X,Y=A-P,B-Q
        a=hs(P@B-B@P)
        b=hs(Q@A-A@Q)
        trace=lambda A:np.trace(A).real/len(E)
        delta=E[:,None]-E[None,:]
        base=trace((np.eye(len(E))-P@P)@(np.eye(len(E))-Q@Q))
        assert abs(base-trace((np.eye(len(E))-P@P)@Y@Y))<1.e-12
        for T in [.1,10.,1.e5]:
            f=lambda u:np.exp(1j*u/2)*np.sinc(u/(2*np.pi))
            v=f(T*delta)
            assert abs(hs(X*v)**2-(np.sum(abs(v*A)**2)/len(E)-hs(P)**2))<1.e-12
            av=trace((X@X*v)@Y@Y)
            assert abs(av-base)<=8*hs(X*v)+1.e-12
            AA=A*np.exp(1j*T*delta)
            XX=AA-P
            l=hs(AA@B-B@AA)**2
            k=hs(XX@Y-Y@XX)**2
            assert abs(l-k)<=12*(a+b)+1.e-11
            assert k<=4*trace(XX@XX@Y@Y)+1.e-11
    # The dimer loss weights integrated over the detuning.
    f=lambda y: sum(.25/(1+(y+(r-s)/2)**2) for r,s in product([1,-1],repeat=2))
    val=quad(f,-np.inf,np.inf,epsabs=1.e-11)[0]
    assert abs(val-np.pi)<1.e-12
    print("squared commutator envelopes and integrated coefficient %.10g passed"%(val**2/2))

if __name__=='__main__':
    mp.mp.dps=60
    print("mpmath",mp.__version__)
    for s in [[1],[-1,-1],[1,-1],[1,1,1],[-1,1,1],[1,-1,-1,1]]:
        d=1+len(s)
        a,n=resonant(d,s,100)
        b,n=resonant(d,s,10000)
        assert a<.1 and b<a/50
        print("d %d, interior %s, dimension %d, errors %.5g %.5g"%(d,s,n,a,b))
    upper()
