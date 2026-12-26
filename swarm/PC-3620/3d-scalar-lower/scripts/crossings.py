"""Tests of the general upper bound via on-shell quadratic pencils.
Run from submission using python3 scripts/crossings.py (NumPy and SciPy).
"""
import numpy as np
from math import pi, sqrt
from scipy.linalg import eig,eigh
from scipy.integrate import quad


def frame(p,V,d):
    # [0 I; -D -B] has the roots of D + u B + u^2 I.
    n=len(p)
    B=2*p[:,0]
    I=np.eye(n)
    D=np.diag(np.sum(p**2,axis=1)-1.)+d*V
    assert np.max(eigh(D+np.diag(-.25*B+1/16),eigvals_only=True))<0
    assert np.min(eigh(D+np.diag(.25*B+1/16),eigvals_only=True))>0
    roots,W=eig(np.block([[0*I,I],[-D,-np.diag(B)]]))
    ix=(roots.real>=-.25)&(roots.real<=.25)
    assert ix.sum()==n and np.max(abs(roots[ix].imag))<1.e-10
    x=roots[ix].real
    X=W[:n,ix]
    # Group equal roots, then normalize their eigenspaces.
    order=np.argsort(x)
    X=X[:,order]; x=x[order]
    first=0
    while first<n:
        i=first
        while i<n and x[i]-x[first]<1.e-10:
            i+=1
        Y=X[:,first:i]
        G=Y.conj().T@((B+2*x[first])[:,None]*Y)
        X[:,first:i]=Y@np.linalg.inv(np.linalg.cholesky(G).conj().T)
        first=i
    residual=np.max(abs(D@X+B[:,None]*X*x+X*x**2))
    assert residual<1.e-9
    gram=X.conj().T@X
    ident=X.conj().T@(B[:,None]*X)+gram*(x+x[:,None])
    assert np.max(abs(ident-I))<2.e-8
    vals=eigh(gram,eigvals_only=True)
    assert vals.min()>=1/2.9-1.e-10 and vals.max()<=1/1.1+1.e-10
    fmax=0.
    nc=int(np.ceil(1/d))
    bins=np.linspace(-.25,.25,nc+1)
    for l,r in zip(bins[:-1],bins[1:]):
        v=(l+r)*.5
        y=X[:,(x>=l)&(x<r)]
        if not y.size:continue
        s=(np.sum(p**2,axis=1)-1+B*v+v*v)/d
        size=np.linalg.norm(y*np.sqrt(1+s*s)[:,None],2)**2
        assert size<=4
        fmax=max(size,fmax)
    return x,X,[residual,vals.min(),vals.max(),fmax]


def example(n,d,mode):
    rng=np.random.default_rng(n+mode+15)
    e=np.array([1.,0,0])
    p=rng.standard_normal((n,3))
    p=e+.2*(rng.random((n,1)))**(1/3)*p/np.linalg.norm(p,axis=1)[:,None]
    if mode==0:
        p[::2]=e
    nout=2*n
    y=rng.standard_normal((nout,3))
    y=y/np.linalg.norm(y,axis=1)[:,None]
    y=y[np.linalg.norm(y-e,axis=1)>.2]
    P=np.vstack((p,y))
    nall=len(P)
    W=rng.standard_normal((nall,nall))+1j*rng.standard_normal((nall,nall))
    W=W+W.conj().T
    W=W/np.linalg.norm(W,2)
    if mode==0:W*=0.
    x,X,stats=frame(p,W[:n,:n],d)
    chi=np.maximum(0,1-5*np.linalg.norm(P-e,axis=1))
    A=(W*chi-chi[:,None]*W)[:,:n]
    corrected=[]
    m=0.
    for u,v in zip(x,X.T):
        r=np.sum((P+u*e)**2,axis=1)-1
        F=d*d/(r*r+d*d); G=r/(r*r+d*d)
        v0=np.r_[v,np.zeros(nall-n)]
        b=A@v
        m+=np.vdot(b,F*b).real
        z=chi*v0-d*G*b
        res=r*z+d*(W@z)
        predicted=d*F*b-d*d*(W@(G*b))
        assert np.linalg.norm(res-predicted)<1.e-8
        assert np.linalg.norm(res)<sqrt(2)*d*np.sqrt(np.vdot(b,F*b).real)+1.e-8
        assert np.linalg.norm(z)+1.e-9>=np.linalg.norm(chi*v0)-np.sqrt(np.vdot(b,F*b).real)
        if np.linalg.norm(z)>1.e-12:corrected.append(np.linalg.norm(res)/np.linalg.norm(z))
    nc=int(np.ceil(1/d))
    Mb=0.
    for u0 in (np.arange(nc)+.5)*.5/nc-.25:
        r=np.sum((P+u0*e)**2,axis=1)-1
        F=1/(1+(r/d)**2)
        Mb+=12*np.sum(F[:,None]*abs(A)**2*F[None,:n])
    den=np.linalg.norm(chi[:n,None]*X)**2
    assert m<=Mb+1.e-10
    assert den>=np.sum(chi**2)/2.9
    print(f'n={n:3d} delta={d:.3g} mode={mode} '+
          'frame residual/eigs/weighted='+','.join(f'{v:.4g}' for v in stats)+
          f'  M/Mbound={m/max(Mb,1.e-18):.5g} best residual={min(corrected):.5g}')


def angular_test(d,Q):
    # Radial integration with exact angular integral. Uses r=sqrt(1+d tan(t)).
    def f(t):
        r=sqrt(max(0.,1+d*np.tan(t)))
        return (np.arctan(((r+Q)**2-1)/d)-np.arctan(((r-Q)**2-1)/d))
    lo,hi=np.arctan(-1/d),pi/2
    ps=[np.arctan(((1+s*Q)**2-1)/d) for s in [1,-1]]
    val=quad(f,lo,hi,points=ps,epsabs=1.e-9,limit=500)[0]*pi*d*d/(2*Q)
    bound=pi**3*d*d/(2*Q)
    assert 0<val<bound and min(1.,(5*Q)**2)/Q<=5.+1.e-12
    return val/bound


def constants():
    # Variation of the output weight in one bin.
    worst=0.
    for d in (.05,.03,.01,.001,.0001):
        x=np.r_[np.linspace(0.,5.,60001),1+d*np.linspace(-20,20,40001)]
        for y in (-.25,.25):
            ratio=(1+(((x+y*d)**2-1)/d)**2)/(1+((x*x-1)/d)**2)
            worst=max(worst,ratio.max())
        assert int(np.ceil(1/d))*d<=1.1
        weights=[angular_test(d,q) for q in (.05,.2,.8,1.8,2.,2.05,3.)]
        print(f'delta={d:g} angular integral ratios',np.round(weights,7))
    assert worst<3
    den=4*pi*.2**3/(3*10*2.9)
    F=(1+(1+2.9/4)**2)/1.1
    m=1.1*12*5*pi**3/2
    print(f'F factor={F:.6g} output max ratio={worst:.6g} D lower={den:.8g} M/delta upper={m:.9g} RMS={sqrt(m/den):.6g}')
    assert F<=4 and sqrt(m/den)<1000.
    cut=(2*1000.)**-2
    assert 4*sqrt(2)*1000/(1-cut)<8000 and 4/sqrt(cut)<=8000
    print('small/large delta constants',4*sqrt(2)*1000/(1-cut),4/sqrt(cut))


if __name__=='__main__':
    for mode in (0,1,2):
        for n,d in [(5,.05),(16,.025),(50,.009),(70,.001)]:
            example(n,d,mode)
    constants()
