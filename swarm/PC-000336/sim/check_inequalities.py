"""Independent finite cases of the Schur truncation and counting bounds."""
import numpy as np
import scipy.linalg as la
from scipy.integrate import quad
from scan import WIDTHS,CENTER,KAPPA
rng=np.random.default_rng(17654)
def cm(*dims):
    return rng.normal(size=dims)+1j*rng.normal(size=dims)
def sym(n):
    a=cm(n,n)
    return (a+a.T.conj())/2
def op(a):
    return np.max(np.abs(la.eigvalsh(a)))
def t(a):
    return a.conj().T
def norm(a):
    return la.norm(a,2)
def schur(M,b):
    top=M[:b,:b]
    R=la.solve(M[b:,b:],M[b:,:b])
    return top-M[:b,b:]@R,R
def accelerated():
    ratios=np.zeros(6)
    for j in range(256):
        n,m,b=24,14,5
        X=sym(n)
        X=X/op(X)*rng.uniform(.3,.65)
        d=rng.uniform(.3,1,n)
        Q=d[:,None]*X*d[None,:]
        q=op(X)
        assert op(Q)<=q
        Y=cm(n,m)/10
        exact=t(Y)@la.solve(np.eye(n)-Q,Y)
        k=rng.integers(1,6)
        R=Y
        S=Y.copy()
        for l in range(1,k):
            R=Q@R
            S+=R
        T=Q@R
        est=t(Y)@S+t(S)@T
        ratio1=norm(est-exact)/(la.norm(T)**2/(1-q))
        ratio2=norm(t(Y)@S-exact)/(norm(Y)*la.norm(T)/(1-q))
        # signed Schur amplification. Keep the other retained block invertible.
        A=sym(m)/6
        A[b:,b:]+=np.diag(1.5*np.sign(rng.normal(size=m-b)))
        Z,R=schur(A,b)
        e=la.svdvals(A[b:,b:])[-1]*.05
        E=sym(m)
        E*=e/op(E)
        Z2,_=schur(A+E,b)
        ratio3=norm(Z2-Z)/(e*(1+la.norm(R)**2)/.95)
        # exact count at arbitrary padded thresholds
        G=rng.uniform(.03,.25,n)
        D=-np.diag(G)+np.sqrt(G)[:,None]*Q*np.sqrt(G)[None,:]
        beta=(1-q)*min(G)
        assert max(la.eigvalsh(D))<=-beta
        A=sym(m)*.001
        B=cm(n,m)*.0003
        Y=la.solve(D,B)
        lam,Z=la.eigh(A-t(B)@Y,np.eye(m)+t(Y)@Y)
        W=Y@Z
        assert norm(t(W)@W+t(Z)@Z-np.eye(m))<3e-13
        H=np.block([[A,t(B)],[B,D]])
        V=np.block([[Z,np.zeros((m,n))],[-W,np.eye(n)]])
        delta=rng.uniform(.1,.6)*beta
        hi,lo=delta,-delta
        for sig in [hi,lo]:
            F=t(V)@(H-sig*np.eye(m+n))@V
            F0=np.block([[np.diag(lam-sig),sig*t(W)],[sig*W,D-sig*np.eye(n)]])
            assert norm(F-F0)<1e-12
            R,_=schur(F,m)
            damp=sig**2*norm(W)**2/(beta-abs(sig))
            val=la.eigvalsh(R)
            shift=val-lam+sig
            assert np.min(shift)>-1e-12
            ratio4=max(shift)/damp
            assert (val>0).sum()==(la.eigvalsh(H)>sig).sum()
            if min(abs(lam-sig))>damp:
                assert (lam>sig).sum()==(val>0).sum()
            ratios=np.maximum(ratios,[ratio1,ratio2,ratio3,ratio4,op(Q)/q,beta/-max(la.eigvalsh(D))])
    assert max(ratios)<=1
    print('maximum ratios in 256 tests of series, amplification, inertia, q and sep')
    print(ratios)
def laws():
    c,k=CENTER,KAPPA
    for w in WIDTHS:
        points=[-abs(w-k),abs(w-k)]
        def prob(x):return max(0.,min(2*w,2*k,w+k-abs(x)))/(4*w*k)
        a=quad(prob,-w-k,w+k,points=points)[0]
        b=quad(lambda x:prob(x)*x*x,-w-k,w+k,points=points)[0]
        assert abs(a-1)<1e-11 and abs(b-(w*w+k*k)/3)<1.e-12
        for x in [c-k,c,c+k]:
            mu=np.log((x+w)/(x-w))/(2*w)
            var=1/(x*x-w*w)-mu**2
            assert abs(quad(lambda y:(1/(x+w*y)-mu)**2,-1,1)[0]/2-var)<1e-11
            assert c-w-k>.125
        print('inverse halfwidth, sd, amplitude sd at s=0',w,w/np.sqrt(3),
            (1/(c*c-w*w)-(np.log((c+w)/(c-w))/(2*w))**2)**.5)
    for p in [1e-21,1.e-5,.006]:
        for P in range(2,25):
            prob=-np.expm1((P**3-1)*np.log1p(-p))
            assert prob<=(P**3-1)*p*(1+1.e-13)
    print('dilute probability tests passed')
if __name__=='__main__':
    accelerated()
    laws()
