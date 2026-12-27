"""Two wells at positive frequency, exact sectors and support estimates."""
import numpy as np
from scipy.linalg import eigh, eigh_tridiagonal, solve_banded
from scipy.optimize import brentq
from scipy.special import comb
from test_chain import spins,hamiltonian,norm
from math import log,ceil

def band(K):
    n=len(K)
    c=np.zeros((3,n))
    c[1]=np.diag(K)
    c[0,1:]=np.diag(K,1)
    c[2,:-1]=np.diag(K,-1)
    return c

def mono(h):
    n=len(h)
    K=.5*np.diag(np.ones(n-1),1)
    K+=K.T.copy()
    K[np.diag_indices(n)]=h-1
    K[0,0]+=.5;K[-1,-1]+=.5
    return K

def stopping(E,h,w):
    a=0.; t=.5
    for d,z in enumerate(h,start=2):
        a=E-z+1-(.25/a if d>2 else 0)
        assert a>.5
        t=t/(2*a)
        if t<=w/100.:
            K=mono(np.r_[0.,h[:d-1],0.])[1:-1,1:-1]
            y=np.linalg.slogdet(E*np.eye(d-1)-K)
            assert y[0]>0 and abs(log(t)+d*log(2.)+y[1])<5.e-10
            return d,t
    raise ValueError("barrier too short")

def wells(W,w,eta,beta,E,h,p,d,t):
    q=p+d; n=len(h)
    K=mono(h)
    J=np.array([p,q])
    keep=np.delete(np.arange(n),J)
    M=K[np.ix_(keep,keep)]
    V=K[np.ix_(keep,J)]
    B=band(M)
    assert np.max(eigh_tridiagonal(B[1],B[0,1:],eigvals_only=True))<E
    def sigma(z):
        R=-B.copy(); R[1]+=z
        A=solve_banded((1,1),R,V)
        return V.T@A
    assert abs(t-sigma(E)[0,1])<1.e-11
    assert np.max(np.abs(sigma(E+4*w)[0,1]/t-1))<.5
    a=E+1.-sigma(E)[0,0]
    b=lambda v:E+v+1.-sigma(E+v)[1,1]
    assert beta<a<W and beta<b(w/3)<b(3*w)<W
    def actual(v,ret=False):
        K[p,p]=a-1; K[q,q]=b(v)-1
        H=band(K)
        vals,Z=eigh_tridiagonal(H[1],H[0,1:],select='i',select_range=(n-2,n-1))
        assert E-2*t-2.e-12<=vals[0]<=E+1.e-12
        assert E+v-2.e-12<=vals[1]<=E+v+2*t+1.e-12
        if ret: return vals,Z
        return vals[1]-vals[0]
    def root(z):
        return brentq(lambda v:actual(v)-z,w/3,3*w,xtol=1.e-14)
    vl=root(w+eta/4); vr=root(w+3*eta/4)
    assert vr>vl and b(vr)-b(vl)>=.49*eta
    v=root(w+eta/2)
    vals,Z=actual(v,True)
    Z=Z*np.sign(Z[q])
    assert np.max(np.linalg.norm(K@Z-Z*vals,axis=0))<2.e-10
    assert np.min(abs(Z[J]))>1.e-7
    X=np.arange(n)-p
    A=2*Z[p,0]*Z[p,1]
    m=(Z.T@(Z*X[:,None]))[0,1]
    right=X>d/2
    rem=Z[right,0]@Z[right,1]
    assert m>0 and rem>0 and abs(m-d*rem)<max(2.,d*abs(rem))
    # Energy polarization at one particle. K minus the shifted site fields
    # is the sum of relative bond matrices L_i.
    D=np.diag(X)
    Y=np.diag(np.diag(K)*X)
    Y[1:, :-1][np.diag_indices(n-1)]=.5*X[:-1]  # correct diagonal below
    Y[:-1, 1:][np.diag_indices(n-1)]=.5*X[:-1]
    Y[np.arange(1,n),np.arange(1,n)]+=.5
    err=Y-(K@D+D@K)/2.
    assert abs((Z.T@Y@Z)[0,1]-m*np.mean(vals))<1.001
    assert np.max(abs(err).sum(axis=1))<=1.+1.e-9
    assert abs((Z.T@(K@D-D@K)@Z)[0,1]-(vals[0]-vals[1])*m)<1.e-9
    print("W %.2g omega %.2g d %d coupling/omega %.5g |Z_p| %.5g X/d %.5g energy/d %.5g"%
        (W,w,d,t/w,abs(A),m/d,abs((Z.T@Y@Z)[0,1])/d))

def doublets():
    rng=np.random.default_rng(551001)
    for W in [.5,1.5,6.,30.,90.]:
        if W>=10:
            beta=0.
            E=.6*W
            low=-W
        else:
            beta=.25*W
            c=.01*min(1.,W*W)
            E=beta+1.5*c
            low=beta-c
        for w in [1.e-5,1.e-7]:
            L=550
            h=rng.uniform(low,beta,2*L+1)
            p=L
            d,t=stopping(E,h[p+1:],w)
            assert d<L/2
            wells(W,w,w/3,beta,E,h,p,d,t)

def project():
    rng=np.random.default_rng(55101)
    n=8; s=spins(n); m=s.sum(axis=1)==0
    states=s[m]
    N=len(states)
    H=hamiltonian(rng.uniform(-1.,1.,n))[0][np.ix_(m,m)]
    E,U=eigh(H)
    J=1j*(H@np.diag(states@np.arange(n))-np.diag(states@np.arange(n))@H)
    # Spectral filter on a strictly positive band [1,2].
    M=U.T@J@U; G=E[:,None]-E[None,:]
    F=U@(M*((1<G)&(G<2)))@U.T
    vecs=[]
    for start in (0,3):
        # disjoint 3-site windows, their one-up sector
        pair=np.linalg.qr(rng.normal(size=(3,2)))[0]
        psi=np.zeros((8,2))
        psi[[3,5,6]]=pair
        a=np.outer(psi[:,1],psi[:,0])
        Y=np.kron(np.eye(1<<start),np.kron(a,np.eye(1<<(n-3-start))))[np.ix_(m,m)]
        weight=comb(n-3,n//2-1)/N
        assert abs((Y*Y).sum()/N-weight)<1.e-12
        assert abs(np.vdot(Y,F)/N)<=weight*norm(F)+1.e-13
        vecs.append(Y/np.sqrt(weight))
        B=np.diag(states[:,start+3])
        assert abs(np.vdot(Y,B))<1.e-11
    assert abs(np.vdot(*vecs))<1.e-11
    q=sum(abs(np.vdot(A,F)/N)**2 for A in vecs)
    p=np.vdot(F,F).real/N
    assert 0.<q<=p
    print("balanced projection, two matrix elements %.7g <= spectral mass %.7g"%(q,p))

def tail():
    for eta in [1.e-1,1.e-2,1.e-4,1.e-7]:
        m=ceil(10*log(1/eta))
        T=32*m/eta
        # k(t) bounded by min(eta,1/t) min(1,8m/(eta*t))^m.
        h=2.*4.**(-m)*(1./m+T/(m-1))
        assert h<=eta**8
        print("eta %.1e T %.5g first moment tail upper %.5g"%(eta,T,h))
    for W in [1.e4,1.e8,1.e30]:
        for eta in [1.e-4,1.e-8]:
            lam=log(W)/1600.; b=lam/16.
            l=int(ceil(1.e6*log(1/eta)/log(W)))
            assert np.exp(-b*l)<=eta**32
            assert W**(-.5*l)<=eta**32
    print("two-strip buffer scaling inequalities passed")

if __name__=='__main__':
    doublets()
    project()
    tail()
