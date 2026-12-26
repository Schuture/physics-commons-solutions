"""Tests for CHANNELS.md. All comparisons are floating point.
One can run with OPENBLAS_NUM_THREADS=1 from submission.
"""
import numpy as np
from numpy.linalg import norm,eigh,eigvalsh,eigvals
from scipy.linalg import block_diag
from math import pi, sqrt
from scipy.integrate import quad
rng=np.random.default_rng(332181)

def adj(A):
    return A.conj().swapaxes(-1,-2)

def model(n,m,eta,twist):
    b=np.linspace(1.24,3.17,n)
    # enforce a repeated transverse energy
    if n>3:b[2]=b[1]
    X=rng.normal(size=(m,n,n))+1j*rng.normal(size=(m,n,n))
    X+=adj(X)
    X-=np.diag(X.mean(axis=0).diagonal())
    X*=eta/np.max(abs(eigvalsh(X)))
    if twist:
        S=np.exp(2j*pi*np.arange(n)/n)
        if n>3:S[2]=S[1]
    else:S=np.ones(n)+0j
    return b,X,S

def exps(t,b,X,S,L):
    # A stack of exactly soluble layers, vectorized in momentum.
    n=len(b)
    t=np.array(t).reshape(-1)
    h=L/len(X)
    u=(abs(t)+1.)[:,None]
    T=np.eye(2*n)+0j
    for x in X:
        w,A=eigh(np.diag(b)+x)
        v=np.sqrt(w-t[:,None]**2+0j)
        f=lambda a:(A*a[:,None,:])@adj(A)
        C=f(np.cosh(v*h))
        B=f(np.sinh(v*h)/v*u)
        D=f(np.sinh(v*h)*v/u)
        M=np.concatenate((np.concatenate((C,B),axis=2),np.concatenate((D,C),axis=2)),axis=1)
        T=M@T
    M=np.tile(S.conj(),2)[None,:,None]*T
    # Direct multiplier logs, descending
    E=np.sort(np.log(abs(eigvals(M))),axis=-1)[:,::-1]/L
    return E

def hermitian_bound(t,b,X,eta):
    # Hermitian part in the regularized variables. Its two blocks
    # after a fixed unitary are F and -F.
    D=b[None,:]-t[:,None]**2
    w=np.sqrt(np.maximum(eta,abs(D)))
    y=np.sqrt(D.clip(0.))
    l=.5*(w+D/w)
    K=X[None,:,:,:]/(2*np.sqrt(w[:,None,:,None]*w[:,None,None,:]))
    H=l[:,None,:,None]*np.eye(len(b))+K
    U=eigvalsh(H)
    top=np.sort(abs(U),axis=-1)[:,:,::-1]
    base=np.sum(l**3-y**3,axis=1)/3
    R=((top**3).sum(axis=-1).mean(axis=1)-np.sum(l**3,axis=1))/3
    T=2*np.sum(w[:,None,:,None]*abs(K)**2,axis=(2,3)).mean(axis=1)
    assert R.min()>-2.e-11
    assert (R<=5*T+1.e-10).all()
    assert (5*T<=2.5*eta*eta*np.sum(1/w,axis=1)+1.e-12).all()
    assert (base>=-1.e-10).all()
    return top,y,base,R,T

def integrated(n,m,eta,twist):
    b,X,S=model(n,m,eta,twist)
    L=.92
    print(f'n={n} layers={m} eta={eta} twist={twist}')
    # Short cells and weights avoid instability at large positive momentum.
    # Integrate through 11 successive possible Bragg orders.
    t=np.linspace(0,38.,38001)
    steps=1000
    v=np.vstack([exps(t0,b,X,S,L) for t0 in np.array_split(t,39)])
    assert np.max(abs(v+v[:,::-1]))<3.e-7
    gamma=v[:,:n]
    assert gamma.min()>-3.e-8
    g=np.cumsum(gamma[:,::-1],axis=1)
    ref=np.sqrt(np.maximum(b[None,:]-t[:,None]**2,0.))
    gr=np.cumsum(ref,axis=1)
    full=2*np.trapezoid(g,x=t,axis=0)/pi
    rhs=.5*np.cumsum(b)
    print('  truncated mass ratios',np.round(full/rhs,7))
    assert np.max(full/rhs)<1.0002 and full[-1]/rhs[-1]>.999
    assert (gamma.sum(axis=1)*t<=n*(b.max()+eta)/2+1.e-6).all()
    # Direct negative energy exponents and Poisson inequalities.
    for R in [1.,2.,4.,10.]:
        v0=exps([1j*R],b,X,S,L)[0,:n]
        y=np.cumsum(v0[::-1]-R)
        mass=2*np.trapezoid(g*(R/(pi*(R*R+t*t)))[:,None],x=t,axis=0)
        assert np.min(y-mass)>-3.e-4 and abs(y[-1]-mass[-1])<3.e-4
        gap=np.sqrt(R*R+b).sum()-v0.sum()
        assert -.0000001<gap<n*eta*eta
        print('  iR',R,'tail excesses',np.round(y-mass,7),'reference loss %.3g'%gap)
    # Scaled transfer over negative energies, only top n multipliers.
    for R in [60.,250.]:
        y=exps([1j*R],b,X,S,L)[0,:n]
        asym=R*np.cumsum(y[::-1]-R)
        assert (asym<=rhs+1.e-5).all()
        print('  asymptotic Ky Fan R=',R,'asymp minus diagonal',np.round(asym-rhs,6))
    ii=t<=4.
    H,Y,base,rem,T=hermitian_bound(t[ii],b,X,eta)
    top=np.cumsum(gamma[ii],axis=1)
    assert np.max(top-np.cumsum(H,axis=2).mean(axis=1))<1.e-6
    assert 2*np.trapezoid(base,t[ii])<2*n*eta**2
    assert 2*np.trapezoid(rem,t[ii])<20*n*eta**2
    assert np.max(rem/(5*T+1.e-14))<=1.
    print('  maximum weighted cubic remainder ratio %.5g'%np.max(rem/(5*T+1.e-14)))
    for A in np.linspace(.1,4,31):
        m0=(b>A).sum()
        if not m0:continue
        c=np.sqrt(np.maximum(A-t[ii]**2,0.))
        j=t[ii]**2<=A
        bound=m0*c+np.sum(np.maximum(H-c[:,None,None],0.),axis=2).mean(axis=1)
        assert (top[:,m0-1][j]<=bound[j]+1.e-6).all()
        eq=m0*c+np.sum(np.maximum(Y-c[:,None],0.),axis=1)
        assert np.max(abs(eq[j]-Y[j][:,-m0:].sum(axis=1)))<1.e-8
    # Compare the proposed threshold average with the bound.
    lo=1/(1+b)
    inc=np.maximum(0.,lo[None,:]-1/(1+t[:,None]**2))
    avg=2*np.trapezoid(np.sum(inc*gamma[:,::-1],axis=1),x=t)
    weighted=2*np.trapezoid((gr[:,-1]-g[:,-1])/(1+t*t),t)
    up=weighted+2*np.trapezoid(base+rem,t[ii])
    assert avg<up+.001 and up<=30*n*eta*eta
    print('  threshold average %.8g intermediate upper %.8g final %.8g'%(avg,up,30*n*eta*eta))

def trace_checks():
    from scipy.linalg import sqrtm
    worst=0.
    for _ in range(80):
        n=rng.integers(2,26)
        mat=rng.normal(size=(2,n,n))+1j*rng.normal(size=(2,n,n))
        A,K=mat+adj(mat)
        H=A+K
        def ff(M,g):
            w,v=eigh(M)
            return (v*g(w))@adj(v)
        p=lambda t:np.maximum(t,0.)**3/3
        D=ff(H,p)-ff(A,p)-ff(A,lambda t:np.maximum(t,0.)**2)@K
        upper=(ff(H,abs)+ff(A,abs))@K@K
        assert -1.e-8<np.trace(D).real<=np.trace(upper).real
        worst=max(worst,np.trace(D).real/np.trace(upper).real)
        I=np.eye(n)
        assert np.min(eigvalsh(sqrt(2)*(ff(A,abs)+norm(K,2)*I)-ff(H,abs)))>-1.e-8
    print('scalar and matrix Taylor maximum ratio',worst)

def scalar_checks():
    # Integrals over the whole line, using b>=1.
    for b in [1.,1.05,2.,5.,11.,12.]:
        res=2*quad(lambda x:1/sqrt(abs(x*x-b)),0,4,points=[sqrt(b)])[0]
        assert res<8
        for eta in [.001,.125,.25]:
            assert 2*(sqrt(b+eta)-sqrt(b-eta))<=4*eta
    for d in np.geomspace(1.e-8,1.e4,900):
        N=2*int(3/d)+1
        n=2*int(.25/d)+1
        assert N<=25*n
    for y in [.01,.1,1.,3.,4.,10.]:
        # residual of a Bloch multiplier is bounded using the form
        # estimate on its derivative
        if y<=1:
            assert y*y+2*y*sqrt(1.25+.03125+y*y)<5*y
        else:
            assert .03125<5*y
    print('threshold probability',1/3.125-1/3.5,'and integral and count tests passed')

if __name__=='__main__':
    trace_checks()
    scalar_checks()
    for n,m,e,t in [(3,3,.22,False),(4,5,.25,True),(5,4,.16,True)]:
        integrated(n,m,e,t)
