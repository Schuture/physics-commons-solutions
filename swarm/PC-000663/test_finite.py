"""Tests for even Fourier interpolation, omission accounting and shell exponents."""
import numpy as np
from math import log,exp,ceil,floor,sqrt,log2
from scipy.linalg import expm
from test_chain import spins,hamiltonian,norm

rng=np.random.default_rng(17550)

def entropy(p): return -p*log(p)-(1-p)*log(1-p)
def signs():
    # one core spin and ten spectators, a ball of radius one for this test
    m=10;z=spins(m);n=2**m
    w=np.count_nonzero(z<0,axis=1)
    B=np.flatnonzero((w<=1)|(w>=m-1))
    T=np.flatnonzero((w<m/4)|(w>3*m/4))
    H=(-1.)**((z<0).astype(int)@(z<0).astype(int).T)
    L=H[:,T]@H[B,:][:,T].T/n
    assert np.max(np.abs(L[B]).sum(axis=1))<1
    g=rng.uniform(-1.,1.,size=(2,len(B)//2))
    g=np.c_[g,g[::-1,::-1]]
    f=np.linalg.solve(np.eye(len(B))-L[B],g.T)
    h=-L@f
    h[B]+=f
    assert np.max(abs(h[B]-g.T))<5.e-14
    assert np.max(abs(h-h[::-1,::-1]))<5.e-14
    assert np.max(abs(h))<2
    coef=H@h@np.array([[1.,1.],[1.,-1.]])/(2*n)
    assert np.max(abs(coef[T]))<1.e-13
    parity=(w[:,None]+np.arange(2)[None,:])%2
    assert np.max(abs(coef[parity!=0]))<1.e-13
    print("even interpolation, degrees, max extension",m,len(B),len(T),round(np.max(abs(h)),6))
    a=log(2)-entropy(1./128)-entropy(1./4)
    assert a>.08
    for k in (500,1000,5000):
        assert 4*exp(-a*k)<exp(-.07*k)
    print("entropy margin",round(a,7))
    # Testing against simultaneous sign reversal at the Hamiltonian level
    n=6
    h0=rng.normal(size=n)
    D=np.diag(spins(n)[:,[0,2,3,4]].prod(axis=1)*.03)
    H=hamiltonian(h0)[0]+D
    G=hamiltonian(-h0)[0]+D
    assert norm(G-H[::-1,::-1])<1.e-13
    assert norm(H-np.diag(np.diag(H))-hamiltonian(h0)[0]+np.diag(np.diag(hamiltonian(h0)[0])))<1.e-13

def omission():
    # Use faster growth on this small grid to exercise both cases.
    def M(l):return 10+int(np.exp(np.sqrt(l/5)))
    count=0
    for n in range(4,70):
        starts=set()
        for l in (4,8,16,32,64):
            if l>n:continue
            for s in range(-100,101):
                if min(abs(s),abs(s+l-1))>M(l) and s*(s+l-1)>0:continue
                for t in range(s+l-n,s+1):
                    assert min(abs(t),abs(t+n-1))<=n+M(n)
                    starts.add(t)
        assert len(starts)<=2*M(n)+2*n+1
        count+=len(starts)
    print("intervals near omitted terms",count)
    # detour to a truncated witness bound
    K=100.
    for e in (1.e-50,1.e-110):
        alpha=.01/log(100/e)
        assert (e/100)**alpha>.98
        for logx in (100,500,5000,50000,5.e6):
            u=alpha*logx
            if u>20:
                assert exp(.5*u)+logx<.1*exp(u+alpha*log(e/8))
    # corresponding constants with the logarithmic factors kept separately
    for d in [2**k for k in range(14,28)]:
        assert (1+100*K)*2*1.e-14*d<d
        assert 4*1.1*d<5*d
        assert ceil(4.1*d)<8*d
        assert (.5-.125-1/5000)*d-2>d/5
    print("profiles and coverage passed")

def tails():
    # dyadic rounding, length budget, inverse-direction costs
    K=100
    for t in (1.e9,1.e12):
        lam=t/(16*K)
        for L in (50001.,90000.,1.e7):
            l=2**floor(log2(L))
            m=l-ceil(.12*L)-ceil(.01*L)
            assert m>=.7*l and m/4>l/6
            assert (.1*L+.5*l)*t+l*log(8)+log(4)<L*t
            assert lam*m/512>t*L*1.e-34/100
        for d in (10000,1000000):
            assert ((3*d+10*d)*log(2)/2-lam*d/5+lam*d/100)<-lam*d/10
            assert 40*d*log(2)+1.e-10*t*3*d-lam*d/100<-lam*d/200
    # product comparison for a charged perturbation of a two-arm system
    n=6; ss=spins(n)
    H=hamiltonian(rng.uniform(-2,2,n))[0]
    A=np.diag(ss[:,0])
    Q=np.diag(ss[:,1:5].prod(axis=1))*1.e-4
    x=expm(2.3j*H)
    y=expm(2.3j*(H+Q))
    assert norm(x@A@x.conj().T-y@A@y.conj().T)<=4.6*norm(Q)+1.e-12
    assert norm((H+Q)@np.diag(ss.sum(axis=1))-np.diag(ss.sum(axis=1))@(H+Q))<1.e-14
    print("interpolation costs, shell entropy, tail and charge checks passed")

if __name__=="__main__":
    signs()
    omission()
    tails()

