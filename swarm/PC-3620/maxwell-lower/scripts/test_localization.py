"""Checks for chunk counts, adaptive bins, two-label comparisons, and local exclusion.
Small scale analogues of the inequalities, not the very large medium."""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from itertools import product
from scipy.optimize import root
rng=np.random.default_rng(9066)
def chunks():
    # Compare full vs decoupled Dirichlet forms by removing grid points.
    a=.05;h=.35
    diff=0;u=0.; nex=0
    L=122
    for _ in range(32):
        mu=rng.uniform(.9,2.2); pieces=6; n=(L+1)*pieces-1
        offsets=rng.uniform(-a/4,a/4,pieces)
        parts=rng.uniform(-a/5,a/5,(pieces,L)) +offsets[:,None]
        cs=np.arange(pieces)[:,None]
        osc=a*np.cos(2*(1.22+.5*offsets[:,None])*np.arange(L)*h+cs)/2
        V=np.zeros(n+1);V.reshape(pieces,L+1)[:,:-1]=parts+osc
        def lev(v):
            return eigh_tridiagonal(2/h**2-mu*v,-np.ones(len(v)-1)/h**2,eigvals_only=True,select='v',select_range=(-.3,1.8))
        full=lev(V[:-1])
        sub=np.sort(np.concatenate([lev(q) for q in parts+osc]))
        plain=np.sort(np.concatenate([lev(q) for q in parts]))
        for e in np.linspace(-.1,1.,100):
            d=(full<=e).sum()-(sub<=e).sum()
            assert 0<=d<=pieces-1
            diff=max(diff,d)
        j=min(len(sub),len(plain))
        u=max(u,max(abs(sub[:j]-plain[:j])/(a*np.sqrt(np.maximum(a,sub[:j])))))
        # Shifted counts compared with the exact elementary uniform probability
        energies=lev(parts[0]-offsets[0]); center=.016; w=.0003
        y=energies-center
        P=np.clip(np.minimum(y+w,mu*a/4)-np.maximum(y-w,-mu*a/4),0,None)/(mu*a/2)
        X=rng.uniform(-a/4,a/4,10000)
        rr=(abs(y[:,None]-mu*X)<w).sum(0)
        nex=max(nex,abs(rr.mean()-sum(P)))
        assert max(P)<=4*w/(a*mu)+1e-12
    print('Dirichlet cuts max count difference',diff,'bound',pieces-1)
    print('oscillatory energy shift / (a sqrt(d)) max',u,'max shift probability error',nex)
    assert u<10 and nex<.03

def adaptive():
    for a in [.04,.015,.006,.002]:
        def w(t):return a*np.sqrt(np.maximum(a,abs(1.-t)))
        T=[.29]
        while T[-1]<1.:T.append(T[-1]+w(T[-1])/3)
        T=np.array(T);O=rng.uniform(-a/5,a/5,len(T))
        maxc=0;gap=0
        for t in np.linspace(.302,1.,320):
            maxc=max(maxc,(abs(T+O-t)<2*w(T)).sum())
            gap=max(gap,np.min(abs(T-t)/w(T)))
        # Sorted low-momentum array with a range of independent bottom shifts.
        S=int(1/a**2);   # divide all counts by S^2
        y=np.sort((np.arange(S)/S)**2 +rng.uniform(-a/4,a/4,S))
        worst=0.
        for D in np.geomspace(a, .28,12):
            x=np.arange(0,1.,1/1500)**2 *D
            upper=np.searchsorted(y,D-x+w(1-D),side='right')
            lower=np.searchsorted(y,D-x-w(1-D),side='left')
            worst=max(worst, (upper-lower).mean()/S/a)
        print('a',a,'slots*a %.3f, cost*a^2 %.3f, nearby slots %d, coverage error %.3f, pair fraction/a %.3f'%
              (len(T)*a,np.sum(1/w(T))*a**2,maxc,gap,worst))
        assert gap<.4 and worst<20 and len(T)*a<15
def twins():
    # Use signed parameter C>0 and labels f_i=rho_i/mu + q_i.
    a=.0005;g=1e-8
    worst=[0,0,0];wres=0;cases=[0,0,0]
    geometry=0
    for _ in range(12000):
        c=rng.choice([rng.uniform(.05,.95),10.**rng.uniform(-6,-1),1-10.**rng.uniform(-6,-1)])
        u=rng.choice([rng.uniform(.0,.5),rng.uniform(.0,.003),rng.uniform(.497,.50)])
        l=1.; mu=np.array([l+c,l-c,c]); f=np.array([u,1-u,1-2*u]); t=f*mu
        omit=np.argmax(t); b=rng.uniform(-a,a,3)
        if t[omit]>.99:
            if omit==0: m,m0,ms=2,2,1
            if omit==1: m,m0,ms=1,0,1
            if omit==2: m,m0,ms=1,0,2
            y=[2,0,0][omit]; x=[1,2,1][omit]
            d=max(a,1-t[omit])
            geometry=max(geometry,max(abs(m-mu[omit]),abs(ms-mu[y]),mu[x])/d)
        rho=(f-b)*mu
        L=l+rng.uniform(-g,g);er=rng.uniform(-g,g,3)
        def residual(z):
            C,U=z
            return np.delete(rho/(L+C,L-C,C)+b-np.array([U,1-U,1-2*U])-er,omit)
        r=root(residual,(c,u),tol=1e-13)
        if max(abs(r.fun))>1e-9:continue
        C,U=r.x
        if not 0<C<L:continue
        E=np.array([(L+C)*U,(L-C)*(1-U),C*(1-2*U)])[omit]
        worst[omit]=max(worst[omit],abs(C-c)/g)
        wres=max(wres,abs(E-t[omit])/g)
        cases[omit]+=1
    print('two-label tests X,Y,C',cases,'max change in C/g',worst,'target t/g',wres)
    print('endpoint coupling deviation / d',geometry)
    assert min(cases)>50 and max(worst)<1e3 and wres<1e4 and geometry<20
def local():
    # The 2-outcome case of the union and induction estimate using exact
    # probabilities for a small product set. Bad if three adjacent symbols are 0.
    words=np.array(list(product(range(3),repeat=8)))
    bad=np.column_stack([np.all(words[:,i:i+3]==0,axis=1) for i in range(6)])
    weights=2*bad.mean(0)
    worst=0.
    for i in range(6):
        for S in product(range(2),repeat=6):
            if S[i]:continue
            B=~np.any(bad[:,np.array(S,dtype=bool)],axis=1)
            worst=max(worst,bad[B,i].mean()/weights[i])
    print('local avoidance: max conditional probability/weight',worst,'probability all avoided',np.mean(~np.any(bad,axis=1)))
    assert worst<=1 and max(weights)*4<.5
if __name__=='__main__':
    chunks();adaptive();twins();local()
