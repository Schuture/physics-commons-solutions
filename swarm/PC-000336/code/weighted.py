"""Numerical checks for Theorem I. Small analogues only. The bounds use
the analytic proof, never the floating point tests."""
from math import log,pi,ceil,sqrt,exp
import numpy as np
import scipy.linalg as la
rng=np.random.default_rng(331216)

def gradients():
    # Smooth local field. div((I+A)u)=0 but div(q(I+A)u) need not vanish.
    # Weighted replacement E^#=qE+Pi[(e-1)qE] has a bounded full gradient.
    n=32
    xx=np.meshgrid(*(np.arange(n)/n,)*3,indexing='ij')
    x,y,z=[2*pi*v for v in xx]
    q=np.exp(.001*(np.sin(x)+np.cos(y-z)))
    # physical divergence-free flux
    b=np.stack([np.sin(y+z),np.cos(z-x),np.sin(y+x)])
    A=.15+.08*np.cos(y)*np.sin(x)*np.cos(z)
    E=b/(1+A)
    k=np.stack(np.meshgrid(*(np.fft.fftfreq(n,d=1/n),)*3,indexing='ij'))
    k2=(k*k).sum(axis=0)
    ft=lambda a:np.fft.fftn(a,axes=(-3,-2,-1),norm='ortho')
    mag=lambda a:np.sqrt(np.sum(np.abs(a)**2))
    def project(a):
        return k*(a*k).sum(axis=0)/np.maximum(1,k2)
    u=ft(q*E)
    v=ft(q*b)
    w=u+project(ft(q*E*A))
    trans=u-project(u)
    assert mag(w-u)<=mag(q*E*A)
    assert mag(project(w-v))<5.e-13
    a=mag(w*k2**.5)
    b2=mag(trans*k2**.5)**2+mag(project(v)*k2**.5)**2
    assert abs(a**2-b2)<1.e-8
    gq=.001*sqrt(3)
    assert mag((v*k).sum(axis=0))<=gq*mag(q*b)
    print('q, weighted gradient, curl/div identity, div loss',np.min(q),a,abs(a**2-b2),mag((v*k).sum(axis=0))/mag(q*b))
    # radial guide function cut on sphere motion, for weighted norm estimates
    for D in [1e-32,1e-42,1e-50]:
        hF=D**6
        kappa=D**3
        assert .41>sqrt(32**3*1e-8)+32*513*20*hF
        err=2*kappa+D*(1.2*D+10*hF+sqrt(600*hF))
        assert err<10*D**2
        assert 1e6*D**3+1e-15*D**2<1.e-14*D**2
        # error after constant cancellation
        e=10*D**2+10*hF
        assert 1.e4*hF+10*((2*kappa+10*hF)**2+e*(2*D+e))<=1.e6*D**3

def complex_weights():
    worst=0.
    for _ in range(1200):
        M=rng.normal(size=(3,3))
        M*=2/la.norm(M,2)
        s=.005*np.exp(2j*pi*rng.random())
        J=np.eye(3)+s*M
        Q=la.det(J)*la.inv(J)@la.inv(J).T
        worst=max(worst,la.norm(Q-np.eye(3),2)/abs(s))
    print('complex metric worst change per unit parameter',worst)
    assert worst<20
    # Schur and Jensen bound on an indefinite finite pencil with large kernel
    # using an analytic polynomial model in one parameter
    maxratio=0.
    crosses=0
    n=17
    k=7
    w=np.sort(np.r_[-rng.uniform(1,5,3),[0]*4,np.linspace(.65,1.45,k),[3.,4.,5.]])
    for _ in range(40):
        H=np.diag(w)
        m=rng.normal(size=(n,n));m=m+m.T
        m=m/la.norm(m,2)*8
        t=rng.uniform(-1.e-3,1.e-3)
        u=la.eigvalsh(H,np.eye(n)+t*m)[10]
        ind=np.flatnonzero((w>=u/2)&(w<=2*u))
        other=np.setdiff1d(np.arange(n),ind)
        for s in [.005*np.exp(2j*pi*rng.random()),t,0.]:
            B=H/u-(np.eye(n)+s*m)
            D=B[np.ix_(other,other)]
            A=B[np.ix_(ind,ind)]
            C=B[np.ix_(ind,other)]
            S=A-C@la.solve(D,C.T)
            assert la.norm(la.inv(D),2)<3 and la.norm(S,2)<3
            if s==t: assert la.svdvals(S)[-1]<1.e-13
        roots=la.eigvals(H/u-np.eye(n),m)
        nroots=sum(abs(roots)<=1.e-3)
        crosses+=nroots
        bound=len(ind)*log(3*u/np.min(np.abs(w-u)))
        maxratio=max(maxratio,nroots/bound)
        assert nroots<bound
        # direct clipped variation estimate over t
        e=np.array([la.eigvalsh(H,np.eye(n)+s*m) for s in np.linspace(-.0005,.0005,401)])
        for width in [.00001,.0001,.001]:
            var=np.sum(abs(np.diff(np.clip(e,u-width/2,u+width/2),axis=0)),axis=0)
            assert var.max()<=n*width
    print('Schur, clipped variation and zero counts, roots, max ratio',crosses,maxratio)
    # Calculation of near-pole tail via bin-dependent mass restriction
    for R in [1,3,10,50,80,300]:
        for j in range(8*R,8*R+100):
            assert R-j*.5*log(2)< -j*.20
    print('dyadic conditional sum passed')

def weighted_collars():
    worst=0.
    max_weight_cost=0.
    for r in [3,4,6,15]:
        R=2*r+6
        n=2*R+1
        m=2*r+1
        def A(t):
            a=np.diag(t-.5)
            a+=.2*(np.roll(np.eye(len(t)),1,axis=1)+np.roll(np.eye(len(t)),-1,axis=1))
            return a
        for run in range(40):
            x=0
            y=R-int(rng.integers(3))
            beta=rng.uniform(.05,.7)
            d=[np.minimum(abs(np.arange(n)-i),n-abs(np.arange(n)-i)) for i in [x,y]]
            q=np.maximum(*[np.exp(-beta*abs(v-r)) for v in d])
            # slightly coarser bins here, to keep the change visible numerically
            nb=np.ceil(10/q**2)
            t=rng.uniform(size=n)
            t1=(np.floor(nb*t)+rng.uniform(size=n))/nb
            assert np.all(np.abs(t1-t)<=q**2/10)
            g=la.inv(A(t))
            z=la.norm(q[:,None]*g*q,2)
            X=[]
            for i in [x,y]:
                p=(np.arange(-r,r+1)+i)%n
                w=np.exp(-beta*(r-abs(np.arange(-r,r+1))))
                assert np.allclose(q[p],w)
                inv=la.inv(A(t1[p]))
                X.append(la.norm(inv[r,:]*w))
                C=np.eye(n)[p].copy()
                C[[0,-1]]=0.
                L=A(t1[p])@C-C@A(t)
                max_weight_cost=max(max_weight_cost,la.norm(L/w[:,None]/q,2))
            ratio=abs(g[x,y])/(X[0]*X[1]*z)
            worst=max(worst,ratio)
            assert ratio<4
    print('weighted two-ended chain, max cost, ratio',max_weight_cost,worst)
    assert max_weight_cost<2
    # Binned resampling preserves marginals but correlates both copies.
    t=rng.uniform(size=100000)
    for nb in [2,7,16,200]:
        y=(np.floor(nb*t)+rng.uniform(size=len(t)))/nb
        assert np.all(abs(y-t)<1/nb)
        assert np.max(np.abs(np.histogram(y,bins=10,range=(0,1))[0]-10000))<450

def constants():
    low=1
    for k in [10000,13000,100000,1000000]:
        u=k*log(2)
        ld=-26*log(2)-103*u/200
        l0=12*log(10)+log(u)-ld
        assert l0<u and exp(min(700,.4*u))>25000*u
        a=1/1024
        for j in range(2,620):
            lo=l0+j*log(2)
            hi=lo+log(2)+.001
            dR=1.e12*u*2.**j
            n=.9
            r=(n*(1-(j+1)**-2)-2.e-10)/2
            assert .39<r<=.5
            # rare-event exponent versus radius
            assert 1.25*(lo+log(n)-2*log(j+1)+324*u)>hi+log(100)
            overhead=1.e4*(u+j)
            assert 3100*u+21*hi<overhead
            a=a*(1-(j+1)**-2)-overhead/dR
            assert 1/2048<a<1/320
            low=min(low,a)
            t=dR/2**16
            assert t>2*(4200*u+25*hi)
            assert 3.5*t-dR/2048+10*u<-2*t
            assert 6*(hi+log(33))<t*.1
            assert 2*hi+log(6*33**2)-2*t< -dR*33/2**21
        assert 2**18*11<2**23
        assert 6*(log(2**26)-ld)<10*u
    print('decay factor after 619 scales, minimum relative rate',low)
    for N in (10,100,10000):
        P=2*N*(N+3)
        count=(P//(2*(N+2)))**3
        assert count>=(P/(8*N))**3
    assert 1-exp(-1)-.5>.1
    print('costs in the phase and count bounds passed')

if __name__=='__main__':
    gradients()
    complex_weights()
    weighted_collars()
    constants()
