"""Finite-dimensional checks of truncation, recursion and energy-dependent
Fourier profile estimates in PROFILE.md."""
from recursive import split,R
from two_scale import *
rng=np.random.default_rng(613494)

def truncate(p,E,c,a):
    C,pf,F0,Z=split(p,E+c*np.eye(len(E)),a)
    W=F0-c*np.eye(len(pf))
    W=(W+W.conj().T)/2.
    lam,V=np.linalg.eigh(W)
    T=(V*np.clip(lam,-a,a))@V.conj().T
    shift=np.diag((pf*pf).sum(axis=1)-1)
    n=len(pf)
    G=shift+F0
    H=shift+T+c*np.eye(n)
    assert op(T)<a+1.e-11
    assert tr(T-W)<=hs(W)**2/a+1.e-10
    return C,pf,W,T,G,H,Z

def sample(n,delta,a,w):
    p=rng.uniform(-a,a,(n,3))
    p[:,0]+=1.
    E=herm(n)
    E=E-np.diag(np.diag(E))
    E*=.8*delta/op(E)
    c=.15*delta
    C,pf,W,T,G,H,Z=truncate(p,E,c,a)
    D=np.diag((p*p).sum(axis=1)-1.+c)+E
    V=G-H
    assert hs(V)>1.e-7
    x=np.linspace(-.012,.012,651)
    dx=x[1]-x[0]
    trV=tr(V)
    L,U=np.linalg.eigh(abs(1)*V)
    A=(U*np.sqrt(abs(L)))@U.conj().T
    J=(U*np.sign(L))@U.conj().T
    Y=np.diag(2.*pf[:,0])
    B=np.diag(2.*p[:,0])
    ans=np.zeros(4)
    for t in x:
        dG=Y+2*t*np.eye(len(G))
        dD=B+2*t*np.eye(n)
        m=G+t*Y+t*t*np.eye(len(G))
        z=H+t*Y+t*t*np.eye(len(H))
        r=D+t*B+t*t*np.eye(n)
        S,R1,R0=R(z,w),R(m,w),R(r,w)
        X=S-R1
        assert hs(X-S@(A@J@A)@R1/w)<1.e-10
        assert hs(X)**2<=2*tr(X)+1.e-11
        assert tr(X)<=hs(S@A)*hs(A@R1)/w+1.e-10
        XX=S@C-C@R0
        assert hs(XX)**2<=2*hs(X)**2+2*hs(R1@C-C@R0)**2+1.e-10
        assert hs(XX+S@(z@C-C@r)@R0/w)<1.e-9
        dX=-(S@dG@S@C-C@R0@dD@R0)/w
        assert w*hs(dX)<=6*hs(XX)+1.e-10
        ans+=dx*np.array([hs(S@A)**2/w,hs(A@R1)**2/w,tr(X),hs(X)**2])/trV
    print('n',n,'mesh',a,'clip trace',trV,'ratios',np.round(ans,6))
    assert max(ans)<20

def collect():
    delta=.001
    n=90
    p=rng.uniform(-.004,.004,(n,3))
    p[:,0]+=1.
    E=herm(n)
    E-=np.diag(np.diag(E))
    E*=.8*delta/op(E)
    l=np.linalg.norm(p[:,None,:]-p,axis=2)
    ll=l+np.eye(n)
    def B(a):return 1+np.max(np.sum(abs(E)**2/np.maximum(a,ll),axis=1))/delta**2
    for r in [.000006,.0001,.0005,.003,.02]:
        C,pf,W,T,G,H,Z=truncate(p,E,.15*delta,r)
        d=np.linalg.norm(pf[:,None,:]-p,axis=2)
        assert tr(T-W)<=8*len(W)*delta**2*B(r)
        for q in 2.**np.arange(-19,-5):
            mask=(d<=q)&(d>q/2)
            b=(abs(Z[mask])**2/d[mask]).sum() if mask.any() else 0.
            assert b<=200*n*delta**2*B(q)*min(1,(q/r)**2)+1.e-13
            assert B(q)*min(1,q/r)<=B(r)*(1+1.e-12)
            assert B(1.e-10*q)<=1.e10*B(q)
    print('mixed-power row bounds and inheritance passed')

def profile():
    for delta in (1.e-4,1.e-8,1.e-24,1.e-40,1.e-90):
        L=1+log(1/delta)
        lengths=np.geomspace(delta**3,.02,70)
        for power in (0.,.25,.5,.8,1.,1.5):
            weights=lengths**power if power else np.eye(1,len(lengths))[0]
            weights=weights/weights.sum()
            cum=weights.cumsum()
            def B(a):return 1+np.max(cum/np.maximum(lengths,a))
            x={}
            for h in np.geomspace(delta,2.,50):
                # x/h = sqrt(B(x)).
                v=h
                for _ in range(140): v=h*sqrt(B(v))
                assert abs(v/(h*sqrt(B(v)))-1)<1.e-13
                assert h<=v and v*v<3.01*h
                assert B(v)<=5*h**(-2/3)
                x[h]=B(v)
                C=max(cum/lengths**min(1,power))
                alpha=min(power,1.)
                assert B(v)<=(3+C)**(2/(3-alpha))*h**(-2*(1-alpha)/(3-alpha))*(1.+1.e-12)
                assert all(cum<=lengths**alpha*C*(1.+1.e-12))
                if power and power<1:
                    assert B(v)<=1000*h**(-2*(1-power)/(3-power))
                elif power>=1:assert B(v)<1000*L
                a=max(delta,v*1.e-10)
                assert B(a)<=1.0001e10*B(v)
                assert (a/h)**2<=2*B(v)
                if delta<=1.e-40:assert a*a/h<1.e-17 and a<1.e-8
            assert np.max(np.diff(list(x.values())))<1.e-8
            for p in np.geomspace(delta**2,.02,50):
                r=np.geomspace(delta**2,1.,80)
                Br=np.array([B(a) for a in r])
                assert all(B(p)*np.minimum(1,p/r)<=Br*(1+1.e-12))
                # The lowest transfer bin with q0=1e10 delta^2.
                q0=1.e10*delta**2
                assert all(B(q0)*q0/delta**2*np.minimum(1,q0/r)**2<=1.0001e10*Br)
        H=ceil(2*L)
        if delta<1.e-39:
            assert (4/delta**2)**(2.**(1-H))<=2
            assert 4*1.e5*1000*1.e12<=1.e22
            assert 8*1.e54*1.e11<1.e75
        for alpha,beta in product([0.,.2,.5,.75,1.],[0.,.2,.4,.67,1.]):
            m=2*(1-alpha)/(3-alpha)
            h=np.minimum(1.,delta*2**np.arange(ceil(-log(delta)/log(2))+1,dtype=float))
            A=(h**(beta-m)).sum()
            assert A<=3*L*delta**min(0,beta-m)
            assert 5/3-1.e-10<=2-max(0,(1-alpha)/(3-alpha)-beta/2)<=2.
    print('self-consistent scale and growth exponents passed')

def geometry():
    # If the centers have length ~1, their common offset may dominate a.
    for A in (1.e-9,1.e-7,1.e-5):
        c=.001
        for d in [1.e4*A,.015,.04,.095]:
            if d>.1:continue
            z=-d/2+rng.uniform(-17,17,1000)*A/d
            rho=np.sqrt(1-c-z*z+rng.uniform(-10,10,1000)*A)
            U=z*z+rho*rho-1+c
            V=U+2*d*z+d*d
            ok=(abs(U)<=18*A)&(abs(V)<=18*A)
            assert (rho[ok]>1000*A/d).all()
            assert max(abs(2*d*(z+d/2)-V+U))<1.e-12
    print('small separation with common shift passed')

if __name__=='__main__':
    sample(5,.001,.00018,.0004)
    sample(8,.0008,.00025,.0002)
    collect()
    profile()
    geometry()
