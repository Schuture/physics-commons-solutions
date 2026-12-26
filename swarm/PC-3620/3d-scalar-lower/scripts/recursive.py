"""Numerical stress tests for the recursive subdivision estimates.
Uses two_scale.py's matrix tools. Run with one BLAS thread from submission.
"""
from two_scale import *
from scipy.linalg import block_diag

def count(A,t):
    return np.count_nonzero(np.linalg.svd(A,compute_uv=False)>t)

def split(p,D,r):
    Y=grid(p,r)
    pieces=[np.flatnonzero(row) for row in Y]
    C=np.vstack([np.diag(row)[ix,:] for row,ix in zip(Y,pieces)])
    Df=block_diag(*(D[np.ix_(ix,ix)] for ix in pieces))
    Z=Df@C-C@D
    pp=p[np.concatenate(pieces)]
    assert op(C.T@C-np.eye(len(D)))<1.e-10
    diff=pp[:,None,:]-p[None,:,:]
    length=np.linalg.norm(diff,axis=-1)
    assert np.max(abs(Z[length==0.]),initial=0.)<1.e-14
    ld=np.where(length==0.,np.inf,length)
    for a in 2.**np.arange(-20,2):
        ix=(ld>a/2)&(ld<=a)
        val=(abs(Z[ix])**2/ld[ix]).sum()
        size=hs(D-np.diag(np.diag(D)))**2
        assert val<=200*size/a*min(1.,a**2/r**2)+1.e-12
    assert len(Df)<=8*len(D)
    return C,pp,Df,Z

def R(A,w):
    return w*np.linalg.inv(A+1j*w*np.eye(len(A)))

def stress(n,d,r):
    p=rng.uniform(-.005,.005,(n,3))
    p[:,0]=np.sqrt(1.+d*rng.uniform(-.8,.8,n)-np.sum(p[:,1:]**2,axis=1))
    D=d*herm(n)+np.diag((p*p).sum(axis=1)-1.)
    C,pf,Df,Z=split(p,D,r)
    dD=np.diag(2*p[:,0])
    dDf=np.diag(2*pf[:,0])
    biggest=0.
    deriv=0.
    for w in [d/19,d/2,d,4*d,.5]:
        big=R(Df,w)
        small=R(D,w)
        X=big@C-C@small
        assert hs(X+big@Z@small/w)<2.e-11
        assert op(X)<2.
        dx=-(big@dDf@X+X@dD@small)/w
        h=w*1.e-5
        def val(x):
            return R(Df+x*dDf+x*x*np.eye(len(Df)),w)@C-C@R(D+x*dD+x*x*np.eye(n),w)
        dx2=(val(h)-val(-h))/(2*h)
        if hs(X)>1.e-8:
            deriv=max(deriv,w*hs(dx)/hs(X))
            assert w*hs(dx2-dx)/hs(X)<1.e-5
        for u in [w,w*.1,w*.001]:
            Q=P(D,u)
            a=hs(big@Z@Q)
            b=w*hs(X@Q)
            biggest=max(biggest,a/max(b,1.e-12))
            assert a<=sqrt(2.)*b+2.e-10
    assert deriv<6.
    print(f'n={n} d={d} r={r} stacked={len(Df)} derivative ratio {deriv:.5g}, projection ratio {biggest:.5g}')

def one_d():
    # Integrate in one shift over a small cylinder. Use the resolvent
    # identity and independent eigenbases, avoiding repeated inverses.
    n=15
    p=rng.uniform(-.005,.005,(n,3))
    d=.0007
    p[:,0]=np.sqrt(1.+d*rng.uniform(-.8,.8,n)-np.sum(p[:,1:]**2,axis=1))
    D=d*herm(n)+np.diag((p*p).sum(axis=1)-1.)
    out=[]
    for r in [.0001,.002,.007,.03]:
        C,pf,Df,Z=split(p,D,r)
        widths=d*np.array([.01,.05,.2,1.,5.])
        M=np.zeros(len(widths))
        for x in np.linspace(-.006,.006,1201):
            y,U=np.linalg.eigh(D+np.diag(x*(2*p[:,0]+x)))
            yy,V=np.linalg.eigh(Df+np.diag(x*(2*pf[:,0]+x)))
            B=abs(V.conj().T@C@U)**2
            for j,z in enumerate(widths):
                M[j]+=np.sum(B*abs(z/(yy[:,None]+1j*z)-z/(y+1j*z))**2)
        ratios=M*1.e-5*r/(n*d*d)
        assert max(ratios)<1.e3
        out.append(max(ratios))
    print('comparison integration in one longitudinal variable, largest normalized square norms',np.round(out,6))

def resolvent_sum():
    # Small pairs test signs and the spectral block expansion.
    n=19
    p=rng.uniform(-.004,.004,(n,3))
    p[:,0]+=1
    d=.002
    D=d*herm(n)+np.diag((p*p).sum(axis=1)-1)
    C,pf,Df,Z=split(p,D,.0035)
    l,U=np.linalg.eigh(D)
    m,V=np.linalg.eigh(Df)
    dist=np.linalg.norm(pf[:,None,:]-p[None,:,:],axis=2)
    for z in [d*.003,d*.6,d*1.8]:
        a=np.array([0.,.002,.004,.008,.1])
        u=z*2.**np.arange(1+ceil(log(1/z,2)))
        A=np.zeros_like(Z)
        small=0.
        for q in range(1,len(a)):
            M=V.conj().T@(Z*((dist>a[q-1])&(dist<=a[q])))@U
            for w in u:
                for y in u:
                    L=((abs(m)<=w)&((abs(m)>w/2)|(w==z)))
                    N=((abs(l)<=y)&((abs(l)>y/2)|(y==z)))
                    B=M*L[:,None]*N
                    T=-B*(z/(m[:,None]+1j*z))/(l+1j*z)
                    assert hs(T)<=4*z*hs(B)/(w*y)+1.e-12
                    assert tr(T)<=4*z*tr(B)/(w*y)+1.e-12
                    A+=T
        X=R(Df,z)@C-C@R(D,z)
        assert hs(X-V@A@U.conj().T)<1.e-11
        Y=Z*(1j*rng.random(Z.shape))
        Y=Y/max(hs(Y),1.e-12)*hs(X)*.8
        assert hs(X)**2<=hs(X-Y)**2+4*tr(Y)
        print(f'spectral shell expansion z={z:.4g} residual {hs(X-V@A@U.conj().T):.5g}')

def anti():
    # Nearly opposite sets. The geometric test uses a range of narrow
    # cylinders, including non-asymptotic radii for the matrix estimate.
    count=0
    for h in 10.**np.arange(-13.,1.):
        a=1.e-10*h**(2/3)
        ref=max(1.e-12*h,.99*h)
        for side in [-1.,1.]:
            d=2.+side*h+rng.uniform(-7,7,2000)*a
            z=-(d/2)+rng.uniform(-18,18,2000)*a/d
            rho=rng.uniform(0,1000,2000)*a/d
            x=rng.normal(size=(2000,3))
            y=rng.normal(size=(2000,3))
            x=x/np.linalg.norm(x,axis=1)[:,None]*4*a
            y=y/np.linalg.norm(y,axis=1)[:,None]*4*a
            x[:,0]+=z
            y[:,0]+=z+d
            x[:,1]+=rho
            y[:,1]+=rho
            e=np.sum(x*x,axis=1)-1.
            f=np.sum(y*y,axis=1)-1.
            ok=(abs(e)<h*.1)&(abs(f)<h*.1)
            gap=abs(np.linalg.norm(x-y,axis=1)-2.)
            assert np.all(gap[ok]<.5*h)
            assert not ((gap>=h*.5)&ok).any()
            count+=len(gap)
    print('antipodal geometry, cases',count)
    n=11
    # Test high-energy leakage in a pencil.
    d=.001
    h=.02
    p=rng.uniform(-.008,.008,(n,3))
    q=rng.uniform(-.008,.008,(n,3))
    p[:,0]-=1.
    q[:,0]+=1.+h
    p[:2,0]=-1.
    q[:2,0]=1.
    Z=herm(n)
    mask=abs(np.linalg.norm(p[:,None,:]-q[None,:,:],axis=2)-2.)>h*.5
    Z*=mask
    A=d*herm(n)
    B=d*herm(n)
    def cutoff(x):
        return np.sin(.5*pi*np.clip(20*abs(x)/h-1,0,1))**2
    rat=0.
    for x in np.linspace(-.04,.04,1001):
        l=np.sum((p+[x,0,0])**2,axis=1)-1.
        m=np.sum((q+[x,0,0])**2,axis=1)-1.
        F=np.diag(cutoff(l))
        G=np.diag(cutoff(m))
        assert hs(Z-F@Z-Z@G+F@Z@G)<1.e-11
        U=P(A+np.diag(l),d*.7)
        V=P(B+np.diag(m),d*.5)
        assert op(U@F)<=40*d/h+1.e-10
        assert op(G@V)<=40*d/h+1.e-10
        v=hs(U@Z@V)
        b=40*d/h*(hs(Z@V)+hs(U@Z)+hs(Z@G@V))
        assert v<=b+1.e-10
        rat=max(rat,v/max(b,1.e-10))
    print(f'antipodal cutoff and product ratio {rat:.6g}')

def moving_radial():
    n=7
    B=herm(n)
    Z=herm(n)
    y=rng.uniform(-.012,.012,n)
    x0=rng.uniform(-.05,.05,n)
    for h in [.002,.007,.04,.5]:
        grid=np.linspace(.8,1.3,7501)
        d=grid[1]-grid[0]
        u=min(.0006,h/5)
        term=base=size=grad=0.
        for z in grid:
            free=(z+x0)**2+y*y-1.
            val=np.clip(20*abs(free)/h-1,0,1)
            g=np.sin(val*pi/2)**2
            dg=pi*.5*np.sin(val*pi)*20*2*(z+x0)/h
            Q=P(np.diag(free)+u*B,u*.5)
            term+=hs((Z*g)@Q)**2
            base+=hs(Z@Q)**2
            size+=hs(Z*(g-1.))**2
            grad+=hs(Z*dg)**2
        norm=hs(Z)**2
        assert size*d<=.25*h*norm and grad*d<=.25*h*(120/h)**2*norm
        assert term*d<=2*base*d+20*u*d*(size/(.001*h)+.001*h*grad)
        assert term*d<1.e10*.5*u*norm
        print(f'radial movement h={h} size/(h N)={size*d/(h*norm):.6g} gradient*h/N={grad*d*h/norm:.6g} integral/(v N)={term*d/(.5*u*norm):.6g}')

def plateau():
    # Values on a narrow grid strip, in units of the strip half width.
    p=rng.uniform(-2,2,(29,3))
    k=np.clip(.25*pi*(p+1),0,pi/2)
    C=np.array([np.prod(np.where(b,np.sin(k),np.cos(k)),axis=1)
               for b in product([True,False],repeat=3)])
    assert np.max(abs((C*C).sum(axis=0)-1))<1.e-12
    dp=np.linalg.norm(p[:,None]-p[None,:],axis=2)
    val=((C[:,:,None]-C[:,None,:])**2).sum(axis=0)
    assert np.all(val<=100*np.minimum(1,dp*dp)+1.e-12)
    active=C>1.e-14
    indices=np.where(active)[1]
    U=np.zeros((len(indices),len(p)))
    U[np.arange(len(indices)),indices]=C[active]
    R=np.diag(np.any(abs(p[indices])<1,axis=1).astype(float))
    assert np.min(np.linalg.eigvalsh(U@U.T+R))>=1-1.e-12
    Z=herm(len(indices))[:,:len(p)]
    W=Z@U.T
    a=dp[indices,:]
    b=a[:,indices]
    for r in [.01,.5,1,2,3,5,8]:
        assert abs(np.linalg.norm(W[b<=r])-np.linalg.norm(Z[a<=r]))<1.e-10
    print('plateau partition and restricted quadratic mass preservation passed')

def rank_test():
    ntr=0
    full=positive=0
    maxerr=0.
    for n in [3,7,15,22]:
        for i in range(15):
            p=rng.random((n,3))*.003+[1.,0.,0.]
            H=.05*herm(n)
            t=rng.uniform(.0001,.01)
            r=.0045
            if i%3==0:
                H=np.zeros_like(H)
                H[np.arange(n),np.arange(n-1,-1,-1)]=.025
                p[:,2]=.002*(np.arange(n)<n//2)
                p[:,0]=1.
                p[:,1]=.003
                t=.0005
                r=.0009
            C,pf,D,Z=split(p,H,r)
            Q=Z@C.T
            J=fm(D,lambda x:(abs(x)+t)**(-.5))
            K=J@Q@J
            U=J@(D+1j*t*np.eye(len(D)))@J
            assert op(np.linalg.inv(U))<=sqrt(2)+1.e-8
            Y,l,V=np.linalg.svd(K,full_matrices=False)
            for eta in [.03,.2]:
                K0=(Y*(l*(l<=eta)))@V
                m=sum(l>eta)
                T=np.linalg.inv(U-K0)
                assert op(T-np.linalg.inv(U))<=4*eta+1.e-10
                L=t*J@T@J@C
                rhs=R(D,t)@C
                assert op(L-rhs)<=4*eta+2.e-10
                rem=C@R(H,t)-L
                assert count(rem,1.e-8)<=m
                expr=J@T@(K-K0)@np.linalg.inv(J)@C@R(H,t)
                maxerr=max(maxerr,hs(rem-expr))
                assert hs(rem-expr)<1.e-9
                cap=.25
                X=P(D,t/3)@C
                assert hs(X)**2<=count(X,cap)+cap**2*np.trace(P(D,t/3)).real+1.e-8
                if op(R(H,t))<.05 and 4*eta<.15:
                    assert count(X,cap)<=m
                    full+=1
                    positive+=int(count(X,cap)>0)
                Y1=rng.random()*K
                assert m<=4*hs(Y1)**2/eta**2+2*tr(K-Y1)/eta+1.e-8
                ntr+=1
    assert positive>0
    print('rank parametrix cases',ntr,'including small true resolvent',full,'nonvacuous',positive,'worst algebraic residual',maxerr)

def scalar():
    # Nominal constants for the recursive inequalities. Logarithms here
    # are natural except for scale exponents in the geometric progression.
    xx=np.linspace(40.,100000.,9000)
    L=1+np.log(10)*xx
    H=np.ceil(2*L)
    assert np.all(H<=3*L)
    assert np.all(H*np.log(2)>=np.log(4*L))
    assert np.all(4*L>=2+2*(L-1)/np.log(2))
    assert np.all(1.e-10*10**(-xx[:2]*2/3)>10**(-xx[:2]))
    assert 2*6*6*1.e5*37<1.e9
    assert 1.e12*4*1.e5*1000<1.e22
    assert 2*4*np.sqrt(1.e9*1.e22)<1.e19
    assert 64**2*16*1.e27*3<1.e34
    assert 4*64*4*1.e26*3<1.e32
    assert 4*1.e5*1.e-22<1.e-10 and 288*1.e-14<1.e-10
    assert .2*.02*pi*1.e-6>1.e-9
    for x in np.linspace(40.,400.,200):
        u0=10**(-x/4)
        # Radial mass test with log-uniformly placed spikes.
        r=rng.random(30)
        r/=sum(r)
        h=u0**rng.random(30)
        T=1+sqrt(sum(r/h**(2/3)))
        for a,b in zip(h,r):
            assert sqrt(b)/a**(1/3)<=T
            assert b*(u0/a**(1/3))**2 <=(u0*T)**2*(1+1.e-10)
        assert T<2*u0**(-1/3)
    print('scale counts, contraction unrolling, plateau and radial weights passed')

if __name__=='__main__':
    for n,d,r in [(5,.001,.003),(11,.002,.0029),(24,.0005,.004)]:
        stress(n,d,r)
    one_d()
    resolvent_sum()
    anti()
    moving_radial()
    plateau()
    rank_test()
    scalar()
