"""Joint endpoint motion for a period linear in the number of gaps."""
from ladder_calculus import np,grid,freq,roots,nodes,pairlog,meanmatrix
from scipy.linalg import norm
import time

def dual(a,b,full=False):
    m=len(a)
    q=np.arange(m)
    z,C,var,V=roots(a,b,0.,24,extra=True)
    l,d=pairlog(nodes(a,b,24),a,b,z)
    p=2*np.pi*np.exp(l).mean(axis=1)
    A=(np.eye(m)-C.T)*p[None,:]
    nu=np.linalg.solve(A,np.full(m,2.))
    h=(b-z)*(z-a)/(b-a)
    # Normalized pair directions.
    r=h[None,:]*(1/(b-z[:,None])-1/(a-z[:,None]))
    w=np.exp(pairlog(np.stack([a,b],axis=1),a,b,z)[0])
    jlin=np.linalg.solve(r,A)
    H1=(b-z)/(z-a)/w[:,0]**2
    H2=(z-a)/(b-z)/w[:,1]**2
    ja=H1[:,None]*jlin
    jb=H2[:,None]*jlin
    if full:return nu,ja,jb,z,w,p,C,r
    return nu,ja,jb

def U(E,a,b,z):
    E=np.array(E)
    return np.exp(np.log(abs(E[...,None]-z)/np.sqrt(abs((E[...,None]-a)*(E[...,None]-b)))).sum(axis=-1))

def K(E,a,b,nu):
    # Evaluate A(E) by integrating B_j((x-E)^-1) at points inside bands.
    x=nodes(a,b,48)
    i=np.arange(len(a))
    sgn=(-1.)**i[::-1]
    W=x[:,:,None]-a
    L=x[:,:,None]-b
    W[i,:,i]=1.
    L[i,:,i]=1.
    w=np.exp(-.5*(np.log(x)+np.log(abs(W*L)).sum(axis=-1)))
    res=[]
    for t in E:
        # Used only for small m, without subtracting the singularity.
        A=-np.pi*(nu*sgn*(w/(x-t)).mean(axis=1)).sum()
        R=t*np.prod((t-a)*(t-b))
        res.append(abs(A)*np.sqrt(R))
    return np.array(res)

def k_check(a,b,nu,z,g):
    # Integrate K'(E) from the bottom of the spectrum band by band.
    low=np.r_[0.,b[:-1]]
    n=256
    th=np.pi*(np.arange(n)+.5)/n
    E=nodes(low,a,n)
    value=U(E,a,b,z)/(2*np.sqrt(E))
    ints=(value*np.sin(th)*np.pi/n).sum(axis=1)*(a-low)/2
    gap_err=max(abs(np.cumsum(ints)-np.pi*nu))
    print('   integrated K derivative max error',gap_err,'min d(K^2)/dE lower ratio',min(ints*(2*np.pi*nu-ints)/(a-low)))
    assert gap_err<5.e-9
    assert min(ints*(2*np.pi*nu-ints)/(a-low))>=1.-5.e-7
    if len(a)<20:
        s=low+.4*(a-low)
        v=K(s,a,b,nu)
        D=U(s,a,b,z)
        print('   min A*P',min(v*D/np.sqrt(s)))
        assert min(v*D/np.sqrt(s))>=1-1.e-8
        r=np.arange(len(a))*g
        X=nodes(a,b,80)
        W=np.exp(pairlog(X,a,b,z)[0])
        D2=1+((X-z[:,None])*W*np.sqrt(X)/(r[:,None,None]-X)).mean(axis=-1).sum(axis=-1)
        print('   independent arcsine partial-fraction identity err',max(abs(U(r,a,b,z)-D2)))
        assert max(abs(U(r,a,b,z)-D2))<1.e-10

def stress(a,b,g,thorough=True):
    m=len(a)
    i=np.arange(m)+1
    nu,ja,jb,z,w,p,C,r=dual(a,b,True)
    ww=np.sqrt(i+10000.)
    s0=np.sqrt(i*g)
    assert min(nu/s0)>.4/np.pi
    assert min(np.minimum(b-z,z-a)/(b-a))>1/30
    assert max(p*s0)<200 and max(p*nu)<25
    W=np.exp(pairlog(nodes(a,b,33),a,b,z)[0])
    v=np.c_[w,W]
    assert min((s0[:,None]*v).flat)>1/30 and max(np.ptp(np.log(v),axis=1))<np.log(15)
    assert min(U((i-1)*g,a,b,z))>1
    assert abs(r.diagonal()-1).max()<1.e-12
    f1=norm(C.T*ww[:,None]/ww,np.inf)
    f2=norm((np.eye(m)-r)*ww[:,None]/ww,np.inf)
    assert max(f1,f2)<.95
    M=np.abs(i[:,None]-i)
    cap=np.zeros_like(C)
    cap[M>0]=.34**2/(M[M>0]*(M[M>0]-.68))
    assert max((abs(r-np.eye(m))-cap).flat)<1.e-12
    length=max(norm(ja,np.inf),norm(jb,np.inf))
    assert length<3.1e10
    print('m=%3d min nu/sqrt(E)=%.5g max p sqrt(E)=%.5g min W sqrt(E)=%.5g W variation=%.5g row bounds %.5g %.5g lift norm %.5g'%(
        m,min(nu/s0),max(p*s0),np.min(s0[:,None]*v),max(v.max(axis=1)/v.min(axis=1)),f1,f2,length))
    if thorough:
        k_check(a,b,nu,z,g)
        assert max(abs(nu-freq(a,b)))<1.e-10
        dr=np.random.default_rng(899).uniform(-1,1,m)
        da=ja@dr
        db=jb@dr
        epsilon=g*2.e-5/max(max(abs(da)),max(abs(db)))
        cmp=(freq(a+epsilon*da,b+epsilon*db)-freq(a-epsilon*da,b-epsilon*db))/(2*epsilon)
        print('   pair lift finite difference error',max(abs(cmp-dr)))
        assert max(abs(cmp-dr))<2.e-6

def period(m):
    g,a,b=grid(m,.162)
    T=15000*m
    a0=a.copy()
    b0=b.copy()
    nu,ja,jb=dual(a,b)
    N=np.rint(T*nu)
    for j in range(5):
        err=N/T-nu
        if max(abs(err))<3.e-15:break
        a+=ja@err
        b+=jb@err
        nu,ja,jb=dual(a,b)
    diff=max(abs(freq(a,b)*T-N))
    move=max(max(abs(a-a0)),max(abs(b-b0)))/g
    print('   T/M',T/m,'move/g',move,'max winding error',diff)
    assert move<.001 and diff<3.e-7

if __name__=='__main__':
    np.set_printoptions(precision=6)
    rng=np.random.default_rng(2839)
    c=.34
    print('uniform weighted row upper',.92+2*c*c/(1-2*c)*3/100)
    print('within gap ratio bound',np.sqrt(.84/.16)*np.exp(.68*.92/.34))
    print('left-adjacent product ratio bound',np.exp(.84*(.92/.68+.68)+.5*np.log(.84/.16)))
    print('Jacobian lift sup bound',30**3*2*20*200*101*np.sqrt(2))
    d=np.geomspace(1.e-100,.5,10001)
    Y=np.log(2/d)
    count=np.ceil(1.e5*Y/d**2)
    print('min M',min(count),'max log M/Y',max(np.log(count)/Y),
          'max contrast ratio',max(66*np.sqrt(np.log(count)/count)/d))
    assert min(count)>500000 and max(np.log(count)/Y)<11 and max(66*np.sqrt(np.log(count)/count)/d)<1
    assert min(.014*Y/(count*d*d))>1.e-7
    assert .5*3.1e10/2.e13<.001
    assert np.log(4.e13)-3*np.log(500000)<0
    assert 10**2/(16*1.01**2)>6
    for MM in [4,10,1000,500000]:
        k=np.arange(1,MM,dtype=float)
        assert np.exp(np.log(k/(k-.68)).sum())<=3.125*MM
        assert .68*2*2*np.sqrt(2)*3.125<=13
    for m in (4,5,12,24,60,120):
        g,a0,b0=grid(m,.162)
        for i in range(2):
            a=a0+g*rng.uniform(-.001,.001,m)
            b=b0+g*rng.uniform(-.001,.001,m)
            stress(a,b,g,i==0)
        period(m)
    print('PASS')
