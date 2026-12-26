"""Numerical tests for the sharper lower constant via a tilted polynomial.
Run from submission with one BLAS thread, e.g. OPENBLAS_NUM_THREADS=1.
"""
from period_tuning import Spectrum,grid,np,pi
from math import log,exp,sqrt
from scipy.special import roots_jacobi
from scipy.optimize import brentq


def reference():
    # Test the concavity comparison with a tilted Jacobi weight.
    t=np.linspace(-.99999,.99999,10000)
    sig=.76/(.76+.48)
    r=.38*(1+t*t)/(1-t*t)**2
    q=sig**2*(1+(sig*t)**2)/(1-(sig*t)**2)**2
    assert (r>=q).all()
    x,w=roots_jacobi(256,-.69,-.69)
    worst=0
    for a in np.linspace(.01,40.,200):
        v=w*np.exp(x*a)
        m=v@x/v.sum()
        b=2*a/(1.62+sqrt(1.62**2+4*a*a))
        var=v@(x*x)/v.sum()-m*m
        assert m>b-1.e-10
        assert abs(var-(1.-m*m-.62*m/a))<2.e-8
        worst=max(worst,var/(1.-m*m))
    assert worst<=.62
    print('reference max ratio of log curvatures %.8g, normalized variance %.8g' % (max(q/r),worst))
    rng=np.random.default_rng(5824)
    maxvar=0
    for i in range(100):
        a=rng.uniform(-6.,6.)
        c=rng.uniform(-1.,1.)
        f=w*np.exp(a*x-rng.uniform(0.,4.)*(x-c)**2-rng.uniform(0.,2.)*abs(x))
        m=f@x/f.sum()
        solve=lambda b:(w*np.exp(b*x))@(x-m)
        b=brentq(solve,-30,30)
        v=w*np.exp(b*x)
        q=f@((x-m)**2)/f.sum()
        bound=v@((x-m)**2)/v.sum()
        maxvar=max(maxvar,q/bound)
        assert q<=bound+1.e-10
    print('100 concave tilts compared with matching means, largest variance ratio',maxvar)


def tilted(s,r):
    n=s.n
    H=s.H*0
    V=np.zeros(n)
    for t in s.nodes:
        y=s.m+.5*s.g*t
        density=s.base(y)*np.exp(r*(y-s.m))
        H+=s.ratio(y,s.m)*density
        V+=(y-s.m)*density
    u=np.linalg.solve(H.T,V)
    z=s.m.copy()
    for _ in range(50):
        d=z-s.m-u@s.ratio(z,s.m)
        off=(s.m[:,None]-s.m)/((z[:,None]-s.m+s.I)**2)
        z-=d/(1.-off@u)
        if max(abs(d))<1.e-14:break
    assert (z>s.a).all() and (z<s.b).all()
    tt=s.m+.5*s.g*s.nodes[:,None]
    p=[]
    for t0,y in zip(s.nodes,tt):
        mult=np.ones(n)-((s.m[:,None]-s.m)/((y[:,None]-s.m+s.I)*(z[:,None]-s.m+s.I)))@u
        p.append(mult*s.base(y)*np.exp(r*(y-s.m)))
    p=np.array(p)
    p/=p.sum(axis=0)
    assert max(abs((tt*p).sum(axis=0)-z))<2.e-12
    R=(z-s.a)*(s.b-z)
    var=(p*(tt-z)**2).sum(axis=0)
    v=var/R
    L=np.zeros_like(H)
    D=np.zeros_like(H)
    for y,prob in zip(tt,p):
        A=(z[:,None]-z+s.I)
        B=(y[:,None]-z+s.I)
        L+=(prob*(y-z)**2)[:,None]/(A*B)
        D+=(prob*(y-s.a)*(s.b-y)/R)[:,None]*A/B
    np.fill_diagonal(L,0.)
    T=L*R/R[:,None]
    C=R/((z-s.a[:,None]+s.I)*(z-s.b[:,None]+s.I))
    np.fill_diagonal(C,0.)
    assert np.max(abs(T-C*(1-D)))<1.e-10
    dz=np.linalg.solve(s.I-L,var)
    logZ=np.linalg.slogdet(H/s.quad)[1]-np.linalg.slogdet(s.H)[1]
    return z,v,T,C,dz,logZ


def variance(n,rng):
    a,b=grid(n)
    s=Spectrum(a+rng.uniform(-.005,.005,n)/n,b+rng.uniform(-.005,.005,n)/n)
    z0=tilted(s,0)[0]
    assert max(abs(z0-s.z))<1.e-12
    x=np.arange(n)
    d=abs(x[:,None]-x)+s.I
    CC=np.tanh(-.25*np.log(1-(.76/d)**2))
    np.fill_diagonal(CC,0.)
    mv=mc=mv2=me=mm=0
    for r in np.r_[-10.,-2.,-.6,0.,.2,.6,1.,3.,10.]*n:
        z,v,T,C,dz,logZ=tilted(s,r)
        assert (v<.62).all() and np.min(dz)>0
        assert (C<CC+1.e-10).all()
        assert (T.sum(axis=1)<.656*(1-.82*(1-v))).all()
        assert 4*sum(dz)<=.66/n
        a=1.e-4*n
        zp,vp,Tp,Cp,dp,lp=tilted(s,r+a)
        zm,vm,Tm,Cm,dm,lm=tilted(s,r-a)
        me=max(me, max(abs((zp-zm)/(2*a)-dz))*n*n,abs((lp-lm)/(2*a)-sum(z-s.m)))
        mv=max(mv,max(v))
        mc=max(mc,max(T.sum(axis=1)))
        mv2=max(mv2,4*sum(dz)*n)
        if r!=0:mm=max(mm,(logZ-r*sum(z0-s.m))*8*n/(.66*r*r))
    assert me<1.e-7 and mm<1.
    print('n=%3d max normalized variance=%7.5f row sum=%7.5f n*Var(W)=%7.5f derivative errors=%8.3g logMGF/bound=%7.5f'%
          (n,mv,mc,mv2,me,mm))


def integrated(n,rng):
    a,b=grid(n)
    s=Spectrum(a+rng.uniform(-.005,.005,n)/n,b+rng.uniform(-.005,.005,n)/n,64)
    m=2*sum(s.m-s.z)
    assert 0<m<(1+log(n))/n
    x,w=np.polynomial.legendre.leggauss(100)
    # Integrate v by parts using v' and the two vanishing endpoints.
    # Integral v(p) dp = int (sqrt(t)-sqrt(z))(t-z)G(t)/2 dtheta.
    mass=0.
    for t,c in zip(x,w):
        y=s.m+.5*s.g*np.cos(.5*pi*(t+1))
        mass+=.5*pi*c*(np.sqrt(y)-np.sqrt(s.z))*(y-s.z)*s.G(y)
    assert abs(m-2*sum(mass)/pi)<2.e-12
    print('mass n=%3d m=%.8g normalized m=%.6g m-2*area/pi=%.2g'%(n,m,m*n/(1+log(n)),m-2*sum(mass)/pi))


def pairing():
    X=np.linspace(-.38,.38,2001)
    for d in range(1,15):
        y=.38-X
        r=((.76-y)*y)/(d*d-y*y)
        c=.5*(1.-np.sqrt(1-(.76/d)**2))
        assert max(r)<=c+1.e-12 and c<.18
    print('pair comparison loss at nearest pair',.5*(1.-np.sqrt(1-.76**2)))
    rng=np.random.default_rng(541)
    for j in range(1,15):
        d=rng.uniform(-.38,.38,(5,10000))
        u,v,x,y,z=d
        x,y=np.minimum(x,y),np.maximum(x,y)
        left=-j+u
        right=j+v
        val=((left-x)/(left-y)+(right-x)/(right-y))*.5
        assert min(val)>.82
        pos=((.38-z)*(.38+z))/((j+z-.38)*(j+z+.38))
        assert max(pos)<=np.tanh(-.25*np.log(1-(.76/j)**2))+1.e-12
    print('random tests of pairing and cross-ratio maximum passed')


def constants():
    assert 1/1.62<.62
    assert (.76/(.76+.48))**2<.38
    row=.656*(1-.82*(1-.62))
    K=.76**2*.62/(1.-row)
    print('contraction bound and n*variance constant',row,K)
    assert K<.66
    assert 2*1.04/2.28<1.
    # Direct grid from the second derivative bound
    assert 2*(.76**2+.76*2.01)<4.3
    const=280.
    ratios=[]
    for x in np.linspace(log(2.),2000,30000):
        L=x+log(2.)
        z=log(const*L)+2*x
        logup=z+exp(-z)
        m=(1+z)*exp(-z)
        S=1.-exp(-z)/8-3*m
        dx=.2
        B=.32+4.3*dx*dx/8/sqrt(const*L)
        logfail=log(2.01e8)+1.25*logup-.32**2*const*L/1.32
        ratios.append([.97/S,3*B/S,exp(logfail),.00052*(const+exp(-2*x)/L)*1.5/.22,
                        .125*2*pi/sqrt(S/1.5),sqrt(2.)/(.25*2*pi)])
    print('worst ratios for center/lower, contrast, failure prob, width, lower and upper side')
    print(np.max(ratios,axis=0))
    assert np.max(ratios)<1
    assert .32**2*280/1.32>1.25*(2+1/log(4))
    print('failure probability exponent slope',.32**2*280/1.32)


if __name__=='__main__':
    rng=np.random.default_rng(72178)
    reference()
    pairing()
    for n in [1,2,4,8,16,40,100]:
        variance(n,rng)
        integrated(n,rng)
    constants()


def flow_test(rng):
    from scipy.integrate import solve_ivp
    for n in [1,3,9,17,32]:
        a,b=grid(n)
        s=Spectrum(a+rng.uniform(-.005,.005,n)/n,b+rng.uniform(-.005,.005,n)/n)
        total=0
        t=np.linspace(0,.008,5)
        for j in range(10):
            p=rng.random(n)*2*pi
            trajectory=solve_ivp(lambda x,y:s.phi_speed(y),[0,t[-1]],p,t_eval=t,
                method='DOP853',atol=2.e-13,rtol=2.e-13).y.T
            W=-np.cos(trajectory)@s.g
            m=s.m+.5*s.g*np.cos(trajectory[2])
            theory=2*(W[2]**2-sum(s.a*s.a+s.b*s.b-2*m*m))
            fd=W@np.array([-1,16,-30,16,-1])/(12*t[1]**2)
            total=max(total,abs(theory-fd))
            assert abs(theory)<4.3
        print('W second derivative identity n=%3d error=%.5g'%(n,total))
        assert total<1.e-6


def flux_test():
    # Gauss quadrature for v and its integral against the two adjacent
    # zero intervals. Compare with the full flux pi * integral v.
    for n in (1,2,5,10,30):
        s=Spectrum(*grid(n))
        A=np.sqrt(s.a)
        B=np.sqrt(s.b)
        ell=1./np.sqrt(n*np.arange(1,n+1))
        x,w=np.polynomial.legendre.leggauss(52)
        volume=flux=partial=cost=0.
        for t0,w0 in zip(x,w):
            theta=.5*pi*(1+t0)
            x0=s.m+.5*s.g*np.cos(theta)
            p0=np.sqrt(x0)
            measure=.5*pi*w0*.25*s.g*np.sin(theta)/p0
            v=np.zeros(n)
            for tj,wj in zip(x,w):
                q=s.m+.5*s.g*np.cos(.5*theta*(1+tj))
                v+=.25*theta*wj*(q-s.z)*s.G(q)
            g=.11*ell
            left=p0-A
            right=B-p0
            integral=g/(left*(left+g))+g/(right*(right+g))
            assert min(integral*ell)>2.28
            volume+=2*sum(measure*ell)
            flux+=2*pi*sum(measure*v)
            partial+=2*sum(measure*integral*v*v)
            cost+=2*sum(measure*v*v/ell)
        assert (flux/pi)**2<=volume*cost+1.e-12 and 2.28*cost<=partial<=flux
        print('n=%3d flux ratios partial/full=%.5g Cauchy=%.5g'%(n,partial/flux,(flux/pi)**2/(volume*cost)))


if __name__=='__main__':
    flow_test(rng)
    flux_test()
