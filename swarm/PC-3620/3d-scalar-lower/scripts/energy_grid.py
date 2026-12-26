"""Shared constant and small-matrix tests for ENERGY.md, including period
velocities, a measure change, and comparison of the normalized polynomials."""
from energy_tilt import Model,grid,np,pi,log,cos,exp,sqrt
from math import acosh
from short_period import quadrature
from fractions import Fraction as Fr
from itertools import product

def test_rows():
    assert -.6+(1/.124-1)*(.8-.6*np.arccos(.6))/pi<0
    assert 1/(.29*1.09)<3.17 and 4/(1.29*2.09)<1.49
    assert acosh(1/cos(.876*pi/2))/pi<.75
    assert .75/(pi*sqrt(.124))<.68
    for r in [Fr(876,1000),Fr(84,100)]:
        tot=sum(2*(1-r)/((i+r/2)*(i+1-r/2)) for i in range(40))
        print('lower row r',float(r),'normalized',float(tot))
        assert tot>(1.23 if r>.85 else 1.6)
    def upper(j):
        a=sqrt(j-.705)
        return (a+3.705/a+.68*(1+3.705/a**2))/sqrt(max(j,800))
    def lower(j):
        if j==1:return 0.
        if j<11:return sum(.876*d/((d-.71)*(d+.09)*(j-d+3))for d in range(1,j))
        return .876*(1.68/(j+2)+2.98*(1+log(j))/j)
    for a,b,lo,hi in [(1,1,0.,.59),(2,10,.72,.25),(11,30,.921,.244),
                       (31,100,.42,.392),(101,300,.16,.645),(301,30000,.064,1.03)]:
        red=max(lower(j) for j in range(a,b+1))
        val=max(upper(j) for j in range(a,b+1))
        print(f'j={a}..{b} loss={red:.8f} ratio={val:.8f}, long/compact speeds {hi/(1.23-lo):.6g}, {hi/(1.6-lo):.6g}')
        assert red<=lo and val<hi
        assert hi/(1.23-lo)<.89 and hi/(1.60-lo)<.68
    for r0,sig,k,ratio,C in [(.87,.002,.216,.89,6500),(.79,.025,.180,.68,500),(.8742,.0005,.216,.89,16/.0005)]:
        z=r0+sig-.2*(r0-2*sig)
        assert z<.705 and z+sig<.71 and r0-z-sig>.09
        assert (r0-2*sig)/(4*(1+sig))>k
        assert ratio*pi/k<C*sig
    print('period velocity constants passed')

def sample(n,r0,sig,rng):
    a,b=grid(n,r0)
    a=a+sig*rng.uniform(-1,1,n)/n
    b=b+sig*rng.uniform(-1,1,n)/n
    s=Model(a,b,.5)
    ref=Model(a,b,0.)
    J,Ji=s.get_jac()
    assert min(ref.z-s.z)>-1.e-11
    y=(np.arange(1.,501.)/50.)**3/n
    v=np.exp(np.sum(np.log((y[:,None]+s.z)/np.sqrt((y[:,None]+a)*(y[:,None]+b))),axis=1))
    r=r0+2*sig
    assert (v<=1+.75/(pi*(1-r+y*n))).all()
    j=np.arange(1,n+1)
    z=s.z*n
    B1=s.B.sum(axis=1)
    assert max(abs(B1-quadrature(s)))<1.e-8
    bound=(1+.75/(pi*sqrt(1-r)*(sqrt(1-r)+np.sqrt(z))))/np.sqrt(s.z)
    assert np.all(B1<bound)
    assert (z>=j-.705).all()
    w=1/(j+3.)
    bnd=max(B1/(s.M@w))
    if n>=800:assert bnd<(.68 if r0<.8 else .89)
    kmax=max(Ji.sum(axis=1))
    rat=.5*sum(np.log(ref.z/a))
    approx=.5*log(1+.75/(pi*(1-r)))+.25*log(n*1.025/(1-r))
    assert rat<=approx
    print(f'r={r:.6g} n={n} max k prime {max(v):.5g}, weighted row ratio {bnd:.6g} max right inverse sum {kmax:.5g} log density bound {rat:.5g}/{approx:.5g}')

def density():
    for n in [1,2,4]:
        a,b=grid(n,.87)
        ref=Model(a,b,0.)
        x=ref.m+.5*ref.g*np.cos((np.array(list(product(range(15),repeat=n)))+.5)*pi/15)
        raw=np.prod(x,axis=1)**(-.5)
        den=np.ones(len(x))
        for i in range(n):
            for j in range(n):
                if j!=i:
                    den/=np.sqrt((x[:,i]-a[j])*(x[:,i]-b[j]))
                    if j>i:den*=x[:,j]-x[:,i]
        den/=sum(den)
        factor=raw/(den@raw)
        print('direct angular grid n',n,'density max and comparison',max(factor),sqrt(np.prod(ref.z/a)))
        assert max(factor)<=sqrt(np.prod(ref.z/a))+1.e-7
        assert abs(den@np.prod(x,axis=1)/np.prod(ref.z)-1.)<1.e-7
        for p in (1.5,2.,4.,8.):
            assert log(den@(factor**p))<300*p*p
        for t in (.02,.05,.09,.11,.16):
            W=np.abs((a+b-2*x).sum(axis=1))
            assert den@(factor*(W>t))<=2*np.exp(-n*t*t/(2*.66))*sqrt(np.prod(ref.z/a))
    print('density and tail checks passed')

def constants():
    for r0,sig,C,d0,A,V,c in [
        (.87,.002,6500,.5,196,.66,.002),(.87,.002,6500,.15,127,.66,.004),
        (.79,.025,500,.5,146,.564,.001)]:
        r=r0+2*sig
        assert -4/pi**2*log(cos(pi*r/2))<V
        curv=2*(r*r+1.001**2)
        assert curv<3.6
        gamma=3*r0-2-6*sig
        for n in [4,7,13]:
            lower=np.maximum(0.,np.arange(n+1)-sig)
            upper=np.r_[np.arange(n)+1-r0+sig,np.inf]
            dist=n
            for i,j,k in product(range(n+1),repeat=3):
                rad=n-(3*r0-2)/2
                dist=min(dist,max(lower[i]+lower[j]+lower[k]-rad,rad-upper[i]-upper[j]-upper[k]))
            assert dist>=gamma/2-1.e-13
        L0=log(2/d0)
        m=A*L0/d0**2
        assert m>=800
        t=(1-.5/m)/3-.45*.35**2/sqrt(A*L0)
        b=.5*log(1+.75/(pi*(1-r)))+.25*log(1.025/(1-r))
        def fail(L):
            return log(2.001*C/.35)+1.5*log((A+.2)*L/4)+3*L+b-A*t*t*L/(2*V)
        print('A, n0, t, log prob, width coefficient',A,m,t,fail(L0),gamma/((A+.2)*(1+d0)))
        assert fail(L0)<0.
        assert 3+1.5/L0<A*t*t/(2*V)
        assert gamma/((A+.2)*(1+d0))>=c
        for L in np.geomspace(L0,40000,5000):
            assert fail(L)<0
            d=2*exp(-L)
            assert d**2/L<=.2
    v=-4/pi**2*log(cos(.8742*pi/2))
    q=(3*.8742-2)/(36*v)
    print('reference limiting coefficient',q)
    assert q>.02621157
    assert (.5*log(1.025/.124))**2+.25*(1+2/3)<2.
    assert 2/(8*.03**2)<300
    print('final arithmetic passed')

if __name__=='__main__':
    test_rows()
    density()
    constants()
    rng=np.random.default_rng(54933)
    for r0,sig in [(.87,.002),(.79,.025),(.8742,.0002)]:
        for n in (2,7,26,120,800):
            sample(n,r0,sig,rng)
