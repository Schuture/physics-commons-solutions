"""Numerical checks for the refined N^(5/3) bound and the resulting constants."""
from math import exp,ceil,sqrt,log,pi
import numpy as np
from power import polys
rng=np.random.default_rng(47244)
def curv():
    # Check the inequalities on Q, also near a=3,5 where the argument
    # using just the first derivative would fail.
    agrid=np.r_[np.linspace(0.,6.,101),np.sqrt([1.,11.,12.,13.,17.]),
                1+np.array([-1,1])*1.e-6,3+np.array([-1,1])*1.e-7,5-1.e-9]
    N=2**15
    phi=pi*np.arange(N)/(2*N)
    X=np.cos(phi)
    Y=X**2
    peak=np.zeros(4)
    for a in agrid:
        P,Q=polys(a,X)
        t=a*a-1
        D1=-9216*Y**2+1664*t*Y-48*t*t-128*t
        D2=-18432*Y+1664*t
        assert abs(D1[0]+48*(t-24)*(t-8))<1.e-8
        assert abs(D2[0]-128*(13*t-144))<1.e-8
        if 10<=t<=12:
            assert min(abs(D1[Y>=.99]))>=1000
        else:
            assert min(abs(D2[Y>=.99]))>=1300
        # Refined length estimate using v<=|X|<=2v.
        for v in (.75,.51,.35,.12,.06,.02,.001):
            J=(X>=v)&(X<=2*v)
            for q in (1.e-14,1.e-10,1.e-6,1.e-4,.01,1.,100.):
                step=pi/(2*N)
                mask=J&(abs(Q)<=2*q)
                for ix in [mask&(Y<.99),mask&(Y>=.99)]:
                    runs=np.where(np.diff(np.r_[0,ix,0]))[0].reshape(-1,2)
                    if len(runs):
                        size=(np.diff(runs).max()-1)*step
                        vals=[size*sqrt(v)/q**.25,size/q**(1./6)]
                        peak[:2]=np.maximum(peak[:2],vals)
                        assert vals[0]<=40 and vals[1]<=40
    print('Q derivative tests passed. Maximum scaled lengths',peak[:2])

def refined():
    # Sum over dyadic energies. Verify the sharper first-term estimate
    # on graph pieces, as well as area, exponent and sublevel constants.
    peak=np.zeros(4)
    for _ in range(25000):
        n=float(rng.integers(32,300000))
        S=10.**rng.uniform(0,3)
        p=10.**rng.uniform(-6,log(48**2,10))
        v=10.**rng.uniform(-3,0)
        q=max(1.e-20, S**3/n**2)*10.**rng.uniform(0,10)
        K=q/(v*v*p**1.5)
        b=.1*n**(-2/3)*K**(-1/3)
        rho=2*S/(n*n*sqrt(p))
        area=2*b*(2*K*b*b+rho)*n*n
        assert area<.40401
        L=min(150*sqrt(p),40*q**(1./6),40*q**.25/sqrt(v))
        if q>1.e7*v**3:continue
        lim=100*sqrt(S)*v*sqrt(p)/sqrt(q)
        u=min(n*L,lim)
        assert u<=200*S**(1./6)*n**(2./3)
        count=(2+lim)*(1+L/b)
        total=min(1+n*L,count)
        split=2+u+(2+lim)*L/b
        assert total<=split*(1+1e-8)
        assert split<=1.e6*sqrt(S)*n**(2./3)
        f=sqrt(S)*n**(2./3)
        peak=np.maximum(peak,[area,u/f,total/f,split/f])
    for n in range(10,300):
        L=225.+n
        M=exp(L/3)
        T=2.**np.arange(int(log(M*M,2))+1)
        S=1000*(T+L**6)
        assert max(S)<=2000*M*M
        assert np.sum(S/np.sqrt(T))<1.e4*M
        assert np.sum(np.sqrt(S)/T)<100*L**3
        assert 2*(L+log(1.e6))/log(2)+2<4*L
        assert 2*100*100/pi+8<1.e4
        assert 1.e4*1500*1.e4*60<1.e13
        assert 2000/M**2<.01
    print('Area, first-term ratio, total and split bounds',peak)

def direct():
    # Test the mesh interpolation at fixed random phases.
    from polygon_algebra import G_matrix
    peak=0.
    for n in (5,13,41):
        h=pi/n
        grid=.03125
        v0=np.exp(1j*h*np.arange(2*n))*np.sqrt(1+.259*h*h)
        v=grid*np.rint(v0/grid)
        eta=rng.choice([-1.,1.],n)
        G,_=G_matrix(n)
        def value(x):
            z=np.exp(1j*np.real(v[:,None]*np.conj(x)))*np.tile(eta,2)[:,None]
            P=(G@z)*np.conj(z)
            y=.5*P.sum(0).real-.3+.3/n
            g=(np.imag(P)*v[:,None]).sum(0)
            return y,abs(g)
        # Coarse grids and random samples. Use a shorter period model
        # for testing the derivative estimate.
        x=2*pi/grid*np.arange(200)/200
        y,g=value((x[:,None]+1j*x[None,:]).ravel())
        u=2*pi/grid*(rng.random(10000)+1j*rng.random(10000))
        y1,g1=value(u)
        r=max(np.max(g),np.max(g1))/max(np.max(abs(y)),np.max(abs(y1)))
        peak=max(peak,r)
        assert r<=3
    print('Sup gradient test ratio on small models',peak)

def constants():
    for L in (93,110,200,500,770,1000,12000,1.e5):
        assert 2*log(1.e9/pi**2+1)<.40*L
        assert log(2)+4.40*L<1.27**2*L/(4*.091)
        assert (1.27+.001)/(1-3*pi*sqrt(2)/1000)<1.30
        assert 1.31*pi*pi*sqrt(.7)<11
        assert 11**(2./3)>1 and 2./3*(135+log(11)+.5*log(135))>=93
    assert 2./3*(375/11)**2>770
    assert (1.63*20*exp(1./800)+4.02)<37 and 37*pi*pi<375
    assert (1.63*exp(.5)+.1)<2.8 and 2.8*pi*pi<28
    assert 7.3**2/(800*exp(1))<.0246
    assert 3.e-7*exp(690)/770**15>14*770
    for L in (770,1000,3000,11999,12000,10**5,10**7):
        if L<12000:
            assert log(2)+12*L+log(100)<40*L-21*L
            bound=log(60*20*1.e8)+5+7.5*log(L)+.0246*L-L/6
            assert bound<-29.
        else:
            bound=log(60*1.e8)+12.5*log(L)+15*sqrt(L)-L/6
            assert log(2)+12*L+log(100)<24*L-.21*300**2
            assert bound<-216.
        if L in (770,12000):print('Log of expected sum bound',L,bound)
    for K,c in [(11,.0023),(375,2.1e-5),(28,.00067)]:
        val=.00595*pi*pi/(1.01**2*K**(4/3))
        print('Width coefficient',K,val)
        assert val>=c
    assert .006/(1+exp(-135))>.00595
    assert 2.1e-5/16>=1.3e-6 and .00067/16>4.e-5
    print('Refined scalar, product and width constants passed.')
if __name__=='__main__':
    curv()
    refined()
    direct()
    constants()
