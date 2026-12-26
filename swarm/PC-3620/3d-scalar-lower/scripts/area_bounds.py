"""Numerical arithmetic and extremum tests for the momentum bounds."""
from math import pi,sqrt,cos,acosh,log,exp
from period_tuning import Spectrum,grid,np,integrate
from flat_search import Orbit

params=[
(.133,.875,300,81,.0064),(.5,.875,300,145,.0027),
(.5,.84,40,107,.0015),(.133,.84,40,61,.0035),(.5,.875,60,128,.0023),
(.05,.875,300,66,.00845),(.01,.875,300,54,.0107),
(2*exp(-8),.875,300,44,.0133), (2*exp(-32),.875,1000,30,.02)]

def constants(d0,r,C,A,b):
    L0=log(2/d0)
    V=-4*log(cos(.5*pi*r))/pi**2
    k=acosh(1/cos(.5*pi*r))*2/pi**2
    N=A*L0/d0**2
    m=k*log(N/(1-r))/N
    s=(1-(3*r-2)/(2*N))/3-.5*(1+d0)*m/d0
    v=V+N*m*m+4*(pi/C+pi*pi/(4*C*C*N))*m
    Gamma=3*r-2-2*sqrt(3)*pi/C-1.5*(pi/C)**2/N
    g=Gamma/(1+d0)/(A+d0*d0/L0)
    B=A+d0*d0/L0
    D=s*A**.5
    T=m/d0
    def prob(L):
        return log(2.002*C*B*L/4)+.5*log(2*B*L*s*(s+T)/v)+(2-A*s*s/(2*v))*L
    print('params',d0,r,C,A,b)
    print('N M v y gamma coeff log slope',
            N,T,v,s,Gamma,g,prob(L0),2+1.5/L0-A*s*s/(2*v))
    return g,prob(L0)
def scan():
    print('selected candidate rows')
    for params0 in params:constants(*params0)

if __name__=='__main__':scan()

def grid_checks(d0,r,C,A,b):
    L0=log(2/d0)
    V=-4*log(cos(.5*pi*r))/pi**2
    k=acosh(1/cos(.5*pi*r))*2/pi**2
    N=A*L0/d0**2
    B=A+d0**2/L0
    m=k*log(N/(1-r))/N
    s=(1-(3*r-2)/(2*N))/3-.5*(1+d0)*m/d0
    v=V+N*m*m+4*(pi/C+pi*pi/(4*C*C*N))*m
    T=m/d0
    assert s>.32 and s<1/3 and T<.02 and .56<v<.69
    assert 2*pi/C<1-r and 2*pi/C<r
    assert N>500
    assert (1+pi/(2*C*N))**2+r+2*pi/C+pi*pi/(2*C*C*N)<2.
    assert A*s*s/(2*v)>2+1.5/L0
    assert (3*r-2-2*sqrt(3)*pi/C-1.5*(pi/C)**2/N)/((1+d0)*B)>b
    for L in np.linspace(L0,280,1001):
        d=2*exp(-L)
        n=np.ceil(A*L/d**2)
        t=n*s*d/v
        ma=k*log(n/(1-r))/n
        h=pi/(2*C*n)
        # avoid overflow in n*m*m
        va=V+n*ma*ma+4*(2*h*n+h*h*n)*ma
        lam=1.-(3*r-2)/(2*n)
        assert ma/d<=T+1.e-12 and va<=v+1.e-12
        assert s<=lam/3-.5*(1+d)*ma/d+1.e-12
        pref=C*n*sqrt(2*t*(s*d+ma))
        q=log(2*(1+pref))-.5*t*s*d
        q0=log(2.002*C*B*L/4)+.5*log(2*B*L*s*(s+T)/v)+(2-A*s*s/(2*v))*L
        assert q<=q0+1.e-9 and q0<0
        assert pref>1000
        assert (3*r-2-2*sqrt(3)*pi/C-1.5*(pi/C)**2/n)/(1+d)/n>=b*d*d/L

def variation():
    rng=np.random.default_rng(16345)
    worst=0.
    for n in [2,4,9,16]:
        C=64
        P=C*n
        # Use the original period method for generating test trajectories.
        s,_,_=integrate(*grid(n,.83),P,4)
        o=Orbit(s,24)
        x=np.arange(0.,P,1/8)
        a=rng.random(n)*2*pi
        z=(x[:,None]*s.omega+a)%(2*pi)
        # split batches to limit temporary memory
        q,d=[],[]
        for u in np.array_split(z,len(z)//128):
            y,b,*_=o.valgrad(u,tol=1.e-11)
            q.extend(y)
            d.extend(b@s.omega)
        q=np.array(q)
        d=np.array(d)
        for t in [-5.,-1.,1.,5.,20.]:
            w=np.exp(t*q-(t*q).max())
            rhs=w.mean()+.5*P*abs(t)*np.mean(w*abs(d))
            rhs2=w.mean()+.5*P*abs(t)*np.sqrt(np.mean(w)*np.mean(w*d*d))
            assert rhs>1 and rhs<=rhs2
            worst=max(worst,1/rhs)
    print('variation test max ratio',worst)
if __name__=='__main__':
    for row in params:grid_checks(*row)
    print('finite parameter checks passed')
    variation()
