"""Tests of dual tilt identity, smoother time sampling and constants.
These quadratures are numerical checks only.
"""
from math import log,exp,sqrt,cos,pi,erf
from energy_tilt import Model,profile,tilted,grid,np
from period_tuning import integrate
from flat_search import Orbit
from scipy.optimize import minimize_scalar

def pilot():
    # Try period and erosion constants in the curvature bound, with a
    # perturbative comparison of the skew resolvent against s=0.
    def cost(d0=.133,r=.874,z=.002,C0=13.,A=90):
        L=log(2/d0)
        n=np.ceil(A*L/d0**2)
        v=-4/pi**2*log(cos(pi*r/2))
        a=1-r
        c=(2*a/((r/2)*(1-r/2)))/pi
        c0=np.arccosh(1/cos(pi*r/2))/pi
        s=2*(1-.5/n)*d0/(3*v)
        h=1+s/pi*(c0*log((n+1)/a)+s*c0*sqrt(n/a)/c)
        p=log((C0/z)*n)+log(1+sqrt((1+c0/(pi*a))*h))-n*s*s*v/8
        return p+.5*log(3.6*n*s/(4*pi)),(3*r-2-12*z)/A/(1+d0)
    for C in [13,7,4]:
        for z in [.002,.003,.004,.005,.006,.008]:
            for A in range(80,126):
                prob,coeff=cost(.133,.876,z,C,A)
                if prob<0:break
            print('pilot C',C,'z',z,'A',A,'log probability',prob,'coefficient',coeff)

def check_pole():
    rng=np.random.default_rng(987742)
    for n in (1,2,5,10):
        a,b=grid(n,.87)
        a=a*n+rng.uniform(-.002,.002,n)
        b=b*n+rng.uniform(-.002,.002,n)
        ref=Model(a,b,0.)
        inv=Model(a,b,1.)
        actual=Model(a,b,.5)
        H0=np.prod(ref.z/np.sqrt(a*b))
        G=-log(cos(.874*pi/2))/pi
        residual=0.
        for s in [-1.,-.2,-.1,.1,.15,.6]:
            C,*_,k=tilted(ref,-s)
            J,*_,j=tilted(inv,s)
            T,*_,p=tilted(actual,s)
            _,*_,r=tilted(ref,s)
            h=np.prod(J/np.sqrt(a*b))
            x,f,I,Df,w,eps=profile(ref,C,-s,m=48)
            _,g,U,Dg,_,eps1=profile(inv,J,s,m=48,pole=True)
            residual=max(residual,eps,eps1,abs(np.sum(w*f*Dg)-np.sum(w*g*Df)),
                         abs(U/h-np.sum(w*f/x)),abs(1/h-1+s/pi*np.sum(w*f/x)))
            assert residual<2.e-7
            assert np.sum(w*f*f)*.39<=I
            assert 1/h<=1+abs(s)/pi*sqrt(n*G/(.39*.126))
            assert p<=r+.5*log(H0/h)+1.e-11
            if s>0:assert p<=r+1.e-10
        print('tilted adjoint n',n,'maximum error',residual)
    assert 2*sum(.124/((j+.438)*(j+.562)) for j in range(40))>1.23>.39*pi

def samples():
    rng=np.random.default_rng(45)
    for n in (3,9,19):
        P=128*n
        sp,_,_=integrate(*grid(n,.87),P,4)
        o=Orbit(sp,28)
        x=np.arange(P*6)/6
        y=rng.uniform(0,2*pi,n)
        vals=o.batched((x[:,None]*sp.omega)%(2*pi)+y,tol=1.e-11)[0]
        m=0.
        for sign in [-1.,1.]:
            for t in [1.,10.,27.,80.]:
                g=np.exp(t*(sign*vals-max(sign*vals)))
                ratio=np.mean(g)*P*sqrt(3.6*t/(2*pi))
                assert ratio>1/.999
                m=max(m,1./ratio)
        print('n',n,'curvature bound divided by minimum tested integral',
              m)

def constants():
    for i,j,limit,cost in [(1,1,.64,0.),(2,10,.27,.72),(11,30,.265,.921),
                             (31,100,.42,.42),(101,300,.69,.16),(301,4000,1.04,.064)]:
        vals=[]
        for l in range(i,j+1):
            t=sqrt(l-.705)
            vals.append((t+3.705/t+.68*(1+3.705/t**2))/sqrt(max(l,700)))
        print('row range',i,j,max(vals),limit)
        assert max(vals)<limit<.68*(1.60-cost)
    for d,A,C,v,r,gamma,c in [(.134,105,6500,.66,.874,.598,.005),
                                 (.5,175,6500,.66,.874,.598,.00227),
                                 (.5,127,500,.564,.84,.22,.00115)]:
        L0=log(2/d)
        m=A*L0/(d*d)
        H=1+.75/(pi*.126)
        y=(1-.5/m)/3.
        alpha=A*y*y/(2*v)
        def test(L):
            t=2/(3*v*pi)*sqrt((A+.2)*L*v*pi/(4*.39*.126))
            a=log(1+sqrt(H*(1+t)))
            b=log(C*(A+.2)*L/4)+2*L
            p=.5*(log(3.6*(A+.2)*L/(12*pi*v))+L)
            return a+b+p+log(1.001)-alpha*L
        print('d A C m y alpha slope logprob coeff',d,A,C,m,y,alpha,
              2.5+1.75/L0,test(L0),gamma/((1+d)*(A+.2)))
        assert test(L0)<0
        assert test(L0)==max(test(L) for L in np.geomspace(L0,1.e6,5000))
        assert alpha>2.5+1.75/L0
        assert m>700
        assert gamma/((1+d)*(A+.2))>c
        assert erf(sqrt(3.6/2)*10)>.9999

if __name__=='__main__':
    pilot()
    constants()
    check_pole()
    samples()
