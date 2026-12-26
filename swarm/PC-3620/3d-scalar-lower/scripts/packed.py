"""Small irregular cut tests for PACKED.md. All tests here are numerical.
The enormous constants in that file are checked by comparing logarithms."""
from math import pi,sqrt,log,exp
import numpy as np
from scipy.optimize import root
from slit_action import values
from dense_period import primitive,grid
from energy_tilt import Model,profile
from tilt import tilted
rng=np.random.default_rng(610107)

def shape(n):
    # Moderate period rounding with all areas held fixed.
    a,b=grid(n,.12)
    e=np.sqrt(np.r_[a,b])
    dat=values(e)
    P=15*n
    tar=np.r_[np.rint(P*dat[:n]/pi)*pi/P,dat[n:]]
    assert np.amin(np.diff(tar[:n]))>=pi/P-1.e-12
    for t in [.25,.5,.75,1.]:
        x=root(lambda x:values(x)-dat-t*(tar-dat),e,tol=1.e-12)
        assert np.amax(abs(x.fun))<2.e-9
        e=x.x
    dat,s,_,_=values(e,full=True)
    A,B=e[:n],e[n:]
    a,b=A*A,B*B
    assert min(n*n*dat[n:])>1/100.
    assert abs(n*max(abs(np.sqrt(np.concatenate(grid(n,.12)))-e)))<pi/30+.00001
    def deriv(z):
        # k' in the right upper quadrant
        q=z[...,None]**2
        return np.prod((q-s.z)/(np.sqrt(q-a)*np.sqrt(q-b)),axis=-1)
    th,w=np.polynomial.legendre.leggauss(104)
    th=.5*pi*(1+th)
    w=w*pi*.5
    p=.5*(A+B)-.5*(B-A)*np.cos(th[:,None])
    wt=.5*(B-A)*np.sin(th[:,None])*w[:,None]
    _,val=primitive(e,p)
    assert np.amax(abs(dat[n:]-(val*wt).sum(axis=0)))<1.e-9
    assert np.amin(val-np.sqrt((p-A)*(B-p)))>-1.e-10
    arc=0.
    for j in range(n//2,n-1):
        x=(B[j]+A[j+1])/2
        d=.5*(A[j+1]-B[j])
        h=dat[j+1]-dat[j]
        for f in [.05,.23,.74]:
            r=d+f*min(B[j]-A[j],B[j+1]-A[j+1])
            z=x+r*np.exp(1j*th)
            v=deriv(z)
            assert min(v.real)>-1.e-8
            # angular variation and its Dirichlet cost
            fth=((v-1)*1j*(z-x)).real
            assert abs(w@fth-(2*r-h))<1.e-9
            cost=(2*r-h)**2/(pi*(w@(fth*fth)))
            assert cost<1.00001
            arc=max(arc,cost)
    # Poisson bound of the slit height and Caccioppoli estimate on a
    # half-disk. Derivatives by k', values by the Cauchy integral.
    i=n-2
    x=(B[i]+A[i+1])/2
    r0=min(2/n,x*.7)
    gridx=np.linspace(x-r0,x+r0,41)
    source=np.r_[p.ravel(),-p.ravel()]
    mass=np.tile((val*wt).ravel(),2)
    def U(z):
        return z.imag/np.pi*np.sum(mass/abs(z[...,None]-source)**2,axis=-1)
    X=gridx+1j*r0
    for y in np.linspace(.08,1.,16)*r0:
        q=gridx+1j*y
        assert min(deriv(q).real)>-1.e-9
        assert np.amin(r0+U(X)-y-U(q))>-1.e-10
    over=r0+U(X).max()
    assert np.max(val[abs(p-x)<r0])<over
    # Bound gradient energy by twice boundary forcing plus cutoff cost.
    # Upper bound uses the maximum on the line over this half-disk.
    r=r0*(np.arange(256)+.5)/256.
    z=x+np.exp(1j*th[:,None])*r
    chi=np.minimum(1.,2.-2*r/r0)
    lhs=(r0/256)*((w@abs(deriv(z)-1.)**2)@(chi**2*r))
    rhs=2*sum(mass[abs(source-x)<r0])+8*pi*over**2
    assert lhs<rhs
    print('n',n,'period ratio',P/n,'scaled minimum separation',
          n*min(a[1:]-b[:-1]),'max angular ratio',arc,
          'gradient bound ratio',lhs/rhs)
    return a*n,b*n

def conditional(a,b):
    n=len(a)
    sep=min(a[0],min(a[1:]-b[:-1]))
    C=max(2.,1/sep,max(b-a),max(b/np.arange(1,n+1)))
    for p,j in [(0,2),(1,2),(1,n-1),(0,n)]:
        I=np.arange(p,j)
        model=Model(a[I],b[I],0.)
        _,v,J,grad,w,e=profile(model,model.z,0.,38)
        assert e<1.e-7
        assert J<=4*pi*C**3*np.sum((b-a)[I])
        assert v.max()<=4*pi*C**3
        for s in [-1.5,-.5,.5,1.5]:
            _,_,_,_,_,lr=tilted(model,s)
            assert lr<=s*s*J/(2*pi)+1.e-10
        for i in I:
            for k in range(n):
                if k in I:continue
                def u(x,y):return log(abs(x-y)/sqrt((x-a[k])*(x-b[k])))
                for y in [a[k],(a[k]+b[k])/2,b[k]]:
                    t=np.linspace(a[i],b[i],28)
                    z=np.array([u(x,y) for x in t])
                    assert np.ptp(z)<C**4/(i-k)**2
    # All partial products, including backward products and small neighbours.
    m=(a+b)/2
    largest=0
    for i in range(n):
        for x in np.linspace(a[i],b[i],7):
            for side in [-1,1]:
                ix=np.arange(i+side,(n if side>0 else -1),side)
                if not ix.size:continue
                num=np.maximum(abs(x-a[ix]),abs(x-b[ix]))
                den=np.minimum(abs(x-a[ix]),abs(x-b[ix]))
                bound=np.sqrt(np.cumprod(num/den))
                larger=np.sqrt(num/den[0])
                assert np.amin(larger-bound)>-1.e-10
                for _ in range(20):
                    roots=rng.uniform(a[ix],b[ix])
                    product=np.cumprod(abs(x-roots)/np.sqrt(num*den))
                    assert np.amax(np.maximum(product,1/product)/bound)<1+1.e-10
                    assert np.amax(np.cumprod(abs(x-roots)/abs(x-m[ix]))/bound)<1+1.e-10
                    largest=max(largest,np.max(product))
                r=(b[ix]-a[ix])/(2*abs(x-m[ix]))
                E=-.5*sum(np.log1p(-r*r))
                assert E<C**6
                assert np.amin(abs(x-m[ix])-abs(ix-i)/C)>-1.e-10
    print('n',n,'irregular-grid checks passed, C',C,'largest tested product',largest)

def powers():
    # Test the log scale, using smaller log L than required.
    for l in [1.e3,1.e4,1.e6,1.e12]:
        # l=log L, log C and constants each paid with subpowers.
        assert 1.e6*exp(-.02*l)<.01
        assert 3+1.3+.55+.05<5.5
        assert 3+1.3+1.5+.05-10<-3
        assert 3+1.3+.05<5
        assert 3+1.3+10+.5+.05<16
        assert .5+5-9+.05<-3
        assert .5+5-37.5+.05<-31
        assert .5+16-74+.05<-55
        assert 59**2/20>170
        assert 60.21*sqrt(1+log(3)/l)/200<.333
        assert 23-28+.05<-4
        assert 18+24-55+.05<-12
    for k in [100,5000,10**6,10**10]:
        t=1./k
        d=t*t
        n=k**3
        U=(1+22*t)/(1-2/n)
        V=(1-48*t)/(1+d)/(1+1/n)
        assert U<1+100*t and V>1-100*t
        assert (1+10*t)*sqrt(1-2/n)>1-100*t
        assert (1+10*t)*sqrt(1+1/n)<1+100*t
        assert (.5+10*t)/(1-d)<.5+11*t
    print('log powers and endpoint comparisons passed')

if __name__=='__main__':
    for n in [4,8,15]:conditional(*shape(n))
    powers()
