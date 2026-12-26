"""Numerical checks of frequency counts, extra high-energy estimates and sparsification."""
from math import pi, sqrt, ceil, log, exp
import numpy as np
from itertools import product
from numpy.linalg import svd, norm
rng=np.random.default_rng(562)
def direction_counts():
    peak=full=mass=low=tail=0.
    for n in [64,257,1024,4096,16384]:
        h=2*pi/n
        s=h*h
        dirs=np.exp(1j*np.arange(n)*h)
        for v in rng.uniform(0,2*pi,30):
            z=np.abs(np.real(dirs*np.exp(-1j*v)))
            for K in [1,1.5,2,8,32]:
                bad=z<K*h
                peak=max(peak,np.sum(bad)/K)
                mass=max(mass,h*np.sum(1./z[~bad]**2)*K*h)
            for a in [1e-10,s/20,s,h/4,h,2*h,h**.5]:
                lim=(z*a<2*s)
                x=h*np.sum(lim)*min(1,a/h)**2
                if a<=2*h:low=max(low,x/h)
                w=(z*a>max(s,a*a/2))
                tail=max(tail,h*np.sum((a/z[w])**2)/(a+h))
            for e in [h,h**.75,h**.25]:
                for r in [.33,.9,1.1,1.87,2,2.05,4]:
                    a=np.mean(abs(abs(dirs+r*np.exp(1j*v))-1)<=e)
                    full=max(full,a/(sqrt(e)+h))
    assert peak<20 and mass<30 and low<80 and tail<40 and full<10
    print("Bad counts, truncated inverse, commutator, divergence, radial counts",
          *(round(float(x),5) for x in [peak,mass,low,tail,full]))

def conjugation():
    # General directional zero-mean multiplier with two slow modes.
    # Differentiate phases by Fourier interpolation on a fine grid.
    m=256
    x,y=np.meshgrid(np.arange(m)*(2*pi/m),np.arange(m)*(2*pi/m))
    def deriv(f,axis):
        sh=[1,1];sh[axis]=m
        return np.fft.ifft(np.fft.fft(f,axis=axis)*
              np.fft.fftfreq(m,1/m).reshape(sh),axis=axis)
    err=0.
    for t in [.13,.32,.58,.98]:
        n1,n2=np.cos(t),np.sin(t)
        q=2*n1-3*n2
        if abs(q)<.05:continue
        B=.009+.16*np.cos(x)+.31*np.sin(2*x-3*y)
        g=-.16/(2*n1)*np.sin(x)+.31/(2*q)*np.cos(2*x-3*y)
        U=np.exp(1j*g)
        f=np.exp(1j*(7*x-4*y))
        r=2*(n1*deriv(U*f,1)+n2*deriv(U*f,0))+(B-2)*U*f
        err=max(err,np.max(np.abs(r-U*f*(2*(7*n1-4*n2)+.009-2))))
    assert err<1e-10
    print('Gauge conjugation error',float(err))
    # Costs for changing a common angular phase and for a free transformed pair.
    worst=0.
    for h in [.01,.003,.0001,.000001]:
        s=h*h
        for k in range(500):
            u,a=rng.uniform(-1,1,2)
            b=h**1.5*u
            m=np.exp(1j*a)
            l=-m*np.exp(1j*rng.uniform(-4,4)*h)
            p=m*(1-b/2+s*rng.uniform(-3,3)+1j*h*rng.uniform(-3,3))
            r=l*(1-b/2+s*rng.uniform(-3,3)+1j*h*rng.uniform(-3,3))
            q=p-r
            worst=max(worst,abs(abs(q)-2*sqrt(1-b))/s)
            assert abs(m-q/abs(q))<10*h
            assert abs(abs(q)-2*sqrt(1-b))<50*s
            G=rng.uniform(-1,1)+1j*rng.uniform(-1,1)
            assert abs(((m+l).conjugate()*G).real)<4.001*h*abs(G)
    print('Free resonant radius error divided by scale',worst)

def geometry():
    # Sampled lattices, including elongated cells. Select well-spaced near-circle points.
    peak=0.
    for h in [.13,.07,.04,.027]:
        for u in [.1,1.,3.,9.]:
            b=h**1.5
            G=b*np.array([[1/u,.07/u],[0,u]])
            A=1/np.linalg.det(G)
            w=np.linalg.inv(G)
            lim=np.ceil(2.2*norm(w,axis=1)).astype(int)
            i=np.arange(-lim[0],lim[0]+1)
            pts=[]
            for j in range(-lim[1],lim[1]+1):
                z=G[0,0]*i+(G[0,1]+1j*G[1,1])*j
                pts.extend(z[abs(abs(z)-2)<h*h])
            pts=np.array(pts)
            angles=np.angle(pts)
            sel=[]
            for idx in np.argsort(angles):
                if not sel or angles[idx]-angles[sel[-1]]>=h:
                    sel.append(idx)
            peak=max(peak,len(sel)/(1+A*h*h))
            for k,l in zip(sel,sel[1:]):
                gap=angles[l]-angles[k]
                if gap>8*h:continue
                v=pts[l]-pts[k]
                assert .5*h<=abs(v)<=20*h
                assert abs(np.real(v/pts[k]))<100*h*h
            # Consecutive slopes from all nonzero lattice vectors of length <= 8h.
            mesh=np.ceil(8*h*norm(w,axis=1)).astype(int)
            i,j=np.meshgrid(np.arange(-mesh[0],mesh[0]+1),np.arange(-mesh[1],mesh[1]+1))
            vec=G[0,0]*i+(G[0,1]+1j*G[1,1])*j
            keep=(abs(vec)<=8*h)&(np.gcd(abs(i),abs(j))==1)
            slopes=np.sort(np.angle(vec[keep]))
            if len(slopes)>2:
                assert np.min(np.diff(np.r_[slopes,slopes[0]+2*pi]))+1.e-12>=1/(A*64*h*h)
    print('Selected annulus points / (1 + area * scale)',peak)
def high():
    for j in [10,16,24,32,64,128]:
        h=2.**(-j)
        r=h**.75
        t=r/h**2
        cost=sum(min(1,4.**k/t)**2/4.**k for k in range(3*j))
        assert cost<=4/t and h**1.5/r<=1./sqrt(t)
        assert abs(1./sqrt(t*h)/h**.125-1)<1.e-8
        # high cutoff D~1/s, scaled F_D * F_E /s times sqrt(h)
        assert (h**1.5)**2/(h*h)*sqrt(h)<1
        assert h**.75+4*h<3*h**.25
        for a in [-5,-3,-2,0]:
            d=h**(-2)*2**a
            other=d/4
            assert abs(sqrt(h*other)/d**.25-sqrt(other/d)*(h*h*d)**.25)<1.e-8
    print("High cutoff and angular summations passed.")
def factor():
    # Variance diagonal and symmetrization. Record all small independent mask outcomes.
    n=15
    V=np.diag(1./np.sqrt(1+np.arange(n)))
    g=np.array([.2,.07,.04,.1])
    rho=np.array([.8,.3,.22,.5])
    sums=[]
    rdiag=[]
    for j,q in enumerate(g):
        T=np.roll(np.eye(n),j+1,axis=0)
        a=V@(T+T.T)@V
        bound=2*V@np.diag(np.diag(T@V@V@T.T+T.T@V@V@T))@V
        assert np.min(np.linalg.eigvalsh(bound-a@a))>=-1.e-12
        sums.append(a*q)
        rdiag.append(np.diag(bound)*q*q)
    A=np.array(sums)
    B=np.array(rdiag)
    expv=((1/rho-1)@B).max()
    u=np.max(B/rho[:,None]**2)
    left=mid=diag=0
    for cls in product([0,1],repeat=len(g)):
        prob=np.prod(np.where(cls,rho,1-rho))
        coeff=np.array(cls)/rho-1
        left+=prob*norm(np.tensordot(coeff,A,axes=1),2)
        d=((coeff**2)@B).max()
        diag+=prob*d
        mid+=prob*np.mean([norm(np.tensordot(sign*coeff,A,axes=1),2)
                          for sign in product([-1,1],repeat=len(g))])
    assert left<=2*mid and diag<=u*log(n)+(np.e-1)*expv
    print('Mean mask error, twice symmetrized estimate, expected diagonal max',
          round(left,6),round(2*mid,6),round(diag,6))
    # Trace instead of squared Hilbert-Schmidt on a sparse list.
    a=rng.normal(size=(8,11))+1j*rng.normal(size=(8,11))
    b=rng.normal(size=(11,5))+1j*rng.normal(size=(11,5))
    assert svd(a@b,compute_uv=False).sum()<=norm(a)*norm(b)
    assert 2*exp(6)*sqrt(4*200)<3.e4
    assert 1.43*sqrt(.7)*pi**2<12
    print('Trace and sparse-mask constant tests passed.')

if __name__=="__main__":
    direction_counts()
    conjugation()
    geometry()
    high()
    factor()
