"""Tighter estimates in the passage from angular intervals to physical momenta.
Supplementary numerical tests only. Run with a single BLAS thread.
"""
from pathlib import Path
from math import log, exp, pi, sqrt
import mpmath as mp
import numpy as np
rng=np.random.default_rng(241121)

def rows():
    peak=np.zeros(5)
    for n in (13,45,133,257):
        h=pi/n
        L=log(n)
        r=sqrt(1+.259*h*h)
        g=1.e-6*h*h
        v=g*np.rint(r*np.exp(1j*h*np.arange(2*n))/g)
        ell=np.arange(1,n,2)[:,None]
        z=v[None,:]+v[(np.arange(2*n)+ell)%(2*n)]
        wt=.30/n/np.sin(ell*h/2)
        radii=2*r*np.cos(ell*h/2)
        for norm in (0.,.003,.4,.499,.5,.82,1.,1.02,1.8,2.99,4.5):
            for shift in rng.uniform(0,h,3):
                u=norm*np.exp(1j*shift)
                d=abs(abs(u-z)**2-1)/h**2
                for T in (1.,3.,11.,.15/h**2,.25/h**2,2/h**2,16/h**2):
                    if T<1:continue
                    count=np.sum(d<=T,axis=1)[:,None]
                    mass=np.sum(count*wt)+.30/n
                    peak[0]=max(peak[0],mass/(L*sqrt(T)))
                    if norm>0 and T*h*h<.25:
                        peak[1]=max(peak[1],np.max((count-2)*np.sqrt(norm*radii/T)))
                    a=np.sum(wt/(1+d)*((1+d)>=T))+.3/n*(1+abs(norm**2-1)/h**2>=T)/(1+abs(norm**2-1)/h**2)
                    peak[2]=max(peak[2],a*sqrt(T)/L)
        peak[3]=max(peak[3],(np.sum(1/ell)-.5*L))
        peak[4]=max(peak[4],(np.sum(1/(ell*np.sqrt(radii)))-.5*L/(2**.25)))
    assert np.all(peak<np.array([2.,4.5,4.,1.,3.]))
    print('Row mass, direction count, integrated mass, two harmonic errors',peak)

def cutoffs():
    # Read the actual intervals and test their common normalized vector.
    z=(Path(__file__).resolve().parents[1]/'output/chords.txt').read_text().splitlines()
    cuts={1:[], -1:[]}
    for l in z:
        if l.startswith('Tail'):s=int(l.split()[2][2:])
        if l.startswith('Core'):
            pair=tuple(int(t)*1.e-6 for t in l.split()[1].split('..'))
            cuts[s].append(pair)
    def raw(x,s):
        ll,rr=np.array(cuts[s]).T
        u=(x[:,None]-ll-.1e-6)/.9e-6
        u[:,0]=1.
        v=(rr-.1e-6-x[:,None])/.9e-6
        a=np.clip(np.minimum(u,v),0,1)
        assert min(np.max(a,axis=1))>1-2.e-10
        if np.any(a>0):
            k,j=np.where(a>0)
            assert np.min(np.maximum(0.,x[k]-1.e-8)-ll[j])>=0.
            assert np.min(rr[j]-x[k])>0.
        return a
    edges=np.unique(np.r_[np.array(cuts[1]).ravel(),np.array(cuts[-1]).ravel()])
    x=np.clip((edges[:,None]+np.linspace(-3e-6,3e-6,51)).ravel(),0,.500001)
    x=np.sort(np.unique(x))
    x=x[np.r_[True,np.diff(x)>1.e-9]]
    chi=(raw(x,1)[:,:,None]*raw(x,-1)[:,None,:]).reshape(len(x),-1)
    assert np.min(np.linalg.norm(chi,axis=1))>1.-1e-8
    chi/=np.linalg.norm(chi,axis=1)[:,None]
    m=np.max(np.linalg.norm(np.diff(chi,axis=0),axis=1)/np.diff(x))
    assert m<2.e8
    # Norm of a vector of commutators using absolute entries.
    mx=0.
    for _ in range(12):
        j=rng.integers(len(x),size=22)
        C=chi[j]
        e=rng.normal(size=(22,22))
        D=(e+e.T)*np.exp(-np.abs(x[j,None]-x[j])/0.065)
        D=np.diag(np.sum(abs(D),axis=1)+.2)-D
        f=rng.normal(size=22)
        xf=f[:,None]*C
        assert abs(np.linalg.norm(xf)-np.linalg.norm(f))<1.e-8
        R=D@xf-C*(D@f)[:,None]
        d=np.linalg.norm(C[:,None,:]-C[None,:,:],axis=2)
        w=np.linalg.norm((abs(D)*d)@abs(f))
        if w:
            mx=max(mx,np.linalg.norm(R)/w)
        assert np.linalg.norm(R)<=w+1.e-10
        assert np.linalg.norm(D@f)>=.2*np.linalg.norm(f)-np.linalg.norm(R)-1.e-8
    print('Normalized cutoff test, counts, max slope and commutator ratio', [len(cuts[s]) for s in (-1,1)],m,mx)

def taylor():
    mp.mp.dps=145
    peak=np.zeros(5)
    # Include offsets far below the radial cutoff where replacing the
    # signed transverse coordinate by distance would not be justified.
    for L in (30,50,80,93,115):
        n=int(mp.floor(mp.exp(L)/4))*4+1
        h=mp.pi/n
        R=min(10**12*L**4,int(mp.mpf('1.e-7')*h**(-mp.mpf(2)/3)))
        g=mp.mpf('1.e-6')*h*h
        r=mp.sqrt(1+mp.mpf('.259')*h*h)
        v=lambda j:r*mp.exp(1j*h*j)
        w=lambda j:g*mp.mpc(mp.nint(v(j).real/g),mp.nint(v(j).imag/g))
        for trial in range(120):
            j=int(n*rng.uniform())
            e=mp.exp(1j*h*j)
            p=mp.mpf(str(rng.uniform(-1,1)))*R*h/2
            a=mp.mpf(str(rng.choice([0.,-.5,.5,.001,rng.uniform(-.5,.5)])))
            u=p+1j*a
            i=int(rng.choice([1,-1,2,-2,11,-13,202]))
            l=int(R*rng.uniform(-.4,.4)/abs(i))
            if (l-i)%2==0:l+=1
            t=i+l
            f=mp.exp(1j*h*t)
            du=(w(j)+w(j+t)-w(j+i)-w(j+l))/(h*e)
            du0=-4*r*mp.sin(i*h/2)*mp.sin(l*h/2)*mp.exp(1j*h*t/2)/h
            vals=[abs(du)/(R*h),
                  abs(du-du0)/h,
                  abs(mp.re(du0/f)+r*i*l*h)/(R*h)**3,
                  abs(2*r/h*mp.re((1-1/f)*u)+2*t*a)/(R**3*h**2)]
            x=abs(u)
            assert abs(x-abs(a))<=2*R*h
            D=(abs(r+h*u)**2-1)/h**2
            D2=(abs(-r*f+h*(u+du))**2-1)/h**2
            target=mp.mpf('.518')+2*(a-i)*(a-l)
            err=abs(D+D2-target)
            vals.append(err)
            assert err<mp.mpf('1e-5')
            peak=np.maximum(peak,np.array(vals,float))
    assert np.all(peak[:4]<[1.e3,4.001e-6,1.e9,1.e10])
    print('Taylor checks for signed transverse coordinate, exact-scale rounding',peak)

def short_terms():
    worst=0.
    for R in (1,2,10,100,101,1000):
        n=int(600*R)
        s=np.sum(n//np.arange(1,n+1))
        worst=max(worst,s/(n*(1+log(n))))
    assert worst<=1.
    print('Hyperbolic pair count ratio',worst)

def margins():
    for L in (93,94,100,132,225,1150,1.e5,1.e20):
        rh=log(10**12)+4*log(L)
        lh=log(pi)-L
        assert lh+rh*1.5<log(1.e-10)
        assert lh+rh+log(L)<log(1e-18)
        assert 1+log(600)+rh<L
        assert exp(-rh/2)+2e10*exp(lh+rh+log(L))<3.e-8
        assert .301**2/.9999<.091
        assert log(2)+14*log(10)+5*L<log(2)+5.35*L<1.4**2*L/(4*.091)
        assert 1.4+.17/sqrt(L)+.001<1.42
        assert 2*.3*(.5+1/L)+.001<.31
        assert .31*2*pi<2
        assert (.5+1/L)/2**.25+2/L<.46
        assert .3*(1.+2./L+4.5*sqrt(2)*.46)+.001<2.
        assert (4*L)*exp(-rh/4)<.0040001
        assert 2*4.e-6+1.e10*1.e-20+3000.e-18<1.e-5
    assert 2**.5*pi*sqrt(1.001)<4.5
    assert 2+4*pi+4+18*sqrt(.5/.24)+1<50
    assert 1./.9*2*50<200
    assert (.00004-.000001-3.e-8)/sqrt(2)>2.7e-5
    assert 1/(.999-.004)<1.01
    assert (1.00404)**2/(2.7e-5-.004**2*1.01)<1.e5
    for t in (135.,140.,150.,170.,300.,340.,1.e6,1.e12):
        L=2./3*(log(12)+.5*log(t)+t)
        assert L>=93 and L+.01<.7*t
    print('All new cutoff and exponent margins passed.')
if __name__=='__main__':
    rows()
    cutoffs()
    taylor()
    short_terms()
    margins()
