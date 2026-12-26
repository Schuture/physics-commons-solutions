"""Numerical checks for the shrinking-window count and the localization argument.
Finite intervals, angular truncation and quadrature are exploratory checks.
"""
import numpy as np
import scipy.linalg as la
from numpy import pi
rng=np.random.default_rng(191091)

def free():
    for sig in (.003,.001,.0004):
        s=sig**2
        N=int(np.ceil(2*pi/sig))
        possible=2*pi*np.arange(-6,7)/N
        traces=[]
        for c in (25.,100.,150.):
            g=c*s
            energy=np.linspace(-g-20*s,g+20*s,10001)
            first=second=0.
            for theta in np.linspace(0,2*pi/N,12,endpoint=False):
                p=np.sqrt(energy[:,None]+1)
                theta0=theta-possible[None,:]
                d2=1+p*p-2*p*np.cos(theta0)
                q2=np.clip(2-np.sqrt(np.maximum(d2,0))/(2*sig),0,1)**2
                far=np.clip(2*(abs(p-1)/sig-1),0,1)**2
                P=q2/(far+q2.sum(1,keepdims=True))
                trunc=(abs(2*p*np.cos(theta0)-2)<=g)
                F=(P*trunc).sum(1)
                inside=(abs(energy)<=g-17*s)
                outside=(abs(energy)>=g+17*s)
                assert np.min(F[inside])>.99999999
                assert np.max(F[outside])<1e-12
                first+=F.sum()*(energy[1]-energy[0])/(4*pi*12)
                second+=np.sum(F**2)*(energy[1]-energy[0])/(4*pi*12)
            assert (g-17*s)/(2*pi)<second<=first<(g+17*s)/(2*pi)
            traces.append((first*2*pi/g,second*2*pi/g))
        print('free traces divided by g/(2 pi), sigma',sig,np.array(traces).round(6))

def phase_pair():
    # Negative and positive times.  Single Fourier mode, one coefficient.
    err=err2=0.;top=0.
    for N in (96,384,1536):
        sig=2*pi/N; s=sig**2
        alpha=2*pi*np.arange(N)/N
        m=np.stack((np.cos(alpha),np.sin(alpha)),axis=1)
        delta=.4*sig**1.5
        for r in (.1,.7,1.8):
            q=sig*np.array([.8,.6])*r
            sh=lambda x:np.exp(1j*(x@q))
            ph=lambda t,n:delta*t*np.sinc(t*(n@q)/pi)*np.exp(1j*t*(n@q))
            for step in (0,1,4):
                n=np.roll(m,step,axis=0)
                for a in (-3.,-.1,.05,1.,5.):
                    t=a/s
                    assert np.min(np.linalg.norm(t*(n+m),axis=1))>=abs(t)
                    for z0 in (-3.,.5,2.):
                        u=-t+z0/sig
                        y=2*(t*n+u*m)
                        assert np.min(np.linalg.norm(y,axis=1))>=abs(t+u)
                        v=np.array([-.86,2.])/sig
                        z=y-v
                        combined=ph(t,n)*sh(-z)+ph(u,m)*sh(-2*u*m)
                        new=ph(t,n)*sh(-y)+ph(u,m)*sh(-2*u*m)
                        joined=ph(t,m)*sh(-2*(t+u)*m)+ph(u,m)*sh(-2*u*m)
                        benchmark=ph(t+u,m)*sh(-2*(t+u)*m)
                        err=max(err,float(np.max(abs(joined-benchmark))))
                        assert np.max(abs(combined-new)-np.linalg.norm(v)*np.linalg.norm(q)*abs(ph(t,n)))<1e-9
                        beta=ph(-t,n)-ph(-t,m)
                        err2=max(err2,np.max(abs(abs(beta)-abs(new-joined))))
                        den=delta*(abs(t+u)+np.linalg.norm(v)*np.sqrt(sig*abs(t)+sig**3*t*t)+sig**1.5*abs(t)**1.5)
                        top=max(top,np.mean(abs(combined))/den)
    assert max(err,err2)<1e-9 and top<30
    print('crossed phases, maximum joining errors and mean difference ratio',err,err2,top)

def rank():
    lo=10.;hi=0.;cnt=0
    for hdim in (4,17,30):
        for _ in range(100):
            j=hdim//2
            T=la.qr(rng.normal(size=(hdim*2,hdim)),mode='economic')[0].T
            A=la.qr(rng.normal(size=(hdim*2,hdim*2)))[0]
            P=A[:,:hdim+j]
            F=P.T@T.T@T@P
            eg=la.eigvalsh(F)
            eg1=la.eigvalsh(T@P@P.T@T.T)
            assert np.max(abs(eg[-hdim:]-eg1))<1e-10
            mass=eg.sum(); defect=np.sum(eg*(1-eg))
            for mu in (.02,.18,.35):
                m1=np.sum(eg>=1-mu/2)
                m2=np.sum(eg>=mu/3)
                assert m1>=mass-2*defect/mu-1e-9
                assert m2<=mass+3*defect/mu+1e-9
                # Energy estimate on all dyadic labels combined.
                g=1.; c=200/mu; s=g/c
                assert (1-mu)+16*s/g<1-mu/2
                upper=1-((1+16*s/g)/(1+mu))**2
                assert upper>mu/2
                lo=min(lo,upper/mu)
                e=rng.uniform(-1.6,1.6,hdim)
                O=la.qr(rng.normal(size=(hdim,hdim)))[0]
                H=O@np.diag(e)@O.T
                eps=rng.uniform(.001,.5)
                b=np.diag(1+eps*rng.uniform(-1,1,hdim))
                h=la.eigvalsh(H,b)
                n1,n2=(np.sum(abs(e)<=g*(1+x*eps)) for x in (-1,1))
                assert n1<=np.sum(abs(h)<=g)<=n2
                hi=max(hi,n2-n1)
                cnt+=1
    print('rank and density-change tests',cnt,'minimum upper-count margin over mu',lo,'maximum count difference',hi)

def box():
    # Free periodic projection, direct spectral norm and boundary estimates.
    for b in (50.,200.,800.,1600.):
        g=.17
        z=np.arange(-round(b/pi),round(b/pi)+1)
        p0=2*pi/b
        shift=rng.uniform(-.5,.5,2)
        val=p0**2*((z[:,None]+shift[0])**2+(z[None,:]+shift[1])**2)
        kernel=((1+val)**(-2)).sum()/b**2
        ii=abs(val-1)<=g
        number=ii.sum()
        assert kernel<2 and np.max(val[ii])<=2
        assert number/b**2<2*g and number/b**2>g/25
        boundary=1-(1-2/np.sqrt(b))**2
        assert boundary<=4/np.sqrt(b)
        assert number*boundary<8*g*b**1.5
        print('box',b,'point evaluation Cauchy bound for retained grid, rank/area and boundary fraction',kernel,number/b**2,boundary)
    # Smooth interior cutoff, product rule and derivative scales.
    x=np.linspace(0,1,3001)
    a=np.sin(pi*x)**4
    der=4*pi*np.sin(pi*x)**3*np.cos(pi*x)
    d2=4*pi**2*(3*np.sin(pi*x)**2*np.cos(pi*x)**2-np.sin(pi*x)**4)
    p=1.03
    out=a*np.exp(1j*p*x)
    residual=-np.gradient(np.gradient(out,x),x)-out
    formula=((p*p-1)*a-2j*p*der-d2)*np.exp(1j*p*x)
    err=max(abs(residual[2:-2]-formula[2:-2]))
    assert err<1e-3 and max(abs(der))<20 and max(abs(d2))<60
    print('cutoff residual maximum difference',err)
if __name__=='__main__':
    free()
    phase_pair()
    rank()
    box()
