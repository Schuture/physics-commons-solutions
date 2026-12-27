"""Diagnostics for the flat-chart support proof, 4W. Integer shifts, edge
frequencies, section faces, dual growth bounds and finite feasibility."""
import numpy as np
from scipy.optimize import linprog,OptimizeWarning
import warnings
warnings.filterwarnings('ignore',message='Unrecognized options detected.*threads',category=OptimizeWarning)
from check_chart import Chart,section
from stealth import cutoff
rng=np.random.default_rng(402936)
def faces():
    for n in [7,9,12]:
        C=Chart(n)
        r=.125
        Y=section(C,7000)
        m=np.max(abs(Y),axis=1)/r
        d=C.Q.shape[1]
        err=abs((m>.99).mean()-(1-.99**d))
        assert err<.02
        # h spans a high-frequency direction with component 1 at 0.
        g=np.fft.ifft(1-cutoff(C.t)).real
        g/=g[0]
        assert max(abs(C.P@g))<1.e-12
        bound=np.sum(abs(g))*d/n
        rate=np.mean(np.abs(Y)>.99*r)/.01
        print('n dim, radial error, direction norm, normalized near-face density, bound',n,d,err,sum(abs(g)),rate,bound)
        assert rate<bound+1.
def shifts():
    # Low edge t<=1 and high edge t>1 in disjoint Fourier bins.
    for n in [801,1601,3201,6401]:
        J=np.arange(n);h0=int(n/(2*np.pi))
        x=2*np.pi*J/n
        b=np.cos(h0*x)+.15*np.sin((h0-3)*x)+.05*np.cos(41*x)
        Y=np.cos((h0+1)*x-.31)+.08*np.sin((h0+3)*x)+.5*np.cos((h0+20)*x)
        z=.5*np.exp(1j*h0*x)+.15/(2j)*np.exp(1j*(h0-3)*x)
        q=Y-1j*0.
        q=np.fft.fft(q)
        q[:(n+1)//2]=0.
        low=lambda u: np.fft.ifft(np.fft.fft(u)*(np.abs(np.fft.fftfreq(n)*n)<=8.01))
        v=low(z*np.fft.ifft(q))
        pos=max(abs(np.fft.fft(v)[1:n//2]))/n
        assert pos<1.e-11
        errs=[]
        for h in [0,1,-2,5]:
            true=low(b*np.roll(Y,-h))
            model=2*np.real(v*np.exp(-1j*h))
            errs.append(float(max(abs(true-model))))
        print('period, leakage, phase errors, n times maximum',n,pos,errs,n*max(errs))
        assert errs[0]<1.e-11 and n*max(errs)<80.
    last=2*np.pi
    for n in [100,1000,10000,100000]:
        x=np.sort(np.arange(n)%(2*np.pi))
        gap=np.diff(np.r_[x,2*np.pi])
        print('n, largest phase gap',n,max(gap))
        assert max(gap)<=last+1.e-12
        last=max(gap)
    assert last<.001
def dyadic():
    q=2**(-7/8)
    assert .5<q<.55
    assert 17/16-7/8+9/16<7/8
    for alpha in (.9,1.,1.06):
        for k in (12,24,40):
            r=2.**k
            b=np.array([(2**j)**alpha for j in range(k+1)])
            env=np.array([max(b[j:]*.25**np.arange(k+1-j)) for j in range(k+1)])
            assert (env[:-1]<q*env[1:]).all()
            assert env[-1] >= r**(7/8)
            assert .5**(.875*k)*r**(17/16)*r**(9/16)<=(1+1.e-12)*r**(.75)
    print('dyadic checks passed')
def feasibility():
    for n in [64,128,256]:
        C=Chart(n)
        Y=C.Q@(C.Q.T@rng.normal(size=n))
        Y*=.124/max(abs(Y))
        assert abs(C.P@Y).max()<1.e-12
        # seek a shift in H_n vanishing in weighted norm far away,
        # prescribed central target on 5 sites. Periodic diagnostic only.
        j=np.arange(n)
        d=np.minimum(j,(-j)%n)
        T=np.c_[C.Q,np.zeros(n)]
        upper=np.c_[np.zeros_like(C.Q),(1+d/4.)**-2]
        rr=linprog(np.r_[np.zeros(T.shape[1]-1),1],
                   A_ub=np.vstack([T,-T,T-upper,-T-upper]),
                   b_ub=np.r_[.1245-Y,.1245+Y,np.zeros(2*n)],
                   A_eq=T[d<3],b_eq=-Y[d<3],
                   bounds=(None,None),method='highs-ds',options={'threads':1})
        assert rr.success
        v=T@rr.x
        print('n, shift norm, movement, max margin loss, central target error',n,rr.fun,np.sum(abs(v)),max(abs(Y+v)),max(abs((Y+v)[d<3])))
        assert max(abs(Y+v))<.125 and max(abs((Y+v)[d<3]))<1.e-8
if __name__=="__main__":
    faces()
    shifts()
    dyadic()
    feasibility()
