"""Inequality tests for the linear-period construction. Run from submission/."""
import numpy as np
from math import pi, log
from period_tuning import grid, Spectrum

rng=np.random.default_rng(52487)


def check_grid(n,case):
    a,b=grid(n)
    if case==0:
        a+=rng.uniform(-.005,.005,n)/n
        b+=rng.uniform(-.005,.005,n)/n
    else:
        a+=.005/n*(-1)**(np.arange(n)+case)
        b+=.005/n*(-1)**(np.arange(n)+case//2)
    s=Spectrum(a,b)
    J,T=s.get_jac()
    h=1/n
    i=np.arange(1,n+1)
    ell=1/np.sqrt(n*i)
    beta=1/np.sqrt(np.maximum(i,100)/n)
    x=np.sqrt(a)
    y=np.sqrt(b)
    g=y-x
    assert np.all(g<=.52*ell)
    assert np.all(g>=.36*ell)
    assert x[0]>.11*ell[0]
    assert np.all(x[1:]-y[:-1]>=.11*ell[:-1])
    D=(i[:,None]-i)
    d=abs(D)
    idx=(D>0)
    # Response of v to the comparison barrier at the maxima in each slit.
    p=np.sqrt(s.z)
    r=p[:,None]
    pos=g/((r-x)*(r-y))
    neg=g/((r+x)*(r+y))
    pn=pos+neg
    least=2*.11/(.26*.37)
    costs=(pn*ell[:,None]*np.maximum(beta/beta[:,None]-1.,0.)).sum(axis=1)
    assert np.all(costs<.93)
    if n>1:
        fac=(d[idx]-.76)*(d[idx]-.01)
        assert max((pn*ell[:,None])[idx]*fac/np.sqrt((i[:,None]/i)[idx]))<4.3
        assert max((-s.M*h)[idx]*fac)<=.76+1.e-11
    assert least>2.28
    vmax=s.v_max()
    assert np.all(vmax<=25*ell)
    assert np.all(vmax>=g/2)
    # Compare v(p) to one-slit semicircle at points on each slit.
    t,w=np.polynomial.legendre.leggauss(32)
    for theta in [.02, .3, .75,1.4,2.,2.8,3.12]:
        pt=np.sqrt(s.m+.5*s.g*np.cos(theta))
        v=np.zeros(n)
        for tj,wj in zip(t,w):
            z=s.m+.5*s.g*np.cos(.5*(1+tj)*theta)
            v+=.25*wj*theta*(z-s.z)*s.G(z)
        assert np.all(v>=np.sqrt((pt-x)*(y-pt)))
        assert np.all(v<=vmax+1.e-9)
    low,high=0.,1.e40
    for t0 in np.linspace(-1.,1.,17):
        G=s.G(s.m+.5*s.g*t0)
        low=np.maximum(low,G)
        high=np.minimum(high,G)
    assert max(low/high)<4.2
    assert max(low*np.sqrt(i/n))<600.
    assert np.all(high*s.g/4<=vmax)
    assert np.all(s.Ka>=g/(2*x)-1.e-9)
    assert np.all(s.Kb>=g/(2*y)-1.e-9)
    assert min(s.Ka*i)>.18 and min(s.Kb*i)>.18
    assert min(s.M.sum(axis=1)*h)>2.
    assert min((s.M@beta)*h/beta)>1.8
    # M-matrix positivity, including the concave chord comparison.
    B=s.B
    Mb=s.M@np.diag(B.diagonal()/s.M.diagonal())
    assert np.min(B-Mb)>-1.e-9
    assert np.max(B-np.diag(B.diagonal()))<1.e-10
    assert np.min(np.linalg.inv(s.M))>=-1.e-10
    assert np.min(T)>=-1.e-10
    assert np.linalg.norm(T,np.inf)<19000
    print(f'{n:4d} {case:2d}  {costs.max():10.5g} {np.max(vmax/ell):10.5g}  '+
          f'{min(np.minimum(s.Ka,s.Kb)*i):9.5g}  {min(s.M@beta*h/beta):10.5g}  {T.min():10.4g}')


def constants():
    # Inequalities for d>=2 and i>=101 are decreasing in their integer variable.
    assert 1/(.24*.99)<4.21
    assert 4/(1.24*1.99)<1.63
    assert 1.63*2*(1+log(100))/100+2.58/100<.215
    assert .215*4.3<.93 and 2.28-.93>pi/2.5
    assert .76/(np.sqrt(.245)+np.sqrt(.995))<.52
    assert .24/(np.sqrt(1.255)+np.sqrt(1.005))>.11
    assert .52*2*2.01**2<4.3
    assert .74/(4*1.005)>.18
    assert 4.2*25*4/.74<600
    assert 2*.24/(.38*.62)-.76*.215>1.8
    assert 600*10/1.8/.18<19000
    assert 19000*pi/2.e7<.005
    print('endpoint movement divided by h for P=2e7 n, proof bound',19000*pi/2.e7)
    r=.76/.99
    c=.5*(-log(1-r*r)+2/3*r*r/(1-r*r/4))
    print('Dobrushin elementary bound',c)
    d=np.arange(1,100000)
    c2=2*np.tanh(-.25*np.log(1-(r/d)**2)).sum()
    print('Dobrushin sum 99999 terms',c2)


if __name__=='__main__':
    print(' n  case  neg. cost   v/scale   i*K min  weighted M   min inverse')
    for n in (1,2,9,32,100,128,224):
        for case in (0,1,2):
            check_grid(n,case)
    constants()


def exact_period_constants():
    from math import exp, sqrt
    c=0.5*(-log(1-.76**2)+.76**2/(1-.76**2/4)*2/3)
    assert c<2/3
    print('Dobrushin bound using common expanded gaps',c)
    rate=2*7.5**2/(.76*6)**2
    ratios=[]
    print('probability exponent',rate)
    for x in np.linspace(log(2),710,10000):
        d=exp(-x)
        L=log(2)+x
        N=log(2.e4*L)+2*x
        h=exp(-N)
        logup=N+h
        lam=1-h/8
        t_over_delta=7.5*sqrt(logup/(2.e4*L))
        B=t_over_delta+7*d/(2.e4*L)
        rho_ratio=3*B/(lam-3*d*B)
        # ratios of left to right of the estimates in the proof
        ratios.append([logup/(9*L),4.e7*exp((3.-rate)*N),2*sqrt(1.005)/.24/8.4,
                       B/.16,rho_ratio/(2/3),.75/(lam-3*d*B),
                       .1*2*pi/sqrt(.625*(lam-3*d*B)),sqrt(2.375*lam)/(.25*2*pi),
                       (20000+d*d/L)*7.9e-6/.16])
    print('worst ratios log n, probability, speed, fluctuation, contrast, shifted center, cell both ways, width')
    print(np.max(ratios,axis=0))
    assert np.max(ratios)<1


if __name__=='__main__':
    exact_period_constants()
