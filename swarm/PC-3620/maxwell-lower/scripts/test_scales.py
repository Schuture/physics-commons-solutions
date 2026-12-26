"""Arithmetic checks with the tilted variance estimate and sharper fast-mode identities.
Use log10 for vanishingly small parameters. These are tests only.
"""
import numpy as np
from test_tilt import endpoints,Family
from scipy.integrate import solve_ivp
from numpy.linalg import norm,solve

def scales():
    print("log10 of scales for the grid lemma at its smallest N")
    B=30*np.log(10)
    q=2.e-30
    u=np.sqrt(q*B)
    s=1e4*u
    eta=1e3*u
    a=1e7*B*u
    W=100*u
    w=1e5*B*u
    print("sqrt(qB), s, a, w, w^2/sqrt(qB)",u,s,a,w,w*w/u)
    assert u<1.2e-14 and w*w/u<10 and a<1.e-5
    assert 2*np.sqrt(2)*np.exp((1+B)/.298)<np.exp(4*B)
    assert 1.25*9*7-150 < -70 and 1.25*2-40 < -37
    assert 2*1e13<1.e15 and 40*B*np.exp(-12*B)<1
    assert 3e-4<.05 and q*B/s**2<.05
    assert 2*(101+9e-4)<250
    print("telescope estimates",50*B*eta+2*s+1.1*eta,w)
    assert 50*B*eta+2*s+1.1*eta<w
    w1=W+w*w
    w2=1e5*eta+2*w*w1
    w3=1e5*eta+2*w1**2+2*w*w2
    print("grid jet ratios",np.array([w,w1,w2,w3])/a)
    assert w1<=110*u and max(w,w1,w2,w3)<a
    print("grid concentration and ratio checks for s down to the last scale")
    for z in np.geomspace(s,2,90):
        v=u/z
        assert np.expm1(101*v+9*q/z**2)<250*v
        assert -np.log(1-250*v)+np.log(1+250*v)<1000*v
        assert 1/((1-250*v)*(1-1e3*v*v))-1<1000*v
        assert 1-1/((1+250*v)*(1+1e3*v*v))<1000*v
        assert np.exp(.75*eta/z)<2
    print("log10 of Maxwell bounds. Tests include the nominal endpoint delta=1/2.")
    for n in (np.log10(2),1.,12.,100.,1.e3,1.e6,1.e30):
        x=n*np.log(10)
        h=400+x
        b=(140+.61+4*n+np.log10(h))*np.log(10)
        z=-140-4*n-np.log10(h)
        logb=np.log10(b)
        assert b<350+5*x and b<5*h
        assert 20*logb-2*n/3<20*np.log10(400)
        a=7+z/2+1.5*logb
        t=-5+z/6+2*logb
        alpha=-4+z/3
        y=21+z/6
        assert a-alpha<-7 and y+np.log10(27)<0 and alpha+n<-50 and t<-23
        err=[21+.5*z+4.5*logb,-12,-23+z/6+6*logb,24+z/3+4*logb,-7+z/6+5.5*logb]
        print("  -log10(delta)",float(n),"B/h",b/h,"a-alpha,t,alpha+n,y",
              np.array([a-alpha,t,alpha+n,y]),"errors/q",np.array(err))
        assert err[0]<-32 and err[2]<-30 and err[3]<-13 and err[4]<-16
        assert (10.**(16+err[0])+10.**(8+err[1])+10.**(7+err[2])
                +10.**(6+err[3])+10.**(8+err[4]))<1.e-3
        Bs=(30+.61+2*n+np.log10(h))*np.log(10)
        assert 3*1.e2*1.e-15*np.sqrt(Bs/h)<1
    assert 25*.015<1 and 20.*1.e-5*200<1
    assert 100.*.001<.5
    assert 2*110*1e5*np.sqrt(15)/2<1.e8
    # G restricted to the transverse diagonal, mixing term tests
    assert 6*27**2*9/.63<1.e6 and 14*1.e3*(1+8)*3<1.e7
    assert 30*40**3 + 2*101*40+200 < 1.e8
    for xi in [1.e-6,.001,.01,.1,1,10]:
        x=np.r_[0,np.geomspace(1.e-8,1.e10,1000)]
        assert max(np.exp(-xi*x)*(400+x))<=max(400,1/xi)

def filter_check():
    # Inverse Fourier transform of the tent function has mass one.
    def ht(z):
        return np.sinc(z/(2*np.pi))**2/(2*np.pi)
    def fl(x):
        return 2*ht(x/12)/12-ht(x/24)/24
    x=np.linspace(0,4096,262145)
    mass=2*np.trapezoid(abs(fl(x)),x)
    err=0.
    for s in (0,.02,.04,.05,.075,.09,.2):
        v=2*np.trapezoid(np.cos(x*s)*fl(x),x)
        a=2*max(1-12*s,0)-max(1-24*s,0)
        err=max(err,abs(v-a))
    print("flat Fourier cutoff sampled mass, max symbol error",mass,err)
    assert mass<3 and err<.001
    assert np.sqrt(3)/12+.02<.2
    assert np.sqrt(3)/12+.02<.5

def periodic():
    N=2
    q=2/(N+1)
    e=endpoints(N,False)
    G=Family(e)
    cycles=np.array([710,round(710*G.omega[1]/G.omega[0])])
    L=cycles[0]/G.omega[0]
    dv=cycles/L-G.omega
    def ODE(_,y):
        H=Family(y.reshape(N,2))
        T=1/(H.b[:,None]-H.c)-1/(H.a[:,None]-H.c)
        u=solve(T.T,H.den.T@dv)
        x=H.E.ravel()
        return (2*H.R.deriv()(x)/H.P(x)**2)*np.repeat(u,2)*np.tile([-1,1],N)
    y=solve_ivp(ODE,[0.,1.],e.ravel(),rtol=1.e-12,atol=1.e-14).y[:,-1].reshape(N,2)
    H=Family(y)
    print("adjusted two-gap period, cycles, motion/q, period error",L,cycles,max(abs(e-y).ravel())/q,
          norm(H.omega*L-cycles))
    assert max(abs(e-y).ravel())<.001*q and norm(H.omega*L-cycles)<1.e-9
    # Allowed intervals give the tested triple sum separation for every label
    a,b=y.T
    bands=np.column_stack((np.r_[0.,b],np.r_[a,3]))
    pairs=bands[:,None,:]+bands[None,:,:]
    pairmiss=np.minimum(abs(pairs[...,0]-1),abs(pairs[...,1]-1))
    assert np.all((pairs[...,1]<1)|(pairs[...,0]>1))
    print("minimum distance of two-axis sum intervals divided by q",pairmiss.min()/q)
    assert pairmiss.min()/q>.19 and .5-2*.153>.19
    sums=bands[:,None,None,:]+bands[None,:,None,:]+bands[None,None,:,:]
    miss=np.minimum(abs(sums[...,0]-1),abs(sums[...,1]-1))
    assert np.all((sums[...,1]<1)|(sums[...,0]>1))
    print("minimum distance of sum intervals divided by q",miss.min()/q)
    assert miss.min()/q>1/25

if __name__=="__main__":
    scales()
    filter_check()
    periodic()

