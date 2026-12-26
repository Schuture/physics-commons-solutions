"""Tests for the parameter refinement, telescope and odd-return cancellation."""
import numpy as np
from itertools import product
from math import log,exp,pi
def analytic():
    B=30*log(10)
    sig=(2.e-30*B)**.5
    u=1.e-4
    d1=(np.expm1(101*u+9*u*u/B))/u
    d2=104+(1+104*u)*1.e3*u
    d3=d2/(1-u*d2)
    print('ratio bounds for F/P, T, rho',d1,d2,d3)
    assert d1<104 and d2<105 and d3<110
    assert (1+104*sig)*1.e3*sig+104<300
    assert 110*(2+110*u)<222
    assert (100+2.01*10*300)*1.01<6300 and 2*300+.5*6300<=4000
    assert 20*(2*1.01*6300+2*sig*4000**2)<=3.e5
    assert 110*(4+110*sig)<450 and 2*60+.5*560<=400
    assert 1+B/(2*log(2))<B
    assert (500*B+20110)<1000*B and 1.e6*sig*B**2<10
    factor=exp(152*u)
    step=1.02*(152+666/2)
    print('integrating factor, telescope',factor,step)
    assert factor<1.02 and step<500
    w=1.e3*B*sig
    wp=110*sig
    wpp=3.e5*sig+2*w*wp
    w3=3.e5*sig+2*(wp**2+w*wpp)
    assert max(w,wp,wpp,w3)<1.e4*B*sig
def rounding():
    print("Base point and max ratios to allowances in (32)")
    for x in [log(2),5,50,200,1.e3,1.e12,1.e20]:
        h=400+x
        logq=-80*log(10)-4*x-log(h)
        B=log(2)-logq
        b=log(B)
        # logs, combine exact powers when near cancellation
        t=-4*log(10)+logq/6
        alpha=-5*log(10)+.25*(logq-b)
        a=4*log(10)+.5*logq+1.5*b
        y=log(5.e19)+logq/3+2.5*b
        alpha_d=-5*log(10)+.25*(-80*log(10)-log(h)-b)
        ay_dd=alpha_d+log(5.e19)+(-80*log(10)-x-log(h))/3+2.5*b
        ratios=[B/(5*h),exp(a-alpha)*1.e7,exp(alpha_d)*1.e20,exp(ay_dd)*1.e20,
                exp(y)/.005,exp(t)*1.e16,1.e15*exp(3*a-logq)/5.e-5,
                1.e6*1.e-22*exp(-b/2)/1.e-6,1.e6*exp(2*alpha+2*t+2*y-logq)/1.e-4,
                2.e7*exp(a+alpha+2*t-logq)/1.e-5,1.e4*exp(alpha+2*a-logq)/1.e-5,
                1.e-10/1.e-9,1.e-20/B/1.e-19,200*exp(2*alpha+2*t+a-logq)/1.e-5]
        print('log inverse delta',x,'max ratio',max(ratios))
        if x==log(2):
            print('by parameter',np.round(ratios,7))
            print('B, a, alpha, t, y',B,*[exp(z) for z in (a,alpha,t,y)])
        assert max(ratios)<1
    assert 2*110*1e3*np.sqrt(15)/2<5.e5
    assert 5.e-5+1.e-6+1.e-4+1.e-5+1.e-5+3*10**2*(400.e-9+2.e-19)+2.e4*1.e-19+1.e-5<1.e-3
    assert 14*.5+6*27*.005<8
    assert 400*np.sqrt(5)*1.e-40+2.e-40+6*27*1.e-20<1./1024**2
def parity():
    v=[*np.eye(3,dtype=int),*((1,i,j) for i,j in product([1,-1],repeat=2))]
    v=np.concatenate((v,-np.asarray(v)))
    A=(v[:,None,None,:]+v[None,:,None,:]+v[None,None,:,:])
    lengths=np.linalg.norm(A,axis=-1)
    print('tested triples',lengths.size,'min norm',np.min(lengths))
    assert np.all((np.sum(A,axis=-1)%2)==1)
    assert np.min(lengths)==1 and 3*np.sqrt(3)/12+.04<1
    # Finite momentum grid with exact high projection and variable sidebands.
    # Check compression of a column by three scalar fast factors.
    low=np.arange(-4,5)
    tr=np.r_[23,-23,69,-69]
    f={j+k:(k+2)*.01 for j in tr for k in [-1,0,1]}
    A=np.zeros((len(low),len(low)))
    for i,p0 in enumerate(low):
        u={p0:1.}
        for step in range(3):
            w={}
            for p,x in u.items():
                for s,y in f.items():w[p+s]=w.get(p+s,0.)+x*y
            if step<2:u={p:y/(p*p-1) for p,y in w.items() if abs(p)>4}
        A[:,i]=[w.get(p,0) for p in low]
    print('three-factor compression norm',np.linalg.norm(A))
    assert not np.any(A)
if __name__=='__main__':
    analytic()
    rounding()
    parity()
