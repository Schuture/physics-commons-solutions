"""Numerical checks and scale conversions for examples.md."""
from fractions import Fraction as Q
from math import pi, sqrt, exp, ceil, log, log10
from fractional import logcost
from scales import scales

def check():
    for c,b0,b1,d,f1,f2 in [(4,185336,186384,Q(1,4000),Q('.70835'),Q('.70965')),
            (6,155976,164627,Q(1,500),Q('.606'),Q('.618'))]:
        assert Q(b0,2**18)<f1-4*d<f2+4*d<Q(b1,2**18)
        LL,BB=scales(d,1,1,8/d)
        h=d/4
        p=Q(1,100*LL**103)
        assert p<h**2/12
        # mixture variance in units of the full swing
        v=((1-p)*h**2+p)/12+p*(1-p)*(1-h)**2/4
        assert h/4<sqrt(float(v))<h
        print('c, J, squared width, relative frequency width, cell bound',c,str(f1),str(f2),str(f2**2-f1**2),float(2*(f2-f1)/(f2+f1)),float(16/d))
        print('  L0, log10 p, rms amplitude (not multiplied by sigma-1)',LL,-log10(p.denominator),sqrt(float(v)))
    d=.002
    p=1e-21
    H=16+24/(pi*.09)
    D=108*(1+2*H)**3
    B=8/(2*d)
    x=exp(-3*.75*4*pi*d/4)
    bracket=24*(1+x)/(1-x)**3+2/(1-x)
    lam=exp(logcost(d,1,8,1,.64))*p
    hand=16*1.02e9*300*2.2e7*1e-21
    assert H<105 and 1e8<D<1.02e9 and B**.75<300 and 1-x>.013 and bracket<2.2e7
    assert lam<hand<.125
    print('defects, H D B^s 1-x bracket Lambda hand upper',H,D,B**.75,1-x,bracket,lam,hand)
    print('Euclidean tail in cells, vacuum wavelengths at high end',6*sqrt(3)/(.75*pi*d),.618*6*sqrt(3)/(.75*pi*d))
    # p=1 spaced identical inclusions
    for A in range(1,6000,2):
        L=logcost(d,1,8,A,.64)
        if L<log(.125):
            print('first odd spacing for Lambda below one eighth',A,'log Lambda',L)
            break
    for A in (5827,6001,7001):
        print('candidate spacing and log cost',A,logcost(d,1,8,A,.64))
    S,R=103,97
    print('log exponents for relative window, inverse squared width, inverse DOS lower coefficient, inverse p in (8)',S+R,S-R,3*S+R-1,206*S)
    for i in [0,1,10,400]:
        z=i+10
        n=28+(S+R)*z # log_2(F/d)
        assert 2*int(n)+1>0 and n>4
        # Bound the envelope of (F2) without forming the powers
        L=47*log(2)+3*log(n)+(3+.75-25)*n*log(2)
        assert L<log(.5)
        print('dyadic allowance exponent, log2 f_c min/max, log2 d, n, log2 A (integer rounding omitted), log2 Lambda envelope',i,
              R*z-log(10,2),R*z+log(12,2),-24-S*z,n,28+S*z+log(n,2),L/log(2))
    print('Checks passed')
if __name__=='__main__':
    check()
