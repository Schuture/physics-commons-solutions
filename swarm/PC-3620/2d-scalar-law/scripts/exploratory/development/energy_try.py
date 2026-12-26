"""Preliminary range search. Rounded estimates here are for exploration only.
See scripts/annulus.py for the numerical tests of the final inequalities.
"""
from math import *
for L in [32,32.65,33,33.35,33.7,34,34.5,35]:
 for hh in [2.5,3,4,5]:
    h=pi*exp(-L);R=hh*1.e-6/h
    S=10**6;S2=4096;D=R
    theta=round(380/hh)
    Q=theta*sqrt(R)
    # row high to low, first and successive m at small l, then mid l and long
    f1=.382*1.58
    f2=.382*1.25*2*sqrt(.20/4.5)
    f3=.2/sqrt(D)*((1.6*sqrt(D)+4)*2+2*1.03*log(S2)* (1+log(sqrt(D))))+.0001
    f4=.38;f5=.305
    high=f1+f2+f3+f4+f5
    # inverse J on low to high
    low=.1911*4.03*(1+log(4*sqrt(R))*.5)+.54+.08+.002
    norm2=high*low/sqrt(R)
    norm2+=.48**2*41**2/sqrt(R*S)+(.003)**2
    norm=sqrt(norm2)+.00012
    embloose=.4/Q*(2.2*R/Q+1.3*41*(1+log(2.2*R/Q)))
    embtight=1.1*(1+log(2.2*R/Q))/Q
    farnorm=2*sqrt(2*embloose*embtight)
    e0=(4.3*hh**2*1e-12*1.5*41/R**.25+5.e-6*h*4*41)
    comm=2.25e7*e0
    emb=0.43/sqrt(R)+4e6*sqrt(2)*e0+.000003+farnorm
    lowb=(.00204-comm-emb)/sqrt(2)
    erhigh=norm**2/(.999-.47*41/sqrt(R)-.00012)
    print('%5.2f %3.1f R%.2g slopes%.2g, %.2g loss comm %6.1f emb %6.1f far %6.1f high%6.1f rest %6.1f'%(L,hh,R,high,low,comm*1.e6,emb*1.e6,farnorm*1.e6,erhigh*1.e6,1.e6*(lowb-erhigh)))
