"""Tests of arithmetic in the construction; the global inequalities are proved by hand."""
import math
import numpy as np
from math import log, floor, ceil, exp, sqrt
least={}
def ck(key,ratio):
    least[key]=min(least.get(key,1e300),ratio)
    if not ratio>=.999999999: raise ValueError((key,ratio))
for D in np.geomspace(.5,1e-22,200):
    a=D**2/512
    f=(1-D/8)**-3
    u=(1-D*D/1000)/(1+3*a)
    ck('scalar upper bound',math.log1p(D)/(6*math.atanh(D/8)))
    ck('tensor range',(1/64-(6/512+(1-3*a)/1000)/(1+3*a))/.001)
    ck('multiplier lower',f*u)
    ck('multiplier upper',1.22/(f*u))
for q in np.geomspace(1.e-4,1.e-17,300):
    x=sqrt(32*q)
    cost=(1-2*x)**2
    mass=x*x/cost
    ck('survivor bound',42*q/mass)
    ck('remaining variance factor',(1-mass)*cost/(1+2*x)**2/(1-50*sqrt(q)))
    ck('discard distant step',1/(x*x/(1-mass)+.5))
for h in list(range(102,10000))+[100000,10**6,10**8]:
    # upper endpoint in log(1/delta) at this h
    log_inv=h-100-log(2)
    log_ia=2*log_inv+log(512)
    p=1e-4/h**2
    a1=1/(20*h)
    K=10**12*h**5
    M=10**8*h
    logB=(log(1e60)+2*log_ia+5*log(h))
    logB=ceil(logB/log(2))*log(2)
    r=1<<ceil(log(1e11*h**4,2))
    logr=log(r)
    logS=log(1e6*K)+logB
    J=ceil((logS-log(2))/logr)
    logL=logB+J*logr
    ck('retention in hierarchy',(1-2/h)**h*10)
    ck('empirical margin',(1-a1)*(1+1/(4*h))-a1)
    ck('inherited margin',(1-50*sqrt(p))*(1-1/h)/(1-2/h)/(1+1/(4*h)))
    ck('samples, union bound exponent',(K*a1*a1*p/32-log(2)-10*log(2*K+1))/(1000*h))
    ck('random growth exponent',M*1e-4/2/(4000*h))
    ck('prefix size',(r//h//M)/(128*h*h))
    ck('length B',5*h/logB)
    ck('r',h/logr)
    ck('alphabet',h/log(K))
    ck('s*',7*h/logS)
    ck('levels',h/J)
    ck('final length',13*h/logL)
    ck('offsets through j=2',1024*r*r/(1e6*K))
    ck('dyadic bin count',10*h/((logB+log(4096))/log(2)+1))
    ck('fresh-site dispersion',2**-64/(9*8)/1e-22)
    ck('fresh-site single',1e-22/(1e-26*128*2))
    ck('subgroup T',(1e-26*.1*1.e60*h**5/(8*h*h*M))/(1e18*h**2))
    ck('site length bound',.5/(2*(2048+10)/32768+2*(1+logr/log(2))/r+4/(1024*h)))
    logA=log(200*K)+logB
    logD=logA+logr+log(h)
    ck('label triple counts',30*h/(2*logA+logD))
    ck('small-coupling width mass',.01/(3*100*200**2/1.e12))
    # compare logs with the explicit final bounds
    ck('relative width constant',254*log(10)/(log(300)+2*logA+logD-12*log_inv-35*log(h)))
    ck('length constant',161*log(10)/(logL-8*log_inv-19*log(h)))
    if h in [102,103,200,500,1000,10000,10**6]:
        print("h=%-7d layers=%6d log10 B=%9.2f log10 L=%10.2f log10 width >=%12.2f"%
              (h,J,logB/log(10),logL/log(10),-(log(300)+2*logA+logD)/log(10)))
print('smallest ratios, each should be >=1')
for key,num in least.items():print('  %-32s %.12g'%(key,num))
