"""Numerical search for constants with area-preserving periods."""
import numpy as np
from math import pi,sqrt,cos,acosh,log,exp
from scipy.optimize import brentq,minimize_scalar

def numeric(d0,r,C,A,offset=1,display=False):
    L=log(2/d0)
    n=A*L/d0**2
    V=-4*log(cos(.5*pi*r))/pi**2
    H=acosh(1/cos(.5*pi*r))/pi
    m=H*(2/pi)*log(n/(1-r))/n
    y=(1-(3*r-2)/(2*n))/3
    v=V+n*m*m+4*(pi/C+pi*pi/(4*C*C*n))*m
    s=y*d0-m*(1+offset*d0)/2
    t=n*s/v
    Q=1-C*n*0
    # apply the two variation identities with f(u)=e^{tq}.
    prop=C*n*sqrt(2*(t*s+m*t))
    cost=log(2*(Q+prop))-.5*t*s
    f=3*r-2-2*sqrt(3)*pi/C-1.5*(pi/C)**2/n
    g=f/(1+d0)/(A+d0*d0/L)
    if display:print('d r C A n mean_n, proxy, loss, exponent, logprob, coeff',d0,r,C,A,n,m*n,v,s/d0,t*s*.5,cost,g)
    return cost,g
def opt(d0):
    print('d0',d0)
    for C in [32,40,50,60,70,80,105,150,200,300,400,500,650,1000,2000,6500]:
        best=[]
        for r in np.arange(.775,.946,.0025):
            if r+2*pi/C>=1.:break
            x=brentq(lambda a:numeric(d0,r,C,a)[0],10.,500.)
            g=numeric(d0,r,C,x)[1]
            best.append((g,x,r,C))
        print('best',max(best))
if __name__=='__main__':
    for d0 in [.5,.25,.133,.1,.05,.03,.01,2*exp(-8),2*exp(-25)]:
        opt(d0)
