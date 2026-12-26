"""Numerical constrained minimizations for local spectral costs."""
import numpy as np
from math import pi
from scipy.optimize import minimize, brentq
from scipy.special import logsumexp
def weight(t,T=4):
    return pi*pi/8*(np.sinc(.5+(T/2)*np.sqrt(t)/pi)**2+np.sinc(.5-(T/2)*np.sqrt(t)/pi)**2)
def ramp(t,T=4):
    x=np.linspace(0,1,10001)
    w=weight(x,T)
    y=t[0]+x*t[1]
    if min(y)<=0 or 3*t[0]+t[1]>=1:return 1000.
    z=1-3*t[0]-t[1]
    return np.trapezoid(w*(-np.log(np.sin(.5*pi*y))),x)*(4/pi**2)/z
def P(x,t,T=4):
    y=t[0]+x*t[1]
    return weight(x,T)/np.tan(.5*pi*y)
def F(x,t):
    y=t[0]+x*t[1]
    return np.sqrt(-np.log(np.sin(.5*pi*y)))
def solve(T):
    x=np.linspace(0,1,10001)
    res=minimize(lambda t:ramp(t,T),[.055,.25], method='Nelder-Mead',options={'xatol':1.e-12,'fatol':1.e-12})
    t=res.x
    p=P(x,t,T)
    p/=np.trapezoid(p,x)
    z=1-3*t[0]-t[1]
    local=F(x,t)*2/(pi*np.sqrt(z))
    print('time',T,'min cost, optimal bound',res.fun,1/(9*res.fun),'ramp',t,'free',z,'mean',np.trapezoid(x*p,x))
    print('marginal',p[::1000].round(4),'target',local[::1000].round(4))
    return t
def local(t,T=4):
    tri=np.array([[i,j,100-i-j] for i in range(34) for j in range(i,51) if 100-i-j>=j])*.01
    y=t[0]+tri*t[1]
    G=-np.log(np.sin(pi/2*y))*np.tan(pi/2*y)
    z=1-3*t[0]-t[1]
    print('Gmin,Gmax,target',G.sum(1).min(),G.sum(1).max(),z*pi/2)
    x=np.linspace(0,1,13)
    fy=F(x,t)
    a=fy*np.tan(pi/2*(t[0]+x*t[1]))
    print('aux weights',a)
if __name__=='__main__':
    for T in [4,4.2,4.4,4.6,4.8,5.,5.2,5.4]:
        t=solve(T)
        local(t,T)

def solve_fixed(T=4,r0=1/3):
    from scipy.optimize import minimize_scalar
    x=np.linspace(0,1,10001)
    w=weight(x,T)
    y=np.linspace(1.e-6,.7,100000)
    d=y-2/pi*np.log(np.sin(.5*pi*y))*np.tan(pi/2*y)
    r=r0+x*(1-3*r0)
    def cost(t,show=False):
        y0=np.interp(t+x*(1-3*t),d,y)
        X2=2/pi*r/np.tan(.5*pi*y0)
        W=2*y0-4/pi*np.log(np.sin(.5*pi*y0))*np.tan(.5*pi*y0)
        p=w*X2/(W-2*y0)
        if show:
            p/=np.trapezoid(p,x)
            print('r0',r0,'cost',np.trapezoid(w*X2,x),'bound',1/(9*np.trapezoid(w*X2,x)),t,'p',p[::1000].round(3),'mean',np.trapezoid(x*p,x))
            print('y',y0[::1000].round(3))
        return np.trapezoid(w*X2,x)
    u=minimize_scalar(cost,method='bounded',bounds=(.05,.3333))
    cost(u.x,True)
if __name__=='__main__':
    for r in [1/3,.30,.26,.24,.22,.2,.18,.16,.14,.12]:
        solve_fixed(4,r)
