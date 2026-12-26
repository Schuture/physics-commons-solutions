"""A cavity cut through the middles of two resonant tapered stacks.
Compare eigenvalue motion, integrated phase derivative and boundary amplitudes."""
from math import pi
import numpy as np
from scipy.integrate import solve_ivp,simpson
from scipy.optimize import brentq
from scipy.special import betainc,beta

a=.12
ncore=31
P=ncore*pi
R=10.
free=18.
half=P+R
L=2*half+free
smooth=4

def shape(t):
    y=np.clip((half-t)/R,0.,1.)
    return betainc(smooth,smooth,y)

def deriv(t):
    y=np.clip((half-t)/R,0.,1.)
    return -((1-y)*y)**(smooth-1)/beta(smooth,smooth)/R

def cut(s,E,phase,sgn,all_steps=False):
    def eq(t,Y):
        return [Y[1],-(E+a*shape(t)*np.cos(sgn*2*t+phase))*Y[0]]
    y=solve_ivp(eq,[0,s],[0.,1.],method='DOP853',rtol=5e-11,atol=1.e-12,dense_output=all_steps)
    return y.sol if all_steps else y.y[:,-1]

def match(e,phi=(0,0)):
    u,v=cut(L/2,e,phi[0],1)
    x,y=cut(L/2,e,phi[1],-1)
    return (u*y+v*x)/np.hypot(u,v)/np.hypot(x,y)

def momentum(p,center,inc):
    return brentq(lambda t: match(t,p),center-inc,center+inc,xtol=1e-12)

def numerical():
    g=np.linspace(.954,1.046,12)
    y=[match(x) for x in g]
    eig=[momentum([0.,0.],(v+w)/2,(w-v)*.5) for v,w,r,s in zip(g,g[1:],y,y[1:]) if r*s<=0]
    assert len(eig)>0
    e=min(eig,key=lambda x:abs(x-1.))
    print("cut levels near 1",eig)
    for p in [[0.,0.],[.01,-.01],[.009,.006]]:
        E=momentum(p,e,.007)
        x=np.linspace(0,L/2,18001)
        Y=[cut(L/2,E,p[j],(-1)**j,True)(x) for j in range(2)]
        Y[1]*=Y[0][0,-1]/Y[1][0,-1]
        mass=sum(simpson(y[0]**2,x=x) for y in Y)
        for j in [0,1]:
            eps=3e-5
            w=np.array(p); w[j]+=eps
            u=np.array(p); u[j]-=eps
            num=(momentum(w,E,.003)-momentum(u,E,.003))/(2*eps)
            s=(-1)**j
            phase=s*2*x+p[j]
            I=simpson(a*shape(x)*np.sin(phase)*Y[j][0]**2,x=x)/mass
            J=simpson(a*deriv(x)*np.cos(phase)*Y[j][0]**2,x=x)/mass
            D=Y[j][1,0]**2/mass
            M=(E*Y[j][0,-1]**2+Y[j][1,-1]**2)/mass
            rel=-(M-D-J)/2/s
            print("E=%.7f phase=%s j=%d   diff=%.8g integral=%.8g energy=%.8g residual %.2g, end/interior=%.3g"%
                 (E,p,j,num,I,rel,abs(I-num),D/M))
            assert abs(I-num)<5e-7 and abs(I-rel)<1.e-8 and D/M<.05
    # Rolle bound on a known trigonometric function, using interval rescaled to 0.02.
    for n in [2,4,8]:
        roots=np.linspace(-.01,.01,n)
        Q=np.poly1d(roots,True)
        slope=np.abs(Q.deriv()(roots)).max()
        assert slope<=1.0001*.02**(n-1)
        print("Rolle, n",n,"derivative over bound",slope/.02**(n-1))
if __name__=='__main__':numerical()
