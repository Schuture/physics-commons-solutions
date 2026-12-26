"""Numerical exploration only. Simplified two-group costs in the projected model."""
import numpy as np,sys
from ex import *
from scipy.linalg import eigvalsh
U,M=matf(.5,220)
d=np.linspace(-1.0,1.,82)
def calc2(A,k,f,err=0.,it=20):
    # grid centers t and -t
    a=f(U[:,None]+d)
    b=f(U[:,None]-d)
    u=np.sqrt(a);v=np.sqrt(b)
    z=u.copy();w=v.copy()
    for _ in range(it):
        g=v*(M@(u*z))*A+err*b*w
        h=u*(M@(v*w))*A+err*a*z
        norm=(np.linalg.norm(g,axis=0)**2+np.linalg.norm(h,axis=0)**2)**.5
        if _: w=(g/norm+w)/2.;z=(h/norm+z)/2.
        else:w=g/norm;z=h/norm
    return norm.max(),d[norm.argmax()],norm[:len(d)//2][::-1]
def ac(A,k,x,beta,b1=1.1,rho=.4,high=.9):
    # G high, crossing positive pairs. s min total 0.045/(z_min - .30).
    T=k-.25
    g=A*.6366
    def z(u):return np.minimum(beta*(T+u),b1)
    def fn(t):
        v=np.abs(t)
        zmin=np.maximum(.3001,z(4*x-v))
        sch=A*A*.5/(zmin-A)
        cpos=T+np.sqrt(g**2+v**2)-sch
        cpos=np.where(v<rho,cpos,T+v-sch)
        cpos=np.where(t< -rho,np.inf,cpos)
        cpos=np.where(t>=high,T+t-z(t),cpos)
        if np.any(cpos<=0):return np.ones_like(t)*1.e4
        return 1/cpos
    return fn

if __name__=='__main__':
 for A,k in [(.30,.259),(.30,.25),(.30,.24)]:
    best=(100,None)
    T=k-.25
    x=.491
    for b in np.arange(.45,.75,.025):
        for b1 in np.arange(.9,1.30,.1):
            for rho in [.30,.4,.5]:
                f=ac(A,k,x,b,b1,rho,.60)
                v,j,norm=calc2(A,k,f,err=.005,it=16)
                if v<best[0]:best=(v,(j,b,b1,rho,norm[::4]))
    print(A,k,'best',best,flush=True)
    u=k+.25-edges(A,.5)[0]
    f=lambda t:m(T+t,A,u,.36)
    v,j,norm=calc2(A,k,f,err=.005,it=16)
    print('plain',v,j,norm[::4], flush=True)

