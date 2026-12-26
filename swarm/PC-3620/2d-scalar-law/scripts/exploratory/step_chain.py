"""Explores a tangent-chain model with rectangular mass profile."""
import numpy as np
from scipy.optimize import brentq

def crit(z,A,t):
    k=np.sqrt(A*A-z*z+0j)
    u=np.pi/(2*t)
    return z*u*np.sinc(k*u*1j/np.pi).real-1

def edges(A,t):
    if t==0:
        return 0,A
    e0=brentq(lambda z:crit(z,A,t),0,np.sqrt(A*A+t*t))
    e1=brentq(lambda z:crit(z,A,t),np.sqrt(A*A+t*t),np.sqrt(A*A+4*t*t))
    return e0,e1
if __name__=='__main__':
    for A in [.2,.22,.25,.27,.3,.325,.35,.38,.4,.45,.47,.5,.55,.6,.65,.7,.8,.9,1.]:
        t=np.linspace(0,.5,101)
        edge=np.array([edges(A,u) for u in t])-t[:,None]**2
        lo=max(edge[:,0]); hi=min(edge[:,1])
        print(f"A={A:.4f} lo={lo:.6f} at t={t[edge[:,0].argmax()]:.3f} hi={hi:.6f} at t={t[edge[:,1].argmin()]:.3f} kappa={(lo+hi)*.5:.6f} gap={(hi-lo)*.5:.6f} efficiency={(hi-lo)*.5/A**2:.4f}")
