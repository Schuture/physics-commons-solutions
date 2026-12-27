import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.optimize import minimize
from scipy.special import roots_legendre

def K(t):
    a=np.exp(-np.abs(t)*.5)
    return 2*a**1.5/(np.sqrt(1+a*a)+np.sqrt(1-a*a))
def Gram(x,y):
    return K(x[:,None]-y)
def opt(nf,npred):
    f=np.linspace(.48,2.4,nf) if nf>1 else np.array([1.06])
    u=np.exp(np.linspace(np.log(.045),np.log(1.65),npred)) if npred>1 else np.array([.08])
    z=np.unique(np.r_[-15,-f,0.,u,15])
    x0,w0=roots_legendre(45)
    x=np.hstack([s+(t-s)*(x0+1)*.5 for s,t in zip(z,z[1:])])
    w=np.hstack([w0*(t-s)*.5 for s,t in zip(z,z[1:])])
    Ef=Gram(-f,f)-2*np.outer(K(f),K(f))/np.sqrt(2)
    Ep=Gram(u,u)
    H=Gram(u,-f)
    Q=Gram(x,u)
    A=Gram(x,-f)
    Qw=Q.T*w
    e=(2/(2*np.sinh(u))**1.5)**.25
    def evaluate(v,verbose=False):
        a=v[:nf]/np.sum(v[:nf])
        b=v[nf:]
        g=a@(Ef@a) + 2*b@(H@a) - b@(Ep@b)
        y=np.sqrt((H@a)*(Qw@((A@a)**3)))
        r=np.sqrt((Ep@b)*(Qw@((Q@b)**3)))
        cost=2*b@(e*np.sqrt(y+r/3))*6**.25
        if verbose:
            print('terms',g,cost,'ratio',.5*(g/cost)**4)
            print('f',[(round(float(t),4),round(float(z),5)) for t,z in zip(f,a) if z>1e-5])
            print('u',[(round(float(t),4),round(float(z),5)) for t,z in zip(u,b) if z>1e-5])
        return -g/max(cost,1.e-10)
    guess=np.r_[np.full(nf,1/nf), np.full(npred,.65/npred)]
    res=minimize(evaluate,guess,method='SLSQP',bounds=[(0,1)]*(nf+npred),
                 options=dict(maxiter=150,ftol=1.e-12))
    print(nf,npred,res.message)
    evaluate(res.x,True)
if __name__=='__main__':
 for n,m in [(1,14),(5,18),(12,18),(16,32)]:opt(n,m)
