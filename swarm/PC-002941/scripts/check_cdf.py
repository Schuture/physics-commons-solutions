"""Matched-lead tail of the limiting log loss, Section 70."""
import numpy as np
from math import pi
from check_coherent import power

def quad(n,limit):
    u,w=np.polynomial.legendre.leggauss(n)
    return (u+1)*limit/2,w*limit/2

def survival(X,L,n=192):
    # s=sqrt(1+w)*sinh(t) removes the moving square root singularity.
    t,w=quad(n,L+12*np.sqrt(L)+1.)
    v=np.exp(np.asarray(X)[...,None])*np.cosh(t)
    return np.sqrt(2/(pi*L))*((v*np.exp(-np.arccosh(v)**2/(2*L)-.5*L))@w)

def dist(X,L):
    X=np.sort(X)
    Y=1-survival(X,L)
    return np.max(np.abs(Y[:,None]-np.array([np.arange(len(X)),np.arange(len(X))+1]).T/len(X)))

if __name__=='__main__':
    for L in [.086,.64,1.,3.,5.32356,7.59358,18.]:
        x,w=quad(256,L+12*np.sqrt(L)+1.)
        z=survival(x,L)
        norm=survival(0.,L)
        e=np.max(abs(z-survival(x,L,128)))
        mean=w@z
        variance=2*w@(x*z)-mean**2
        P=1.-2*w@(z*np.exp(-2*x))
        print('L,norm,mean,var,power discrepancy,resolution',L,norm,mean,variance,P-power(L),e)
        assert abs(norm-1)<1e-10 and abs(mean-L)<1e-10
        assert abs(P-power(L))<2.e-10 and e<1.e-9 and variance>0.
    print('matched log-transmission tail checks passed')
