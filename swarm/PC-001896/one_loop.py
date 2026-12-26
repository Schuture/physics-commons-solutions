#!/usr/bin/env python3
"""Independent one-loop checks. Direct Lindhard W, no interpolation or box code.
Grid changes below concern the reference alone. They do not estimate the
error of the vertex-corrected eigenvalues.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigh
from scipy.special import expit
from scipy.optimize import brentq
from scipy.integrate import quad
from analyze import RS,save_rows

alpha = (4/(9*np.pi))**(1/3)

def chemical_potential(T):
    def diff(mu):
        return quad(lambda p:p*p*expit((mu-p*p)/T),0.,4.,points=[1.],
                    epsabs=1.e-13,epsrel=1.e-13)[0]-1/3
    return brentq(diff,.85,1.1,xtol=1.e-14)

def radial(mu, rule):
    k = np.sqrt(mu)
    if rule==12:
        cuts = [0,.8*k,k,1.3*k,4.5]
    elif rule==15:
        cuts = [0,.85*k,k,1.15*k,1.8*k,4.5]
    else:
        cuts = [0,k-.18,k-.04,k,k+.04,k+.18,1.8*k,4.5]
    cuts = np.asarray(cuts)
    assert rule%(len(cuts)-1)==0
    u,v = leggauss(rule//(len(cuts)-1))
    half = np.diff(cuts)[:,None]/2
    p = (cuts[:-1,None]+half*(1+u)).ravel()
    w = (half*v).ravel()*p**2
    return p,w

def frequencies(T,nw,cut=30.):
    n = 4
    u,v = leggauss(nw-n)
    lo = 2*np.pi*T*n
    h = .5*np.log(cut/lo)
    x = lo*np.exp(h*(u+1))
    return np.r_[(2*np.arange(n)+1)*np.pi*T,x],np.r_[np.full(n,2*T),v*h*x/np.pi]

def angle(k,w,nc):
    a,b = np.triu_indices(len(k))
    p,t = k[a],k[b]
    # Choose the diagonal values of the log to integrate the radial constant.
    L = np.zeros((len(k),len(k)))
    i,j = np.triu_indices(len(k),1)
    L[i,j] = np.log((k[i]+k[j])/(k[j]-k[i]))/(2*k[i]*k[j])
    L += L.T
    K = 4.5
    target = K/2+(K*K-k*k)/(4*k)*np.log((K+k)/(K-k))
    np.fill_diagonal(L,(target-L@w)/w)
    assert np.max(abs(L@w-target))<1e-13
    c,v = leggauss(nc)
    q2 = (p[:,None]-t[:,None])**2 + (2*p*t)[:,None]*(1-c)
    weight = (.5*v)/q2
    delta = L[a,b]-np.sum(weight,axis=1)
    return np.sqrt(q2),weight,delta,a,b

def chi(q,nu):
    x = .5*q
    if nu==0.:
        x = np.where(x==1.,np.nextafter(1.,0.),x)
        return .5 + (1-x*x)/(4*x)*np.log1p(2*np.minimum(x,1.)/np.abs(1-x))
    u = nu/(2*q)
    z = (.5 + (1-x*x+u*u)/(8*x)*np.log1p(4*x/((x-1)**2+u*u))
         -.5*u*np.arctan2(2*u,u*u+x*x-1))
    mask = u>100*np.maximum(1.,x)
    y = u[mask]**-2
    b = x[mask]**2
    z[mask] = y*(1/3-(b/3+1/5)*y+(b**2/3+2*b/3+1/7)*y*y)
    return z

def solve(T,nk,nw,nc,rs=RS,cut=30.,restore=True):
    mu = chemical_potential(T)
    k,wk = radial(mu,nk)
    w,ww = frequencies(T,nw,cut)
    sw = np.sqrt(np.outer(ww,wk)/(2*np.pi**2)/(w[:,None]**2+(k*k-mu)**2)).ravel()
    q,wt,delta,a,b = angle(k,wk,nc)
    if not restore:
        delta[:] = 0
    qtf = 4*alpha*rs/np.pi
    n = nk*nw
    v = np.zeros((len(rs),n,n))
    for i in range(nw):
        for j in range(i,nw):
            s = np.zeros((len(rs),len(a)))
            for nu in (w[j]-w[i],w[j]+w[i]):
                X = chi(q,nu)/q**2
                for d,r in enumerate(rs):
                    s[d] += 4*np.pi*alpha*r*(
                        np.sum(wt/(1+qtf[d]*X),axis=1)+delta*nu**2/(nu**2+4*qtf[d]/3))
            for aa,bb in ((a,b),(b,a)):
                v[:,i*nk+aa,j*nk+bb] = v[:,j*nk+bb,i*nk+aa] = s
    for r,m in zip(rs,v):
        eig = eigh(-sw[:,None]*m*sw[None,:],subset_by_index=(n-1,n-1),
                   eigvals_only=True)[0]
        yield dict(rs=r,T=T,nk=nk,nw=nw,wmax=cut,nc1=nc,restore=int(restore),
                   mu=mu,lam0=eig)

def main():
    rows = []
    for nk,nc,res in ((12,24,False),(12,24,True),(12,64,True),(15,24,True),
                       (21,24,True),(42,24,True)):
        rows.extend(solve(.01,nk,12,nc,restore=res))
    # Vary the frequency count at fixed cutoff, then vary the cutoff with
    # the new count held fixed. These two controls concern lambda_0 alone.
    for cut in (30.,60.):
        rows.extend(solve(.01,12,20,24,cut=cut))
    for temp in (.02,.03,.04,.05,.06):
        rows.extend(solve(temp,12,12,24,rs=RS[-1:]))
    save_rows('one_loop.dat',rows)
    for r in rows:
        if r['rs'] in (.25,2,6):
            print(*(r[k] for k in ('rs','T','nk','nw','wmax','nc1','restore','lam0')))
if __name__=='__main__':
    main()
