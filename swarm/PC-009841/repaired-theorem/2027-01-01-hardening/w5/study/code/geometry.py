"""Typical records and F10 small-ball factors. Density diagnostics, not an event bound."""
import numpy as np
from scipy.special import gammaln
from optics import cn
from truth import point,norm2

def design():
    for alpha,nu in ((.1,1.),(.2,2.),(.5,1.),(.1,4.)):
        for m,n in ((50,1600),(100,1400),(200,1200),(400,1000),(1600,500),(6400,300)):
            yield n,(alpha,nu,m)

def sample(params,seed):
    alpha,nu,m=params
    rng=np.random.default_rng(seed)
    pt=point(alpha,nu)
    st=pt.field()
    k=round(alpha*m)
    q,t,a,c,z,gamma,L=[st[i] for i in ('q','t','a','c','z','gamma','L')]
    w=cn(rng,m)*np.sqrt(q)
    T=abs(w)**2/gamma
    R=t*np.exp(-T)
    click=rng.random(m)>=R
    f=click/(1-R)
    B=(f-c)*w
    b=norm2(B)
    r=np.vdot(B,w).real/m
    q0=norm2(w)
    u=np.linalg.solve(np.vander(L,3,increasing=True).T,np.array([b,r,q0]))
    unom=pt.weights*z*(z*pt.C+c*gamma)
    delta=2*f*T*R/(1-R)
    d2=.5*np.mean((f-c-delta)**2+(f-c)**2)
    logrec=np.log(np.pi*q)+q0/q+np.mean(np.where(click,np.log(pt.p/(1-R)),np.log(pt.d/R)))
    # One unconditional Haar image. Uniform in the complex complement for the
    # projection statistic. Compare the squared fractions to a Dirichlet draw.
    Y=cn(rng,m)
    Y/=np.linalg.norm(Y)
    act=Y[:k]
    vals=np.array([act.real@act.real,act.imag@act.imag,np.sum(abs(Y[k:])**2)])
    pvec=pt.weights
    vector=np.sqrt(m+1)*(vals-pvec)/np.sqrt(pvec*(1-pvec))
    cosine=act.real@act.imag/np.sqrt(vals[0]*vals[1])
    V=cn(rng,m-1)
    V/=np.linalg.norm(V)
    expstat=-(m-2)*np.log1p(-abs(V[0])**2)
    out=dict(feasible=float(u.min()>0),sector_mass_err=np.max(abs(u-unom)),
             tracemean=np.mean(f-c-.5*delta),d2=d2,targetd2=st['d2'],
             chi=d2*st['l2'],goalchi=st['chi'],chi_fail=float(d2*st['l2']>=1),
             normalized_real_sq=vector[0]**2,normalized_inactive_sq=vector[2]**2,
             scaled_cos2=k*cosine**2,scaled_proj=expstat,proj90=float(expstat>np.log(10)),
             record=logrec,target_volume=-st['I'])
    if u.min()<=0: return out
    # Evaluate the exact Dirichlet *density* at the required fractions.
    # No claim that it equals the probability of a ball.
    rstar=q0-r**2/b
    frac=u/b
    logdir=(gammaln(m)+np.sum((m*pvec-1)*np.log(frac)-gammaln(m*pvec)))/m
    lognom=pt.weights@np.log((z*pt.C+c*gamma)/(z+c*gamma))
    sigma=1.e-2
    density=logrec+logdir+(1-2/m)*np.log(sigma*sigma/rstar)-np.log(np.pi*np.e*sigma*sigma)
    out.update(rstar=rstar,rstar_nom=q*gamma/(z+c*gamma),dir=logdir,dir_nom=lognom,
               logvolume=density,volume_err=density+st['I'],
               finite_power_correction=-2/m*np.log(sigma*sigma/rstar))
    return out
