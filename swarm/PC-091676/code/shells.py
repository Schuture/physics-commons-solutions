"""Second null test. Two vertically aligned core/annulus pairs.
The kinetic solver and launch sampler are separate from measurement.
"""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
from targets import bump
from pathlib import Path
import time
OUT=Path(__file__).resolve().parents[1]/'results'
ZC=np.array([1j,2j])
Z4=np.repeat(ZC,2)
BASE=np.array([.0975,.0975,.0525,.0525])
COEF=.094*np.array([-1.,1.,.5,-.5])
A=.30
MASS=5*BASE
M=MASS.sum()
TF=1.5
RAD=(.4*A,.6*A,A,1.3*A)
OUTER=2.75
def rho(x,s,sign,cdf=True):
    d=bump(x,.75,.25,cdf)
    for loc in (-1.5,1.5):
        d=d-.5*bump(x-loc,.75,.25,cdf)
    return BASE[s]*bump(x,OUTER,2.25,cdf)+sign*COEF[s]*d

def Kbars(z):
    """Circular log means with a polynomial radial mixture, for each test point."""
    z=np.asarray(z)[...,None]
    r=np.abs(z-ZC)
    ln=np.log(np.abs(z-ZC.conj()))
    t=np.minimum(1.,(r/(.4*A))**2)
    inside=np.log(np.maximum(r,.4*A))+.5*(3*(t-1)-1.5*(t*t-1)+(t**3-1)/3)
    # Outer disk: r^2/A^2=.36+.64 U, U~Beta(3,3).
    u=np.clip(((r/A)**2-.36)/.64,0,1)
    q=.36/.64
    poly,rem=np.polynomial.polynomial.polydiv([0,0,0,10,-15,6],[q,1])
    shift=rem[0]*np.log((1+q)/(u+q))
    for j,x in enumerate(poly):shift+=x*(1-u**(j+1))/(j+1)
    outside=np.log(np.maximum(r,A))-.5*shift
    return np.stack([(ln-inside)/z.imag,(ln-outside)/z.imag],axis=-1).reshape(z.shape[:-1]+(4,))

def draw(n,seed):
    rng=np.random.default_rng(seed)
    s=rng.choice(4,n,p=MASS/M)
    r=A*np.sqrt(np.where(s%2,.36+.64*rng.beta(3,3,n),.16*(1-rng.random(n)**(1/3))))
    z=Z4[s]+r*np.exp(2j*np.pi*rng.random(n))
    zet=np.sqrt(rng.uniform(.25,4.,n))*np.exp(2j*np.pi*rng.random(n))
    p=MASS[s]*rng.random(n)
    data={}
    for sign in [1,-1]:
        lo,hi=np.full(n,-OUTER),np.full(n,OUTER)
        for _ in range(53):
            x=(hi+lo)/2
            lt=rho(x,s,sign)<p
            lo[lt]=x[lt];hi[~lt]=x[~lt]
        x=(hi+lo)/2
        y=x-np.sum(Kbars(z)*(rho(x[:,None],np.arange(4),sign)-MASS/2),axis=-1)
        data[sign]=y*(n/M)
    return z,zet,data

def quadrature(nr,nt):
    r,w=np.polynomial.legendre.leggauss(nr)
    r=(r+1)/2;w=w/2
    rr=np.vstack((.4*r,.6+.4*r))
    u=(rr[1]**2-.36)/.64
    ww=np.vstack((w*6*r*(1-r*r)**2,w*60*u**2*(1-u)**2*.4*rr[1]/.64))
    p=(rr[:,:,None]*np.exp(2j*np.pi*np.arange(nt)/nt)).reshape(2,-1)
    z=(Z4[:,None]+A*np.tile(p,(2,1))).ravel()
    weights=np.tile(np.repeat(ww.ravel()/nt,nt),2)
    s=np.repeat(np.arange(4),nr*nt)
    K=np.empty((len(z),len(z)))
    bar=Kbars(z)
    for i in range(0,len(z),128):
        sl=slice(i,min(i+128,len(z)))
        zp=z[sl,None]
        j=np.arange(i,sl.stop);l=np.arange(len(j))
        d=np.abs(zp-z)
        d[l,j]=1
        K[sl]=weights*np.log(np.abs(zp-z.conj())/d)/zp.imag
        K[j,j]=0
        K[j,j]=bar[j,s[j]]-np.sum(K[sl]*(s[sl,None]==s),axis=1)
    return z,weights,s,K,bar

def predict(e,nr=8,nt=32,t=TF,tol=2e-12,verbose=False):
    st=time.perf_counter()
    z,w,s,K,bar=quadrature(nr,nt)
    obs=np.vstack((s<2,s>=2,4*z.imag,s==0,s==2))*w
    out=[]
    u0=e[None,:]+4*z.real[:,None]*t
    for sign in (1,-1):
        def cum(u):return (obs@rho(u,s[:,None],sign)).T
        u=u0.copy()
        for j in range(350):
            y=u0-K@rho(u,s[:,None],sign)
            # Exploit the two spatial basis functions in this target.
            y+=(bar@BASE)[:,None]*bump(u,OUTER,2.25)
            y+=(bar@COEF)[:,None]*sign*(bump(u,.75,.25)-.5*(bump(u-1.5,.75,.25)+bump(u+1.5,.75,.25)))
            err=np.max(abs(y-u))
            u=.95*y+.05*u
            if err<tol:break
        if err>=tol:raise ValueError(('kinetic iteration failed',err))
        if verbose:print(nr,nt,sign,j,err,time.perf_counter()-st,flush=True)
        out.append(np.array([cum(np.broadcast_to(e,u.shape)),cum(u),cum(u0)]))
    return np.array(out)

def contrast(val):
    """A minus B intensity in [-.5,.5], then B minus A core count in lowest disk."""
    return (val[...,0,:,2]-val[...,1,:,2],val[...,1,:,3]-val[...,0,:,3])

if __name__=='__main__':
    e=np.arange(-2,2.01,.25)
    vals=[]
    for nr,nt in [(6,24),(10,48),(14,80)]:
        c=predict(e,nr,nt,TF,verbose=True)
        v=np.diff(c,axis=2)/.25
        delta=v[0,:,:,2]-v[1,:,:,2]
        print(nr,nt,delta[1])
        print('contrasts',contrast(v[:,:,6:10].mean(axis=2)))
        if vals:print('refinement drift',np.max(abs(v-vals[-1]),axis=(0,1,2)))
        vals.append(v)
    np.savez_compressed(OUT/'shell_targets.npz',edges=e,targets=np.array(vals))
