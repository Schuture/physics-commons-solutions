"""Field-only smoothed two-dimensional DOS readout on a rectangular grid.

Input npz requires just "q" (odd sample count including both endpoints) and
"dx" (positive spacing). No spectral or position data. Replicate by passing
the saved offset or a seed. The fixed output grid has no fiducial peaks.
"""
import argparse
from pathlib import Path
import numpy as np
from field import loga

XR,YR=26,10
BASE=32
HALO=10
A=HALO/BASE
P=14
XI=np.arange(-XR,XR+1)/BASE
ETA=1+np.arange(-YR,YR+1)/BASE
CENTER=XI+1j*ETA[:,None]

def phi(d):
    return ((P+1)/(np.pi*A**2))*np.maximum(0,1-(abs(d)/A)**2)**P

def laplace(d):
    u=(abs(d)/A)**2
    return ((4*P*(P+1))/(np.pi*A**4))*(P*u-1)*np.maximum(0,1-u)**(P-2)

def random_shift(seed):
    return np.random.default_rng(seed).random(2)-.5

def grid(shift,factor):
    xr,yr,m=XR*factor,YR*factor,HALO*factor
    d=1/(BASE*factor)
    a,b=shift
    assert max(abs(a),abs(b))<=.5
    z=(np.arange(-xr-m,xr+m+1)+a)*d+1j*(1+d*(np.arange(-yr-m,yr+m+1)+b))[:,None]
    # Offsets from the first output point to all probes within kernel reach.
    delta=z[:2*m+1,:2*m+1]-CENTER[0,0]
    w=laplace(delta)*d**2/(2*np.pi)
    return z,w

def apply(data,w,factor):
    v=np.lib.stride_tricks.sliding_window_view(data,w.shape,axis=(-2,-1))
    return np.einsum('...ij,ij->...',v[...,::factor,::factor,:,:],w)

def measure(q,dx,shift,factor=1):
    if len(q)<3 or len(q)%2==0 or dx<=0 or not q.ndim==1:raise ValueError("need odd length >=3 and positive dx")
    if factor<1 or int(factor)!=factor:raise ValueError('positive integer grid factor')
    z,w=grid(shift,factor)
    # Block the probes to improve cache reuse. All blocks use the same field.
    a=np.concatenate([loga(q,dx,b).real for b in np.array_split(z.ravel(),int(np.ceil(z.size/512)))])
    pot=a.reshape(z.shape)/((len(q)-1)*dx)
    image=apply(pot,w,factor)
    return dict(density=image,probes=z,log_per_length=pot,weights=w,offset=shift,
                xi=XI,eta=ETA,radius=A,degree=P,factor=factor)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("window",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--factor",type=int,default=1)
    p.add_argument("--seed",type=int,default=0)
    p.add_argument("--offset",type=float,nargs=2)
    a=p.parse_args()
    if a.window.resolve()==a.output.resolve():raise ValueError("use distinct paths")
    with np.load(a.window) as f:q,dx=f["q"],float(f["dx"])
    z=measure(q,dx,random_shift(a.seed) if a.offset is None else a.offset,a.factor)
    np.savez_compressed(a.output,**z)
    print("density range",z["density"].min(),z["density"].max(),"grid shape",z["density"].shape)

