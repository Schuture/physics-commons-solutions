"""Plane-wave pilot with exactly equal-length random gratings, plus a slow mode."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from itertools import product
from scipy.linalg import eigvalsh
rng=np.random.default_rng(6264211)
def indices(n):
    return np.array(list(product(range(-n,n+1),repeat=3)))
def frame(p):
    v=p/np.linalg.norm(p,axis=1)[:,None]
    e=np.eye(3)[np.argmin(abs(v),axis=1)]
    u=np.cross(v,e)
    u/=np.linalg.norm(u,axis=1)[:,None]
    return np.stack([np.cross(v,u),u],axis=1)
def spectrum(V,h,delta,cutoff,vector):
    # FFT of multiplier in the common physical cell.
    coeff=np.fft.fftn(1/(1+delta*V) if vector else 1+delta*V)/V.size
    j=indices(cutoff); j=j[np.sum(j*j,axis=1)<=cutoff**2]
    M=coeff[tuple(np.moveaxis(j[:,None,:]-j[None,:,:],-1,0))]
    I=[]
    # Avoid p=0 for the vector calculation.
    for x in np.array([[.01,.02,.03],[.5,.5,.5],[.5,0,.5],[0,0,.5],[.21,.11,.24],[.29,.49,.12],[.1,.2,.3]]):
        p=(j+x)*h
        if vector:
            u=frame(p); c=np.cross(p[:,None,:],u).reshape(-1,3)
            A=(c@c.T)*np.repeat(np.repeat(M,2,0),2,1)
            d=eigvalsh(A,subset_by_value=(0.,2.3))
        else:
            A=np.diag(np.sum(p*p,axis=1))
            d=eigvalsh(A,M,subset_by_value=(0.,2.3))
        I.append(d)
    n=min(map(len,I)); I=np.array([d[:n] for d in I])
    widths=I.min(axis=0)[1:]-I.max(axis=0)[:-1]
    mid=(I.min(axis=0)[1:]+I.max(axis=0)[:-1])/2
    valid=(mid>=.8)&(mid<=1.2)
    assert np.any(valid)
    return len(j),np.max(widths[valid]),np.min(np.abs(I-1))
def run():
    h=2/3
    j=indices(3); j=j[np.sum(j*j,axis=1)==9]
    q=j[(j@np.array([1,10,100]))>0]
    assert len(q)*2==len(j)
    print('physical wavelength cell side at energy 1',1/h,'exact length 2 pairs',len(q))
    n=36
    x=np.arange(n)*2*np.pi/n
    xx=np.stack(np.meshgrid(x,x,x,indexing='ij'),axis=-1)
    phase=xx@q.T
    # random uniform phases with a smooth saturation, or angular Gaussian field + sign
    u=.18*np.cos(xx[...,2])
    X=np.sum(np.cos(phase+rng.uniform(0,2*np.pi,len(q))),axis=-1)/np.sqrt(len(q))
    Y=(np.cos(phase)@rng.normal(size=len(q))+np.sin(phase)@rng.normal(size=len(q)))/np.sqrt(len(q))
    for name,F in [('smooth',np.tanh(X)),('binary',np.sign(Y))]:
        profile=u+.72*F
        cf=np.fft.fftn(profile)/profile.size
        power=np.sum(abs(cf[tuple(j.T)])**2)
        assert np.max(abs(profile))<=1
        print(name,'mean square %.6f exact sphere power %.6f'%(np.mean(profile**2),power))
        for vector in (False,True):
            V=(profile+1)/2 if vector else profile
            for cut in [3,4]:
                modes,w,d=spectrum(V,h,.12,cut,vector)
                print('  vector %d modes %d max sampled interval separation %.7f nearest %.7g'%(vector,modes,w,d))
    # A cap-controlled finite dictionary with small discrepancy allowed locally.
    for delta in [.4,.25,.16]:
        s=delta**2
        N=int(np.ceil(48/s**2))
        u=np.arange(N)
        z=1-2*((u+.5)/N)
        a=u*np.pi*(3-np.sqrt(5))
        Q=2*np.stack([np.sqrt(1-z*z)*np.cos(a),np.sqrt(1-z*z)*np.sin(a),z],axis=1)
        # Round using integer points on a stereographic chart.
        L=int(np.ceil(1000/s))
        b,c=np.rint((Q[:,:2]/(2+abs(Q[:,2,None]))*L)).astype(np.int64).T
        R=2*np.stack([2*b*L,2*c*L,np.where(z>0,1,-1)*(L*L-b*b-c*c)],axis=1)/(L*L+b*b+c*c)[:,None]
        assert np.max(np.linalg.norm(Q-R,axis=1))<s/10
        assert np.max(abs(np.linalg.norm(R,axis=1)-2))<1.e-12
        centers=R[::max(1,N//256)]
        mass=max(np.mean(np.linalg.norm(R-v,axis=1)<=s) for v in centers)
        print('  delta %.3g directions %d max sampled cap mass / delta^4 %.5f'%(delta,N,mass/s**2))
        assert mass<2*s**2
if __name__=='__main__':
    run(); print('PASS')
