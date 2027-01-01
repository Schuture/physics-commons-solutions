"""An explicit finite phase alphabet for held complex samples. Example input
is launch_pair.npz. No spectral data are read. In general supply q[arm,knot]
and scalar dx, using one left endpoint per held bin. The block count must
divide the number of bins. A global carrier can turn the phase staircase
into a repeating small phase sweep without changing the controls."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
import json,argparse
from pathlib import Path

def encode(q,dx,blocks,ampbits,s,p,index):
    assert q.ndim==2 and q.shape[1]%blocks==0 and blocks>0 and dx>0
    assert np.all(np.isfinite(q)) and np.isfinite(dx) and 1<=ampbits<=42
    assert s>=3 and p>=1 and p+s<=46 and 0<=index<(1<<p)
    den=1<<(p+s)
    unit=2*np.pi/den
    gain=2.**(-ampbits)
    assert np.max(abs(q))/gain<2**52
    A=np.rint(abs(q)/gain).astype('int64')
    phi=np.rint(np.angle(q)/unit).astype('int64')%den
    bidx=np.arange(q.shape[-1])//(q.shape[-1]//blocks)
    d=2*index+1-(1<<p)
    # Formula valid modulo 2**(p+s) also if the unsigned bit product wraps.
    out=(phi+bidx*d)%den
    b=dx*q.shape[-1]/blocks
    return dict(amplitude=A,phase=out,base_phase=phi,phase_den=den,
                amp_unit=gain,dx=dx,index=index,angle_numerator=d,
                arc_exponent=s,index_bits=p,blocks=blocks,
                angular_carrier=-unit*d/b)

def transfer(x,z,h):
    # Exact constant-hold step formula evaluated numerically. Products over
    # the last axis, with z a scalar and leading axes denoting records.
    y=np.sqrt(z*z+abs(x)**2)
    g=np.exp(1j*h*z)
    c=g*np.cos(h*y)
    a=g*np.sinc(h*y/np.pi)*h
    T=np.stack([c-1j*z*a,x*a,-x.conj()*a,c+1j*z*a],axis=-1).reshape(x.shape+(2,2))
    while T.shape[-3]>1:
        n=T.shape[-3]//2
        v=T[...,1:2*n:2,:,:]@T[...,0:2*n:2,:,:]
        if 2*n!=T.shape[-3]:v=np.concatenate((v,T[...,-1:,:,:]),axis=-3)
        T=v
    return T[...,0,:,:]

def test(q,d):
    unit=2*np.pi/d['phase_den']; a=d['amplitude']*d['amp_unit']
    u=np.exp(1j*unit*d['angle_numerator'])
    p=a*np.exp(1j*unit*d['base_phase'])
    zeta=a*np.exp(1j*unit*d['phase'])
    h=d['dx']
    n=d['blocks']
    errors=[]
    # Independent checks of the full-product rule at four off-axis probes.
    for z in [-.42+.90j,.04+.94j,.5+1.13j,-.17+.53j]:
        b=transfer(p.reshape(len(q),n,-1),z,h)
        direct=transfer(zeta,z,h)[:,0,0]
        coef=np.zeros((len(q),2,n+1),complex)
        coef[:,0,0]=1.
        for j in range(n):
            if j:coef[:,1,1:],coef[:,1,0]=coef[:,1,:-1].copy(),0.
            coef=b[:,j]@coef
        pred=np.polynomial.polynomial.polyval(u,coef[:,0].T)
        errors.append([float(max(abs(pred/direct-1))),
                       float(max(abs(coef[:,0,0]/np.prod(b[:,:,0,0],axis=1)-1)))])
    assert np.max(errors)<1.e-8
    return dict(blocks=int(n),index=int(d['index']),denominator=int(d['phase_den']),
             angle_numerator=int(d['angle_numerator']),slope=float(d['angular_carrier']),
             sample_quantization_rms=np.mean(abs(q-p)**2,axis=1)**.5,
             max_relative_polynomial_error=np.max(errors,axis=0))

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('input',type=Path)
    a.add_argument('output',type=Path)
    a.add_argument('--blocks',type=int,default=32)
    a.add_argument('--amplitude-bits',type=int,default=14)
    a.add_argument('--arc-exponent',type=int,default=10)
    a.add_argument('--index-bits',type=int,default=10)
    a.add_argument('--index',type=int)
    a.add_argument('--check',action='store_true')
    t=a.parse_args()
    with np.load(t.input) as v:
        q=v['q'] if 'q' in v else np.stack([v['q0_A'],v['q0_B']])
        dx=float(v['dx'])
    if q.ndim==1:q=q[None,:]
    idx=t.index
    if idx is None:idx=int(np.random.default_rng().integers(1<<t.index_bits))
    params=encode(q,dx,t.blocks,t.amplitude_bits,t.arc_exponent,t.index_bits,idx)
    if t.check: print(json.dumps(test(q,params),default=lambda x:x.tolist(),indent=2))
    assert t.input.resolve()!=t.output.resolve() and t.output.suffix=='.npz'
    np.savez_compressed(t.output,**params)

