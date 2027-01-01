"""Finite IQ example of pulse.md. Given a uniform q grid, encode an IQ train
of nonnegative sinc^4 pulses on the same grid. The random quadrature midpoint
of index k is (2*k+1-2**p)/2**p. Uses all index bits for encoding. The optional
numerical readback evaluates the finite aperiodic sum, including sidelobes."""
import os
for x in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[x]='1'
import numpy as np
import math,json,argparse
from scipy.signal import fftconvolve
from pathlib import Path

def encode(q,h,L,seed,bits):
    assert np.all(np.isfinite(q)) and q.ndim==2 and h>0 and L>0
    assert h<1 and 1<=bits<=35
    n=q.shape[-1]
    p=math.ceil(12*math.log2(2+L))
    rng=np.random.default_rng(seed)
    d=rng.integers(0,256,(2,n,(p+7)//8),dtype=np.uint8)
    d[:,:,0]&=(1<<((p-1)%8+1))-1
    cap=1/np.sqrt(h)
    clipped=q*(cap/np.maximum(cap,abs(q)))
    e=np.stack([clipped.real,clipped.imag],axis=1)
    assert np.max(abs(e))*2**bits < 2**52
    return dict(base=np.rint(e*2**bits).astype(np.int64),bits=bits,h=h,
                index_be=d,midpoint_bits=p,amplitude_bits=math.ceil(-math.log2(h)),L=L)

def decode(d):
    x=d['base']*(2.**(-int(d['bits'])))
    p=int(d['midpoint_bits'])
    # Convert the exact dyadic midpoint to binary64, using a Python integer numerator.
    y=np.array([[(2*int.from_bytes(t.tobytes(),'big')+1-(1<<p))/(1<<p)
                 for t in row] for row in d['index_be']])
    x=x+(2.**(-int(d['amplitude_bits'])))*y
    return x[:,0]+1j*x[:,1]

def shape(u):
    return .75*np.sinc(.5*u)**4

def render(v,r):
    # Oversampling factor r. Produce through the last pulse center.
    n=v.shape[-1]; k=(n-1)*r
    pulse=shape(np.arange(-k,k+1)/r)
    samples=np.zeros((len(v),k+1),complex); samples[:,::r]=v
    return fftconvolve(samples,pulse[None,:],axes=(-1,),mode='same')

def test(q,d):
    from field import read,probe_grid
    v=decode(d); h=d['h']
    p=render(v,2); n=v.shape[-1]
    ix=np.array([0,n//5+1,n-1,n,n+512,2*n-3])
    ref=v@shape(ix[None,:]/2-np.arange(n)[:,None])
    discrepancy=np.abs(p[:,ix]-ref).max()
    assert discrepancy<1.e-11
    full=render(v,4)
    assert abs(full[:,::2]-p).max()<1.e-11
    def features(arr,r,angles):
        half=n*r//2; count=round(d['L']/h)*r
        assert count<half and abs(count*h/r-d['L'])<1.e-9
        w=[(half-count,half),(half,half+count)]
        z=probe_grid([-.5+1j,1j,.5+1j],angles,[.20,.29])
        return np.stack([read(row,h/r,w,z) for row in arr])
    a=features(p,2,48)
    b=features(full,4,48)
    c=features(full,4,96)
    ideal=features(q,1,96)
    err=np.linalg.norm(q-p[:,::2],axis=1)/np.linalg.norm(q,axis=1)
    return dict(index_bits=d['midpoint_bits'],amp=2.**(-d['amplitude_bits']),
        h=h,angular_limit=2*np.pi/h,base_fractional_bits=d['bits'],num_samples=n,
        direct_sum_error=discrepancy,relative_sample_grid_error=err,
        field_population_intensity=c,reference=ideal,
        refinement_spatial=abs(b-a).max(axis=(0,1)),refinement_angles=abs(c-b).max(axis=(0,1)))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--seed',type=int)
    p.add_argument('--L',type=float)
    p.add_argument('--bits',type=int,default=14)
    p.add_argument('--check',action='store_true')
    a=p.parse_args()
    with np.load(a.input) as f:
        q=f['q'] if 'q' in f else np.stack([f['q0_A'],f['q0_B']])
        if q.ndim==1:q=q[None]
        h=float(f['dx'])
        L=a.L if a.L is not None else float(f['L'])
        x0=float(f['x0']) if 'x0' in f else -q.shape[-1]*h/2
    d=encode(q,h,L,a.seed,a.bits);d['x0']=x0
    if a.check:
        assert abs(x0+q.shape[-1]*h/2)<1.e-9
        print(json.dumps(test(q,d),default=lambda x:x.tolist(),indent=2))
    assert a.input.resolve()!=a.output.resolve() and a.output.suffix=='.npz'
    np.savez_compressed(a.output,**d)

