"""Generate larger designs in batches, using optional trigonometric oversampling.
This floating-point search stage is separate from integer verification.
Use OPENBLAS_NUM_THREADS=1, ORBIT_WORKERS and ORBIT_KERNEL as in wide_search.py.
"""
import sys
import time
import json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from generate import emit,solution,Q,pi,np
from wide_search import workers,prepare,Orbit


def reconstruct(t,orb,x,omega,tolerance=1.e-10):
    out=np.empty(len(t))
    def fill(start):
        sel=slice(start,start+160)
        a=(t[sel,None]*omega)%(2*pi)+x
        p=orb.inverse(a,tol=tolerance)
        out[sel]=-np.cos(p)@orb.s.g
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(fill,range(0,len(t),160)))
    return out


def convert(v,N):
    l=len(v)
    assert N%l==0
    # Samples start at 1/16, with spacing 1/4 if l=4P. Interpolate
    # this real trigonometric polynomial to the full number of layers.
    w=np.fft.rfft(v)
    if N>l and l%2==0:
        w[-1]*=.5
    z=np.zeros(N//2+1,dtype=complex)
    z[:len(w)]=w*(N/l)
    if N>l:
        err=max(abs(np.fft.irfft(z,n=N)[::N//l]-v))
        assert err<1.e-10
    q=np.fft.irfft(z/np.sinc(np.fft.rfftfreq(N)),n=N)
    return np.rint(Q*q).astype(int)


def run(source,path,eta=.0007,rate=4):
    n,c,r,x=solution(source)
    P=n*c
    N=int(P*8)
    assert N==P*8 and rate in [1,2,4,8]
    s,k=prepare(n,c,r)
    orb=Orbit(s,24)
    t=1/16+np.arange(int(rate*P))/rate
    print('sampling',len(t),'interpolating to',N,flush=True)
    v=np.zeros(len(t))
    time0=time.monotonic()
    for j in range(0,len(t),7680):
        sub=slice(j,j+7680)
        v[sub]=reconstruct(t[sub],orb,x,s.omega)
        print('samples',min(j+7680,len(v)),'seconds',round(time.monotonic()-time0,3),flush=True)
    q=convert(v,N)
    print('range',q.min()/Q,q.max()/Q)
    data=emit(s,q,path,eta)
    print('expected gap indices',*k.astype(int),flush=True)
    return data


def test():
    for n in [80,140]:
        src=Path('scripts')/('adaptive_%d.out'%n)
        n,c,r,x=solution(src)
        s,k=prepare(n,c,r)
        orb=Orbit(s,24)
        t=(np.arange(int(8*n*c))+.5)/8
        v=reconstruct(t,orb,x,s.omega)
        true=convert(v,len(v))
        initial=np.array(json.loads(Path('example/layers%d.json'%n).read_text())['values'])
        print('n',n,'max integer difference from earlier direct computation',max(abs(true-initial)))
        for factor in [8,4,2]:
            approx=convert(v[::factor],len(v))
            err=max(abs(approx-true))/Q
            print('n',n,'samples per unit',8//factor,'max error',err,'normalized',n*err)
            if factor==2:assert n*err<.0001


if __name__=='__main__':
    if len(sys.argv)==1:test()
    else:run(sys.argv[1],sys.argv[2],float(sys.argv[3]) if len(sys.argv)>3 else .0007,
             int(sys.argv[4]) if len(sys.argv)>4 else 4)
