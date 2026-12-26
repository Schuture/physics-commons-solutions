"""Turn a floating-point phase search into data for verify.py. The verifier
has no dependency on this code, the search, numerical libraries or the
finite-gap arguments. Usage from submission/:
 OPENBLAS_NUM_THREADS=1 python3 example/generate.py scripts/adaptive_140.out example/layers140.json
"""
from pathlib import Path
import sys
import json
import re
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from flat_search import Orbit,Spectrum,integrate,grid,limits,np,pi
from verify import Q
import os
if os.environ.get("ORBIT_KERNEL"):
    from fast_orbit import Orbit


def solution(path):
    info=Path(path).read_text().splitlines()
    params=re.match(r'n=(\d+) c=([\d.]+) r=([\d.]+)',info[0]).groups()
    x=np.array([float(t) for t in next(line for line in info if line.startswith('alpha ')).split()[1:]])
    n,c,r=float(params[0]),float(params[1]),float(params[2])
    assert len(x)==int(n)
    return int(n),c,r,x


def accurate_spectrum(n,c,r):
    P=c*n
    s,k,_=integrate(*grid(n,r),P,steps=3,quad=36)
    for _ in range(3):
        d=2*pi*k/P-s.omega
        move=s.right(d)
        s=Spectrum(s.a+move[:n],s.b+move[n:],64)
    assert max(abs(s.omega*P-2*pi*k))<5.e-9
    return s,k


def layers(n,c,r,x):
    s,k=accurate_spectrum(n,c,r)
    P=c*n
    assert int(8*P)==8*P
    N=int(8*P)
    t=(np.arange(N)+.5)/8.
    orb=Orbit(s,32)
    vals=[]
    for j in range(0,N,256):
        a=(t[j:j+256,None]*s.omega)%(2*pi)+x
        v,_,_=orb.batched(a,tol=5.e-11,size=96)
        vals.extend(v)
    # Precompensate the low spatial frequencies for piecewise-constant sampling.
    vals=np.array(vals)
    q=np.fft.irfft(np.fft.rfft(vals)/np.sinc(np.fft.rfftfreq(N)),n=N)
    q=np.rint(Q*q).astype(int)
    print('n c r',n,c,r, 'range',q.min()/Q,q.max()/Q)
    return s,k,q


def emit(s,q,path,eta=.0006):
    # Erode the excluded intervals by eta/n at both ends.
    a=np.rint(Q*(s.a+eta/s.n)).astype(int)
    b=np.rint(Q*(np.r_[0.,s.b]-eta/s.n)).astype(int)
    data={'a':a.tolist(),'b':b.tolist(),'values':q.tolist()}
    Path(path).write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='ascii')
    u,v=limits(s)
    lam=(u+v-3*(int(q.min())+int(q.max()))/Q)/2
    delta=1.5*int(q.max()-q.min())/(lam*Q)
    print('anticipated contrast',delta,'test energy',lam,
          'relative width', (v-u-6*eta/s.n)/(lam*(1+delta)))
    return data


if __name__=='__main__':
    params=solution(sys.argv[1])
    s,k,q=layers(*params)
    eta=float(sys.argv[3]) if len(sys.argv)>3 else .0006
    data=emit(s,q,sys.argv[2],eta)
    print('expected gap indices',*k.astype(int))
