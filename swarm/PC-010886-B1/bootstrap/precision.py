"""Generate extended precision samples for whiten9.py, untrusted."""
import os,ctypes as ct
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[k]='1'
import highwide
from pathlib import Path
import numpy as np
from scipy.fft import dct
from fractions import Fraction
lib=ct.CDLL(str(Path(os.environ["TMPDIR"])/'tables.so'))
wide=np.longdouble
def ptr(a):
    assert a.flags.c_contiguous
    return a.ctypes.data_as(ct.c_void_p)
def raw(l,d,p,k,M=0):
    d=np.ascontiguousarray(d,dtype=wide)
    h=np.empty((2,len(d),(k+1)*(k+3)//8))
    lib.block(len(d),k,l,M,int(p),ptr(d),ptr(h))
    return h
def large(k,L,p):
    w=highwide.cosines(k)
    q=(w+1)/(2*(L+1))
    x=(w+1)*.5
    nodes,weights=highwide.angular_weights(k,q)
    nodes=np.ascontiguousarray(nodes)
    weights=np.ascontiguousarray(weights)
    assert nodes.dtype==weights.dtype==q.dtype==x.dtype==wide
    h=np.empty((2,k+1,k+1,(k+1)*(k+3)//8))
    lib.large(k,int(p),ptr(q),ptr(x),ptr(nodes),ptr(weights),ptr(h))
    return h
def apply(H,W):
    shape=H[0].shape
    h=np.ascontiguousarray(H)
    if W is None:return h[0]
    k=len(W)
    a=np.ascontiguousarray(np.pad(W,((0,0),(0,(-k)%4))),dtype=np.float64)
    out=np.empty(shape,dtype=wide)
    assert h.shape[-1]==k
    lib.apply(out.size//k,k,ptr(h[0]),ptr(h[1]),ptr(a),ptr(out))
    return out
def cheb(x,axis=0):
    z=x.swapaxes(axis,0)
    if len(z)==1:return x
    z=dct(z,type=1,axis=0)/(len(z)-1)
    z[[0,-1]]*=.5
    return z.swapaxes(axis,0)
def covector(W,z):
    # Final basis pullback in exact arithmetic.
    v=[Fraction(*a.as_integer_ratio()) for a in z]
    return [sum(Fraction(float(b))*a for b,a in zip(row,v)).as_integer_ratio() for row in W]
if __name__=='__main__':
    import wideblocks as ref
    rng=np.random.default_rng(47)
    for k,M in ((17,8),(35,20),(39,22)):
        for j in [0,2,2*M]:
            d=rng.uniform(j+1.4,2*M+3,7).astype(wide)
            a=raw(j,d,1028900,k,M)
            u=(4/(d[:,None]+4))**k*ref.block(j,d,wide('1.0289'),k,M)
            B=rng.normal(size=(len(a[0,0]),)*2)
            err=np.max(abs(a[0]+a[1].astype(wide)-u)/np.max(abs(u),axis=1)[:,None])
            change=np.max(abs(apply(a,B)-u@B)/np.max(abs(u),axis=1)[:,None])
            assert err<1e-13 and change<1e-13
            print(k,j,'block error',float(err),'pullback error',float(change))
        a=large(k,2*M+10,1028900)
        u=cheb(cheb(a[0]+a[1].astype(wide)),1)
        err=np.max(abs(u-highwide.chart(k,2*M+10,wide('1.0289'))))/np.max(abs(u))
        assert err<1.e-13
        print(k,'high spin error',float(err))

