"""Double-double products in a new coordinate system for the high-order search."""
from precision import lib,wide,ptr,Fraction,np
from pathlib import Path
import ctypes as ct
import os
L=ct.CDLL(str(Path(os.environ["TMPDIR"])/'refine.so'))

def dd(A):
    h=A.astype('float64')
    return np.stack([h,(A-h).astype('float64')])
def times(A,W,expanded=False):
    k=A.shape[-1]
    assert W.shape==(2,k,k)
    v=np.ascontiguousarray(np.pad(W,((0,0),(0,0),(0,(-k)%4))))
    A=np.ascontiguousarray(A)
    out=np.empty(A.shape) if expanded else np.empty(A[0].shape,dtype=wide)
    L.update(A[0].size//k,k,v.shape[2],ptr(A[0]),ptr(A[1]),ptr(v[0]),ptr(v[1]),int(expanded),ptr(out),ptr(out))
    return out
def pull(W,z):
    v=[Fraction(*a.as_integer_ratio()) for a in z]
    return [sum((Fraction(float(x))+Fraction(float(y)))*a for x,y,a in zip(r,s,v)).as_integer_ratio()
            for r,s in zip(W[0],W[1])]
if __name__=="__main__":
    rng=np.random.default_rng(31)
    for n in (2,4,9,21):
        A,B=map(dd,rng.normal(size=(2,n,n)).astype(wide))
        x=np.array([wide(i)/13 for i in range(n)])
        C=times(A,B,True)
        v=pull(C,x)
        r=[Fraction(*z.as_integer_ratio()) for z in x]
        u=[sum(Fraction(float(c))*y for c,y in zip(row,r)) for row in B[0]]
        w=[sum(Fraction(float(c))*y for c,y in zip(row,u)) for row in A[0]]
        error=max(float(abs(Fraction(*t)-s)) for t,s in zip(v,w))
        print(n,'absolute error',error)
        assert error<1.e-27
        assert np.max(abs(times(A,B)-A[0].astype(wide)@B[0].astype(wide)))<1.e-15

