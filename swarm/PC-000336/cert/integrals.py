#!/usr/bin/env python3
"""Certified normalizing integrals of the ellipsoidal source. See single.md."""
from single import *
def angle_table(N):
    # cos(pi v/(2N)), v=0..4N-1, by reduction and exact Taylor arithmetic.
    # Error < 2e-20, including the argument.
    checkpi()
    fact=factorial(78); X=2**80
    coeff=[(-1)**k*(fact//factorial(2*k)) for k in range(40)]
    assert F(22,7)**80/factorial(80)<F(1,10**24)
    tab=[]
    for v in range(4*N):
        u=(v+2*N)%(4*N)-2*N
        a=(u*qpi.numerator)**2
        b=(2*N*qpi.denominator)**2
        z=0;w=1
        for c in coeff[::-1]:
            z=z*a+c*w
            w*=b
        tab.append(round(F(z*X,fact*(w//b))))
    assert max(map(abs,tab))<=X+1
    return [F(t,X) for t in tab]
def fejer(N):
    assert N%2==0
    table=angle_table(N)
    a=[]
    for v in range(1,2*N,2):
        # first Fejer rule in angle variable. Relative errors are
        # bounded uniformly by controlling the smallest weight.
        c=table[v];s=table[(N-v)%(4*N)]
        w=1-sum(2*table[2*k*v%(4*N)]/(4*k*k-1) for k in range(1,N//2))
        assert w>F(1,N)
        a.append([float(c),float(s),float(w*2/N)])
    return np.array(a)
def circle(N):
    t=angle_table(N)
    return np.array([[float(t[4*j]),float(t[(N-4*j)%(4*N)])] for j in range(N)])
if __name__=='__main__':
    NR=448; NA=320
    r=fejer(NR);a=fejer(NA);b=circle(NA)
    L,C=trial()
    idx=[0]+list(range(2,8))+list(range(15,30))
    powers=L[idx];coef=C[idx]
    assert np.max(np.abs(coef).sum(0))<300
    t=np.array([float(F((-1)**k,factorial(2*k))) for k in range(19)])
    assert F(16,5)**38/factorial(38)<F(1,10**20)
    combs=np.array([float(comb(32,k)) for k in range(21,33)])
    out=np.zeros(4)
    with tempfile.TemporaryDirectory() as tmp:
        target=Path(tmp)/'integrals.so'
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fPIC','-shared',
            '-ffp-contract=off','-fno-fast-math',str(here/'integrals.cpp'),'-o',str(target)],check=True)
        lib=ct.CDLL(str(target))
        arr=lambda d:np.ctypeslib.ndpointer(dtype=d,flags=['C_CONTIGUOUS','ALIGNED'])
        dd=arr(np.float64);ii=arr(np.int32)
        lib.integrate.argtypes=[ct.c_int,ct.c_int,dd,dd,dd,ii,dd,dd,dd,dd]
        lib.integrate.restype=None
        try:
            lib.integrate(NR,NA,r,a,b,powers,coef,t,combs,out)
        finally:
            import _ctypes
            _ctypes.dlclose(lib._handle)
    print('points',2*NR*NA**2)
    print('A, B, minimum and maximum material',list(map(float,out)))
    # pad 0.0002 for truncated series, nodes and arithmetic
    assert 0.8273<out[0]<0.82779 and 0.9998<out[1]<1.00079
    print('enclosures 0.827 < A < 0.828; 0.999 < B < 1.001')
