#!/usr/bin/env python3
"""Finite phase/lower resolvent certificate for one added ellipsoid.
The proof and arithmetic model are in single.md. All trial data are rational.
"""
from certify import *
from occupied import checkpi,qpi
from math import prod, factorial, ceil, comb
import time
if not __debug__: raise RuntimeError('keep assertions enabled')
# Source b = (1-|r|^2)^2 P(r), r in ellipsoid coordinates. Polynomial
# coefficients in trial.txt are in thousandths, even total degrees 0,2,4.
def trial():
    rows=np.loadtxt(here/'trial.txt',dtype=np.int64)
    assert rows.shape==(22,6)
    powers=rows[:,:3]
    assert np.all(powers>=0)
    assert set(map(tuple,powers))==set(x for x in it.product(range(5),repeat=3)
        if sum(x) in (0,2,4))
    assert np.max(abs(rows[:,3:]))<50000
    B={tuple(map(int,r[:3])):[int(x) for x in r[3:]] for r in rows}
    def lap(B):
        out={}
        for mon,c in B.items():
            for i,z in enumerate(mon):
                if z<2:continue
                t=list(mon);t[i]-=2
                dest=out.setdefault(tuple(t),[0,0,0])
                for j in range(3):dest[j]+=z*(z-1)*c[j]
        return out
    def sub(n):return {t:c for t,c in B.items() if sum(t)==n}
    def scale(B,k):
        assert all(c%k==0 for r in B.values() for c in r)
        return {t:[c//k for c in r] for t,r in B.items()}
    entries=[sub(0),scale(lap(sub(2)),-2),sub(2),scale(lap(lap(sub(4))),8),scale(lap(sub(4)),2),sub(4)]
    table=[]
    for item in entries:
        print('degree',sum(next(iter(item))),'coefficient l1',np.max(np.sum(np.abs(list(item.values())),axis=0))/1000)
        for t,c in sorted(item.items()):table.append((t,c))
    return (np.array([t for t,_ in table],np.int32),
            np.array([c for _,c in table],np.float64)/1000)
def radial_table():
    # J_i(s)=2^i F^(i)(s) with F(s) the radial transform of (1-r^2)^2.
    # Coefficients of powers 0..9 about each integer center 0..159.
    # Exact power series using qpi, with coefficient and tail tests.
    checkpi()
    n=64
    def df(k):return prod(range(1,8+2*k,2))
    data=[]
    for i in range(14):
        den=[df(i+j)*2**j*factorial(j) for j in range(n+2)]
        assert den[n+1]>160**(n+1)*10**50
        assert all(den[n]%d==0 for d in den[:n])
        w=[(-1)**(i+j)*(den[n]//d) for j,d in enumerate(den[:n+1])]
        row=[]
        for c in range(160):
            v=0
            for a in w[::-1]:v=v*c+a
            z=32*qpi*F(v,den[n])
            assert abs(z)<F(2*32*22,7*df(i))
            row.append(z)
        data.append(row)
    out=[]
    for c in range(160):
        blocks=[]
        for i in range(5):
            co=[data[i+k][c]/(factorial(k)*2**k) for k in range(10)]
            assert sum(map(abs,co)) <= F(3*32*22,7*df(i))
            assert F(35*df(i),df(i+10)*2**10*factorial(10))<F(1,10**17)
            assert all(abs(F(float(x))-x)<=F(1,2**52)*abs(x) for x in co)
            blocks.append(list(map(float,co)))
        out.append(blocks)
    return np.array(out,float)

def grid(P):
    assert P%2==0 and 2<=P<=512
    # Strictly positive components (2j+1)/(2P) sorted in wedge.
    # P even rules out ties on the Brillouin faces.
    a=[]
    for i in range(P):
        for j in range(i+1):
            for k in range(j+1):
                if 2*(i+j+k)+3>=3*P:break
                # 24 permutations/signs mod inversion per entry; multiplicity
                # stored times 3 (2 / # coordinate permutations fixing k).
                a.append([2*i+1,2*j+1,2*k+1,1 if i==k else (3 if i==j or j==k else 6)])
    a=np.array(a,np.int32)
    assert 24*int(a[:,3].sum())==3*4*P**3
    return a

def table_g(R100):
    # same upper dyadic as the second-gap certificate; allow more labels.
    assert 460<=R100<=520
    m=make_labels(R100)
    m0=make_labels(460)
    assert np.array_equal(m[:len(m0)],m0) and len(m)<=160
    A=make_tables(m,32,21,6,112)
    I=np.eye(len(m),dtype=object)
    assert F(len(m),2*D)<F(PAD,D)
    hi=(A[2].astype(object)+(int(TOL*D)+PAD)*I)
    assert max(map(abs,hi.flat)) < 2*D
    s=1-2*(m[:,0]%2)  # translate host by (1/2,1/2,1/2)
    G=np.array(hi,float)/D*s[:,None]*s
    return np.ascontiguousarray(m,dtype=np.int32),np.ascontiguousarray(G)
def tables(P,R):
    j=radial_table()
    m,G=table_g(R)
    powers,coeff=trial()
    assert len(powers)==30
    a=grid(P)
    return m,G,j,powers,coeff,a
def run(tmp,P,R,start=0,step=1):
    m,G,J,L,C,K=tables(P,R)
    K=np.ascontiguousarray(K[start::step])
    print('P R100 start step',P,R,start,step,'labels',len(m),'phase rows',len(K),flush=True)
    target=Path(tmp)/'single.so'
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-fPIC','-shared',
        '-ffp-contract=off','-fno-fast-math',str(here/'single.cpp'),'-lopenblas','-o',str(target)],check=True)
    lib=ct.CDLL(str(target))
    arr=lambda d:np.ctypeslib.ndpointer(dtype=d,flags=['C_CONTIGUOUS','ALIGNED'])
    dd=arr(np.float64);ii=arr(np.int32)
    lib.validate.argtypes=[ct.c_int,ii,dd,dd,ii,dd,ct.c_int,ct.c_int,ii,dd]
    lib.validate.restype=ct.c_int
    stats=np.zeros(8)
    t=time.time()
    try:
        rv=lib.validate(len(m),m,G,J,L,C,P,len(K),K,stats)
        print('status',rv,'time %.3f'%(time.time()-t),'stats',list(map(float,stats)))
        assert rv==1
        # integer lower estimate in units 2^-24. Weight has factor 3.
        num=int(stats[0])
        assert num==stats[0] and abs(num)<2**53
        print('contribution numerator',num,'denominator',3*P**3*2**24,flush=True)
        print('contribution',num/(3*P**3*2**24))
    finally:
        import _ctypes
        _ctypes.dlclose(lib._handle)
if __name__=='__main__':
    p,r,start,step=map(int,sys.argv[1:])
    assert 0<=start<step
    with tempfile.TemporaryDirectory() as t:run(t,p,r,start,step)
