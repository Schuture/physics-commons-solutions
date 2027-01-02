"""High-precision diagnostics by direct diagonalization, with all doublons.
No numbers from this program are needed for a proof.
"""
from functools import lru_cache
import sys
import mpmath as m
import sympy as s
from fermion import cycle, sector
m.mp.dps=42


def dense(A):
    R=m.matrix(*A.shape)
    for (i,j),x in A.todok().items():
        R[i,j]=int(x.p)/m.mpf(int(x.q))
    return R


@lru_cache(maxsize=20)
def ringdata(p,q,last):
    T,D,Z=cycle(p,q,s.Rational(last))
    return dense(T),dense(D),[dense(z) for z in Z]


def levels(x,last):
    def diag(p,d):
        T,D,_=ringdata(p,d,last)
        return list(m.eigsy(T/x+D,eigvals_only=True))
    q,s=diag(3,0),diag(2,1)
    for y in q:
        j=min(range(len(s)),key=lambda i:abs(s[i]-y))
        assert abs(y-s.pop(j))<m.mpf('1e-35')
    return q[0],s[0],s[1]


def ring():
    print("r   closing    Q-min     D     d1-Q      d2-Q")
    for x,c in [(12,1),(24,1),(24,0),(28,'.5'),(30,'.5')]:
        q,a,b=levels(x,c)
        e=min(q,a)
        T,D,_=ringdata(2,2,c)
        n=m.eigsy(T/x+D,eigvals_only=True)[0]
        T,D,_=ringdata(3,2,c)
        ep=m.eigsy(T/x+D,eigvals_only=True)[0]
        assert abs(ep-1-e)<m.mpf('1e-35')
        print(x,c,m.nstr([q-e,e-n+m.mpf('.5'),a-q,b-q],12))
    r=m.findroot(lambda x: levels(x,'.5')[1]-levels(x,'.5')[0],(28,30))
    T,D,Z=ringdata(2,1,'.5')
    E,V=m.eigsy(T/r+D)
    tq,dq,zq=ringdata(3,0,'.5')
    Q,W=m.eigsy(tq/r+dq)
    print('crossing, spread, upper doublet, gap',m.nstr(
        [r,E[1]-E[0],E[2]-E[0],min(E[3],Q[1])-E[2]],16))
    for i in range(4):
        z=list(m.eigsy(V[:,:3].T*Z[i]*V[:,:3],eigvals_only=True))
        z.append((W[:,0].T*zq[i]*W[:,0])[0])
        z=sorted(map(abs,z))
        print(i,'positive absolute values',m.nstr(z,12),'half range',m.nstr((z[-1]-z[0])/2,10))


@lru_cache(maxsize=2)
def cellparts(p):
    bonds=[(0,1),(1,2),(2,3),(3,0)]
    a,d,_=sector(6,[(0,4,1),(3,5,s.Rational(1,2))],p,5-p)
    b,_,_=sector(6,[(u,v,1) for u,v in bonds],p,5-p)
    return dense(a),dense(b),dense(d)


def finite(y):
    y=m.mpf(y)
    E=[]
    for p in (4,3):
        A,B,D=cellparts(p)
        E.append(list(m.eigsy(D/y**10+A+y**3*B,eigvals_only=True)))
    q=E[0][0]
    f=E[1][:4]
    k=min(range(3),key=lambda j:abs(f[j]-q))
    assert abs(f.pop(k)-q)<m.mpf('1e-27')
    j=4*y**12/3
    print(y,m.nstr([(f[1]-q)/j,(f[0]-q)/j,(f[2]-q)/y**10],12),flush=True)


if __name__=="__main__":
    if len(sys.argv)==1 or 'ring' in sys.argv[1:]:
        ring()
    for x in (sys.argv[1:] or ['.36','.30','.25','.20','.17','.14']):
        if x!='ring':
            finite(x)
