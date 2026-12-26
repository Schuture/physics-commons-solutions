"""Integer arithmetic for the chain identity. Floating point for the quartic order."""
import numpy as np
from collections import defaultdict
rng=np.random.default_rng(119)
L,T=8,6
def key(t):
    if len(set(t))<len(t):
        return 0,()
    return (-1)**sum(a>b for i,a in enumerate(t) for b in t[i+1:]),tuple(sorted(t))
def v(x,t): return (x%L,t%T)
def move(e,dx=1): return v(e[0]+dx,e[1])
def combine(pairs):
    d=defaultdict(int)
    for k,t in pairs:
        a,s=key(t)
        d[s]+=a*k
    return {s:x for s,x in d.items() if x!=0}
def bd(C): return combine((k*(-1)**i,t[:i]+t[i+1:]) for t,k in C.items() for i in range(len(t)))
def prism(C):
    return combine((k*(-1)**i,t[:i+1]+tuple(map(move,t[i:]))) for t,k in C.items() for i in range(len(t)))
def shift(C): return combine((k,tuple(map(move,t))) for t,k in C.items())
def sign(C,y): return {s:x*y for s,x in C.items()}
def plus(C,D): return combine((k,t) for t,k in list(C.items())+list(D.items()))
def eval3(C,q):
    return sum(k*np.linalg.det(np.array([q[x] for x in t])) for t,k in C.items())
def normed(q): return q/np.linalg.norm(q,axis=-1,keepdims=True)
def test():
    faces=lambda x,t:(v(x,t),v(x+1,t),v(x,t+1),v(x+1,t+1))
    A=combine(((-1)**x,faces(x,t)) for x in range(L) for t in range(T))
    E=combine(((-1)**x,faces(x,t)[:3]) for x in range(L) for t in range(T))
    C=bd(A)
    for chain in (C,E,plus(C,E)):
        assert shift(chain)==sign(chain,-1)
        assert plus(bd(prism(chain)),prism(bd(chain)))==sign(chain,-2)
        print("triangle count",len(chain),"boundary edges",len(bd(chain)),"prism cells",len(prism(chain)))
    assert not bd(C)
    q=rng.normal(size=(L,T,3))
    assert abs(eval3(C,q)+.5*eval3(bd(prism(C)),q))<1e-12
    print("tilt, |closed|/tilt^4, |nonclosed|/tilt^2")
    for a in 2.**np.arange(-2,-11,-1):
        p=normed([0,0,1]+a*q)
        c=abs(eval3(C,p))/a**4
        u=abs(eval3(E,p))/a**2
        print(f"{a:.10f} {c:.8f} {u:.8f}")
        assert 0<c<1.e4 and 0<u<1.e4
if __name__=="__main__": test()
