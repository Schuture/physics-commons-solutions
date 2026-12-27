"""Lower-degree alternative for the signs in known.py. All operations use integers."""
from paired import local_controls,abs_matrix
from positive import UNIT, SQ
from radial import mul,transpose,require
from functools import lru_cache

@lru_cache(180)
def mappol(m,a,b,n,f,d):
    """Enclose UNIT*f(x)*x^i in degree d controls for i < n, plus a radius."""
    M,R,T=local_controls(m,a,b,d)
    require(n+len(f)-2<=m,'size of polynomial')
    def kernel(A,F0):
        return [sum(x*y for x,y in zip(A[j:],F0)) for j in range(n)]
    C=[[t*UNIT//T for t in kernel(r,f)] for r in M]
    E=[1+(t*UNIT+T-1)//T for t in kernel(R,list(map(abs,f)))]
    return C,E

def linear(A,B,sgn=1):
    return [[u+sgn*v for u,v in zip(r,s)] for r,s in zip(A,B)]

def lowgrid(box,degs,U,fx,fy,d):
    """Outward bivariate controls for (A+B sqrt2)*fx*fy with scale UNIT^3."""
    x0,x1,y0,y1=box
    dx,dy=degs
    A,B=U
    X,rx=mappol(dx,x0,x1,len(A),tuple(fx),d)
    Y,ry=mappol(dy,y0,y1,len(A[0]),tuple(fy),d)
    C=[[a*UNIT+b*SQ for a,b in zip(r,s)] for r,s in zip(A,B)]
    E=abs_matrix(B)
    cx=mul(X,C)
    ex=mul(abs_matrix(X),E)
    w=mul([rx],linear(abs_matrix(C),E))[0]
    ex=[[u+v for u,v in zip(row,w)] for row in ex]
    c=mul(cx,transpose(Y))
    e=mul(ex,transpose(abs_matrix(Y)))
    w=mul([ry],transpose(linear(abs_matrix(cx),ex)))[0]
    return [(a-b-q,a+b+q) for r,s,q in zip(c,e,w) for a,b in zip(r,s)]

