"""Exact integer sign test for the independent proof."""
from functools import lru_cache
from math import comb,lcm
from dyadic import Matrix,indices
from equations import ensure


@lru_cache(None)
def basis_change(t):
    # X=u-v, u+v=1, u,v>=0. Homogenize X^i to degree t,
    # divide by binomial coefficients and clear one common denominator.
    w=lcm(*(comb(t,i) for i in range(t+1)))
    values=[]
    for i in range(t+1):
        values.append([sum((-1)**(i-j)*comb(i,j)*comb(t-i,k-j)
                           for j in range(i+1) if k>=j)*w//comb(t,k)
                       for k in range(t+1)])
    ret=[[a*b for a in values[i] for b in values[j]]+[0] for i,j in indices(t)]
    return Matrix(ret+[[0]*((t+1)**2)+[w*w]])


def tensor(series):
    t=series[0].t
    ensure(all(z.t==t for z in series))
    return Matrix([x.c+[x.r] for x in series])*basis_change(t)


@lru_cache(None)
def charts(n):
    # Splitting P(x,y) at x=y, with x,y homogeneous half-line coordinates.
    # 2^n P(t/2,1+t/2) and 2^n P(t+1/2,1/2).
    V=[[comb(n-j,n-i)<<(n-i) for j in range(n+1)] for i in range(n+1)]
    return Matrix(V),Matrix([row[::-1] for row in V[::-1]])


@lru_cache(None)
def halves(t):
    # de Casteljau on [0,1/2] or [1/2,1], scaled by 2^t.
    U=[[comb(i,j)<<(t-i) for j in range(t+1)] for i in range(t+1)]
    return Matrix(U),Matrix([row[::-1] for row in U[::-1]])


def acceptable(rows):
    """Rows have one error radius as their last entry."""
    if len(rows)==1:
        a=rows[0]
        return min(a[:-1])>a[-1]
    a,b,c=rows
    v,w,u=a[-1],b[-1],c[-1]
    if min(a[:-1])<=v or min(c[:-1])<=u:return False
    for i in range(len(a)-1):
        if 4*(a[i]-v)*(c[i]-u)<=(abs(b[i])+w)**2:return False
    return True


def local(rows,t,depth=0):
    if acceptable(rows):return True
    if depth>=14:return False
    for i in (0,t,t*(t+1),t*(t+2)):
        if not acceptable([[a[i],a[-1]] for a in rows]):return False
    controls=[Matrix(t+1,t+1,a[:-1]) for a in rows]
    for H in halves(t):
        data=[H*U if depth%2==0 else U*H.transpose() for U in controls]
        child=[U.entries()+[a[-1]<<t] for a,U in zip(rows,data)]
        if not local(child,t,depth+1):return False
    return True


class Check:
    def __init__(self,t):
        self.t=t
        self.count=0
        self.splits=0
        self.deepest=0

    def sign(self,vectors,what,slab=False,change=None):
        self.count+=1
        mats=[tensor(v) for v in vectors]
        if change is not None:
            ensure(min(change.entries())>=0)
            mats=[change*A for A in mats]
        self.part(mats,what,slab,0)

    def part(self,mats,what,slab,depth):
        self.deepest=max(self.deepest,depth)
        n=mats[0].nrows()-1
        ensure(len(mats) in (1,3) and n>=0)
        ensure(all(X.nrows()==n+1 and X.ncols()==(self.t+1)**2+1 for X in mats))
        force=slab or depth>=28
        tables=[x.tolist() for x in mats]
        for i,rows in enumerate(zip(*tables)):
            ensure(all(a[-1]>=0 for a in rows),'negative radius')
            if acceptable(rows):continue
            if force or i==0 or i==n or depth>=4:
                if local(rows,self.t):continue
                if force or i==0 or i==n:
                    raise ArithmeticError(('sign failure',what,depth,i,n))
            break
        else:return
        self.splits+=1
        for H in charts(n):
            self.part([H*A for A in mats],what,slab,depth+1)
