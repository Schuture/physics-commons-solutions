"""Sufficient positivity tests on a parameter box times a half-line."""
from functools import lru_cache
from math import comb
from flint import arb as A, arb_mat as Mat, fmpq as Q
from tiles import affine,convert
from radial import require


class NotPositive(Exception):
    pass


@lru_cache(None)
def split(n):
    """Half-line subdivision for power coefficients.
    On homogenizing, substitute x=t/2, y=1+t/2, and x=t+1/2, y=1/2.
    """
    left=Mat([[Q(comb(n-j,i-j),2**i) if i>=j else Q(0)
               for j in range(n+1)] for i in range(n+1)])
    right=Mat([[Q(comb(j,i),2**(n-i)) if j>=i else Q(0)
                for j in range(n+1)] for i in range(n+1)])
    return left,right


@lru_cache(None)
def halves(n):
    """Half-interval restriction matrices on ordinary Bernstein controls."""
    a=Mat([[Q(comb(i,j),2**i) if j<=i else Q(0)
            for j in range(n+1)] for i in range(n+1)])
    b=Mat([[Q(comb(n-i,j-i),2**(n-i)) if j>=i else Q(0)
            for j in range(n+1)] for i in range(n+1)])
    return a,b


def ok(values):
    if len(values)==1:
        return values[0]>0
    x,y,z=values
    return x>0 and z>0 and 4*x*z>y*y


def failures(data):
    """Indices of failed rows."""
    n=data[0].ncols()
    require(len(data) in [1,3] and n and data[0].nrows()
            and all(m.ncols()==n and m.nrows()==data[0].nrows() for m in data), 'shape')
    if len(data)==1:
        return {i//n for i,x in enumerate(data[0].entries()) if not x>0}
    a,b,c=(w.entries() for w in data)
    return {i//n for i,(x,y,z) in enumerate(zip(a,b,c))
              if not (x>0 and z>0 and 4*x*z>y*y)}


def split_external(data,t,depth=0):
    """data: one parameter rectangle of tensor Bernstein coefficients."""
    if not failures(data):
        return True
    if depth>=12:
        return False
    for i in [0,t]:
        for j in [0,t]:
            if not ok([m[i,j] for m in data]):
                return False
    for h in halves(t):
        child=[m*h.transpose() if depth%2 else h*m for m in data]
        if not split_external(child,t,depth+1):
            return False
    return True


def external_row(data,t,i):
    full=[Mat(t+1,t+1,(Mat([[m[i,j] for j in range(m.ncols())]])*convert(t)).entries())
          for m in data]
    return split_external(full,t)


class Positive:
    def __init__(self,t):
        self.t=t
        self.groups=0
        self.splits=0
        self.full=0
        self.maxdepth=0

    def check(self,data,label,poly=True):
        """Independent rows if poly=False, ascending powers on [0,inf) otherwise."""
        self.groups+=1
        self.visit(data,label,poly,0,0)

    def visit(self,data,label,poly,depth,node):
        t=self.t
        self.maxdepth=max(self.maxdepth,depth)
        n=data[0].nrows()-1
        bad=failures([m*affine(t) for m in data])
        if not bad:
            return
        force=not poly or depth>=26 or n==0
        if force or depth>=3 or 0 in bad or n in bad:
            for i in sorted(bad):
                if not force and i!=0 and i!=n and depth<3:
                    continue
                self.full+=1
                if external_row(data,t,i):
                    bad.remove(i)
                elif force or i==0 or i==n:
                    raise NotPositive((label,'z-depth',depth,'node',node,'row',i,n))
                else:
                    break
            if not bad:
                return
        require(poly and depth<26 and n>0,'subdivision failure')
        self.splits+=1
        for k,h in enumerate(split(n)):
            self.visit([h*m for m in data],label,poly,depth+1,node*2+k)
