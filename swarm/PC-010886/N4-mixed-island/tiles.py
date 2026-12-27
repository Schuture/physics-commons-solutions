"""Outward rounded polynomial maps on boxes in (s,e).
The constant coefficient may include an interval remainder depending on
the evaluation point. All later computations are inclusions pointwise.
"""
from functools import lru_cache
from math import comb, factorial
from flint import arb as A, arb_mat as Mat, fmpq as Q, fmpq_poly as P
from radial import require


def sym(b):
    """A symmetric error ball, including any uncertainty of the bound."""
    err=A(0,abs(b))
    require(err.contains(b) and err.contains(-b),'symmetric enclosure')
    return err


def powers(x,m):
    v=[A(1)]
    for _ in range(m):
        v.append(v[-1]*x)
    return v


@lru_cache(None)
def idx(t):
    return [(i,k-i) for k in range(t+1) for i in range(k+1)]


def slot(i,j):
    return (i+j)*(i+j+1)//2+i


def univariate(m, order, center, width):
    """Maps u^i to (center+width*x)^i on |x|<=1."""
    c=powers(A(center),m)
    r=powers(A(width),m)
    out=[]
    for n in range(m+1):
        v=[c[n-i]*comb(n,i)*r[i] if i<=n else A(0) for i in range(order+1)]
        if n>order:
            v[0]+=sym(sum(abs(c[n-i]*comb(n,i)*r[i]) for i in range(order+1,n+1)))
        out.append(v)
    return Mat(out)


@lru_cache(None)
def bernstein_matrix(t):
    """Coefficients of (2u-1)^k in the degree-t Bernstein basis."""
    v=P([-1,2])
    ret=[]
    for k in range(t+1):
        f=v**k
        ret.append([sum((f[j]*Q(comb(i,j),comb(t,j)) for j in range(k+1)), Q(0))
                    for i in range(t+1)])
    return ret


@lru_cache(None)
def convert(t):
    """From two-variable total degree t to tensor degree (t,t)."""
    tr=bernstein_matrix(t)
    return Mat([[a*b for a in tr[i] for b in tr[j]] for i,j in idx(t)])


@lru_cache(None)
def affine(t):
    """Enclose degree >=2 terms on [-1,1]^2, affine part at corners."""
    return Mat([[A(u**i*v**j) if i+j<=1 else A(0,1)
                 for u in [-1,1] for v in [-1,1]] for i,j in idx(t)])


@lru_cache(None)
def product_map(t):
    return [(i,j,slot(a+c,b+d) if a+b+c+d<=t else -1)
            for i,(a,b) in enumerate(idx(t)) for j,(c,d) in enumerate(idx(t))]


class Box:
    def __init__(self,s1,s2,e1,e2,t):
        require(s1<=s2 and e1<=e2, 'box')
        self.t=t
        self.sc=Q(s1+s2,2) if isinstance(s1,int) and isinstance(s2,int) else (s1+s2)*Q(1,2)
        self.sw=(s2-s1)*Q(1,2)
        self.ec=(e1+e2)*Q(1,2)
        self.ew=(e2-e1)*Q(1,2)
        self.dc=self.ec-self.sc
        self.hc=(self.ec+self.sc)*Q(1,2)
        self.length=len(idx(t))
        self.memo={}

    def axes(self,deg,axis):
        # Columns of the external-power evaluation matrix are the Taylor monomials
        key=(deg,axis)
        if key in self.memo:
            return self.memo[key]
        if axis=='h':
            result=self.mixed(deg,0)
        else:
            require(axis in ('s','e'),'axis')
            c,r=(self.sc,self.sw) if axis=='s' else (self.ec,self.ew)
            out=Mat(deg+1,self.length)
            tr=univariate(deg,self.t,c,r)
            for i in range(deg+1):
                for k in range(self.t+1):
                    out[i,slot(k,0) if axis=='s' else slot(0,k)]=tr[i,k]
            result=out
        self.memo[key]=result
        return result

    def mixed(self,L,N):
        """Transform q^j h^i in this order, q=(e-s)^2, h=(e+s)/2."""
        key=('mixed',L,N)
        if key in self.memo:
            return self.memo[key]
        t=self.t
        # First expand in delta h and delta d (d=e-s).
        u=self.sw+self.ew
        widths=powers(A(u/2),t),powers(A(u),t)
        wc=[widths[0][r]*widths[1][l] for r,l in idx(t)]
        h=powers(A(self.hc),L)
        d=powers(A(self.dc),2*N)
        habs=powers(A(abs(self.hc)+u/2),L)
        dabs=powers(A(abs(self.dc)+u),2*N)
        exp=[]
        for j in range(0,2*N+1,2):
            for i in range(L+1):
                v=[h[i-r]*d[j-l]*(comb(i,r)*comb(j,l)) if r<=i and l<=j else A(0)
                   for r,l in idx(t)]
                if i+j>t:
                    # Total absolute binomial mass of discarded terms
                    rest=habs[i]*dabs[j]-sum(abs(x)*y for x,y in zip(v,wc))
                    v[0]+=sym(rest)
                exp.append(v)
        # Then delta h = (sw*x+ew*y)/2, delta d = ew*y-sw*x.
        # Homogeneous expansion at y=1 determines all coefficients.
        p=P([self.ew/2,self.sw/2])
        z=P([self.ew,-self.sw])
        sub=Mat(self.length,self.length)
        for i,(r,l) in enumerate(idx(t)):
            poly=(p**r)*(z**l)
            for a in range(r+l+1):
                sub[i,slot(a,r+l-a)]=poly[a]
        out=Mat(exp)*sub
        self.memo[key]=out
        return out

    def factored(self,L,N):
        """Two smaller maps for h^k followed by q^j. Write h=hc+wU/2,
        d=dc+wV, with U,V linear forms on the external rectangle and
        |U|,|V|<=1. The first map changes h^k to powers of U. The
        second changes (q^j U^i) to the external Taylor basis.
        """
        t=self.t
        w=self.sw+self.ew
        hmap=univariate(L,t,self.hc,w/2)
        dmap=univariate(2*N,t,self.dc,w)
        # U and V as homogeneous linear forms evaluated at Y=1.
        U=P([self.ew,self.sw])/w if w else P()
        V=P([self.ew,-self.sw])/w if w else P()
        sub=Mat(self.length,self.length)
        for i,(a,b) in enumerate(idx(t)):
            f=(V**a)*(U**b)
            for k in range(a+b+1):
                sub[i,slot(k,a+b-k)]=f[k]
        change=Mat((N+1)*(t+1),self.length)
        for j in range(N+1):
            for i in range(t+1):
                row=j*(t+1)+i
                rem=A(0)
                for a in range(t+1):
                    if a+i<=t:
                        change[row,slot(a,i)]=dmap[2*j,a]
                    else:
                        rem+=abs(dmap[2*j,a])
                change[row,0]+=sym(rem)
        return hmap,change*sub

    def mul(self,a,b):
        require(len(a)==len(b)==self.length,'product shape')
        c=[A(0) for _ in range(self.length)]
        err=A(0)
        for i,j,k in product_map(self.t):
            if k>=0:
                c[k]+=a[i]*b[j]
            else:
                err+=abs(a[i]*b[j])
        c[0]+=sym(err)
        return c

    def substitute(self,rows,axis):
        """Substitute z=Delta-1/2 with Delta=s or e, in a z polynomial
        whose coefficients are already Taylor models in (s,e)."""
        require(axis in ('s','e'),'axis')
        c,r=(self.sc,self.sw) if axis=='s' else (self.ec,self.ew)
        tr=univariate(rows.nrows()-1,self.t,c-Q(1,2),r)
        data=(tr.transpose()*rows).tolist()
        out=[A(0) for _ in range(self.length)]
        err=A(0)
        for k,row in enumerate(data):
            for (i,j),v in zip(idx(self.t),row):
                if i+j+k>self.t:
                    err+=abs(v)
                else:
                    out[slot(i+k,j) if axis=='s' else slot(i,j+k)]+=v
        out[0]+=sym(err)
        return out

    def den(self,pol,axis):
        c,r=(self.sc,self.sw) if axis=='s' else (self.ec,self.ew)
        tr=univariate(pol.degree(),self.t,c-Q(1,2),r)
        values=(Mat([pol.coeffs()])*tr).entries()
        out=[A(0) for _ in range(self.length)]
        for i,v in enumerate(values):
            out[slot(i,0) if axis=='s' else slot(0,i)]=v
        return out

    def exponent(self,base,a,b):
        """base**(a*s + b*e)."""
        k=base.log()
        c=((a*self.sc+b*self.ec)*k).exp()
        x=a*self.sw*k
        y=b*self.ew*k
        z=abs(x)+abs(y)
        out=[c*x**i*y**j/(factorial(i)*factorial(j)) for i,j in idx(self.t)]
        out[0]+=sym(c*z.exp()*z**(self.t+1)/factorial(self.t+1))
        return out
