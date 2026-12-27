"""Test the centered reflection estimate with exact finite Ising weights."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import prod
from functools import lru_cache

# A bilayer square and a bilayer five-site graph, paired by a bond mirror.
# The lower layer has indices 0..m-1. Use rational tanh couplings.
def test(m,edges):
    v=range(2*m)
    bonds=edges+[(x+m,y+m,w) for x,y,w in edges]+[(x,x+m,1+(2*x+1)%6) for x in range(m)]
    # Drop (positive) normalization and use (11 + w s_i s_j) for each edge.
    rows=[(s,prod(11+w*s[x]*s[y] for x,y,w in bonds)) for s in product((1,-1),repeat=2*m)]
    Z=sum(w for _,w in rows)
    @lru_cache(None)
    def avg(L):
        return F(sum(w*prod(s[i] for i in L) for s,w in rows),Z)
    def A(*args):
        return avg(tuple(i for i in v if args.count(i)%2))
    def C(u,v):
        return A(*u,*v)-A(*u)*A(*v)
    def D(u,v,l):
        return C((*u,*v),l)-A(*u)*C(v,l)-A(*v)*C(u,l)
    def four(u,v):
        x,y=u
        z,w=v
        return A(x,z)*A(y,w)+A(x,w)*A(y,z)
    def upper(u,v,l):
        x,y=u
        z,w=v
        return sum(four(ab,l)*A(*cd) for ab,cd in (
                ((x,z),(y,w)),((x,w),(y,z)),((y,z),(x,w)),((y,w),(x,z))))
    checks=0
    ratio=F()
    for l,j,k in permutations(range(m),3):
        u=(j,k)
        t=(j+m,k+m)
        ell=(l,l+m)
        norm=A(*u,*t,*ell)-2*A(*u)*A(*t,*ell)+A(*ell)*A(*u)**2
        assert norm==C(u,t)*A(*ell)+D(u,t,ell)
        bound=A(*ell)*four(u,t)+upper(u,t,ell)
        assert 0<=norm<=bound and D(u,t,ell)<=upper(u,t,ell)
        ratio=max(ratio,norm/bound)
        # Signed first test across the mirror. Subtract correlations in the other.
        for f in [(-4,3,2,-1,0)[:m],(1,0,0,0,0)[:m],(-3,-1,1,2,1)[:m]]:
            a=sum(f[i]*f[o]*A(i,o+m) for i,o in product(range(m),repeat=2))
            b=sum(f[i]*(A(i+m,l,j,k)-A(i+m,l)*A(j,k)) for i in range(m))
            assert b*b<=a*norm
            checks+=1
    print('bilayer',m,'configurations',len(rows),'exact tests',checks,'max norm/bound',ratio)
if __name__=='__main__':
    test(4,[(0,1,3),(0,2,7),(1,3,6),(2,3,5)])
    test(5,[(0,1,1),(0,4,7),(1,2,5),(2,3,6),(3,4,4),(1,4,2),(0,2,6)])
    print('PASS')
