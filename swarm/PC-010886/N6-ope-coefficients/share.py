"""Reuse already checked block polynomials at a higher derivative order."""
from focus import zcontrols
from radial import indices,require
from paired import tables,table,reduced_check
from positive import Reject
from joint import odd_screen
from functools import lru_cache

def padded(L,L2,legs):
    n=len(indices(L))
    m=len(indices(L2))
    require(indices(L2)[:n]==indices(L),'incompatible jet order')
    def expand(row):
        require(len(row)==2*n,'mixed jet count')
        return row[:n]+[0]*(m-n)+row[n:]+[0]*(m-n)
    return tuple([expand(r) for r in W] for W in legs)

def use(L,ell,a,H,box,q,stats):
    if ell==0:
        return False
    x0,x1,y0,y1=box
    # Reuse the higher-order Taylor series if available. Its radial cut
    # can also be higher. Only the lower bound on the omitted energies matters.
    for R,k,e in tables:
        if e!=ell or R<=L or a+k+1<H:
            continue
        fac,_=table(R,k,e)
        require(all(2*a+c>0 or (ell>0 and a==ell+1 and 2*a+c==0) for c in fac),
                'unphysical mixed pole')
        for d,f in (((4,3),(8,8)) if L<29 or ell<12 else ((6,5),(9,8))):
            try:
                zx=zcontrols(R,k,ell,(y0-x1)**2,(y1-x0)**2,f)
                stats[3]+=reduced_check(R,k,ell,a,H,padded(L,R,q(d)),zx,odd_screen(box,d,f))
                return True
            except Reject:
                pass
    return False
