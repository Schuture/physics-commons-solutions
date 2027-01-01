"""Exact finite consistency checks for the aberration exponent formulas.

The weights below are *negative logarithms* in common integer units.
This exercises the two optimizations in (A2) by dynamic programming
and direct enumeration, with no calls to the continuous formula.
"""
from fractions import Fraction as Q


def table(m,linear,extra):
    steps=[(1,0,linear),(0,1,linear)]+extra
    h={(0,0):0}
    for n in range(1,m+1):
        for i in range(n+1):
            j=n-i
            h[i,j]=min(h[i-a,j-b]+p for a,b,p in steps if i>=a and j>=b)
    return h


def balanced(m,h):
    out={}
    for p in range(m+1):
        q=m-p
        out[p,q]=max(min(h[i,j],h[p-i,q-j])
                     for i in range(p+1) for j in range(q+1))
    best=min(out.values())
    return best,{abs(p-q) for (p,q),v in out.items() if v==best}


def shape(g):
    return 1/(4-g) if g<=1 else g/(2+g)


def check():
    assert 2-2*shape(Q(1,2))==Q(10,7)
    for v,answer in [(0,Q(7,4)),(Q(1,2),Q(5,3)),(Q(3,2),Q(10,7))]:
        c=min(Q(1),Q(1,4)+v/2)
        assert 2-2*c*shape(1/(2*c))==answer
    # Fixed-defocus normalized costs at the two rational breakpoints.
    best,d=balanced(140,table(140,2,[(1,1,1)]))
    assert best==80 and 60 in d
    best_defocus=best
    assert 2-2*Q(best,2*140)==Q(10,7)
    best2,_=balanced(140,table(140,2,[(2,0,1),(0,2,1),(1,1,1)]))
    assert Q(7,4)-Q(2,140)<=2-2*Q(best2,2*140)<=Q(7,4)+Q(2,140)
    for m in (7,24,35,62,83):
        for b in range(17):
            best,_=balanced(m,table(m,8,[(1,1,b)]))
            exact=m*shape(Q(b,8))
            assert abs(Q(best,8)-exact)<=2
    # The general three cost rule (A10) allows independent like pairs.
    # Apart from one leftover degree it agrees with the discrete optimum.
    for gx,gy in [(1,10),(4,4),(6,2),(10,10),(3,8),(10,7)]:
        for gf in range(min(gx,gy)+1):
            h=table(40,5,[(1,1,gf),(2,0,gx),(0,2,gy)])
            for (i,j),v in h.items():
                cost2=2*gf*min(i,j)+max(i-j,0)*gx+max(j-i,0)*gy
                assert 0<=2*v-cost2<=10
            if gx==gy:
                best,_=balanced(40,h)
                assert abs(best-Q(40*gx,2)*shape(Q(2*gf,gx)))<=15
    print("quadratic phase checks passed (finite identities)")
    print("defocus, m=140, minimum split cost / m =",Q(best_defocus,2*140),
          "hard angular order includes",60)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    check()
