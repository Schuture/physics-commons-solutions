"""Exact checks of mirror hitting and of the hierarchical counterexample."""
from itertools import combinations, product
from fractions import Fraction as Q
from math import prod
from functools import cache
def submasks(U):
    u=U
    while True:
        yield u
        if not u:break
        u=(u-1)&U
def brute(n,edges,x,y,P,V=None):
    # Direct spin enumeration for the partition function, using fair reference
    # and dividing out the hyperbolic cosines. Each input is tanh K.
    if V is None:V=(1<<n)-1
    X,Y=1<<x,1<<y
    assert (V&X and V&Y)
    E=[(1<<a,1<<b,c) for a,b,c in edges]
    @cache
    def vals(U):
        use=[(a|b,c) for a,b,c in E if a&U and b&U]
        scale=prod(1-c*c for e,c in use)
        d=m=Q(0)
        for s in submasks(U):
            w=prod(1+c if e&s in (0,e) else 1-c for e,c in use)
            d+=w
            if X&U and Y&U:
                m+=w if bool(X&s)==bool(Y&s) else -w
        return (d/2**U.bit_count())**2/scale,m/d
    @cache
    def connected(U):
        return vals(U)[0]-sum(connected(A)*vals(U^A)[0] for A in submasks(U)
                               if A&X and A!=U)
    # Only count possible components on the x side, enumerated by induced
    # graph subtraction in two vacua. This uses no parallel-branch formula.
    Z,g=vals(V)
    left=X
    while True:
        w=left
        for a,b,c in E:
            if a&V and b&V and c and left&(a|b):w|=(a|b)&~P
        if w==left:break
        left=w
    miss=sum(connected(U)*vals(V^U)[0] for U in submasks(left) if X&U)
    assert 0<=miss<=Z
    return g,1-miss/Z
def series(u,v):return u*v
def par(u,v):return (u+v)/(1+u*v)
def parallel(x,y):
    a,b=x;c,d=y
    return par(a,c),1-(1-b)*(1-d)/(1+a*c)**2
def extend(x,t):
    return tuple(v*t*t for v in x)
def recurrence(t,h,n):
    a=t**(2*h+3)
    b=t*par(t**2,t**(2*h+2))
    s,r=a*b,a*a
    lam=t**6
    p=extend((s,r),t**3);p0=(Q(0),Q(0))
    for _ in range(n):
        x,y=p;u,v=p0
        p=extend(parallel(p,(s,r)),t**3)
        p0=extend(parallel(p0,(s,r)),t**3)
        g,q=p;g0,q0=p0
        assert g>g0 and q>q0
        assert (g-g0)==lam*(1-s*s)*(x-u)/((1+s*x)*(1+s*u))
        ratio=(q-q0)/(g-g0)
        mult=(1-r)*(1+s*u)/((1-s*s)*(1+s*x))
        add=(1-r)*(1-v)*s*(2+s*(x+u))/((1-s*s)*(1+s*x)*(1+s*u))
        assert ratio==mult*(y-v)/(x-u)+add
        assert x<=s/(1-lam) and y<= (r+2*s*s/(1-lam))/(1-lam)
        assert mult>=1-r-s*s/(1-lam)
        if r<=Q(1,2) and v<=Q(1,2):assert add>=s/8
    return (s,r),p,p0
def simple(t):
    # A degree-two series node and a direct shortcut in parallel.
    q=par(t,t*t)
    for V,expected in [(7,q),(5,t)]:
        assert brute(3,[(0,1,t),(1,2,t),(0,2,t)],0,2,4,V)==(expected,expected**2)
    # Entire long branch of height one with and without the short detour
    # and last unit edge to the plane.
    e=[(0,1,t),(1,2,t),(0,3,t),(3,4,t),(4,5,t),(5,2,t),(2,6,t)]
    for V,expected in [(127,t*par(t*t,t**4)),(125,t**5)]:
        assert brute(7,e,0,6,1<<6,V)==(expected,expected**2)
    # Two stages with different strengths on the two sides. Nodes 0 and
    # 3 are old terminals, 1 and 4 are new ones. 2 and 5 lie on the mirror.
    for h in [1,2,3]:
        for sgn in [0,1]:
            a=t**(2*h+3)
            b=t*par(t**2,t**(2*h+2))
            e=[(1,0,t**3),(4,3,t**3),(1,5,a),(4,5,b)]
            if sgn:e+=[(0,2,a),(3,2,b)]
            x=extend((a*b,a*a),t**3) if sgn else (0,0)
            assert brute(6,e,1,4,(1<<2)|(1<<5))==parallel(x,(a*b,a*a))
def binary():
    # Additional symmetric examples with two copies in parallel
    for g in [Q(1,8),Q(1,16),Q(1,32)]:
        q=g
        for _ in range(60):
            r=q/g
            f=parallel((g,q),(g,q))
            a=(1+g*g)/2
            q=f[1]*a
            assert f[0]*a==g
            assert q/g-r==g*(2-r*r-2*g*r+g*g)/(2*(1+g*g))
            # keep this test small by downward rounding this iterate only
            q=Q(10**12*q//1,10**12)
            assert q>=g and (q/g)**2<2
        print('binary g',g,'last ratio floor in millionths',10**6*(q/g)//1)
if __name__=='__main__':
    for t in [Q(1,4),Q(1,2),Q(2,3)]:
        simple(t)
        print('series, path, shortcut, asymmetric plane',t,'passed')
        for h in [1,2]:
            for n in [1,2,4,16,64]:
                (s,r),p,c=recurrence(t,h,n)
                print('t',t,'height',h,'n',n,'ratio x 10^6 floor',
                      (10**6*(p[1]-c[1]))//(p[0]-c[0]))
    binary()
    print('exact tests passed')
