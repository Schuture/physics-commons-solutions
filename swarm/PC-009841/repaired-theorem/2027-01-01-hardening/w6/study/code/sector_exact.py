"""Integer amplitudes and finite rational TV checks, then illustrative local limits."""
from fractions import Fraction as F
from math import factorial,prod
from functools import lru_cache
from itertools import product
from collections import defaultdict
import json
from pathlib import Path
import mpmath as mp

DATA = Path(__file__).resolve().parent / 'data'
zero = (0,0)
one = (1,0)
def plus(t,z):
    return t[0]+z[0],t[1]+z[1]
def mul(t,z):
    return t[0]*z[0]-t[1]*z[1],t[0]*z[1]+t[1]*z[0]
def scale(x,t):
    return x*t[0],x*t[1]
def conj(t):
    return t[0],-t[1]
def norm(t):
    return t[0]**2+t[1]**2
def dot(a,b):
    v = zero
    for t,z in zip(a,b):
        v = plus(v,mul(t,z))
    return v

def integer_unitary(m):
    u = [[(int(i==j),0) for j in range(m)] for i in range(m)]
    den = 1
    for step in range(2):
        for i in range(m-1):
            j = (i+1)%m
            x,y = u[i],u[j]
            u = [[scale(5,z) for z in row] for row in u]
            u[i] = [plus(scale(3,s),scale(4,t)) for s,t in zip(x,y)]
            u[j] = [plus(scale(-4,s),scale(3,t)) for s,t in zip(x,y)]
            den *= 5
        phases = [(5,12),(12,-5),(-13,0),(0,13),(12,5)]
        u = [[mul(phases[(i+step)%5],z) for z in row] for i,row in enumerate(u)]
        den *= 13
    for i,j in product(range(m),repeat=2):
        assert dot(u[i],[conj(z) for z in u[j]]) == ((i==j)*den**2,0)
    return u,den

def comps(n,m):
    if m==1:
        yield (n,)
    else:
        for a in range(n+1):
            for tail in comps(n-a,m-1):
                yield (a,)+tail

def update(poly,c):
    # Multiply by the quadratic in the pair exponential. Keep all i,j orders.
    m = len(c)
    q = defaultdict(lambda:zero)
    for x,v in poly.items():
        for i,j in product(range(m),repeat=2):
            y = list(x)
            y[i] += 1; y[j] += 1
            y = tuple(y)
            q[y] = plus(q[y],mul(v,c[i][j]))
    return q

def recurrence(c,a):
    # From partial_i F = (B z)_i F. Returns factorial times coefficient,
    # scaled by (b den^2)^N when tanh r=a/b, B=(a/b)*c/den^2.
    @lru_cache(None)
    def calc(x):
        if not any(x):
            return one
        i = next(i for i,n in enumerate(x) if n)
        y = list(x)
        y[i] -= 1
        val = zero
        for j,w in enumerate(y):
            if not w:
                continue
            y[j] -= 1
            val = plus(val,scale(w,mul(c[i][j],calc(tuple(y)))))
            y[j] += 1
        return scale(a,val)
    return calc

def masks_of(dist):
    h = defaultdict(F)
    for x,w in dist.items():
        h[sum(1<<i for i,n in enumerate(x) if n)] += w
    return dict(h)

def dist_tv(x,y):
    return sum(abs(a-b) for a,b in zip(x,y))/2

def check_tv(P,Q,size,cap):
    p,q = sum(P[:size]), sum(Q[:size])
    assert p>0 and sum(P)==sum(Q)==1 and min(P+Q)>=0
    f = [F(1)]+[F(0)]*(size-1)
    a = [x/p for x in P[:size]]
    b = [x/q for x in Q[:size]] if q else f
    delta = dist_tv(P,Q)
    prefix = dist_tv(P[:size],Q[:size])+abs(p-q)/2
    left = dist_tv(a,b)*max(p,q)
    assert left<=prefix<=delta
    unaccepted = (1-q)**cap
    actual = [(1-unaccepted)*t+unaccepted*v for t,v in zip(b,f)]
    fail = (1-p)**cap
    assert dist_tv(a,actual) <= fail+(1-fail)*delta/p
    mean = (1-unaccepted)/q if q else cap
    assert mean<= (1-fail)*(1+delta*cap)/p
    return left==delta and delta>0

def example():
    # One squeezer with amplitudes 3/5, 4/5 into two modes at n=2.
    col = [(3,0),(4,0)]
    c = [[mul(a,b) for b in col] for a in col]
    sectors = []
    for a,b,d in ((3,5,4),(4,5,3),(12,13,5)):
        calc = recurrence(c,a)
        p = {x:F(d*norm(calc(x)),b*(25*b)**2*prod(map(factorial,x)))
             for x in comps(2,2)}
        mass = sum(p.values())
        sectors.append(mass)
        by_mask = masks_of(p)
        P = [by_mask[i] for i in (1,3,2)] + [1-mass]
        assert [v/mass for v in P[:3]]==[F(i,625) for i in (81,288,256)]
        Q = [F(0),P[1],P[2]+P[0],1-mass]
        assert check_tv(P,Q,3,5)
        assert dist_tv(P,Q)==mass*F(81,625)
    assert sectors==[F(18,125),F(24,125),F(360,2197)]
    print('m=2 k=1 n=2 example | event masses',*sectors,
          '| normalized weights 81,288,256 over 625 | equality TV 81/625')

def exact():
    rows = []
    tested = 0
    settings = [(3,5,4),(4,5,3),(12,13,5)]
    for m in range(1,6):
        u,den = integer_unitary(m)
        for k in range(1,m+1):
            pair = [[dot(s[:k],t[:k]) for t in u] for s in u]
            poly = {(0,)*m:one}
            calc = [recurrence(pair,a) for a,b,d in settings]
            for N in range(6):
                if N:
                    poly = update(poly,pair)
                bases = F(prod(k+2*i for i in range(N)),2**N*factorial(N))
                occ = list(comps(2*N,m))
                factors = {x:prod(map(factorial,x)) for x in occ}
                alpha = {x:F(norm(poly[x])*factors[x],
                             ((2*den*den)**N*factorial(N))**2) for x in occ}
                assert sum(alpha.values())==bases
                true = {x:v/bases for x,v in alpha.items()}
                h = masks_of(true)
                for j,(a,b,d) in enumerate(settings):
                    assert a*a+d*d==b*b
                    joint = {x:F(norm(calc[j](x))*d**k,
                               b**k*(b*den**2)**(2*N)*factors[x]) for x in occ}
                    prob = bases*F(d,b)**k * F(a,b)**(2*N)
                    assert sum(joint.values())==prob
                    cond = {x:w/prob for x,w in joint.items()}
                    assert cond==true and masks_of(cond)==h
                    actual = masks_of(joint)
                    P = [actual.get(i,F(0)) for i in range(2**m)] + [1-prob]
                    for q in (F(0),prob/2,prob,(1+prob)/2):
                        Q = [q/F(2**m)]*(2**m) + [1-q]
                        for cap in (1,3,11):
                            check_tv(P,Q,2**m,cap)
                            tested += 1
                if (m,k,N)==(3,2,2):
                    rows.append({str(i):str(v) for i,v in h.items()})
    print('m=1..5 k=1..m n=0,2,...,10 tanh(r)=3/5,4/5,12/13')
    print('90 sectors x 3 settings: independent coefficient recurrences, normalized occupation and mask laws exact')
    print('m=3 k=2 n=4 example by mask (bit 0 first mode):',json.dumps(rows[0],sort_keys=True))
    print('optical rational TV/cap/work inequalities checked:',tested)
    allP = [[F(v,8) for v in x] for x in comps(8,4)]
    cases = tight = 0
    for P,Q in product(allP,repeat=2):
        if sum(P[:2])>0:
            tight += check_tv(P,Q,2,5)
            cases += 1
    assert tight>0
    print('4-atom grid, p>0, arbitrary q, R=5:',cases,'sharp positive equalities:',tight)

def limits():
    print('Illustrative high-precision numerical checks only')
    mp.mp.dps = 70
    def real(z):
        return mp.mpf(z.numerator)/z.denominator
    for alpha,rho in [(F(1,7),F(1,20)),(F(1,4),F(1,2)),(F(1,2),F(1)),(F(1),F(3))]:
        nu = rho/alpha
        print('alpha',alpha,'rho',rho,'nu',nu)
        v = real(nu)
        for m in [1,2,7,10,100,1000,10000,10**6,10**9]:
            k = -((-alpha*m)//1)
            N = (rho*m+1)//2
            if N==0:
                continue
            h = mp.mpf(k)/2
            x = N/h
            def logp(y):
                return (mp.loggamma(h+N)-mp.loggamma(h)-mp.loggamma(1+N)
                    + N*mp.log(y)-(h+N)*mp.log1p(y))
            factor = mp.sqrt(mp.pi*real(rho)*m*(1+v))
            lo,hi = real(rho)*2/3,real((rho+1)/alpha)
            for y in (x,v):
                dev = logp(y)+mp.log(mp.pi*k*x*(1+x))/2
                assert -mp.mpf(1)/4-(1+hi)**2/(4*k*lo*(1+lo)) <= dev <= 1/(12*(h+N))
            print(m,'b(nu)*scale',mp.nstr(mp.exp(logp(v))*factor,15),
                    'b(x)*scale',mp.nstr(mp.exp(logp(x))*factor,15))

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions are required')
    example()
    exact()
    limits()
