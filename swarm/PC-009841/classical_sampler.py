"""Reference implementation of the full-mask sampler in containment.md.

Python 3.9+. Extremely expensive finite bounds. See implementation.md.
Input is one JSON object on stdin. All physical parameters and all real and
imaginary parts are rational strings or integers. Assumes the stated operator
norm accuracy relative to the intended Haar matrix. Random-bit cost is bounded
in the fair-bit model. Run with -B to suppress bytecode cache files.
"""
import json
import sys
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial, isqrt, lcm, prod
from secrets import randbits

if __package__:
    from .spin_checks import dim, flat_spin, input_spin, mask_spin, rise
    from .split_checks import ZERO, ONE, add, determinant, matmul, mul, transpose
else:
    from spin_checks import dim, flat_spin, input_spin, mask_spin, rise
    from split_checks import ZERO, ONE, add, determinant, matmul, mul, transpose


def ceil_q(x):
    return -(-x.numerator // x.denominator)


def iroot(x, d):
    """Floor of a nonnegative integer's d-th root."""
    lo, hi = 0, x+1
    while lo+1 < hi:
        mid = (lo+hi)//2
        if mid**d <= x:
            lo = mid
        else:
            hi = mid
    return lo


def root_up(x, m):
    """Rational upper bound with error less than 1/m."""
    i = isqrt(ceil_q(x*m*m))
    return Q(i + int(i*i < x*m*m), m)


@lru_cache(None)
def gbar(m, k, h, t):
    return rise(Q(k,2),t)*dim(h,2*t)/(factorial(t)*dim(m,2*t))


def spin_tail(m, k, h, n, j0):
    """Formula (9) in containment.md, including the good-subspace bounds."""
    s = n//2
    d = iroot(m*m, 3)
    d += int(d**3 < m*m)
    a = iroot(m**31, 50)
    a += int(a**50 < m**31)
    r = 1+Q(1,a)
    base = (4*s+1)*m**12
    gs = gbar(m,k,h,s)
    def plus(l):
        return gbar(m,k,h,s+l)/gs
    acc = Q(0)
    for l in range(s+1):
        q, rem = divmod(l,d)
        val = base**(q+2+int(rem>0))*gbar(m,k,h,s-l)/gs
        if q:
            val *= plus(d)**q
        if rem:
            val *= plus(rem)
        acc += val*(r**(2*l)+r**(-2*l) if l else 1)
    return (2*n+1)*r**(-j0)*acc


@lru_cache(None)
def sector_bound(m,k,h,n):
    """Upper bound on mean absolute error of capped containment."""
    if not n:
        return Q(0)
    if min(m,k,h) < 2:
        return Q(2)
    j0 = iroot(m**7,10)
    j1 = iroot(m**19,25)
    pm = mask_spin(h,n)
    inp = input_spin(k,n)
    fh = flat_spin(h,n)
    fm = flat_spin(m,n)
    b = [p/x for p,x in zip(pm,fh)]
    r = [p*i/x for p,i,x in zip(pm,inp,fm)]
    e0 = max(abs(t-1) for t in b[:j0+1])
    e1 = max(b[j0+1:j1+1],default=Q(0))
    bad = Q(1,m**6)+root_up(sum(r)*(n+1)/m**6, m)
    high = root_up(sum(r[j1+1:]),m)
    if 2*bad+high+sum(r)/m >= 2:
        return Q(2)
    tail = spin_tail(m,k,h,n,j0) if e1 else Q(0)
    return min(Q(2),2*bad+root_up(e0+e1*tail,m)+high+sum(r)/m)


def total_weights(k,s,limit):
    """Each probability is its table value times sqrt(common)."""
    scale = (1+s)**(-k)
    vals = [Q(1)]
    for j in range(1,limit//2+1):
        vals.append(vals[-1]*(Q(k,2)+j-1)/j*s/(1+s))
    return vals,scale


def finite_test(m,k,s,tau):
    vals, scale = total_weights(k,s,m*m)
    a = Q(1)
    for i in range(1,len(vals)):
        n = 2*i
        av = sum(Q(comb(m,h)*comb(n-1,h-1),dim(m,n))*sector_bound(m,k,h,n)
                 for h in range(1,min(m,n)+1))
        a += vals[i]*(1-av)
    # Omission costs one unit on the omitted mass. Thus the bound is
    # 1 - sqrt(scale) * a, with no floating-point evaluation required.
    return a >= 0 and scale*a*a >= (1-tau)**2


def rank_mask(m,n,rank):
    """Lexicographic unranking of weak compositions."""
    bits = []
    for left in range(m-1,0,-1):
        for i in range(n+1):
            size = dim(left,n-i)
            if rank < size:
                bits.append(int(i>0))
                n -= i
                break
            rank -= size
    bits.append(int(n>0))
    return tuple(bits)


def full_mask_weights(g,n):
    """Finite fallback. Raw unnormalized integer weights indexed by support."""
    m = len(g)
    state = {(0,)*m: ONE}
    for _ in range(n//2):
        nxt = defaultdict(lambda: ZERO)
        for r, amp in state.items():
            for i in range(m):
                for j in range(m):
                    u = list(r)
                    u[i] += 1
                    u[j] += 1
                    key = tuple(u)
                    nxt[key] = add(nxt[key],mul(amp,g[i][j]))
        state = nxt
    ans = defaultdict(int)
    for r,(x,y) in state.items():
        bits = tuple(int(i>0) for i in r)
        ans[bits] += (x*x+y*y)*prod(map(factorial,r))
    return ans


def pair_matrix(u,k):
    m = len(u)
    den = lcm(*(x.denominator for row in u for z in row for x in z))
    r = [[tuple(int(x*den) for x in z) for z in row[:k]] for row in u]
    return matmul(r,transpose(r)),den


def likelihood(g,den,k,n,bits):
    if not n:
        return Q(1)
    m = len(bits)
    sel = [i for i,click in enumerate(bits) if click]
    h = len(sel)
    block = [[g[i][j] for j in sel] for i in sel]
    return determinant(block,n,h,1)/den**(2*n)/gbar(m,k,h,n//2)


def bounds(m,k,s,epsilon,delta):
    tau = epsilon*delta/32
    trials = 2*m*ceil_q(1/tau)
    fallback = ceil_q(k*s/tau)
    limit = max(m*m,fallback)
    xi = tau/(100*(trials+1)*(limit+1)*2**(m+limit))
    bits = ceil_q(10*(trials+1)*(limit+2)/tau).bit_length()
    return tau,trials,fallback,xi,bits


class Sampler:
    def __init__(self,u,k,s,epsilon,delta):
        self.m = m = len(u)
        if not (1 <= k <= m and s>0 and 0<epsilon<1 and 0<delta<1):
            raise ValueError("invalid parameters")
        if any(len(r)!=m or any(len(z)!=2 for z in r) for r in u):
            raise ValueError("U must be square with complex entries [real, imaginary]")
        self.k = k
        tau,self.trials,fallback,self.max_error,self.bits = bounds(m,k,s,epsilon,delta)
        self.main = finite_test(m,k,s,tau)
        self.g,self.den = pair_matrix(u,k)
        self.zero = (0,)*m
        vals, scale = total_weights(k,s,m*m if self.main else fallback)
        self.boundaries = []
        acc = Q(0)
        for v in vals:
            acc += v
            q = acc**2*scale
            self.boundaries.append(isqrt((q.numerator << (2*self.bits))//q.denominator))

    def total(self,draw):
        r = draw(self.bits)
        for j,z in enumerate(self.boundaries):
            if r < z:
                return 2*j
        return None

    def sample(self,draw=randbits):
        m = self.m
        if not self.main:
            n = self.total(draw)
            if not n:
                return self.zero
            dist = full_mask_weights(self.g,n)
            weight = sum(dist.values())
            if not weight:
                return self.zero
            x = draw(self.bits+m)*weight
            cum = 0
            for key,w in dist.items():
                cum += w
                if x < cum << (self.bits+m):
                    return key
            raise ArithmeticError("invalid cumulative weights")
        for _ in range(self.trials):
            n = self.total(draw)
            if n is None:
                continue
            count = dim(m,n)
            b = self.bits+count.bit_length()
            bits = rank_mask(m,n,(draw(b)*count) >> b)
            prob = min(Q(1),likelihood(self.g,self.den,self.k,n,bits)/m)
            if draw(self.bits) < (prob.numerator << self.bits)//prob.denominator:
                return bits
        return self.zero


def decimal_integer(s):
    """Parse an integer even if the entry precision exceeds the runtime's
    default decimal string conversion limit. Work in bounded-size chunks.
    """
    s = s.strip()
    sign = -1 if s.startswith("-") else 1
    if s.startswith(("-", "+")):
        s = s[1:]
    if not s.isdecimal():
        raise ValueError("expected a decimal integer")
    value = 0
    for i in range(0, len(s), 256):
        chunk = s[i:i+256]
        value = value*10**len(chunk) + int(chunk)
    return sign*value


def rational(x):
    if isinstance(x,float):
        raise ValueError("supply a string or integer to avoid float rounding")
    if isinstance(x, str):
        s = x.strip()
        if "/" in s:
            numer, denom = s.split("/")
            return Q(decimal_integer(numer), decimal_integer(denom))
        if s.lstrip("+-").isdecimal():
            return Q(decimal_integer(s))
    return Q(x)


def from_json(data):
    u = [[tuple(map(rational,z)) for z in row] for row in data["U"]]
    return Sampler(u,int(data["k"]),rational(data["s"]),
                   rational(data["epsilon"]),rational(data["delta"]))


if __name__ == "__main__":
    sampler = from_json(json.load(sys.stdin, parse_int=decimal_integer))
    print(json.dumps({"mask":sampler.sample(),"routine":"main" if sampler.main else "fallback"}))

