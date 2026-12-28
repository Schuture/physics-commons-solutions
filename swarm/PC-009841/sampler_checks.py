"""Exact checks of the finite-precision reference sampler on two-mode circuits."""
from collections import defaultdict
from fractions import Fraction as Q

import classical_sampler as alg
from spin_checks import compositions


def ceildiv(a,b):
    return (a+b-1)//b


def implemented_law(sampler):
    """Count dyadic ranks by cumulative thresholds, including timeout."""
    m = sampler.m
    b = sampler.bits
    dist = defaultdict(Q)
    prev = 0
    for j,bound in enumerate(sampler.boundaries):
        n = 2*j
        mass = Q(bound-prev,1<<b)
        prev = bound
        if sampler.main:
            count = alg.dim(m,n)
            q = 1<<(b+count.bit_length())
            for i in range(count):
                bits = alg.rank_mask(m,n,i)
                assert bits == tuple(int(t>0) for t in compositions(n,m)[i])
                w = Q(ceildiv((i+1)*q,count)-ceildiv(i*q,count),q)
                val = alg.likelihood(sampler.g,sampler.den,sampler.k,n,bits)
                acc = min(Q(1),val/m)
                num = (acc.numerator<<b)//acc.denominator
                dist[bits] += mass*w*Q(num,1<<b)
        else:
            weights = alg.full_mask_weights(sampler.g,n)
            total = sum(weights.values())
            z = c = 0
            for mask,w in weights.items():
                c += w
                nxt = ceildiv(c << (b+m),total)
                dist[mask] += mass*Q(nxt-z,1<<(b+m))
                z = nxt
            assert z == 1 << (b+m)
    if sampler.main:
        p = sum(dist.values())
        assert 0 < p <= 1
        timeout = (1-p)**sampler.trials
        for mask in dist:
            dist[mask] *= (1-timeout)/p
        dist[sampler.zero] += timeout
    else:
        dist[sampler.zero] += 1-Q(prev,1<<b)
    assert sum(dist.values()) == 1 and min(dist.values()) >= 0
    return dist


def check(s,expected):
    circuit = {"U":[[["3/5",0],[0,"4/5"]],[[0,"4/5"],["3/5",0]]],
               "k":2, "s":str(s), "epsilon":"1/2", "delta":"1/2"}
    sampler = alg.from_json(circuit)
    assert sampler.main == expected
    law = implemented_law(sampler)
    # The full-law two-mode vacuum determinant gives the other side of the test.
    vacuum = 1/(1+s)
    single = 1/((1+s)**2-s*(1+s)*Q(7,25)**2)
    scale = 10**25
    upper = alg.root_up(single,scale)
    assert (upper-Q(1,scale))**2 < single <= upper**2
    maxerror = Q(0)
    for marginal in [upper-Q(1,scale),upper]:
        target = {(0,0):vacuum,(0,1):marginal-vacuum,(1,0):marginal-vacuum,
                  (1,1):1-2*marginal+vacuum}
        maxerror = max(maxerror,sum(abs(law[key]-p) for key,p in target.items())/2)
    assert maxerror < Q(1,1000)
    print("s =",s,"main =",expected,"TV upper bound",alg.ceil_q(maxerror*10**12),"/ 10^12")
    # Exercise the actual code with two extremal bit streams as well.
    assert sampler.sample(lambda n:0)==(0,0)
    assert sampler.sample(lambda n:(1<<n)-1)==(0,0)


if __name__ == "__main__":
    check(Q(1,16),False)
    check(Q(1,10000),True)
    print("Two-mode exact arithmetic checks passed")

