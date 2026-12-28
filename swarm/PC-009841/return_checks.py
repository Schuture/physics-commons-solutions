"""Exact finite diagnostics of the validation return experiment. Standard library."""
from fractions import Fraction as F
from collections import defaultdict

def multiply(v, P):
    out = defaultdict(F)
    for x, a in v.items():
        for y, b in P[x].items():
            out[y] += a*b
    return out

def graph(m, seed):
    # Include m same-dimension bridge layers. Change intermediate weights
    # between experiments, always keeping the same top weights.
    w, K, H = {}, {}, {}
    for i in range(2*m+1):
        d = min(i, m)
        for x in range(1 << d):
            state = (i, x)
            num = 1+((13*i+31*x+seed*(2*m-i)*(x+3)) % 29)
            w[state] = F(num, 31) if i else F(1)
    for state in w:
        i, x = state
        d = min(i, m)
        row = defaultdict(F)
        if i == 0:
            row[state] = F(1)
        else:
            aux = {x: d, **{x^(1<<j): 1 for j in range(d)}}
            for t, a in aux.items():
                v = {(i,t): d*w[i,t]}
                for j in range(d):
                    y = t^(1<<j)
                    v[i,y] = w[i,y]
                total = sum(v.values())
                for y, mass in v.items():
                    row[y] += F(a, 2*d)*mass/total
        H[state] = dict(row)
        P = defaultdict(F, {y:z/2 for y,z in row.items()})
        for y in ((i-1,x), (i+1,x)):
            hit = min(F(1), w.get(y, F(0))/w[state])
            if hit:
                P[y] += hit/4
            P[state] += (1-hit)/4
        K[state] = dict(P)
    for x, row in K.items():
        assert sum(row.values()) == 1
        for y, p in row.items():
            assert w[x]*p == w[y]*K[y][x]
    return w, K, H

def flow(m, start, P, cap, endpoint):
    hit = defaultdict(F)
    v = start
    for _ in range(cap):
        nxt = multiply(v,P)
        v = {}
        for y,p in nxt.items():
            if y[0] == endpoint:
                hit[y] += p
            elif 0 < y[0] < 2*m:
                v[y] = p
    return hit

def walk(m, seed, cap, post):
    w,K,H = graph(m, seed)
    bot = (0,0)
    q = flow(m, {bot:F(1)}, K, cap, 2*m)
    for _ in range(post):
        q = multiply(q,H)
    for x in range(1<<m):
        s = (2*m,x)
        v = {s:F(1)}
        for _ in range(post):
            v = multiply(v,H)
        b = flow(m, v, K, cap, 0)[bot]
        assert q[s] == w[s]*b
        yield w[s], q[s], b

tests = 0
for m in (1,2,3):
    for cap in (2*m-1,2*m,2*m+3):
        for post in (0,1,3):
            for (w,q1,b1),(w2,q2,b2) in zip(walk(m,2,cap,post),walk(m,9,cap,post)):
                assert w == w2
                q, b = (q1+2*q2)/3, (b1+2*b2)/3
                for T in (1,2,7):
                    kept = q*sum((1-b)**j for j in range(T))/T
                    assert kept*T == w*(1-(1-b)**T)
                    assert 0 <= kept*T <= w
                    tests += 1
print("Reversible path identities and scaled domination verified")
print("Exact tests",tests)

