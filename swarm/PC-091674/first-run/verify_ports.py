#!/usr/bin/env python3
"""Independent direct checks for the minimal-category network in PORTS.md."""
from csv import DictReader
from fractions import Fraction as F
from math import factorial
from pathlib import Path

from ports import build
from receiver import ceil_scaled
from verify import (U, O, generate, times, plus, product, combine,
                    integral, root, cheb_norm)

ROOT = Path(__file__).resolve().parent


def check(data):
    m = data["m"]
    k, delta, L = (m+1)//2, data["delta"], data["degree"]
    assert len(data['modes']) == k+1
    P, T = generate(2*L)
    v, s2, f, err, cap = [], [], [], [], []
    for j, row in enumerate(data['modes']):
        assert len(row) == k+1
        assert all(not x for i,x in enumerate(row) if (i-j)%2)
        v.append(combine([x*(-1)**(abs(i-j)//2) for i,x in enumerate(row)],P[:k+1]))
        assert all(integral(product(v[-1],q),'lambda')==0 for q in v[:-1])
        s2.append(integral(product(v[-1],v[-1]),'lambda'))
        f.append([integral(v[-1], 'lambda', d)*(-1)**(abs(j-d)//2)*delta**d/factorial(d)
                  for d in range(L+1)])
        err.append(root(s2[-1])*(delta**(L+1)/factorial(L+1)+data['alignment']))
        cap.append(cheb_norm(f[-1], T)+err[-1])
    assert s2 == data['norm_squared'] and min(s2)>0
    down = data['down']
    up = [1-a for a in down]
    assert len(down) == k+1 and down[0]==0
    assert min(down[1:])>0 and min(up[:-1])>0
    assert up[-1]==0 if m%2 else up[-1]>0
    # Read squared outputs directly. For each count pair its mean-sum
    # probability is a linear form on the physical mode intensities.
    W = data['P_weights']
    K = data['gains_squared']
    assert len(K)==m+1 and K[0]==1
    assert len(W)==m and all(len(row)==m+1 for row in W)
    for j,row in enumerate(W,1):
        assert all(not x for i,x in enumerate(row) if (i-j)%2)
    signals, errors = [[U]], [O]
    pairs = []
    for j in range(1,k+1):
        z = 2*j-1
        oddsq = 4*up[j-1]*down[j]/(s2[j-1]*s2[j])
        assert K[z]*oddsq==1
        signals.append(product(f[j-1],f[j]))
        errors.append(cap[j-1]*err[j]+cap[j]*err[j-1])
        port = [O]*(k+1)
        port[j-1],port[j] = up[j-1],down[j]
        pairs.append((z, z-1 if j>1 else None, port))
        if z<m:
            a = s2[j]/up[j]
            assert K[z+1]==a*a
            avg = times(product(f[j],f[j]),up[j]/s2[j])
            eps = 2*err[j]*cap[j]*up[j]/s2[j]
            if j<k:
                avg = plus(avg,times(product(f[j+1],f[j+1]),down[j+1]/s2[j+1]))
                eps += 2*err[j+1]*cap[j+1]*down[j+1]/s2[j+1]
            signals.append(times(avg,a))
            errors.append(a*eps)
    if m%2==0:
        pairs.append((None,m,[O]*k+[up[k]]))
    assert 2*k+int(m%2==0)==m+1
    assert all(sum(port[r] for _,_,port in pairs)==1 for r in range(k+1))
    # Weight each detector by its squared Euclidean count-vector norm.
    assert all(q>0 for q in K)
    scale = [O]*(k+1)
    for j,(odd,even,port) in enumerate(pairs):
        moment = O
        for l,row in enumerate(W,1):
            moment += (2*l+1)*sum(K[u]*row[u]**2 for u in (odd,even) if u is not None)
        assert moment==data['event_cost'][j]
        scale = [a+moment*r for a,r in zip(scale,port)]
    # Each complementary mode is assigned to one of the two first outputs.
    cost0 = data['event_cost'][0]
    R = [cost0]
    tail = O
    for j,scalej in enumerate(scale):
        t = (scalej-cost0)/s2[j]
        R = plus(R,times(product(f[j],f[j]),t))
        tail += abs(t)*2*err[j]*cap[j]
    # Verify the nonnegative correction by the second-kind recurrence.
    c = data['sine_slack']
    assert c>=0
    if c:
        assert k>=2
        sins=[[O],[U]]
        for j in range(2,k+1):
            sins.append(plus([O]+times(sins[-1],F(2)),times(sins[-2],-U)))
        p = plus(sins[k], times(sins[k-2],data['tilt']))
        R = plus(R,times(product([U,O,-U],product(p,p)),c))
    var = cheb_norm(R,T)+tail
    bias = O
    for j,row in enumerate(W,1):
        point_error = cheb_norm(plus(combine(row,signals),times(P[j],-U)),T)
        point_error += sum(abs(w)*eps for w,eps in zip(row,errors))
        assert point_error == data['P_bias'][j-1]
        bias += (2*j+1)*point_error**2
    assert var == data['variance_numerator']
    assert bias == data['bias_squared']
    assert bias+var/data['sufficient_n'] <= data['tau']**2


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    for name,d in [('ports_quarter.csv',F(1,4)),('ports_tenth.csv',F(1,10))]:
        with (ROOT/name).open() as fh:
            rows=list(DictReader(fh))
        assert len(rows)==10
        for m,row in enumerate(rows,1):
            v=build(m,d)
            check(v)
            assert int(row["m"])==m and int(row["categories"])==m+1
            assert F(row["Delta"])==d and F(row["tau"])==v['tau']==F(1,10)
            assert int(row["Q_upper"])==v['sufficient_n']
            assert row['bias_squared_at_most']==ceil_scaled(v['bias_squared'],10)
            assert row['variance_times_n_at_most']==ceil_scaled(v['variance_numerator'],4)
        print(name, "passed direct probability checks at all ten orders.")
    v=build(4,F(1,4),alignment=F(1,100000))
    check(v)
    assert v["sufficient_n"]==100424681
    print("Order four with mode error 1/100000 passed.")


if __name__=='__main__':
    main()

