"""Projection and translation traces of helical heat kernels."""
from helix_powers import generate
from helix_heat import heat
from itertools import product
from collections import Counter

def traces(n,b,steps,full=False):
    t=[[i,Counter(),Counter()] for i in range(steps+1)]
    for r in product(range(b+1),repeat=n):
        if sum(r)!=n*b//2 and not full: continue
        c={r[j:]+r[:j] for j in range(n)}
        if r!=min(c): continue
        for i,a,h in generate(b,n,steps,r):
            for e,x in enumerate([a,h],1):
                if e==2 and full: continue
                for j,v in x.items():
                    t[i][e][j]+=v*len(c)
    for row in t:
        for e in [1,2]:
            d=row[e]
            assert all(d[-w]==f for w,f in d.items())
            row[e]=[d[w] for w in range(max(d,default=-1)+1)]
    return t

def probe(full=False):
    import numpy as np
    n=4;b=2;steps=200
    t=traces(n,b,steps,full)
    print('full',full)
    for e in [1,2]:
        if full and e==2: continue
        for u,v in [(1,4),(1,2),(1,1),(2,1),(3,1),(4,1),(5,1)]:
            p,h=heat(t,(u,v),e)
            q=max(2,int((v/u)**n*100))
            # roots for successively longer truncations, including ones
            # that do not capture small or large roots accurately.
            print('endpoint',e,'time',u,v)
            for count in [16,22,32]:
                r=np.roots([x*q**j/p[0] for j,x in enumerate(p[:count])]);r=q/r[abs(r)>1.e-13]
                print(count,np.round(sorted(r,key=abs)[:5],4),np.round(sorted([z for z in r if z.imag>1e-6],key=abs)[:1],4))
if __name__=="__main__":
    probe()
    probe(True)

