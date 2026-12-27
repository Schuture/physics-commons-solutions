"""random k anywhere, and its representative in the wedge K found by brute force (own code): prints 'k;rep;k;rep;...'"""
import itertools, numpy as np, sys
rng=np.random.default_rng(99)
G=np.array([g for g in itertools.product(range(-5,6),repeat=3) if (g[0]-g[1])%2==0 and (g[0]-g[2])%2==0],float)
def rep(k):
    s=k[:,None,:]+G[None]; i=(s**2).sum(2).argmin(1); return -np.sort(-np.abs(s[np.arange(len(k)),i]),axis=1)
k=rng.uniform(-2,2,(20000,3)); r=np.concatenate([rep(q) for q in np.array_split(k,20)])
print("random k with representative outside K:",int(((r[:,0]>1+1e-12)|(r.sum(1)>1.5+1e-12)).sum()),"of",len(k),file=sys.stderr)
print(";".join("%.10g,%.10g,%.10g"%tuple(v) for q,w in zip(k[:3],r[:3]) for v in (q,w)))
