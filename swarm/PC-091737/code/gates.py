import numpy as np
from itertools import product,permutations
from math import factorial
def overlaps(U,r):
  S=[p for p in product(range(r+1),repeat=3) if sum(p)==r]
  a=np.array([np.abs(sum(np.prod([U[:,l,k] for l,k in zip([i for i,j in enumerate(p) for _ in range(j)],s)],axis=0) for s in permutations(range(r))))/np.prod([factorial(j)**.5 for j in p]) for p in S]).T
  H=np.zeros((len(U),r,r*2+1))
  for i in range(len(S)):
    for j in range(len(S)):
      d,e,f=np.array(S[i])-np.array(S[j])
      if d>0: H[:,d-1,e+r]+=a[:,i]*a[:,j]
  return a,H
if __name__=='__main__':
 rng=np.random.default_rng(123)
 U=np.linalg.qr(rng.normal(size=(100000,3,3))+1j*rng.normal(size=(100000,3,3)))[0]
 for r in (1,2,3):
  a,H=overlaps(U,r)
  for d in range(r):
    j=H[:,d,:].sum(1).argmax()
    print(r,d,H[j,d].sum(),H[j,d],a[j])
  if r==3:
    j=(H[:,0,2]+H[:,0,3]).argmax()
    print('single move',H[j,0],a[j])
