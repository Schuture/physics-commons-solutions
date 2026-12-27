import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
rng=np.random.default_rng(234)
for n in range(4,14):
 s=(2*((np.arange(2**(n-1))[:,None]>>np.arange(n))&1)-1).astype(float)
 largest=-100
 for it in range(5000 if n<10 else 1000):
    W= np.tril(rng.exponential(size=(n,n))*(rng.random((n,n))<.5),-1)*.55
    pi=np.exp(((s@W)*s).sum(axis=1))
    G=(s.T*pi)@s/pi.sum()
    if np.linalg.cond(G)>1.e5:continue
    inv=np.linalg.inv(G)
    np.fill_diagonal(inv,0)
    if inv.max()>1.e-7:print(n,it,np.unravel_index(np.argmax(inv),inv.shape),inv.max(),W);break
    largest=max(largest,inv.max())
 print(n,largest,flush=True)
