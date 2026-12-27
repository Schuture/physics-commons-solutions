"""Search for a positive off-diagonal entry of inverse pair matrices."""
import numpy as np
from itertools import product
rng=np.random.default_rng(6653789104)
for n in (5,6,7,8,9,10,11,12):
    S=np.array(list(product((-1.,1.),repeat=n-1)))
    S=np.column_stack([S,np.ones(len(S))])
    w=-1.
    for _ in range(10000 if n<10 else 3500):
        v=rng.uniform(.18,.89)
        K=np.tril(np.where(rng.random((n,n))<v,
                    np.exp(rng.uniform(-3,.2,size=(n,n))),0.),-1)
        t=np.exp((S*(S@K)).sum(axis=1))
        G=S.T@((t/t.sum())[:,None]*S)
        H=np.linalg.inv(G)
        M=H/np.sqrt(np.outer(H.diagonal(),H.diagonal()))
        np.fill_diagonal(M,-1.)
        w=max(w,M.max())
        if w>1.e-6:
            print('possible counterexample',w,np.unravel_index(M.argmax(),M.shape))
            print(K)
            raise SystemExit
    print(n,'largest entry',w,flush=True)
