"""Test the PSD version of a visit error estimate in two currents."""
from visits import *
if __name__=="__main__":
    rng=np.random.default_rng(1824)
    for n in (4,5,6,7,8):
        N=1<<n
        for t in range(500):
            K=np.tril(rng.uniform(.05,1,(n,n))*(rng.random((n,n))<rng.uniform(.3,1)),-1)*np.exp(rng.uniform(-3,1))
            K=K+K.T
            W=model(n,K)
            G=W[0]
            # J(a,b,i,l) from direct moment
            S=np.array(list(product((-1.,1.),repeat=n-1)))
            S=np.column_stack([S,np.ones(len(S))])
            w=np.exp((S*(S@K)).sum(axis=1)*.5)
            w=w/w.sum()
            T=(w[:,None]*np.einsum("na,nb->nab",S,S).reshape(len(w),-1))
            H=T.T@(T/w[:,None])
            H=H.reshape(n,n,n,n)
            M1=np.einsum('ab,il->ilab',G,G)
            M2=np.einsum('ai,bl->ilab',G,G)
            J=(M1+M2+M2.swapaxes(0,1)-H)/2
            M=W[(1<<np.arange(n))[:,None]|(1<<np.arange(n))[None,:]]
            D=M-G[:,:,None,None]*(M2+M2.swapaxes(0,1)-J)
            if np.linalg.eigvalsh(D).min()<-1.e-10:
                i,l,a=np.unravel_index(np.linalg.eigvalsh(D).argmin(),(n,n,n))
                print('candidate counter',t,i,l,np.linalg.eigvalsh(D[i,l]),K,D[i,l],flush=True)
                raise SystemExit
        print(n,'passed',flush=True)
