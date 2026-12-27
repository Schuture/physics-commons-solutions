from visits import *
def compute(W,n):
    N=1<<n
    _,_,_,(S,I)=structure(n)
    f=np.einsum('ixz,izy->ixzy',W[I],W[I^S])
    agg=np.add.reduceat(f,np.unique(S,return_index=True)[1])
    w=W[(np.arange(N)[:,None]|(1<<np.arange(n)))].transpose((0,2,1,3))
    return agg-w
if __name__=="__main__":
    rng=np.random.default_rng(396)
    found=np.zeros(3)
    for n in (4,5,6,7):
        for k in range(500):
            m=0.05+rng.exponential(.55)
            s=np.tril(rng.uniform(.05,1.0,size=(n,n))*(rng.random((n,n))<rng.uniform(.2,.9)),-1)
            K=m*(s+s.T)
            W=model(n,K)
            J=K.copy();J[:,0]=J[0,:]=0
            R=model(n,J)
            D=compute(W,n);L=compute(R,n)
            b,c=rng.choice(n,2,replace=False)
            J=K.copy();J[b,c]+=1;J[c,b]+=1
            Z=model(n,J)
            for i,v in enumerate([R-W,L-D,W-Z]):
                if found[i]:continue
                diff=v.max()
                if diff>1e-7:
                    print('counter',i,diff,np.unravel_index(v.argmax(),v.shape),K,(b,c),flush=True)
                    found[i]=1
                    if found.min():raise SystemExit
        print(n,found,flush=True)

