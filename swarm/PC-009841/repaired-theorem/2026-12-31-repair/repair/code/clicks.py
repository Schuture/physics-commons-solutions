"""Finite click-law test. BLAS should be single-threaded.
Each draw integrates all proposal randomness, including a bounded timeout.
The true law uses the vacuum inclusion-exclusion formula with no number truncation.
"""
from math import comb, ceil, log
import numpy as np
from multiprocessing import Pool
import sys
def run(row):
    m,k,nu,ns,cut,seed=row
    rng=np.random.default_rng(seed)
    q=nu/(1+nu)
    vac=(1+nu)**(-k/2)
    mask=np.arange(1<<m)
    size=np.array([int(s).bit_count() for s in mask])
    # Columns correspond to the size of a SINGLE fixed support.
    ref=np.zeros((cut+1,m+1))
    split=np.zeros_like(ref)
    prob=vac
    ref[0,0]=prob
    for t in range(1,cut+1):
        n=2*t
        prob*=q*(t-1+k/2)/t
        for h in range(1,min(m,n)+1):
            compositions=comb(n-1,h-1)
            ref[t,h]=prob*compositions/comb(m+n-1,n)
            split[t,h]=vac*compositions/comb(h+n-1,n)
    ratio=q*(cut+k/2)/(cut+1)
    tail=prob*ratio/(1-max(q,ratio))
    mean=ref.sum(0)[size]
    tries=ceil(2*m*log(10**6))
    batch=max(2,min(128, 24000//(1<<m)))
    errors=[]
    for start in range(0,ns,batch):
        b=min(batch,ns-start)
        # Phase of diagonal in R fixed by positive real convention.
        z=rng.standard_normal((b,m,m,2))
        Q,R=np.linalg.qr(z[...,0]+1j*z[...,1])
        phases=np.diagonal(R,axis1=-2,axis2=-1)
        A=Q[:,:,:k]*(phases/abs(phases))[:,None,:k]
        pair=A@A.transpose(0,2,1)
        weights=np.full((b,1<<m),vac)
        true=weights.copy()
        for h in range(1,m+1):
            labels=mask[size==h]
            rows=np.nonzero(labels[:,None]&(1<<np.arange(m)))[1].reshape(-1,h)
            D=pair[:,rows[:,:,None],rows[:,None,:]].reshape(-1,h,h)
            squared=q*np.linalg.eigvalsh(D.conj().transpose(0,2,1)@D)
            true[:,labels]=(vac*np.exp(-.5*np.log1p(-squared).sum(-1))).reshape(b,-1)
            # Log derivative of det(I-z q D*D)^(-1/2)
            power=squared.copy()
            traces=np.empty((cut,len(D)))
            G=np.ones((cut+1,len(D)))
            block=np.zeros(len(D))
            for t in range(1,cut+1):
                traces[t-1]=power.sum(axis=-1)
                G[t]=np.einsum('ij,ij->j',G[:t],traces[t-1::-1])/(2*t)
                power*=squared
                block+=np.minimum(split[t,h]*G[t],m*ref[t,h])
            weights[:,labels]=block.reshape(b,-1)
        for j in range(m):
            pairs=true.reshape(b,-1,2,1<<j)
            pairs[:,:,1,:]-=pairs[:,:,0,:]
        assert np.min(true)>-2e-11 and np.max(abs(true.sum(1)-1))<1e-11
        Z=weights.sum(1)
        timeout=(1-Z/m)**tries
        out=weights*((1-timeout)/Z)[:,None]
        out[:,0]+=timeout
        errors.append(np.stack([abs(out-true).sum(1)/2,abs(true-mean).sum(1)/2,timeout]).T)
    arr=np.vstack(errors)
    return [m,k,nu,ns,cut,seed,tries], [round(x,7) for x in arr[:,:2].mean(0)], [round(x,7) for x in arr[:,:2].std(0,ddof=1)/ns**.5],float(max(arr[:,2])),tail

if __name__=='__main__':
    ns=[2048,1024,512]
    rows=[(m,m//s,s,ns[j],64 if s==1 else (108 if s==2 else 190),911700+10*m+s) for j,m in enumerate((4,8,12)) for s in (1,2,4)]
    if '--quick' in sys.argv: rows=[(m,k,v,4,c,seed) for (m,k,v,N,c,seed) in rows if m<12]
    print('m k nu repetitions pair_cutoff seed trials | TV means [sampler, reference] | standard errors | largest timeout | pair tail bound')
    with Pool(5) as pool:
        for row,mean,se,to,tail in pool.imap(run,rows):
            print(*row, ' | ', *map(float,mean), ' | ', *map(float,se), '| %.3g | %.3g'%(to,tail),flush=True)

