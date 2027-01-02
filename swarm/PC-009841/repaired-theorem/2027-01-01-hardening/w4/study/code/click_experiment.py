"""Numerical, unconditional Haar experiment. No sampling of proposals or photons.
Run from the project root. BLAS threads are fixed to one for each worker.
"""
import os
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[var]='1'
from math import comb,floor,log,ceil
import numpy as np
from scipy.special import betainc
from scipy.fft import rfft,irfft,next_fast_len
from multiprocessing import Pool
import csv,sys,time

def series(D,q,N):
    """Return g_t q^t, and its unnormalized W=sum C(x_i,2) moment.
    Complex symmetric D. A=q D D*, V eigenvectors. N_i(z)=diag(z A/(1-zA)),
    F_i(z)=diag((I-z A)^-1 D). Wick's formula gives moment gf
    g(z) sum_i (N_i(z)^2 + zq/2 F_i(z) bar_F_i(z)), bar only on coefficients.
    """
    size,h,_=D.shape
    A=q*(D@D.conj().swapaxes(1,2))
    e,V=np.linalg.eigh(A)
    assert np.min(e)>-1.e-12 and np.max(e)<q+1.e-12
    P=np.ones((size,h,N+1))
    P[:,:,1:]=e[:,:,None]
    np.cumprod(P,axis=-1,out=P)
    traces=P.sum(1)
    g=np.ones((size,N+1))
    for t in range(1,N+1):
        g[:,t]=np.einsum('bt,bt->b',traces[:,1:t+1],g[:,t-1::-1])/(2*t)
    length=next_fast_len(2*N+1,real=True)
    def squares(c,start0=False):
        roots=c@P
        if start0: roots[:,:,0]=0
        return np.square(rfft(roots,n=length,axis=-1)).sum(1)
    anomalous=V*(V.conj().swapaxes(1,2)@D).swapaxes(1,2)
    S=squares(np.abs(V)**2,True)
    F=squares(anomalous.real)+squares(anomalous.imag)
    # Truncate the Wick series before multiplying by g, avoiding circular aliasing.
    wick=irfft(S,n=length,axis=-1)[:,:N+1].copy()
    wick[:,1:]+=q/2*irfft(F,n=length,axis=-1)[:,:N]
    wick[:,0]=0.
    # Direct convolution here reduces loss for the probabilities near the tail.
    w=np.zeros_like(g)
    for t in range(1,N+1):
        w[:,t]=np.einsum('bt,bt->b',wick[:,1:t+1],g[:,t-1::-1])
    return g,w

def inclusive_to_exact(x,m):
    # Axis -2 indexes the 2^m masks; final axis may include all retained totals.
    a=x.copy()
    for i in range(m):
        b=a.reshape(a.shape[0],-1,2,1<<i,a.shape[-1])
        b[:,:,1]-=b[:,:,0]
    return a

def constants(m,k,v):
    q=v/(1+v)
    vac=(1+v)**(-k/2)
    N=m*m//2
    numbers=np.arange(0,2*N+1,2)
    b=np.zeros(N+1)
    b[0]=vac
    tail=betainc(N+1,k/2,q)
    flat=np.zeros((m+1,N+1))
    flat[0,0]=vac
    pos=np.zeros_like(flat)
    slopes=np.zeros_like(flat)
    av=np.zeros_like(flat)
    for t in range(1,N+1):
        b[t]=b[t-1]*q*(k/2+t-1)/t
        n=2*t
        for h in range(1,min(n,m)+1):
            omega=comb(n-1,h-1)
            flat[h,t]=b[t]*omega/comb(n+m-1,n)
            pos[h,t]=vac*omega/comb(n+h-1,n)
            if h>1:
                av[h,t]=n*(n-1)/(h+1)
                slopes[h,t]=-(h+1)*(h+2)*(h+3)/((h+n)*(n-1)*(h+n+1))
    assert abs(b.sum()+tail-1)<2e-13
    masks=np.arange(2**m)
    size=np.array([int(x).bit_count() for x in masks])
    rows=[]
    for h in range(1,m+1):
        indices=masks[size==h]
        I=np.nonzero(indices[:,None] & (1<<np.arange(m)))[1].reshape(-1,h)
        rows.append((indices,I))
    R=floor(2*m*log(2**19))-1
    return (m,k,v,q,vac,N,b,tail,flat[size],pos,slopes,av,rows,R)

def sample(C,seed,ns,U=None):
    m,k,v,q,vac,N,b,tail,flat,pos,slopes,av,rows,R=C
    if U is None:
        rng=np.random.default_rng(seed)
        z=rng.normal(size=(ns,m,m))+1j*rng.normal(size=(ns,m,m))
        U,r=np.linalg.qr(z)
        d=np.diagonal(r,axis1=1,axis2=2)
        U*= (d/np.abs(d))[:,None,:]
    X=U[:,:,:k]@U[:,:,:k].swapaxes(1,2)
    exact=np.full((ns,2**m,1),vac)
    gt=np.zeros((ns,2**m,N+1))
    gt[:,:,0]=vac
    a=np.zeros_like(gt)
    a[:,0,0]=vac
    c=a.copy()
    for h,(indices,I) in enumerate(rows,1):
        block=max(1,1000000//((N+1)*h*ns))
        for l in range(0,len(I),block):
            ids=indices[l:l+block]
            i=I[l:l+block]
            D=X[:,i[:,:,None],i[:,None,:]].reshape(-1,h,h)
            # All-count ground truth, by direct determinant at q, independent of g recursion.
            d=np.linalg.det(np.eye(h)-q*D.conj().swapaxes(1,2)@D)
            assert np.max(np.abs(d.imag))<2e-12 and np.min(d.real)>0
            exact[:,ids,0]=vac/np.sqrt(d.real.reshape(ns,-1))
            g,w=series(D,q,N)
            gt[:,ids,:]=(vac*g).reshape(ns,-1,N+1)
            a[:,ids,:]=(pos[h]*g).reshape(ns,-1,N+1)
            c[:,ids,:]=(pos[h]*(g+slopes[h]*(w-av[h]*g))).reshape(ns,-1,N+1)
    mask=inclusive_to_exact(exact,m)[:,:,0]
    truth=inclusive_to_exact(gt,m)
    neg_joint=np.maximum(0,-truth).sum((1,2))
    neg_mask=np.maximum(0,-mask).sum(1)
    gap=mask-truth.sum(2)
    residual=np.abs(truth.sum(1)-b).sum(1)+np.abs(mask.sum(1)-1)
    err=residual+neg_joint+neg_mask+np.maximum(0,-gap).sum(1)+abs(gap.sum(1)-tail)
    assert np.max(err)<1e-8
    def dist(x): return np.abs(x).sum(axis=tuple(range(1,x.ndim)))
    results={"joint_ref_TV":(dist(truth-flat)+tail)/2,"diagnostic":err}
    # reference TV uses the unmodified n tail assigned a separate reject symbol
    for label,r0 in [('det',a),('deg2',c)]:
        r=np.clip(r0,0,m*flat)
        Z=r.sum((1,2))
        assert np.all(Z>0) and np.all(Z<=m+1.e-10)
        timeout=(1-Z/m)**R
        law=r*((1-timeout)/Z)[:,None,None]
        law[:,0,0]+=timeout
        o={"raw_L1":dist(r0-truth)+tail, "cap_change":dist(r-r0),
           "clipped_L1":dist(r-truth)+tail, "neg_mass":dist(np.minimum(r0,0)),
           "Z":Z, "timeout":timeout,
           "joint_TV":(dist(law-truth)+tail)/2,
           "mask_TV":dist(law.sum(2)-mask)/2,
           "central_L1":dist(r0[:,:,m//2]-truth[:,:,m//2])/b[m//2]}
        # central_L1 sums over ALL h at n=m.
        assert np.all(o['mask_TV']<o['joint_TV']+1e-9)
        assert np.all(o['joint_TV']<o['clipped_L1']+timeout+1e-9)
        results.update({label+"_"+x:y for x,y in o.items()})
    return results

def work(row):
    m,k,v,ns,part,seed=row
    C=constants(m,k,v)
    batch=max(1,min(64,6000//2**m))
    records=[]
    for t in range(0,ns,batch):
        records.append(sample(C,[seed,part,t,m,k],min(ns-t,batch)))
    return {x:np.concatenate([a[x] for a in records]) for x in records[0]}

def main():
    small='--quick' in sys.argv
    dense='--dense' in sys.argv
    jobs=2 if small or dense else 4
    partcount=16 if not small else 1
    seed=4973201
    specs=[(2,4096),(4,4096),(6,3072),(8,2048),(10,1024),(12,640),(14,384)]
    wr=csv.writer(sys.stdout,lineterminator='\n')
    wr.writerow('m k nu circuits photon_cut R tail metric mean MCse min max'.split())
    with Pool(jobs) as pool:
        for m,nall in specs:
            for k,v in ([(m,2)] if dense else [(m,1),(m//2,2)]):
                t0=time.perf_counter()
                ns=nall if not small else 2
                obs=pool.map(work,[(m,k,v,ns//partcount,i,seed) for i in range(partcount)])
                C=constants(m,k,v)
                for name in obs[0]:
                    vals=np.concatenate([a[name] for a in obs])
                    wr.writerow([m,k,v,ns,2*C[5],C[-1],"%.9g"%C[7],name]+
                                ["%.10g"%s for s in (vals.mean(),vals.std(ddof=1)/np.sqrt(ns),min(vals),max(vals))])
                print("m",m,"k",k,"elapsed",round(time.perf_counter()-t0,3),file=sys.stderr,flush=True)
                sys.stdout.flush()
if __name__=="__main__": main()
