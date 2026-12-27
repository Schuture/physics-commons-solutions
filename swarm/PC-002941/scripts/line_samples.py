"""Large periodic, exactly projected dimer samples and exact block transfers.

From the submission directory run
python3 scripts/line_samples.py --save data/line
The power transmission of blocks uses host or matched lossless leads.  Blocks are
cut from one period, never repeated. Seed variation is the uncertainty unit.
"""
import argparse
import csv
import math
from pathlib import Path
import numpy as np
from numba import njit
from stealth import cells,lattice,spec,pY

@njit(cache=False)
def product(a,b):
    return (a[0]*b[0]+a[1]*b[2], a[0]*b[1]+a[1]*b[3],
            a[2]*b[0]+a[3]*b[2], a[2]*b[1]+a[3]*b[3])

@njit(cache=False)
def host(k,x):
    t=math.cos(k*x)
    u=math.sin(k*x)
    return (t,u/k,-k*u,t)

@njit(cache=False)
def turn(a,c,b,k,v):
    x=.5-.5*b-a
    return product(host(k,x-c),product(v,product(host(k,2*a-b),product(v,host(k,x+c)))))

def inc(k,b,W):
    if b==0:
        return (1.,0.,W,1.)
    z=k*k-W/b
    if z>0:
        return host(np.sqrt(z),b)
    raise ValueError("need internal propagating wavenumber")

@njit(cache=False)
def loss(M,mu,logscale):
    # SU(1,1) identity to avoid catastrophic loss of small reflected powers.
    # beta=(M11-M22-i(mu M12 + M21/mu))/2
    if logscale==0:
        return .5*math.log1p(.25*((M[0]-M[3])**2+(mu*M[1]+M[2]/mu)**2))
    return logscale+.5*math.log(.25*((M[0]+M[3])**2+(mu*M[1]-M[2]/mu)**2))

@njit(cache=False)
def runs(a,c,b,k,v,mu,L):
    # Three simultaneous dyadic forests of blocks would be slow.
    # Carry the two-by-two product of completed equal sized blocks upwards.
    step=256
    mats=np.zeros((L,4))
    logs=np.zeros(L)
    ans=np.zeros((L,2))
    for i in range(0,a.size,step):
        m=(1.,0.,0.,1.)
        for j in range(i,i+step):
            m=product(turn(a[j],c[j],b,k,v),m)
        h=(i//step)+1
        acc=0.
        for z in range(L):
            s=max(abs(m[0]),abs(m[1]),abs(m[2]),abs(m[3]))
            if s>1.e40:
                m=m[0]/s,m[1]/s,m[2]/s,m[3]/s
                acc+=math.log(s)
            ans[z,0]+=loss(m,mu,acc)
            ans[z,1]+=loss(m,k,acc)
            if h%2:
                for u in range(4):mats[z,u]=m[u]
                logs[z]=acc
                break
            h=h//2
            m=product(m,mats[z])
            acc+=logs[z]
    return ans/a.size

@njit(cache=False)
def Bquadrature(a,c,b,p,nodes,weights):
    bb=np.empty(a.size,np.complex128)
    for i in range(a.size):
        s=.5+c[i]-a[i]
        u=.5+c[i]+a[i]
        l=(0.,s-b/2,s+b/2,u-b/2,u+b/2)
        h=(s-b/2,b,2*a[i]-b,b,1.-u-b/2)
        v=(0.,-2*s+b,1.-2*s-b,1.-2*u+b,2.-2*u-b)
        r=0j
        for j in range(5):
            if h[j]>0:
                dF=-2*h[j]+(j%2)
                for t,w in zip(nodes,weights):
                    x=l[j]+h[j]*t
                    F=v[j]+t*dF
                    r+=w*h[j]*F*F*complex(math.cos(2*p*x),-math.sin(2*p*x))
        bb[i]=.5j*r
    return bb

def spectrum(a,c,b,p,test=False):
    # Control variate subtract the same empirical covariance for
    # B_ref=-i e^-ip A then add its exact ensemble value, independently at each lag.
    nodes,weights=np.polynomial.legendre.leggauss(7)
    B=Bquadrature(a,c,b,p,(1.+nodes)/2,weights/2)
    if test:
        er=np.max(abs(B[:64]-pY(a[:64],c[:64],b,p)))
        assert er<3.e-15,er
    ref=-1j*np.exp(-1j*p)*a
    return [spec(B,2*p,l)-spec(ref,2*p,l)+.01**2/12 for l in (8,24)]

def cases():
    k=.36
    for w in (.001,.002,.004,.008,.016,.032,-.008,-.032):
        yield "point",k,0.,w,0.
    for lam in (.5,1.,2.,4.,8.,16.,32.):
        yield "slab",k,.01,-.01*k*k*lam,lam
    for p in (.055,.08,.12,.18,.27,.405,.48):
        lam=100.
        k0=p/np.sqrt(1.+.02*lam)
        yield "low",k0,.01,-.01*k0*k0*lam,lam
    # Well outside the proposed small-scattering regime. For comparison.
    for lam in (1100.,1450.):
        yield "strong",k,.01,-.01*k*k*lam,lam
    for w in (.5,1.):
        yield "strong",np.sqrt(.35**2+2*w),0.,w,0.

def direct(a,c):
    n=len(a)
    indices=np.r_[1,37,int(.075*n),int(n/(2*np.pi)),int(.19*n),int(.38*n),int(.49*n)]
    y=np.arange(n,dtype=np.int64)
    ans=[]
    for j in indices:
        q=2*np.pi*j/n
        phase=2*np.pi*((j*y)%n)/n
        amp=np.sum(np.cos(q*a)*np.exp(-1j*(q*c+phase)))
        ans.append(2*abs(amp)**2/n)
    assert max(ans[:4])<1.e-19
    return ans

def sample(seed,pow2,save=True):
    n=2**pow2
    rng=np.random.default_rng(seed)
    a=rng.uniform(.01,.02,n)
    c,nit,err=lattice(a,order=10,return_info=True)
    if save:
        gap=direct(a,c)
        print(f'seed={seed} N={n} iterations={nit} final={err:.3g} max|c|={max(abs(c)):.4g}'
              f' S(q) four gap max={max(gap[:4]):.4g} outside={gap[4]:.4g},{gap[5]:.4g},{gap[6]:.4g}',flush=True)
    n0=min(n,2**16)
    s0=spectrum(a[:n0],c[:n0],.01,0.,True)[-1]
    series=[]
    for kind,k,b,W,lam in cases():
        mu0=cells(.015,0.,b,k*k,W).real
        mu=np.sqrt(-mu0[1,0]/mu0[0,1])
        v=inc(k,b,W)
        p=np.sqrt(k*k-2*W)
        pred=pred2=pred0=0.
        sp=sp2=0.
        if kind!='strong':
            sp2,sp=spectrum(a[:n0],c[:n0],b,p,True)
            pred=W**4/(2*p*p)*sp
            pred2=W**4/(2*p*p)*sp2
            if kind=='low':
                pred0=W**4/(2*p*p)*s0
        expected=cells(a[:16],c[:16],b,k*k,W).real
        ss=np.stack([turn(x,y,b,k,v) for x,y in zip(a[:16],c[:16])]).reshape(-1,2,2)
        assert np.max(abs(ss-expected))<1.e-13
        block=runs(a,c,b,k,v,mu,pow2-7)
        mask=np.isin(np.arange(8,pow2+1),[8,10,12,14,16,18,pow2])
        series.append((kind,k,b,W,lam,p,mu,pred,pred2,pred0,sp,block[mask]))
    return series

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--pow2',type=int,default=20)
    ap.add_argument('--seeds',type=int,default=16)
    ap.add_argument('--save')
    args=ap.parse_args()
    assert args.pow2>=12 and args.seeds>=2
    base_seed=29410110
    p=args.pow2
    lengths=[2**i for i in range(8,p+1) if i in [8,10,12,14,16,18,p]]
    print('Matched and host log amplitude loss per cell in disjoint blocks')
    print('Per-seed lengths',lengths)
    results=[]
    for seed in range(base_seed,base_seed+args.seeds):
        results.append(sample(seed,p))
    if args.save:
        with open(str(args.save)+'_raw.csv','w',newline='') as f:
            w=csv.writer(f)
            w.writerow(['seed','kind','k','b','W','lambda','p','mu','pred','pred_lag8','pred_low','S_B','cells','matched','host'])
            for i,rows in enumerate(results):
                for row in rows:
                    for L,t in zip(lengths,row[-1]):
                        w.writerow([base_seed+i]+list(row[:-1])+[L]+list(t))
    means=[]
    for col in zip(*results):
        name,k,b,W,lam,p,mu=col[0][:7]
        pred,pshort,plow,sp=np.mean([row[7:11] for row in col],axis=0)
        blocks=np.stack([row[-1] for row in col])
        a=blocks.mean(axis=0)
        se=blocks.std(axis=0,ddof=1)/np.sqrt(len(blocks))
        print(f'\n{name} k={k:.8g} p={p:.8g} W={W:.8g} b={b:g} lambda={lam:g} mu={mu:.9g}')
        if pred:
            print(f'leading (p)={pred:.8g} S_B={sp:.9g} lag8/lag24={pshort/pred:.6g}',end='')
            if plow:
                print(f' leading k^6={plow:.9g}',end='')
            print()
        print('cells       matched       s.e.         host          s.e.       matched/pred(p)')
        for L,(x,y),(dx,dy) in zip(lengths,a,se):
            ratio=x/pred if pred else None
            extra=f'  {ratio:.6f}' if ratio is not None else ''
            print(f'{L:7}  {x:13.6g} {dx:11.4g} {y:13.6g} {dy:11.4g} {extra}')
            means.append((name,k,b,W,lam,p,mu,pred,pshort,plow,sp,L,x,dx,y,dy,ratio))
    if args.save:
        with open(str(args.save)+'_summary.csv','w',newline='') as f:
            w=csv.writer(f)
            w.writerow(['kind','k','b','W','lambda','p','mu','pred','pred_lag8','pred_low','S_B',
                        'cells','matched','se','host','se_host','ratio'])
            w.writerows(means)
    print('All large sample transfer and quadrature checks passed.')
if __name__=='__main__':main()
