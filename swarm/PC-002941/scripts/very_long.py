"""Coherent field and intensity through very long random stacks.
Eight-row products are cached for each possible initial and new bit string.
No input bit patterns are recycled. Use --small for a quick smoke test.
"""
import argparse
import csv
import numpy as np
from numba import njit
from multipole import row
from line_samples import loss,product
from stack_samples import small_prediction,tables,press,makefix

def group(T):
    R=(len(T)-1)//2
    mask=(1<<(2*R+1))-1
    c=np.arange(1<<(2*R+8))
    table=np.broadcast_to(np.eye(2),(len(c),2,2)).copy()
    for j in range(7,-1,-1):
        table=T[0,(c>>j)&mask].reshape((-1,2,2))@table
    table/=np.sqrt(np.linalg.det(table))[:,None,None]
    first=np.zeros((1<<(3*R),4))
    last=np.zeros_like(first)
    for t in range(len(first)):
        word=np.array([(t>>j)&mask for j in range(R-1,-1,-1)])
        first[t]=makefix(word,T,0,0)
        last[t]=makefix(word,T,R-1,1)
    return np.ascontiguousarray(table.reshape((-1,4))),first,last

@njit(cache=False)
def carry(data,m0,T,state,mask):
    a,b,c,d=m0
    for byte in data:
        state=(state<<8)+byte
        A,B,C,D=T[state]
        state=state&mask
        a,b,c,d=A*a+B*c,A*b+B*d,C*a+D*c,C*b+D*d
    return (a,b,c,d),state

def products(seed,levels,mu,T,first,last,R=3,test_orig=None):
    rng=np.random.default_rng(seed)
    mask=(1<<(2*R))-1
    state=int(rng.integers(mask+1))
    idx0=state
    m=(1.,0.,0.,1.)
    start=None
    n=0
    tab=[]
    for power in levels:
        target=1<<power
        while n<target:
            count=min(2**21,(target-n)//8)
            data=rng.integers(0,256,count,dtype=np.uint8)
            if start is None:
                start=first[(state<<R)+(int(data[0])>>(8-R))]
            m,state=carry(data,m,T,state,mask)
            n+=8*count
        idxlast=(int(data[-2])<<8)+int(data[-1])
        end=last[idxlast&((1<<(3*R))-1)]
        vac=product(end,product(m,start))
        lm=loss(m,mu,0.)
        lv=loss(vac,1.,0.)
        t0=2/complex(vac[0]+vac[3],vac[2]-vac[1])
        # Use log1p formula for power to avoid spurious growth of order N*eps_machine.
        norm=abs(t0)*np.exp(lv)
        assert np.isfinite(norm) and abs(norm-1.)<1.e-5,norm
        t=t0/norm
        tab.append((lm,lv,abs(t)**2,t.real,t.imag,norm-1.))
        if test_orig is not None:
            assert n==8*count
            bb=np.r_[np.unpackbits(np.array([idx0],dtype='u1'))[-2*R:],np.unpackbits(data)]
            other=press(bb,test_orig,mu,power-7)[-1]
            other[:2]*=n
            err=np.max(abs(other-np.array(tab[-1])[:5]))
            print('eight-row vs ungrouped absolute error at',n,err)
            assert err<1.e-9
    return np.array(tab)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--d',type=int,required=True,choices=(2,3))
    p.add_argument('--small',action='store_true')
    p.add_argument('--save')
    p.add_argument('--seeds',type=int,default=384)
    a=p.parse_args()
    d=a.d
    k=.28 if d==2 else .56
    maxpower=28 if d==2 else 31
    lam=7.
    r=.226
    reps=a.seeds
    if a.small:
        reps=4
        maxpower=23
    levels=list(range(maxpower-9,maxpower+1))
    base=29411000+5000*d
    print('E-wave d,k,lambda,r',d,k,lam,r,'seeds',reps,'base',base,'largest N',2**maxpower)
    L,g,H,R=8,12,3,3
    rows,P=row(d,r,k,lam,L,g,H,'E')
    table,det=tables(rows,P,R)
    mu,theta,diag=small_prediction(table[0])
    print('L,g,H,R',L,g,H,R,'mu',mu,'theta',theta,'diagnostic',diag)
    T,first,last=group(table)
    products(base-1,[16],mu,T,first,last,R,test_orig=table)
    results=[]
    for i in range(reps):
        v=products(base+i,levels,mu,T,first,last,R)
        results.append(v)
        if (i+1)%32==0:
            print('completed',i+1,'running mean last log loss',np.mean(np.stack(results)[:,-1,1]),flush=True)
    A=np.stack(results)
    print('max relative amplitude renormalization',np.max(abs(A[:,:,-1])))
    avg=A.mean(axis=0)
    se=A.std(axis=0,ddof=1)/np.sqrt(reps)
    print('Rows, matched loss per row, s.e., vacuum loss per row, s.e., power, s.e., |mean t|, complex s.e.')
    summary=[]
    for pw,x,z in zip(levels,avg,se):
        n=1<<pw
        amp=np.hypot(x[3],x[4])
        amps=np.hypot(z[3],z[4])
        print('%11d %.7g %.3g %.7g %.3g %.7g %.3g %.7g %.3g'%(
               n,x[0]/n,z[0]/n,x[1]/n,z[1]/n,x[2],z[2],amp,amps))
        summary.append([n]+list(x)+list(z)+[amp,amps])
        assert amp**2<=x[2]+1.e-10 and 0.<=x[2]<=1.
    if a.save:
        fields=['log_matched','log_vacuum','power','real_t','imag_t','normalization_error']
        with open(a.save+'_summary.csv','w',newline='') as f:
            w=csv.writer(f)
            w.writerow(['cells']+fields+['se_'+u for u in fields]+['amp','se_complex'])
            w.writerows(summary)
        with open(a.save+'_raw.csv','w',newline='') as f:
            w=csv.writer(f)
            w.writerow(['seed','cells']+fields)
            for i,res in enumerate(results):
                for level,t in zip(levels,res):
                    w.writerow([base+i,2**level]+list(t))
    print('Flux and normalization checks passed.')
if __name__=='__main__':main()
