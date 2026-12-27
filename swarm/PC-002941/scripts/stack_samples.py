"""Large-sample transfer calculation for normal incidence on random rows.
All numerical errors are empirical. Launch from submission/ with
python3 scripts/stack_samples.py --save data/stack
"""
import argparse
import csv
import itertools
import math
import numpy as np
from numba import njit
from multipole import row,static_table
from stack import (volume,windows,step,combined,empty,scaled_coefficient,
                   series_coeff)
from line_samples import product,loss

def tables(rows,P,R):
    """Stationary central cell and the near-boundary cells with vacuum tails.
    Table 0 is stationary. Table 1+h lacks h+1 neighbors on the left,
    table 1+R+h lacks h+1 on the right. The ignored bits remain in the index.
    """
    bulk,det=windows(rows,P,R)
    out=np.empty((2*R+1,len(bulk),2,2))
    out[0]=bulk
    for m in range(1,R+1):
        n=2*R+1-m
        tmp=np.empty((2**n,2,2))
        for i,b in enumerate(itertools.product((0,1),repeat=n)):
            if b[R-m]!=0:continue
            A=step(combined(rows,b[:R-m]),rows[0],combined(rows,b[R-m+1:]),P)
            assert np.linalg.det(A)>0
            tmp[i]=tmp[-1-i]=A/np.sqrt(np.linalg.det(A))
        out[m]=np.tile(tmp,(2**m,1,1))
        rev=np.arange(len(bulk)).reshape((2,)*(2*R+1)).T.ravel()
        out[R+m]=out[m,rev,::-1,::-1].transpose(0,2,1)
        # Conjugate the inverse by diag(1,-1), using unit determinant.
    return out.reshape((2*R+1,len(bulk),4)),det

def small_prediction(bulk):
    """2nd-order response in the centered transfer fluctuation (a diagnostic)."""
    A=bulk.reshape(-1,2,2)
    m=A.mean(axis=0)
    assert abs(m[0,0]-m[1,1])<1.e-8
    assert m[0,1]*m[1,0]<0
    mu=np.sqrt(-m[1,0]/m[0,1])
    theta=np.angle(m[0,0]+1j*m[0,1]*mu)
    beta=.5*(A[:,0,0]-A[:,1,1]-1j*(mu*A[:,0,1]+A[:,1,0]/mu))
    n=int(round(np.log2(len(beta))))
    u=(beta-beta.mean()).reshape((2,)*n)
    value=np.mean(abs(u)**2)
    for i in range(1,n):
        z=u.mean(axis=tuple(range(n-i,n)))
        w=u.mean(axis=tuple(range(i)))
        value+=2*np.real(np.mean(z.conj()*w)*np.exp(2j*i*theta))
    return mu,theta,value/2

@njit(cache=False)
def inv(m):
    return (m[3],-m[1],-m[2],m[0])

@njit(cache=False)
def makefix(words,T,j,p):
    # Change first (or last) R matrices from padded to vacuum boundaries
    R=(len(T)-1)//2
    m=(1.,0.,0.,1.);v=m
    if p==1:
        for t in range(R):
            u=words[j-R+1+t]
            m=product(T[0,u],m)
            v=product(T[R+1+t,u],v)
        return product(v,inv(m))
    for t in range(R):
        u=words[j+t]
        m=product(T[0,u],m)
        v=product(T[R-t,u],v)
    return product(inv(m),v)

@njit(cache=False)
def press(bits,T,mu,L):
    """Carry dyadic blocks and their external vacuum corrections."""
    R=(len(T)-1)//2
    n=len(bits)-2*R
    words=np.zeros(n,np.int32)
    mask=T.shape[1]-1
    idx=0
    for t in range(2*R):
        idx=2*idx+bits[t]
    for j in range(n):
        idx=(2*idx+bits[j+2*R])&mask
        words[j]=idx
    step=256
    mats=np.zeros((L,4))
    logs=np.zeros(L)
    ans=np.zeros((L,5))
    for i in range(0,n,step):
        m=(1.,0.,0.,1.)
        for j in range(i,i+step):
            m=product(T[0,words[j]],m)
        h=(i//step)+1
        acc=0.
        last=makefix(words,T,i+step-1,1)
        for z in range(L):
            cells=step*(2**z)
            s=max(abs(m[0]),abs(m[1]),abs(m[2]),abs(m[3]))
            if s>1.e40:
                m=m[0]/s,m[1]/s,m[2]/s,m[3]/s
                acc+=math.log(s)
            first=makefix(words,T,i+step-cells,0)
            vac=product(last,product(m,first))
            ans[z,0]+=loss(m,mu,acc)
            ans[z,1]+=loss(vac,1.,acc)
            tt=2*math.exp(-acc)/complex(vac[0]+vac[3],vac[2]-vac[1])
            ans[z,2]+=cells*abs(tt)**2
            ans[z,3]+=cells*tt.real
            ans[z,4]+=cells*tt.imag
            if h%2:
                for u in range(4):mats[z,u]=m[u]
                logs[z]=acc
                break
            h=h//2
            m=product(m,mats[z])
            acc+=logs[z]
    return ans/n

def cases(test=False):
    for d in [2,3]:
        for pol in ['E','scalar']:
            for k in ([.28] if test else [.07,.14,.28,.56,.84]):
                yield 'low',d,pol,7.,k
            for lam in ([.08] if test else [.02,.04,.08,.16]):
                yield 'weak',d,pol,lam,1.17
    for d,pol,k in [(2,'E',2.25),(3,'E',2.25),(2,'scalar',2.625),(3,'scalar',2.125)]:
        yield 'strong',d,pol,40.,k

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--pow2',type=int,default=22)
    ap.add_argument('--seeds',type=int,default=16)
    ap.add_argument('--save')
    ap.add_argument('--test',action='store_true')
    args=ap.parse_args()
    assert 12<=args.pow2<=26 and args.seeds>=2
    p=args.pow2
    base_seed=29410220
    r=.226
    saved=[]
    means=[]
    print('N per seed',2**p,'seeds',args.seeds,'base seed',base_seed,'R_ball',r)
    rate={}
    for d in [2,3]:
        c,a,b=static_table(d,r,7.,7,11,5,2)
        val=scaled_coefficient(c)
        rate[d]=val/(8*(1.+np.mean(c)))
        print('static d=%d aligned %.10g alternating %.10g m2=%.10g S=%.10g rate/k²=%.10g'%(
            d,1+a,1+b,1+np.mean(c),val,rate[d]),flush=True)
    for tag,d,pol,lam,k in cases(args.test):
        strength=tag=='strong'
        L,g,H,R=(8,12,3,3) if strength else (6,10,3,2)
        if tag=='low':
            if pol=='E':
                pred=rate[d]*k*k
            else:
                h=series_coeff(d,r,0.,pol)
                pred=lam**4*k**6*(h@h)/(2*(1.+lam*volume(d,r)))
        elif tag=='weak':
            s=series_coeff(d,r,k,pol)
            pred=lam**4*k*k*(s@s)/2
        else:
            pred=0.
        rows,P=row(d,r,k,lam,L,g,H,pol)
        T,det=tables(rows,P,R)
        mu,theta,diag=small_prediction(T[0])
        print(f'\n{tag} d={d} {pol} k={k:.6g} lambda={lam:.6g} L,g,H,R={L},{g},{H},{R} mu={mu:.8g} theta={theta:.9g}',flush=True)
        print('  predicted %.9g table-diagnostic %.9g unnormalized determinant range %.9g %.9g'%(
             pred,diag,min(det),max(det)))
        allres=[]
        for i in range(args.seeds):
            seed=base_seed+i
            rng=np.random.default_rng(seed)
            bits=rng.integers(0,2,2**p+2*R,dtype=np.int8)
            ret=press(bits,T,mu,p-7)
            lengths=2**np.arange(8,p+1)
            allres.append(ret)
            for n,t in zip(lengths,ret):
                saved.append([seed,tag,d,pol,lam,k,L,g,H,R,mu,theta,pred,diag,n]+list(t))
            assert np.min(ret[:,:2])>=-1.e-12 and np.max(ret[:,2])<=1.+1.e-6
        A=np.stack(allres)
        a=A.mean(axis=0)
        se=A.std(axis=0,ddof=1)/np.sqrt(len(A))
        print(' Lblock  matched      s.e.      vacuum       s.e.      power     |coherent|   matched/(pred or diagnostic)')
        for n,t,s in zip(lengths,a,se):
            amp=abs(t[3]+1j*t[4])
            ampse=np.hypot(s[3],s[4])
            ratio=t[0]/(pred or diag)
            assert amp**2<=t[2]+1.e-9
            if int(np.log2(n)) in [8,10,12,14,16,18,20,22,24,p]:
                print(f'{n:7d} {t[0]:.6g} {s[0]:.3g} {t[1]:.6g} {s[1]:.3g} {t[2]:.7g} {amp:.7g} {ratio:.6g}')
            means.append([tag,d,pol,lam,k,L,g,H,R,mu,theta,pred,diag,n]+list(t)+list(s)+[amp,ampse,ratio])
    if args.save:
        cols=['kind','d','pol','lambda','k','L','g','H','R','mu','theta','pred','diagnostic','cells']
        obs=['matched','vacuum','power','real_t','imag_t']
        with open(str(args.save)+'_raw.csv','w',newline='') as f:
            w=csv.writer(f)
            w.writerow(['seed']+cols+obs)
            w.writerows(saved)
        with open(str(args.save)+'_summary.csv','w',newline='') as f:
            w=csv.writer(f)
            w.writerow(cols+obs+['se_'+t for t in obs]+['amp','se_complex','ratio'])
            w.writerows(means)
    print('Flux and amplitude checks passed.')
if __name__=='__main__':main()
