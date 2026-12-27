"""Independent-batch quarter-word recombination for long normal stacks.
Averaging all combinations of independent quarter words is unbiased for
the truncated transfer model. Errors use the independent batches only.
"""
from pathlib import Path
import numpy as np
from numba import njit
import argparse,math,csv
from scipy.integrate import quad_vec
from multipole import row
from very_long import group,carry
from stack_samples import small_prediction,tables,press
from line_samples import product,loss
from kinetic import word_sum
from check_coherent import rho,coefficients,response

fields='loss amp power power2 power3 power4 re im gt001 gt01 gt05'.split()

@njit(cache=False)
def cartesian(A,B,C,D,ia,ib,ic):
    n=len(A)
    out=np.zeros(11)
    norm=0.
    for i in range(n):
        for j in range(n):
            ab=product(B[j,ia[i]],A[i])
            for k in range(n):
                abc=product(C[k,ib[j]],ab)
                for l in range(n):
                    a=product(D[l,ic[k]],abc)
                    y=loss(a,1.,0.)
                    amp=math.exp(-y)
                    t=2./complex(a[0]+a[3],a[2]-a[1])
                    norm=max(norm,abs(abs(t)/amp-1.))
                    t*=amp/abs(t)
                    p=amp**2
                    out[0]+=y
                    out[1]+=amp
                    out[2]+=p
                    out[3]+=p*p
                    out[4]+=p**3
                    out[5]+=p**4
                    out[6]+=t.real
                    out[7]+=t.imag
                    out[8]+=1. if p>.01 else 0.
                    out[9]+=1. if p>.1 else 0.
                    out[10]+=1. if p>.5 else 0.
    return out/n**4,norm

def one(seed,blocks,N,T,first,last,check=None):
    rng=np.random.default_rng(seed)
    M=np.zeros((4,blocks,64,2,2))
    state=np.zeros((4,blocks),dtype=np.int64)
    A=np.zeros((blocks,4))
    base=np.arange(64,dtype=int)*256
    if check is not None:bb=[]
    for r in range(4):
        for j in range(blocks):
            start=int(rng.integers(64))
            i=0
            v=(1.,0.,0.,1.)
            m=N//32 # bytes per quarter
            while i<m:
                u=rng.integers(0,256,min(2**20,m-i),dtype=np.uint8)
                if check is not None:
                    if r==0:bb.append(np.unpackbits(np.uint8(start))[-6:])
                    bb.append(np.unpackbits(u))
                if not i:
                    byte=int(u[0])
                    s=byte&63
                    moves=u[1:]
                else:moves=u
                v,s=carry(moves,v,T,s,63)
                i+=len(u)
            state[r,j]=s
            V=np.array(v).reshape(2,2)
            if r==3:
                end=last[((int(u[-2])<<8)+int(u[-1]))&511]
                V=end.reshape(2,2)@V
            M[r,j]=V@T[base+byte].reshape(64,2,2)
            if r==0:
                lead=first[(start<<3)+(byte>>5)]
                A[j]=product(M[r,j,start].ravel(),lead)
    q=M.reshape(4,blocks,64,4)
    values,er=cartesian(A,q[1],q[2],q[3],state[0],state[1],state[2])
    assert er<1.e-5
    if check is not None:
        assert blocks==1
        direct=press(np.concatenate(bb),check,1.,round(math.log2(N))-7)[-1]
        err=np.max(abs(direct[[1,2,3,4]]*[N,1.,1.,1.]-values[[0,2,6,7]]))
        print('quarter-word vs ungrouped absolute difference',err)
        assert err<1e-8
    return np.r_[values,er]

def moments(L,D,phase,mu):
    def inn(u):
        alg=2*rho(u)*np.exp(-.5*(1+u*u)*L)
        a=abs(coefficients(u,mu)[:48])**2
        j=np.arange(1,len(a))
        F=alg*(a[0]+2*a[1:]@(np.exp(-2*j*j*(L+D))*np.cos(2*j*phase)))
        h=np.arange(1,4)
        return F*np.cumprod(np.r_[1,((2*h-1)**2+u*u)/(4*h*h)])
    z=quad_vec(inn,0,35.,epsabs=1e-11)[0]
    assert abs(z[0]-response(L,D,phase,mu)[1])<1e-10
    return z

def main(args):
    d=args.d
    k=.28 if d==2 else .56
    N=2**(28 if d==2 else 31)
    blocks=args.blocks
    batches=args.batches if args.batches else (64 if d==2 else 32)
    if args.small:N=2**21;blocks=4;batches=3
    base=29416800+1000*d
    print('d,k,N,blocks,batches, seed base',d,k,N,blocks,batches,base)
    L,g,H,R=8,12,3,3
    rows,P=row(d,.226,k,7.,L,g,H,'E')
    tt,_=tables(rows,P,R)
    m,th,diag=small_prediction(tt[0])
    T,first,last=group(tt)
    a,b,c,e=tt[0].T
    h=((a+e+1j*(m*b-c/m))*.5*np.exp(-1j*th)).imag
    be=(a-e-1j*(m*b+c/m))*.5*np.exp(-1j*th)
    Q=word_sum(be,th)
    D=2*word_sum(h,0.).real
    phase=N*(th-Q.imag)
    mom=moments(N*Q.real,N*D,phase,m)
    print('kinetic L, P moments 1-4',N*Q.real,mom)
    one(base-1,1,2**17,T,first,last,check=tt)
    names=fields+['norm_error']
    results=[]
    fpath=args.data/f'recombine_{d}.csv'
    if args.resume and fpath.is_file():
        with fpath.open('r') as f:
            for r in list(csv.reader(f))[1:]:
                assert int(r[0])==base+len(results)
                results.append(np.array(r[1:],float))
    with fpath.open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['seed']+names)
        for i in range(batches):
            if i>=len(results):
                results.append(one(base+i,blocks,N,T,first,last))
            w.writerow([base+i]+list(results[i]))
            f.flush()
            if (i+1)%4==0:
                print('completed, mean loss, mean power',i+1,*np.mean(results[:i+1],axis=0)[[0,2]],flush=True)
    z=np.stack(results)
    avg,se=z.mean(0),z.std(0,ddof=1)/np.sqrt(len(z))
    print('max relative amplitude renormalization',z[:,-1].max())
    for j,u in enumerate(fields):
        print(u,avg[j],se[j],('diff / se = %.4g'%((avg[j]-mom[j-2])/se[j])) if 2<=j<=5 else '')
    # Sampling error diagnostic for 384 independent whole words at same N
    s=np.sqrt((avg[3]-avg[2]**2)/384)
    print('predicted rms over 384 independent words from these moments',s)
    summary=args.data/('very_long_%d_summary.csv'%d)
    if summary.is_file() and not args.small:
        a=np.genfromtxt(summary,delimiter=',',names=True)[-1]
        print('384-sample difference in predicted rms', (a['power']-avg[2])/s)
    print('sample counts per batch are correlated, independent batches',batches)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--d',type=int,choices=[2,3],required=True)
    ap.add_argument('--blocks',type=int,default=32)
    ap.add_argument('--batches',type=int)
    ap.add_argument('--resume',action='store_true')
    ap.add_argument('--small',action='store_true')
    ap.add_argument('--data',type=Path,default=Path('data'))
    main(ap.parse_args())
