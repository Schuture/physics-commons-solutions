#!/usr/bin/env python3
"""Eight-marker timings on non-coordinate subspaces at growing degree.

A test family admits an independent factorization after changing to an
adapted basis. The marker calculation gets only dense ambient matrices.
No subspace basis is supplied to the algorithm under test.
"""
from markers import marker_value, direct_value, gaussian_coeff
import numpy as np
from math import factorial as fac, comb
import resource
import argparse
import time


def generate(m, B):
    rng=np.random.default_rng(9091+m)
    def c(*dims):
        return (rng.normal(size=dims)+1j*rng.normal(size=dims))*0.23
    E=np.linalg.qr(c(m,B))[0]
    P=E@E.conj().T
    modes=c(B)
    S=(E*modes)@E.T
    G=np.zeros((2*B,2*B),complex)
    b=c(2*B)
    for l in range(B):
        pick=[l,B+l]
        A=c(2,2)
        G[np.ix_(pick,pick)]=(A+A.T)*0.5
    K=np.zeros((2*B,2*m),complex)
    K[:B,:m]=E.conj().T
    K[B:,m:]=E.T
    return E,P,S,K.T@G@K,K.T@b,modes,G,b


def factored(modes,G,b,r,s,degree=None):
    """Reference. Use mode-local occupied coefficients, summing by four
    counts. The total remaining Z and Y orders are u,v. The input has
    p paired lowerings including the initial trace contraction and the
    measurement q lowerings. Global multiplicities are restored at the end.
    """
    B=len(modes)
    D=min(r,s)
    targets = [(r-l,s-l) for l in range(D+1)
               if degree is None or r+s-2*l <= degree]
    if not targets:
        return {}
    imax,jmax=targets[0]
    shape=(imax+1,jmax+1,D+1,min(imax,jmax)+1)
    dp=np.zeros(shape,complex)
    dp[0,0,0,0]=1
    for mode,t in enumerate(modes):
        def a(x):
            return (t/2)**(x//2)/fac(x//2) if x%2==0 else 0
        pick=[mode,mode+B]
        get=gaussian_coeff(G[np.ix_(pick,pick)],b[pick])
        out=np.zeros_like(dp)
        for u in range(imax+1):
            for v in range(jmax+1):
                for p in range(1+min(r-u,s-v)):
                    # Conjugate input times residual Fischer factorials.
                    start=a(u+p)*a(v+p).conjugate()*fac(u+p)*fac(v+p)/fac(p)
                    if start == 0:
                        continue
                    for q in range(1+min(imax-u,jmax-v)):
                        value=(start*get((u+q,v+q))*fac(u+q)*fac(v+q)
                               /(fac(u)*fac(v)*fac(q)))
                        key=(u,v,p,q)
                        src=tuple(slice(0,n-c) for n,c in zip(shape,key))
                        dst=tuple(slice(c,n) for n,c in zip(shape,key))
                        out[dst]+=value*dp[src]
        dp=out
    z={}
    for i,j in targets:
        l=r-i
        weight=1.0
        val=0j
        for q in range(min(i,j)+1):
            val+=weight*(fac(l+q)//fac(l))*fac(q)*dp[i-q,j-q,l+q,q]
            if q<min(i,j):
                weight/=-(q+1)*(B+i+j-q-2)
        z[i,j]=val
    return z


def run(m):
    B=m//2
    d=2*(m.bit_length()-1)
    r=2*((d+2)//4)
    s=d-r
    if m in (8,40):
        r,s=s,r
    E,P,S,G,b,diag,T,h=generate(m,B)
    start=time.perf_counter()
    ref=factored(diag,T,h,r,s)
    ref_s=time.perf_counter()-start
    if B<=4:
        test=direct_value(E,S,G,b,r,s)
        assert max(abs(ref[k]-test[k]) for k in test)<1e-10
    start=time.perf_counter()
    out,slots=marker_value(P,S,G,b,r,s,B)
    seconds=time.perf_counter()-start
    err = max(abs(out[k]-ref[k]) for k in ref)
    scale=max(abs(val) for val in ref.values())
    assert scale>1e-10
    assert err<1.e-10*max(1.,scale), (m,r,s,err,scale)
    # Sum of entries in a naive array through total degree d in 2B source variables.
    naive=comb(2*B+d,d)
    peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024
    print(f'{m},{B},{r},{s},{d},{naive},{slots},{seconds:.5f},{ref_s:.5f},{err:.4g},{scale:.4g},{peak:.2f}',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--sizes',type=int,nargs='+',default=[4,8,12,16,24,32])
    opts=parser.parse_args()
    # Keep the test below the job memory limit even if extended.
    lim=14*2**30
    soft,hard=resource.getrlimit(resource.RLIMIT_AS)
    if soft<0 or soft>lim:
        resource.setrlimit(resource.RLIMIT_AS,(lim,hard))
    print('m,B,r,s,d,ambient_subspace_indices,peak_power_slots,marker_s,factored_s,max_abs_error,max_reference,peak_rss_MiB')
    for m in opts.sizes:
        run(m)

