#!/usr/bin/env python3
"""Five vs eight marker tests including residual counts of order m."""
from eight_scaling import generate, factored
from markers import direct_value, marker_value, np
from math import comb
import argparse
import time
import resource


def test_small():
    # Check the two reference implementations, both marker options,
    # and every truncation through the full degree.
    examples = [(4,0,0),(4,0,4),(5,4,0),(6,2,4),(6,4,2),(4,4,4)]
    worst = 0.
    cases = 0
    for m,r,s in examples:
        B=m//2
        E,P,S,G,b,t,R,l=generate(m,B)
        true=direct_value(E,S,G,b,r,s)
        for d in range(r+s+1):
            ref={key:v for key,v in true.items() if sum(key)<=d}
            four=factored(t,R,l,r,s,d)
            five,_=marker_value(P,S,G,b,r,s,B,degree=d,fold=True)
            eight,_=marker_value(P,S,G,b,r,s,B,degree=d)
            for ans in (four,five,eight):
                assert ans.keys()==ref.keys()
                for k in ref:
                    worst=max(worst,abs(ref[k]-ans[k]))
            cases+=1
    assert worst<1.e-11
    print(f"# Occupation arrays and all three routes. {cases} cases, max abs error {worst:.5g}",flush=True)


def run(m,delta,eight_max):
    # Fixed ratio r/m=1/2. The two counts can differ by two.
    assert m%4==0 and m>=4
    r=m//2
    s=r+delta
    B=m//2
    d=2*((m.bit_length()-1)//2)
    E,P,S,G,b,t,R,l=generate(m,B)
    start=time.perf_counter()
    true=factored(t,R,l,r,s,d)
    ref_s=time.perf_counter()-start
    start=time.perf_counter()
    ans,slots=marker_value(P,S,G,b,r,s,B,degree=d,fold=True)
    marker_s=time.perf_counter()-start
    norm=max(abs(v) for v in true.values())
    error=max(abs(ans[k]-true[k]) for k in true)
    assert ans.keys()==true.keys() and norm>0
    assert error<1.e-10*norm,(m,r,s,d,norm,error,ans,true)
    second='NA,NA,NA'
    if m<=eight_max:
        start=time.perf_counter()
        orig,origslots=marker_value(P,S,G,b,r,s,B,degree=d)
        seconds=time.perf_counter()-start
        assert orig.keys()==true.keys()
        second_err=max(abs(orig[k]-ans[k]) for k in true)
        assert second_err<1.e-10*norm
        second=f'{origslots},{seconds:.4f},{second_err:.5g}'
    i,j=max(true)
    n8=(i+1)**2*(j+1)**2*(min(i,j)+1)**2*(1+r//2)*(1+s//2)
    n5=(2*i+1)*(2*j+1)*(min(i,j)+1)**2*(1+(r+s)//2)
    rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024
    print(f'{m},{B},{r},{s},{d},{len(true)},{comb(2*B+d,d)},{n5},{n8},{slots},{marker_s:.4f},{second},{ref_s:.4f},{error:.5g},{norm:.5g},{error/norm:.5g},{rss:.2f}',flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--sizes',type=int,nargs='+',default=[4,8,12,16,20,24,32])
    ap.add_argument('--delta',type=int,nargs='+',default=[0,2,-2])
    ap.add_argument('--eight-max',type=int,default=16)
    ap.add_argument('--no-small',action='store_true')
    args=ap.parse_args()
    lim=12*2**30
    soft,hard=resource.getrlimit(resource.RLIMIT_AS)
    if soft<0 or soft>lim:
        resource.setrlimit(resource.RLIMIT_AS,(lim,hard))
    if not args.no_small:
        test_small()
    print('m,B,r,s,d,retained,direct,five_box,eight_box,five_peak,five_s,eight_peak,eight_s,eight_five_diff,ref_s,max_abs_err,max_ref,scaled_err,peak_rss_MiB',flush=True)
    for m in args.sizes:
        for delta in args.delta:
            run(m,delta,args.eight_max)

