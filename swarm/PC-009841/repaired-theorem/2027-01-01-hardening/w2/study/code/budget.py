#!/usr/bin/env python3
"""Integer choices in the W2 bounds, conditional on supplied majorants.

This is NOT a calibration of the physical estimates. No inference about
the validity threshold follows by putting a small number in --C. It
calculates exponents and one illustrative input budget, not a sampler.
"""
import argparse
from fractions import Fraction as Q
import json
from math import comb, isqrt, ceil, floor


def ilogup(n):
    assert n >= 1
    return (n-1).bit_length()


def w11_exponents(D1,C):
    """Assume upper constants <= C and positive losses >= 1/C
    after the changes of constants in W9/W11/W11a."""
    assert C>=10 and D1>=1
    K0 = 1+isqrt(C*(D1+C+6))
    P0 = 1+K0*K0
    L1 = C*P0
    A1 = L1+2*D1+20

    def radii(Z):
        t1sq=C*(A1+C*(Z+3)+5)
        t2sq=C*(A1+C*(Z+4+t1sq)+5)
        t3=2*(1+isqrt(t2sq))+1
        # log 2 > 1/2.
        cut=1+2*(A1+C*(Z+5+t1sq+4*t3*t3)+5)
        return t1sq,t2sq,t3,cut
    pair=radii(P0)
    K2=pair[-1]
    harm=radii(P0+K2+2)
    K3=max(K2+3,harm[-1])
    F0=C*(P0+K3+1)
    L2=L1+F0
    F=2*F0+C
    A=L2+D1+C+20
    k0=ceil(Q(25*(F0+A+2),2))
    K=50*(F0+A+2)
    ni=F+2*A+5
    no=L1+2*D1+17
    # Uses the alternative truncation-square clipping argument.
    Cb=L1+D1+7
    C2=Cb+3
    vals=locals()
    report={k:vals[k] for k in ('D1','C','K0','P0','L1','A1','pair','harm','K2','K3',
                                  'F0','L2','F','A','k0','K','ni','no','Cb','C2')}
    report.update({'sampled_single_vector_arithmetic':60+ni+no+k0,
                   'sampled_sequential_m_degree':3200+2*(k0+ni+no),
                   'deterministic_sequential_m_degree':3200+2*k0,
                   'sampled_W11b_five_single_vector_arithmetic':7+ni+no+k0,
                   'sampled_W11b_five_single_vector_indexed_bits':31+ni+no+k0,
                   'deterministic_W11b_five_single_vector_indexed_bits':53+k0,
                   'sampled_W11b_sequential_m_degree':240+2*(k0+ni+no),
                   'deterministic_W11b_sequential_m_degree':240+2*k0,
                   'adaptive_mixed_upper_sampled':2*(3200+8*(K+1)+4*(ni+no)+20),
                   'adaptive_mixed_upper_deterministic':2*(3200+8*(K+1)+20),
                   'adaptive_W11b_mixed_upper_sampled':2*(240+8*(K+1)+4*(ni+no)+20),
                   'adaptive_W11b_mixed_upper_deterministic':2*(240+8*(K+1)+20)})
    assert Q(2*(k0+1),25) > F0+A+1
    assert K0**2>C*(D1+C+6)
    return report


def chain_degree(a,xi):
    eta=min(min(Q(1,8),xi)/2,Q(1,24))
    j=floor((2*a+8)/eta)+1
    assert eta*(j+1)>2*a+8
    return {"eta":str(eta),"j":j,"sequential_degree_m":800*(j+1)+8*a}


def inputs(m,k,nu_min,nu_max,v,tol):
    """Outer precision and fallback using a dyadic inner v."""
    assert 0<tol<1 and 0<nu_min<=v<=nu_max and 1<=k<=m
    assert v.denominator.bit_count() == 1
    T=1
    while Q(1,2**T) > tol/256:
        T+=1
    tau=Q(1,2**T)
    assert tol/512<tau<=tol/256
    bn=1
    while 4*Q(1,2**bn)>nu_min or m*Q(1,4**bn)>tau*tau*nu_min/2:
        bn+=1
    assert v*2**bn==int(v*2**bn)
    bu=1
    sigma=tau/(64*(2+nu_max)*(m+1))
    while 2*m*Q(1,2**bu)>sigma*tau:
        bu+=1
    u=1+Q(1,2)/v
    # Binary search the first cutoff. Test each inequality exactly.
    lo,hi=0,1
    rhs=2**(k+2*T)
    while u**(2*hi)<rhs:
        hi*=2
    while hi-lo>1:
        mid=(hi+lo)//2
        if u**(2*mid)<rhs:
            lo=mid
        else:
            hi=mid
    assert u**(2*lo)<rhs<=u**(2*hi)
    return {'m':m,'k':k,'v':str(v),'epsilon_delta':str(tol),'tau':str(tau),
            'b_nu':bn,'b_in':bu,'H':T+ilogup(m+1),
            'pair_cutoff':hi,'fallback_log2_entries_ceiling':ilogup(comb(m+2*hi,m))}


def bit_guard(m,CR,S0,Ni=1,No=1):
    """Given integer budgets, no work arrays need to be allocated."""
    assert CR>=2**16 and S0>=1 and Ni>=1 and No>=1
    R=CR*(m+1)**2
    N=R**30*(1+Ni)*(1+No)*(1+S0)
    L=R**8
    l=ilogup(N+2)
    assert l<=R**2
    for _ in range(12):
        L=4096*R*(L+10*ilogup(R+2)+l+1)
    out=m*m+8*ilogup(m+2)+16
    work=out+2*L+2*l+16
    assert work>=out+2*L+2*l+16
    return dict(R=R,log2_N_plus_2_ceil=l,L=L,b_out=out,b_work=work,
                p_test_min=max(m*m,work+L+l+16))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--a',type=int,default=1)
    ap.add_argument('--C',type=int,default=10)
    ap.add_argument('--xi',type=Q,default=Q(1,8))
    args=ap.parse_args()
    assert args.a>=0 and args.xi>0
    # A_TV=2*a+1, B_E=A_TV+22 and D1=B_E+3+12.
    print(json.dumps({'illustrative_only':True,
         'fixed_power_exponents':w11_exponents(2*args.a+38,args.C),
         'mixed_schedule_exponents':w11_exponents(80,args.C),
         'closed_fixed_power':chain_degree(args.a,args.xi),
         'digit_example':inputs(256,64,Q(1,2),2,Q(1),Q(1,2**12)),
         'artificial_bit_example':bit_guard(16,2**16,37,1200,730)},indent=2))

