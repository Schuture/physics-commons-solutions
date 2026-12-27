#!/usr/bin/env python3
"""Reproduce scale constants. Numerical checks, not the proof."""
from fractions import Fraction as Q
from math import ceil,isqrt,log,log10,sqrt

def scales(d,F,M=1,rho=1):
    d,F=Q(d),Q(F)
    H=10**24*M*rho*(F/d)**8
    q=ceil(1/d)+(ceil(H)-1).bit_length()
    R=(4096*q)**2
    return R,H

def check_scales(ds=(Q(1,16),Q(1,1000),Q(1,10**7)),Ms=(1,10,2**1000)):
    margins={}
    def keep(s,z):
        if z<=0: raise ValueError((s,z))
        margins[s]=min(margins.get(s,float('inf')),z)
    for d in ds:
        for F in (1,2,10**8):
            for M in Ms:
                for rho in (1,8*F/d):
                    R,H=scales(d,F,M,rho)
                    h=log(H.numerator)-log(H.denominator)
                    keep('mass reserve',float(d/2-d/3)-200/sqrt(R))
                    keep('initial CT log margin',float(d)*(R/2-1)+log(float(d)))
                    l=R
                    for i in range(5):
                        L=isqrt(l**3-1)+1
                        m=float(d)/3
                        A=2*log(3*l)-m*l; B=2*log(41*l)+sqrt(l)
                        keep('AB log margin',-A-B)
                        keep('propagation margin per unit distance',
                            (100 - 82*m*l*sqrt(l)/L -
                             2*log(3*l)/sqrt(l) - l/L))
                        # Avoid cancellation of the leading terms at large l
                        keep('two clusters log margin',
                             200*log(l)-112*log(L)-log(4*3**12))
                        keep('pair resonances log margin',
                             sqrt(l)-h-115*log(L)-log(2))
                        keep('exponential beats shell',m*l*.25-2*log(3*l))
                        l=L
    for s,z in margins.items():print(f'{s}: minimum {z:.11g}')

def show(name,A,B,d,F,M=1):
    R,H=scales(d,F,M,8*F/d)
    bot,top=A+5*d,B-5*d
    assert top>bot
    lp=-log10(100*M)-103*log10(R)
    print(f'{name} clearance d={d} F={F}, safe gap ({A},{B})')
    print('  band [%.9f, %.9f], width %.9g, squared width %.9g'
          %(bot,top,top-bot,top**2-bot**2))
    print('  typical variable spread %.9g, L0=%i, log10 p=%.6f'%(d/(4*F),R,lp))
    print('  length <= %.6g cells, <= %.6g vacuum wavelengths'%(64/d,64*top/d))

if __name__=='__main__':
    check_scales()
    show('n=2',Q(7071,10000),Q(7109,10000),Q(1,4000),1)
    show('n=sqrt(6)',Q(596,1000),Q(628,1000),Q(1,500),1)
