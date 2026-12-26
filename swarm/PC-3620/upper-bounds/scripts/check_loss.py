#!/usr/bin/env python3
"""Small floating-point sanity checks for the constants and powers in 3D."""
import math
from math import pi,log2,sqrt
def check(name,lhs,rhs):
    assert lhs<=rhs*(1+1e-12),(name,lhs,rhs)
    print('%-46s  log2(lhs/rhs) = %10.4f' % (name,log2(lhs)-log2(rhs)))
check('number of sphere boxes',260**3,2**27)
check('angle variation',2*sqrt(3)/128,.03)
check('minimum cosine via triangle',.66+.03,1/sqrt(2))
check('cap radius unscaled',sqrt(1-.66**2),.76)
check('cap radius scaled',sqrt(1-.66**2)*sqrt(1+2**-8),.76)
check('uniform derivative dispersive symbol',1/(1-.92**2)**1.5,32)
check('coarse strips random',4*6*128,2**14)
check('coarse strips deterministic',6*8*pi*4,2**14)
check('Cauchy displacement',32*sqrt(2)/4096,1/16)
check('integrated transverse coefficients',4*60*2*(8*8)**2,2**32)
check('bivariate series geometric factor',sum((j+1)/4**j for j in range(1,40)),1.)
check('full kinetic commutator term',2*2**32*2**16,2**60)
check('diagonal edge product',2*2**32*2**24,2**60)
check('commutators after summation',4*(2**60+2**80),2**88)
check('propagator estimates',2*2**88+16,2**91)
check('difference of propagators',3*(4*2**91+4*2**56),2**100)
check('slope remainder / phi',32*10*2**-18+2**-300,.125)
check('arc bound',2*8*8*pi*2,2**12)
check('moving vector',2**12*(2*2**10+8*2**24*2**-36),2**50)
check('contour after area estimate',2**50*2**18*2**30,2**110)
check('far estimate',2**30*4*4,2**110)
check('paired time comparison',2*sqrt(2**100*2**110)*3+128,2**110)
check('final primitive HS bound',4**2*2**110,2**136)
check('final primitive trace bound',4*2**110,2**136)
check('short average HS blocks',4*4*2*5*2**136*4,2**160)
check('short average trace blocks',4*4*2*2**136,2**160)
check('projections discarded for rank',2**160*(2**164+2**82),2**330)
check('chart pullback small norm sum',2**54*2**10*2**-80,1/32)
check('rank sum over pairs',2**54*2**20*2**340,2**420)
check('closing rank error / t',2**(420-500),1/8)
check('graph comparison',4/(1-1/8),6)
check('Schur gap constant',64+512*2**(-500),2**8)
check('pure exponent conversion',
      2**(1/15)*math.exp(-12)*(180/math.log(2))**12,2**80)
for x in [760,1024,1200,1800,4096,8192]:
    l=1+x
    lt=500+12*log2(l)-5*x/3
    if lt>=-x:
        print('exponent %d, trivial branch' % x)
        continue
    assert 2+math.ceil(-lt)<2*l
    # logs below to avoid underflow
    a=log2(l)
    assert -x-.5*lt+24 < -90-2*a
    s=-2*x+4*x/3
    assert abs(s+2*x/3)<1e-8
    assert -2*x+max(0,-4*x/3-lt)<=-5*x/3+1e-8
    print('exponent %d, log2(t/e)=%.3f, log2(e/sqrt(t))=%.3f' % (x,lt+x,-x-.5*lt))
print('PASS')
