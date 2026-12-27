"""Checks of the local scattering symbols for two devices using the same centers.
Point jumps and slabs are evaluated at *equal integrated* strength.
Numerical only, using high precision because the two rotations are very close.
"""
import mpmath as mp
mp.mp.dps=70
M=mp.mpf
s=M('.015')
b=M('.01')

def host(length,p2):
    r=mp.sqrt(p2)
    arg=length*r
    c=mp.cos(arg)
    t=length*mp.sinc(arg)
    return mp.matrix([[c,t],[-p2*t,c]])
def ans(k,width,sigma,half):
    W=k*k*sigma
    U=host(width,k*k-W/width) if width else mp.matrix([[1.,0],[W,1.]])
    l=host((1-width)/2-half,k*k)
    g=host(2*half-width,k*k)
    return l*U*g*U*l
def numbers(k,width,sigma):
    f=lambda x:ans(k,width,sigma,x)
    T=f(s)
    t=2*mp.acos(T[0,0])
    p=k*mp.sqrt(1-2*sigma)
    e=k**4*sigma**2/p
    D=(1-width+width**2)/3-2*s+4*s**2
    mu=mp.sqrt(-T[1,0]/T[0,1])
    Bs=mp.diff(lambda x:f(x)[0,1],s)
    Cs=mp.diff(lambda x:f(x)[1,0],s)
    c=(mu*Bs+Cs/mu)/2+(k*k*T[0,1]+T[1,0])*mp.tan(t*s)
    slope=mp.diff(lambda x:mp.acos(f(x)[0,0]),s)
    return [mp.re(z) for z in [t,(t-2*p)/e/D,abs(c)/(1-4*s)/e,-slope/(1-4*s)/e,e]]
for sigma in [-M('.7'),M('.003')]:
    for k in [M('.16'),M('.04'),M('.01'),M('.001')]:
        y=[numbers(k,width,sigma) for width in [M(0),b,b/2]]
        vals=[abs(t[i]-1) for t in y for i in (1,2,3)]
        predicted=y[0][-1]*(b-b**2)/3
        diff=y[0][0]-y[1][0]
        ratio=diff/predicted
        print('sigma, k, phase difference, relative to leading, largest ratio deviation',
              sigma,k,mp.nstr(diff,9),mp.nstr(ratio,12),mp.nstr(max(vals),8))
        print('  absolute resonant response and angle derivative ratios',
              mp.nstr(y[1][2],11),mp.nstr(y[1][3],11))
        assert y[0][0]>y[2][0]>y[1][0]
        assert max(vals)<.1
        assert abs(ratio-1)<.006
    assert max(vals)<1.e-5 and abs(ratio-1)<1.e-5
# Rapid tails case of the determinant bound.  N^-20 instead of exp(-N^beta).
import numpy as np
for N in [100,1000,10000]:
    R=np.arange(N,dtype=float)
    vals=np.minimum(20*np.log(N),np.exp(20*np.log(N)-480*np.log1p(R)))
    L1=2*vals.sum()-vals[0]
    print('N, sum / N^(1/8) log N, grid cost log, bad exponent power, two boxes sum up to powers',N,
          L1/(N**.125*np.log(N)),40*np.log(N),N**.75,N**-7)
    assert L1<55*N**.125*np.log(N)
