"""Higher input variations of 4Y: folded phase series and pole isolation."""
import numpy as np
import math
from itertools import permutations
pi=np.pi
def powerexp(c,x):
    n=len(c);g=np.zeros(n,complex);g[0]=1.
    for k in range(1,n):g[k]=x*np.arange(1,k+1)@ (c[1:k+1]*g[k-1::-1])/k
    return g
def mark(n,t):
    s=1 if n%2 else -1
    x=(t-pi*(n%2))/n
    c=np.zeros(n+1,complex);c[1]=1
    for k in range(2,n+1):
        z=-1j*(k*x+s*pi*(k%2))
        c[k]=-powerexp(c,z)[k]/z
        assert abs(powerexp(c,z)[k])<1.e-8*max(1,abs(c[k]))
    w=np.arange(n+1)
    C=np.array([0. if k%2==0 else pi**(k-1)*math.comb(k-1,(k-1)//2)/2**(k-1)/k for k in w])
    B=np.polynomial.polynomial.polymul(C,C)
    actual=np.convolve(c,powerexp(c,-1j*t))[n]
    pred=(-1j*t/2*B[n] if n%2==0 else t/pi*np.convolve(C,powerexp(C,-1j*pi))[n])
    print('n t real imag mark, relative error',n,t,actual,abs(actual/pred-1))
    assert abs(actual/pred-1)<1.e-6
def residue(n):
    t=.795; r=np.exp(1j*t)
    m=(n-1)//2; groups=2*m+1
    # two generic frequencies in the even case are treated as one
    # off-diagonal insertion. Include all orders of its g groups.
    signs=[1]*(m+1)+[-1]*m
    shifts=np.array([1.]*(m+1)+[-(m+1)/m]*m)
    for h in [1.e-4,1.e-7]:
        prod=1j**(groups-1)*r**m
        result=0j;lead=0j
        for p in permutations(range(groups)):
            w=prod;u=1.;ok=True
            ph=0;ds=0.
            for l,a in enumerate(p[:-1]):
                ok=ok and signs[a]==(-1)**l
                ph+=signs[a];ds+=shifts[a]
                w*=h/(np.exp(1j*(t*ph+ds*h))-(r if l%2==0 else 1.))
                if ok:u/=ds
            result+=w
            if ok:lead+=u
        assert abs(lead)>1.e-5
        print('n groups perturbation, leading scaled denominator sum and observed ratio',n,groups,h,lead,result/lead)
        assert abs(result/lead-1)<100*h
def coverage():
    rng=np.random.default_rng(5125);top=0
    for K in rng.uniform(.31,pi-.04,2400):
        d=pi-K
        t=rng.uniform(.001,K)
        n=next(m for m in range(2,100) if abs(t-(m%2)*pi)<m*d)
        top=max(top,n)
        x=(t-(n%2)*pi)/n
        q=pi+x
        assert K<q<2*pi-K
        S=np.angle(np.exp(1j*q*np.arange(2,n+1)))
        assert max(abs(S))<K and abs(S[-1]-t)<1.e-12
        assert min(abs(np.exp(1j*q*np.arange(1,n))-np.exp(1j*t)))>1.e-10
    print("fold coverage passed, largest variation order",top)
if __name__=="__main__":
    coverage()
    for n in range(2,16):
        mark(n,1.68 if n%2 else 1.12)
    for n in range(3,9):residue(n)
