"""Rational Airy bound for a shared real-linear steering error on both squares."""
from fractions import Fraction as Q
from math import comb, factorial as f, isqrt
from functools import lru_cache
from airy_bound import R, d, N, W, H, K, lap, deriv, up
from pulse_bound import cell
from folds import add,scale
import airy_bound

ORDER=12
GRID=10**15
terms=[(k,h) for k in range(0,ORDER+1,2) for h in range(0,k+1,2)]


def factors(k,h,eps):
    a=(1+eps)**k
    # For the denominator use the undeformed zero harmonic only.
    lo=a-1
    if h and h%4==0:
        lo+=1
    # Half-difference, contributions need frequency 4 mod 8.
    hi=0 if k<4 or k%2 else (a if h%8==4 else a-1 if h%4 else a-1-k*eps)
    assert lo>=0 and hi>=0
    return lo,hi


def row(k,h):
    a,b=(k+h)//2,(k-h)//2
    # Coefficients of the monomial v^a conj(v)^b after rotation.
    A=4**N*f(N+1)**2
    D=A*4**k
    r=[0]*(N+1-(k+1)//2)
    for j in range(a,N+1):
        n=j-(k+1)//2
        r[n]=((-1)**j*comb(2*j+2,j)*(A//(4**j*f(j+1)**2))
                 *comb(j,a)*comb(j,b)*R**(2*n+k%2))
    g=[[(v*comb(2*j+k%2,l)*W)//(D*R**l) for j,v in enumerate(r)][::-1]
       for l in range(K)]
    err=(2*d)**k/f(k)*(sum(Q(2**l,f(l))*Q((2*R)**(2*N+1-l-k),f(2*N+1-l-k))
                                 /(2*H)**l for l in range(K))
                        +Q(1,H**K*f(K)))
    return g,up(err*W)


@lru_cache(None)
def cells(k,h):
    g,err=row(k,h)
    data=[]
    for x in range(1,2*R*H,2):
        v,e=cell(g,x,k%2)
        data.append((v,e+err))
    return data


@lru_cache(None)
def samples():
    G=[cells(k,h) for k,h in terms]
    data=[]
    for x in range(1,2*R*H,2):
        p=0
        mags=[]
        for (k,h),g in zip(terms,G):
            v,e=g[x//2]
            y=v[0]
            e+=sum(map(abs,v[1:]))
            if h==0:
                p+=y-e
            mags.append(abs(y)+e)
        data.append((x,p,mags))
    return data


def ceilroot(u):
    q=isqrt(u)
    return q+(q*q<u)


def finite(eps):
    weights=[tuple(up(v*GRID) for v in factors(k,h,eps)) for k,h in terms]
    rest=up((2*d*(1+eps))**(ORDER+2)/f(ORDER+2)*W)
    info=0
    for x,p,mags in samples():
        arr=[0]*(ORDER//2+1)
        denom=p*GRID
        for (k,h),(weight,amp),val in zip(terms,weights,mags):
            denom-=(2 if h else 1)*weight*val
            arr[h//2]+=amp*val
        low=denom//GRID-rest
        assert low>0
        top=ceilroot(arr[0]**2+2*sum(a*a for a in arr[1:]))
        high=(top+GRID-1)//GRID+rest
        info+=-((-x*high**2)//(4*H**2*low))
    return Q(info,W)


def tail_row(k,h):
    z=[[Q(1)],[Q(0)],[Q(0)]]
    i=(k-h)//2
    for _ in range(i):
        z=lap(z)
    for j in range(h):
        z=[add(a,[0]+scale(b,-j)) for a,b in zip(deriv(z),z)]
    mul=(d/2)**k/(f(i)*f(i+h))
    a,b,c=[scale(p,mul) for p in z]
    t=add(a,[0]+scale(b,Q(-3,2)),[0,0]+scale(c,Q(9,4)))
    u=add(b,[0]+scale(c,-3))
    return [(v[0],sum(abs(x)*Q(1,R**n) for n,x in enumerate(v) if n))
               for v in (t,u,c)]


def tail(eps):
    a=c=Q(0)
    arr=[0]*(ORDER//2+1)
    ratio=d*(1+eps)/4
    error=2*300**2*ratio**(ORDER+2)/(1-ratio)
    low=lambda v:v[0]-v[1]
    hi=lambda v:abs(v[0])+v[1]
    for k,h in terms:
        x,y,z=tail_row(k,h)
        v=max(hi(x),hi(z))+hi(y)/2
        if h==0:
            a+=low(x)-hi(y)/2
            c+=low(z)-hi(y)/2
        s,t=factors(k,h,eps)
        a-=(2 if h else 1)*s*v
        c-=(2 if h else 1)*s*v
        arr[h//2]+=t*v
    a-=error
    c-=error
    sq=Q(isqrt(int(a*c*GRID**2)),GRID)
    assert min(a,c,sq)>0 and sq**2<=a*c
    x=arr[0]**2+2*sum(t*t for t in arr[1:])
    h=Q(ceilroot(up(x*GRID**2)),GRID)+error
    return Q(27,20)*h**2/sq*(Q(1,R)+Q(22,7*R**2))/(1-Q(3,4*R**2))


def one(eps):
    i=finite(eps)
    j=tail(eps)
    print("affine steering norm",float(eps),"Airy core and tail",float(i),float(j),
          "H^2 upper",float(i+j))
    return i+j


if __name__=="__main__":
    airy_bound.tail()
    for v in ["0",".01",".02",".03",".04",".05"]:
        one(Q(v))

