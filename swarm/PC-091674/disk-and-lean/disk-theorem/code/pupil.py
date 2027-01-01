"""Check finite Fourier blocks against independent Bessel series and integrals.

mpmath floating point. The core inverse is used after rescaling; this does
not require numerical inversion of a matrix spanning the full dynamic range.
"""
import mpmath as mp
from math import comb
from optical import poly


def factors(order, top, c, extra=30):
    rng = list(range(order,top+1,2))
    n=len(rng)
    X=mp.matrix(n,n+extra)
    weights=[]
    for i,j in enumerate(rng):
        p,q=(j+order)//2,(j-order)//2
        weights.append((c/2)**j/(mp.factorial(j+1)*comb(j,q)))
        X[i,i]=1
        for k in range(1,n+extra-i):
            X[i,i+k]=X[i,i+k-1]*(c/2)*mp.sqrt((p+k)*(q+k))/(k*(j+1+k))
    S=mp.diag([(-1)**(i+order) for i in range(n+extra)])
    # Factor out the constant i^order, so the real core alternates in sign.
    E=X*S*X.T
    return rng,E,mp.matrix([mp.sqrt(v) for v in weights])


def independently(j,h,c,r):
    # Integral in pupil radius leading to 2 J_(j+1)(c r)/(c r).
    v=c*r
    p=poly(j,h)
    ans=mp.mpf(0)
    for b in range(40):
        k=h+2*b
        moment=sum(mp.mpf(x)/(k+a+2) for a,x in enumerate(p) if x)
        ans+=(-1)**b*(v/2)**k*moment/(mp.factorial(b)*mp.factorial(h+b))
    return (-1)**h*2*mp.sqrt(j+1)*ans


def bessel(j,h,c,r):
    return (-1)**((j+h)//2)*mp.sqrt(j+1)*2*mp.besselj(j+1,c*r)/(c*r)


def run(j,h,c):
    order=h
    idx,E,d=factors(h,j,c)
    n=len(idx)
    r=mp.mpf("0.725")
    for l in idx:
        assert mp.almosteq(bessel(l,h,c,r),independently(l,h,c,r),abs_eps=mp.mpf("1e-69"))
    # Independent block element by known j' pupil response and polynomial moments
    # on the object. Use the first radial row so this series is well scaled.
    i=0
    rad=poly(h,h)
    for t,s in enumerate(idx):
        m=mp.mpf(0)
        for b in range(40):
            k=s+2*b
            moment=sum(mp.mpf(x)*2/(k+a+2) for a,x in enumerate(rad) if x)
            m+=(-1)**(b+(s+h)//2)*(c/2)**k*moment/(mp.factorial(b)*mp.factorial(s+1+b))
        val=mp.sqrt((h+1)*(s+1))*m/(d[i]*d[t])
        assert abs(val-E[i,t])<mp.mpf("1e-65")
    Dinv=mp.diag([1/x for x in d])
    v=Dinv*E**-1*Dinv
    S=mp.sqrt(sum(abs(v[i,n-1])**2 for i in range(n))) * d[n-1]**2
    assert S<2
    err=mp.mpf(0)
    # Compare unpadded synthesis with exact desired polynomial.
    for r in (mp.mpf("0.10"),mp.mpf("0.46"),mp.mpf("0.88"),mp.mpf("1")):
        target=mp.sqrt(j+1)*mp.polyval(poly(j,h)[::-1],r)
        resp=sum(bessel(s,h,c,r)*v[t,n-1] for t,s in enumerate(idx))
        err=max(err,abs(target-resp))
    red=err*mp.sqrt(j+1)/c**2
    assert red<1
    print(f"{j:3d}  {h:3d}    {float(c):8.1e}   {float(S):.7f}      {float(red):.7f}")


if __name__=="__main__":
    mp.mp.dps=105
    print("deg order  bandwidth  lambda*||v||  scaled max error")
    for c in [mp.mpf(1)/4,mp.mpf('1e-16')]:
        for m in [12,25,40]:
            for h in [m%2,m-6,m]:
                run(m,h,c)
