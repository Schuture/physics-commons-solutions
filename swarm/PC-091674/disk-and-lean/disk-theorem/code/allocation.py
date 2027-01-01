"""Evaluate the angular allocation maximum using a primal-dual check.

Double precision in logarithmic units. Values far below the maximum can
underflow. The printed gaps are diagnostics, not interval certificates.
"""
from math import log, lgamma, floor
import numpy as np
from scipy.special import gammaln
from scipy.optimize import minimize

ln2=log(2.)

def logbinom(m,r):
    return gammaln(m+1)-gammaln(r+1)-gammaln(m-r+1)


def solve(m,h,logdelta):
    q=(m-h)//2
    assert 0<=h<=m and (m-h)%2==0 and logdelta<=-2*ln2
    low=min((3*m+7)//8,m//2)
    L=np.array([(i,r) for i in range(low,m-low+1)
                for r in range(max(0,q-m+i),min(q,i)+1)])
    i,r=L.T
    j=m-i
    s=q-r
    BA=logbinom(i,r)
    BB=logbinom(j,s)
    c=(np.log(i+1)+np.log(j+1)-log(m+1))/2+BA+BB-logbinom(m,q)
    def bins(deg,n):
        # g is chosen so that 2^(-g-1) < w <= 2^(-g).
        d=np.minimum(n,deg-n)+1
        g=np.floor(np.log2((deg+1)/d)).astype(int)
        assert np.all((d<<g)<=deg+1) and np.all((d<<(g+1))>deg+1)
        return g
    a=bins(i,r)
    b=bins(j,s)
    count=max(a)+1
    lb=j*(logdelta-ln2)-gammaln(j+2)-BB
    la=i*(logdelta-ln2)-gammaln(i+2)-BA
    ca=lb-.5*a*ln2
    cb=la-.5*b*ln2
    # z_e = exp(min(ca,cb))*t_e. All bin constraints are sums of f_e*t_e².
    ell=np.minimum(ca,cb)
    high=np.max(c+ell)
    w=np.exp(c+ell-high)
    fa=np.exp(2*(ell-ca))
    fb=np.exp(2*(ell-cb))

    def coverage(t):
        y=t*t
        return np.r_[np.bincount(a,weights=fa*y,minlength=count),
                     np.bincount(b,weights=fb*y,minlength=count)]
    def dual(v):
        # Use the bound sum v/2 + sum w²/(2 den), den=f.v.
        v=np.maximum(v,1e-24)
        den=v[a]*fa+v[count+b]*fb
        t=w/den
        return (v.sum()+w@t)/2,(1.-coverage(t))/2
    result=minimize(dual,np.full(2*count,max(np.linalg.norm(w)/count,.01)),
                 bounds=[(1e-24,None)]*(2*count),method="L-BFGS-B",jac=True,
                 options={"ftol":1e-15,"gtol":1e-11,"maxiter":2000,"maxls":100})
    v=np.maximum(result.x,1e-24)
    def refine(v):
        for it in range(500):
            den=v[a]*fa+v[count+b]*fb
            t=w/den
            cover=np.sqrt(coverage(t))
            if it%5==0:
                lower=w@(t/np.maximum(1,np.maximum(cover[a],cover[count+b])))
                if (v.sum()+w@t)/2 <= lower*(1+1e-8):
                    break
            v=np.maximum(v*cover,1e-24)
        return v
    v=refine(v)
    den=v[a]*fa+v[count+b]*fb
    t=w/den
    t/=np.sqrt(coverage(t).max())
    lower=w@t
    upper=dual(v)[0]
    gap=upper/lower-1
    assert gap>=-1e-9 and coverage(t).max()<=1+1e-8
    # A few nearly unused bins can have nonnegligible nominal cover.
    # Revoke only the excess on each offending bin. This still is a feasible array.
    t=w/den
    cover=np.sqrt(coverage(t))
    t/=np.maximum(1,np.maximum(cover[a],cover[count+b]))
    lower=max(lower,w@t)
    assert coverage(t).max()<=1+1e-8
    return high+log(lower),upper/lower-1,len(i)


def check():
    print("m  -log2(Delta)   central L*m^(.25)/s_k   pure L/lambda_(k,k)  midpoint log2(n_proxy/W)   gap")
    for m in [32,33,128,129,512,513]:
        k=(m+1)//2
        h=m-2*(m//4)
        for t in (2, m//3,10*m):
            width=-t*ln2
            s=k*(width-2*ln2)-lgamma(k+1)
            lam=k*(width-ln2)-lgamma(k+2)
            W=lgamma(m+1)-m*width+logbinom(m,(m-h)//2)
            coords=[solve(m,r,width) for r in (m%2,m,h)]
            central,pure,middle=[c[0] for c in coords]
            gap=max(abs(c[1]) for c in coords)
            print(f"{m:3d} {t:7d}          {np.exp(central-s)*m**.25:12.7f}        "
                  f"{np.exp(pure-lam):12.7f}          {(-2*middle-W)/ln2:12.5f}          {gap:.2g}")
            assert gap<1e-5

if __name__=="__main__":
    check()
