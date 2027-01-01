"""Independent checks of disk identities and asymptotic factors. No external data."""
import math
from fractions import Fraction as F
from functools import lru_cache

import numpy as np
from scipy.special import eval_jacobi, gammaln, logsumexp

choose = math.comb


@lru_cache(None)
def poly(j, h):
    """Unnormalized R_j^h in ascending powers of r."""
    h = abs(h)
    assert h <= j and (j-h) % 2 == 0
    n = (j-h)//2
    v = [0]*(j+1)
    for b in range(n+1):
        v[h+2*b] = (-1)**(n-b)*choose(n,b)*choose(n+h+b,n)
    return v


def conv(x, y):
    z = [0]*(len(x)+len(y)-1)
    for a,u in enumerate(x):
        for b,v in enumerate(y):
            z[a+b] += u*v
    return z


def discrete_poly(deg, weights, points):
    """Monic Gram-Schmidt on a hypergeometric distribution."""
    basis = []
    for k in range(deg+1):
        x = [F(r**k) for r in points]
        for y,s2 in basis:
            c = sum(a*b*w for a,b,w in zip(x,y,weights))/s2
            x = [a-c*b for a,b in zip(x,y)]
        basis.append((x, sum(a*a*w for a,w in zip(x,weights))))
    return basis


def exact(maxdeg=16):
    # Check the neighboring angular order identity, including negative orders.
    for j in range(maxdeg+1):
        for a in range(-j,j+1,2):
            p, q = (j+a)//2, (j-a)//2
            down = poly(j-1, a+1)+[0,0] if q else [0]*(j+2)
            assert [0]+[x*(j+1) for x in poly(j,a)] == [
                (p+1)*u+q*v for u,v in zip(poly(j+1,a+1), down)]
    checked = 0
    for N in range(1,maxdeg+1):
        for i in range(N+1):
            j = N-i
            for Q in range(N//2+1):
                h = N-2*Q
                rr = list(range(max(0,Q-j),min(i,Q)+1))
                w = [F(choose(i,r)*choose(j,Q-r),choose(N,Q)) for r in rr]
                P = discrete_poly(len(rr)-1, w, rr)
                for idx,r in enumerate(rr):
                    s = Q-r
                    v = conv(poly(i,i-2*r), poly(j,j-2*s))
                    for d,(x,norm) in enumerate(P):
                        expected = w[idx]*x[idx]**2/norm
                        basis = poly(N-2*d,h)
                        got = F(v[N-2*d],basis[-1])
                        assert got == expected and got >= 0
                        for a,z in enumerate(basis):
                            v[a] -= got*z
                        checked += 1
                    assert not any(v)
    print(f"exact neighboring-order identities through {maxdeg}, "
          f"{checked} exact squared Hahn coefficients")


def packets():
    print("m  p   p*L1 (quadrature)   p*L1 bound (Cauchy-Schwarz)")
    # Dense Gauss and trapezoid evaluation. The L1 quadrature is diagnostic.
    from scipy.special import roots_legendre
    for m,p in [(50,4),(101,6),(256,10),(511,14)]:
        x,w = roots_legendre(3*m+24)
        t = (x+1)/2
        theta = np.arange(32*p)*np.pi/(32*p)
        a = np.arange(-2*p+m%2,2*p+1,2)
        b = np.cos(a*np.pi/(4*p))
        rad = np.array([math.sqrt(m+1)*t**(abs(h)/2)*
                        eval_jacobi((m-abs(h))//2,0,abs(h),x) for h in a])
        u = (rad.T*b) @ np.cos(a[:,None]*theta[None,:])
        l1 = np.dot(w/2, np.mean(abs(u),axis=1))
        norm = np.dot(w/2, np.mean(u**2,axis=1))
        assert abs(norm-p) < 1e-7
        g = np.exp(1j*a[:,None]*np.pi*np.arange(p)/p)*b[:,None]
        assert np.linalg.norm(g.conj().T @ g-p*np.eye(p)) < 1e-8
        s = 1+p**2*t[:,None]*np.sin(theta)**2
        bound = math.sqrt(np.dot(w/2, np.mean(s*u**2,axis=1))*
                          2/(math.sqrt(1+p*p)+1))
        print(f"{m:3} {p:2}       {l1:8.5f}                   {bound:8.5f}")


def logchoose(n,r):
    return gammaln(n+1)-gammaln(r+1)-gammaln(n-r+1)


def radial_sum(m,h,delta):
    # Leading products only. Work in logs relative to s_k to avoid overflow.
    k = (m+1)//2
    logs = k*math.log(delta/4)-gammaln(k+1)
    Q = (m-h)//2
    terms = []
    for i in range(3*m//8,5*m//8+1):
        j = m-i
        r = np.arange(max(0,Q-j), min(i,Q)+1)
        s = Q-r
        bi,bj = logchoose(i,r),logchoose(j,s)
        c = 0.5*math.log((i+1)*(j+1)/(m+1))+bi+bj-logchoose(m,Q)
        aa = i*math.log(delta/2)-gammaln(i+2)-bi
        bb = j*math.log(delta/2)-gammaln(j+2)-bj
        terms.extend(2*(c+np.minimum(aa,bb)-logs))
    return math.sqrt(m)*math.exp(logsumexp(terms))


def taper():
    from scipy.special import eval_jacobi
    t = np.sin(np.linspace(0,np.pi/2,2001)[1:-1])**2
    print("i    max ratio to taper envelope on a grid")
    for i in (16,32,64,128,256):
        z = 0
        for h in range(i%2,i-3,2):
            j = i-4
            q = (i-h)//2
            t0 = h*h/(j*(j+2))
            w = (q+1)/(i+1)
            c = choose(i,q)/choose(j,q-2)
            y = (1-t)*(t-t0)*math.sqrt(i+1)*c*t**(h/2)*eval_jacobi(q-2,0,h,2*t-1)
            x = (1-t)/w
            z = max(z, np.max(abs(y)*math.sqrt(w)/np.minimum(np.sqrt(x),1/x)))
        print(f"{i:3}  {z:.6f}")


def odd():
    print("m h log2(1/width) best r   log2(V*/Vnear)")
    for m,h in [(81,41),(201,101)]:
        l,k,Q = m//2,(m+1)//2,(m-h)//2
        for b in (2,14,40,100,300):
            def V(j,r):
                return math.factorial(j)*(2**(b+1))**j*choose(j,r)
            vals = [min(V(l,r),V(k,Q-r)) for r in range(Q+1)]
            peak = max(vals)
            near = max(vals[Q//2], vals[(Q+1)//2])
            print(f"{m:3} {h:3} {b:6}        {vals.index(peak):3}      {math.log2(peak/near):8.3f}")


if __name__ == "__main__":
    exact()
    packets()
    taper()
    print("m     central leading sum * sqrt(m)/s_k^2 (even, odd), width 1/4")
    for m in (16,32,64,128,256,512,1024):
        print(f"{m:4}  {radial_sum(m,0,.25):.7f}   {radial_sum(m+1,1,.25):.7f}")
    odd()

