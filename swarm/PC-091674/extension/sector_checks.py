"""Exact coefficient, scaling and parity tests for SECTORS.md and PARITY.md."""
from fractions import Fraction as Q
from math import factorial as f, comb


def radial(n,h):
    # Product rule (or the normalized tensor word contraction).
    # Coefficients in t^r after r^h removed.
    y=[0]*(n+1)
    for a in range(n+1):
        b=comb(n+h,a)*comb(n,a)*(-1)**a
        for s in range(a+1):
            y[n-a+s]+=b*comb(a,s)*(-1)**s
    for t,k in enumerate(y):
        assert k==comb(n,t)*(-1)**(n-t)*comb(n+h+t,n)
    return y


def moment(j,h,l):
    if l<j:
        return Q(0)
    return Q(f((l+h)//2)*f((l-h)//2),f((l+j)//2+1)*f((l-j)//2))


def lam(j,h,d):
    return (d/2)**j/(f(j+1)*comb(j,(j-h)//2))


def x2(j,h,l,d):
    s=(l-j)//2
    return (d/2)**(2*s)*Q(f((l+h)//2)*f((l-h)//2)*f(j+1)**2,
                       f((j+h)//2)*f((j-h)//2)*f(s)**2*f(j+s+1)**2)


def checks():
    directions=0
    moments=0
    for j in range(30):
        for h in range(j%2,j+1,2):
            n=(j-h)//2
            p=radial(n,h)
            assert p[-1]==comb(j,n)
            for u in range(24):
                l=h+2*u
                a=moment(j,h,l)
                assert a==sum(Q(v,h+u+k+1) for k,v in enumerate(p))
                if l>=j:
                    for d in (Q(1,2),Q(1,2**24)):
                        b=(d/2)**l/(f(u+h)*f(u))
                        assert b*(j+1)*a*a==lam(j,h,d)*x2(j,h,l,d)
                        y=lam(j+2,h,d)/lam(j,h,d)
                        assert y==(d/2)**2*(n+h+1)*(n+1)/((j+1)*(j+2)**2*(j+3))
                moments+=1
            directions+=1
    print("disk sectors, rotation and Rodrigues identities",directions,
          "radial integral and pivot cases",moments)


def splits():
    count=0
    for j in range(8,161):
        for h in range(j%2,j+1,2):
            n=(j-h)//2
            if h==0 and n%2:
                x=radial(n,0)
                a=radial(n-1,0)+[0]
                b=radial(n-2,0)+[0,0]
                assert all(n*x[i]==(2*n-1)*(2*a[i-1]-a[i])-(n-1)*b[i]
                           for i in range(n+1))
                parts=[(n,n,1,-1),(n-1,n-1,0,0),(n-3,n-1,0,0)]
            else:
                u=j//2
                parts=[(u,j-u,u-2*(n//2),j-u-2*(n-n//2))]
            for p,q,t,s in parts:
                assert t+s==h
                assert abs(t)<=p and abs(s)<=q and not ((p-t)%2 or (q-s)%2)
                assert p+q<=j and max(p,q)<=(j+1)//2 and min(p,q)>=j//2-3
                r,b=(p-abs(t))//2,(q-abs(s))//2
                a,c=comb(p,r),comb(q,b)
                assert abs(r-b)<=1
                assert a*c<=comb(j,n)
                assert max(a,c)**2<=j**4*comb(j,n)
                count+=1
    print("balanced disk root allocations and fallback terms",count)


def products():
    count=0
    for m in range(1,17):
        for q in range(m//2+1):
            h=m-2*q
            for i in range(m+1):
                j=m-i
                for r in range(max(q-j,0),min(q,i)+1):
                    s=q-r
                    a,b=abs(i-2*r),abs(j-2*s)
                    # Z21 without any of the three sqrt normalization factors.
                    u=radial((i-a)//2,a)
                    v=radial((j-b)//2,b)
                    k=sum(x*y*moment(m,h,a+b+2*(c+d))
                          for c,x in enumerate(u) for d,y in enumerate(v))
                    assert k==Q(comb(i,r)*comb(j,s),(m+1)*comb(m,q))
                    count+=1
    print("signed angular product integrals",count)


def parity():
    count=gains=0
    for m in range(2,41):
        l=m//2
        k=m-l
        for exponent in set([2,m,m*m]):
            # Delta=1/a. Compare M after multiplying by m! (2a)^m.
            a=2**exponent
            t=[f(i)*(2*a)**i for i in range(m+1)]
            def V(i,r):
                return t[i]*comb(i,r)
            for q in range(l+1):
                def opt(degree):
                    lo=degree
                    hi=degree+1 if degree is not None else m+1
                    if degree is None:
                        lo=0
                    return max(comb(m,i)*min(V(i,r),V(m-i,q-r))
                              for i in range(lo,hi)
                              for r in range(max(0,q-m+i),min(i,q)+1))
                v=max(min(V(l,r),V(k,q-r)) for r in range(q+1))
                assert v*comb(m,l)==opt(l)
                assert opt(None)<=(m+1)**3*opt(l)
                w=f(m)*a**m*comb(m,q)
                assert v*v<=(m+1)*w
                assert (m+1)**5*a**(m%2)*v*v>=w
                if q:
                    previous=max(min(V(l-1,r),V(k-1,q-1-r)) for r in range(q))
                    assert v<=2*m*m*a*previous
                    wp=f(m-2)*a**(m-2)*comb(m-2,q-1)
                    assert a*wp*v<=2*m*m*w*previous
                if m%2 and v>max(min(V(l,r),V(k,q-r)) for r in {q//2,(q+1)//2}):
                    gains+=1
                count+=1
    assert gains
    print("angular parity optimization cases",count,"uneven gains",gains)


def check():
    checks()
    splits()
    products()
    parity()


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    check()

