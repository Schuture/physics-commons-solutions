"""Exact small-dimensional checks for the transfer argument in section 41."""
from fractions import Fraction as F
from math import comb, factorial
from itertools import product

def bits(i):
    return i.bit_count()

# First check normal ordering separately for every basis coefficient.
n=5
sets=range(2**n)
tests=0
for v in sets:
    for x in sets:
        if bits(x)!=bits(v):
            continue
        for S in sets:
            left={}
            if not (S&v) and (S|v)&x==x:
                left[(S|v)^x]=1
            right={}
            for H in sets:
                if H&(v&x)!=H:
                    continue
                rem=x^H
                add=v^H
                if S&rem==rem and not ((S^rem)&add):
                    R=(S^rem)|add
                    right[R]=right.get(R,0)+(-1)**bits(S&H)
            assert {k:c for k,c in right.items() if c}==left
            tests+=1
print("normal ordering",tests)

def times(A,B):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]
def R(z,d):
    return [[d,-z*d],[z*d,d]]
pairs=[(F(2*a,a*a-1),F(a*a-1,a*a+1)) for a in (3,5,9,13,31,67,101)]
tests=0
for w,dw in pairs:
    for z,dz in pairs:
        if z>w:
            continue
        rho=(z*dz**2)/(w*dw**2)
        c=dz/dw
        gamma=w/rho-z
        T=[[1/c,gamma*rho/c],[0,rho/c]]
        assert times(R(-z,dz),times(T,R(w,dw)))==[[1,0],[0,z/w]]
        tests+=1
print("two-site rotation blocks",tests)

# Input basis, with v arbitrary and a rational vector perpendicular to each b_Y v.
# All measured configurations here are squarefree. Every projection and
# transfer preserves this restriction on the displayed test subspace.
n=4
sets=range(1<<n)
def dot(x,y):
    return sum(v*y.get(k,0) for k,v in x.items())
def coeffs(a,minus=0):
    return F(((a+2)*(a+1))%13-6+minus,7)
def create(v,Y):
    return {J|Y:z for J,z in v.items() if not J&Y}
def one_site(arr,a,mat,unmatched):
    z={}
    for (Y,J),val in arr.items():
        i=int(bool(Y&a))
        if i==int(bool(J&a)):
            for j in (0,1):
                key=((Y&~a)|j*a,(J&~a)|j*a)
                z[key]=z.get(key,0)+val*mat[j][i]
        else:
            z[Y,J]=z.get((Y,J),0)+val*unmatched[i]
    return {k:v for k,v in z.items() if v}
def tensor(arr,M,um):
    for t in range(n):
        arr=one_site(arr,1<<t,M,um)
    return arr
tests=0
for j in (1,2,3):
    v={J:coeffs(J,2) for J in sets if bits(J)==j}
    Z={}
    for Y in sets:
        f=create(v,Y)
        a={J:coeffs(Y+3*J) for J in sets if bits(J)==bits(Y)+j}
        scale=dot(f,a)/dot(f,f) if dot(f,f) else F(0)
        for J,val in a.items():
            Z[Y,J]=val-scale*f.get(J,0)
    for w,dw in pairs[:4]:
        for z,dz in pairs[4:]:
            rho=(z*dz**2)/(w*dw**2)
            c=dz/dw
            T=[[1/c,(w-rho*z)/c],[0,rho/c]]
            out=tensor(Z,T,[1/c,rho/c])
            for Y in sets:
                assert dot(create(v,Y),{J:a for (U,J),a in out.items() if Y==U})==0
                tests+=1
            before=tensor(Z,R(-w,dw),[1,1])
            after=tensor(out,R(-z,dz),[1,1])
            for Y,J in product(sets,repeat=2):
                p=bits(Y&J)
                assert after.get((Y,J),0)==before.get((Y,J),0)*(z/w)**p*(rho/c)**bits(Y&~J)*(1/c)**bits(J&~Y)
print("transported null tests",tests)

# Check the double-step cost identity, and the derivative witness.
tests=0
for r,b,g in product(range(24),range(30),range(1,21)):
    ratio=F(comb(r+b+g-1,r),comb(r+b+g+1,r+1))
    assert ratio*F(r+b+g+1,r+1)==F(b+g,r+b+g)
    tests+=1
print("double-step ratios",tests)
for k in range(3,202):
    j=k-1
    l=j//2
    def norm2(r): return F(factorial(r)**2*comb(j,r),j**r)
    assert norm2(l+1)/norm2(l)==F((l+1)*(j-l),j)
    assert F(l+1,8)*norm2(l+1)/norm2(l)>=F(k*k,64)
print("derivative witnesses",199)
