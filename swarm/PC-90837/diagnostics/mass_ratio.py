"""Testing the finite Laplace calculation of LVII. No simulations of the infinite chain."""
from math import exp, sin, pi, tanh, log, asinh, sqrt
from math import fsum as total

def aq(n):
    s = [sin(2*pi*k/n) for k in range(1,n//2)]
    u = 2/n**2 + 2/n *total(x/tanh(n*x/2) for x in s)
    v = 2/n * total(1/(x*tanh(n*x/2)) for x in s)
    assert abs((u-2/pi)*n**2)<10/n**2
    d = (u-1)/2
    return (n*d)**2/4+1/6-.25/n**2-v/4

def ac(n):
    s=[sin(pi*k/n) for k in range(1,n)]
    G=(1-1/n**2)/12 + total(1/(4*x*sqrt(1+x*x)*tanh(n*asinh(x))) for x in s)/n
    if n<=128:
        r=[0]+s
        naive=total(1/(4*(x*x+y*y)) for x in r for y in r if x or y)/n**2
        assert abs(G-naive)<2.e-13
    return n*n*(1-1/n**2)**2/8-G

def four(S):
    # Exact spectrum sum for retained terms. Decay in sublattice defects
    # and total angular momentum permits truncating for numerical purposes.
    J=2*S
    z=[]
    for i in range(21):
        for j in range(21):
            A=i*(2*J+1-i)+j*(2*J+1-j)
            z.append(exp(-A/S)*total((2*r+1)*exp(-r*(r+1)/S)
                    for r in range(abs(i-j),min(2*J-i-j,int(10*sqrt(S)))+1)))
    return log(total(z)/S)+2*log(1-exp(-4))

print("n=4, predicted coefficient of inverse S",2*aq(4))
for S in [32,128,512,2048,8192]:
    print("S",S,"Z by angular multiplicities, coefficient",S*four(S))
    assert abs(2*aq(4)-S*four(S))<1./S
target=.5+log(2)/(4*pi)
print("matching shift",target,"ratio",exp(-2*pi*target))
for n in [4,8,16,32,64,128,256,512,1024,2048]:
    est=(4*(aq(n)-ac(n))-(aq(2*n)-ac(2*n)))/3
    print("even length",n,"estimated shift",est,"difference",est-target)
    assert abs(est-target)<4/n**2


# Pinning by a positive staggered field on one slice. At four sites the
# sublattice angular decomposition reduces to small tridiagonal exponentials.
import numpy as np
import scipy.linalg as la

def field(S,beta,h):
    W=0.
    for i in range(8):
        a=2*S-i
        for j in range(8):
            b=2*S-j
            for m in range(-14,15):
                x=np.arange(max(-a,m-b),min(a,m+b)+1,dtype=float)
                y=m-x
                diag=4*S+x*y/S
                off=.5*np.sqrt(((a-x)*(a+x+1)*(b+y)*(b-y+1))[:-1])/S
                eig,V=la.eigh_tridiagonal(diag,off,lapack_driver="stev")
                W+=np.exp(-h*(4*S-x+y)) @ ((V*V) @ np.exp(-beta*eig))
    return log(W)

def leading(beta,h):
    c=1/tanh(.5*h)
    E=2*beta-2*log(1-exp(-h))-log(1+2*beta*c)-2*log(1-exp(-h-2*beta))
    var=c/(2*(1+2*beta*c))
    d=(-2+4/(exp(h+2*beta)-1)+4*var)/8
    return E,4*beta*(d**2-(beta*var)**2/3)

for beta,h in [(2.,.9),(1.5,1.75)]:
    E,A=leading(beta,h)
    print("beta,h",beta,h,"field prediction",E,A)
    for S in [12,20,36]:
        measured=S*(field(S,beta,h)-E)
        print("S",S,"measured 1/S coefficient",measured)
        assert abs(measured-A)<.5/S


# Direct finite Gaussian composition and the two retained stiff variances.
from math import cos, cosh, sinh
for n in (4,6,8,10):
    for j in range(n):
        c=2*cos(2*pi*j/n)
        s=sqrt(max(0,4-c*c))/2
        def kern(t):
            g=t if s==0 else sinh(2*s*t)/(2*s)
            b=1/(cosh(2*s*t)+2*g)
            return c*b*g,b
        B=n/2
        a,b=kern(B)
        a1,b1=kern(B/3)
        a2,b2=kern(2*B/3)
        den=1-a1*a2
        assert den>0
        assert abs(b-b1*b2/den)<1.e-12 and abs(a-a1-b1*b1*a2/den)<1.e-12
        for sign in (1,-1):
            p=1-b-sign*a
            if s==0 and sign*c>0:
                assert abs(p)<1.e-12
            else:
                var=(1+2*B)/(4*B) if s==0 else .5+(2+sign*c)/(4*s*tanh(B*s))
                assert abs(p*var-1)<1.e-12
