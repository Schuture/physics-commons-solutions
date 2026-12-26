"""Taylor enclosure and rectangle estimates for the explicit cofinite set."""
from fractions import Fraction
import math
import mpmath as mp
import numpy as np
from uv_checks import heisenberg

def rational_trace(S,n,t):
    d=2*S+1
    I=np.eye(d,dtype=object)
    k=np.arange(1,d,dtype=object)
    z=np.diag(S-np.arange(d,dtype=object))
    p=np.diag(k,1)
    m=np.diag((d-k),-1)
    at=lambda i,M: np.kron(np.eye(d**i,dtype=object),np.kron(M,np.eye(d**(n-i-1),dtype=object)))
    Z=[at(i,z) for i in range(n)]
    P=[at(i,p) for i in range(n)]
    M=[at(i,m) for i in range(n)]
    h=sum(2*Z[i]@Z[i-1]+P[i]@M[i-1]+M[i]@P[i-1] for i in range(n))
    X=np.eye(len(h),dtype=object)
    G=2*n*S*(S+1)*X-h
    K=math.ceil(16*(1+2*t*n*S*(S+1)))
    Y=X
    coeff=Fraction(1)
    B=Fraction(int(X.trace()))
    for j in range(1,K+1):
        Y=Y@G
        coeff*=t/(2*j)
        B+=coeff*int(Y.trace())
    mp.mp.dps=1500
    a=mp.mpf(B.numerator)/B.denominator
    E=np.linalg.eigvalsh(heisenberg(S,n).toarray())
    theta=float(t)
    err=abs(float(a)/np.exp(theta*(n*S*(S+1)-E)).sum()-1)
    print("n, S, t, degree, discrepancy",n,S,t,K,err)
    assert err<1.e-11 and K>=16
    A=2*t*n*S*(S+1)
    assert 2*Fraction(A)**(K+1)/math.factorial(K+1)<=Fraction(1,2**20)
def ratios():
    mp.mp.dps=1500
    def f(n,t):
        k=mp.exp(-t/2)
        a=mp.sqrt((1-k)**2+4*k**4)
        return mp.log(((1+k+a)/2)**n+((1+k-a)/2)**n)
    def D(n,t):return 4*f(n,t)-f(2*n,2*t)
    def p(n,t):return 2*f(n,t)-f(n,2*t)
    def q(n,t):return 2*f(n,t)-f(2*n,t)
    for r in (4,6,10,20):
        ratios=[]
        for n in range(r,2*r,2):
            t=mp.mpf(2*n)
            for a in (mp.mpf(1)/3,mp.mpf(.5),mp.mpf(2)/3):
                u=a*2*r
                assert D(n,t)<=40*D(r,u)
                assert p(n,t)<=2*p(n,u)
                assert q(n,2*t)<=2*q(r,2*t)
                assert q(r,2*t)<=2*t*D(r,u)/u
                ratios.append(float(D(n,t)/D(r,u)))
        print("diagonal model r, max ratio",r,max(ratios))
    h=Fraction(1,2**20)
    assert Fraction(401,400)*(1+h)**4<1+Fraction(1,200)
    assert (1+h)**4<1+Fraction(1,400)
if __name__=='__main__':
    rational_trace(1,4,Fraction(1,16))
    rational_trace(1,4,Fraction(1,4))
    ratios()

