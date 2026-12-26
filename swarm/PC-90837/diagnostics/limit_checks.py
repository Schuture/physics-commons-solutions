"""Numerical checks of spatial seam traces, purity interpolation, and spacing estimates."""
import numpy as np
import mpmath as mp
from itertools import product
from functools import reduce
from scipy.linalg import expm,eigvalsh
from doubling_checks import basis,tmat
from uv_checks import heisenberg

def seam(S,n,J,b,theta):
    M=basis(S); T=tmat(S,b,J)
    A=np.array([[np.cos(theta),-np.sin(theta),0.],[np.sin(theta),np.cos(theta),0.],[0.,0.,1.]])
    U=np.eye(4)
    U[1:,1:]=A
    U=reduce(np.kron,[U]*J)
    assert np.linalg.norm(T@U-U@T)<1.e-12
    val=np.trace(np.linalg.matrix_power(T,n)@U)
    def row(i,k,m):
        return reduce(np.kron,[M[k+1] if j==i else M[m+1] if j==(i+1)%n else M[0] for j in range(n)])
    D=[sum((A[k,m] if i==n-1 else int(k==m))*row(i,k,m) for k,m in product(range(3),repeat=2)) for i in range(n)]
    H=-sum(D)
    Y=np.eye(H.shape[0],dtype=complex)
    for picks in product((0,1),repeat=n):
        if sum(picks)>0 and all(a*c==0 for a,c in zip(picks,picks[1:]+picks[:1])):
            Y+=(b/J)**sum(picks)*reduce(np.matmul,[d for d,j in zip(D,picks) if j])
    val2=np.trace(np.linalg.matrix_power(Y,J))
    target=np.exp(-b*eigvalsh(H)).sum()
    p=eigvalsh(T); W=max(abs(p))
    q=2*np.log(np.sum((p/W)**4))-np.log(np.sum((p/W)**8))
    assert W==max(p) and q<.25
    assert abs(val/W**n-1)<=np.expm1(q)+1.e-11
    print("S,n,J,t,angle",S,n,J,b,theta,"trace error",abs(val-val2),"step error",abs(val-target),"relative power error",abs(val/W**n-1),"q4",q)
    assert abs(val-val2)<1.e-9

def trial(S,n):
    H=heisenberg(S,n).toarray()
    w,v=np.linalg.eigh(H)
    Z=np.kron(np.diag(S-np.arange(int(2*S)+1)),np.eye(int(2*S+1)**(n-1)))
    a=Z@v[:,0]
    t=a@(H@a)/(a@a)-w[0]
    print("trial",S,n,"gap, quotient, formula",w[1]-w[0],t,-2*w[0]/(n*S*(S+1)))
    assert abs(t+2*w[0]/(n*S*(S+1)))<1.e-10 and w[1]-w[0]<=t+1.e-11<=2+2.e-11

def timepowers():
    rng=np.random.default_rng(93)
    for i in range(200):
        e=np.r_[0., np.sort(.2+3*rng.random(45))]
        u=12.;t=u+20*rng.random()
        f=lambda b:np.log1p(np.exp(-b*e[1:]).sum())
        p=2*f(t)-f(2*t)
        if f(u)<=np.log(2):
            assert .5*np.exp(-t*e[1])<=p<=2*np.exp(-(t-u)*e[1])
    print("temporal envelopes passed")
def diag():
    # exact diagonal chain with costs 00=0,11=.5,01=10=1
    mp.mp.dps=160
    def z(n,t):
        m=mp.exp(-mp.mpf(t)/2)
        a=mp.sqrt((1-m)**2+4*m**4)
        return mp.log(((1+m+a)/2)**n+((1+m-a)/2)**n)
    p=lambda n,t:2*z(n,t)-z(n,2*t)
    q=lambda n,t:2*z(n,t)-z(2*n,t)
    d=lambda n,t:4*z(n,t)-z(2*n,2*t)
    assert 0<d(4,6)<1/mp.mpf(200)
    for n in (32,64,128,256):
        m=n+3;t=mp.mpf(n)/4;u=6
        if z(m,u)>mp.log(2):u=12
        assert z(m,u)<=mp.log(2)
        assert .5*mp.exp(-t*2)<=p(m,t)<=2*mp.exp(-(t-u)*2)
        assert q(n,t)<=.5*mp.power(2,-n/8)+mp.mpf('1.e-140')
        assert abs(p(m,t)-mp.mpf(m)/n*p(n,t))<=mp.mpf(m)/n*(2*q(n,t)+q(n,2*t))+mp.mpf('1.e-140')
        print("diagonal ring",n,"odd length",m,"time",t,"purity gap estimator",float(-mp.log(p(m,t))/t),"gap",2.)
if __name__=='__main__':
    for S,n in [(.5,5),(1,5),(1,4)]:
        for J in [1,2,3]:
            seam(S,n,J,.33,.963)
    for S,n in [(.5,6),(1,4),(1.5,4)]:
        trial(S,n)
    timepowers()
    diag()
