"""Stronger version of the grid construction. Seven fast mode pairs with a
larger scalar amplitude, and a trace bound for the concentration lemma."""
from test_grid_schur import matrices,nu,p,eye,U,L,adj,mat1,compress,lowmul
from test_grid_estimates import setup
from itertools import product
import numpy as np
from numpy.linalg import norm,inv,det
rng=np.random.default_rng(317)

def concentration(N):
    F=setup(N)
    j=np.arange(1,N+1)
    K=np.sqrt(j[None,:]/j[:,None])/(1+abs(j[None,:]-j[:,None]))
    R=abs(inv(F.B))
    print("N",N,"max column norms of K, l1/log(N) and l2",norm(K,1)/np.log(N),max(norm(K,axis=0)))
    assert norm(K,1)<6*np.log(N) and max(norm(K,axis=0))<5
    worstlog=worsttr=0.
    for z in (-.03,-1.,-.2j,4+2j,10-4j):
        f=np.log((F.x-z)/(F.c[:,None]-z))
        l=np.max(abs(f),axis=1)
        tau=norm(l)
        def calc(y):return inv(F.B)@(np.einsum("ik,ijk->ij",y,F.col)/F.D)
        for theta in (1.,-1.,1j):
            lam=.1*theta/(np.log(N)*max(l))
            Y=calc(np.expm1(lam*f))
            delta=calc(lam*f)
            err=abs(np.log(det(np.eye(N)+Y))-np.trace(delta))
            worstlog=max(worstlog,err/abs(lam*tau)**2)
            Z=2*abs(lam)*(K@R)*l[None,:]
            assert norm(Z,1)<=12*abs(lam)*np.log(N)*max(l)*norm(R,1)
            assert norm(Z)<=10*abs(lam)*tau*norm(R,1)
            for m in range(2,6):
                test=abs(np.trace(np.linalg.matrix_power(Y,m)))
                er=np.trace(np.linalg.matrix_power(Z,m))
                bound=norm(Z,1)**(m-2)*norm(Z)**2
                assert test<=er+1e-13 and er<=bound+1e-13
                worsttr=max(worsttr,test/bound)
    print("  max log remainder/(lambda*tau)^2",worstlog,"max trace/bound",worsttr)
    assert worstlog<1
def reps():
    for i in range(3):
        yield i,eye[i],1/np.sqrt(15)
    for j,k in product((-1,1),repeat=2):
        yield None,np.array([1.,j,k]),np.sqrt(9/40)
def G0(n):return -np.outer(n,n)/(n@n)
def G1(n,x):return -(np.outer(n,x)+np.outer(x,n)+2*(n@x)*G0(n))/(n@n)
def G2(n,x):return (eye-np.outer(x,x)-2*(n@x)*G1(n,x)-(x@x-1)*G0(n))/(n@n)
def exact(n,x,t):
    v=n+t*x
    return (t*t*eye-np.outer(v,v))/(v@v-t*t)
def ell(x):return (eye+2*np.outer(x,x))/15
def T(x):return eye*(x@x-1)-np.outer(x,x)
def second(x):return (2/3+x@x/15)*eye-.2*np.outer(x,x)
def quadrature():
    worst=err=0.
    directions=list(reps())
    assert len(directions)==7
    for _ in range(500):
        x=rng.normal(size=3)
        t=.001+.03*rng.random()
        for _,n,s in directions:
            if t*norm(x)>.2:continue
            e=norm(exact(n,x,t)-G0(n)-t*G1(n,x)-t*t*G2(n,x))
            worst=max(worst,e/(t**3*(1+norm(x)**3)))
        S=sum(2*s*s*G2(n,x) for _,n,s in directions)
        err=max(err,norm(S-second(x)),norm(T(x)@ell(x)+11/15*eye-S))
    print("max cubic Taylor normalized error",worst,"quadrature and congruence error",err)
    assert worst<30 and err<1e-12

def fast(a,t,K,D):
    alpha=3*a/t
    W0=W1=allm=0.
    y=0.
    for i,r,s in reps():
        S=mat1([s*eye]*len(nu))
        Y=S*0j
        if i is not None:
            for m in range(3):
                if m==i:continue
                A=mat1([np.outer(eye[m],eye[i])]*len(nu))
                Em=mat1([np.outer(eye[m],eye[m])]*len(nu))
                Y+=A@K[m]@Em/(2*s*alpha**2*t)
        g1=mat1([G1(r,x) for x in p])
        W1+=2j*alpha**2*t*compress(S@g1@Y-Y@g1@S)
        y=max(y,norm(Y[:,L].toarray()))
        for sign in (-1,1):
            n=sign*r
            X=S+sign*1j*Y
            g=mat1([exact(n,x,t) for x in p])
            g0=mat1([G0(n)]*len(nu))
            allm+=alpha**2*compress(adj(X)@g@X)
            W0+=alpha**2*compress(adj(X)@g0@X)
    W2=alpha**2*t**2*compress(mat1([second(x) for x in p]))
    M=compress(D)+W0+W1+11/15*(alpha*t)**2*np.eye(len(L))
    err=norm(allm-W0-W1-W2)/(alpha**2*t**3)
    Q=np.eye(len(L))-.5*(alpha*t)**2*compress(mat1([ell(x) for x in p]))
    free=compress(mat1([T(x) for x in p]))
    check=norm(free+M-allm-Q@(free+compress(D))@Q)/(alpha**2*t**3)
    me=lowmul(M)
    print("t",t,"Y low norm",y,"Taylor and congruence residual normalized",err,check,
          "multiplication defect",me)
    assert me<1.e-12 and norm(M-adj(M))<1.e-12 and max(err,check)<20
def budget():
    for v in (.31,1.,12,1000,1.e6,1.e30):
        h=1.e4+v*np.log(10)
        B=(1800.4+4*v+np.log10(h))*np.log(10)
        l=np.log10(B)
        d=-450-v-.25*np.log10(h)
        # q=d_construction^4, d=log10(d_construction)
        alpha=1.5*d
        t=-10+.5*d+6*l
        y=155+.5*d
        r1=-30+.5*d+18*l
        r2=-20+y+12*l
        r3=50+.5*d+15*l
        print("log10(1/delta)",v,"B/h",B/h,
              "log10 error scales relative to q",r1,r2,r3)
        assert B<5*h and alpha+v<-670 and t<-200 and y<-69
        assert r1<-160 and r2<-33 and r3<-100
        assert 155-900+np.log10(B/h)<-740
    for xi in (1e-7,.001,.01,1.):
        x=np.linspace(0.,1e8,100000)
        assert max((1.e4+x)*np.exp(-xi*x))<=max(1.e4,1/xi)
    print("scalar laminate allowance checks")
    for delta in [.01,.25,.5]:
        d=delta/1024
        for m in [1-d,1+d]:
            F=m+10*d**2
            rho=np.sqrt(1-(m-d*d)/F)
            assert rho<5*d
            assert 1<=(1+delta/2)*F*(1-rho)**3
            assert (1+delta/2)*F*(1+rho)**3<=1+delta
if __name__=="__main__":
    for N in (3,9,40,96):
        concentration(N)
    quadrature()
    a=.0002
    K,D=matrices(a)
    for t in [.04,.02,.01,.005]:
        fast(a,t,K,D)
    budget()

