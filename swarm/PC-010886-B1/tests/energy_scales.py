"""Testing the subtracted pressure, separated boxes and field derivatives."""
import os
for v in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):os.environ[v]="1"
from itertools import product
import numpy as np
from math import exp,log
def finite(n):
    # two pieces in a ring
    X=np.array(list(product((1.,-1.), repeat=n)))
    Y=X*np.roll(X,-1,axis=1)
    D=np.arange(n)
    Q=np.minimum(abs(D[:,None]-D[None,:]),n-abs(D[:,None]-D[None,:]))
    mask=Q<=2
    eta=.042*np.cos(np.arange(n)*.61)-.01
    h=.023+.02*np.sin(np.arange(n))
    V=Y.sum(axis=1)*.235
    def stats(d,b):
        a=np.exp(V+X@b+Y@d)
        mass=a.sum()
        p=a/mass
        mu=p@Y
        return log(mass),mu,(Y.T*p)@Y-np.outer(mu,mu),p
    Z,m,C,p=stats(0*eta,0*h)
    H=mask*C
    K=np.arange(n//2)
    A=(D<=1)
    B=(D>=n//2)&(D<=n//2+1)
    a=eta*A;b=eta*B
    assert np.sum(abs(np.outer(a,b)*H))==0
    def R(d,b):
        return stats(d,b)[0]-Z-m@d-.5*d@H@d
    # change only positions omitted from the two pieces
    c=a+b;y=eta-c
    zv,w=np.polynomial.legendre.leggauss(16)
    def integral(f):
        return sum(v*f(c+.5*(z+1)*y)/2 for z,v in zip(zv,w))
    derivative=integral(lambda d: (stats(d,0*h)[1]-m-H@d)@y)
    assert abs(R(eta,0*h)-R(c,0*h)-derivative)<1.e-11
    def marginal(i,j):
        return p@((X[:,[0,1,2]]==i).all(axis=1)*(X[:,n//2:n//2+3]==j).all(axis=1))
    S=list(product((-1,1),repeat=3))
    r=np.array([[marginal(i,j) for i in S] for j in S])
    error=abs(np.log(r/np.outer(r.sum(1),r.sum(0)))).max()
    ratio=(r[0,0]*r[-1,-1])/(r[-1,0]*r[0,-1])
    cost=log(ratio)
    assert abs(R(c,0*h)-R(a,0*h)-R(b,0*h))<=error<=cost
    # semiconvexity by dropping all distant terms, and field derivative
    # of the two-energy covariance as a three-mark centered moment
    for d in (eta,-eta,a,b):
        z,M,J,pp=stats(d,h)
        assert J.min()>=-1.e-14
        assert (J-H).sum()+1.e-13>=-np.sum(mask*abs(J-C))
        f=(pp@X)
        W=Y-M
        for i in (0,1,n//2):
            dt=1.e-5
            H1=h.copy();H1[i]+=dt
            H2=h.copy();H2[i]-=dt
            der=(stats(d,H1)[2]-stats(d,H2)[2])/(2*dt)
            k=(W.T*(pp*(X[:,i]-f[i])))@W
            assert abs(k-der).max()<1.e-9
        row=stats(d,0*h)[2]
        fixed=stats(d,h)[1][0]-stats(d,0*h)[1][0]
        # add fields farthest first
        b0=0*h
        q=0.
        for i in np.argsort(-Q[0]):
            b1=b0.copy();b1[i]=h[i]
            for u,v in zip(zv,w):
                _,mk,_,pj=stats(d,b0+.5*(u+1)*(b1-b0))
                q+=h[i]*v*.5*(pj@(X[:,i]*(Y[:,0]-mk[0])))
            b0=b1
        assert abs(q-fixed)<1.e-12
    print('ring',n,'subtracted discrepancy %.9e'%abs(R(c,0*h)-R(a,0*h)-R(b,0*h)),
          'ratio bound %.9e'%cost,'all checks passed')
def test_scaling():
    D=1.35
    for Y in (1.13,1.41,1.5,1.54,1.62):
        k=2*Y-3
        f=lambda a: (a**k-1)/k if k else log(a)
        F=lambda s: abs(s)**(3/Y)*(.71-1.5*D*f(abs(s)**(1/Y)))
        for a,s in product((.25,.6,1.,2.1,8.),(-3.1,-1.,.15,.95,5.)):
            rhs=a**3*(F(s)-1.5*s*s*D*f(a))
            assert abs(F(s*a**Y)-rhs)<=1.e-10*(1+abs(rhs))
        for j in range(48):
            v=2.**(k*j)
            seq=[2.**(k*i) for i in range(j+1)]
            err=sum(x*2.**((i-j)*1.02) for i,x in enumerate(seq))
            assert err<=v/(1-2**(-k-1.02))*(1+1.e-10)
        print('model Y %.2f dilation passed, error / top %.6f, top / sum %.7g'%(Y,err/v,v/sum(seq)))
if __name__=='__main__':
    finite(10); finite(12); test_scaling()
