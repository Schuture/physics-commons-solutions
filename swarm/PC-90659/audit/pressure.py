"""Small tests of the determinant comparison. All are numerical, not proofs."""
import numpy as np
from numpy.linalg import norm, inv, det, slogdet
from itertools import product, combinations
from math import sqrt, log
from graph import close
from scipy.integrate import quad
from scipy.special import ndtr
from scipy.optimize import brentq
rng=np.random.default_rng(90659264)
def schur():
    for rep in range(100):
        m,n=6,12
        L=np.eye(n)[:m]
        H=np.eye(n)[m:]
        I=np.eye(m)
        G=np.diag(np.sqrt(rng.normal(size=n)+1j*rng.normal(size=n)))
        def sample():
            v=rng.normal(size=(n,n))
            return v+v.T
        A,B,F=[1j*G@sample()@G for _ in range(3)]
        A=A*.03
        B=B*.02
        F=F*10**rng.uniform(-3,.5)
        C=G@np.diag(rng.uniform(.01,.05,n))@G
        X=np.eye(n)+A+C
        a=L@A@L.T
        T,U=np.triu(a,1),np.tril(a,-1)
        Z=np.diag(np.diag(a))
        compare=I+Z-T@T-T@U-T@Z-U@U-Z@U+T@T@U+T@U@U+T@Z@U
        close((I-T)@(I+a)@(I-U),compare)
        def K(X):return inv(H@X@H.T)
        def S(X):
            return (I-T)@L@(X-X@H.T@K(X)@H@X)@L.T@(I-U)
        def left(X):
            return (I-T)@L@(np.eye(n)-X@H.T@K(X)@H)
        def right(X):
            return (np.eye(n)-H.T@K(X)@H@X)@L.T@(I-U)
        def transform(X,Z):
            return np.vstack([left(X),H])@Z@np.hstack([right(X),H.T])
        Y=X+B
        d=S(Y)
        u,v=left(Y),right(Y)
        close(det(d),det(Y)*det(K(Y)))
        close(u,left(X)-left(X)@B@H.T@K(Y)@H)
        close(v,right(X)-H.T@K(Y)@H@B@right(X))
        q=-u@F@H.T@K(Y+F)@H@F@v
        J=inv(d)@(u@F@v+q)
        close(d@(I+J),S(Y+F),1e-9)
        close(det(d)*det(I+J),det(Y+F)*det(K(Y+F)),1e-9)
        delta=transform(X,B)
        ctx=transform(X,X)
        close(ctx[:m,:m],S(X))
        close(ctx[m:,:m],0)
        close(det(ctx+delta),det(Y))
        yq1=np.trace(inv(d)@u@F@v)
        yq2=-np.trace(inv(d)@u@F@H.T@K(Y)@H@F@v)-.5*np.trace((inv(d)@u@F@v)@(inv(d)@u@F@v))
        direct1,high1=inv(Y)@F,K(Y)@H@F@H.T
        close(yq1,np.trace(direct1)-np.trace(high1))
        close(yq2,-.5*(np.trace(direct1@direct1)-np.trace(high1@high1)))
        for j in range(1,5):
            close(np.trace(np.linalg.matrix_power(inv(X)@B,j)),np.trace(np.linalg.matrix_power(inv(ctx)@delta,j)))
    print("triangular multiplication, elimination, trace coefficients and Schur variations: 100 passed")
def logdet():
    worst=-10
    for n in (2,4,12):
        for rep in range(1000):
            def sample():
                return rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
            A=sample()*10.**rng.uniform(-4,2)
            if rep%3==0:
                A[n//2:,:]=0
                A[:,:n//2]=0
            F=sample()*10.**rng.uniform(-8,1)
            J=A+F
            num=slogdet(np.eye(n)+J)[1]-np.trace(J-.5*A@A).real
            denom=(norm(A@A)+norm(F))*(norm(A)+norm(F))
            worst=max(worst,num/denom)
            assert num<10*denom
    print("robust log determinant estimate, 3000 tests, largest error ratio",worst)
def transport():
    density=lambda x: np.exp(-x*x/2)/sqrt(2*np.pi)
    for a in (.05,1.,10.):
        # (1+a x^2) dGaussian/Z
        cdf=lambda x:ndtr(x)-a*x*density(x)/(1+a)
        t=lambda x:brentq(lambda y:cdf(y)-ndtr(x),-12,12)
        ent=quad(lambda x:density(x)*(1+a*x*x)*log((1+a*x*x)/(1+a))/(1+a),-8,8)[0]
        cost=quad(lambda x:density(x)*(t(x)-x)**2,-7,7)[0]
        assert cost<=2*ent
        print("transport test a, cost, 2*entropy",a,cost,2*ent)
def tensors():
    # One cyclic coordinate, toy spatial bands and G. Enumerate flattenings.
    N=7
    p=np.arange(N)
    row=(p[:,None]-p[None,:])%N
    g=rng.uniform(.1,1,N)*(1+1j*rng.normal(size=N))
    a=rng.uniform(.1,1,N)
    for n in (1,2,3):
        shape=(N,)*(n+2)
        X=np.zeros(shape,complex)
        for i in product(range(N),repeat=n+1):
            q=tuple((i[j]-i[j+1])%N for j in range(n))
            X[(i[0],i[-1])+q]=np.sqrt(g[i[0]]*g[i[-1]])*np.prod(g[list(i[1:-1])])*np.prod(a[list(q)])
        for flags in product((0,1),repeat=n):
            outset=[i+2 for i,f in enumerate(flags) if f]
            inset=[i+2 for i,f in enumerate(flags) if not f]
            Y=X.transpose([0]+outset+[1]+inset).reshape(N**(1+sum(flags)),-1)
            def charge(k,s):
                return np.array([(i[0]+s*sum(i[1:]))%N for i in product(range(N),repeat=k+1)])
            oc,ic=charge(len(outset),-1),charge(len(inset),1)
            close(Y[oc[:,None]!=ic[None,:]],0)
            assert norm(Y,2)<=max(norm(Y[oc==i][:,ic==i]) for i in range(N))+1e-12
            Q=np.zeros((n+1,n),int)
            Q[0]=flags
            for i in range(n):
                Q[i+1]=Q[i]-np.eye(n,dtype=int)[i]
            assert np.linalg.matrix_rank(Q)==n
            rows=next(ix for ix in combinations(range(n+1),n) if abs(np.linalg.det(Q[list(ix)]))>.99)
            assert abs(abs(np.linalg.det(Q[list(rows)]))-1)<1e-10
            for charge0 in range(N):
                pts=set()
                for q in product(range(N),repeat=n):
                    pts.add(tuple(((charge0+Q@q)%N)[list(rows)]))
                assert len(pts)==N**n
    print("flattenings at fixed charge, missing row and discrete frequencies passed")
def powers():
    # g very small so strength of the power comparisons is visible
    tests=0
    for g in (1.e-5,1.e-16):
        t=g**.755
        d0=g**1.5
        B=g**(-.68)
        P=g**(-.69)
        dl=np.geomspace(d0,1,15)
        dh=np.geomspace(1,P,14)
        m=lambda r:min(r,B)
        for d,e,f in product(dl,repeat=3):
            # low two-factor HS interpolation and folded path
            ratio=lambda i,j:sqrt(max(i,j)/min(i,j))
            assert min(ratio(d,e)/ratio(e,f),ratio(e,f)/ratio(d,e))<=1+1e-10
            if e>=d:
                assert max(1/d,d/(f*e),d/e**2,1/f)<=1.01/min(d,f)
            if d<=g**.9:
                assert sqrt(min(d,f)/max(d,f)*min(1,max(d,f)/g**.51))<=1.01*g**.195
            # inverse applied to an arbitrary hard variation
            if min(e,f)>=g**.9:
                assert min(t/sqrt(min(d,e)),t*sqrt(d/(e*f)))<1.01*g**.30
            if min(d,f)>g**.9:
                assert t/sqrt(min(d,f))<=1.01*g**.305
            tests+=1
        for Q,R,W in product(dh,repeat=3):
            if Q>=R: assert m(R)*m(Q)/Q**2<=1.01
            if W>=max(Q,R):
                assert m(Q)*m(R)*m(W)/W**2/(min(Q,R)**2*m(min(Q,R)))<=1.01/min(Q,R)**2
                assert sqrt(m(Q)*m(R))/min(Q,R)<=1.01*sqrt(B)
            # two high corners and one HH factor between them
            assert sqrt(m(Q)*m(R)*m(max(Q,R)))/min(Q,R)<=1.01*B
            tests+=1
        assert g**(2*.66+2*.16)/d0<=1.01*g**.14
        assert g**2*sqrt(B)/d0<1.01*g**.16
        assert g**2.5*B/d0<1.01*g**.32
        assert t*t/sqrt(d0)*sqrt(P)<=1.01*g**.415
        assert t**4/d0*sqrt(P)<=1.01*g**1.175
    print("band, hard intersection, inverse application and excursion estimates passed",tests)
if __name__=="__main__":
    schur();logdet();transport();tensors();powers()

