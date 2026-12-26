"""Small checks for LIV.  The S^2 quadrature in the domination tests is coarse."""
import numpy as np
from math import exp,log,sqrt,pi
from numpy.linalg import norm
from itertools import product
def rotations():
    # Haar in Euler coordinates. cos(middle angle) is uniform on [-1,1].
    r=40
    t=2*pi*np.arange(r)/r
    Z=np.repeat(np.eye(3)[None,:,:],r,axis=0)
    Z[:,0,0]=Z[:,1,1]=np.cos(t)
    Z[:,0,1]=-np.sin(t)
    Z[:,1,0]=np.sin(t)
    X=Z.copy()
    u,w=np.polynomial.legendre.leggauss(28)
    X=np.repeat(np.eye(3)[None,:,:],len(w),axis=0)
    X[:,1,1]=X[:,2,2]=u
    X[:,1,2]=np.sqrt(1-u**2)
    X[:,2,1]=-X[:,1,2]
    G=(Z[None,:,None]@X[:,None,None]@Z[None,None]).reshape(-1,3,3)
    W=np.repeat(w,r*r)/(2*r*r)
    assert abs(W.sum()-1)<1.e-12
    I=np.eye(3)
    B=[np.diag([1.,-1.,0.])/sqrt(2),np.diag([1.,1.,-2.])/sqrt(6)]
    B.extend((np.outer(I[j],I[k])+np.outer(I[k],I[j]))/sqrt(2) for j in range(3) for k in range(j))
    B=np.array(B)
    V=G[:,None]@B[None]@G[:,None].transpose(0,1,3,2)
    rep=V.reshape(len(G)*len(B),-1)@B.reshape(5,9).T
    rep=rep.reshape(len(G),5,5)
    assert norm(W@rep.reshape(len(G),25))<1.e-12
    rng=np.random.default_rng(4982)
    for a in [.25,2.,6.,18.,40.]:
        for l in (1,4,9):
            x,y=[rng.normal(size=(l,3)) for j in range(2)]
            x/=norm(x,axis=1)[:,None];y/=norm(y,axis=1)[:,None]
            if l==1:x=y=np.array([[0.,0.,1.]])
            U=np.exp(a*(G.reshape(-1,9)@(x.T@y).ravel())/l)*W
            U/=sum(U)
            r1=norm((U@G.reshape(-1,9)).reshape(3,3),2)
            r2=norm((U@rep.reshape(-1,25)).reshape(5,5),2)
            assert r1**2*(1+2/a)<=1+1.e-8
            assert r2**2*(1+6/a)<=1+1.e-8
            if l==1:
                assert abs(r1-(np.cosh(a)/np.sinh(a)-1/a))<1.e-8
            if l<=4: print("rotation",a,"width",l,"norms",r1,r2,"first bound",1/sqrt(1+2/a))
        w=int(9*(a+2))
        j=np.arange(1,1000)
        summ=np.sum((2*j+1)**2*(1+(j*(j+1)-2)/(a+2))**(-w/2))
        bound=np.sum((2*j+1)**2*(1+j*(j+1.)-2)**-4.)
        assert 9<=summ<=bound+1.e-9
def domination():
    # Check the arbitrary edge-source bound by enumerating a tiny parallel-edge torus.
    directions=np.concatenate([np.eye(3),-np.eye(3)])
    rows=directions[np.array(list(product(range(6),repeat=4)))].reshape(-1,2,2,3)
    Grad=np.concatenate([np.roll(rows,1,axis=k)-rows for k in (1,2)],axis=1).reshape(len(rows),-1)
    rng=np.random.default_rng(579)
    for b in (.8,1.4,3.):
        W=np.exp(-b*.5*(Grad**2).sum(1)); W/=sum(W)
        peak=0.
        for k in range(100):
            f=rng.normal(scale=.13,size=Grad.shape[1])
            z=W@np.exp(Grad@f)
            assert log(z)<f@f/(2*b)
            peak=max(peak,2*b*log(z)/(f@f))
        print("domination",b,"max log fraction",peak)
    for n in (6,16,64,256):
        w=4*n
        s=4*np.sin(pi*np.arange(1,n)/n)**2
        t=4*np.sin(pi*np.arange(w)/w)**2
        r=(1/(s[:,None]+t[None,:])).sum()/(n*w)
        assert r<1+log(n)
        print("row Green bound",n,r)
def projection():
    rng=np.random.default_rng(56)
    for h in (16,128,1024):
        Z=rng.normal(size=(500,h,3))
        D=Z.transpose(0,2,1)@Z
        top=np.linalg.eigvalsh(D)[:,1:].sum(axis=1).mean()/h
        eta=h**(-1/3)*.4
        bound=(log((4*h)**3)/h-log(1-2*eta))/eta+6/h
        assert top<bound
        print("all-plane projection",h,top,"mgf bound",bound)
    for b in [30.,300.,3000.]:
        h=10
        M=rng.normal(size=(h+1,3))/sqrt(b)
        M[:,0]+=1.
        M/=norm(M,axis=1)[:,None]
        M*=1-rng.random(size=(h+1,1))/b
        n=M[0]/norm(M[0])
        U=np.diff(M,axis=0)*sqrt(b)
        A=np.diff((M*M).sum(1))*sqrt(b)/2
        B=((n[None,:]-.5*(M[:-1]+M[1:]))*U).sum(1)
        assert norm(A+B-U@n)<1.e-10
        print("normal sum of squares",b,norm(U@n)**2)
    for b in [1.e8,1.e16,1.e32]:
        z=b**.125
        k=b**.25
        a=3.
        w=int(a*z)
        assert k-z>50.  # compare the negative logs, avoiding exponent underflow
        assert abs(.5*a*log(1+2/a)-1)<.25
        print("model exponents",z,k,w)
if __name__=="__main__":
    rotations()
    domination()
    projection()


def determinant():
    # The pinned determinant loses a factor of volume. Check cancellation in a square.
    for a in [0.,.25,1.5]:
        def logdet(n):
            u=(2*np.sin(pi*np.arange(n)/n))**2
            v=u[:,None]+u[None,:]
            p=v*(1+a*v)
            return np.log(p.ravel()[1:]).sum()-2*log(n)
        for n in [4,8,16,32,64,128]:
            test=4*logdet(n)-logdet(n*2)
            assert abs(test)<10*(1+log(n))
            if n in [4,64]: print("pinned log difference",a,n,test)
        n=5
        I=np.eye(n*n)
        V=I.reshape(n,n,-1)
        K=4*I-sum(np.roll(V,r,axis=i).reshape(n*n,-1) for r in [-1,1] for i in [0,1])
        matrix=K+a*(K@K)
        sign,z=np.linalg.slogdet(matrix[1:,1:])
        assert sign==1 and abs(z-logdet(n))<1.e-10
    for H in [10**6,10**10,10**18]:
        z=(log(H))**1.25
        k=z**1.5
        w=H*z
        import mpmath as mp
        mp.mp.dps=60
        term=-mp.mpf(H)*z/2*mp.log1p(mp.mpf(2)/H)
        assert abs(term/z+1)<2/H
        err=(term+2*log(H))/(-z)
        print("trace exponents",H,z,k,float(term),float(err))
if __name__=="__main__":
    determinant()

