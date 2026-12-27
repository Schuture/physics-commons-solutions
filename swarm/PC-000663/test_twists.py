"""Numerical checks of the growing support and translated cut estimates."""
import numpy as np
from scipy.linalg import expm
from test_chain import spins,hamiltonian
from test_counting import trace,ht,hnorm

rng=np.random.default_rng(66349)
def swap(j,n): # auxiliary is at zero, n physical spins
    a=np.eye(2**(n+1)).reshape((2,)*(2*n+2))
    return a.swapaxes(0,j).reshape((2**(n+1),)*2)

def sweep():
    maxratio=np.zeros(4)
    for m in range(1,7):
        n=2**m
        I=np.eye(2*n)
        D=[swap(j,m)-I/2 for j in range(1,m+1)]
        A=np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0]
        for x in [2.5,5.,16.,40.]:
            s=(.5+1j*x)/np.sqrt(1+x*x)
            z=s/abs(s)
            U=I.copy()
            for d in D:
                U=(abs(s)*I+np.conj(z)*d/np.sqrt(1+x*x))@U
            # different subsets of traceless swap remainders are orthogonal
            b=np.conj(z)/np.sqrt(1+x*x)
            rest=U-abs(s)**m*I-abs(s)**(m-1)*b*sum(D)
            assert abs(hnorm(rest)**2-(1-abs(s)**(2*m)-.75*m*abs(s)**(2*m-2)*abs(b)**2))<2.e-13
            L=-1j*sum(D)/x
            A0=np.kron(np.eye(2),A)
            Y=U@A0@ht(U)
            out=(Y[:n,:n]+Y[n:,n:])/2
            corr=(U-I)@A0@ht(U-I)
            assert hnorm(corr)<=hnorm(2*I-U-ht(U))+1.e-12
            maxratio=np.maximum(maxratio,np.array([hnorm(rest),hnorm(U-I-L),hnorm(corr),hnorm(out-A)])*x*x/m)
    assert max(maxratio)<4
    print("max ratios for remainder, expansion, product, compression",np.round(maxratio,5))

def strings():
    n=7
    h=np.zeros(n)
    H=hamiltonian(h)[0]
    I=np.eye(2**n)
    u=expm(1j*H*1.49)
    def evolve(X):
        return u@X@ht(u)
    def twist(i,k):
        if i==n:
            return I
        G=k[1]*hamiltonian(h[i:])[0]+np.diag(k[0]*spins(n-i).sum(axis=1))
        return np.kron(np.eye(2**i),expm(1j*G))
    x=np.array([[0.,1.],[1.,0.]])
    z=np.diag([1.,-1.])
    def pauli(X,j):
        return np.kron(np.eye(2**j),np.kron(X,np.eye(2**(n-j-1))))
    worst=0
    for k in ((.3,.1),(.2,-.2),(.5,0.),(.01,.07)):
        g=[twist(j,k) for j in range(6)]
        U=[a@evolve(ht(a)) for a in g]
        summ=0.
        for i,a in enumerate(g):
            for j,b in enumerate(g):
                R=ht(b)@a
                rhs=trace(ht(R)@evolve(R))
                assert abs(rhs-trace(ht(U[i])@U[j]))<3.e-13
                summ+=rhs/len(g)**2
        assert abs(trace(sum(U)/len(g)))**2<=summ.real+1.e-13
        R=ht(g[5])@g[0]
        if k[1]==0.:
            assert abs(trace(R)-np.cos(k[0])**5)<1.e-12
        # Disjoint approximate implementations for the two local tests
        sub=k[1]*hamiltonian(h[:2])[0]+np.diag(k[0]*spins(2).sum(axis=1))
        W=expm(1j*sub)
        for X in [x,z]:
            F=[];C=[];eps=[]
            for j in [0,3]:
                B=np.kron(np.eye(2**j),np.kron(W,np.eye(2**(n-j-2))))
                A=pauli(X,j)
                Y=B@A@ht(B)
                p=trace(A@Y).real
                assert abs(1-p-.5*hnorm(A-Y)**2)<1.e-13
                F.append(A@Y-p*I)
                C.append(1-p)
                eps.append(hnorm(Y@R-R@A))
            assert abs(hnorm(F[0]@F[1])-hnorm(F[0])*hnorm(F[1]))<2.e-13
            error=abs(trace(F[0]@F[1]@R)-np.prod(C)*trace(R))
            assert error<2*sum(eps)+1.e-12
            worst=max(worst,error/(sum(eps)+1.e-12))
    print("relative twist correlations and two tests passed, error ratio",round(worst,7))

def scalars():
    for x in (1.,10.,1.e3,1.e6):
        assert np.sinc(.5/(np.pi*(1+x))*x)**2>.9
    ratio=0
    for R in [100,1000,1.e4,1.e5]:
        for d in np.geomspace(R**(-.5),4.,40):
            n=int(np.ceil(np.sqrt(R)/d))
            a=np.arange(1,n+1)*d*d
            assert np.minimum(1,a**-2).sum()<=3/d**2
            q=(1/(n*d*d)+(n+np.log(R))/R)*d*np.sqrt(R)
            ratio=max(ratio,q)
            assert q<6
        after=5000*R-np.log(2)*(128*R+5)
        assert after>np.log(1.e4*R)
        assert 1.e4*R>100*R+10*np.log(R)
    print("geometric sum, analytic and optimization margins passed, max ratio",round(ratio,5))

if __name__=='__main__':
    sweep()
    strings()
    scalars()

