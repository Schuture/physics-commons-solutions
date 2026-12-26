"""Finite Gaussian coefficients and slope of the classical doubling difference."""
import numpy as np
from numpy.linalg import inv
from math import log,pi
def direct(n,D):
    m=n*n
    ids=np.arange(m).reshape(n,n)
    ends=np.array([(i,j) for arr in [np.roll(ids,-1,axis=0),np.roll(ids,-1,axis=1)]
                          for i,j in zip(ids.flatten(),arr.flatten())])
    op=np.eye(m)[ends[:,0]]-np.eye(m)[ends[:,1]]
    A=op.T@op
    G=np.zeros_like(A)
    G[1:,1:]=inv(A[1:,1:])
    a=G.diagonal()
    b=D/2*sum(a)
    for x,y in ends:
        b-=((D*D*(a[x]-a[y])**2+2*D*(a[x]**2+a[y]**2-2*G[x,y]**2)))/8
    return b
def coeff(n,D=2):
    # sum the Fourier integral in slices
    a=4*np.sin(np.arange(n)*pi/n)**2
    g=np.array([(1./(x+a)).sum() for x in a[1:]]).sum()+(1./a[1:]).sum()
    g/=n*n
    v=(1.-1./(n*n))/2
    return -.5*D*(D-1)*g+.25*D*n*n*v*v
def test():
    for D in (1,2,3,5):
        err=max(abs(direct(n,D)-coeff(n,D)) for n in [4,6,12,16,20])
        print("tangent dimension",D,"maximum discrepancy of pinned Hessian calculation",err)
        assert err<2e-9
    last=None
    for d in range(2,12):
        n=2**d
        doubling=4*coeff(n)-coeff(2*n)
        if last:
            a=(doubling-last)/3.
            err=abs(a+log(2)/(2*pi))
            print("n",n,"doubling",doubling,"drift from adjacent doublings",a,"error",err)
            assert err<2./n**2+1e-9
        last=doubling
def retune():
    # explicit shifts in the normal form for a model coefficient trajectory
    H=5.e3;gamma=log(16)/(2*pi); kappa=-.73
    for N in [1,2,8,16,128,1000,10000]:
        theta=H+gamma*N-kappa/gamma*log((H+gamma*N)/H)
        bp=[theta+.3,theta-5.,theta+5.]
        for j in range(N,0,-1):
            for i,b in enumerate(bp):
                assert .5*(H+gamma*j)<=b<=2*(H+gamma*j)
                bp[i]+= -gamma+.2*.3**(N-j)+kappa/b+np.cos(10*b)/b**1.25
        print("model trajectory length",N,"terminal offsets",np.round(np.array(bp)-H,7))
        assert bp[1]<H-3 and bp[2]>H+3 and abs(bp[0]-H)<2.
if __name__=='__main__':
    test()
    retune()
