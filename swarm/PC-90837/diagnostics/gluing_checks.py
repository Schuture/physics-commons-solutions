"""Test the two seam checkerboard calculation, including the opposite charges."""
import numpy as np
from math import pi,log,sqrt,cosh,sinh
from checkerboard_checks import spatial,pack,tensorpow,shift
from scipy.linalg import expm,eigvalsh,eigh

def gate(x):
    return np.array([[cosh(x),sinh(x)],[sinh(x),cosh(x)]])
def seam(h,c):
    P=np.outer([0,1,1,0],[0,1,1,0])
    X=np.sqrt(c)*np.eye(4)+(np.sqrt(c+2)-np.sqrt(c))*P/2
    G=tensorpow(gate(2*h),2)/cosh(4*h)
    M=(X@G@X).reshape(2,2,2,2)
    # unturn from row (a,1-d), column (1-b,e)
    return M[:,::-1,::-1,:].transpose(0,2,1,3).reshape(4,4)

def test(b,J,T,n,h,k):
    tau=T/J;c=b*tau/2
    K,Q=spatial(b,J,tau)
    D=np.linalg.matrix_power(K,n//4)
    H=tensorpow(gate(2*h),2*b*J)/cosh(4*h)**(b*J)
    L=tensorpow(gate(2*k),2*b*J)/cosh(4*k)**(b*J)
    P=np.outer([0,1,1,0],[0,1,1,0])
    R=pack(np.eye(4)+c*P,b)
    Mh=pack(seam(h,c),b);Mk=pack(seam(k,c),b)
    from functools import reduce
    A=reduce(np.kron,[Mh if i==0 else Mk if i==n//2 else R for i in range(0,n,2)])
    # odd layer pairs (1,2),(3,4) etc
    assert abs(A-A.T).max()<1.e-9
    assert min(eigvalsh(A))>0
    S=np.argsort(shift(b+1,n))
    val=[]
    for th in [0.,.17,.43,-.39]:
        W0=D*np.exp(th*Q)
        W1=D*np.exp(-th*Q)
        z=np.trace(H@W0@L@W1)
        r=np.repeat(np.arange(b+1),b+1)
        u=4*th/n
        W=R*np.exp(u*(r[:,None]-r))
        V=reduce(np.kron,[W if i<n//2 else W.T for i in range(1,n,2)])
        C=V[np.ix_(S,S)]
        y=np.trace(np.linalg.matrix_power((A@C)*np.exp(-tau*n*b*b/4),J))
        assert abs(y-z)<1.e-8*max(y,z)
        if th==0:y0=y
        assert log(y/y0)<=5000*(b+1)**2*T*th*th/n+1.e-9
        val.append(log(y/y0))
    l=2*b*J
    p=np.max(eigvalsh(D))
    one=np.ones(len(D))
    trace=np.trace(D@D)
    X=2*log(one@D@one)+log(trace)-2*log(one@(D@D)@one)
    q=2*log(trace)-log(np.trace(np.linalg.matrix_power(D,4)))
    assert 0<=log(trace/p**2)+1.e-9 and log(trace/p**2)<=X+1.e-9
    assert q<=2*X+1.e-9
    print("b,J,T,n,h,k",b,J,T,n,h,k,"twist logs",val,"ratio, half q",X,q/2)

def local():
    for h in [0.,.001,.53,1.,7.,13.]:
        for c in [1.e-2,1.e-4,1.e-6,1.e-12]:
            U=seam(h,c)
            assert abs(U-U.T).max()<1.e-9
            assert np.linalg.norm(U-np.eye(4),2)<=12*sqrt(c)
    for n in [8,12,28,400,10**5]:
        for b in [1,5,19]:
            for T in [1.e-5,1.,20.,n,2.*n*n]:
                B=(1+b)**2
                M=1.e5*n*B*(1+T)
                J=M**12
                tau=T/J;c=b*tau/2
                assert 12*n*b*sqrt(c)<.01
                assert 4*J*b*M**(-30)<n**(-9)
                assert 2e6*(n*B)**2*T*tau<n**(-9)
    print("small parameters verified")
if __name__=="__main__":
    local()
    for b,J,n in [(1,1,4),(1,2,4),(1,3,4),(1,2,8),(2,1,4),(2,2,4),(3,1,4),(4,1,4)]:
        for T,h,k in [(.12,.38,.67),(.2,.04,1.1)]:
            test(b,J,T,n,h,k)

