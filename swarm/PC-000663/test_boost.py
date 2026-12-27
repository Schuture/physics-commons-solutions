"""Local spin transfer algebra for the field-free XXX chain."""
import numpy as np
from scipy.linalg import expm


def swap(i,j,n):
    P=np.eye(2**n).reshape((2,)*(2*n))
    return P.swapaxes(i,j).reshape(2**n,2**n)

def gap(A):
    return np.linalg.norm(A)/np.sqrt(len(A))

def R(x,P,sign=1):
    return (P+sign*1j*x*np.eye(len(P)))/np.sqrt(1+x*x)
def Rp(x,P):
    return (1j*np.eye(len(P))-x*P)/(1+x*x)**1.5

def check_algebra():
    A,B,P=swap(0,1,3),swap(0,2,3),swap(1,2,3)
    for x,y in [(0.4,0.7),(-2,2), (3.5,.44), (.75,0)]:
        M=R(x-y,A)@R(x,B)@R(y,P)
        N=R(y,P)@R(x,B)@R(x-y,A)
        assert gap(M-N)<1.e-13
        M=R(x,B)@R(x,A)
        N=R(x,B)@Rp(x,A)-Rp(x,B)@R(x,A)
        assert gap(1j*(P@M-M@P)-N)<1.e-13
    print("rational R relation and Sutherland identity passed")
check_algebra()

def single(p,n):
    return np.kron(np.eye(2**p),np.kron(np.diag([1.,-1.]),np.eye(2**(n-1-p))))

def out(x,X,j):
    n=X.shape[0].bit_length()-1
    I=np.eye(2**n)
    Y=np.kron(np.eye(2),X)
    for i in range(n):
        P=swap(0,i+1,n+1)
        y=x if np.isscalar(x) else x[i]
        Y=R(y,P)@Y@R(y,P,-1)
    reduced=np.trace(Y.reshape(2,len(I),2,len(I)),axis1=0,axis2=2)/2
    if j:
        return reduced,Y-np.kron(np.eye(2),reduced)
    return reduced

for z in [0,.35,2.1, .43+.39j, 2.0-.2j]:
    norm=[]
    for r in range(6):
        # Allow r vacuum collisions and an initial Z on the auxiliary.
        q=np.sqrt((abs(z)**4+2*abs(z)**2)/abs(1+z*z)**2)
        m=2**r
        Y=single(0,r+1)
        for i in range(r):
            P=swap(0,i+1,r+1)
            Y=R(z,P)@Y@R(z,P,-1)
        O=np.trace(Y.reshape(2,m,2,m),axis1=0,axis2=2)/2
        rem=gap(Y-np.kron(np.eye(2),O))
        assert abs(rem-q**r)<2.e-12
        assert abs(gap(O)**2-(1-q**(2*r))/(1-4*z.imag**2))<2.e-12
        norm.append(float(round(gap(O)**2,6)))
    print("z, tail q, emitted squares",z,round(q,7),norm)

def check(n=5):
    matrices=[swap(i,i+1,n) for i in range(n-1)]
    H=sum(matrices)
    b=[i-2 for i in range(n)]
    B=sum(b[i]*P for i,P in enumerate(matrices))
    X=single(2,n)
    for x in [.1,.6,1.3]:
        y=.33
        F=out(x,X,False)
        assert gap(out(y,F,False)-out(x,out(y,X,False),False))<1.e-11
        assert gap(out(x,X,False)-X)<=3/np.sqrt(1+x*x)
        dx=1.e-6
        D=(out(x+dx,X,False)-out(x-dx,X,False))/(2*dx)
        v=np.zeros(n)
        v[0]=b[0]-1
        v[-1]=-b[-2]-1
        # Add endpoint terms of the telescoping relation.
        D+=(out(x+dx*v,X,False)-out(x-dx*v,X,False))/(2*dx)
        E=1j*(B@F-F@B-out(x,B@X-X@B,False))
        assert gap(E-D)<2.e-9
        # Compressed powers on the single site by causality
        G=X
        for k in range(1,7):
            G=out(x,G,False)
            assert abs(np.vdot(X,G)/len(G)-(x*x/(1+x*x))**k)<2.e-12
    S=single(3,n)
    assert gap(out(0,X,False)-S)<1.e-12
    h=1.e-5
    assert gap((out(h,X,False)-out(-h,X,False))/(2*h)-1j*(H@S-S@H))<3.e-9
    # Weighted shell estimate in the operator Hilbert space
    for t in [.001,.04,.2]:
        T=expm(1j*t*B)
        O=T@X@T.conj().T
        prev=0.
        total=0.
        for d in range(0,n//2+1):
            m=2**(2*d+1)
            s=2**(n//2-d)
            Y=np.einsum("abcadc->bd",O.reshape(s,m,s,s,m,s))/(s*s)
            total+=(gap(Y)**2-prev)*np.exp(2*np.exp(-200*t)*(d+1))
            prev=gap(Y)**2
        assert total<=np.exp(2)+2.e-11
    print("finite compression, powers, derivative and boost endpoints passed")
check()
