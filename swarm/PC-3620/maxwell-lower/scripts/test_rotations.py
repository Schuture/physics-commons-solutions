"""Transverse inversion after arbitrary polarization unitaries.
Tests the use of the two-dimensional top singular space in OBSTRUCTION.
"""
import numpy as np
from numpy.linalg import norm
from scipy.linalg import block_diag
rng=np.random.default_rng(9334442)
def rnd(shape):
    return rng.normal(size=shape)+1j*rng.normal(size=shape)
def op(A):return norm(A,2)
def U(n):
    return block_diag(*(np.linalg.qr(rnd((2,2)))[0] for k in range(n)))
def pack(A,B):
    return np.kron(A,np.diag([1.,0.]))+np.kron(B,np.diag([0.,1.]))
def opposite(k,N=14):
    a=np.sqrt(1-k*k)
    c0=a; d0=k; t=a*a-k*k
    def pair(n):
        x=10**rng.uniform(-10,-4,n)*rng.choice([-1.,1.],n)
        c=a/np.sqrt(1+x)
        d=np.sqrt(1-c*c)
        return c,d,x
    c,d,v=pair(N)
    p,h,z=pair(N+2)
    assert max(abs(c-c0))<.0001 and max(abs(d-d0))<.00035
    assert max(abs(p-c0))<.0001 and max(abs(h-d0))<.00035
    E=np.outer(p,c)-np.outer(h,d)
    W=-np.outer(p,c)-np.outer(h,d)
    sz=(len(p),len(c))
    a0=rnd(sz)
    worst=0.
    for u in [0,1,2]:
        # Include perfectly aligned first polarizations.
        B=a0/(abs(z[:,None])+1e-4)
        M=(a0 if u==0 else rnd(sz))/(abs(z[:,None])+1e-4)
        UW=U(len(c)) if u else np.eye(2*len(c))
        VW=U(len(p)) if u else np.kron(np.eye(len(p)),np.diag([1.,-1.]))
        FW=VW.conj().T@pack(B,W*B)@UW
        FE=pack(M,E*M)
        D=op(FW-FE)
        assert op(FW)<=op(B)*(1+1e-12) and op(FE)<=op(M)*(1+1e-12)
        assert op(M)<=op(B)+D
        assert op(pack(M,E*M)-pack(M,t*M))<.001*op(M)
        assert op(pack(B,W*B)-pack(B,-B))<.001*op(B)
        # Test the averaged bound on arbitrary twofold test vectors
        x=np.linalg.svd(B)[-1][0].conj()
        inputs=UW.conj().T@np.kron(x[:,None],np.eye(2))
        lhs=norm(pack(M,t*M)@inputs)/np.sqrt(2)
        assert lhs<=np.sqrt((1+t*t)/2)*op(M)+1e-9
        assert op(B)<=120*D
        worst=max(worst,op(B)/D)
    return worst
def same_sign():
    for k in [.15,.21,.58,.8]:
        p=np.linspace(k-.004,k+.004,33)
        q=np.linspace(0.,.85,50)
        v=np.linspace(0.,2*np.pi,40)
        m=np.sin(v)*np.exp(3j*v)
        M=np.fft.fft(m)[(np.arange(len(q))[:,None]-np.arange(len(p)))%len(v)]/len(v)
        den=q[:,None]+p[None,:]
        X=M/den
        assert op(X)<=op(M)/min(p)
        t=q**2-k*k
        s=max(abs(p**2-k*k))
        lhs=1j*(q[:,None]-p[None,:])*M/(s+abs(t[:,None]))
        rhs=1j*X*(t[:,None]-(p**2-k*k)[None,:])/(s+abs(t[:,None]))
        assert norm(lhs-rhs)<1e-11 and op(lhs)<15*op(M)
    print("same-sign divided differences agree")
def constants():
    t=.956
    assert np.sqrt((1+t*t)/2)<.981
    assert .15**2-1.e-4>.149**2
    assert .000101/(.149+.148)<.00035
    assert .981+.001+.001+1.982/120<1
    assert 3*(120*2001+28)+2e5+2000<1e6
    assert 10*2*1e20+1.e12<1.e24
    assert 120/.4*2<1.e3
    assert 5*120/.4*(1.e20+1.e12)<1.e24
    print("weighted inversion margin",1-(.981+.001+.001+1.982/120))
if __name__=="__main__":
    for k in [.149,.15,.2,.3,.5,.7,.86]:
        print("axial modulus",k,"largest norm ratio",max(opposite(k) for j in range(11)))
    same_sign()
    constants()

