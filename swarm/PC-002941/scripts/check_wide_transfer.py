"""Section 4Y. Full high-order transfer variation against the ordered
partition recursion on a resonant period. One complex harmonic tests the
polarization of the real multilinear identity.
"""
import math
import numpy as np
from scipy.optimize import brentq
from check_edges import powerexp
from check_single import transfer
pi=np.pi

def run(N,b,v):
    M=94 if N==8 else 82
    x=(1 if N%2==0 else -1)*round(M/(4*N))*2*pi/M
    q=pi+x
    t=(pi if N%2 else 0)+N*x
    d=abs(x)+.00013
    assert next(m for m in range(2,N+1) if abs(t-(m%2)*pi)<m*d)==N
    assert t<pi-d<abs(np.angle(np.exp(1j*q)))
    E=brentq(lambda E: transfer(0.,E,b,v)[0,0].real-np.cos(t/2),.001,2.,xtol=2.e-16)
    P=transfer(0.,E,b,v)
    mu=np.sqrt(-P[1,0]/P[0,1]).real
    V=np.array([[1.,1.],[1j*mu,-1j*mu]])
    Vi=np.linalg.inv(V)
    G=Vi@np.array([[0.,1.],[-E,0.]])@V
    Z=np.exp(.5j*t)
    r=Z*Z
    D=np.diag([r,1])
    assert np.linalg.norm(Z*Vi@P@V-D)<1.e-13
    # Input series c and translated transfer by commutator recurrence.
    c=np.zeros(N+1,complex); c[1]=1.
    for m in range(2,N+1):
        s=-1j*np.angle(np.exp(1j*m*q))
        assert abs(s)<pi-d and abs(s)>.00001
        c[m]=-powerexp(c,s)[m]/s
    B=np.zeros((N+1,2,2),complex)
    B[0]=D
    C=D
    cp=np.zeros(N+1,complex);cp[0]=1
    for m in range(1,N+1):
        C=(C@G-G@C)/m
        cp=np.convolve(cp,c)[:N+1]
        B+=cp[:,None,None]*C
    # Denominators on all proper sums.
    U=np.zeros((N+1,2),complex)
    U[0]=[0,1]
    for m in range(1,N+1):
        f=sum(B[j]@U[m-j] for j in range(1,m+1))
        if m<N:U[m]=np.linalg.solve(np.exp(1j*m*q)*np.eye(2)-D,f)
    target=f[0]/r*M
    # Independent construction from the two scalar host phases, without
    # the commutator derivative series or the frequency recursion.
    k=E**.5
    T=np.array([[1.,1.],[1j*k,-1j*k]])
    Ti=np.linalg.inv(T)
    E0=Z*(Ti@P@T)
    A=np.zeros_like(B)
    A[0,0,0]=E0[0,0];A[0,1,1]=E0[1,1]
    A[:,0,1]=E0[0,1]*powerexp(c,-2j*k)
    A[:,1,0]=E0[1,0]*powerexp(c,2j*k)
    A=Vi@T@A@Ti@V
    assert np.linalg.norm((A-B).reshape(-1))<1.e-10*(1+np.linalg.norm(B))
    y=np.zeros_like(U)
    y[0,1]=1
    for j in range(M):
        At=A*np.exp(1j*q*j*np.arange(N+1))[:,None,None]
        y=np.array([sum(At[m]@y[l-m] for m in range(l+1)) for l in range(N+1)])
    err=abs(y[N,0]-target)/(1+abs(target))
    low=np.max(abs(y[:N,0]))/(1+abs(target))
    print("N M gap t b E response, abs error scaled, earlier entries scaled",N,M,pi-d,t,b,E,target,err,low)
    assert err<1.e-8 and low<1.e-8 and abs(target)>1.e-6
if __name__=="__main__":
    for b,v in [(0.,.071),(.27,1.2)]:
        for N in range(3,10):run(N,b,v)
