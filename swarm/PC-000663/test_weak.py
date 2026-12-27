"""Checks for clean segments and the one-cut lower bound."""
import numpy as np
from scipy.linalg import eigh
from math import sqrt,log,exp

x=np.array([[0.,1.],[1.,0.]])
y=np.array([[0.,-1j],[1j,0.]])
z=np.diag([1.,-1.])
def at(a,i,n):
    return np.kron(np.eye(2**i),np.kron(a,np.eye(2**(n-1-i))))
def prod(A,B):
    return np.vdot(A,B)/len(A)
def norm(A):
    return np.sqrt(prod(A,A).real)
def br(A,B):
    return 1j*(A@B-B@A)
def test(n=7):
    X,Y,Z=([at(a,i,n) for i in range(n)] for a in [x,y,z])
    E=[sum(w[i]@w[i+1]/4 for w in [X,Y,Z]) for i in range(n-1)]
    H=sum(E)
    Jx,Jy,Jz=([br(E[i],w[i+1]) for i in range(n-1)] for w in [X,Y,Z])
    JE=[br(E[i],E[i+1]) for i in range(n-2)]
    assert norm(br(H,sum(JE))-(E[0]-E[-1])/2)<1.e-13
    Qs=[]
    for a,b in [(0,4),(1,5)]:
        Q=sum(X[i]@Y[j] for i in range(a+1,b) for j in range(i+1,b+1))
        A=Z[a+1]-Z[b]
        B=Jx[a]@sum(Y[a+2:b+1])-sum(X[a+1:b])@Jy[b]
        assert norm(br(H,Q)-A/2-B)<1.e-13
        assert abs(prod(Jz[2],Q)-.5)<1.e-13
        Qs.append(Q)
    Q=sum(Qs)/2
    vals,V=eigh(H)
    diff=vals[:,None]-vals[None,:]
    def rotate(M):
        return V.conj().T@M@V
    def flow(M,t):
        return np.exp(1j*t*diff)*M
    def integrated(M,t):
        return (t*np.sinc(diff*t/(2*np.pi))*np.exp(.5j*t*diff))*M
    J=rotate(Jz[2])
    E0=rotate(JE[2])
    M=rotate(Q)
    X0=rotate(Jx[0])
    Yb=rotate(sum(Y[2:5]))
    for t in [.035,.2,.45,1.,2.2,4.1]:
        I=integrated(J,t)
        I2=integrated(J,2*t)
        assert abs(prod(I,integrated(E0,t)))<1.e-12
        lhs=abs(prod(I2/2-I,M))
        rhs=norm(I)*norm(flow(M,t)-M)/2
        assert lhs<=rhs+1.e-12
        for current in [J,E0]:
            D=np.sum(abs(current)**2*t**2/(1+(diff*t)**2))/len(H)
            assert norm(integrated(current,.81*t))**2<=10*D+1.e-13
        A=integrated(X0,t)
        err=flow(A,t)@(flow(Yb,t)-Yb)
        assert abs(np.trace(err))<2.e-11
        assert norm(integrated(X0,2*t)@Yb+err-(A@Yb+flow(A@Yb,t)))<1.e-12
    # Perturbative comparison for h_i bounded by w.
    for w in [.001,.03]:
        h=w*np.cos(np.arange(n))
        N=H+sum(h[i]*Z[i]/2 for i in range(n))
        f,L=eigh(N)
        def comp(A):
            return L.conj().T@A@L
        t=1.6
        U=np.exp(1j*t*(f[:,None]-f[None,:]))
        A=L@(U*comp(Z[3]))@L.conj().T
        assert norm(A-V@flow(rotate(Z[3]),t)@V.conj().T)<w*(1+t)**2
    print("ordered spins, energy, dyadic, Abel, perturbative checks passed")
test()
for u in [1,10,30,100,400]:
    # compare in logarithms using m=T^(4/5)*log(2T)^(6/5)
    L=log(u+log(2))
    m=.8*u+1.2*L
    G=.2*u-1.2*L
    assert abs(m+G-u)<1.e-12
    assert abs(2*G-m/2+3*L)<1.e-12
for m in [40,160,800,3200]:
    for v in [1,2,4,8,16,m]:
        for q in [0,1,2,3,4]:
            s=1<<q
            count=sum(abs(j)<v+s or abs(abs(j)-m//2)<v+s for j in range(-m,m+1))
            assert count<=6*(v+s)
    # dyadic event probabilities with W=100 and a small scale constant
    assert (1+log(100)+5*log(m))*m<=12*m*log(m)
print("intersection counts and exponent balances passed")
