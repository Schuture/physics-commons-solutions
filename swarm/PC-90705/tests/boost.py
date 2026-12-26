"""Small-matrix tests of the boost, row and energy identities of Appendix Z."""
import numpy as np
from scipy.linalg import eigh
from math import pi,log
from stiffness import config,entries
from hierarchy import R,interval,phi,pair,err
from fusion import harm,spins

def bracket(a,b):return a@b-b@a

def test(m,n):
    l=config(m,n,0)
    H,C,lab=entries(m,n,l)
    B=-H
    hs=H.sum(axis=0)
    w,v=eigh(hs)
    o=v[:,0]
    A=bracket(B,np.roll(B,-1,axis=0))
    J=1j*A.sum(axis=0)
    def mean(x):return (o@x@o).real
    c=mean(bracket(B[0],A[1]))
    d=mean(bracket(B[0],A[0]))
    assert err(hs@J,J@hs)<2.e-10
    assert np.linalg.norm(J@o)<1.e-8
    for k,b in enumerate([-c,-d,d,c]):
        assert abs(mean(bracket(A[1],B[k]))-b)<1.e-10
    # local singlet identity
    Y=0j
    tmp=sum(2*(harm(int(a))-harm(m))*P for a,P in pair(m,m).items())
    for s in spins(m):
        u=np.kron(s,np.eye(m+1))
        Y+=bracket(u,bracket(tmp,u))/3
    assert err(Y,((m+1)**2*pair(m,m)[0]-np.eye(len(Y)))/3)<1.e-10
    row=np.zeros_like(hs)
    def alt(z):
        ell=m+1
        # trace product and u derivative simultaneously, unnormalized
        M=np.eye(ell)
        D=0
        for j in range(n):
            x=(1 if j%2==0 else -1)*z
            lab=l//ell**j%ell
            def V(a):
                U=R(m,m,a).reshape(ell,ell,ell,ell).transpose(1,3,0,2)
                return U[lab[:,None],lab]
            Q=V(x)
            Q1=(V(x+1.e-7)-V(x-1.e-7))/(2.e-7)
            D=M@Q1+(D@Q if j else 0)
            M=M@Q
        return np.trace(M,axis1=-2,axis2=-1),np.trace(D,axis1=-2,axis2=-1)
    if n==4:
        s=.004
        t=1j*s
        U,U1=alt(t)
        L=U1@np.linalg.inv(U)
        val=eigh((L+L.conj().T)/2,eigvals_only=True)[-1]
        cubic=sum((sum(1/j**3 for j in range(1,m+1))-2*sum(1/j**3 for j in range(1,int(a)+1)))*P
                 for a,P in pair(m,m).items())
        idx=l%(m+1)**2
        cd=mean(cubic[idx[:,None],idx]*((l-idx)[:,None]==l-idx))
        ca=(val+w[0]+n*harm(m))/(t*t*n)
        print('alt coefficient/raw goal',ca.real,cd-c/2)
        assert abs(ca-(cd-c/2))<.005
    p=2*pi/n
    f=np.exp(1j*p*np.arange(n))
    q=np.einsum('j,jab->ab',f,B)
    two=mean(bracket(q.conj(),bracket(hs,q)))/n
    rhs=((1-f[1])*(c*f[1]+d-d*f[-1]-c*f[-2])).real
    assert abs(two-rhs)<1.e-10
    # Low-spin sector with momentum p. Left shift acts by exp(ip).
    idx=(l%(m+1))*(m+1)**(n-1)+l//(m+1)
    rot=np.zeros_like(l)
    perm=np.searchsorted(l,idx)
    sig=np.sign(o@o[perm])
    L=np.eye(len(l))[perm].T*sig
    Y=L*0j
    for j in range(n):
        Y+=np.exp(-1j*p*j)*np.linalg.matrix_power(L,j)/n
    t,V=eigh(Y)
    F=V[:,t>.5]
    g,Z=eigh(F.conj().T@hs@F)
    v0=F@Z[:,0]
    j0=(v0.conj()@J@v0).real
    assert j0>0 or n==4
    print(f'm={m} N={n}   first moment {d+3*c:.8f} fsum err {abs(two-rhs):.2g}',
          f'energy/p={(g[0]-w[0])/p:.7g}   current/p={j0/p:.7g}')
    # local boost on spins away from the wrap
    j=n//2
    U=-1j*H*C
    boost=np.einsum('j,jab->ab',np.arange(n),H)
    assert np.linalg.norm(1j*bracket(boost,np.diag(lab[j]))-
                           ((j-1)*U[j-1]-j*U[j]))<1.e-9
    assert err(1j*bracket(hs,boost),J-1j*n*A[-1])<1.e-9

if __name__=='__main__':
    for m,n in [(1,4),(1,6),(1,8),(1,10),(2,4),(2,6),(3,4)]:
        test(m,n)
    # transport characteristics J=pi^2 p
    p=np.exp(np.linspace(-12,-1,20000))
    for mass in [0.,1.e-4,.02]:
        e=np.hypot(mass,pi*p)
        q=e/p
        psi=lambda z:np.tanh(z-pi)
        lhs=np.trapz((1-psi(q)**2)*(pi*pi/q-q),np.log(p)) if not hasattr(np,'trapezoid') else np.trapezoid((1-psi(q)**2)*(pi*pi/q-q),np.log(p))
        rhs=psi(q[-1])-psi(q[0])
        assert abs(lhs-rhs)<1.e-6 and lhs<=1.e-10
        print('mass',mass,'integrated change',round(lhs,8),'error','%.2g'%abs(lhs-rhs))
    print('PASS')

