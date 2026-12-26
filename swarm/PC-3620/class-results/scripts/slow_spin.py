"""Finite-order electric symbols and cancellation of two opposite transfers."""
import os
for s in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[s]='1'
import numpy as np
from numpy.linalg import norm
rng=np.random.default_rng(75130)
def frame(p):
    u=p/np.sqrt(p@p)
    z=np.cross(u,[0.,0.,1.])
    z/=np.sqrt(z@z)
    return np.c_[z,np.cross(u,z)]
def d(p,q):
    return 2*p@q+q@q
def remainder(p,q):
    return frame(p+q).T@frame(p)-np.eye(2)
def S(p,q):
    return remainder(p,q)/d(p,q)
def AA(p,q):
    v=q/norm(q)
    u=.0001
    return (frame(p+1j*u*v).imag/u).T@frame(p)*norm(q)
def rr(p,q,r):
    g=S(p+r,q)-S(p,q)
    h=S(p+r,q)@remainder(p,r)-remainder(p+q,r)@S(p,q)
    L=(p+r)/norm(p+r)
    z=frame(p+q+r).T@np.outer(L,L)@frame(p)
    return g,h,z
def pairs():
    e=np.array([.85,.27,.36])
    e/=norm(e)
    for k in [.1,.03,.003,.0003]:
        h=np.zeros(6)
        for jj in range(180):
            p=e+.01*rng.normal(size=3)
            q=rng.normal(size=3)
            q=k*q/norm(q)
            if abs(p@q)<.38*k:continue
            t=rng.normal(size=3)
            r=-q+k**2*t/norm(t)
            x,y,z=rr(p,q,r)
            a,b,c=rr(p,r,q)
            AAq=AA(p,q)
            assert norm(AAq+AAq.T)<1.e-6*k
            h=np.maximum(h,[norm(remainder(p,q)-AAq)/k**2,
                 norm(S(p,q)-AAq/(2*p@q))/k,norm(x)/k,norm(x+a)/k**2,
                 norm(y)/k**2,norm(z)/k**2])
            assert norm(x+a+.5*(y+b)+z+c)<100*k**2
        print('kappa %.4g max scaled B,S,one,difference,skew,longitudinal'%k,np.around(h,6))
        assert max(h)<100
def unscaled():
    # Exact matrix identity for the two first generators, with axial perturbations.
    for k in [.08,.02,.005,.001]:
        n=7
        P=np.r_[np.zeros((1,3)),rng.normal(size=(n-1,3))]
        P=np.array([.927,.3,.1])+k*(P*.25+np.arange(n)[:,None]*[.75,0,0])
        p=P[-1]-P[0]
        F=np.vstack([frame(x).T for x in P])
        E=np.repeat(np.sum(P**2,axis=1)-1,2)
        L=np.diag(E)
        V=rng.normal(size=(n,n))
        V=(V+V.T)*.025
        M=-np.kron(V,np.ones((2,2)))*(F@F.T)
        A=-np.kron(V,np.eye(2))
        T=M-A
        h=E[:,None]-E
        S=np.divide(T,h,where=abs(h)>0,out=np.zeros_like(T))
        def bracket(a,b):
            return a@b-b@a
        assert norm(bracket(S,L)+T)<1.e-12
        C=(bracket(S,A)+.5*bracket(S,T))
        assert norm(C-(bracket(S,M)+.5*bracket(S,bracket(S,L))))<1.e-11
        R=np.divide(C,h,where=abs(h)>0,out=np.zeros_like(C))
        # sum C(q) may live on diagonal in finite chain due to edge
        assert norm(bracket(R,L)+np.where(h!=0,C,0))<1.e-12
        third=.5*bracket(S,bracket(S,M))+bracket(S,bracket(S,bracket(S,L)))/6+bracket(R,A)
        print('kappa %.3g first norm %.5g second norm %.5g third/kappa %.5g'%(k,norm(S),norm(R),norm(third)/k))
    # Energy denominator and right signs for eliminating a longitudinal intermediate
    p=np.array([.8,.3,.4])
    q=np.array([.005,-.02,-.01])
    M=np.outer((p+q)/norm(p+q),(p+q)/norm(p+q))
    C=frame(p).T@M@frame(p)
    assert norm(C)<4*norm(q)**2
def shift3():
    e=np.array([.91,.24,.26])
    e=e/norm(e)
    q0=np.array([.7,-.1,.6])
    r0=np.array([1.,.2,.3])*2.1
    a0=np.array([.5,.7,-.3])
    for k in [.04,.01,.002,.0005]:
        p=e
        q=k*q0
        r=-q+k*k*r0
        def s2(p):
            x,y,z=rr(p,q,r)
            a,b,c=rr(p,r,q)
            return (x+a+.5*(y+b)+z+c)/d(p,q+r)
        f=norm(s2(p))
        h=norm(s2(p+k*a0)-s2(p))/k
        print('near cancellation kappa %.5g second %.6g shift difference/kappa %.6g'%(k,f,h))
        assert f<10 and h<100
if __name__=='__main__':
    pairs()
    unscaled()
    shift3()
    print('PASS')
