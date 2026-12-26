"""Scalar inequalities and full Hilbert-space tests for two softened boundaries."""
import numpy as np
from scipy.linalg import eigh
from itertools import product
from math import cosh,sinh,exp,log
from uv_checks import heisenberg

def make(n,b,double=False):
    r=np.arange((b+1)**n)[:,None]//(b+1)**np.arange(n-1,-1,-1)%(b+1)
    H=heisenberg(b/2,n).real.toarray()
    d=(-1.)**r[:,::2].sum(1)
    H*=np.outer(d,d)
    e,V=eigh(H)
    a=np.where(V[:,0].sum()<0,-V[:,0],V[:,0])
    w=e-e[0]
    from math import comb
    q=np.arange(1<<(n*b))[:,None]>>np.arange(n*b-1,-1,-1)&1
    z=q.reshape((-1,n,b)).sum(2)
    T=np.zeros((len(q),len(r)))
    T[np.arange(len(q)),z@((b+1)**np.arange(n-1,-1,-1))]=1/np.sqrt(np.array([comb(b,i) for i in range(b+1)])[z].prod(1))
    def D(t):
        W=T@V
        return (W*np.exp(-t*w))@W.T
    L=b*n
    if not double:return L,n,T@a,D
    Q=np.eye(1<<L)[::-1,:].ravel()
    return 2*L,2*n,Q/np.linalg.norm(Q),lambda t: np.kron(D(t),D(t))

def gate(L,v,pos=-1,kind=0):
    z=np.array([1,-1])
    k=np.array([[cosh(v),sinh(v)],[sinh(v),cosh(v)]])
    a=np.ones((1,1))
    for j in range(L):
        if j==pos and kind in range(4):
            c=np.ones((2,2))
            if kind&1:c*=z[:,None]
            if kind&2:c*=z[None,:]
            a=np.kron(a,c)
        elif j==pos and kind==4:a=np.kron(a,k[::-1])
        else:a=np.kron(a,k)
    return a

def test(data,t,h,k,verbose=False):
    L,n,g,D=data
    A=gate(L,h);B=gate(L,k)
    H=D(t);M=g@A@H@B@g
    x=np.exp(-2*h);y=np.exp(-2*k)
    us=np.arange(1<<L)[:,None]>>np.arange(L)&1
    Q=L-2*us.sum(1)
    var=(g@A*Q)@H@(Q*(B@g))/M
    assert var<=n/t+1.e-10
    tot=np.zeros(5);cv=np.zeros(4);bmin=1.
    a1=g@A;a2=B@g
    for i in range(L):
        a=np.array([g@gate(L,h,i,c) for c in range(5)])
        R=a[4]@H@a2/M
        assert R>=-1.e-10 and R<=1+1.e-10
        for j in range(L):
            d=np.array([gate(L,k,j,c)@g for c in range(5)]).T
            f=a@H@d
            g1=f/f[0,0]
            p,q=g1[3,0],g1[0,3]
            r,s,v=g1[2,1],g1[1,2],g1[3,3]
            u,w=-g1[1,1],-g1[2,2]
            # order r = bc, s = ad, u = -ac, w = -bd
            assert min(p,q,r,s,u,w,q+v,p+v)>=-1.e-11
            Z=1+p*x+q*y+v*x*y
            assert Z>=1-1.e-11
            assert abs(f[0,0]*Z*.25*np.exp(h+k)/M-1)<1.e-11
            delta=f[4,4]/M-R*(a1@H@d[:,4])/M
            assert abs(delta-4*x*y*(v-p*q)/Z**2)<1.e-10
            a0=np.array([r,s,u,w])
            assert abs(v-p*q)<=4*a0.sum()+1.e-10
            tot[:4]+=a0/Z
            tot[4]+=delta
            cv+=np.array([r-u*x-w*y+s*x*y,s-w*x-u*y+r*x*y,
                          -u+r*x+s*y-w*x*y,-w+s*x+r*y-u*x*y])/Z
    assert np.max(abs(cv-np.array([var,0,0,0])))<1.e-10
    assert np.max(abs(tot[:4]-np.array([1,x*y,x,y])*var/(1-x*x)/(1-y*y)))<1.e-9
    cap=16*x*y/(1-x)/(1-y)*var
    assert abs(tot[4])<=cap+1.e-9
    print("L,n,t,h,k",L,n,t,h,k,"charge/cap",var,n/t,"cross/abs bound",tot[4],cap)
def boundary(n,b):
    from opposite_checks import h
    r,H=h(b,n);e,V=eigh(H)
    i=np.where(r[:,::2].sum(1)==0)[0][0]
    w=e-e[0]
    for t in [.3,1,3,8,20,100]:
        a=log((V[i]**2)@np.exp(-t*w)/V[i,0]**2)
        u=1/(1+b*t)
        c=2*n*b*u+4*n/t*(-np.log(-np.expm1(-2*u)))**2
        assert -1.e-10<=a<=c+1.e-10
        cap=6*n/t*(1+log(1+b*t))**2
        assert c<=cap
        print("b,n,t boundary excess, direct bound",b,n,t,a,c)
if __name__=="__main__":
    for b,n in [(1,4),(1,6),(2,4)]:
        a=make(n,b)
        for t,h0,k in [(.2,.15,.17),(.23,.85,.41),(2.,.3,1.),(5.,1.2,1.4)]:test(a,t,h0,k)
    q=make(4,1,True)
    test(q,1.2,.9,.2)
    for b,n in [(1,10),(2,6),(3,6)]:boundary(n,b)

