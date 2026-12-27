"""Small matrix tests of curvature, projection length, and response stability."""
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import trapezoid
import sympy as sp
from test_chain import spins,hamiltonian,norm,hs

def lines():
    # Affine family with off-diagonal slopes and nearby avoided crossings
    n=4; Z=np.diag([1.,-1.,1.,-1.])
    A=np.array([[0.,.11,.06,.07],[.11,.1,.15,-.05],
                [.06,.15,.025,.05],[.07,-.05,.05,.22]])
    W=2.; t=np.linspace(-W,W,160001)
    H=A[None,:,:]+.5*t[:,None,None]*Z
    E,U=np.linalg.eigh(H)
    G=E[:,:,None]-E[:,None,:]
    gap=G+np.eye(n)
    B=np.swapaxes(U,1,2)@Z@U
    D=np.diagonal(B,axis1=1,axis2=2)
    R=B*(1-np.eye(n))
    Y=R/gap
    step=t[1]-t[0]
    # Frobenius derivative of all projectors.
    s=0.
    for i in range(n):
        P=U[:,:,i,None]*U[:,None,:,i]
        P1=(8*(P[3:-1]-P[1:-3])-(P[4:]-P[:-4]))/(12*step)
        pred=np.sqrt(.5*np.sum(Y[:,:,i]**2,axis=1))
        assert np.max(abs(np.linalg.norm(P1,axis=(1,2))-pred[2:-2]))<3.e-3
        s+=trapezoid(pred,t)
    assert s<np.pi*n*(n-1)
    # derivative sum of the largest k levels.
    for k in range(1,n):
        F=D[:,-k:].sum(axis=1)/2.
        c=.5*np.sum((R*Y)[:,-k:,:-k],axis=(1,2))
        assert abs(trapezoid(c,t)-(F[-1]-F[0]))<2.e-8
        assert trapezoid(c,t)<=k
    bet=np.abs(G)
    for z in [.05,.3,1.,2.]:
        q=np.sum((bet<=z)*abs(D[:,:,None]-D[:,None,:]),axis=(1,2))
        assert trapezoid(q,t)<=4*z*n*n+1.e-9
    print("integrated projector speed %.9g <= %.9g; Ky Fan and secants passed"%(s,np.pi*n*(n-1)))

def polynomial():
    t,y,u=sp.symbols('t y u')
    H=sp.Matrix([[t,1,0],[1,1-t,1],[0,1,t+2]])
    F=sp.Matrix([[2,1,5],[1,0,3],[5,3,6]])
    B=y*sp.eye(3)-H
    p=B.det()
    a=sp.Poly(sp.trace(F@B.adjugate())-u*sp.diff(p,y),y)
    C=sum((a.nth(k)*H**k for k in range(3)),sp.zeros(3))
    D=sp.expand(C.det())
    assert sp.degree(D,t)<=6 and D!=0
    for v in [-.5,0.,.9]:
        X=np.array(H.subs(t,v),dtype=float)
        e,U=eigh(X)
        d=np.diag(U.T@np.array(F,dtype=float)@U)
        check=float(D.subs({t:v,u:.45}))
        prod=np.prod((d-.45)*np.prod(e[:,None]-e[None,:]+np.eye(3),axis=1))
        assert abs(check-prod)<1.e-7
    print("projection section polynomial identity and degree",sp.degree(D,t))

def loss(A,X,T):
    E,U=eigh(A)
    g=E[:,None]-E[None,:]
    Z=U.T@X@U
    if np.isinf(T): return np.sum((Z*(np.abs(g)>1.e-11))**2)/len(A)
    return np.sum(Z**2*(1-np.sinc(T*g/np.pi)))/len(A)

def stability():
    rng=np.random.default_rng(56)
    maxratio=0
    for n in [3,4,5,6]:
        for h in [rng.uniform(-10.,10.,n),np.array([1.]*n)+rng.normal(size=n)*.002]:
            H=hamiltonian(h)[0]
            E,U=eigh(H)
            a=U.T@np.diag(spins(n)[:,0])@U
            z=np.diag(a); Q=np.diag(z); R=a-Q
            g=E[:,None]-E[None,:]
            Y=R/(g+np.eye(len(E)))
            D=np.diag(E)
            assert hs(D@Y-Y@D-R)<1.e-10
            for b in [1.e-6,.01,.25]:
                Y0=rng.normal(size=D.shape); Y0+=Y0.T.copy()
                for B in [Y0/norm(Y0)*b,np.diag(np.round(E/b)*b-E)]:
                    P=D+B
                    E1,U1=eigh(P)
                    O=U1@Q@U1.T
                    d=np.sum(((z[:,None]-z[None,:])**2)*np.minimum(1.,(2*b/(abs(g)+np.eye(len(E))))**2))/len(E)
                    assert hs(Q-O)**2<=d+1.e-11
                    assert hs(P@O-O@P)<1.e-11
                    assert hs(D@O-O@D)<=2*b+1.e-11
                    for t in [0.,.2,4.,100.,1.e6,np.inf]:
                        dloss=abs(loss(D,a,t)-loss(P,a,t))
                        bound=2*d+12*b*hs(Y)
                        maxratio=max(maxratio,dloss/bound)
                        assert dloss<=bound+1.e-9
                        if 0<t<np.inf:
                            f=np.sinc(t*g/np.pi)
                            g1=E1[:,None]-E1[None,:]
                            f1=np.sinc(t*g1/np.pi)
                            resid=U1@(f1*(U1.T@R@U1))@U1.T-f*R
                            assert hs(resid)<=4*b*hs(Y)+1.e-11
    print("response stability, max ratio to deterministic envelope %.8g"%maxratio)

if __name__=='__main__':
    lines()
    polynomial()
    stability()
