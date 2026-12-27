"""Connected two-edge bulk response. Symbolic identities and numerical checks only."""
import numpy as np
import sympy as sp
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigh
from scipy.integrate import quad
from math import log,pi
from test_chain import spins,hamiltonian
from test_log import panels

def a3(a,b):
    # A(infinity,a,b), stable near the resonant line a=b.
    d=(a-b)**2; p=a*b
    disc=d*((4*p+5)**2+16*d-12)+4*p+8
    num=4*p**3+14*p**2+8*p-2-d**2*(8*p+5)-d*(24*p**2+26*p-4)
    return num,disc,(1+a*a)*(1+b*b)

def d4(a,b):
    # D(infinity,a,b). 'disc' here is 256 times the Gram determinant.
    u=a*a; v=b*b; t=((a-b)*(a+b))**2; s=u+v; h=4*u*v
    disc=32*s**3+160*s**2+552*s+272+t*(16*h*h+96*s*h+376*s*s+24*t+408*s+201)
    num=4*(u**3*(1280*v**2+2176*v+2320)+u**2*(-768*v**3-256*v**2+1424*v+1336)+
           u*(-384*v**3-1136*v**2-144*v+9)+400*v**3+120*v**2+265*v+340)
    return num,disc,16*u*u+24*u+25

def quotient(fun,a,b):
    p,q,d=fun(a,b)
    return p/q/d

def symbolic():
    a,b=sp.symbols('a b'); r=sp.Rational(1,2)
    I=sp.eye(2); Z=sp.diag(1,-1); X=sp.Matrix([[0,1],[1,0]])
    k=sp.kronecker_product
    def loss(H,O):
        n=H.rows
        v=[H**i for i in range(0,2*n)]
        g=sp.Matrix(n,n,lambda i,j:sp.expand(sp.trace(v[i+j])))
        q=sp.Matrix([sp.trace(v[i]@O) for i in range(n)])
        d=sp.Matrix.vstack(sp.Matrix.hstack(g,q),sp.Matrix.hstack(q.T,sp.Matrix([[sp.trace(O@O)]])))
        return d.det(method="domain-ge"),g.det(method="domain-ge")
    K=lambda t:1/(1+t*t)
    H3=sp.Matrix([[a,r,0],[r,0,r],[0,r,b]])
    f0,g=loss(H3,sp.diag(1,0,0))
    f1,_=loss(H3,sp.diag(0,1,0))
    A=(f0+f0.xreplace({a:b,b:a})+f1)/g-K(a)-K(b)
    assert sp.cancel(A-quotient(a3,a,b))==0
    assert sp.expand(16*g-a3(a,b)[1])==0
    H4=(a*k(Z,I)+b*k(I,Z)+k(X,I)+k(I,X))*r-k(Z,Z)/4
    q,g=loss(H4,k(Z,I))
    D=q/g/4-r*K(a+r)-r*K(a-r)
    assert sp.cancel(D-quotient(d4,a,b))==0
    assert sp.expand(256*g-d4(a,b)[1])==0
    print("symbolic 3x3, 4x4 response and discriminant identities passed")

def ft(w,T):
    if T==np.inf: return (w!=0)*1.
    return 1.-np.sinc(w*T/np.pi)
def ker(d,T,b=1.):
    r=np.hypot(d,b)
    return b*b/(r*r)*ft(r,T)
I=np.eye(2); Z=np.diag([1.,-1.]); X=np.array([[0.,1.],[1.,0.]])
k=np.kron
def direct3(a,b,T):
    H=np.array([[a,.5,0.],[.5,0.,.5],[0.,.5,b]],float)
    E,Q=eigh(H)
    r=E[:,None]-E[None,:]
    p=Q**2; w=p.T@p
    return (w*ft(r,T)).sum()-ker(a,T)-ker(b,T)
def direct4(a,b,T):
    H=(a*k(Z,I)+b*k(I,Z)+k(X,I)+k(I,X))*.5-k(Z,Z)/4
    E,Q=eigh(H); r=E[:,None]-E[None,:]
    w=(Q.T@k(Z,I)@Q)**2/4
    return (w*ft(r,T)).sum()-.5*(ker(a+.5,T)+ker(a-.5,T))

def check_kernels():
    rng=np.random.default_rng(9042)
    for a,b in rng.standard_normal((50,2))*7.:
        assert abs(quotient(a3,a,b)-direct3(a,b,np.inf))<2.e-11
        assert abs(quotient(d4,a,b)-direct4(a,b,np.inf))<2.e-11
        assert abs(direct3(a,b,.47)-direct3(b,a,.47))<1.e-12
        assert abs(direct4(-a,b,.47)-direct4(a,b,.47))<1.e-12
    print("finite matrices agree with the rational plateau formulas")

def check_spin_normalization():
    # Direct four physical spins. Condition on outside spins taking both signs
    # and their simultaneous reversals. For triples sum over all observed sites.
    rng=np.random.default_rng(2791)
    def obs_loss(H,Zop,T):
        s=spins(int(np.log2(H.shape[0])))
        value=0.
        for mag in np.unique(s.sum(axis=1)):
            keep=np.flatnonzero(s.sum(axis=1)==mag)
            E,Q=eigh(H[np.ix_(keep,keep)])
            w=(Q.T@Zop[np.ix_(keep,keep)]@Q)**2
            value+=(w*ft(E[:,None]-E[None,:],T)).sum()/H.shape[0]
        return value
    def test(h,l,r,T):
        n=len(h); s=spins(n)
        H,D,V=hamiltonian(h)
        A=np.diag(D+(l*s[:,0]+r*s[:,-1])/4.)
        def pair(j):
            O=np.diag(s[:,j])
            return (obs_loss(A+V[0]+V[-1],O,T)-obs_loss(A+V[0],O,T)
                    -obs_loss(A+V[-1],O,T))
        if n==3:
            x=h[0]-h[1]+l/2.; y=h[2]-h[1]+r/2.
            p=.5*(direct3(.5+x,.5+y,T)+direct3(.5-x,.5-y,T))
            assert abs(sum(pair(j) for j in range(3))-p)<2.e-11
        else:
            x=h[0]-h[1]+l/2.; y=h[2]-h[3]-r/2.
            for j in range(4):
                p=direct4(x,y,T) if j<2 else direct4(y,x,T)
                assert abs(pair(j)-p/4.)<2.e-11
    for n in [3,4]:
        for l in [-1,1]:
            for r in [-1,1]:
                h=rng.uniform(-7,7,n)
                for T in [.1,5.,8.e4,np.inf]:
                    test(h,l,r,T)
    print("conditioned spin traces and pair multiplicities passed")


def tails():
    # Angular tails in all three intervals for both signs. Maximum scaled
    # errors over grids concentrated near gaps of orders 1/r and 1/r^2.
    maxv=np.zeros(5)
    for r in [20.,40.,80.,160.]:
        grid=np.unique(np.r_[np.linspace(0,r/2,11),np.geomspace(r**-3,r/2,15)])
        for T in [.01,.57,1.,10.,r,100.*r,np.inf]:
            q=np.zeros(5)
            for a in np.r_[grid,-grid]:
                q[0]=max(q[0],r*r*abs(direct3(a,r,T)-ker(a+.25/r,T)+ker(a,T)))
                q[1]=max(q[1],r*r*(abs(direct4(a,r,T))+abs(direct4(r,a,T))))
            for x in grid:
                a=r-x
                q[2]=max(q[2],r*r*max(x,r**-2)*abs(direct3(a,r,T)-ker(x,T,.5/r)))
                q[3]=max(q[3],r*r*abs(direct3(-a,r,T)))
                q[4]=max(q[4],r*r*max(x,r**-2)*(abs(direct4(a,r,T))+abs(direct4(r,a,T))))
            maxv=np.maximum(maxv,q)
    assert np.max(maxv)<25
    print("scaled angular errors (central A, D, resonant A, opposite A, resonant D)",
          " ".join("%.5g"%x for x in maxv))

def rays(r,nodes):
    if r<2:
        return panels(0.,r,[.25,.5,1.,r/2],nodes)
    mid=2.**np.arange(-2,np.ceil(np.log2(r))+1)
    end=2.**np.arange(-4,3*np.ceil(np.log2(r))+1)/(r*r)
    return panels(0.,r,list(mid)+list(r-end)+[r/2],nodes)

def integrate_plateau(order):
    nodes=leggauss(order)
    total=np.zeros(2)
    hist=[]
    for p in range(16):
        r0=0. if p==0 else 2.**(p-1)
        r1=2.**p
        pts,w=panels(r0,r1,[.25,.5,.75],nodes)
        for b,j in zip(pts,w):
            a,y=rays(b,nodes)
            fa=4.*(y@(quotient(a3,a,b)+quotient(a3,-a,b)))
            fd=4.*(y@(quotient(d4,a,b)+quotient(d4,b,a)))
            total+=j*np.array([fa-(pi/b if p>0 else 0.),fd])
        hist.append(total.copy())
    return np.array(hist)

def bulk_constant():
    first=integrate_plateau(18)
    vals=integrate_plateau(28)
    err=np.max(abs(first-vals))
    assert err<1.e-5
    single=-.5-.375*log(2.)-pi/16.
    C=lambda a,d:single+(pi*(log(2.)-1.)+a+d)/4.
    print("Gaussian quadrature (numerical, not enclosed), order difference %.6g"%err)
    print("cutoff  renormalized A    integral D       bulk constant")
    for p in [2,4,6,8,10,12,13,14,15]:
        a,d=vals[p]
        print("%6d    % .8f     % .8f      % .8f"%(2**p,a,d,C(a,d)))
    y1,y2=vals[-3:-1]
    y3=vals[-1]
    assert np.max(abs(y3-y2))<.001 and np.max(abs(y3-y2))<.52*np.max(abs(y2-y1))
    ext=2*y3-y2; extold=2*y2-y1
    print("two-cutoff extrapolation %.8f, difference %.3g"%(C(*ext),abs(C(*ext)-C(*extold))))
    print("single-bond constant %.9f, log coefficient %.9f"%(single,pi/4-.5))

def stationary():
    # G(t)-pi from its absolutely convergent integral on v>0.
    # Verify the t^(-3/2) envelope by an oscillatory weighted quadrature,
    # splitting at r=sqrt(1+v^2)=2.
    for t in [1.,3.,13.,76.,247.,901.]:
        a=quad(lambda v:np.sin(t*np.hypot(v,1))/(1+v*v)**1.5,0.,np.sqrt(3),limit=300)[0]
        b=quad(lambda r:1./(r*r*np.sqrt(r*r-1.)),2.,np.inf,weight="sin",wvar=t,limit=300)[0]
        err=2*abs(a+b)/t
        assert err<=8.*t**(-1.5)
    print("oscillatory dimer tail bound passed")

if __name__=="__main__":
    symbolic()
    check_kernels()
    check_spin_normalization()
    tails()
    stationary()
    bulk_constant()
