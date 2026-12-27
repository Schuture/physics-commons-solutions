"""Small examples for 4U-4V. Includes the no-bias section measure and
a comparison of row and column losses for angular transfer in the block law."""
import numpy as np
from scipy.special import ndtr
from scipy.integrate import quad
from check_chart import Chart,section
from stealth import C,J,rotation
from check_angles import mat,ray,jac,diff,angle,monodromy
from scipy.optimize import root
rng=np.random.default_rng(399214)
def blocks():
    a=.006;b=a;p=.3;W=-.014;eps=W**2/p
    h=4;L=48;d=11
    n=(h+2)*L
    A=a*rng.uniform(1.1,1.9,n)
    sets=[np.arange((i+1)*L+d,(i+2)*L-d) for i in range(h)]
    def law(x,decoupled):
        Y=A.copy()
        for i in range(h):Y[sets[i]]+=x[i]
        P=[]
        for i in range(h):
            z=Y.copy()
            if decoupled:
                for j in range(h):
                    if i!=j:z[sets[j]]=1.5*a
            P.append(monodromy(mat(z,p,W,b)[0][(i+1)*L:(i+2)*L]))
        return np.array(P)
    x0=np.zeros(h)
    phi=[.43]
    for M in law(x0,False):phi.append(angle(M@ray(phi[-1])))
    phi=np.array(phi)
    def f(x,decoupled=False):
        return diff(angle(np.einsum('nij,nj->ni',law(x,decoupled),ray(phi[:-1]))),phi[1:])
    x1=root(lambda x:f(x,True),x0,jac=lambda x:jac(lambda y:f(y,True),x)).x
    D=jac(f,x0);D2=jac(lambda x:f(x,True),x1)
    off=np.max((np.abs(D).sum(1)-np.diag(D))/np.diag(D))
    log=abs(np.linalg.slogdet(D)[1]-np.linalg.slogdet(D2)[1])
    print('split angular map: scaled min, max off-diagonal ratio, shift, log det change, residual',np.min(np.diag(D))/(eps*L),off,max(abs(x1)),log,max(abs(f(x1,True))))
    assert np.min(np.diag(D))/(eps*L)>.20 and off<.02
    assert max(abs(x1))<1.e-5 and log<.01 and max(abs(f(x1,True)))<1.e-9
def one_chart():
    n=9;a=.004;M=6400
    O=Chart(n);XX=rng.uniform(-.5,.5,(M,n))
    Y=section(O,M)
    weights=[]
    for x,y in zip(XX,Y):
        r,c,_=O.solve(x,y,a)
        weights.append(np.exp(-r+.5*((c@c)/a**2-y@y)))
    weights=np.array(weights);weights/=weights.sum()
    x=XX-weights@XX
    ev=np.linalg.eigvalsh(x.T@(x*weights[:,None]))
    print('no bias X covariance and target',ev[[0,-1]],1/12)
    assert ev[0]>.8/12 and ev[-1]<1.2/12
    # second derivative bound on the conditional Gibbs potential
    n=32;O=Chart(n);x,y=O.get();t=5.e-4
    def V(x):
        r,c,_=O.solve(x,y,a)
        return r-.5*((c@c)/a**2-y@y)
    def h(k):
        e=t*np.eye(n)[0];u=np.roll(e,k)
        return (V(x+e+u)-V(x+e-u)-V(x-e+u)+V(x-e-u))/(4*t*t)
    w=np.abs([h(k) for k in range(n//2+1)])
    print('mixed derivative by cyclic distance',w)
    assert abs(w).max()<20*a and w[-4:].max()<w[:2].max()
    # Smooth uniformizing coordinate and integration-by-parts identity
    psi=lambda z: (ndtr(z)-.5)/(2*ndtr(.5)-1.)
    assert abs(psi(-.5)+.5)+abs(psi(.5)-.5)<1.e-14
    for s in (-2.,.2,3.):
        lhs=quad(lambda x:x*np.exp(s*x),-.5,.5)[0]
        rhs=quad(lambda x:s*(.25-x*x)/2*np.exp(s*x),-.5,.5)[0]
        assert abs(lhs-rhs)<1.e-14
def sym(x):
    return np.array([[x[0],x[1]+x[2]],[x[1]-x[2],-x[0]]])
def angular():
    # Empirical block law from physical transfers in a Gaussianized chart
    # single-step rank-one model verified separately by check_variation_chart.py.
    p=.179; m=216; a=.004
    tau=.065
    e=np.array([np.cos(p/2),np.sin(p/2)])
    vec=-J@(2*np.outer(e,e))
    rot=rotation(np.arange(m)*p)
    T=rot.transpose(0,2,1)@vec@rot
    coeff=np.array([T[:,0,0],.5*(T[:,1,0]+T[:,0,1]),.5*(T[:,0,1]-T[:,1,0])]).T
    Q=coeff.T@coeff/m
    err=np.linalg.norm(Q-np.diag([.5,.5,1.]),2)
    print('frame covariance error bound',err,3/(m*np.sin(p)))
    assert err<3/(m*np.sin(p))
    # signed samples cancel odd moments. Normalize the Gaussianizing rotation.
    X=rng.uniform(-.5,.5,(4096,m))
    u=np.vstack([X,-X])@coeff*tau*np.sqrt(12./m)
    H=np.stack([sym(v) for v in u])
    T=np.eye(2)*np.sqrt(1-np.linalg.det(H))[:,None,None]+H
    bar=rotation(.9)@np.array([[1.14,.03],[.0,1./1.14]])
    M=bar@T
    P=M.mean(0); P/=np.sqrt(np.linalg.det(P))
    U=np.linalg.inv(P)@M
    assert abs(U-T).max()<1.e-13
    V=ray(np.arange(120)*np.pi/120)
    v=np.linalg.norm(V@U.transpose(0,2,1),axis=2)
    vi=np.linalg.norm(V@np.linalg.inv(U).transpose(0,2,1),axis=2)
    for q in [.25,.5,1.,1.5]:
        r=2/q
        row=np.mean(v**(-q),axis=0)
        col=np.mean(vi**(q-2),axis=0)
        k=q*(2-q)/4
        schur=row.max()**(1-1/r)*col.max()**(1/r)
        print('q, extrema of row/column loss divided by variance and expected, Schur loss',q, (1-np.array([min(row),max(row),min(col),max(col)]))/tau**2,k,(1-schur)/tau**2)
        assert schur<1-.6*k*tau**2
    def f(v):
        x=v/np.linalg.norm(v,axis=-1,keepdims=True)
        return np.exp(.7*x[...,0]*x[...,1])
    V=ray(np.arange(4096)*np.pi/4096)
    for q in [.25,1.,1.5]:
        F=V@bar.T
        e=abs((f(F)*np.linalg.norm(F,axis=1)**(-q))**(2/q)).mean()-np.mean(f(V)**(2/q))
        print('isometry error',e)
        assert abs(e)<1.e-12
if __name__=="__main__":
    blocks()
    one_chart()
    angular()
