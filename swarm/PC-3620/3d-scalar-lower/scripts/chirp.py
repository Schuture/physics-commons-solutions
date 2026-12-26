"""Checks of the two off-diagonal corrections and the rotation limit."""
import numpy as np
from math import pi
from scipy.linalg import expm,expm_frechet
from numpy.linalg import norm,inv
S=np.diag([1.,-1.])
J=np.array([[1.,1.],[-1.,-1.]])
T=np.array([[0.,1.],[0.,0.]])
def R(t):
    return np.diag([np.exp(1j*t),np.exp(-1j*t)])
def bracket(A,B):
    return A@B-B@A
def off(x):
    return x*T+np.conj(x)*T.T
def correction(s,P,k=.68):
    # F=0.13 + (0.42+0.06s) cos(P(angle(s)) + .3)
    phi=.55*s+.76*s*s
    p=.55+1.52*s
    h=np.array([0.,1.,-1.])
    b=np.array([.13,.21+.03*s,.21+.03*s])*np.exp(.3j*h)
    bp=np.array([0.,.03,.03])*np.exp(.3j*h)
    d=-1j*b/(2*k)
    dp=-1j*bp/(2*k)
    D=S*np.sum(d*np.exp(1j*P*phi*h))
    a=h*p-2*k
    e=np.exp(1j*P*(h*phi-2*k*s))
    O=off(d@e)
    x=d/(1j*a)
    xp=dp/(1j*a)-x*h*1.52/a
    X1=off(x@e/np.sqrt(P))
    dX1=off((xp+1j*P*a*x)@e/np.sqrt(P))
    h2=h[:,None]+h
    a2=h2*p-2*k
    e2=np.exp(1j*P*(h2*phi-2*k*s))
    y=2*d[:,None]*x/(1j*a2)
    yp=2*(dp[:,None]*x+d[:,None]*xp)/(1j*a2)-y*h2*1.52/a2
    X2=off((y*e2).sum()/P)
    dX2=off(((yp+1j*P*a2*y)*e2).sum()/P)
    X=X1+X2
    Xp=dX1+dX2
    M,dM=expm_frechet(X,Xp)
    gen=inv(M)@(np.sqrt(P)*(D+O)@M-dM)
    diag=np.sqrt(P)*(D+.5*bracket(O,X1))
    assert norm(diag+diag.conj().T)<1.e-10
    r=min(abs(s-(2*k-.55)/1.52),abs(s-(k-.55)/1.52))
    assert norm(dX2-np.sqrt(P)*bracket(D,X1))<2/(P*r**3)
    return [np.sqrt(P)*r*norm(X),np.sqrt(P)*r**2*norm(gen-diag)]

def transfer(P,k,t,a,b,mul=45):
    # Piecewise constant midpoint quadrature with exact propagators
    N=round((b-a)*P*mul)+2
    x=a+(b-a)*(np.arange(N)+.5)/N
    v=.13+(.42+.06*x)*np.cos(P*(.55*x+.76*x*x)+.3)
    p=np.sqrt(k*k+t/P-v/np.sqrt(P))
    c=np.cos((b-a)*P/N*p)
    s=np.sin((b-a)*P/N*p)
    A=np.stack([c,s/p,-s*p,c],axis=-1).reshape(-1,2,2)
    while len(A)>1:
        if len(A)%2: A=np.concatenate([A,np.eye(2)[None,:,:]])
        A=A[1::2]@A[::2]
    B=np.array([[1.,1.],[1j*k,-1j*k]])
    U=inv(B)@A[0]@B
    assert norm(U.conj().T@S@U-S)<1.e-7
    return U
def trial(P,k):
    points=[0,(k-.55)/1.52,(2*k-.55)/1.52,1]
    pts=sorted(x for x in points if 0<=x<=1)
    pieces=list(zip(pts,pts[1:]))
    total=np.eye(2)
    pred=np.eye(2)
    maxnorm=1
    error=0
    t=1.17
    for a,b in pieces:
        l=transfer(P,k,0,a,(a+b)/2)
        r=transfer(P,k,0,(a+b)/2,b)
        F=transfer(P,k,t,a,b)
        X=r@R(t*(b-a)/(2*k))@l
        maxnorm=max(maxnorm,norm(l),norm(r),norm(F))
        error=max(error,norm(F-X))
        total=F@total
        pred=X@pred
    assert maxnorm<4 and error<50/np.sqrt(P)
    return maxnorm,error,norm(total-pred)
for P in [128,512,2048,8192]:
    xs=np.linspace(0,1,151)
    idx=np.minimum(abs(xs-(1.36-.55)/1.52),abs(xs-(.68-.55)/1.52))>=P**(-.5)
    vals=np.array([correction(x,P) for x in xs[idx]])
    assert np.all(vals<10.)
    print('P',P,'scaled gauge and error, max transfer, segment and product error',
          *('%.7g'%x for x in [*vals.max(axis=0),*trial(P,.68)]))
# Local frequency shifts in three actual line problems (same P).
ks=np.sqrt([.22,.31,.47])
P=1026
found=False
for a,b in [(0,0),(.5,.1),(-.9,.1),(.13,-1.5),(3.,-2.),(2.,4.),(-1.3,-.8)]:
    t=np.array([a,b,-a-b])
    traces=[np.trace(transfer(P,k,u,0,1)).real for k,u in zip(ks,t)]
    if a==0 and b==0:
        print('initial traces',traces)
        assert max(abs(x) for x in traces)>2.04
    if max(abs(x) for x in traces)<1.96:
        print('t',t,'traces',traces,'energy sum',sum(ks**2+t/P))
        assert abs(sum(ks**2+t/P)-1)<1.e-12
        found=True
        break
assert found
# Three winding vectors coupled through an integer phase map.
rng=np.random.default_rng(3790)
A=np.array([[2,1,0],[1,1,0],[0,2,1]])
B=np.array([[0,1,1],[0,-1,1],[1,0,1]])
assert abs(np.linalg.det(A+B))>.5
def boost(r,phi):
    a=np.cosh(r); b=np.exp(1j*phi)*np.sinh(r)
    return np.array([[a,b],[np.conj(b),a]])
def determinant_test(n):
    u=np.arange(n)*2*pi/n
    X=np.stack(np.meshgrid(u,u,u,indexing='ij'),-1).reshape(-1,3)
    maps=[]
    jac=[]
    for a,b,phi in zip(A,B,[1.,2.,-.9]):
        # (boost*R(a*x)*boost*R(b*x))_11
        z=np.exp(-2j*(X@a)+1j*phi)*np.tanh(.45)*np.tanh(.7)
        value=(X@(a+b))+np.angle(1+z)
        U=boost(.45,phi)@R(X[17]@a)@boost(.7,0.)@R(X[17]@b)
        assert abs(np.exp(1j*value[17])-U[0,0]/abs(U[0,0]))<1.e-10
        grad=(a+b)[None,:]-2*(z/(1+z)).real[:,None]*a[None,:]
        maps.append(value);jac.append(grad)
    w=np.prod((1+.4*np.cos(maps)),axis=0)
    return np.mean(w*np.linalg.det(np.stack(jac,axis=1)))
for n in [16,32,68]:
    print('degree test',n,determinant_test(n),np.linalg.det(A+B))
assert abs(determinant_test(68)-np.linalg.det(A+B))<1.e-6
# Two axes at fixed total energy. Test irreducible and dependent slopes.
n=120
t=np.arange(n*n).reshape(n,n)/n
def twoaxis(t,vel,frac,beta):
    u=vel*t
    return 2*((np.cosh(.6)**2)*np.cos(u+beta)+np.sinh(.6)**2*np.cos((1-2*frac)*u-.31))
T1=twoaxis(t,1.,.34,.1)
T2=twoaxis(-t,np.sqrt(2.),.34/np.sqrt(2.),.28)
assert np.any((abs(T1)<1.7)&(abs(T2)<1.7))
print('coupled two-axis smallest trace maximum',np.min(np.maximum(abs(T1),abs(T2))))
for P in [.2,.1,.01]:
    k=.74
    q=.07
    p=np.sqrt(k*k-q)
    actual=2*np.cos(P*p)
    ans=2-P*P*(k*k-q)
    print('small period',P,'scaled remainder',abs(actual-ans)/P**4)
    assert abs(actual-ans)<P**4
print('chirp checks passed')
