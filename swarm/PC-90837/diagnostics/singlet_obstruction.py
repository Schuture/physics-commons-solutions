"""Test physical, projected, near-singlet counterexamples to a proposed estimate."""
from math import comb,factorial,sin,cos,pi
from itertools import permutations,product
import numpy as np
from scipy.optimize import brentq
from winding_checks import ground
from strict_twist import ht

def J(b):
    return np.array([[(-1)**r if r+s==b else 0 for s in range(b+1)] for r in range(b+1)])/np.sqrt(b+1)

def block(b):
    u=np.zeros((b+1,b+1,2,2))
    for k in range(b):
        for i,j in product(range(2),repeat=2):
            v=b-1-k
            def c(a,z):
                return np.sqrt(comb(b-1,a)/comb(b,a+z))
            u[k+i,v+j,i,j]+=J(b-1)[k,v]*c(k,i)*c(v,j)
    w=u.reshape((b+1)**2,4)
    lam=(b-1)/(3*(b+1));h=((b+1)/(2*b))**2
    g=J(1).reshape(4)
    assert abs(w.T@w-h*((1-lam)*np.eye(4)+4*lam*np.outer(g,g))).max()<1.e-13
    return w

def rotation(t):
    return np.array([[cos(t),-sin(t)],[sin(t),cos(t)]])

def physical(w,y,m,b):
    y=y.reshape([4]*m)
    for _ in range(m):
        y=np.tensordot(y,w,axes=(0,1))
    return y.ravel()

def virtual(s,t):
    m=len(s);v=rotation(t)@J(1)
    y=v.ravel()
    indices=[0,2*s[0]+1]
    for i,j in enumerate(s[1:]):
        y=np.kron(y,v.ravel())
        indices.extend([2*i+2,2*j+1])
    return y.reshape([2]*(2*m)).transpose(np.argsort(indices)).ravel()

def segments(s,pins):
    """Lengths after cutting each cycle at the positions with pin true."""
    m=len(s);seen=set()
    op=[];cl=[]
    for i in range(m):
        if i in seen:continue
        x=i;C=[]
        while x not in seen:
            C.append(x);seen.add(x);x=s[x]
        r=np.flatnonzero([pins[j] for j in C])
        if len(r):
            op.extend(np.diff(np.r_[r,len(C)+r[0]]))
        else:
            cl.append(len(C))
    return op,cl

def estimates(s,lam,t):
    m=len(s)
    values=np.zeros(5)
    for pins in product([0,1],repeat=m):
        r=sum(pins)
        op,cl=segments(s,pins)
        a=(1-lam)**r*lam**(m-r)*4**len(cl)
        c=np.prod([cos(k*t) for k in cl])
        d=np.prod([cos(k*t) for k in op])
        values+=a*np.array([1,c*c,c*d,sum(k*k for k in op+cl),
                           c*c*2*sum(sin(k*t)**2 for k in op)])
    assert values[3]<=6*m*values[0]
    return values

def casimir(b,n,y):
    v=y.reshape([b+1]*n)
    Q=0.
    for a in [np.diag(b/2-np.arange(b+1)),np.diag(np.sqrt(np.arange(b,0,-1)*np.arange(1,b+1)),1)]:
        op=0.
        for j in range(n):
            op=op+np.moveaxis(np.tensordot(a,v,axes=(1,j)),0,j)
        if Q==0.:
            z=float((op*v).sum())
        Q+=float((op**2).sum())
    return Q+z

def instance(b,m):
    w=block(b);lam=(b-1)/(3*(b+1));h=((b+1)/(2*b))**2
    n=2*m
    r,p,E,g=ground(b,n)
    p/=np.prod([np.array([comb(b,j) for j in range(b+1)])[t] for t in r.T],axis=0)**.5
    v=np.zeros((b+1)**n)
    v[r@((b+1)**np.arange(n-1,-1,-1))]=p*(-1.)**r[:,::2].sum(1)
    v/=np.linalg.norm(v)
    for i in range(m):
        v=np.tensordot(v.reshape((b+1)**2,-1),w,axes=(0,0)).ravel()
    t=pi/(m+1)
    pts=list(permutations(range(m)))
    def f(s,t):
        return v@virtual(s,t)
    zs=np.array([f(s,t) for s in pts])
    assert abs(zs.sum())<1.e-9 and min(f(s,0) for s in pts)>1.e-12
    tx=.73*t
    assert abs(sum(f(s,tx) for s in pts)/sum(f(s,0) for s in pts)-sin((m+1)*tx)/(m+1)/sin(tx))<1.e-10
    s=pts[np.argmin(zs)]
    a=t if abs(zs.min())<1.e-11 else brentq(lambda a:f(s,a),0,t)
    e=estimates(s,lam,a)*h**m
    x=physical(w,virtual(s,0),m,b)
    y=physical(w,virtual(s,a),m,b)
    assert np.max(abs(np.r_[x@x,y@y,x@y]-e[:3]))<1.e-10
    Q=casimir(b,n,y)
    assert abs(Q-e[4])<1.e-9
    assert Q<=12*m*a*a*e[0]
    print("b,m",b,m,"root",a,"permutation",s,"sum error, zero error",abs(zs.sum()),abs(f(s,a)),
          "cosine overlap",x@y/(np.linalg.norm(x)*np.linalg.norm(y)),"mean Casimir",Q/(y@y))

def large(b,m):
    # Take a cycle permutation at the bound for the rotation angle.
    # Check the estimate on the characteristic polynomial transfer directly.
    a=pi/(m+1);d=(b-1)/(3*(b+1))
    V=np.kron(np.eye(2),rotation(a))
    j=np.eye(2).ravel()/np.sqrt(2)
    D=d*np.eye(4)+(1-d)*np.outer(j,j)
    u=1+3*d**m
    y=1+d**m*(4*cos(m*a)**2-1)
    f=np.trace(np.linalg.matrix_power(D@V,m))
    assert y<=u+1.e-12 and f/u>=1-3*m*a*a
    print("cycle estimate only b,m",b,m,"norm-squared ratio",y/u,"cosine overlap",f/np.sqrt(u*y))

if __name__=="__main__":
    for b in [1,2,3,4]:
        for m in [2,3,4,5]:
            if (b+1)**(2*m)<600000:instance(b,m)
        for m in [10,100,1000,10000]:large(b,m)

