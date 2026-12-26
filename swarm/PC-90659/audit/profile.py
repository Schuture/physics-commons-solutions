"""Boundary majorant and two primitives for the angular proof in Lean."""
import cmath
from math import log, atan, sqrt
import numpy as np
rng=np.random.default_rng(320971)
def w(u,s): return u*1j-s
def a(u,s): return log((u*u+s*s)/(1+u*u))/2+1j*atan(s/u)
def F(u,s): return s/w(u,s)**2
def G(u,s): return u*1j/w(u,s)+a(u,s)
def J(u,s): return -(u*1j+w(u,s))*a(u,s)+w(u,s)
def T(u,s):
    c=u*1j; L=a(u,s)
    return c*c/w(u,s)-c*L**2-w(u,s)*(L**2-2*L+2)
def P(u,s): return (1-s)*G(u,1)-(1+s)*G(u,-1)-J(u,1)-J(u,-1)+2*J(u,s)
def prim(u,s): return G(u,s)*P(u,s)+(G(u,1)+G(u,-1))*J(u,s)-2*T(u,s)
def diff(f,u,s):
    h=1e-5*min(1,abs(s)+u)
    return (f(u,s+h)-f(u,s-h))/(2*h)
def check_prims():
    worst=0
    for u in np.geomspace(.001,30,30):
        for s in [-1,-.4,0,.1,1]:
            for f,y in [(a,-1/w(u,s)),(G,F(u,s)),(J,G(u,s)),(T,G(u,s)**2),(prim,F(u,s)*P(u,s))]:
                r=abs(diff(f,u,s)-y)/(1+abs(y))
                worst=max(worst,r)
                assert r<5e-6
        I=(prim(u,1)-prim(u,-1))/8
        f=1-u*atan(1/u)
        assert abs(I-((1+f)/(1+u*u)-3*f))<1e-11
    print("primitive derivative checks",750,"worst scaled error",worst)
    print("endpoint checks",30)
def check_bounds():
    n=250000
    shape=(n,2)
    q=10**rng.uniform(-10,6,(n,1))
    u=10**rng.uniform(-9,8,(n,1))
    s=rng.uniform(-1,1,shape)
    s[:n//2]+=rng.choice([-1,1],(n//2,2))*q[:n//2]/2
    s[n//2:3*n//4]=rng.choice([-1,1],(n//4,2))+rng.uniform(-1,1,(n//4,2))*q[n//2:3*n//4]
    s[3*n//4:,1]=s[3*n//4:,0]+rng.uniform(-1,1,n//4)*q[3*n//4:,0]
    s[-30:,1]=s[-30:,0]
    v=rng.uniform(-1,1,shape)
    y=1-s*s-q*q/4+q*s*v
    d=s[:,0]-s[:,1]
    q0=q[:,0]
    D=d**4+2*d**2*y.sum(1)+(y[:,0]-y[:,1])**2
    mask=(y>0).all(1)
    assert np.all(D[mask]>=d[mask]**4-1e-10)
    K=np.zeros(n)
    ii=mask & (D>0)
    K[ii]=d[ii]**2/np.sqrt(D[ii])
    K0=(abs(s)<=1).all(1)*abs(d)/2
    assert np.max(K)<=1+1e-12
    assert np.all(np.abs(abs(s[y>0])-np.broadcast_to(q/2,shape)[y>0])<=1+1e-10)
    edge=abs(abs(s)-1)
    J=1+edge**(-.5)
    small=q0<=1
    core=small & (abs(s)<=2).all(1)
    assert np.all(abs(D[core]-4*d[core]**2)<=300*q0[core])
    ratio=abs(K[small]-K0[small])/(np.sqrt(q0[small])*J[small].prod(1))
    assert np.max(ratio)<=20
    W=abs(s)/(s*s+u*u)
    Bu=np.where(u<=1,u**(-.25),u**(-.75))
    H=(abs(abs(s)-q/2)<=1).astype(float)+(abs(s)<=3)*(J+abs(s)**(-.75))
    assert np.all((W*J)[core]<=4*(Bu*H)[core]+1e-10)
    large=(q>1) & (y>0)
    assert np.all((q**.25*W)[large]<=4*(Bu*H)[large]+1e-10)
    lhs=abs(K-K0*small)*W.prod(1)
    rhs=320*np.where(small,np.sqrt(q0),1/np.sqrt(q0))*Bu[:,0]**2*H.prod(1)
    assert np.all(lhs<=rhs+1e-10)
    # Second envelope, the translates used in SliceMajorant.lean.
    def wall(t):
        x=abs(t)
        return (x<=2)*(1+np.where(x==0,0.,np.maximum(x,1e-300)**(-.75)))+(x==0)
    E=wall(s)+wall(s-1)+wall(s+1)+wall(s-q/2)+wall(s+q/2)
    bound=320*np.where(small,np.sqrt(q0),1/np.sqrt(q0))*Bu[:,0]**2*E.prod(1)
    assert np.all((W*J)[core]<=4*(Bu*E)[core]+1e-10)
    win=abs(abs(s)-q/2)<=1
    assert np.all((q**.25*W)[win]<=4*(Bu*E)[win]+1e-10)
    assert np.all(lhs<=bound+1e-10)
    print("max ratio in product bound with translated envelope",np.max(lhs/np.maximum(bound,1e-100)))
    print("angular and product estimate samples",n)
    print("max angular discrepancy divided by boundary majorant without factor 20",np.max(ratio))
    print("max ratio in product bound",np.max(lhs/np.maximum(rhs,1e-100)))
if __name__=='__main__':
    check_prims()
    check_bounds()
    print("PASS (numerical only)")
