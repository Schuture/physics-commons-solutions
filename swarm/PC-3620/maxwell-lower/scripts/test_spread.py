"""Small numerical checks of the hyperbolic product argument.  No certificates."""
import numpy as np
import mpmath as mp
from scipy.linalg import expm
rng=np.random.default_rng(2526)

def T0(t,h,a,sg):
    return mp.expm(mp.matrix([[0,1],[-(h+sg*a)*t*t,0]]))

def binary():
    mp.mp.dps=45
    rec=[]
    for t in [mp.mpf(1)/16,mp.mpf(1)/64,mp.mpf(1)/1024]:
        for h in [-2,-.2,0,.5,1.9,2]:
            for al in [-.001,1.e-7, .0003, .2]:
                a=mp.mpf(al)
                D=T0(t,h,0,0)**-2*T0(t,h,a,-1)*T0(t,h,a,1)
                F=(D-mp.eye(2))/(a*t*t)
                rec.append((float(-mp.det(F)),float(2*mp.acosh((D[0,0]+D[1,1])/2)/abs(a*t*t)),float(mp.norm(F-mp.matrix([[-1,-2],[0,1]]),2))))
    r=np.array(rec)
    print("binary, -det(F) min, displacement/(a t^2) min, linearization error max:",r[:,0].min(), r[:,1].min(),r[:,2].max())
    assert r[:,0].min() > .5 and r[:,1].min()>1
    for t in [mp.mpf(1)/1024]:
        h,a=mp.mpf(0),mp.mpf('1e-8')
        D=T0(t,h,0,0)**-2*T0(t,h,a,-1)*T0(t,h,a,1)
        print("near t=0, F=", np.array(((D-mp.eye(2))/(a*t*t)).tolist(),dtype=float))

# SPD representation [[X0+X1, X2],[X2, X0-X1]]
def vec(A):
    return np.stack([.5*(A[...,0,0]+A[...,1,1]),.5*(A[...,0,0]-A[...,1,1]),A[...,1,0]],axis=-1)
def mat(x):
    return np.stack([np.stack([x[...,0]+x[...,1],x[...,2]],axis=-1),np.stack([x[...,2],x[...,0]-x[...,1]],axis=-1)],axis=-2)
def lor(x,z):
    return x[...,0]*z[...,0]-(x[...,1:]*z[...,1:]).sum(-1)
def push(G,x):
    return vec(G@mat(x)@G.swapaxes(-1,-2))
def dist(x,z):
    return np.arccosh(np.maximum(1.,lor(x,z)))
def dirs(n):
    th=rng.uniform(0,2*np.pi,n)
    return np.stack([np.cos(th),np.sin(th)],axis=-1)
def pts(n,R):
    r=rng.uniform(0,R,n)
    return np.column_stack([np.cosh(r),np.sinh(r)[:,None]*dirs(n)])
def sphere(c,r,unit):
    v=np.r_[0.,unit]
    v-=lor(v,c)*c
    return np.cosh(r)*c+np.sinh(r)*v/np.sqrt(-lor(v,v))
def ctr(x,p):
    c=(x*p[:,None]).sum(0)
    c/=np.sqrt(lor(c,c))
    for _ in range(300):
        d=dist(c,x)
        V=(x-c*np.cosh(d[:,None]))*np.where(d<1.e-8,1,d/np.maximum(np.sinh(d),1.e-20))[:,None]
        w=(V*p[:,None]).sum(0)
        v=np.sqrt(max(0.,-lor(w,w)))
        if v<1.e-11:
            break
        step=.25
        c=c*np.cosh(step*v)+w*np.sinh(step*v)/v
        c/=np.sqrt(lor(c,c))
    return c

def geom():
    o=np.array([1.,0.,0.])
    err=0.; ge=0.; bar=1e20; convex=1e20
    for _ in range(200):
        n=12; x=pts(n,1.5)
        p=rng.random(n); p/=sum(p)
        G=rng.normal(scale=.4,size=(2,2)); G=expm(G-np.eye(2)*np.trace(G)/2)
        err=max(err,abs(dist(o,push(G,o))-2*np.log(np.linalg.norm(G,2))))
        z=pts(1,2)[0]
        ge=max(ge,max(abs(dist(push(G,x),push(G,z))-dist(x,z))))
        b=ctr(x,p)
        bar=min(bar, np.dot(p,dist(x,z)**2-dist(x,b)**2)-dist(b,z)**2)
        u=dirs(1)[0]
        for h in [.05,1,1.5]:
            t1=dist(sphere(b,h,u),x)**2
            t2=dist(sphere(b,-h,u),x)**2
            convex=min(convex,np.min((t1+t2-2*dist(b,x)**2)/(2*h*h)))
    print("distance formula, isometry errors:",err,ge)
    print("barycentre excess min:",bar,"geodesic convexity ratio min:",convex)
    assert err<1e-9 and ge<1e-9 and bar>-1e-8 and convex>1.-1e-8

def walk():
    # Mix independent signs of a hyperbolic translation (fixed or changing axis).
    # The increments move every point by at least their translation length c.
    o=np.array([1.,0.,0.])
    n=128; a=.025; p=1e-5
    for mode in ["commuting","random axes","outlier"]:
        ns=10000
        y=np.broadcast_to(o,(ns,3)).copy()
        # test exit stopping on an extra more visible radius and on the proof radius
        v=.249*a*a
        T=n*v
        B=np.sqrt(T/(2*p))/4
        other=np.sqrt(T)*2
        first=[np.zeros(ns),np.zeros(ns)]
        for j in range(n):
            alpha=rng.choice([-1.,1.],ns)*a
            if mode=="outlier":
                alpha[rng.random(ns)<1e-4]+=3.
            g=np.exp(alpha/2)
            M=np.zeros((ns,2,2)); M[:,0,0]=g;M[:,1,1]=1/g
            if mode!="commuting":
                u,w=dirs(1)[0]; Q=np.array([[u,-w],[w,u]])
                M=Q@M@Q.T
            y=push(M,y)
            for f,cap in zip(first,[B,other]):
                d=dist(y,o)
                s=(f==0)&(d>cap)
                f[s]=d[s]
        for f,cap in zip(first,[B,other]):
            I=f>0
            if I.any():
                m=np.mean(np.minimum(dist(y[I],o),4*cap)**2)/np.mean(np.minimum(f[I],4*cap)**2)
                print("exit",mode,"B=%.3g"%cap,"fraction",I.mean(),"final/exit cost",m)
        costs=np.array([np.minimum(dist(y,z)**2,T/(2*p)).mean()/T for z in [o,*pts(50,.6)]])
        print("capped second moment / n v, min on sample",mode, costs.min())
        assert costs.min()>.95
    # independent test of exit inequality with a tiny parameter and forced rare large step
    B=1.;T=.0001;n=5000
    G=np.zeros((n,2,2)); G[:,0,0]=np.exp(rng.uniform(-.004,.004,n));G[:,1,1]=1/G[:,0,0]
    yy=pts(n,.007)
    er=0.; r=1.e20
    for d in [1.01,1.5,3.9,4.,6.]:
        w=sphere(o,d,dirs(1)[0])
        ex=np.minimum(dist(push(G,w),o),4*B)**2
        zz=push(G,yy)
        er=max(er,np.mean(dist(yy,o)**2)/T,np.mean(dist(zz,o)**2)/T)
        r=min(r,ex.mean()/min(d,4*B)**2)
    print("bounded-suffix test, premise ratios max:",er, "exit ratio min:",r,"bound:",(1-2*np.sqrt(T)/B)**2)
    assert er<1 and r>=(1-2*np.sqrt(T)/B)**2
if __name__=="__main__":
    binary()
    geom()
    walk()
