"""Narrower arithmetic gaps. Test tilted root equations, variance,
frequency identity, height and endpoint estimates in NOTES sections 2-5.
The inequalities in the proof are analytic, including the infinite tails.
"""
import numpy as np
from numpy.linalg import inv,solve,norm
from numpy.polynomial.legendre import leggauss
from test_finite_grid import Family
from itertools import product
rng=np.random.default_rng(480771)

def arithmetic():
    R=.351
    r=.15
    i=np.arange(1.,2001.)
    d=i-.002
    A=2*r*R/((d-r)**2-R**2)
    B=.5*np.log((1-R**2/(d+R)**2)/(1-R**2/(d-R)**2))
    C=2*R**3/((d-R)*((d-R)**2-R**2))
    K=2*R**2/((d-r-R)*(d-2*r))
    print("first 4 sums A+B and 2K",sum(A[:4]+B[:4]),sum(K[:4]))
    print("bounds on tails times n^2",max((i**2*(A+C))[4:]),max((i*i*K)[4:]))
    assert sum(A[:4]+B[:4])<.386 and sum(K[:4])<.863
    assert max((i**2*(A+C))[4:])<.14 and max((i*i*K)[4:])<.3
    assert .386+.14/4<.43 and .863+.30/4<.95
    for b,lim,ng in [(.499,.875,1),(1.499,.24,2)]:
        assert .5*np.log((b+R)/(b-R))<lim
        assert np.exp(lim+ng*.43+.05)<4
    meanplus=(np.sqrt(R**2-r**2)-r*np.arccos(r/R))/np.pi
    print("arcsine E(t-r)+",meanplus,"times 3",3*meanplus)
    assert meanplus<.048 and 3*.048<r
    assert R*R/(1-.95)<2.5
    assert np.pi*.5*.6/.2<5 and .1/np.pi>.03
    assert 1/6>.16 and 20/.03<700
    assert .16/(4*np.pi)>.012
    assert (.012*.199)**2/(2*.702)>3e-6
    assert np.max(.702*i**2/((i-.503)*(i+.197)))<1.2
    assert np.max(.5*K*i**2)<.36
    assert 4/.702-1.2*(2*1.7+.5)>1
    assert 700*(1+.36*(2*1.7+.5))<2000
    assert 2000*np.sqrt(2)/3e-6<1e9
    assert 1e9/(2*1e13)<.001
    print("min three-axis separation",.5-3*.151)
    assert .5-3*.151>.04

def endpoints(N,noisy=True):
    q=2/(N+1)
    return q*(np.arange(N)[:,None]+np.array([.15,.85])[None,:]
        +noisy*.001*rng.uniform(-1,1,(N,2)))

def moments(G,weights):
    n=G.N
    v=weights.copy()
    v/=v.sum(axis=1,keepdims=True)
    # iterate barycentres of product times marginal weights
    c=G.m.copy()
    for _ in range(80):
        H=v.copy()
        for i in range(n):
            H[i]*=np.prod(abs(G.x[i,:,None]-np.delete(c,i)),axis=1)
        H/=H.sum(axis=1,keepdims=True)
        b=(H*G.x).sum(axis=1)
        assert abs(b-G.m).max()<=.15*G.q
        if max(abs(b-c))<2.e-15:break
        c=b
    K=np.zeros((n,n))
    for i in range(n):
        for j in range(n):
            if j!=i:
                x=G.x[i]
                K[i,j]=np.sum(H[i]*(x-c[i])**2/((x-c[j])*(c[i]-c[j])))
    var=(H*(G.x-c[:,None])**2).sum(axis=1)
    assert K.min()>=0 and max(norm(K,1),norm(K,np.inf))<.95
    return c,K,solve(np.eye(n)-K,np.diag(var)).sum(axis=0)

def tilted_law():
    n=3
    e=endpoints(n)
    G=Family(e,n=48)
    G.q=2/(n+1)
    grid=np.array(np.meshgrid(*G.x,indexing="ij"))
    diff=np.prod([grid[i]-grid[j] for i in range(n) for j in range(i)],axis=0)
    Vand=diff*np.prod(np.array(np.meshgrid(*abs(G.weights),indexing="ij")),axis=0)
    print("testing direct 3D quadrature with tilts")
    for s in [.05,.4,3.]:
        for mode in ("log","cos","lin"):
            f=(lambda y: np.log(s*s+y)) if mode=="log" else (
                (lambda y: np.cos(11*y)) if mode=="cos" else (lambda y: y))
            L=(1/(s*s+G.a)) if mode=="log" else np.ones(n)*(11 if mode=="cos" else 1)
            fvals=f(grid)
            S=fvals.sum(axis=0)
            for arg in [-.049,.01,.049]:
                lam=arg/(G.q*max(L))
                tilt=np.exp(lam*f(G.x))
                prob=Vand*np.exp(lam*S)
                prob/=prob.sum()
                c,K,rows=moments(G,abs(G.weights)*tilt)
                cross=np.stack([np.ravel(y-(y*prob).sum()) for y in grid])
                cov=(cross*prob.ravel())@cross.T
                assert max(abs(cov.sum(axis=0)-rows))<5.e-12 and np.min(cov)>-1.e-13
                assert max(rows)<=2.5*G.q**2
                assert abs(np.sum(grid.sum(axis=0)*prob)-sum(c))<1.e-12
                var=(prob*(S-(S*prob).sum())**2).sum()
                assert var<= L@cov@L+1.e-10 and L@cov@L <= 2.5*G.q**2*(L@L)
                fmean=(S*Vand).sum()/Vand.sum()
                lg=np.log(np.sum(Vand*np.exp(lam*(S-fmean)))/Vand.sum())
                assert abs(lg)<=1.25*lam**2*G.q**2*(L@L)
                # stochastic ordering under the full density
                if s==.4 and arg>0.04:
                    print("  mode",mode,"tilt",lam,"row covariance sums/q^2",rows/G.q**2,
                          "variance ratio",var/(G.q**2*(L@L)),"log mgf",lg)

def momentum(F):
    # Real part of p on each positive cut, by integrating p' over bands.
    x,w=leggauss(140)
    angle=(x+1)*np.pi/4
    c,s=np.cos(angle),np.sin(angle)
    mass=[]
    for lo,hi in zip(np.r_[0,np.sqrt(F.b[:-1])],np.sqrt(F.a)):
        k=lo+(hi-lo)*s*s
        slope=(hi-lo)*np.pi/2*s*c
        z=k[:,None]**2
        dp=np.prod(abs(z-F.c)/np.sqrt((z-F.a)*(z-F.b)),axis=1)
        mass.append(w@(slope*dp))
    return np.cumsum(mass)/np.pi

def approx(N):
    e=endpoints(N)
    G=Family(e)
    G.q=q=2/(N+1)
    c,K,rows=moments(G,abs(G.weights))
    mm=momentum(G)
    P=G.omega*G.D
    i=np.arange(1,N+1)
    ell=np.sqrt(q/i)
    height=np.array([G.v(j) for j in range(N)])
    print("N",N,"max center offset/q",max(abs(c-G.m))/q,
      "K norms",norm(K,1),norm(K,np.inf),"omega rel error",max(abs(mm/G.omega-1)))
    print("  omega*D",min(P),max(P),"max v/ell",max(height/ell),"max row var/q^2",max(rows/q**2))
    assert max(abs(c-G.c))/q<1e-5
    assert max(abs(mm/G.omega-1))<1e-5
    assert min(P)>.99999 and max(P)<20.01
    assert np.max(abs(G.den/G.D[:,None]-(np.eye(N)-K)))<1.e-5
    assert max(height/ell)<200 and max(height)<5*np.sqrt(q)
    assert min(G.omega/np.sqrt(i*q))>.03 and max(G.omega/np.sqrt(i*q))<6
    assert min(G.D*np.sqrt(i*q))>.16 and max(G.D*np.sqrt(i*q))<700
    T=1/(G.b[:,None]-c)-1/(G.a[:,None]-c)
    normed=q*T*np.sqrt(i[None,:]/i[:,None])
    assert min(normed.sum(axis=0))>1
    lamb=np.array([G.P(y)**2/(2*y*np.prod(y-np.delete(e.ravel(),k))) for k,y in enumerate(e.ravel())])
    assert min(abs(lamb)*i.repeat(2))>3e-6
    I=np.zeros((2*N,N))
    I[1::2]=np.eye(N)/lamb[1::2,None]
    I[0::2]=-np.eye(N)/lamb[0::2,None]
    R=I@solve(T.T,G.den.T)
    print("  min weighted T column sum*q",min(normed.sum(axis=0)),
          "right inverse norm",norm(R,np.inf),"residual",norm(G.jac()@R-np.eye(N)))
    assert norm(R,np.inf)<1.e9 and norm(G.jac()@R-np.eye(N))<1e-4

if __name__=="__main__":
    arithmetic()
    tilted_law()
    for N in [2,3,5,7]:
        approx(N)

