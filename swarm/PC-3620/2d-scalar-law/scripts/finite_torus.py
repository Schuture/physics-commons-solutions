"""Numerical checks of finite gap identity, Abel map, density, uniform bounds.
All inequalities are proved independently in the notes."""
import numpy as np
from itertools import product
from scipy.special import logsumexp
pi=np.pi
rng=np.random.default_rng(20261224)

def setup(m):
    h=1./(m-.5)
    return (np.arange(m)+.5)*h, .3*h

def geom(c,a,u):
    m=len(c)
    D=u[:,None]-c[None,:]
    np.fill_diagonal(D,1)
    DM=u[:,None]-u[None,:]
    np.fill_diagonal(DM,1)
    DC=c[:,None]-c[None,:]
    np.fill_diagonal(DC,1)
    DD=D*D-a*a
    np.fill_diagonal(DD,1)
    disc=np.prod(np.sqrt(DD)*np.sign(D),axis=1)
    CR=c[:,None]-u[None,:]
    A=np.empty((m,m))
    B=A.copy()
    for i in range(m):
        A[i,:]=np.sqrt(c[i]/u)*np.prod(np.delete(u[:,None]-c[None,:],i,axis=1),axis=1)/disc
        B[i,:]=np.sqrt(u[i]/c)*disc[i]/DM[i,:].prod()*np.prod(np.delete(CR,i,axis=1),axis=1)/np.prod(DC,axis=1)
    speed=2*np.sqrt(u)*disc/np.prod(DM,axis=1)
    return A,B,speed,disc

def trial(m,phi,z):
    c,a=setup(m)
    u=c+a*np.cos(phi)
    A,B,speed,disc=geom(c,a,u)
    du=-a*np.sin(phi)*speed
    V=-2*a*np.cos(phi).sum()
    ddu=np.empty(m)
    for j in range(m):
        rate=du[j]/(2*u[j])
        for k in range(m):
            if k!=j:
                rate+=du[j]*(u[j]-c[k])/((u[j]-c[k])**2-a**2)-(du[j]-du[k])/(u[j]-u[k])
        ddu[j]=-a*np.cos(phi[j])*speed[j]**2+du[j]*rate
    F=np.prod(z-u)
    Fx=-F*np.sum(du/(z-u))
    Fxx=Fx**2/F-F*np.sum(ddu/(z-u)+(du/(z-u))**2)
    R=z*np.prod((z-c)**2-a*a)
    err=abs((F*Fxx/2-Fx**2/4+(z-V)*F**2-R)/R)
    assert err<2e-11
    e1=np.linalg.norm(A@B-np.eye(m),np.inf)
    e2=np.linalg.norm(A@speed-2*np.sqrt(c),np.inf)
    ratioA=np.linalg.norm(A,np.inf)/(5*m*m)
    ratioB=np.linalg.norm(B,np.inf)/(16*m**4)
    assert ratioA<=1 and ratioB<=1 and e1<1e-10 and e2<1e-10
    D0=np.prod([c[j]-c[i] for i in range(m) for j in range(i+1,m)])
    D1=np.prod([u[j]-u[i] for i in range(m) for j in range(i+1,m)])
    actual=np.linalg.det(A)
    rhs=np.prod(np.sqrt(c/u))*D0*D1/np.prod(abs(disc))
    errdet=abs(actual/rhs-1)
    assert actual>0 and errdet<1e-10
    return [err,e1,e2,errdet,ratioA,ratioB]
def density(c,a,phi,tilt=False):
    u=c+a*np.cos(phi)
    val=np.zeros(u.shape[:-1])
    if tilt:
        val=val-.5*np.log(u).sum(axis=-1)
    for i in range(len(c)):
        for j in range(i):
            val+=np.log(u[...,i]-u[...,j])-.5*np.log(((u[...,i]-c[j])**2-a*a)*((u[...,j]-c[i])**2-a*a))
    return val

def checks():
    print("max rel. polynomial error, inverse, speed, det errors and two norm ratios")
    for m in [1,2,4,8,12,20]:
        arr=[]
        for n in range(60):
            phi=rng.uniform(-pi,pi,m) if n>4 else rng.integers(0,2,m)*pi
            arr.append(trial(m,phi,rng.normal()+.4j))
        print(m,*[f"{e:.4g}" for e in np.max(arr,axis=0)])
    print("tilt and row constants")
    for m in [2,3,10,100,1000,10000,100000]:
        c,a=setup(m)
        osc=np.exp(.5*np.log((c+a)/(c-a)).sum())
        row=-.5*np.log1p(-(.6/np.arange(1,m))**2).sum()
        assert osc<=3*m and row<9/16
        print(m,f"tilt={osc:.5g} bound={3*m} row_bound={row:.5g}")
    print("conditional log-oscillation and TV worst ratios to bounds")
    maxosc=maxtv=0
    for m in [2,3,6,12]:
        c,a=setup(m)
        for _ in range(100):
            i,j=rng.choice(m,2,replace=False)
            phis=np.tile(rng.uniform(0,2*pi,m),(256,1))
            phis[:,i]=2*pi*np.arange(len(phis))/len(phis)
            phis[:,j]=0
            l1=density(c,a,phis)
            phis[:,j]=pi
            l2=density(c,a,phis)
            bound=-np.log1p(-(.6/(i-j))**2)
            maxosc=max(maxosc,np.ptp(l1-l2)/bound)
            tv=.5*np.sum(abs(np.exp(l1-logsumexp(l1))-np.exp(l2-logsumexp(l2))))
            maxtv=max(maxtv,tv/(bound/4))
    print(maxosc,maxtv)
    assert maxosc<1+1e-10 and maxtv<=1
    print("quadrature of untilted mean, tilted mean, standard deviation and subgaussian mgf ratio")
    for m,n in [(2,80),(3,32),(4,16),(5,10)]:
        c,a=setup(m)
        phis=2*pi*np.indices((n,)*m).reshape(m,-1).T/n
        V=-2*a*np.cos(phis).sum(axis=1)
        L1=density(c,a,phis)
        L1-=logsumexp(L1)
        L2=density(c,a,phis,True)
        L2-=logsumexp(L2)
        assert abs(np.exp(L1)@V)<1e-12
        ratio=max(logsumexp(L1+b*V)/(m*(3./(m-.5)*b)**2/8) for b in [.02,1,3,6,9])
        assert ratio<=1 and np.max(L2-L1)<np.log(3*m)
        print(m,*[f"{x:.6g}" for x in [np.exp(L1)@V,np.exp(L2)@V,(np.exp(L2)@(V*V))**.5,ratio]])
if __name__=="__main__":
    checks()
