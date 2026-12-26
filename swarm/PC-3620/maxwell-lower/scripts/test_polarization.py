"""Sum rules and oblique-polarization mismatch on a small periodic example."""
import numpy as np
from test_finite_grid import Family,grid,solve_ivp,solve,norm
from numpy.polynomial.legendre import leggauss
def periodic():
    N=2
    orig=grid(N)*N/(N+1)
    F=Family(orig)
    L=11/F.omega[0]
    difference=np.rint(F.omega*L)/L-F.omega
    def adjust(_,E):
        J=Family(E.reshape(N,2)).jac()
        return J.T@solve(J@J.T,difference)
    E=solve_ivp(adjust,[0,1],orig.ravel(),rtol=2e-12,atol=2e-15).y[:,-1].reshape(N,2)
    return Family(E),L
def trace():
    F,L=periodic()
    q=2/3
    x=np.linspace(0,L,4096,endpoint=False)
    wts,weights=leggauss(160)
    theta=(wts+1)*np.pi/2
    k=np.sqrt(F.m[:,None]+F.r[:,None]*np.cos(theta))
    dk=np.pi/2*F.r[:,None]*np.sin(theta)*weights/(2*k)
    v=np.array([F.v(i,theta) for i in range(F.N)])
    def integral(f):return 2*np.sum(dk*v*f)
    for phi in [np.array([.21,.29]),np.zeros(2),np.array([1.18,3.52])]:
        sol=solve_ivp(lambda t,y:F.velocity(y),[0,L],phi,t_eval=x,method="DOP853",
                  rtol=1.e-12,atol=3.e-14,max_step=.12)
        traj=sol.y.T
        W=np.array([F.V(p) for p in traj])
        Wf=np.fft.fft(W)/len(W)
        a=np.fft.fftfreq(len(W),L/len(W))*2*np.pi
        w0=np.array([F.fw(p,0)[1] for p in traj])
        wp=W-w0*w0
        wpf=np.fft.fft(wp)/len(wp)
        err1=abs(np.mean(W)-2/np.pi*integral(1))
        err2=abs(np.mean(W*W)-8/np.pi*integral(k*k))
        band=sum(abs(wpf[(a>0)&(a<=1)])**2)
        print("phi",phi,"trace errors",err1,err2,"low-frequency power / q",band/q)
        assert max(err1,err2)<1e-8 and band>1e-4*q
        for s in (.24,.48,1.,2.,4.,10.):
            u=np.array([F.fw(p,-s*s)[1]+F.rho(p,s) for p in traj])-s
            e=abs(np.mean(u*u)-2/np.pi*integral(k*k/(k*k+s*s)))
            e1=abs(np.mean(u)-s/np.pi*integral(1/(k*k+s*s)))
            assert e<1e-8 and e1<1e-8
            if s*s>max(abs(W)):
                free=sum(abs(Wf)**2/(4*s*s+a*a))
                test=abs(free-np.mean(u*u))*s**4/max(abs(W))**3
                print("  s",s,"Riccati sum error",e,"moment approximation/bound",test)
                assert test<1. and max(abs(u))<=max(abs(W))/s
    # integrals controlling mass near the low-frequency cutoff
    r=np.geomspace(1.,2.,101)
    assert min(2/np.pi*(r/(1+r)-r/(4+r)))>.1

def mismatch():
    rng=np.random.default_rng(557)
    R=np.diag([-1.,1.,1.])
    worst=100
    for g in np.linspace(.001,1.,1000):
        z=np.sqrt(1-g*g/4)
        p=np.array([-g/2,z,0])
        v=np.array([z,g/2,0])
        e=np.array([0.,0.,1.])
        u=v*np.array([1.,-1.,1.])
        assert abs(v@p)+abs(u@R@p)<1e-12
        b,c=rng.normal(size=2)+1j*rng.normal(size=2)
        for d in [c,0.]:
            M=b*R-d*np.eye(3)
            ratio=max(abs(e@M@e),abs(u@M@v))/abs(b)
            worst=min(worst,ratio)
    print("minimum oblique mismatch / amplitude",worst)
    assert worst>=1-1e-12

def smooth_return():
    # One-dimensional reciprocal grid. The multiplier also mixes components.
    rng=np.random.default_rng(731)
    n=51
    vmax=.12
    b=np.fft.fft(rng.uniform(-vmax,vmax,n))/n
    N=np.arange(-25,26)
    V=np.kron(b[(N[:,None]-N[None,:])%n],np.eye(3))
    J=V[:,3*25:3*26]
    def curve(t):
        p=np.array([-t/2,np.sqrt(1-.25*t*t),0.])
        G=[]
        for nu in N:
            u=p+np.array([nu/12,0.,0.])
            G.append((np.eye(3)-np.outer(u,u))/(1+u@u))
        from scipy.linalg import block_diag
        R=block_diag(*G)
        return V@R@solve(np.eye(3*n)-V@R,J)
    xs=np.linspace(0.,1.,121)
    out=np.array([curve(t) for t in xs])
    K=2.
    vals=np.array([norm(T) for T in out])
    deriv=np.diff(out,axis=0)*120
    diff=np.array([norm(T) for T in deriv])
    edges=norm([norm(curve(i/12)[3*(25+i):3*(25+i)+3]) for i in range(1,13)])
    print("max column norm and derivative",max(vals),max(diff),
          "on-shell l2",edges,"bound",20*K*vmax**2)
    assert max(vals)<4*K*vmax**2 and max(diff)<8*K*vmax**2 and edges<20*K*vmax**2
if __name__=="__main__":
    trace()
    mismatch()
    smooth_return()

