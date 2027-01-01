"""Two three-stream targets. Nothing here depends on a synthesized field."""
import numpy as np

# +/- and stationary velocities, each with a continuous 2D distribution.
ZC = np.array([-.5, 0., .5])+1j
RADIUS = .2
TF = .5
BASE = np.array([.082, .088, .076])
ADD = np.array([.011, .013, .014])
SHIFT = np.array([.57, -.48, .31])
CYCLE = .066*np.array([[-1,1,0],[1,0,-1],[0,-1,1.]])
PC = np.array([-1., 0., 1.])
MASS = 4*BASE + .5*ADD
M = np.sum(MASS)
OUTER = 2.35

def bump(x, half=.5, flat=0., cdf=True):
    """C2 even cap. Flat to flat, quintic fall to zero at half."""
    u = np.abs(x)
    y = np.clip((u-flat)/(half-flat),0.,1.)
    if cdf:
        integral = np.minimum(u,flat) + (half-flat)*y*(1-y**3*(2.5-y*(3-y)))
        return (half+flat)*.5 + np.sign(x)*integral
    return 1-y**3*(10-y*(15-6*y))

def rho(x, species, sign, cdf=True):
    """Density or spatial integral for the given spectral patch."""
    r = BASE[species]*bump(x,OUTER,1.65,cdf) + ADD[species]*bump(x-SHIFT[species],cdf=cdf)
    for j in range(3):
        r = r+sign*CYCLE[species,j]*bump(x-PC[j],cdf=cdf)
    return r

def Kbars(z):
    """Action of the three uniform-in-angle patches. Exact logarithmic average."""
    z = np.asarray(z)[...,None]
    a = RADIUS
    r = np.abs(z-ZC)
    u = np.minimum(1.,(r/a)**2)
    # cumulative of squared radius is 3u-3u^2+u^3
    g = .5*(3*(u-1)-1.5*(u*u-1)+(u**3-1)/3)
    return (np.log(np.abs(z-ZC.conj()) / np.maximum(r,a))-g)/z.imag

def draw(n, seed, signs=(1,-1)):
    """Couple the profiles by common random numbers including the exact pole list."""
    rng = np.random.default_rng(seed)
    s = rng.choice(3, n, p=MASS/M)
    radius = RADIUS*np.sqrt(1-rng.random(n)**(1/3))
    z = ZC[s]+radius*np.exp(2j*np.pi*rng.random(n))
    zeta = np.sqrt(rng.uniform(.25,4.,n))*np.exp(2j*np.pi*rng.random(n))
    probs = MASS[s]*rng.random(n)
    L = n/M
    data = {}
    for sign in signs:
        left,right = np.full(n,-OUTER),np.full(n,OUTER)
        for _ in range(52):
            u = (left+right)/2
            mask = rho(u,s,sign)<probs
            left[mask],right[~mask]=u[mask],u[~mask]
        u = (left+right)/2
        disp = np.sum(Kbars(z)*(rho(u[:,None],np.arange(3),sign)-MASS/2),axis=1)
        data[sign] = ((u-disp)*L,u*L)
    return z, zeta, data

def quadrature(nr,nt,split=False):
    # nodes in radial coordinate with Gauss-Legendre measure, periodic in angle
    r,w = np.polynomial.legendre.leggauss(nr)
    r,w=(r+1)/2,w/2
    if split:
        ends = np.array([0,.073/RADIUS,.154/RADIUS,1])
        r = (ends[:-1,None]+np.diff(ends)[:,None]*r).ravel()
        w = (np.diff(ends)[:,None]*w).ravel()
        nr*=3
    w=w*6*r*(1-r*r)**2
    p=(r[:,None]*np.exp(2j*np.pi*np.arange(nt)/nt)).ravel()
    z=(ZC[:,None]+RADIUS*p).ravel()
    weights=np.tile(np.repeat(w/nt,nt),3)
    s=np.repeat(np.arange(3),nr*nt)
    return z,weights,s

def integral_matrix(z,w,s):
    """Off-diagonal quadrature, with self term removing the error for constant data
    on each node's own patch. Smooth other-patch interactions are integrated directly."""
    kn = Kbars(z)
    n=len(z)
    K=np.empty((n,n))
    for i in range(0,n,128):
        sl=slice(i,min(i+128,n))
        zp=z[sl,None]
        j=np.arange(i,sl.stop)
        l=np.arange(len(j))
        d=np.abs(zp-z)
        d[l,j]=1
        K[sl] = w*np.log(np.abs(zp-z.conj())/d)/zp.imag
        K[j,j]=0
        K[j,j]=kn[j,s[j]] - np.sum(K[sl]*(s[sl,None]==s),axis=1)
    return K

def predict(edges,nr=8,nt=24,signs=(1,-1),t=TF,tol=1e-12,split=False,callback=None):
    """Return cumulative observables [three counts, intensity, three core counts]
    in units of L. Neither samples nor fields enter. Solve the kinetic quadrature
    u_i = X - v_i T + sum_j int K_ij [F_0j(u_i)-F_0j(u_j)].
    """
    from time import perf_counter
    start=perf_counter()
    z,w,s=quadrature(nr,nt,split)
    K=integral_matrix(z,w,s)
    kn=Kbars(z).T[:,:,None]
    # Core readout is a nested Jensen weight inside each spectral disk
    r=np.abs(z-ZC[s])
    core=np.clip(np.log(.154/r)/np.log(.154/.073),0,1)
    obs=np.vstack((np.arange(3)[:,None]==s,4*z.imag,(np.arange(3)[:,None]==s)*core))*w
    u0=edges[None,:]+4*z.real[:,None]*t
    out={}
    for sign in signs:
        def obs_at(u):
            return (obs@rho(u,s[:,None],sign)).T
        launch=obs_at(np.broadcast_to(edges[None,:],u0.shape))
        free=obs_at(u0)
        u=u0.copy()
        for step in range(100):
            f=rho(u,s[:,None],sign)
            new=u0-K@f
            for j in range(3):
                new += kn[j]*rho(u,j,sign)
            err=np.max(np.abs(new-u))
            u=.85*new+.15*u
            if err<tol:
                break
        if err>=tol:
            raise RuntimeError('kinetic quadrature stalled')
        kin=obs_at(u)
        if callback is not None: callback(sign,edges,z,w,s,K,u)
        # isolated-position launch control has H(y)=F0(y) in (3)
        y=np.broadcast_to(edges[None,:],u0.shape).copy()
        for step_iso in range(100):
            new=edges[None,:]-K@(rho(y,s[:,None],sign)-MASS[s,None]/2)
            err_iso=np.max(abs(new-y))
            y=.65*new+.35*y
            if err_iso<tol: break
        if err_iso>=tol: raise RuntimeError('control quadrature stalled')
        print('quadrature',nr,nt,'sign',sign,'steps',step,step_iso,'resid',err,err_iso,'elapsed',perf_counter()-start,flush=True)
        out[sign]=np.array([launch,kin,free,obs_at(y)])
    return np.array([out[sign] for sign in signs])

if __name__=='__main__':
    e=np.arange(-4,4.001,.25)
    res=predict(e)
    print('mass',M,MASS,'res',res.shape)
    cells=np.diff(res,axis=2)/.25
    print('Xmid    A      B      free     A-B   stream A free subtraction')
    for x,a,b,c in zip((e[1:]+e[:-1])/2,cells[0,1],cells[1,1],cells[0,2]):
        print('%7.3f   %5.3f  %5.3f  %5.3f  %+6.3f  '%(x,a[3],b[3],c[3],a[3]-b[3]),np.round(a[:3]-c[:3],3))
