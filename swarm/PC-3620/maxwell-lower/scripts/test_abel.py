"""Period tuning and independent inverse-Abel checks for larger finite-gap examples.
Uses product and cardinal bases with no expanded high-degree polynomials.
Real and complex quadratures are for tests, not an existence proof.
"""
import numpy as np
from numpy.linalg import solve,norm
from scipy.integrate import solve_ivp
rng=np.random.default_rng(251156)
twopi=2*np.pi

class Axial:
    def __init__(self,a,b,steps=48):
        self.a=a
        self.b=b
        self.m=m=(a+b)/2
        self.r=r=(b-a)/2
        self.q=2/(a.size+1)
        self.N=N=a.size
        self.K=steps
        phi=twopi*np.arange(steps)/steps
        self.grid=phi
        y=m[:,None]+r[:,None]*np.cos(phi)
        I=np.eye(N,dtype=bool)[:,None,:]
        raw=np.where(I,1.,(y[:,:,None]-a)*(y[:,:,None]-b))
        lden=.5*(np.sum(np.log(raw),axis=2)+np.log(y))
        c=m.copy()
        for _ in range(40):
            diff=np.where(I,1.,y[:,:,None]-c)
            h=np.exp(np.log(abs(diff)).sum(axis=2)-lden)
            nc=np.sum(y*h,axis=1)/np.sum(h,axis=1)
            if max(abs(c-nc))<=3.e-15:
                break
            c=nc
        assert max(abs(c-nc))<1e-13
        self.c=c
        B=h[:,:,None]*np.where(I,1.,(y-c[:,None])[:,:,None]/diff)
        self.B=B
        self.C=C=B.mean(axis=1)*np.pi
        self.omega=solve(C.T,np.ones(N))
        self.D=np.diag(C)
        self.H=(np.eye(N)-C/self.D[:,None])
        self.T=1/(b[:,None]-c)-1/(a[:,None]-c)
    def h_endpoint(self,z):
        x=z[:,None]
        other=~np.eye(self.N,dtype=bool)
        return np.exp(.5*(np.log(np.where(other,(x-self.c)**2/
                          np.where(other,(x-self.a)*(x-self.b),1.),1.)).sum(axis=1)-np.log(z)))
    def tune(self,change):
        y=solve(self.T.T,self.C.T@change)
        w=self.b-self.a
        return [e+y*2*w/((e-self.c)*self.h_endpoint(e))**2 for e in [self.a,self.b]]
    def precompute(self):
        N=self.N
        J=self.K
        # theta'(phi) = pi C^-T b(phi)
        R=np.pi*(self.B@np.linalg.inv(self.C))
        assert norm(R.mean(axis=1)-np.eye(N))<1e-8
        # cos expansion of theta' and sin expansion of theta-phi
        self.cos=(np.fft.rfft(R,axis=1).real*2/J)[:,1:,:]
        self.cos[:,-1,:]*=.5
        self.freq=np.arange(1,J//2+1)
        self.sin=self.cos/self.freq[None,:,None]
    def forward(self,phi):
        arg=phi[:,None]*self.freq
        J=np.eye(self.N)+np.einsum('ik,ikj->ji',np.cos(arg),self.cos)
        theta=phi+np.einsum('ik,ikj->j',np.sin(arg),self.sin)
        return theta,J
    def back(self,theta):
        # damped Newton, each input reduced by translation by integer cycles
        theta=(theta+np.pi)%twopi-np.pi
        phi=theta.copy()
        for it in range(20):
            f,J=self.forward(phi)
            rel=norm(f-theta,np.inf)
            if rel<1.e-12:break
            dp=solve(J,f-theta)
            phi-=dp*min(1,1.6/norm(dp,np.inf))
        assert rel<1.e-10,(self.N,rel,it)
        return phi,J
    def vals(self,theta,hessian=False):
        phi,J=self.back(theta)
        z=solve(J.T,self.r*np.sin(phi)*2)
        v=twopi*solve(J,self.omega)
        mu=self.m+self.r*np.cos(phi)
        w=-np.sum(v*self.r*np.sin(phi)/mu)/2
        W=-2*self.r@np.cos(phi)
        if not hessian:return W,w,z,v
        ddJ=-np.einsum('ik,ikj->ji',np.sin(phi[:,None]*self.freq)*self.freq,self.cos)
        # Hessian of composite V(theta(phi)) minus the correction from the connection
        H=solve(J.T,np.diag(2*self.r*np.cos(phi)-z@ddJ))
        return W,w,z,v,solve(J.T,H.T).T
    def velocity(self,phi):
        u=self.m+self.r*np.cos(phi)
        d=u[:,None]-u
        e=(u[:,None]-self.a)*(u[:,None]-self.b)
        np.fill_diagonal(d,1)
        np.fill_diagonal(e,1)
        return 2*np.sqrt(u)*np.prod(np.sqrt(e)/abs(d),axis=1)

def make(N,period_scale=1500,steps=48):
    q=2/(N+1)
    a=q*(np.arange(N)+.15)
    b=q*(np.arange(N)+.85)
    G=Axial(a,b,steps)
    L=period_scale*N
    integers=np.rint(G.omega*L)
    for i in range(8):
        d=integers/L-G.omega
        if max(abs(d))<1e-14:break
        G=Axial(*G.tune(d),steps)
    mov=max(max(abs(a-G.a)),max(abs(b-G.b)))/q
    print('N,L,cycles first-last',N,L,integers[[0,-1]],'max motion / q',mov,'residual',max(abs(d))*L)
    assert max(abs(d))<1e-12 and min(np.diff(integers))>=1
    G.precompute()
    G.L=L
    return G,mov

def test(N):
    G,mov=make(N,3500,64)
    q=G.q
    assert mov<.001
    print('center motion/q, K norms, weighted D range',
          max(abs(G.c-G.m))/q,norm(G.H,np.inf),norm(G.H,1),
          np.quantile(G.D*np.sqrt(q*np.arange(1,N+1)),[0,1]))
    assert max(abs(G.c-G.m))<.15*q and norm(G.H,np.inf)<.95 and norm(G.H,1)<.95
    # Inverse-map derivatives, translated values and ODE
    phi0=rng.uniform(-np.pi,np.pi,N)
    theta0,J=G.forward(phi0)
    f=G.vals(theta0,True)
    assert max(abs(f[3]-G.velocity(phi0)))<1e-7
    v=rng.normal(size=N)
    h=1e-5
    pp=G.vals(theta0+h*v)
    mm=G.vals(theta0-h*v)
    e=abs((pp[0]-mm[0])/(2*h)-f[2]@v)
    ee=norm((pp[2]-mm[2])/(2*h)-f[4]@v)
    assert e<1e-7 and ee<1e-7
    sol=solve_ivp(lambda t,y:G.velocity(y),[0,4],phi0,method="DOP853",
                  dense_output=True,rtol=2e-12,atol=1e-13)
    err=0
    for x in np.linspace(.1,4,11):
        ang=theta0+twopi*G.omega*x
        val,w,z,vel=G.vals(ang)
        phi=sol.sol(x)
        a=G.vals(ang+twopi*G.omega*h)[1]
        b=G.vals(ang-twopi*G.omega*h)[1]
        err=max(err,abs(-2*G.r@np.cos(phi)-val),abs((a-b)/(2*h)+w*w-val))
    print('inverse-Abel W derivative, Hessian, dynamical and factorization errors',e,ee,err)
    assert err<3e-7
    # Tests of the product and short weighted sums at a selection of centers
    c=G.c
    i=1+np.arange(N)
    assert min(G.D*np.sqrt(q*i))>.16 and max(G.D*np.sqrt(q*i))<700
    lo,hi=np.sqrt(.15*q),np.sqrt(2.)
    for k in np.geomspace(lo,hi,8):
        r=q/(k+np.sqrt(q))
        b=min(k/8,10*r)
        z=(k+1j*b)**2
        dist=abs(z-np.clip(z.real,G.a,G.b))
        if k*b>=q: assert sum(q*q/dist**2)<100*q/(k*b)
        den=np.sqrt(z-G.a)*np.sqrt(z-G.b)
        T=np.prod((z-(G.m+G.r*np.cos(phi0)))/den)
        assert abs(T-1)<1e3*np.sqrt(r/b)
    return G
if __name__=="__main__":
    for N in [8,24,56,128]:test(N)
