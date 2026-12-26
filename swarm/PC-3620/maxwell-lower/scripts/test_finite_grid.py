"""Small finite-gap calculations for the arithmetic-grid proof.
Only these tests use Gaussian quadrature and initial value solvers.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root,brentq
from numpy.linalg import solve,norm,det,inv
from numpy.polynomial import Polynomial
from numpy.polynomial.legendre import leggauss

class Family:
    def __init__(self,E,n=160):
        self.E=np.array(E)
        self.n=n
        self.N=N=len(self.E)
        self.a,self.b=a,b=self.E.T
        self.r=r=(b-a)/2
        self.m=m=(b+a)/2
        self.q=2/N
        self.R=Polynomial.fromroots(np.r_[0,self.E.ravel()])
        self.t=(np.arange(n)+.5)*np.pi/n
        self.x=x=m[:,None]+r[:,None]*np.cos(self.t[None,:])
        self.weights=np.ones((N,n))*np.pi/n/np.sqrt(x)
        for i in range(N):
            for j in range(N):
                if i!=j:
                    self.weights[i]/=np.sqrt((x[i]-a[j])*(x[i]-b[j]))
            self.weights[i]*=(-1)**(N-1-i)
        self.A=np.array([self.L(x**k) for k in range(N)])
        self.omega=solve(self.A,np.eye(N)[-1])
        self.P=Polynomial(np.r_[solve(self.A.T,-self.L(x**N)),1.])
        self.c=self.P.roots()
        assert np.all(self.c>a) and np.all(self.c<b) and np.isrealobj(self.c)
        self.den=np.empty((N,N))
        self.pol=np.empty((N,N,n))
        for j in range(N):
            # store one row per gap, by polynomial column
            self.pol[:,j]=np.prod(x[...,None]-np.delete(self.c,j),axis=-1)
            self.den[:,j]=self.L(self.pol[:,j])
        self.D=np.diag(self.den)
        self.B=self.den/self.D[None,:]
        self.disc=np.arange(N)
    def L(self,Y):return np.sum(Y*self.weights,axis=-1)
    def mu(self,phi):return self.m+self.r*np.cos(phi)
    def velocity(self,phi):
        m=self.mu(phi)
        d=m[:,None]-m[None,:]
        top=(m[:,None]-self.a)*(m[:,None]-self.b)
        np.fill_diagonal(top,1.)
        np.fill_diagonal(d,1.)
        return 2*np.sqrt(m)*np.prod(np.sqrt(top)/np.abs(d),axis=1)
    def v(self,i,angles=None):
        # angle-coordinate quadrature from right edge to k=√x
        # v(√x) = (1/2) integral_x^b (y-c_i) b_i(y) dy
        if angles is None:angles=np.arccos((self.c[i]-self.m[i])/self.r[i])
        q,w=leggauss(100)
        t=np.array(angles)[...,None]*(1+q)/2
        y=self.m[i]+self.r[i]*np.cos(t)
        val=(y-self.c[i])/np.sqrt(y)
        for j in range(self.N):
            if j!=i:
                val*=abs(y-self.c[j])/np.sqrt((y-self.a[j])*(y-self.b[j]))
        return np.sum(val*w,axis=-1)*np.array(angles)/4
    def pprime(self,s):
        # at momentum i*s
        z=-np.asarray(s)[...,None]**2
        return np.prod((self.c-z)/np.sqrt((z-self.a)*(z-self.b)),axis=-1)
    def jac(self):
        # derivative of frequency vector wrt flattened endpoints
        e=self.E.ravel()
        Rprime=np.array([t*np.prod(t-np.delete(e,j)) for j,t in enumerate(e)])
        s=np.prod(e[:,None]-self.c,axis=1)/(2*Rprime)
        return solve(self.A,e[None,:]**np.arange(self.N)[:,None]*s[None,:])
    def jacflow(self,phi):
        u=self.mu(phi)
        diag=.5/np.sqrt(u)
        for i in range(self.N):
            for k in range(self.N):
                if i!=k: diag[i]/=np.sqrt((u[i]-self.a[k])*(u[i]-self.b[k]))
            diag[i]*=(-1)**(self.N-1-i)
        return u[None,:]**np.arange(self.N)[:,None]*diag[None,:]
    def fw(self,phi,z):
        u=self.mu(phi)
        du=-self.r*np.sin(phi)*self.velocity(phi)
        f=np.prod(z-u)
        return f,np.sum(du/(u-z))/2
    def V(self,phi):return -2*np.sum(self.r*np.cos(phi))
    def kernel(self,z):
        x=self.x
        v=2*(self.R(x)-self.R(z))/(x-z)**2-(self.R.deriv()(x)+self.R.deriv()(z))/(x-z)
        return self.omega@self.L(v)
    def rho(self,phi,s):
        return np.sqrt(np.prod((self.a+s*s)*(self.b+s*s)))*s/abs(self.fw(phi,-s*s)[0])
    def matrix(self,phi,z):
        f,w=self.fw(phi,z)
        return np.array([[-w*f,f],[-self.R(z)/f-w*w*f,w*f]])

def grid(N,noise=0):
    q=2./N
    rng=np.random.default_rng(N)
    return q*(np.arange(N)[:,None]+np.array([.05,.95])[None,:]
              +noise*rng.uniform(-1.,1.,(N,2)))

def algebra(N):
    rng=np.random.default_rng(238+N)
    e=grid(N,.0006)
    F=Family(e)
    phi=rng.uniform(0,2*np.pi,N)
    # analytic Jacobian and direct perturbation
    J=F.jac()
    h=2e-6
    Jn=np.array([(Family(e+h*g).omega-Family(e-h*g).omega)/(2*h)
              for g in np.eye(2*N).reshape(-1,N,2)]).T
    normdiff=norm(J-Jn)/norm(Jn)
    right=np.arange(N)*2+(F.c<=F.m)
    Jinv=inv(J[:,right])
    print("N",N,"frequency derivative rel error",normdiff,"selected inverse norm",norm(Jinv))
    assert normdiff<2.e-5 and norm(Jinv)<N**10
    errors=[abs(F.kernel(z)-F.P(z)) for z in [-.9,2.5,.1+1j]]
    print("kernel max error",max(errors))
    assert max(errors)<2.e-6
    jac=F.jacflow(phi)
    ans=norm(jac@F.velocity(phi)-np.eye(N)[-1])
    print("flow direction error",ans,"local volume density",det(jac)/det(F.A))
    assert ans<1.e-10 and det(jac)/det(F.A)>0
    # local polynomial identity via numerical differentiation
    phis=[solve_ivp(lambda x,y:F.velocity(y),[0,t],phi,rtol=1e-12,atol=1e-13).y[:,-1]
           for t in [-h,h]]
    for z in [-.4,0.,.27+.3j,3.]:
        a,b=F.fw(phi,z)
        m1,m2=[F.fw(p,z)[1] for p in phis]
        diff=(m2-m1)/(2*h)+b*b+z-F.V(phi)-F.R(z)/a**2
        print("  Riccati check",z,abs(diff))
        assert abs(diff)<5.e-7
    # determinant mean identity, using a different basis on each interval
    for z in [-.7,1.5+.3j]:
        val=det([F.L((z-F.x)*F.x**i) for i in range(N)])/det(F.A)
        assert abs(val-F.P(z))<1e-7
    print("expectation identity verified")


def periodic():
    # A toy example with the same gap fractions and q = 1/(N/2 + 1/2).
    N=2
    q=2/(N+1)
    e=grid(N)*N/(N+1)
    F=Family(e)
    L=11/F.omega[0]
    cycles=np.rint(F.omega*L)
    target=cycles/L-F.omega
    def adjust(_,E):
        J=Family(E.reshape(N,2)).jac()
        return J.T@solve(J@J.T,target)
    new=solve_ivp(adjust,[0,1],e.ravel(),rtol=2e-12,atol=2e-15).y[:,-1].reshape(N,2)
    G=Family(new)
    print("period",L,"cycles",cycles,"max endpoint move / q",abs(new-e).max()/q)
    print("periodicity error",norm(G.omega*L-cycles))
    assert norm(G.omega*L-cycles)<1e-9 and abs(e-new).max()<=q/1000
    phi=np.array([.21,.29])
    sol=solve_ivp(lambda t,y:G.velocity(y),[0,L],phi,dense_output=True,method="DOP853",
                  rtol=1.e-12,atol=3.e-14,max_step=.12)
    err=norm(sol.y[:,-1]-phi-2*np.pi*cycles)
    print("periodic orbit return error",err)
    assert err<1e-7
    # numerical commuting evolution at gap centers
    for z in G.m:
        def rhs(t,y):
            U=np.array([[0,1.],[G.V(sol.sol(t))-z,0.]])
            return (U@y.reshape(2,2)).ravel()
        M=solve_ivp(rhs,[0,L],[1.,0.,0.,1.],rtol=1e-12,atol=1e-13,method="DOP853",
                    max_step=.1).y[:,-1].reshape(2,2)
        W=G.matrix(phi,z)
        err=norm(M@W-W@M)/norm(W@M)
        print("z",z,"commutator rel error",err,"monodromy trace",M.trace())
        assert err<1.e-6 and abs(M.trace())>2
    # Fourier finite sections for fibers
    xs=np.linspace(0,L,4096,endpoint=False)
    traj=sol.sol(xs).T
    V=np.array([G.V(p) for p in traj])
    w=np.array([G.fw(p,0)[1] for p in traj])
    Vw=np.fft.ifft(np.fft.fft(w)*np.fft.fftfreq(len(w),L/len(w))*2j*np.pi).real+w*w
    err=abs(V-Vw).max()
    print("V-(w'+w^2) FFT error",err)
    assert err<1.e-5
    k=np.arange(-105,106)
    A=np.fft.fft(V)[(k[:,None]-k[None,:])%len(V)]/len(V)
    lists=[]
    for quasi in np.linspace(0,.5,11):
        vals=np.linalg.eigvalsh(A+np.diag(((k+quasi)*2*np.pi/L)**2))
        lists.append(vals[vals<1.2])
    vals=np.concatenate(lists)
    print("observed allowed levels in [0,1.2]",len(vals),"grid error / q",abs(vals/q-np.rint(vals/q)).max())
    sums=vals[:,None]+vals[None,:]
    dist=min(abs(sums+x-1).min() for x in vals)
    print("sampled distance of 1 to triple sums / q",dist/q)
    assert abs(vals/q-np.rint(vals/q)).max()<.052 and dist>q/4
    ss=2.**np.arange(1,-4,-1)
    data=traj[::13]
    prev=None
    for s in ss:
        ws=np.array([G.fw(p,-s*s)[1] for p in data])
        r=np.array([G.rho(p,s) for p in data])
        w0=w[::13]
        squeeze=max(abs(w0-ws)/r)
        assert squeeze<1
        print("Riccati scale",s,"max |rho_s-s|",max(abs(r-s)),
              "max |w_0-w_s|/rho_s",squeeze)
        if prev is not None:
            d=max(abs(ws-prev))
            f=np.array([abs(G.fw(p,-s*s)[0]) for p in data])
            factor=np.sqrt(f*fprev)
            eps=max(max(abs(r-s)),max(abs(rprev-2*s)),s*np.ptp(np.log(f)),
                    2*s*np.ptp(np.log(fprev)))
            print("  dyadic change",d,"factor ratio",max(factor)/min(factor),"epsilon",eps)
            assert d<=10*max(factor)/min(factor)*eps*(1+eps/s)
        prev=ws
        rprev=r
        fprev=np.array([abs(G.fw(p,-s*s)[0]) for p in data])
    print("orbit norms V,w",max(abs(V)),max(abs(w)))

if __name__=="__main__":
    for N in [2,3,5,6]:
        algebra(N)
    periodic()

