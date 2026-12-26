"""A stable small-case implementation of the period map and a right inverse.

Use python3 scripts/period_tuning.py from submission/ with OPENBLAS_NUM_THREADS=1.
Gauss-Chebyshev quadrature, in the basis of nodal polynomials rather than
monomials. This script uses the analytical bounds only for tests.
"""
import numpy as np
from math import pi


class Spectrum:
    def __init__(self,a,b,quad=48):
        self.n=n=len(a)
        self.a=a
        self.b=b
        self.h=1/n
        self.g=b-a
        self.m=(a+b)/2
        self.I=np.eye(n)
        self.nodes=np.cos((np.arange(quad)+0.5)*pi/quad)
        self.quad=quad
        H=np.zeros((n,n))
        v=np.zeros(n)
        for t in self.nodes:
            x=self.m+self.g*t/2
            G0=self.base(x)
            H+=G0*self.ratio(x,self.m)
            v+=(x-self.m)*G0
        self.H=H/quad
        self.omega=np.linalg.solve(self.H,2*np.ones(n))
        self.u=np.linalg.solve(self.H.T,v/quad)
        # C / product_{j!=i}(z-m_j) = z-m_i - sum u_j (z-m_i)/(z-m_j)
        # with the j=i term interpreted by continuity.
        self.z=self.m.copy()
        for _ in range(7):
            x=self.z
            V=x-self.m-self.u@self.ratio(x,self.m)
            self.z=x-V/self.mult(x)
        assert np.all(self.z>a) and np.all(self.z<b)
        assert np.max(abs(self.z-self.m-self.u@self.ratio(self.z,self.m)))<1.e-12

    def ratio(self,x,r):
        # (j,i) = (x_i-r_i)/(x_i-r_j) with ones on diagonal
        return (x-r+self.I)/(x-r[:,None]+self.I)

    def base(self,x):
        # G with midpoints as zeros.
        y=(.5*self.g/(x[:,None]-self.m+self.I))**2
        np.fill_diagonal(y,0.)
        return np.exp(-.5*np.log1p(-y).sum(axis=1))/np.sqrt(x)

    def mult(self,x):
        # divided difference between x and z of C / product_{j!=i}(t-m_j)
        return 1.-(((self.m[:,None]-self.m) /
                    ((x[:,None]-self.m+self.I)*(self.z[:,None]-self.m+self.I)))@self.u)

    def G(self,x):
        return self.base(x)*self.mult(x)

    def get_B(self):
        # B_ji=L_i(C/(z-zeta_j))
        B=np.zeros_like(self.I)
        for t in self.nodes:
            x=self.m+self.g*t/2
            B+=self.G(x)*self.ratio(x,self.z)
        self.B=B/self.quad
        return self.B

    def get_jac(self):
        self.Ka=(self.a-self.z)**2/self.g*self.G(self.a)**2
        self.Kb=(self.b-self.z)**2/self.g*self.G(self.b)**2
        self.M=1/(self.b-self.z[:,None])-1/(self.a-self.z[:,None])
        B=self.get_B()
        A=-self.Ka/(self.a-self.z[:,None])
        C=self.Kb/(self.b-self.z[:,None])
        self.J=np.linalg.solve(B,np.hstack([A,C]))
        Y=np.linalg.solve(self.M,B)
        self.Jinv=np.vstack([Y/self.Ka[:,None],Y/self.Kb[:,None]])
        return self.J,self.Jinv

    def v_max(self):
        # v at sqrt(z_i). Substitute x_i = m_i + g_i cos(t)/2
        # on the partial intervals to remove the endpoint singularity.
        u=np.arccos(2*(self.z-self.m)/self.g)
        t,w=np.polynomial.legendre.leggauss(24)
        v=np.zeros(self.n)
        for tj,wj in zip(t,w):
            x=self.m+0.5*self.g*np.cos(0.5*(1+tj)*u)
            v+=0.25*wj*u*(x-self.z)*self.G(x)
        return v

    def right(self,d):
        if not hasattr(self,'Jinv'):
            self.get_jac()
        return self.Jinv@d

    def phi_speed(self,phi):
        x=self.m+0.5*self.g*np.cos(phi)
        prod=np.prod(np.abs(np.where(self.I,1.,x[:,None]-self.m)/(x[:,None]-x+self.I)),axis=1)
        return 2*prod/self.base(x)


def grid(n,r=.75):
    b=np.arange(1,n+1)/n
    return b-r/n,b


def near_checks():
    rng=np.random.default_rng(576322)
    print('Jacobian tests for near-uniform gaps. Norms are infinity norms.')
    print(' n | finite-difference relative err | right-inverse err | right-inverse norm | min/max G*sqrt(ih) | max v/s_i | weighted M/h^-1 min')
    for n in [1,2,5,10,20,40,96,180]:
        a,b=grid(n)
        a+=rng.uniform(-.005,.005,n)/n
        b+=rng.uniform(-.005,.005,n)/n
        s=Spectrum(a,b)
        J,Ji=s.get_jac()
        v=s.v_max()
        close=np.max(abs(J@Ji-s.I))
        assert close<1.e-10
        u=rng.uniform(-1,1,2*n)
        eps=2.e-5/n
        def pert(e):
            return Spectrum(a+u[:n]*e,b+u[n:]*e).omega
        err=max(abs((pert(eps)-pert(-eps))/(2*eps)-J@u))/max(abs(J@u))
        assert err<5.e-6
        i=np.arange(1,n+1)
        fac=np.sqrt(i/n)
        ell=1/np.sqrt(n*i)
        G=np.array([s.G(s.m+.5*t*s.g) for t in np.linspace(-1.,1.,19)])
        ratio=np.max(G.max(axis=0)/G.min(axis=0))
        assert ratio<=25/6
        assert np.min(G*fac)>1/16 and np.max(G*fac)<1.e4
        assert np.all(abs(s.z-s.m)/s.g<.5-.12+1.e-10)
        assert np.min(i*s.Ka)>1/30000 and np.min(i*s.Kb)>1/30000
        assert np.all(v>=.5*(np.sqrt(b)-np.sqrt(a))) and np.all(v<=400*ell)
        beta=np.sqrt(n/(i+10000))
        m=np.min((s.M@beta)/beta/n)
        assert m>1.
        Babs=np.sum(abs(s.B),axis=1)
        assert np.max(Babs*fac)<1.e6
        assert np.linalg.norm(Ji,np.inf)<=4.e12
        assert np.max(abs(s.B@s.omega-2))<1.e-9
        print(f'{n:3d} {err:18.6g} {close:16.6g} {np.linalg.norm(Ji,np.inf):18.6g} '+
              f'{np.min(G*fac):8.4g} {np.max(G*fac):8.4g} {max(v/ell):12.5g} {m:15.7g}')


def integrate(a,b,P,steps=2,quad=32):
    n=len(a)
    init=Spectrum(a,b,quad)
    turns=np.rint(init.omega*P/(2*pi))
    target=turns*(2*pi/P)
    d=target-init.omega
    def F(x):
        return Spectrum(x[:n],x[n:],quad).right(d)/steps
    x=np.r_[a,b]
    maxerr=0
    for j in range(steps):
        f=F(x)
        g=F(x+f*.5)
        h=F(x+g*.5)
        k=F(x+h)
        x=x+(f+2*g+2*h+k)/6
        v=Spectrum(x[:n],x[n:],quad).omega
        maxerr=max(maxerr,max(abs(v-(init.omega+(j+1)*d/steps))))
    s=Spectrum(x[:n],x[n:],quad)
    return s,turns,maxerr


def period_test():
    print('Small period deformation. P=1000n (much shorter than the theorem).')
    for n in [2,5,12,30,72]:
        a,b=grid(n)
        P=1000*n
        s,k,err=integrate(a,b,P,steps=2)
        shift=n*max(np.max(abs(a-s.a)),np.max(abs(b-s.b)))
        assert shift<.005
        assert err<1.e-10
        assert min(np.diff(k))>0
        print(f'n={n:3d} max normalized shift={shift:.7g} max freq error={err:.6g} max phase closure error={P*err:.6g}')


if __name__=='__main__':
    near_checks()
    period_test()
