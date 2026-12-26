"""Numerical checks for a finite-gap energy grid. No proof uses these tests.
Run from submission with python3 scripts/torus_checks.py.
All phase angles are in radians, with period 2*pi.
"""
import numpy as np
from scipy.integrate import solve_ivp

PI = np.pi
RNG = np.random.default_rng(20261224)


class Grid:
    def __init__(self, n, r=0.75, quad=128):
        self.n = n
        self.r = r
        self.h = 1 / n
        self.b = np.arange(1, n+1)/n
        self.a = self.b - r/n
        self.center = (self.b+self.a)/2
        self.s = (-1.)**np.arange(n-1,-1,-1)
        self.I = np.eye(n)
        self.powers = np.arange(n)[:, None]
        self.T = sum(self.D(np.full(n,t)) for t in 2*PI*np.arange(quad)/quad)/quad
        self.omega = np.linalg.solve(self.T, 2.*self.I[-1])

    def mu(self, p):
        return self.center + self.r*self.h*0.5*np.cos(p)

    def weights(self, x):
        d = ((x[:,None]-self.a)*(x[:,None]-self.b))
        np.fill_diagonal(d, 1.)
        return np.sqrt(x*d.prod(axis=1))

    def D(self, p):
        x = self.mu(p)
        return x**self.powers*(self.s/self.weights(x))

    def W(self, p):
        return -self.r*self.h*np.cos(p).sum(axis=-1)

    def speed(self, p):
        x = self.mu(p)
        return 2*self.weights(x)/np.abs(x[:,None]-x+self.I).prod(axis=1)

    def determinant(self, p):
        x = self.mu(p)
        return np.triu(x-x[:,None],1)[np.triu_indices(self.n,1)].prod()/self.weights(x).prod()

    def inverse_integrand(self, p, v):
        # D(p)^(-1) D(v) by interpolation (no high powers required)
        x, t = self.mu(p), self.mu(v)
        ans = np.zeros_like(self.I)
        for i in range(self.n):
            y = np.delete(x, i)
            ans[i,:] = ((t[:,None]-y).prod(axis=1)/(x[i]-y).prod() *
                        (self.weights(x)[i]*self.s)/(self.weights(t)*self.s[i]))
        return ans

    def R(self, z):
        return z*np.prod((z-self.a)*(z-self.b))

    def F(self, p, z):
        return (z-self.mu(p)).prod(axis=-1)

    def flow(self, p, x, omega=None, **kwargs):
        if omega is None:
            f = lambda t,y:self.speed(y)
        else:
            v = self.T@omega
            f = lambda t,y:np.linalg.solve(self.D(y),v)
        return solve_ivp(f, [0,x[-1]], p, t_eval=x, method='DOP853',
                         atol=5.e-14, rtol=5.e-14, **kwargs).y.T


def close(a,b,eps=1.e-9):
    err = np.abs(a-b).max()
    assert err < eps, err
    return err


def algebra_test():
    for n in [1,2,3,5,8]:
        g = Grid(n)
        print(f'n={n} det ratio, velocity error, inverse error, max abs. inverse entry, max speed')
        de=ve=ie=me=sp=0.
        for _ in range(120):
            p, v = 2*PI*RNG.random((2,n))
            D = g.D(p)
            de=max(de, close(abs(np.linalg.det(D))/g.determinant(p), 1.,1.e-7))
            ve=max(ve,close(D@g.speed(p),2*g.I[-1],1.e-7))
            M=g.inverse_integrand(p,v)
            ie=max(ie,close(M,np.linalg.solve(D,g.D(v)),1.e-6))
            me=max(me,np.abs(M).max())
            sp=max(sp,g.speed(p).max())
            assert np.max(abs(M)) <= 96*n**2.5 and sp <= 8*n
            assert abs(g.W(p)) <= g.r + 1.e-12
        print(' ', *[f'{x:.5g}' for x in (de,ve,ie,me,sp)])
        assert abs(np.linalg.det(g.T)) > 0


def identity_test():
    # Along an exact trajectory, test F_x^2, H(sqrt|F(0)|)=0, and A^2=-R.
    for n in [2,4,6]:
        g=Grid(n)
        step=0.0018
        xx=step*np.arange(5)
        e1=e2=e3=e4=e5=0.
        for j in range(30):
            ph=RNG.random(n)*2*PI
            p=g.flow(ph,xx)
            def diff(v):
                f0,f1,f2,f3,f4=v
                dx=(f0-8*f1+8*f3-f4)/(12*step)
                ddx=(-f0+16*f1-30*f2+16*f3-f4)/(12*step**2)
                return f2,dx,ddx
            W=g.W(p[2])
            y,_,ddy=diff(np.sqrt(abs(g.F(p,0))))
            e1=max(e1, close(ddy/y,W,3.e-6))
            for z in [*g.mu(p[2]), 0., 0.16+0.32j, 0.55, 0.97-0.1j, 1.1, -0.2]:
                F,Fx,Fxx=diff(g.F(p,z))
                r=g.R(z)
                e2=max(e2,close((0.5*F*Fxx-0.25*Fx**2+(z-W)*F**2-r)/
                               max(1.e-4,abs(F)**2,abs(r)),0.,2.e-5))
                # Matrix of Au and its derivative on the solution space
                A=np.array([[-Fx/2,F],[(W-z)*F-Fxx/2,Fx/2]])
                e3=max(e3,close(A@A,-r*np.eye(2),1.e-6))
            for z in g.mu(p[2]):
                _,Fx,_=diff(g.F(p,z))
                e4=max(e4,close(0.25*Fx**2,-g.R(z),1.e-6))
            for z in g.a+0.5*(g.b-g.a):
                assert g.R(z)<0 and g.R(-z)<0
            z=g.a-0.125*g.h
            assert all(g.R(zz)>0 for zz in z)
            # Invariance equation div(|det D| Psi)=0, each flux independent of its own phase.
            m0=g.determinant(ph)*g.speed(ph)
            for i in range(n):
                m1=g.determinant(ph+g.I[i])*g.speed(ph+g.I[i])
                e5=max(e5,close(m1[i]/m0[i],1.,1.e-10))
        print(f'n={n} ground, polynomial, A squared, moving roots, flux relative err')
        print(' ',*[f'{x:.5g}' for x in (e1,e2,e3,e4,e5)])


def tv_test():
    r=0.75
    C=lambda d:np.tanh(-0.25*np.log1p(-(r/d)**2))
    series=2*sum(C(np.arange(1,100001,dtype=float)))
    elementary=0.5*(np.log(16/7)+r*r/(1-r*r/4)*2/3)
    assert series<elementary<2/3
    print('Dobrushin row sum (100000 terms), elementary bound, target')
    print(' ',series, elementary, 2/3)
    for n in (2,4,6):
        g=Grid(n)
        angles=2*PI*np.arange(512)/512
        maxratio=0.
        maxlog=0.
        for i in range(n):
            for j in range(n):
                if i==j:continue
                for _ in range(12):
                    x=g.mu(2*PI*RNG.random(n))
                    xgrid=g.center[i]+0.5*r*g.h*np.cos(angles)
                    def weights(t):
                        x[j]=t
                        a=np.delete(g.a,i)
                        b=np.delete(g.b,i)
                        y=np.delete(x,i)
                        w=(np.abs(xgrid[:,None]-y)/
                           np.sqrt((xgrid[:,None]-a)*(xgrid[:,None]-b))).prod(axis=1)/np.sqrt(xgrid)
                        return w/w.sum()
                    t1,t2=(g.a[j],g.b[j]) if _==0 else tuple(g.a[j]+r*g.h*RNG.random(2))
                    w1=weights(t1)
                    w2=weights(t2)
                    bound=-np.log1p(-(r/(i-j))**2)
                    maxlog=max(maxlog,np.ptp(np.log(w1/w2))/bound)
                    tv=abs(w1-w2).sum()/2
                    maxratio=max(maxratio,tv/C(abs(i-j)))
        print(f'n={n} max ratios TV/bound and log oscillation/bound {maxratio:.8g} {maxlog:.8g}')
        assert maxlog<1+1.e-10 and maxratio<1+1.e-10


def closure_test():
    # Deliberately short periods, to make the rounding error visible
    for n in [2,3,4]:
        g=Grid(n)
        p0=RNG.random(n)*2*PI
        for period in [24.,94.]:
            indices=np.rint(g.omega*period/(2*PI))
            v=2*PI*indices/period
            assert max(abs(g.omega-v))<=PI/period
            x=np.linspace(0,period,121)
            path=g.flow(p0,x,v)
            end_err=close(np.exp(1j*path[-1]),np.exp(1j*p0),1.e-7)
            t=np.linspace(0,1.,21)
            local=0.
            for a in path[::20]:
                local=max(local,np.max(abs(g.W(g.flow(a,t))-g.W(g.flow(a,t,v)))))
            assert local<=72*n**3.5*PI/period
            print(f'n={n} P={period:.0f} turns={indices.astype(int)} phase closing err={end_err:.3g} local W err={local:.4g}')


if __name__=='__main__':
    algebra_test()
    identity_test()
    tv_test()
    closure_test()
