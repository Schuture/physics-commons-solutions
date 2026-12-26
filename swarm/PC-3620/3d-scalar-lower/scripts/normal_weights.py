"""Column weights, averaged moving matrices, and edges of large cubes.
A supplement to normalform.py. Use one BLAS thread.
"""
from normalform import *
from scipy.integrate import quad

def mixed_free():
    # Cylindrical coordinates (longitudinal x, radial square v). Integral
    # over v in [0,infty) is evaluated first. h=column energy resolution.
    for q,h,tau in [(.2,.003,.01),(.003,.013,.001),(.0003,.002,1.e-6),(2.,.003,.7),(2.3,.1,.05)]:
        a=pi/2
        def inner(y):
            x=.5*(tau*np.tan(y)/q-q)
            return pi*h*(pi/2-np.arctan((x*x-1)/h))/(2*q*tau)
        value=quad(inner,-a,a,limit=500,points=[np.arctan(q*(q-2)/tau),np.arctan(q*(q+2)/tau)])[0]
        ratio=2*q*tau*value/(pi**3*h)
        print(f'joint free weight q={q:.5g} h={h:.5g} tau={tau:.5g} ratio={ratio:.7f}')
        assert 0<ratio<=1.000001

def boundary():
    for eps in [.04,.002,.0002]:
        h=eps**.75
        a=.66*eps**.5
        tau=2*a*sqrt(eps)
        # Include exterior layers next to a plane to calculate compression
        # errors by literal subtraction. The tests also change the scale.
        ks=np.array(list(product(range(-6,7),range(-2,3),range(-1,2))))
        q=(ks[:,None]-ks[None,:])
        b=np.array([.6*a,1.3*a,1.9*a])
        p=ks*b+np.array([.25,.14,.96])
        p*=1./norm(np.array([.25,.14,.96]))
        # Align b exactly with the actual momentum increments.
        b*=1./norm(np.array([.25,.14,.96]))
        v=fourier_vec(ks,5,eps)
        table=v(q)
        B=table*cutoff(q*b,2*a)
        W=B-table*cutoff(q*b,a)
        d=(p*p).sum(axis=1)-1
        D=np.diag(d)
        A=generator(d,W,tau)
        i=ks[:,0]<1
        E=np.diag(1.*i)
        R=np.eye(len(E))-E
        G=h/np.sqrt(h*h+d*d)
        M=E@comm(B,A)@E-comm(E@B@E,E@A@E)
        err=hs(M-E@B@R@A@E+E@A@R@B@E)
        assert err<1.e-11
        y=op(B*G[None,:]/G[:,None])
        assert y<=500*a/h*eps
        # The first commutator error is controlled on columns at the
        # interior rim, and the other on exterior columns.
        rhs=op(B)*hs(R@A@E*G)+y*hs(E@A@R*G)
        assert hs(M*G)<=rhs+1.e-11
        assert op(comm(D,B))<=400*a*eps
        print('boundary eps',eps,'algebra error %.3g weighted bound ratio %.5g conjugated norm/eps %.5g'%(err,hs(M*G)/rhs,y/eps))
        # Check summands with arbitrary orientations of the derivative.
        v=rng.normal(size=3)
        v/=norm(v)
        Ap=1j*comm(np.diag(2*p@v),A)/(tau-1j*(d[:,None]-d))
        assert hs(Ap*G)<14*a/tau*hs(A*G)
        assert eps*hs(Ap*G)<14*hs(A*G)

def spectral():
    # One varying longitudinal line. We compare the projection integral
    # to the differentiable norm controlling the matrix on a longer line.
    eps=.001
    h=eps**.75
    a=1.4*h
    tau=1.4*a*sqrt(eps)
    z=.6*eps**1.25
    n=9
    p=np.zeros((n,3))
    p[:,0]=np.arange(-4,5)*a*.48
    p[:,2]=1.+.2*eps*rng.normal(size=n)
    q=p[:,None]-p[None,:]
    q0=np.arange(n)[:,None]-np.arange(n)[None,:]
    v=rng.normal(size=41)
    v=v*eps/abs(v).max()
    table=(np.fft.fft(v)/len(v))[q0]
    W=table*(cutoff(q,2*a)-cutoff(q,a))
    I=np.eye(n)
    def row(x):
        k=p+[0.,0.,x]
        d=(k*k).sum(axis=1)-1
        D=np.diag(d)+table
        F=generator(d,W,tau)
        Dp=np.diag(2*k[:,2])
        Fp=1j*comm(Dp,F)/(tau-1j*(d[:,None]-d))
        U,Up=expm_frechet(1j*F,1j*Fp)
        G=h/np.sqrt(h*h+d*d)
        # test a product with derivatives on the right
        X=F@U
        Xp=F@Up+Fp@U
        Pz=P(D,z)
        T=np.linalg.inv(h*I+1j*D)
        Y=T@X.conj().T
        Yp=T@(Xp.conj().T-1j*Dp@Y)
        assert hs(X@Pz)<=sqrt(2.)*h*hs(Pz@Y)+1.e-10
        assert h*hs(Y)<=2*hs(X*G)+1.e-10
        assert h*hs(Yp)<=2*hs(Xp*G)+12/h*hs(X*G)+1.e-10
        assert op(Up*G[None,:]/G[:,None])*h<1.e5
        return hs(X@Pz)**2,(hs(X*G)**2+h**2*hs(Xp*G)**2)/h
    xx=np.linspace(-.01,.01,2001)
    aa=np.array([row(x) for x in xx])
    b=abs(xx)<.007
    ratio=np.trapezoid(aa[b,0],xx[b])/(z*np.trapezoid(aa[:,1],xx))
    assert 0<ratio<1.e8
    print('longitudinal integrated ratio',ratio)

def arithmetic():
    # The weighted boundary term needs (a/h)^2. The equality case of
    # the controlling power is the last scale a=sqrt(eps).
    for x in np.geomspace(32,5000,250):
        y=.75*x
        for z in np.linspace(x,1.25*x,6):
            for a in np.linspace(.5*x,y,41):
                tau=min(z,a+.5*x)
                assert 4*x+2*(a-y)-tau>=2*x+z-y-1.e-9
                assert tau-a>=z-y-1.e-9
    print('weighted boundary, residual and scale comparisons passed')

if __name__=='__main__':
    mixed_free()
    boundary()
    spectral()
    arithmetic()
