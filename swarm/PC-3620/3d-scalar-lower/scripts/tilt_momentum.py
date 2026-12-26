"""Small-grid checks for moment estimates directly in momentum."""
from math import pi,exp,sqrt,log,cos
from energy_tilt import Model,profile,tilted,grid,np
from slit_action import values,ode

def integrals(s,z,t,N=56):
    h,w=np.polynomial.legendre.leggauss(N)
    theta=(1+h)*pi/2
    w=w*pi/2
    x=s.m+.5*s.g*np.cos(theta[:,None])
    u=np.sqrt(x)
    jac=.25*s.g*np.sin(theta[:,None])/u
    def numerator(x):
        d=x[:,:,None]-s.m+s.I
        b=(1-((1-s.I)*.5*s.g/d)**2)**(-.5)
        return (z-x)*np.prod(b*np.where(s.I,1.,(x[:,:,None]-z+s.I)/d),axis=-1)
    def f(th,x):
        y=0*x
        for a,b in zip(h,w):
            q=s.m+.5*s.g*np.cos(.5*th*(a+1))
            y-=.5*th*(b/pi)*numerator(q)*np.exp(2*t*(x-q))/np.sqrt(q)
        return y
    v=f(theta[:,None],x)
    assert v.min()>-1.e-12
    # Integrate on both positive and reflected gaps.
    wa=2*w[:,None]*jac
    M=(wa*v).sum()
    J=(wa*v*u*u).sum()
    eps=abs((M+4*t*J)*2/pi-2*sum(s.m-z))
    # Hilbert transforms of v, v', uv. Integrate the arc using a
    # second mesh and subtract the pole analytically.
    a,b=np.polynomial.legendre.leggauss(N+19)
    th=(1+a)*pi/2
    y=s.m+.5*s.g*np.cos(th[:,None])
    d=.5*s.g*np.sin(th[:,None])
    v1=f(th[:,None],y)
    def pv(r,h):
        k=0*x
        for s0,t0,u0 in zip(y,b,r):
            k+=.5*t0*np.sum((u0-h[:,:,None]*s.I)/(x[:,:,None]-s0),axis=-1)
        return k
    d0=.5*s.g*np.sin(theta[:,None])
    g0=numerator(x)
    g1=numerator(y)
    Hg=pv(g1,g0)
    Hv=u*pv(v1*d/np.sqrt(y),v*d0/u)
    Huv=pv(v1*d*np.sqrt(y),v*d0*u)
    Lv=Hg+4*t*Huv
    Luv=u*Lv+Hv
    errors=[eps,abs((wa*v*Lv).sum()-(M-2*t*M*M/pi)),abs((wa*v*u*Luv).sum()-(J+M*M/(2*pi))),
            abs((wa*v*Huv).sum()+M*M/(2*pi)),abs((wa*u*u*v*Huv).sum()),np.max(abs(Hg-1))]
    return M,J,max(errors)

def test(n,r=.875):
    a,b=grid(n,r)
    s=Model(a,b,.5)
    ref=Model(a,b,0)
    pole=Model(a,b,1)
    x,u,U,L,w,err=profile(ref,ref.z,0,m=64)
    I=U/2
    v=8*I/pi
    m=2*sum(s.m-s.z)
    M0,J0,eps=integrals(s,s.z,0.)
    assert abs(m-2*M0/pi)<1.e-10
    assert m<=2*sum(pole.m-pole.z)
    assert abs(2*sum(pole.m-pole.z)-2/pi*np.sum(w*u/x))<1.e-10
    assert I<=J0+1.e-10 and J0<=I+M0*M0/(2*pi)+1.e-10
    assert m<=2*.75/(pi*n)*log(n/(1-r))
    assert v*n<=-4/pi**2*log(cos(pi*r/2))
    ratio=0.
    for t in np.array([-.6,-.3,-.15,.04,.15,.3,.6,1.])*n:
        z,_,_,_,dz,k=tilted(s,-2*t)
        mt=2*sum(s.m-z)
        var=4*sum(dz)
        U=2*sum(s.m**2+.25*s.g**2-z**2)-.5*var
        M,J,eps1=integrals(s,z,t)
        eps=max(eps,eps1)
        assert J**2<=I*(J+M*M/(2*pi))+1.e-10
        assert M*M<=M0*(M-2*t*M*M/pi)+1.e-10
        if t>0:
            assert M+2*t*M*M/pi<=M0+1.e-10
            assert mt<=m+v*t+1.e-10
            assert k<=t*m+.5*v*t*t+1.e-10
            ratio=max(ratio,2*(k-t*m)/(v*t*t))
        else:
            assert mt>=v*t-1.e-10
            assert k<=.5*v*t*t+1.e-10
            ratio=max(ratio,2*k/(v*t*t))
        # E_t[(dW/dx)^2] versus the ordering estimate.
        der=2*(U-mt*mt-var)/t
        assert -1.e-9<=der<=8*abs(mt-m)/abs(t)+1.e-9
        assert der<=8*(v+m/abs(t))+1.e-9
    print('momentum n',n,'errors',eps,'n m',n*m,'n V',n*v,'MGF ratio',ratio)
    assert eps<1.e-8

def check_change(n,r=.82,C=96):
    a,b=grid(n,r)
    f=ode(a,b,C)
    u,v=f[:n]**2,f[n:]**2
    s=Model(u,v,.5)
    m=2*sum(s.m-s.z)
    S=Model(a,b,.5)
    m0=2*sum(S.m-S.z)
    assert abs(m-m0)<1.e-7
    def get(x,y):
        ref=Model(x,y,0)
        return 4*sum(tilted(ref,0.)[4])
    V0=get(a,b)
    V=get(u,v)
    e=pi/(2*C*n)
    # integrated comparison in the proof
    assert V<=V0+m*m+4*(2*e+e*e)*m+1.e-7
    z=np.arange(n)
    lo=max(u[i]+u[j]+u[n-1-i-j] for i in range(n) for j in range(n-i))
    h=np.r_[0.,v]
    hi=min(h[i]+h[j]+h[n-i-j] for i in range(n+1) for j in range(n+1-i))
    assert lo<=1-(3*r-2)/n+2*sqrt(3)*e+3*e*e
    assert hi>=1-2*sqrt(3)*e
    print('nV nominal and closed',n*V0,n*V,'change bound',n*(m*m+4*(2*e+e*e)*m),
          'threefold width scaled by n',n*(hi-lo))

def ordering():
    rng=np.random.default_rng(475)
    for n in (2,3,4):
        a,b=grid(n,.866)
        ss=Model(a,b,.5)
        th=pi*(np.arange(14)+.5)/14
        y=np.cos(np.array(np.meshgrid(*([th]*n))).reshape(n,-1).T)
        x=ss.m+.5*ss.g*y
        L=np.prod(np.abs((x[:,None,:]-x[:,:,None])+np.eye(n)),axis=(1,2))**.5
        v=L*np.prod(np.array([ss.base(q)/np.prod(np.abs(q[:,None]-ss.m+ss.I),axis=1) for q in x]),axis=1)
        W=2*(ss.m-x).sum(1)
        T=(a*a+b*b-2*x*x).sum(1)
        F=(T-W*W)
        for t in (-.5,.25,.75):
            w=v*np.exp(t*W)
            w/=w.sum()
            for j in range(16):
                c=rng.random(n)
                A=np.exp((ss.m-x)@c) if j>1 else (4*W+(-1 if j else 1)*F)
                assert (A*W)@w+1.e-12>=(A@w)*(W@w)
    print('association on product quadrature grid passed')

if __name__=='__main__':
    for n in [1,2,4,9,16]:test(n)
    for n in [1,4,9]:check_change(n)
    ordering()
