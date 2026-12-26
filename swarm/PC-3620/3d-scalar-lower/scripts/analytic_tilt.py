"""Small checks of the tilted Cauchy equation and its scalar margins.
Also tests the single-interval comparison for a source with a pole."""
from energy_tilt import *
from math import sin,acos,atan,exp
from scipy.integrate import quad
from scipy.special import erfc
from scipy.optimize import brentq

def ramp(n):
    d=.042+.286*np.arange(n)/n
    return np.arange(n)+d/2,np.arange(1,n+1)-d/2

def test_pole():
    for l in [.041,.06,.15,.37,.5]:
        a=l/2
        b=1-a
        r=sqrt(a*b)
        w=(b-a)/(1+2*r)
        ref=Model(np.array([a]),np.array([b]),1.)
        x,g,I,h,ww,err=profile(ref,ref.z,0.,m=90,pole=True)
        z=-2*pi*log(1-w*w)
        T=1+a
        tail=1./T+(1-2*r)/(b-a)*(log(T/(T-b))/b-log(T/(T-a))/a)
        def negA(t):
            return (t-r)/(t*sqrt((t-a)*(t-b)))-1./t
        assert max(abs((ww*g/(t-x)**2).sum()/pi-negA(t)) for t in [T,1.2,1.5,2.,10.])<1.e-10
        assert abs(tail-quad(lambda t:(negA(t)+1./t)**2,T,np.inf)[0])<1.e-10
        print('single pole',l,'energy',z,'error',abs(z-(ww*g/x).sum()),'residual',tail,'dual at most',z+1.1*tail)
        assert abs(z-(ww*g/x).sum())<.000001 and z+1.1*tail<8.1
    for n in [1,2,5,9,20]:
        a,b=ramp(n)
        ref=Model(a,b,1.)
        x,g,I,h,ww,err=profile(ref,ref.z,0.,m=45,pole=True)
        P=(ww*g/x).sum()
        assert P<=8.1
        print('true pole on nominal ramp',n,P)

def pressure(n,s,t):
    # Normalizing determinant and first derivative for complex tilt.
    a,b=ramp(n)
    M=Model(a,b,.5)
    u,r=leggauss(80)
    theta=(u+1)*pi/2
    x=M.m+.5*M.g*np.cos(theta[:,None])
    d=.5*M.g*np.sin(theta[:,None])
    T=x[:,:,None]-M.m+M.I
    G=np.prod((1.-((1-M.I)*.5*M.g/T)**2)**(-.5),axis=-1)
    # h_j(t) / h_i(t) with h_j the polynomial omitting center j
    h=(x-M.m)[:,:,None]/T*(1-M.I)+M.I
    def matrix(v):
        f=np.exp(v*(x-M.m))*G*r[:,None]/np.sqrt(x)
        A=(f[:,:,None]*h).sum(axis=0)
        B=((x-M.m)[:,:,None]*f[:,:,None]*h).sum(axis=0)
        return A,B
    V=matrix(s)[0]
    z=s+1j*t
    A,B=matrix(z)
    Z=np.linalg.det(A)/np.linalg.det(V)
    assert abs(Z)<1.
    pressure=np.trace(np.linalg.solve(A,B))
    coef=np.linalg.solve(A,-B.diagonal())
    # P(z) = product (z-m_i) + sum a_i h_i(z)
    def num(y):
        T=y[:,:,None]-M.m+M.I
        G=np.prod((1.-((1-M.I)*.5*M.g/T)**2)**(-.5),axis=-1)
        h=(y-M.m)[:,:,None]/T*(1-M.I)+M.I
        return -(y-M.m+h@coef)*G
    w=0j*x
    for l,k in zip(u,r):
        t0=.5*theta[:,None]*(1.+l)
        y=M.m+.5*M.g*np.cos(t0)
        w-=.5*theta[:,None]*k*num(y)*np.exp(z*(y-x))*np.sqrt(x/y)
    dx=.5*pi*r[:,None]*d
    U=(dx*w/x).sum()
    J=(dx*w).sum()
    assert abs((z*J-.5*U)/pi-pressure)<2.e-9
    # Real-part energy identity at imaginary tilt.
    # Compute <w,Kw> with the antisymmetric numerator.
    x0=x.ravel(); w0=w.ravel()
    diff=x0[:,None]-x0+np.eye(len(x0))
    ker=((w0.conj()[:,None]*w0).imag/diff)
    kk=(dx.ravel()@(ker@dx.ravel()))/pi
    # diagonal contribution via derivative
    wp=num(x)/d-(z-.5/x)*w
    kk-=np.sum(dx**2*(w.conj()*wp).imag)/pi
    val=np.real(J)+t*kk+abs(U)**2/(4*pi)
    assert val>0. and (np.sum(dx*abs(w)**2)<=val*1.1)
    return abs(Z),4*pressure.imag/t/n,abs((z*J-.5*U)/pi-pressure)

def laws():
    for n in [1,3,8]:
        for s in [-.13,.13]:
            out=np.array([pressure(n,s,t) for t in [.01,.1,.22,.35]])
            print('complex tilt',n,s,'normalized derivative / variance range',out[:,1].min(),out[:,1].max(),'trace error',out[:,2].max())

def quadratic(n,lam,sgn):
    # Tilt quadratically, using the true law on the plus side and
    # the reference law on the minus side. Test the weighted energy
    # identity by principal values and the Laurent coefficients by
    # differentiating the partition function.
    a,b=ramp(n)
    beta=.5 if sgn>0 else 0.
    alpha=sgn*4*lam/n
    M=Model(a,b,beta)
    u,r=leggauss(90)
    def basis(theta):
        x=M.m+.5*M.g*np.cos(theta[:,None])
        d=.5*M.g*np.sin(theta[:,None])
        T=x[:,:,None]-M.m+M.I
        G=np.prod((1.-((1-M.I)*.5*M.g/T)**2)**(-.5),axis=-1)
        h=(x-M.m)[:,:,None]/T*(1-M.I)+M.I
        return x,d,G,h
    theta=(u+1)*pi/2
    x,d,G,h=basis(theta)
    T=np.sum(a*a+b*b-2*x*x,axis=1)/n**2
    def matrix(bet):
        f=np.exp(-.5*alpha*(x*x-M.m*M.m))*G*r[:,None]*x**(-bet)
        return [(P[:,:,None]*f[:,:,None]*h).sum(axis=0)
                  for P in [x**0,x-M.m,(x-M.m)**2,x*x-M.m*M.m]]
    A,B,B2,C=matrix(beta)
    def expect(bet):
        A,B,B2,C=matrix(bet)
        D=np.linalg.solve(A,B)
        mean=-2*np.trace(D)/n
        W2=mean**2+4*np.trace(np.linalg.solve(A,B2)-D@D)/n**2
        ET=(np.sum(.5*M.g*M.g)-2*np.trace(np.linalg.solve(A,C)))/n**2
        return mean,W2,ET
    m,W2,ET=expect(beta)
    minv,W2inv,ETinv=expect(.5)
    assert sgn*ETinv<=sgn*ET+1.e-12
    if sgn<0:
        assert W2<=4*.568**2*lam**2+4*.568*lam*sqrt(pi*.568/(2*n))+3*.568/n
    coef=np.linalg.solve(A,-B.diagonal())
    def functions(theta):
        x,d,G,h=basis(theta)
        num=-(x-M.m+h@coef)*G
        w=0*x
        for l,k in zip(u,r):
            t0=.5*theta*(1.+l)
            y,dy,g,H=basis(t0)
            w+=.5*theta[:,None]*k*(y-M.m+H@coef)*g*np.exp(-.5*alpha*(y*y-x*x))*(x/y)**beta
        return x,d,w,num
    x,d,w,num=functions(theta)
    assert w.min()>0.
    dx=.5*pi*r[:,None]*d
    J=(dx*w).sum()
    U=(dx*w*x).sum()
    I=(dx*w*x*x).sum()
    ell=(dx*w/x).sum()
    ref=Model(a,b,0.)
    jr=pi*sum(tilted(ref,0.)[4])
    assert abs(ET+.5*W2-4*((1+beta)*J+alpha*I)/(pi*n*n))<1.e-10
    assert sgn*ET<=.7*lam+1/n
    assert J<=jr/(1+alpha*jr/(2*pi))+((1.1*log(n/.0205))**2/(4*pi-8.1) if beta>0 else 0)+1.e-10
    # Numerically integrate K w', K (xw)' by principal values.
    nodes,ww=leggauss(104)
    y,dy,v,f=functions(.5*pi*(1.+nodes))
    wt=num+(alpha*x+beta/x)*w*d
    vt=f+(alpha*y+beta/y)*v*dy
    def pv(z,t):
        out=0.*x
        for yy,u,j in zip(y,t,ww):
            out+=.5*j*np.sum((u-z[:,:,None]*M.I)/(x[:,:,None]-yy),axis=-1)
        return out
    Aw=pv(wt,vt)
    Ax=pv(x*wt+w*d,y*vt+v*dy)
    e1=J-alpha*J**2/(2*pi)+beta*ell**2/(2*pi)
    cor=(J**2+alpha*U**2+beta*(2*U*ell+J**2))/(2*pi)
    e2=I+cor
    e=max(abs((dx*w*Aw).sum()-e1),abs((x*dx*w*Ax).sum()-e2))
    assert e<1.e-8,(e,J,U,I)
    vstar=-16/pi**2*np.mean(np.log(np.sin(pi*(a-np.arange(n))))*(np.arange(1,n+1)/n)**2)
    assert I**2<=vstar*pi*n**3/16*e2+1.e-9
    return sgn*ETinv,e
def factors():
    l=.041
    U=np.arccosh(1/sin(pi*l/2))/pi
    print('enclosure amplitude',U)
    assert U<1.1
    assert .042-(2*pi/300)**2/(4*.286)-.286/14000-pi**2/(2*300**2*14000)>.041
    P=8.1
    c=1.-P/(4*pi)
    C=1.1/sqrt(c)
    B=sqrt(P/c)
    print('coercivity, K and pole dual',c,C,B)
    assert c>.355 and C<1.85 and B<4.8
    n=14000
    r=sqrt(.51*pi*n/4)
    eps=1.1*log(n/.0205)/sqrt(4*pi-P)/r
    R=.568*pi/4+(1.1*log(n/.0205))**2/(4*pi-P)/n
    print('min sqrtJ, eps, R/n',r,eps,R)
    assert r>74.8 and eps<.094 and sqrt(1+eps**2)<1.005 and R<.45
    D=.094+.125*1.85*1.005
    for b in [.11,.28]:
        U=1.85*1.005/(1-(b*1.85)**2)
        E=b*b*1.85*U
        loss=(D+E)**2+(.125*(2*D+E)+4.8/(2*74.8))*U
        print('at b',b,'D, U, E, loss, coeff',D,U,E,loss,.51*(1-loss))
        assert loss<1
        if b<.2:assert .51*(1-loss)>.32
    pref=1/sqrt(2*pi*.32)+sqrt(n)/pi*(.085*exp(-n*.32*.055**2/2)+exp(-.0155*n*.14**2)/(.031*n*.14)+.15*exp(-.015*n*.25**2)+.6*exp(-.011*n*.4**2)+exp(-.0013*n)+998*exp(-.0044*n))
    print('characteristic constant',pref)
    assert pref<.72 and .72*exp(.2*.0625)<.73 and .72*exp(.4*.0625)/.9999<.74
    M=50
    v=sum(-16/pi**2*log(sin(pi*(.021+.286*i/M)/2))*((i+1)/M+.0001)**2*(1/M+1/14000) for i in range(M))
    j=.47
    l=.065
    cor=16/pi*(3*j**2/4/pi/n+j*4.8*sqrt(j)/(2*pi*sqrt(n))+4*l*j*j/2/pi)
    print('weighted variance bound by strips',v,'correction',cor)
    assert v<.6 and cor<.058 and 6*j/pi<1.
    assert .568*pi/4/(1.-4*l*.568/8)<j
    assert .5*(4*.568**2*l+4*.568*sqrt(pi*.568/(2*n)))<.052
    assert 16/pi*j*j/(2*pi*n)<.0001
    extra=exp(.065-(1.28*1.8-1.62*.7-1/(2*.558))*16.74)/(1.8*sqrt(16.74)*.558)
    assert extra<.004 and 1.28+.036*(1.022**2+.07+.003)<1.321
    price=(sqrt(2*.568*(1.321*.74+.004)*.73)+2*.74*sqrt(.568/30)/(300*n))/.9999
    print('T correction, excursion constant',extra,price)
    assert price<.91

def table(d,A):
    L=log(2/d)
    N=A*L/d**2
    B=A+d*d/L
    M=.695*log(N/.021)/N
    v=.558612+1.11/N+N*M*M+4.1*pi/300*M
    y=1/3-1/6/N-(1+d)*M/(2*d)
    G=.588-2*sqrt(3)*pi/300-15/300**2/N
    print('N, v, y, t, m/d, ntu',N,v,y,y*d/v,M/d,A*L*y*y/v)
    print('width, allowed prefactors',G/((1+d)*B),exp(A*L*y*y/(2*v))/(300*(N+1)),exp(A*L*y*y/(2*.51))/(300*(N+1)))
    assert N>14000 and M/d<.0071 and .329<y<1/3 and .558<v<.568
    assert y*d/v<.0625 and A*L*y*y/v>30 and y*d*1.8<.065 and y*d/.51<.08
    assert 2+1/L<A*y*y/(2*v)
    assert G/((1+d)*B)>.00929
    assert exp(A*L*y*y/(2*v))/(300*(N+1))>.91
    assert exp(A*L*y*y/(2*.51))/(300*(N+1))>3.8

if __name__=='__main__':
    test_pole()
    laws()
    for n in [1,2,5,12]:
        out=np.array([quadratic(n,lam,sign) for lam in [.01,.065] for sign in [-1,1]])
        print('quadratic tilt',n,'max signed mean, max energy error',out[:,0].max(),out[:,1].max())
    factors()
    table(.106,53.68)
