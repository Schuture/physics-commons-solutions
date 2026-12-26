"""Direct twisted rows, energy and linearized spin response. Floating point."""
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import quad
from math import pi
from hierarchy import pair, interval, phi, R, fctr, err
from fusion import harm
from functools import lru_cache

def config(m,n,total=None):
    d=m+1
    p=np.arange(d**n)
    if total is None: return p
    return p[sum(p//d**i%d for i in range(n))==total+n*m//2]

def entries(m,n,l):
    d=m+1
    lab=np.array([(l//d**i)%d for i in range(n)])
    v=np.arange(n)
    h=sum(2*(harm(int(a))-harm(m))*P for a,P in pair(m,m).items())
    stack=[]
    change=[]
    for i in v:
        j=(i+1)%n
        other=l-lab[i]*(d**i)-lab[j]*(d**j)
        row=lab[i]*d+lab[j]
        stack.append(h[row[:,None],row]*(other[:,None]==other))
        change.append(lab[j,:,None]-lab[j])
    return np.array(stack),np.array(change),lab-m/2

def tmatrix(m,r,n,z,labels,theta=0.):
    d=m+1
    rmat=R(r,m,z).reshape(r+1,d,r+1,d).transpose(1,3,0,2)
    a=np.eye(r+1)
    for i in range(n):
        lab=labels//(d**i)%d
        a=a@rmat[lab[:,None],lab]
    return np.einsum('ijaa,a->ij',a,np.exp(1j*theta*(np.arange(r+1)-r/2)))

def check(m,n=4):
    l=config(m,n,0)
    H,C,lab=entries(m,n,l)
    def solve(t):
        A=H[:-1].sum(axis=0)+H[-1]*np.exp(-1j*t*C[-1])
        return eigh(A)
    t=.37
    z=.15+.41j
    def T(r,z):return tmatrix(m,r,n,z,l,t)
    gap,U=solve(t)
    errors=[]
    for r in range(1,4):
        errors.append(err(T(r,1-z.conjugate()),T(r,z).conj().T))
        a=T(r,z)
        b=T(m,.43)
        errors.append(err(a@b,b@a))
        norm=phi(r,m,z)**n
        errors.append(err(a@T(r,z+1),np.eye(len(l))*norm+
                    ((-z)**n if r==m else 1)*T(r+1,z+.5)@T(r-1,z+.5)))
    test=U[:,0]
    A=T(m,.37)
    errors.append(err(A@test,(test.conj()@A@test)*test))
    h=.001
    gap0,V=solve(0)
    g,v=solve(h)
    E=n*2*(g[0]-gap0[0])/h**2
    # reconstruct x = atan(y) polynomial for the two twists, to avoid
    # repeated matrix products in real-line integrations
    @lru_cache(None)
    def interp(r,j):
        degree=n*min(r,m)
        w=(V if j==0 else v)[:,0]
        x=np.arange(2*degree+1)*2*pi/(2*degree+1)
        vals=[w.conj()@tmatrix(m,r,n,1j*np.tan(s),l,j*h)@w*np.cos(s)**degree for s in x]
        return np.fft.fft(vals)/len(vals)
    def hh(r,y,j=0):
        coeff=interp(r,j)
        x=np.arctan(y)
        val=coeff@np.exp(1j*x*np.fft.fftfreq(len(coeff))*len(coeff))
        den=np.prod(interval(r,m)**2*np.cos(x)**2+np.sin(x)**2)
        return 2*np.log(abs(val))-n*np.log(den)
    def resp(r,y):
        return -2*(hh(r,y,1)-hh(r,y))/h**2
    def integrate(f):
        return sum(quad(f,left,right,epsabs=5.e-7)[0]
                   for left,right in [(-14,-1),(-1,0),(0,1),(1,14)])
    diffs=[]
    for r in range(1,4):
        y=.66
        val=(1-np.exp(-hh(r,y)))*integrate(
             lambda x:(resp(r-1,x)+resp(r+1,x))/(2*np.cosh(pi*(x-y))))
        diffs.append(abs(val-resp(r,y)))
        vals=[resp(r,x) for x in [.04,.33,.6,1.,4.,9.]]
        assert min(vals)>=max(0,r-m)*(max(0,r-m)+2)/6-2.e-6
        assert max(vals)<=r*(r+2)/6+2.e-6
    # subtract the roundoff-floor value (kernel ~ 1/y^2)
    E1=pi*n*quad(lambda x:(resp(m,x)-resp(m,0))*np.cosh(pi*x)/np.sinh(pi*x)**2,
             .002,12,epsabs=4.e-6)[0]
    print(f'{m} {n}  {max(errors):.2e}    {max(diffs):.2e}   {E:.8f}  {E1:.8f}    {m/2:.3f}')
    assert max(errors)<1.e-9 and max(diffs)<5.e-6 and abs(E-E1)<5.e-4
    # r large on the singlet at zero twist. Use highest auxiliary weight
    # as the coherent test vector in the trace argument.
    for r in [4,12,36]:
        y=.55*r
        vtx=R(r,m,1j*y)/np.sqrt(phi(r,m,1j*y))
        t0=np.zeros(((r+1),(m+1)**n),complex)
        t0[-1,l]=V[:,0]
        shape=(r+1,)+(m+1,)*n
        v1=t0.reshape(shape)
        for j in range(n):
            u=np.moveaxis(v1,j+1,1)
            v1=np.moveaxis((vtx@u.reshape(vtx.shape[0],-1)).reshape(shape),1,j+1)
        a=abs(np.vdot(t0,v1))
        print(f'aux {r:2d} singlet overlap {a:.8f}     r*(1-overlap) {r*(1-a):.6f}')
        assert 0.<=a<=1+1.e-11
    assert a>.85

def edge(m,R=24):
    dx=.125
    x=np.arange(-128,129)*dx
    sh=dx/(2*np.cosh(pi*(x[:,None]-x)))
    left=dx*np.sum(1/(2*np.cosh(pi*(x[:,None]-x[0]+np.arange(1,len(x))*dx))),axis=1)
    sh[:,0]+=left
    sh[:,-1]+=.5-sh.sum(axis=1)
    r=np.arange(R+2)[:,None]
    hi=np.log((r+1)**2)
    H=hi+0*x
    d=2*np.exp(-pi*x)
    D=np.zeros((R,len(x)))
    D[m-1]=d
    lo=np.maximum(0,r-m)*(np.maximum(0,r-m)+2)/6
    up=r*(r+2)/6
    for j in range(1200):
        H[1:-1]=np.logaddexp(0,(H[2:]+H[:-2])@sh.T-D)
        H[-1]=hi[-1]+(R+1)/(R+2)*(H[-2]-hi[-2])
    U=up+0*x
    U[-1]=.5*(lo[-1]+up[-1])
    p=-np.expm1(-H)
    W=np.zeros_like(U)
    for j in range(1200):
        U[1:-1]=p[1:-1]*((U[2:]+U[:-2])@sh.T)
        W[1:-1]=p[1:-1]*((W[2:]+W[:-2])@sh.T+pi*D)
    assert np.min(U-lo)>-1.e-8 and np.max(U-up)<1.e-8
    cost=pi*dx*U[m]@d
    j=m+3
    flux=dx*(W[j]@(sh@U[j+1])-U[j]@(sh@W[j+1]))
    def a(j): return 2*np.log((j+1)/(j+1-m))
    k=1500
    approx=(a(k)*(k+1)**2-a(k+1)*k**2)/12
    print(f'{m}   {cost:.8f} {flux:.8f} {approx:.8f} {m/2:.4f}')
    assert abs(cost-flux)<.005 and abs(approx-m/2)<.005 and abs(cost-m/2)<.15

def central():
    for n in (4,6):
        l=config(2,n,0)
        A=tmatrix(2,2,n,.5,l)/(2.25**n)
        w,U=eigh(A)
        err0=[]
        for y in [0,.125,.25,.5,1.,2.5,6.]:
            B=tmatrix(2,2,n,.5+1j*y,l)/np.exp(fctr(2,2,y)*n)
            T=tmatrix(2,1,n,1j*y,l)/phi(1,2,1j*y)**(n/2)
            err0.append(err(B+np.eye(len(B)),T@T.conj().T))
        print(f'N={n}  min={w[0]:.8f} max={w[-1]:.8f} max equation error {max(err0):.2e}')
        assert max(err0)<1.e-9 and w[0]>=-1-1.e-9

if __name__=='__main__':
    print('m N   matrix error  linear eq.   N Epp      Poisson     target')
    for m in (1,2,3):check(m)
    print('one end, grid: m  integral     flux   limiting approx.  target')
    for m in (1,2,3,4):edge(m)
    print('m=2 center, divided by bulk')
    central()
    print('PASS')

