"""Dilation by a smeared energy current. Floating point checks, no inference of rates."""
from spin import *
from stress import currents
from entropy_gradient import gradient
from numpy.polynomial.legendre import leggauss

def centered(a):
    return (a[-2]+4*a[-1]+6*a[0]+4*a[1]+a[2])/16

def check_ring(n):
    b,h,j,t=currents(n)
    sel=np.flatnonzero(bits(n).sum(axis=1)==n//2)
    e,p=np.linalg.eigh(H(n)[sel][:,sel].toarray())
    e-=e[0]
    psi=np.zeros(1<<n)
    psi[sel]=p[:,0]
    def vec(x):
        return p.T@(x@psi)[sel]
    def table(a):
        return np.array([vec(x) for x in a])
    def smooth(a):
        return sum(s*np.roll(a,k,axis=0) for s,k in zip([1,4,6,4,1],range(-2,3)))/16.
    # scalars do not affect the derivative and are omitted throughout
    hv=table(h)
    tv=table(t)
    jv=smooth(table(j))
    xv=smooth(tv-V**2*hv)
    y0=xv[0]
    assert np.max(abs(jv.sum(axis=0)))<1.e-10
    q=np.arange(n)
    distance=np.minimum(q,n-q)
    tau=.62
    def response(z,a):
        return (2j*(a.conj()@z)).real
    xt=np.exp(1j*tau*e)*y0
    c=response(hv.T,xt) # transpose is a kets table in columns
    assert np.max(abs(c-c[(-q)%n]))<1.e-12 and abs(c.sum())<1.e-12
    moment=distance**2/2.
    dd=response(hv.T,-xt*e**2)@moment
    tt=response(tv.T,xt)
    assert abs(dd-tt.sum()+n*tt[n//2])<1.e-10
    assert abs(tt.sum()-response(xv.sum(axis=0),xt))<1.e-10
    # Half-line convolution for symmetric zero-sum kernels
    m=n//2
    u=np.arange(-m,m+1)
    sym=np.r_[c[m]/2,c[m+1:],c[:m],c[m]/2]
    half=np.maximum(0,u[:,None]+u[None,:]).sum(0)
    assert abs(sym@half-c@moment)<1.e-10
    # Explicit harmonic wave and time kernel
    a=n//3
    cut=gradient(psi,n,list(range(a)))
    z=p.T@cut[sel]
    f=n/(2*np.pi)*np.sin((q-(a-1)/2)*2*np.pi/n)
    g=np.roll(f,-1)-f
    omega=2*V*np.sin(np.pi/n)
    fv=f@jv
    gv=g@xv
    assert np.max(abs((omega**2-e**2)*fv-1j*e*gv))<2.e-11
    assert all(abs(x-omega)*n>1 for x,y in zip(e,fv) if abs(y)>1.e-8)
    per=response(z,jv)
    # Exact endpoint identities for the unsmoothed current even for short arcs
    raw=response(z,table(j))
    assert np.max(abs(raw+raw[(a-1-q)%n]))<1.e-10
    assert abs(per@f-raw@smooth(f))<1.e-11
    # Compact kernels and smooth frequency division, first zero frequency then the actual one
    q0,w0=leggauss(96)
    x=np.concatenate([(q0+2*k+1)/8 for k in range(-4,4)])
    w=np.tile(w0/8,8)
    def bump(t):
        return np.exp(-1./np.maximum(1.e-12,1.-t*t))
    norm=w@bump(x)
    def weight(t):
        return (8*bump(2*t)-bump(t))/(3*norm)
    assert abs(w@(x*x*weight(x)))<1.e-11
    error=0
    for om in [0.,omega]:
        r=.8
        def den(b):
            return w@(weight(x)*np.cos(om*b*x))
        def diff(t):
            return weight(t/r)/(r*den(r))-weight(t/(2*r))/(2*r*den(2*r))
        def kernel(t):
            out=0*t
            for lo,hi in zip(np.arange(-4,4)*r/2,np.arange(-3,5)*r/2):
                half=(np.clip(t,lo,hi)-lo)/2
                s=lo+half[:,None]*(1+q0)
                out-=(np.cos(om*(t[:,None]-s))*diff(s))@w0*half
            return out
        zt,zw=2*r*x,2*r*w
        k=kernel(zt)
        assert np.max(abs(k+k[::-1]))<1.e-9
        if not om: assert abs(zw@(k*zt))<1.e-9
        if om:
            ph=np.exp(1j*zt[:,None]*e)
            first=((zw*diff(zt))@ph)*fv
            second=((zw*k)@ph)*gv
            error=max(error,np.max(abs(first-second)))
            assert error<1.e-10
    print(n,"%.9g %.9g %.2e"%(c@moment,per@f,error))
    del b,h,j,t

def larger(n):
    _,p=ground(n)
    a=n//3
    # For a plateau around the cut all smearing drops out.
    from stress import bond,comm
    z=gradient(p,n,list(range(a)))
    r=[]
    for i in [a-1,a]:
        y=.25j*comm(bond(n,i-1),bond(n,i))
        r.append(2*np.vdot(-1j*(y@p),z).real)
    ans=a*sum(r)
    print(n,"%.9f %.9f"%(ans,(r[1]-r[0])/2))
    assert -1. <ans<0.
    # Force term localized in two gaps
    f=np.r_[np.ones(a-1),.75,.25,np.zeros(n-a-1)]
    fv=0*p.astype(complex)
    for i in np.flatnonzero(f):
        fv+=f[i]*(.25j*comm(bond(n,i-1),bond(n,i))@p)
    assert np.linalg.norm(fv)<1.

if __name__=="__main__":
    print("N  moment  harmonic_response  wave_error")
    for n in [6,8,10,12]: check_ring(n)
    print("N  one_third_plateau_response_times_length  first_moment_raw")
    for n in [6,8,10,12,14,16]: larger(n)
    print("PASS")
