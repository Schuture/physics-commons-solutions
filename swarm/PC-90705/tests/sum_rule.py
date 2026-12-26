"""First spatial harmonic sum rule and direct coefficient check. Numerical only."""
from spin import *
from stress import derivative,currents,TINF,EINF
from bethe import roots
from scipy.linalg import eigh
from math import pi

def charge(n):
    x=roots(n,0)
    d2=16*(12*x*x-1)/(pi*(1+4*x*x)**3)
    hom=-1-pi*d2.sum()/n
    flux=TINF+derivative(n,0)[2]/n**2
    return hom,flux,hom/4+flux

def small(n):
    b,h,j,t=currents(n)
    sel=np.flatnonzero(bits(n).sum(axis=1)==n//2)
    e,U=eigh(H(n)[sel][:,sel].toarray())
    psi=np.zeros(1<<n)
    e-=e[0]
    psi[sel]=U[:,0]
    def col(x):
        return U.T@(x@psi)[sel]
    def mean(x):
        return np.vdot(psi,x@psi)
    d=np.array([(1j*mean(j[0]@h[i]-h[i]@j[0])).real for i in range(-2,2)])
    q=np.arange(-2,2)
    x=q+.5
    b0=mean(b[0]); w0=mean(b[0]@b[1]@b[0]); c0=8*mean(t[0])+2*b0
    assert np.max(abs(d-np.array([-c0,-2*(b0-w0),2*(b0-w0),c0])/8))<1.e-12
    D1,D3=d@x,d@(x**3)
    C,T,M=charge(n)
    assert abs(C-(2*b0-w0+c0))<1.e-10 and abs(D1-M)<1.e-10
    half=0.
    for i in [0,1]:
        for l in range(1,4):
            half+=4*(i-.5)*l*(1j*mean(j[i]@h[l]-h[l]@j[i])).real
    # Raw b from the local half-boost evaluated at two sites in finite volume
    assert abs(half-2*d[3]-2*d[2])<1.e-10
    assert abs(half+2*D3/3-13*D1/6)<1.e-10
    p=2*pi/n
    s=2*np.sin(p/2)
    phase=np.exp(1j*p*np.arange(n))
    fh=col(sum(phase*a for phase,a in zip(phase,h)))
    fx=col(sum(phase*(a-V**2*c) for phase,a,c in zip(phase,t,h)))
    f=2*np.sum(e*abs(fh)**2)/(n*s**4)
    eff=((np.cos(q*p)-np.cos((q+1)*p))@d)/s**4
    assert abs(eff-f)<1.e-9
    # Time integral of the zero-frequency difference kernel represented by a
    # Gaussian multiplier. Test the equality for arbitrary evolution times too.
    assert np.max(abs(s*s*fx-(e**2-s**2*V**2)*fh))<1.e-10
    tau=.392
    time=np.exp(1j*e*tau)
    cv=-2*np.imag((time*col(t[0]-V**2*h[0])).conj()@np.array([col(y) for y in h]).T)
    exact=2*np.sum(abs(fh)**2*(e**2/s**2-V**2)*np.sin(e*tau))/n
    assert abs(cv@phase-exact)<1.e-10
    assert abs(np.sum(cv))<1.e-10
    rel=np.exp(-(.13*e)**2)-np.exp(-(.32*e)**2)
    sm=2*np.sum(rel[1:]*(fx[1:].conj()*fh[1:]).real/e[1:])/(s*s*n)
    test=(2/(n*s**4))*np.sum(rel[1:]*e[1:]*(1-V**2*s*s/e[1:]**2)*abs(fh[1:])**2)
    assert abs(sm-test)<1.e-11
    print(n,"%.8f %.8f %.9f %.9f %.9f"%(D1*n*n,D3,half,f,8*f-2*half))

if __name__=="__main__":
    print("N    N^2 D1     D3        local_b     sum-rule  8*sum-rule-2*local_b")
    for n in [6,8,10,12]: small(n)
    print("N   N^2(C-Cinf)  N^2 D1  candidate ratio -8*D1/(v^2*s_p^2)")
    for n in [8,16,32,64,128,256,512,1024]:
        a,b,c=charge(n)
        v=-8*c/(V*2*np.sin(pi/n))**2
        assert abs((a+4*TINF)*n**2+pi**4/12)<120/np.log(n)**2
        assert abs(v-1/3)<3/np.log(n)**2
        print(n,"%.9f %.9f %.9f"%((a+4*TINF)*n*n,n*n*c,v))
    print("PASS")
