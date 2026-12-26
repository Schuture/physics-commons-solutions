"""Angular Rayleigh identities for helical amplitudes. Uses signed polynomials."""
import numpy as np
from winding_checks import ground

def build(b,n,r,p,k):
    v=b*n; N=v//2;q=2*np.pi*k/n
    s=(-1)**np.arange(n)
    B=b*(np.arange(n)%2)
    positions=(r-B)@np.arange(n)
    z=p*np.exp(1j*q*positions+1j*np.pi*k*b/2)
    h=r[:,::2].sum(1)
    f=2*(r/b-.5)*s
    def sum1(y):
        y=z*y
        return np.bincount(h,weights=y.real,minlength=N+1)+1j*np.bincount(h,weights=y.imag,minlength=N+1)
    P=sum1(1.)
    d1=sum1(f[:,0]*1j)
    assert abs(d1-1j*(np.arange(N+1)*4-v)*P/v).max()<1.e-7
    A=[sum1(-f[:,0]*f[:,j]) for j in [1,n-1]]
    return P,d1,A

def unitroots(P):
    z=np.roots(P[::-1])
    d=np.max(abs(abs(z)-1))
    return d,np.sort(np.mod(np.angle(z),2*np.pi)/4)

def factor(P,d1,K,θ):
    # at t, w=exp(4it), Δ=e^{-2 i v t} w L(w).
    N=len(P)-1;v=2*N
    d=np.convolve(d1,d1)-np.convolve(P,K)
    assert max(abs(d[0]),abs(d[-1]))<1.e-6
    d=d[1:-1]
    assert np.max(abs(d-np.conj(d[::-1])))<1.e-6
    h=np.roots(d[::-1])
    h=h[np.argsort(abs(h))[:N-1]]
    L=np.poly(h)[::-1]
    w=np.exp(4j*θ)
    eval1=lambda p:np.polynomial.polynomial.polyval(w,p)
    y=np.exp(2j*θ)*eval1(L)/eval1(d1)
    y/=max(abs(y))
    return y,1-min(abs(y))

def test(b,n,k,long=False):
    r,p,E,gap=ground(b,n)
    M=b*n;N=M//2;q=2*np.pi*k/n
    print('b,n,k',b,n,k)
    P,d1,K=build(b,n,r,p,k)
    dr,θ=unitroots(P)
    print('root error',dr,'0<half-angles<pi/2',np.round(θ,7))
    if dr>1.e-6: return
    t=np.hstack((θ,θ+np.pi/2))
    w=np.exp(4j*t); f=np.polynomial.polynomial.polyval
    B=np.array([f(w,Q)/f(w,d1) for Q in K])
    c=np.cos(2*t+np.array([[-q/2],[q/2]]))
    s=np.sin(2*t+np.array([[-q/2],[q/2]]))
    Eforce=abs(np.sum(c*c*B+2*c*s,axis=0)).max()
    print('force identity error',Eforce,'min |cos|',abs(c).min())
    for h in range(2):
        y,dy=factor(P,d1,K[h],θ)
        if long:print(h,'phases',np.round(np.angle(y),5))
        Y=np.hstack((y,-y))
        D=1-(Y[:,None]*Y.conj()).real; np.fill_diagonal(D,0)
        H=t[:,None]-t; np.fill_diagonal(H,1)
        Z=2/M*(D/np.tan(H)).sum(axis=1)
        error=abs(Z-B[h]).max()
        print('  face',h,'modulus loss',dy,'balance reconstruction',error)
    # check pairwise energy and cosine on real grid
    t=(np.arange(-108,106)+.351)/199
    w=np.exp(4j*t)
    y=f(w,P)
    u=f(w,d1)/y
    C=np.array([u**2-f(w,W)/y for W in K])
    C0=1+u**2
    c=np.cos(2*t+np.array([[-q/2],[q/2]]))
    s=np.sin(2*t+np.array([[-q/2],[q/2]]))
    A=.5-2*E/(n*b*b)
    nearest_error=abs((c*c*(1-u**2+C)-2*c*s*u).mean(axis=0)-A).max()
    print('  Rayleigh min, nearest error',C.real.min(),nearest_error)
    assert C.real.min()>-1.e-7
    assert nearest_error<1.e-4

if __name__=="__main__":
    for n,b,k in [(4,2,1),(6,1,1),(8,1,1),(6,2,1),(6,2,2),(8,2,1),(8,2,2),(8,2,3),(4,4,1),(6,4,1),(4,6,1),(4,3,1)]:
        test(b,n,k,True)

