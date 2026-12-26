"""Numerical tests of the small-load response, its guard error and affine reset."""
import numpy as np
from free_checks import bump,lap,block_symbol
def fine_rows(L,m=7):
    n=m*L
    x=bump(L,(L-1)*.5)
    d=lap((n,n))
    k=block_symbol(d,L)
    d[0,0]=1
    xhat=np.fft.fft(x,n)
    a=xhat[:,None]*xhat[None,:]*np.tile(k,(L,L))/d
    a[0,0]=L*L
    ps=np.fft.ifft2(a).real
    rng=np.random.default_rng(854)
    phi=np.zeros((n,n))
    phi[::L,::L]=rng.uniform(-1.,1.,(m,m))
    return np.fft.ifft2(np.fft.fft2(phi)*np.fft.fft2(ps)).real
def packet(L):
    # exact planar rotation, output amplitude t, input direction of size t
    x=fine_rows(L)
    a=np.roll(x,-1,axis=0)-x
    b=np.roll(x,-2,axis=0)-x
    t=1e-3
    ds=[]
    for d in range(9):
        def ff(c):
            if d==0:
                return np.sin(t*c)**2/t**2
            return -0.5*(2*t*c)**d*np.cos(2*t*c+d*np.pi/2)/t**2
        ds.append((np.abs(ff(b)-4*ff(a))).mean()*L**2)
    print("L",L,"L times mean response summed over cell (orders 0 to 8)"," ".join("%.6g"%(L*d) for d in ds))
    assert max(ds)*L<200
def guard():
    from numpy.polynomial.hermite import hermgauss
    z,w=hermgauss(48)
    w/=np.sqrt(np.pi)
    z*=np.sqrt(2.)
    # Smooth non-affine degree-4 packet in normalized angles. Enforce symmetric cutoff.
    for p in (32,64,128,256):
        guard=np.minimum(1., np.maximum(0., 2.-20.*np.abs(z)/p))
        x=.025
        ff=lambda v:v**4*np.exp(-v*v)
        a=np.dot(w,guard*(ff(x+z/p)-ff(x)))
        print("p",p,"guarded difference times p^2",a*p*p)
        assert abs(a*p*p)<.02
def reset():
    rng=np.random.default_rng(55)
    beta=rng.uniform(-2,2,4)
    u=rng.uniform(-2,2,2)
    disp=np.array([[0,1],[2,3],[1,-1],[2,1]])
    co=2*(beta[:,None]*disp**2).sum(0)
    det=2*sum(beta*((disp*u)**2).sum(1))-co@(u*u)
    print("diagonal affine remainder after reset",det)
    assert abs(det)<1e-12
if __name__=='__main__':
    for L in (4,8,16,32,64):packet(L)
    guard();reset()
