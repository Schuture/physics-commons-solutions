"""Numerical checks of the angular packet and local mark argument."""
import numpy as np
from scipy.special import beta
from scipy.integrate import quad
rng=np.random.default_rng(29416700)
def packet():
    # Zero extension of smooth angular profile, centered on momentum length .3.
    t=.3
    for R in (4,16,64):
        m=256
        dq=.01
        q=np.fft.fftfreq(m)*m*dq
        w=q[:,None]**2+q**2
        g=np.zeros_like(w)
        v=w<.2**2
        g[v]=np.exp(-1/(1-w[v]/.2**2))
        g/=np.linalg.norm(g)
        z=np.arange(m)-m//2
        x=z[:,None]**2+z**2
        x=x/(m*dq)**2*(2*np.pi)**2
        for y in (0.,.3,1.):
            phase=-(w[v]/(t+np.sqrt(t*t-w[v]/R**2)))*y
            h=np.zeros_like(g,dtype=complex)
            h[v]=g[v]*np.exp(1j*phase)
            p=np.fft.fftshift(np.fft.ifft2(h,norm='ortho'))
            norm=np.sum(abs(p)**2)
            z2=np.sum(p**2)
            err=abs(np.sum(h*h)-z2)
            mom=np.sum(x*abs(p)**2)
            tail=np.sum(abs(p[x>120**2])**2)
            print('beam R,y, norm, bilinear real part, Parseval error, tail, second moment/120^2',
                  R,y,norm,z2.real,err,tail,mom/120**2)
            assert abs(norm-1)<1.e-12 and z2.real>.95 and err<1.e-12
            assert tail<=mom/120**2
def overlap():
    # Moves at the critical size. Compare product Hellinger and affinity bounds.
    a=1/beta(.5,81)
    root=lambda x:np.sqrt(a)*max(0.,1-x*x)**40
    dsq=quad(lambda x:(80*x)**2*a*(1-x*x)**78,-1,1)[0]
    for d in (2,3):
        for R in (4,8,16,32):
            n=R**(d+1);h=.025/R**2
            H2=quad(lambda x:(root(x)-root(x+h))**2,-1.1,1.1,epsabs=1.e-18)[0]
            prod=-2*np.expm1(n*np.log1p(-.5*H2))
            print('d, R, one H^2, product H^2, upper bound',d,R,H2,prod,n*h*h*dsq)
            assert prod<=(1+1.e-9)*n*h*h*dsq
    # Conditional angular changes on the circle t -> t + s cos(t)
    t=np.arange(16000)*2*np.pi/16000
    for h in (.01,.001,.0001):
        v=np.mean((np.sqrt(1-h*np.sin(t))-1.)**2)
        assert v<h*h
        print('angular move, H^2/h^2',h,v/h**2)
def algebra():
    # Complex polarization, mixed radial and tangent tests.
    for d in (2,3):
        z=rng.standard_normal((60000,d))+1j*rng.standard_normal((60000,d))
        z/=np.linalg.norm(z,axis=1)[:,None]
        v=rng.standard_normal(z.shape)
        v/=np.linalg.norm(v,axis=1)[:,None]
        a=(v*z).sum(1)
        L=np.abs(1-d*abs(a)**2)
        q=z-a[:,None]*v
        B=np.linalg.norm(a[:,None]*q,axis=1)
        y=L+B
        print('d, minimum joint polarization test',d,y.min())
        assert min(y)>.24
        # exact tangent derivative of the principal symbol
        direction=rng.standard_normal(z.shape)
        direction-=v*(v*direction).sum(1)[:,None]
        g=lambda u:np.sum(z**2,axis=1)-d*((z*u).sum(1))**2
        f=lambda t:(v+t*direction)/np.linalg.norm(v+t*direction,axis=1)[:,None]
        h=1.e-6
        err=np.max(abs((g(f(h))-g(f(-h)))/(2*h)+2*d*a*(z*direction).sum(1)))
        print('angular bilinear derivative max absolute error',err)
        assert err<1.e-8
def commutator():
    # One-dimensional block index in the longitudinal coordinate
    for R in (3,5,8,12):
        j=np.arange(-2*R*R,2*R*R)
        D=j[:,None]-j[None,:]
        K=np.exp(-abs(D))
        win=np.maximum(0.,1.-abs(j/R**2))
        J=K*(win[None,:]-win[:,None])
        z=rng.standard_normal(len(j))+1j*rng.standard_normal(len(j))
        skew=abs(z@(J@z))+abs((z.conj()@(J@z)).real)
        c=np.max(abs(J).sum(1))
        M=np.max((abs(D)*K).sum(1))
        print('commutator R, skew errors, R^2 row norm, moment bound',R,skew,c*R**2,M)
        assert skew<1e-11 and c*R**2<M+1e-10
if __name__=='__main__':packet();overlap();algebra();commutator()
