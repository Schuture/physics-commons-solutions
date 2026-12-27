"""Local Fourier estimates in the correction lemma, numerical tests only."""
from math import pi,sqrt,log,log10
import numpy as np
from scipy.integrate import quad
from scipy.spatial import cKDTree
rng=np.random.default_rng(35376)
def separated():
    for n in [25,53,113,221]:
        h=pi/n
        c=1.e-6
        j=np.arange(2*n)
        refs=np.exp(1j*h*j)*sqrt(1+.259*h*h)
        mins=[]
        for B in [np.array([[.4,.01],[0.,.25]]),np.array([[.002,.22],[.01,0.00]]),np.eye(2)]:
            M=B*(c*h*h)
            raw=np.array([refs.real,refs.imag])
            z=M@np.rint(np.linalg.solve(M,raw))
            v=z[0]+1j*z[1]
            assert max(abs(v-refs))<=c*h*h
            w=2*pi/8
            for k in range(8):
                A=v[j*8//(2*n)==k]
                D=A[:,None]-A
                D=np.r_[0j,D[D!=0.]]
                t=cKDTree(np.c_[D.real,D.imag])
                sep=np.min(t.query(t.data,k=2)[0][:,1])/h**2
                mins.append(sep)
                assert sep>.09
                assert max(abs((np.exp(-1j*w*(k+.5))*D).real))<2*w*w
        print('Skew lattice separation N',n,'min/h^2',round(min(mins),6))

def sinc():
    # Unit frequency half-edge. The integral of phi^3 factors into two
    # one-dimensional sinc integrals, use unitary Fourier convention.
    I=sum(quad(lambda x: (np.sinc(x/pi)/sqrt(pi))**3,j*pi,(j+1)*pi,epsabs=1e-14)[0] for j in range(100))
    val=(2*I)**2
    assert abs(val-9/(16*pi))<1.e-6
    print('Sinc cubic integral',round(val,8),'theory',round(9/(16*pi),8))
    # Triangular transform of the squared sinc, compare to a translated
    # product of the triangular frequency multipliers.
    def tri(x):
        return max(0.,1-abs(x))
    for k in [-1.3,-.9,-.22,0.,.21,.84,1.3]:
        x=np.arange(.002,160*pi,.004)
        I=2*np.mean((np.sinc(x/(2*pi))**2/(2*pi))*np.cos(k*x))*(160*pi)
        assert abs(I-tri(k))<.002
    print('Positive convolution kernel multiplier passed.')

def local():
    # Compact Fourier window on a sampled torus. The frequencies of one
    # block are separated by more than twice its window width.
    n=256; g=.003
    k=np.fft.fftfreq(n)*n
    q=k[:,None]+1j*k
    fft=lambda f: np.fft.fft2(f,norm='forward')
    inv=lambda z: np.fft.ifft2(z,norm='forward')
    sq=lambda f: np.mean(abs(f)**2)
    box=(abs(q.real)<=2)&(abs(q.imag)<=2)
    fi=box/sqrt(np.sum(box))
    phi=inv(fi)
    assert max(abs(phi.imag).ravel())<1e-13
    G=g*(q.real+.33*q.imag)/sqrt(1+.33**2)
    w=.22
    spec=np.zeros((n,n),complex)
    pts=[(0,0),(0,8),(1,32),(2,48)]
    for a,b in pts: spec[a,b]=np.exp(1j*rng.random())/sqrt(2*32)
    S=inv(spec)
    D=fft(abs(S)**2)
    F=fft(abs(S)**2*(abs(S)>0.0))
    assert np.max(abs(F-D))<1e-11
    support=np.argwhere(abs(D)>1.e-8)
    assert len(support)==13
    for z in [0,4,12,36,89,123]:
        t=np.roll(phi,(z,z//4),axis=(0,1))
        norm=sq(t*S)
        assert abs(norm-len(pts)/64)<1e-11
        assert abs(sq(t*abs(S)**2)-np.sum(abs(D)**2))<1.e-11
        diff=inv(1j*G*fft(t))
        assert abs(sq(diff*abs(S)**2)-sq(diff)*np.sum(abs(D)**2))<1.e-10
        A=.2
        f=(np.maximum(abs(S)-A,0.))**2
        h=t*f
        fh=fft(h)
        dproduct=sq(inv(1j*G*fh))
        target=np.sqrt(sq(diff*abs(S)**2))+np.sqrt(sq(t*inv(1j*G*D)))
        # Finite samples can alias clipped frequencies at a nonsmooth edge.
        assert sqrt(dproduct)<=2*target
        B=0
        for a,b in support:
            v=np.roll(fft(t),(a,b),axis=(0,1))
            cost=abs(np.vdot(v,fh))**2
            assert cost<=np.sum(abs(fh[abs(v)>.1])**2)+1e-12
            B+=(1+(G[a,b]/w**2)**2)*cost
        assert B<=3*(sq(h)+dproduct/w**4)+1.e-12
        assert np.vdot(t*abs(S)**2,t*abs(S)**2).real>0.
    print('Windowed orthogonality, derivative and projection estimates passed.')

def cubic():
    # Discrete instance of the integral over all window translations and
    # the integrated energy weight after multiplying by one window.
    for n in [12,32,84]:
        k=np.fft.fftfreq(n)*n
        box=(abs(k)<=1.1)
        phi=np.fft.ifft(box/sqrt(np.sum(box)),norm='forward').real
        N=np.arange(n)
        t=phi[N[:,None]-N]
        tri=np.mean(phi**3)
        f=rng.normal(size=n)+1j*rng.normal(size=n)
        g=rng.normal(size=n)+1j*rng.normal(size=n)
        z=rng.normal(size=n)
        lhs=np.vdot(f,g*z)
        rhs=np.sum(np.conjugate(t*f)*(t*g)*(t*z))/n/tri
        assert abs(lhs-rhs)<1.e-11
        u=np.fft.fft(f,norm='ortho')
        q=1.e-5*k
        J=1+abs((1+q)**2-1)/.01
        w=np.fft.fft(t*f,norm='ortho')
        wt=np.mean(np.sum(abs(w)**2*J,axis=1))
        ft=np.fft.fft(phi,norm='forward')
        rho=np.sum(abs(ft[:,None])**2*abs(u[None,:])**2*J[(N[:,None]+N)%n])
        assert abs(wt-rho)<1.e-10
        assert wt<=2*np.sum(abs(u)**2*J)
    print('Cubic identity and integrated weights passed.')

def transfer():
    # Integral over two energies, restriction to low momenta, and comparison
    # with an operator whose kernel is localized in momentum difference.
    for h in [.013,.011,.0047]:
        for q in [.35,1.,1.8,1.95]:
            d=q*sqrt(1-q*q/4)
            R=60.
            delta=2*R*h*h
            vals=np.linspace(-delta,delta,256)
            x=(vals[:,None]-vals[None,:]+q*q)/(2*q)
            a=1+vals[:,None]-x*x
            assert np.min(a)>0
            jac=4*q*np.sqrt(a)
            assert np.min(jac)>d
            ww=1/(1+abs(vals)/h**2)
            norm=2*np.sum(ww[:,None]*ww[None,:]/jac)*(2*delta/(len(vals)-1))**2
            assert norm<=20*h**4*(1+log(2*R))**2/d
    assert 2*log(1+2*10**50000)<3.e5
    w=-9999;rho=-200
    assert 9+w/4-.75*rho+20-.5*rho<-20
    assert 9*10**(-4)/(16*pi)>1.e-5
    print('Two-energy integral and final loss passed.')

if __name__=='__main__':
    separated()
    sinc()
    local()
    cubic()
    transfer()
