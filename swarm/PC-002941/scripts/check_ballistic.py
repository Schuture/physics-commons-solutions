"""Small tests of 7I. Finite cylinders in y, Fourier truncation, no proof by extrapolation."""
import numpy as np
from scipy.linalg import eigh, svdvals
from check_ac import matrices


def contours(d):
    build=matrices(d)
    for magnetic in [False,True]:
        m_near=m_far=m_speed=m_time=1.e9
        for s in (.025,.14,.32):
            H,W=build(s,magnetic)
            ev,U=eigh(H,W)
            D=(build(s+1.e-4,magnetic)[0]-build(s-1.e-4,magnetic)[0])/2.e-4
            for E in ev[ev<.29]:
                B=U[:,abs(ev-E)<1.e-10]
                m_speed=min(m_speed,eigh(B.conj().T@D@B,eigvals_only=True)[0]/s)
                for v in (.00001*s,.002*s):
                    # The positive-energy wave exponent has modulus exp(t Im sqrt(z)).
                    # The two rays from the real axis use z displaced below E.
                    a=.5*s
                    m_time=min(m_time,-np.sqrt(E-1j*a*v).imag/(a*v))
                    for eta in (0.,v):
                        near,_=build(s-1j*v,magnetic)
                        near=near-(E+1j*(eta-a*v))*W
                        m_near=min(m_near,svdvals(near)[-1]/(eta+s*v))
                    # upper and lower continuations for the large-distance estimate
                    for sign in (1,-1):
                        for sign_p in (1,-1):
                            far,_=build(s+1j*sign_p*v,magnetic)
                            far=far-(E+1j*sign*4*v)*W
                            m_far=min(m_far,svdvals(far)[-1]/v)
        print("contours d,mag, minimum near ratio, far ratio, speed ratio, time decay",
              d,magnetic,m_near,m_far,m_speed,m_time)
        assert m_near>.7 and m_far>2.7 and m_speed>1.5 and m_time>.8


def wave_packet(magnetic):
    # transverse cell coordinate, a smooth scalar multiplier of the lowest
    # fiber eigenspace acting on a fixed cylinder vector
    build=matrices(2)
    N=8192
    s=2*np.pi*np.fft.fftfreq(N)
    inds=np.where((s>.13)&(s<.36))[0]
    dim=len(build(.25,magnetic)[0])
    amp=np.zeros((N,dim),complex)
    omega=np.zeros(N)
    for i in inds:
        H,W=build(s[i],magnetic)
        ev,U=eigh(H,W)
        omega[i]=np.sqrt(ev[0])
        u=U[:,np.abs(ev-ev[0])<1.e-10]
        q=(s[i]-.245)/.115
        amp[i]=np.exp(-1/(1-q*q))*(u@(u[dim//2].conj()))
    # mass for the W norm
    amp=amp@np.linalg.cholesky(W).conj()
    amp/=np.linalg.norm(amp)
    speed=np.diff(omega[inds])/(2*np.pi/N)
    print("d2 packet magnetic, velocity range, N, active grid size",magnetic,speed.min(),speed.max(),N,len(inds))
    assert speed.min()>.32 and speed.max()<1.
    x=np.arange(N)
    x[x>=N//2]-=N
    for t in (0,100,400,1600,3200):
        y=np.fft.ifft(amp*np.exp(-1j*t*omega[:,None]),axis=0,norm="ortho")
        P=(abs(y)**2).sum(axis=1)
        m=P@x
        std=(P@(x-m)**2)**.5
        leak=P[(x<=.2*t)|(x>=1.1*t)].sum()
        print("t mean std outside[.2t,1.1t]",t,m,std,leak)
        assert abs(P.sum()-1)<1.e-10
        if t>=1600:
            assert .32<m/t<1. and leak<1.e-5


def intertwining():
    # A finite curl proxy Killing the gradient space. The beta^{-1}
    # factor in the positive spectral measure must be included.
    rng=np.random.default_rng(29410709)
    C=rng.normal(size=(9,9))
    C=C.T+C
    C[0,:]=0
    C[:,0]=0
    b=rng.normal(size=(9,9))
    b=((b.T@b)+np.eye(9))@C
    L=b.T@b
    L[0,0]=1.3
    e,V=eigh(L)
    f,W=eigh(b@b.T)
    def g(x):
        return np.where(x>1.e-8,np.exp(-.3*np.sqrt(abs(x)))*np.sin(x),0.)
    x=b@V
    err=np.linalg.norm((x*(g(e)/e))@x.T-(W*g(f))@W.T)
    print("lifted magnetic to electric filtered measure error",err)
    assert err<1.e-10


if __name__=='__main__':
    for d in (2,3):
        contours(d)
    for mag in (False,True):
        wave_packet(mag)
    intertwining()
