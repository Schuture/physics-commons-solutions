"""Numerical Hamiltonian tests, separate from all analytic bounds.
The constants here are finite-size choices, not estimates of proof constants.
"""
from math import ceil,cos,pi,log,sqrt
import numpy as np
from scipy.integrate import solve_ivp

def sweep(L,N,j,z,a,beta):
    M=N*L
    xi=M+(j+z)*L
    g=a/2
    speed=.18*min(1,log(2+L)/sqrt(N))
    T=L/speed
    eta=.26
    rho=eta*speed*sqrt(N)/log(2+L)
    c=g*rho/sqrt(N)
    ini=M+np.arange(N)*L-xi
    pin=np.r_[1.+0j,np.zeros(3*N+N),1.+0j]
    def run(full):
        def rhs(t,p):
            s=p[0]
            A,B,U,y=p[1:-1].reshape(4,N)
            alpha=p[-1]
            det=ini+speed*t
            rate=c*g/np.hypot(g,det)
            # Basis A,B,t. The counter-rotating term is exact here.
            fc=np.cos(2*(xi*t+beta)) if full else 0.
            fs=np.sin(2*(xi*t+beta)) if full else 0.
            ds=c*((1+fc)*A-1j*fs*B).sum()
            dA=det*B+(1+fc)*c*s+1j*fs*g*U
            dB=det*A+(1+fc)*g*U+1j*fs*c*s
            dU=g*((1+fc)*B-1j*fs*A)
            return -1j*np.concatenate(([ds],dA,dB,dU,rate*alpha,[rate@y]))
        sol=solve_ivp(rhs,(0,T),pin,method='DOP853',rtol=1e-9,atol=1e-11)
        assert sol.success
        return sol.y[:,-1]
    slow=run(False)
    full=run(True)
    assert abs(np.linalg.norm(full[:1+3*N])-1)<1e-7
    assert abs(np.linalg.norm(slow[1+3*N:])-1)<1.e-8
    p=1-abs(full[0])**2
    q=1-abs(slow[0])**2
    approx=1-abs(slow[-1])**2
    print('sweep',M,N,j,z,a,'full/slow/star',*(f'{x:.6f}' for x in (p,q,approx)),flush=True)

def coeff(P,N,idx,zeta,mul):
    # K=2πP. Frequencies m_j=2π(N+j)P make the transform a shifted FFT.
    n=1<<(mul*(4*N*P+P)).bit_length()
    x=np.arange(n)/n
    t=np.clip(np.minimum(x,1-x)*4,.001,.999)
    v=np.exp(-1/t)
    chi=v/(v+np.exp(-1/(1-t)))
    f=np.fft.ifft(chi*np.exp(1j*(zeta*x-pi*P*x*x)))
    kx=idx-(N+np.arange(N))*P
    main=f[kx]
    f=np.fft.ifft(chi*np.exp(1j*(zeta*x+pi*P*x*x)))
    return .5*(main+f[idx+(N+np.arange(N))*P])

def cells(P,zeta=1.,phase=.57):
    K=2*pi*P
    N=ceil(log(K))**2
    j=N//2
    idx=(N+j)*P+P//2
    F=coeff(P,N,idx,zeta,1)
    better=coeff(P,N,idx,zeta,2)
    assert np.max(abs(F-better))<1e-10
    assert abs(abs(F[j])*sqrt(K)-sqrt(pi/2))<.01
    w=.04
    lam=.08
    steps=ceil(2*w*K/lam)
    rho=.25*lam
    speed=2*w/steps
    s=np.ones(N,dtype=complex)/sqrt(N)
    u,v,h=np.zeros((3,N),dtype=complex)
    def refl(x):
        return 2*x.mean()-x
    def rot(x,y,t):
        return np.cos(t)*x-1j*np.sin(t)*y, np.cos(t)*y-1j*np.sin(t)*x
    for n in range(steps):
        ang=(F*np.exp(1j*(zeta*n+phase))).real
        ph=np.exp(1j*((1-w)*n+.5*speed*n*n))
        A=(u/ph+v*ph)/sqrt(2)
        B=(u/ph-v*ph)/sqrt(2)
        if n%2: s=refl(s)
        s,A=rot(s,A,rho*ang)
        if n%2: s=refl(s)
        h,B=rot(h,B,ang)
        u=(A+B)*ph/sqrt(2)
        v=(A-B)/ph/sqrt(2)
    assert abs(sum(np.vdot(x,x).real for x in (s,u,v,h))-1)<1e-8
    p=1-abs(s.sum())**2/N
    print('cells',P,N,steps,zeta,'p',f'{p:.7f}','off-label max',f'{max(abs(np.delete(F,j))):.3g}',flush=True)

if __name__=='__main__':
    for j,z,a,beta in ((0,0.,1.,0.),(1,.5,2.,1.23),(2,1.,1.,-1.),(1,.04,1.57,3.04)):
        sweep(6.,3,j,z,a,beta)
    for P in (128,512,2048):
        cells(P)
    cells(512,1.019,2.31)
