"""Small tests for the variable-phase inverse and smoothing iteration (Section 4G).
Frequency variables are periodic. The j variable is periodized independently.
No linear system in this test defines the infinite-volume theorem.
"""
import numpy as np
from stealth import exp_off

def norm(x):
    return float(np.max(np.abs(x)))

def inverse(a, f, H, directions=False):
    """Return obstruction and half-wave solution using H cells from each side.
    Last two indices (cell j, frequency t). A stack of rhs allowed.
    """
    forward = np.zeros_like(f)
    back = np.zeros_like(f)
    for m in range(H):
        forward = (f + np.roll(forward,-1,axis=-2)) / a
        back = np.roll(a*back-f,1,axis=-2)
    cf = np.fft.fft(forward)
    cb = np.fft.fft(back)
    obs = (cf[..., -1]-cb[..., -1])/f.shape[-1]
    cf[..., f.shape[-1]//2:] = cb[..., f.shape[-1]//2:]
    x = np.fft.ifft(cf)
    return obs,x

def band(u,t):
    a=np.exp(1j*(t+u))
    return a

def project(z,L):
    return np.fft.ifft(np.fft.fft(z)*(np.abs(np.fft.fftfreq(z.shape[-1])*z.shape[-1])<=L))

def tests(rng,n,m,H):
    t=2*np.pi*np.arange(m)/m
    v=rng.uniform(-1,1,(n,1))
    u=(.075+.025*v)*np.sin(2*t)+.12*np.sin(t)
    a=band(u,t)
    f=v*np.exp(4j*t)+np.exp(v*np.exp(-2j*t))
    X=rng.normal(size=(n,1))*np.exp(v*np.exp(3j*t))
    IX=a*X-np.roll(X,-1,axis=0)
    U=np.eye(n)[:,:,None]*(1+.05*v*np.exp(-3j*t))
    inp=np.concatenate([IX[None],f[None],U])
    o,x=inverse(a,inp,H)
    print('inverse on exact ranges, obstruction, recovery',norm(o[0]),norm(X-x[0]))
    assert max(norm(o[0]),norm(X-x[0]))<1.e-10
    assert norm(o.imag)<1.e-10
    mat=o[2:].real.T
    c=np.linalg.solve(mat,-o[1].real)
    y=x[1]+np.tensordot(c,x[2:],axes=1)
    resid=a*y-np.roll(y,-1,axis=0)-f-np.tensordot(c,inp[2:],axes=1)
    print('obstruction matrix norm from I, condition number, residual',
            np.linalg.norm(mat-np.eye(n),np.inf),np.linalg.cond(mat),norm(resid))
    assert np.linalg.norm(mat-np.eye(n),np.inf)<.5 and norm(resid)<1.e-10
    # A commutator acting on a truncated distribution with zero coefficient -1.
    # Use a larger spectral grid than its support to avoid spurious wrapped modes.
    z=rng.normal(size=(n,m))+1j*rng.normal(size=(n,m))
    freq=np.fft.fftfreq(m)*m
    z[:,np.abs(freq)>m//4]=0
    z[:,-1]=0
    z*=1+np.abs(freq)
    z0=np.fft.ifft(z)
    plus=lambda x:np.fft.ifft(np.fft.fft(x)*(freq>=0))
    for scale in [1.,.1,.01,0.]:
        b=band(u*scale,t)
        cm=plus(b*z0)-b*plus(z0)
        print('phase scale, norm of smoothed commutator',scale,norm(np.fft.fft(cm)))
        assert norm(np.fft.fft(cm))<2*scale+1.e-11
    # Wrong sign Fourier tails are suppressed by nonstationary phase.
    U=0.
    for l in range(1,H+1):
        U=U+np.roll(t+u,l,axis=0)
        if l in [3,6,12,24,48]:
            h=np.fft.fft(np.exp(1j*U)*np.exp(-np.exp(-1j*t)),axis=-1)/m
            print('length, negative sign tail',l,norm(h[:,freq<0]))
            assert norm(h[:,freq<0])<200./l**4
    for p in (16,100):
        R=p**1.5
        print('N, next scale, low tail fraction, quadratic fraction, high fraction',
            p,R,p**(-84+5+16)*R**16,p**(-32+8*32/84)*R**16,p**(16+5)/R**16)

def invert(Q):
    S=Q.conj().swapaxes(-1,-2).copy()
    S[...,0,1]*=-1.
    S[...,1,0]*=-1.
    return S

def nonlinear(rng,n,m,H):
    t=2*np.pi*np.arange(m)/m
    v=.04*rng.uniform(-1.,1.,(n,1))
    d=np.exp(1j*(t+.07*np.sin(t)+v*np.sin(2*t))/2)
    R=np.stack([np.stack([d,0*d],-1),np.stack([0*d,d.conj()],-1)],-2)
    F=R@exp_off(v*(np.exp(-2j*t)+.5*np.exp(4j*t)))
    B=np.zeros((n,1))
    Q=np.broadcast_to(np.eye(2,dtype=complex),F.shape).copy()
    for j in range(5):
        mat=invert(np.roll(Q,-1,axis=0))@F@exp_off(B)
        dmat=mat[...,::-1]@Q
        mat=mat@Q
        a=mat[:,:,0,0]/mat[:,:,1,1]
        f=mat[:,:,0,1]/mat[:,:,1,1]
        print('Newton, |r|, |B|, |Q-I|',j,norm(f),norm(B),norm(Q-np.eye(2)))
        if j==4:
            assert norm(f)<1.e-10 and norm(Q-np.eye(2))<.25 and norm(B)<.09
            break
        X=np.eye(n)[:,:,None]*(dmat[:,:,0,1]/mat[:,:,1,1])
        o,x=inverse(a,np.concatenate([f[None],X]),H)
        c=np.linalg.solve(o[1:].real.T,-o[0].real)
        y=-x[0]-np.tensordot(c,x[1:],axes=1)
        y0=project(y,[10,18,32,60][j])
        lin=a*y-np.roll(y,-1,axis=0)+f+np.tensordot(c,X,axes=1)
        print('  linear residual, smoothing tail, condition',norm(lin),norm(y0-y),np.linalg.cond(o[1:].real.T))
        B+=c[:,None]
        Q=Q@exp_off(y0)
        assert norm(lin)<1.e-10 and np.linalg.cond(o[1:].real.T)<1.6

if __name__=='__main__':
    rng=np.random.default_rng(2941407)
    tests(rng,11,384,83)
    nonlinear(rng,11,384,83)
