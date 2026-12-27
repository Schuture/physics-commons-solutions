"""Two-polarization tests. Real coordinates ordered U1,U2,V1,V2, z=U-iV."""
import numpy as np
from scipy.linalg import expm,sqrtm
rng=np.random.default_rng(7202941)
eye=np.eye(2);zero=eye*0.
J=np.block([[zero,eye],[-eye,zero]])
C=np.block([[eye,eye],[1j*eye,-1j*eye]])
def us():
    u=np.linalg.qr(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)))[0]
    return u
def channels():
    out=np.zeros(6)
    for j in range(400):
        r=rng.normal(size=(4,4))
        X=J@(r+r.T)*.25
        T=expm(X)
        a,b=(C.conj().T@T@C/2)[:2,:2],(C.conj().T@T@C/2)[:2,2:]
        t=a-b@np.linalg.solve(a.conj(),b.conj())
        s=np.linalg.svd(T,compute_uv=False)
        z=us()
        U=np.vstack((z.real,-z.imag))
        v=T@U
        Jp=J+.02*(r-r.T)
        R=sqrtm(-J@Jp)
        errors=[np.linalg.norm(T.T@J@T-J),np.linalg.norm(a.conj().T@t-eye),
                abs(np.linalg.norm(t,2)-2/(s[1]+1/s[1])),
                abs(np.sqrt(np.linalg.det(v.T@v))-abs(np.linalg.det(v[:2]-1j*v[2:]))),
                max(0.,abs(np.linalg.det(v[:2]-1j*v[2:]))/s[0]-s[1]),
                np.linalg.norm(R.T@J@R-Jp)]
        out=np.maximum(out,errors)
    print('maximum flux, transmission, singular value, area, bound, skew errors',out)
    assert max(out)<2.e-10

def pair(correlated):
    q=us()
    z=us()[:,0]
    if correlated==2:z=np.array([1.,1j])/np.sqrt(2.)
    d=rng.normal(size=(2,5))*.25
    g=rng.normal(size=(2,5))*.32
    if correlated:g[1]=g[0]
    H=rng.normal(size=(4,4));H=J@(H.T+H)*.3
    S=g@g.T/5
    r=abs(z)**2
    f=S[0,1]*np.real(z[0]**2*np.conj(z[1])**2)
    drift=.5*(S[0,0]*r[1]**2+S[1,1]*r[0]**2)+f
    low=.5*(np.sqrt(S[0,0])*r[1]-np.sqrt(S[1,1])*r[0])**2
    drift_r=2*(np.trace(S)*np.prod(r)**2-2*np.prod(r)*f)
    assert drift>=low-1.e-14
    def comp(k):
        logs=[]
        for dj,gj in zip(d.T,g.T):
            X=np.block([[zero,np.diag(dj-gj)],[-np.diag(dj+gj),zero]])
            M=expm(k*X+k*k*H)
            for t in np.exp(1j*2*np.pi*np.arange(13)/13):
                p=z*t;Q=q*t
                y=M@np.r_[p.real,-p.imag]
                V=M@np.vstack((Q.real,-Q.imag))
                w=y[:2]-1j*y[2:]
                A=abs(np.linalg.det(V[:2]-1j*V[2:]))
                logs.append([np.log(A),np.log(np.linalg.norm(y)),
                             (abs(w[0])**2/np.linalg.norm(y)**2-r[0])**2])
        return np.mean(logs,axis=0)/k**2
    h=.00035
    r0=.5*(comp(h)+comp(-h))
    target=np.array([.5*np.trace(S),.5*np.trace(S)-drift,drift_r])
    print('type',correlated,'gap + weight diffusion',drift,drift_r,'max discrepancy',max(abs(r0-target)))
    assert max(abs(r0-target))<3.e-6
    if correlated==2: assert abs(drift)<1.e-12 and drift_r>1.e-3
def lower():
    # Compare the zero set of D to the conditional diffusion estimate.
    r=np.linspace(0.,1.,1001);q=1-r
    Dmin=[]
    for _ in range(100):
        t,u=rng.uniform(.25,1.,2)
        c=rng.uniform(-1,1)
        for x in [-1.,1.,c]:
            D=.5*(t**2*q*q+u**2*r*r)+t*u*x*r*q
            V=2*(r*q)**2*(t**2+u**2-2*t*u*x)
            Dmin.append(np.min(D+V))
    print('sample minimum of sum of gap and diffusion',min(Dmin))
    assert min(Dmin)>.001
if __name__=='__main__':
    channels()
    for _ in range(3):
        for j in range(3):pair(j)
    lower()
    print('two-channel checks passed')
