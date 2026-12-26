"""Small operator tests for the local phase transform and its use at opposite directions."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from numpy.linalg import norm
from scipy.linalg import block_diag
rng=np.random.default_rng(12857)
def tens(M):
    return np.kron(M,np.eye(3))
def transverse(P):
    A=np.eye(3)[None,:,:]-P[:,:,None]*P[:,None,:]/np.sum(P*P,axis=1)[:,None,None]
    return block_diag(*A)
def modulated(P,X,delta):
    q=.15*np.array([[1.,0.,0.],[1.,1.,0.],[2.,0.,1.],[2.,1.,-1.]])
    v=np.array([.13,.08j,.09,.03-.1j])
    z=np.exp(1j*X@q.T)*v
    V=2*z.real.sum(axis=1)
    Pq=P@q.T
    Q=(q*q).sum(axis=1)
    a=delta/(2*Pq+Q)
    b=delta/(-2*Pq+Q)
    h=z@a.T+z.conj()@b.T
    d=1j*np.einsum('xl,pl,li->xpi',z,a,q)-1j*np.einsum('xl,pl,li->xpi',z.conj(),b,q)
    F=np.exp(1j*X@P.T)/np.sqrt(len(X))
    T=F*np.exp(h)
    free=np.sum(P*P,axis=1)-1
    E=free[None,:]*T
    err=-(d*d).sum(axis=2)*T
    return V,F,T,E+delta*V[:,None]*T+err,free,err
def test(delta):
    m=28
    X=np.stack(np.meshgrid(*([2*np.pi*np.arange(m)/(m*.15)]*3),indexing='ij'),axis=-1).reshape(-1,3)
    P=.15*np.array(np.meshgrid([6,7],[-1,0,1],[-1,0,1])).reshape(3,-1).T
    V,F,T,H0,f,err=modulated(P,X,delta)
    D=norm(T.conj().T@T-np.eye(len(P)),2)
    R=norm(err,2)
    s=norm(T-F,2)
    assert R<delta**2 and D<2*delta and s<20*delta
    G=np.c_[F,T]
    print('delta %.5g Gram discrepancy/delta %.6g residual/delta^2 %.6g'%(delta,D/delta,R/delta**2))
    # Adjoint/compression error tested in frequency space via small FFT.
    xi=np.fft.fftfreq(m)*m*.15
    freq=np.stack(np.meshgrid(xi,xi,xi,indexing='ij'),axis=-1).reshape(-1,3)
    def trans(B):
        return np.fft.fftn(B.reshape(m,m,m,-1),axes=(0,1,2),norm='ortho').reshape(B.shape)
    TC=trans(T)
    HC=trans(H0)
    kine=(freq**2).sum(axis=1)-1
    assert norm(TC*kine[:,None]-HC)<1.e-6*delta
    print('  aliasing error in Laplacian/delta %.4g'% (norm(TC*kine[:,None]-HC)/delta))
    outside=abs(kine)>.4
    assert norm(TC[outside],2)<7*delta
    M=transverse(P)
    # Test the longitudinal discarded norm without forming a large matrix.
    psi=TC[:,:,None,None]*np.eye(3)
    psi=psi.transpose(0,2,1,3).reshape(len(X),3,-1)@M
    g=freq/np.maximum(norm(freq,axis=1),.00001)[:,None]
    lon=norm(np.sum(psi*g[:,:,None],axis=1),2)
    print('  off-shell/delta %.4g longitudinal/delta %.4g'%(norm(TC[outside],2)/delta,lon/delta))
    assert lon<4*delta
    # L2 operator norm of the weighted intertwining in a finite test.
    U=np.linalg.qr(G)[0]
    C=trans(U)
    A=C.conj().T@(kine[:,None]*C)-delta*U.conj().T@(V[:,None]*U)
    E,A0=np.linalg.eigh(A)
    t=delta**2
    w=np.sqrt(abs(f)+t)[:,None]*(T.conj().T@U@A0)/np.sqrt(abs(E)+t)
    print('  weighted norm %.6g'%norm(w,2))
    assert norm(w,2)<10
    for p in P[[1,8,14]]:
        _,_,B,_,_,_=modulated(-p[None,:],X,delta)
        S=T*B.conj()*np.sqrt(len(X))
        # Rebuild a local frequency chart
        # using only the slowly modulated amplitudes.
        amp=S*np.exp(-1j*X@(P+p).T)
        dY=trans(amp)
        cost=np.sqrt(sum(norm(dY*freq[:,j,None])**2 for j in range(3)))
        assert cost<5*delta
        # Actual shift q is p+p0 plus the local Fourier offset
        shifted=freq[:,None,:]+P[None,:,:]+p
        low=norm(np.where(norm(shifted,axis=-1)<.25,dY,0.))
        assert low<5*delta
        grad_error=norm((np.sum((shifted-p)**2,axis=-1)-1-f[None,:])*dY)
        assert grad_error<20*delta
    print('  shift test low norm/delta %.4g radial commutator/delta %.4g'%(low/delta,grad_error/delta))
    # scalar geometric one-sided angular average at different thicknesses
    for L in [delta,.1,.25]:
        c=np.linspace(-1,1,200001)
        for q0 in [.25,.5,1.9,2.,5.1]:
            for r0 in [.97,1.,1.1]:
                out=L**2/(abs(r0**2+q0**2-1+2*r0*q0*c)+L)**2
                assert 2*np.pi*np.trapezoid(out,c)<50*L

def sym():
    # Sample many azimuths near tangency, where individual square roots
    # would cause a loss. The averaged correction is a smooth function of q.
    n=14
    m=2
    d=.015
    X=np.stack(np.meshgrid(*([2*np.pi*np.arange(n)/(.025*n)]*3),indexing='ij'),axis=-1).reshape(-1,3)
    P=.025*np.array(np.meshgrid([77,78,79],np.arange(-m,m+1),np.arange(-m,m+1))).reshape(3,-1).T
    u=P/norm(P,axis=1)[:,None]
    z=np.sqrt(1.-.25*np.sum(P*P,axis=1))
    c=np.sqrt(1-z*z)
    e1=np.cross(u,np.array([0.,0.,1.]))
    e1=e1/norm(e1,axis=1)[:,None]
    e2=np.cross(u,e1)
    for j in [0,.8,1.6]:
        e=np.cos(j)*e1+np.sin(j)*e2
        p,p1=c[:,None]*u+z[:,None]*e,-c[:,None]*u+z[:,None]*e
        assert max(norm(p-p1-P,axis=1))<1.e-12
        b=modulated(p,X,d)[2]*modulated(p1,X,d)[2].conj()*np.sqrt(len(X))
        r=modulated(p1*(-1),X,d)[2]*modulated(-p,X,d)[2].conj()*np.sqrt(len(X))
        print('rot %.2g anti transform norm %.6g reflection diff %.4g'%(j,norm(b,2),norm(b-r)))
        assert norm(b,2)<2 and norm(b-r)<1.e-10
    # real-variable opposite-shell measure evaluated with an exact change of variables
    for a in [.0001,.01,.2]:
        c=np.linspace(2-a,2,50)
        V=8*np.pi**2*np.trapezoid(c,c)
        target=4*np.pi*2*np.pi*(1.-((2-a)**2/2-1))
        assert abs(V-target)<1.e-10
if __name__=='__main__':
    for d in [.01,.003,.0005]:
        test(d)
    sym()
    print('PASS')
