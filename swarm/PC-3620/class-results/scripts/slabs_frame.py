"""Axial and planar harmonics. Test the transverse frame, one conjugation
and the replacement of the axial parameter by a spectral function."""
import os
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[var]='1'
import numpy as np
from scipy.linalg import block_diag,eigh,expm
from numpy.linalg import norm
def op(A):return norm(A,2)
def frame(u,z):
    r=np.linalg.norm(u)
    f=np.array([*u,0.])/r
    return np.column_stack([[-f[1],f[0],0.],(f*z-[0.,0.,r])/np.hypot(r,z)])
def main(delta,gap):
    rng=np.random.default_rng(6216)
    u=np.array([[.51,.26],[.56,.39],[.62,.2],[-.55,.45],[-.62,-.4],[.61,-.23]])
    z=np.array([.415,.539,.539+gap,.79,-.412,-.625,-.732])
    n=len(z);m=len(u)
    # bounded self-adjoint matrices also test the uniform multiplier estimates
    def rnd(n):
        f=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        return (f+f.conj().T)/op(f+f.conj().T)
    U,V=rnd(m),rnd(n)
    K=np.diag(np.repeat((np.sum(u*u,axis=1)[:,None]+z*z-1).ravel(),2))
    F=block_diag(*(frame(v,s) for v in u for s in z))
    big=lambda B:F.T@np.kron(B,np.eye(3))@F
    W=big(np.kron(np.eye(m),V))
    A=big(np.kron(U,np.eye(n)))
    Hp=K-delta*(W+A)
    scalar=np.kron(np.kron(np.eye(m),V),np.eye(2))
    take=np.sign(z)
    same=np.tile((take[:,None]==take).repeat(2,0).repeat(2,1),(m,m))
    C=(W-scalar)*same
    J=np.zeros_like(C)
    for j,v in enumerate(u):
        R=norm(v)
        a,b=z[:,None],z[None,:]
        den=np.hypot(a,R)*np.hypot(b,R)
        d=-R*R*(a-b)/(den*(den+R*R+a*b)*np.where(a*b>0,a+b,1.))
        # [J,K]=C from label z' to z
        y=slice(2*j*n+1,2*(j+1)*n,2)
        J[y,y]=-np.where(a*b>0,d,0.)*V
    assert op(J+J.conj().T)<1.e-11
    assert op(J@K-K@J-C)<1.e-11
    N=expm(delta*J)
    Hrot=N@Hp@N.conj().T
    err=op(Hrot-(Hp+delta*C))
    Z=np.diag(z*z)-delta*V*(take[:,None]==take)
    # ordered axial spectral functions on the two signs
    W0=np.zeros_like(Z)
    roots=np.zeros(len(z))
    for sign in [-1,1]:
        b=take==sign
        e,B=eigh(Z[np.ix_(b,b)])
        roots[b]=sign*np.sqrt(e)
        W0[np.ix_(b,b)]=B
    FF=block_diag(*(frame(v,s) for v in u for s in roots))
    L=np.kron(np.eye(m),W0)
    AF=np.kron(L,np.eye(2))@FF.T@np.kron(np.kron(U,np.eye(n)),np.eye(3))@FF@np.kron(L,np.eye(2)).conj().T
    d1=op(AF-A)
    box=K-delta*(np.where(same,scalar,W)+AF)
    errfull=op(Hrot-box)
    print('delta %.4g gap %.3g generator %.5g conjugation/delta^2 %.5g frame/delta %.5g total/delta^2 %.5g'%(delta,gap,op(J),err/delta**2,d1/delta,errfull/delta**2))
    assert op(J)<10 and err<50*delta**2 and d1<60*delta and errfull<100*delta**2
    # same-sign spectral functions preserve the axial label in the eigenbasis
    L=np.kron(L,np.eye(2))
    G=L.conj().T@AF@L
    zz=np.tile(np.arange(n),m).repeat(2)
    assert norm(G*(zz[:,None]!=zz))<1.e-10
if __name__=='__main__':
    for d in [.02,1.e-4,1.e-6]:
        for g in [.12,1.e-7,1.e-13]:main(d,g)
    print('PASS')
