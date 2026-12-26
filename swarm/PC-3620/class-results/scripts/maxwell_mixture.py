"""Small electrostatic cell and Bloch tests for realizing near-isotropic tensors by scalars."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from numpy.linalg import norm
rng=np.random.default_rng(2388)
U=np.eye(3,dtype=int)
v=[U[i] for i in range(3)]+[U[i]+s*U[j] for s in (1,-1) for i in range(3) for j in range(i+1,3)]
P=np.array([np.outer(w,w)/(w@w) for w in v])
assert norm(P.sum(axis=0)-3*np.eye(3))==0.
def inv(V):
    H=2*V[np.triu_indices(3,1)]
    return np.r_[np.diag(V)-.5*np.einsum('j,ji->i',H,abs(np.array(v[3:6]))),H]
def problem(n):
    p=np.fft.fftfreq(n)*n
    modes=np.stack(np.meshgrid(p,p,p,indexing='ij'),axis=-1)
    waves=np.cos(2*np.pi/n*np.einsum('xyzi,li->xyzl',modes,v))
    def solve(b,alpha,k=np.zeros(3),pert=False):
        phi=(waves@b)[...,None,None]
        S=modes+k
        if pert:
            S[0,0,0]=k/norm(k)
        else:S[0,0,0]=0.
        val=np.sum(S*S,axis=-1)
        val[val==0]=1.
        A=S[...,None]*S[...,None,:]/val[...,None,None]
        def project(x):
            return np.real_if_close(np.fft.ifftn(A@np.fft.fftn(x,axes=(0,1,2)),axes=(0,1,2)))
        E=np.eye(3)
        for i in range(26):
            E=np.eye(3)-project(phi*E)/alpha
        B=np.mean(phi*E,axis=(0,1,2))
        return E,alpha*np.eye(3)+B,norm((E-np.eye(3)+project(phi*E)/alpha).ravel())/n**1.5
    return solve
def test(tau):
    solve=problem(9)
    A=(1+np.sqrt(1+6*tau*tau))*.5
    E=rng.standard_normal((3,3))
    E+=E.T
    T=np.eye(3)+.01*tau*tau*E/norm(E,2)
    s=np.zeros(6)
    for i in range(15):
        b=tau*np.sqrt(1+np.r_[s,np.zeros(3)])
        F,H,res=solve(b,A)
        err=norm(H-T,2)/tau**2
        if i<1:print('initial scaled error',err)
        assert max(abs(s))<.5 and res<1.e-10
        assert abs(b).sum()<=12*tau
        if err<1.e-9:break
        s+=2*A/tau**2*inv(H-T)
    print('tau',tau,'iterations',i,'scaled error %.4g symmetry %.4g'%(err,norm(H-H.T)))
    assert err<2.e-8
    # retain the zero-mode longitudinal projection when eliminating fast oscillations
    d=np.array([.34,.53,.78])
    d=d/norm(d)
    P=np.outer(d,d)
    Us=np.eye(3)-P
    target=(T-A*np.eye(3))@np.linalg.solve(np.eye(3)+P@(T/A-np.eye(3)),Us)
    for N in (3,8,24,100,400):
        E,W,res=solve(b,A,d/N,True)
        err=norm((W-A*np.eye(3))@Us-target,2)/tau**2
        print('  N %3d compressed error/tau^2 %.6g'%(N,err))
        assert err<10/N
if __name__=='__main__':
    for _ in range(500):
        A=rng.normal(size=(3,3))
        A+=A.T
        q=inv(A)
        assert max(abs(q))<=6*norm(A,2)
        assert norm(np.einsum('i,ijk->jk',q,P[:6])-A)<1.e-12
    for tau in (.01,.003):
        test(tau)
    # full-space Schur identity at finite dimension
    n=25
    A=rng.normal(size=(3*n,3*n))
    A+=A.T
    B=.05*A/norm(A,2)
    P=np.diag(np.arange(3*n)%3==0)
    U=np.eye(3*n)-P
    V=np.linalg.inv(np.eye(3*n)+P@B)
    D=U@B@V@U
    assert norm(D-D.T)<1.e-12 and norm(U@V@U-U)<1.e-12
    assert norm(P@(np.eye(3*n)+B)@V@U)<1.e-12
    print('PASS')
