"""FFT tests for the transverse grating transform, scalar kernel bounds and constants."""
import os
for name in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
from scipy.special import betainc
from scipy.integrate import quad
from itertools import product
from grating_test import V,d,phases,op

def frames(p):
    p=p/np.linalg.norm(p,axis=-1)[...,None]
    u=np.cross(p,np.array([1.,0.,0.]))
    u/=np.linalg.norm(u,axis=-1)[...,None]
    return np.stack((u,np.cross(p,u)),axis=-1)

def test(b,delta,N):
    X=np.array(list(product(np.arange(N)*2*np.pi/N,repeat=3)))
    v=np.array([1.,2.,3.])/np.sqrt(14)
    sel=np.array([[0,0,0],[1,0,0],[1,1,0],[-1,0,1]])
    p=v+b*sel
    R=frames(p)
    c=np.exp(1j*np.arange(len(V)))/len(V)*.45
    f=phases(X,p,b,c,delta)
    P=np.exp(1j*X@sel.T+f)/np.sqrt(len(X))
    U=2*((np.exp(1j*X@V.T))@c).real
    k=b*N*np.fft.fftfreq(N)
    xi=v+np.stack(np.meshgrid(k,k,k,indexing='ij'),axis=-1)
    xi=xi.reshape(-1,3)
    Rout=frames(xi)
    def fft(A,inv=False):
        h=A.reshape((N,)*3+A.shape[1:])
        return (np.fft.ifftn if inv else np.fft.fftn)(h,axes=(0,1,2),norm='ortho').reshape(A.shape)
    def compress(M):return np.einsum('xab,xac->xbc',Rout,M)
    def embed(M):return np.einsum('xab,xbc->xac',Rout,M)
    def columns(M):return M.reshape(-1,M.shape[-1])
    Y=(P[:,None,:,None]*R.transpose(1,0,2)[None,:,:,:]).reshape(len(X),3,-1)
    Yhat=fft(Y)
    T=compress(Yhat)          # R* T R
    G=columns(T).conj().T@columns(T)
    leakage=op(columns( Yhat-embed(T) ))
    kinetic=(((xi**2).sum(axis=1)-1)[:,None,None]-np.repeat((p**2).sum(axis=1)-1,2))*T
    res=kinetic-delta*compress(fft(U[:,None,None]*fft(embed(T),True)))
    raw=op(columns(res))
    defex=op(G-np.eye(len(G)))
    print('    b %.4g delta %.5g leakage/delta %.5g norm defect/delta %.5g compressed ||res||/delta^2 %.5g'%(b,delta,leakage/delta,defex/delta,raw/delta**2))
    assert leakage<2*delta and defex<2*delta and raw<3*delta**2
    # Cutoff in momentum difference. Discarding high differences can be
    # estimated directly by the D commutator.
    dist=np.linalg.norm(xi[:,None,:]-p[None,:,:],axis=-1)
    Pe=fft(P)
    rad=b*3
    high=1-betainc(13,13,np.clip((rad-dist)/(rad/2),0,1))
    split=op(Pe*high)
    hsden=np.linalg.norm(Pe*dist)
    assert split<=2*hsden/rad+1.e-12
    print('        mask error %.5g HS commutator bound %.5g'%(split,2*hsden/rad))
def kernel():
    # TT* kernel in one coordinate on a smooth test symbol with a large primitive.
    # A tensor product of such bumps is an example in dimension three.
    delta=1.e-3
    mx=0.
    for dist in [.01,.5,1.,4.,8.,16.,32.,64.,128.]:
        for r in [.2,.8,1.]:
            eta=dist*r
            def amp(x):
                phase=delta*eta*(.5*x+x**3/10)
                return np.expm1(1j*phase)*(1-x*x)**12
            def val(x):return (np.exp(1j*x*dist)*amp(x)).real
            z=abs(quad(val,-1,1,epsabs=1.e-14,limit=200)[0])
            mx=max(mx,z*(1+dist)**5/delta)
    assert mx<1.e10
    print('    largest (1+distance)^5 |kernel difference|/delta',mx)
def geometry():
    rng=np.random.default_rng(106)
    h=1/(100*(1+len(V)))
    count=0
    for a in [.03,.02,h]:
        n=rng.normal(size=(5000,3));n/=np.linalg.norm(n,axis=1)[:,None]
        p=n[np.linalg.norm(np.cross(n,d[4]),axis=1)>=4*a]
        pp=p-2*(p@d[4])[:,None]*d[4]
        idx=(abs(p@d[4])>4*a)
        p=p[idx];pp=pp[idx]
        err=rng.normal(size=p.shape)
        pp=pp+err/np.linalg.norm(err,axis=1)[:,None]*a**4/10
        assert min(np.linalg.norm(p+pp,axis=1))>5*a
        assert max(np.linalg.norm(p-pp,axis=1))<2-5*a*a
        count+=len(p)
        s=np.linspace(a/4,2-3*a*a,1000)
        for r in [-1.,1.]:
            for w in [-1.,1.]:
                x=1+2*r*a**4;y=1+2*w*a**4
                c=(y-x-s*s)/(2*s)
                assert min(x-c**2)>a*a
    print('    non-tangent grating incidence pairs',count)
if __name__=='__main__':
    test(.007,.004,24)
    test(.002,.004,26)
    test(.0005,.003,38)
    kernel()
    geometry()
    print('PASS')
