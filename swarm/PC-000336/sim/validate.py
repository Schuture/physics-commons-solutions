"""Tests independent of the Bloch reduction and the spectral averaging derivation.
All the diagnostics here are numerical. The assembled curls are local stencils.
"""
import numpy as np
import scipy.linalg as la
from maxwell import *

# Real-space E edge to H face derivative. Twist only at the seam.
def shift(a,j,t,step):
    v=np.roll(a,-step,axis=j)
    b=[slice(None)]*3
    b[j]=-1 if step>0 else 0
    v[tuple(b)]*=np.exp(step*2j*pi*t[j])
    return v
def der(a,j,t,step=1):
    v=step*(shift(a,j,t,step)-a)
    def lap(q):return 2*q-shift(q,j,t,1)-shift(q,j,t,-1)
    z=lap(v)
    return v+z/24+(3/640)*lap(z)
def curl(a,N,t,step=1):
    return (N/(2*pi))*np.stack([der(a[...,(j+2)%3],(j+1)%3,t,step)-
            der(a[...,(j+1)%3],(j+2)%3,t,step) for j in range(3)],axis=-1)
def div(a,N,t):
    return (N/(2*pi))*sum(der(a[...,j],j,t,-1) for j in range(3))
def longitudinal(a,N,t):
    M=a.shape[0]
    ph=sum(v*j for v,j in zip(t,np.indices((M,)*3)))/M
    A=np.fft.fftn(a*np.exp(-2j*pi*ph)[...,None],axes=(0,1,2))
    m=np.moveaxis(np.indices((M,)*3),0,-1)
    d=np.exp(2j*pi*(m+t)/M)-1
    d=d*(1+abs(d)**2/24+(3/640)*abs(d)**4)
    t2=abs((d.conj()*A).sum(axis=-1))**2/np.maximum((abs(d)**2).sum(axis=-1),1e-30)
    return t2.sum()/(abs(A)**2).sum()

def field(host,P,f,th,pos,v,u):
    # Recover all E values from the vector of sources on the inclusions.
    N=host.N;cells=np.array(list(np.ndindex((P,)*3)))
    E=np.zeros((len(cells),N**3,3),complex)
    eps=np.broadcast_to(host.e,E.shape).copy()
    for j,r in enumerate(pos):
        eps[np.ravel_multi_index(r,(P,)*3)].ravel()[host.sel]+=u[j]*host.b
    for l in cells:
        k=(l+th)/P
        c=np.exp(-2j*pi*(pos@l)/P)@v.reshape(len(pos),host.B)
        c*=np.sqrt(host.b)*np.exp(-2j*pi*(host.r@k))
        x=np.zeros_like(host.e,dtype=complex)
        for sector,m in enumerate(host.ms):
            A=host.matrix(k,sector,f)
            b=host.U[sector][:,host.maps[0][1]]@c
            w=la.solve(A,b,assume_a='her',check_finite=False).reshape(-1,3)
            for j in range(3):
                V=np.exp(2j*pi*(host.grid[:,j]@(m+k).T))/N**1.5
                x[:,j]+=V@w[:,j]
        E+=np.exp(2j*pi*(cells@k))[:,None,None]*x*f**2/P**3
    def cube(v):
        return v.reshape(P,P,P,N,N,N,3).transpose(0,3,1,4,2,5,6).reshape((P*N,)*3+(3,))
    return cube(E),cube(eps)

def testfield(N=6,P=3,f=F0,th=(.25,.25,.25),direct=False,registration=0.):
    H=Host(N,registration=registration);th=np.array(th);kern=Kernel(H,P,th,f)
    pos=np.array([[0,0,0],[1%P,1%P,0],[1%P,0,1%P]])[:3 if P>1 else 1]
    rest=np.array([2.,3.])[:len(pos)-1]
    K=kern.sub(0,pos)
    b=H.B
    if len(rest):
        X=la.solve(np.diag(np.repeat(1/rest,b))-K[b:,b:],K[b:,:b])
        T=K[:b,:b]+K[:b,b:]@X
    else:T=K
    e,V=la.eigh(T)
    eta=e[-1];v=V[:,-1]
    if len(rest):v=np.r_[v,X@v]
    v/=la.norm(v)
    u=np.r_[1/eta,rest]
    assert 0<u[0]<=8
    E,eps=field(H,P,f,th,pos,v,u)
    Q=curl(E,N,th);Y=curl(Q,N,th,-1)-f**2*eps*E
    D=eps*E
    norms=np.array([la.norm(Y)/(f**2*la.norm(D)), la.norm(div(D,N,th))/(f*la.norm(D))])
    print('field N,P,twist,tag amplitude',N,P,th,round(u[0],8),
          'maxwell/div residuals',norms,'longitudinal E mass fraction',longitudinal(E,N,th),flush=True)
    assert max(norms)<1e-9
    base=np.vdot(E,D).real
    slopes=np.array([np.vdot(v,kern.sub(s,pos)@v).real for s in range(1,5)])
    actual=[]
    for j in range(3):
        q=np.eye(3)[j]*1e-6
        qp=curl(E,N,th+q);qm=curl(E,N,th-q)
        actual.append(np.vdot(Q,(qp-qm)/2e-6).real/(f*base))
    print('velocities',-slopes[1:]/slopes[0],'HF seam',np.array(actual),
          'abs max diff',np.max(abs(actual+slopes[1:]/slopes[0])))
    assert np.max(abs(actual+slopes[1:]/slopes[0]))<1e-8
    if direct:
        # Assemble from independent local real-space stencils. Tiny cell only.
        n=E.size
        C=np.empty((n,n),complex)
        for i in range(n):
            a=np.zeros_like(E);a.ravel()[i]=1
            C[:,i]=curl(a,N,th).ravel()
        U=C/np.sqrt(eps.ravel())[None,:]
        levels=np.sqrt(la.eigvalsh(U.T.conj()@U,subset_by_value=(.4**2,.8**2)))
        err=min(abs(levels-f))
        print('direct Hermitian solve, closest level',levels[np.argmin(abs(levels-f))],'abs error',err)
        assert err<1e-10

def testkernels():
    H=Host(6);q=np.array([.32,.053,.14]);Z=H.local(q)
    for j in range(4):
        t=1e-6
        v=np.eye(4)[j]*t
        E=(H.local(q+v[1:],F0+v[0],False)-H.local(q-v[1:],F0-v[0],False))/(2*t)
        d=abs(E-Z[j+1]).max()
        print('kernel partial',j,'max diff',d)
        assert d<1e-8
    k=Kernel(H,3);k2=Kernel(H,3,sym=False)
    d=np.max(abs(k.a-k2.a),axis=(1,2))
    print('permutation reduction max diff',d)
    assert max(d)<1e-12
    for p in range(1,15,3):
        labels=np.array(list(np.ndindex((3,3,3))))[:p]
        result=k.roots(labels,np.random.default_rng(100+p).uniform(.1,8,p-1),True)
        print('Schur complement checked with n active, n roots',p,len(result))

if __name__=='__main__':
    testkernels()
    testfield(6,1,th=[.35,.17,.28],direct=True)
    testfield(6,2,th=[.125,.35,.15])
    testfield(6,3)
    testfield(8,2,th=[.27,.17,.23])
