"""Discrete checks on the uniform Maxwell comparison and transfer of block tests."""
import numpy as np
from scipy.linalg import norm
from scipy.fft import fftn,ifftn
from math import sqrt
rng=np.random.default_rng(260336)
def interfaces():
    # Periodic jumps tested on a lattice, no derivative assumed for the fields.
    n=48;m=3;h=n//m
    samples=[]
    for t in (0.,.5,1,1.3,1.5,2,3,4,5,7,9):
        p=np.meshgrid(*([np.fft.fftfreq(n)*n]*3),indexing='ij')
        f=ifftn(fftn(rng.normal(size=(n,n,n)))/(1+sum(x*x for x in p))**(t/2)).real
        d=norm(f)
        def Y(f):
            return norm(f)+max(norm(f-np.roll(f,i,a))*(h/i)**.25 for a in range(3) for i in range(1,h+1))
        y=Y(f)
        c=rng.uniform(-1,1,size=(m,m,m)).repeat(h,0).repeat(h,1).repeat(h,2)
        costs=[]
        for l in (1,2,3,4,6,7,8):
            for a in range(3):
                x=np.moveaxis(f,a,0)
                A=(np.arange(n)%h<l)
                B=(np.arange(n)%h<2*l)
                diff=norm(x-np.roll(x,-l,axis=0))
                costs.append(norm(x[A])/(y*(l/h)**.25))
                assert norm(x[A])<=norm(x[B])/sqrt(2)+diff
        samples.append((max(costs),Y(c*f)/y,d/y))
    a=np.array(samples)
    print('max strip ratio, voxel multiplier norm ratio, L2/Y ratio',a.max(0))
    assert a[:,0].max()<6 and a[:,1].max()<64
def maxwell():
    # Gradient minimizer, dual curl minimizer, and Maxwell flux approximation
    # in a small forward/backward difference problem.
    n,b=18,6
    shape=(n,n,n)
    k=np.stack(np.meshgrid(*([np.fft.fftfreq(n)]*3),indexing='ij'),axis=-1)
    p=n*(np.exp(2j*np.pi*k)-1)
    axes=(0,1,2)
    fft=lambda f:fftn(f,axes=axes,norm='ortho')
    inv=lambda f:ifftn(f,axes=axes,norm='ortho').real
    dots=lambda a,b:(a*b).sum(-1,keepdims=True)
    pp=dots(p,p.conj()).real
    pp[0,0,0]=1.
    def G(f):
        return inv(p*dots(p.conj(),fft(f))/pp)
    def solution(e,E):
        a=E
        for _ in range(35):
            a=E-G((e-1)*a)
        assert norm(G(e*a))<1e-10*norm(E)
        return a
    cells=np.s_[1:-1,1:-1,1:-1]
    active=np.ravel_multi_index(np.indices((b,b,b)).reshape(3,-1),(b,b,b)).reshape(b,b,b)[cells].ravel()
    # Compactly supported discrete gradients and solenoidal curls for block tests.
    slots=np.eye(b**3)[active].reshape((-1,b,b,b))
    G0=np.stack([np.roll(slots,-1,j)-slots for j in range(1,4)],axis=-1)
    Qg=np.linalg.qr(G0.reshape(len(slots),-1).T)[0]
    C0=np.stack([np.roll(slots,1,j)-slots for j in range(1,4)],axis=-1)
    C0=np.stack([np.cross(C0,e) for e in np.eye(3)],axis=0)
    Qc,s,_=np.linalg.svd(C0.reshape(3*len(slots),-1).T,full_matrices=False)
    Qc=Qc[:,s>1e-9]
    assert norm(Qg.T@Qc)<1e-12
    def trial(e,Q):
        E=np.tile(np.eye(3),(b**3,1))
        d=e.ravel().repeat(3)[:,None]
        U=E-Q@np.linalg.solve(Q.T@(d*Q),Q.T@(d*E))
        return U.T@(d*U)/b**3,U-E
    q=rng.normal(size=shape+(3,))
    q-=G(q)
    q=inv(fft(q)*(pp[...,0,None]<100))
    m=n//b
    e0=(1.02+.04*rng.random((m,m,m,1))).repeat(b,0).repeat(b,1).repeat(b,2)
    a=solution(e0,q)
    e=e0+.04*rng.uniform(-.5,.5,size=e0.shape)
    g=np.zeros_like(a);s0=np.zeros_like(a);avg=np.zeros_like(a);eta=0
    for h in np.ndindex(m,m,m):
        J=tuple(slice(b*j,b*(j+1)) for j in h)
        E=e[J];c=e0[J].mean()
        Am,m1=trial(E,Qg)
        Bm,m2=trial(1/E,Qc)
        eta=max(eta,np.linalg.eigvalsh(Am).max()-c,np.linalg.eigvalsh(Bm).max()-1/c)
        pq=a[J].mean(axis=axes)
        avg[J]=pq
        g[J]=(m1@pq).reshape((b,b,b,3));s0[J]=(m2@(c*pq)).reshape((b,b,b,3))
        z=np.sqrt(E)*(pq+g[J])-(c*pq+s0[J])/np.sqrt(E)
        r=pq@(Am+c*c*Bm-2*c*np.eye(3))@pq
        assert abs(norm(z)**2/b**3-r)<1e-10*norm(pq)**2
        assert norm(z)**2/b**3<=(5*eta+1e-12)*norm(pq)**2
    assert norm(G(g)-g)<1e-11*norm(q) and norm(G(s0))<1e-11*norm(q)
    assert norm(s0.mean(axis=axes))<1e-12
    s=fft(s0)
    W=np.cross(p,s)/pp
    assert norm(-np.cross(p.conj(),W)-s)<1e-11*norm(q)
    assert norm(W)<=b/n*norm(s0)
    true=solution(e,q)
    pred=a+g
    d=e0*a+s0
    err=norm(e*pred-d)
    costs=(norm(true-pred)/err,err/(4*np.sqrt(eta)*norm(avg)+4*norm(a-avg)),norm(W)/(b/n*norm(s)))
    assert costs[0]<1 and costs[1]<1
    print('electric corrector ratio, flux ratio, curl potential ratio',*costs)
def change():
    errs=[]
    for _ in range(1000):
        A=rng.normal(size=(3,3))
        tau=10**rng.uniform(-12,-3)
        A*=tau/norm(A)
        J=np.eye(3)+A
        d=np.linalg.det(J)
        W=J@J.T/d
        p=rng.normal(size=3)
        v=rng.normal(size=3)
        errs.append((norm(W-np.eye(3),2)/tau,
            norm(np.linalg.solve(J.T,v)-v)/norm(v)/tau,
            norm(J@v/d-v)/norm(v)/tau))
    Z=np.array(errs)
    print('coordinate transport bounds',Z.max(axis=0))
    assert (Z<8).all()
def scales():
    for b in [2**100,2**140,2**300]:
        assert 6*10**5*b**18*b**12*2<b**36-2 and 4*240**2*b**12<b**32
        assert 10**9*b**(-3.)<1
    assert 27*18*9*4*8<1e7
    assert 1+6*sum(2**(-j/4) for j in range(2000))<64
    print('block, variance, and strip constants passed')
if __name__=='__main__':
    interfaces();maxwell();change();scales()
