"""Finite version checks for Appendix O. All numerical."""
import numpy as np
from numpy.linalg import norm
from scipy.sparse import coo_matrix
from spin import bits, randmat

def symplectic(rng):
    print("complex dimension, defect of the symplectic complement, phase invariance, right-action identity")
    for n in (2,4,7):
        B=np.eye(n)+.17*randmat(rng,n,n)
        A=B@np.linalg.inv(B.conj())
        d=A.T@A.conj()
        eig,W=np.linalg.eigh(d)
        power=lambda z:(W*eig**z)@W.conj().T
        J=A@power(-.5).conj()
        assert norm(J@J.conj()-np.eye(n))<1.e-10
        assert norm(J.conj().T@J-np.eye(n))<1.e-10
        err=norm((B.conj().T@J@B.conj()).imag)
        assert err<1.e-10
        s=power(.43j)
        inv=norm((np.linalg.solve(B,s@B)).imag)
        assert inv<1.e-10
        # Standard form of a matrix algebra. The test X',Y' multiply on the right.
        p=np.diag(np.exp(.45*np.arange(n)))
        q=np.diag(1/np.diag(p))
        a,b=(randmat(rng,n,n) for _ in range(2))
        shift=lambda x:q@x@p
        lhs=((p@b).conj().T@a).conj().T
        rhs=p@shift(a.conj().T)@b
        v=norm(lhs-rhs)
        assert v<1.e-10
        print(n,"%.4e %.4e %.4e"%(err,inv,v))

def energy():
    # Kernel of homogeneous H^{1/2} on quadrature points.
    print("grid, physical integral, Fourier norm, distortion under compression")
    f=lambda x:np.cos(2*np.pi*x)+.7*np.sin(6*np.pi*x-.3)+.13*np.cos(14*np.pi*x)
    fp=lambda x: -np.sin(2*np.pi*x)+2.1*np.cos(6*np.pi*x-.3)-.91*np.sin(14*np.pi*x)
    m=561
    x=np.arange(m)/m
    a=2*np.sin(np.pi*(x[:,None]-x))
    np.fill_diagonal(a,1.)
    def norm2(xy,dx):
        z=f(xy)
        t=((z[:,None]-z)/a)**2
        np.fill_diagonal(t,(fp(xy)*dx)**2)
        return t.mean()
    b=norm2(x,1.)
    h2=(1+3*.7**2+7*.13**2)/2
    assert abs(b-h2)<1.e-12
    d=.3
    c=norm2(x+d*np.sin(2*np.pi*x)/(2*np.pi),1+d*np.cos(2*np.pi*x))
    assert b*((1-d)/(1+d))**2<c<b*((1+d)/(1-d))**2
    print(m,"%.9f %.9f %.9f"%(b,h2,c))

def car(n=6):
    # Sea filled on -n,...,-1. Columns indexed by occupation bits.
    x=bits(2*n)
    ind=np.arange(len(x))
    creations=[]
    for j in range(2*n):
        src=ind[x[:,j]==0]
        dst=src+(1<<(2*n-1-j))
        v=(-1.)**np.sum(x[src,:j],axis=1)
        creations.append(coo_matrix((v,(dst,src)),shape=(len(x),len(x))).tocsr())
    vac=((1<<n)-1)<<n
    def current(k):
        a=sum(creations[j+k]@creations[j].T for j in range(max(0,-k),min(2*n,2*n-k)))
        if k==0:
            a.setdiag(a.diagonal()-n)
        return a
    Q=current(0).diagonal()
    E=(x-x[vac])@(np.arange(2*n)+.5-n)
    low=ind[E<=2]
    J={k:current(k) for k in range(-3,4)}
    assert min(E-Q*Q/2)==0
    for k in J:
        for l in J:
            a=(J[k]@J[l]-J[l]@J[k])[:,low].toarray()
            if k==-l:
                a[low,np.arange(len(low))]+=k
            assert norm(a)<1.e-13
        for j in range(3,2*n-3):
            assert norm((J[k]@creations[j]-creations[j]@J[k]-creations[j+k]).data)<1.e-13
    def partitions(m,h):
        if m==0:
            yield ()
        for j in range(min(m,h),0,-1):
            for l in partitions(m-j,j):
                yield (j,)+l
    print("charge, excess energy, occupation dimension, Gram defect")
    for q in range(-1,2):
        vacq=((1<<(n+q))-1)<<(n-q)
        for e in range(4):
            idx=ind[(E==e+q*q/2)&(Q==q)]
            vs=[]
            for part in partitions(e,e):
                a=np.zeros(len(E));a[vacq]=1.
                for j in part:a=J[j]@a
                assert abs(norm(a)-norm(a[idx]))<1.e-13
                vs.append(a[idx]/norm(a))
            mat=np.array(vs)
            defect=norm(mat@mat.T-np.eye(len(idx)))
            assert len(vs)==len(idx) and defect<1.e-13
            print(q,e,len(idx),"%.1e"%defect)

def local():
    # Compression to smooth functions by M_chi P_r M_f and its adjoint.
    m=2048
    x=np.arange(m)/m-.5
    bump=lambda t:np.exp(1-1/np.maximum(1-t**2,1.e-15))
    f=bump(x/.23)
    y=(abs(x)-.23)/.225
    t0=np.exp(-1/np.maximum(1-y,1.e-15))
    t1=np.exp(-1/np.maximum(y,1.e-15))
    c=t0/(t0+t1)
    assert norm(f*c-f)<1.e-13
    n=224
    freq=np.arange(-n,n)
    mat=lambda f:(np.fft.fft(f)/len(f))[(freq[:,None]-freq)%m]
    F=mat(f);C=mat(c)
    win=freq**2<16
    print("frequency cutoff, vacuum error, low-mode error, exponential error")
    B0=np.eye(2*n)[:,win]
    from scipy.sparse.linalg import expm_multiply
    target=mat(np.exp(1j*f))[:,win]
    for r in [2,8,24,48,96]:
        A=C[:,abs(freq)<=r]@F[abs(freq)<=r,:]
        A=(A+A.conj().T)/2
        vac=norm((A-F)[n:,:n])
        low=norm((A-F)[:,win])
        err=norm(expm_multiply(1j*A,B0)-target)
        assert norm(A,2)<1.0001
        print(r,"%.4e %.4e %.4e"%(vac,low,err))
    assert max(vac,low,err)<.001

if __name__=="__main__":
    symplectic(np.random.default_rng(34721))
    energy()
    car()
    local()
    print("PASS")

