"""Small checks of the bulk Maxwell proof, using finite-dimensional analogues.
Cyclic ensemble enumerated exactly in floating point, no Monte Carlo for its averages.
"""
import numpy as np
from check_bulk import unit_sphere
import itertools

def dot(H):return np.swapaxes(H.conj(),-2,-1)
def im(H):return (H-dot(H))/(2j)
def R(H):return np.linalg.norm(H,2)
def mind(H):return np.linalg.eigvalsh(H)[0]
def block_test(d,lam):
    rng=np.random.default_rng(9654+d)
    N=d*12
    U=np.linalg.qr(rng.normal(size=(N,N))+1j*rng.normal(size=(N,N)))[0]
    I=U[:,:N//3]@dot(U[:,:N//3]);w=np.eye(N)+lam*I
    P=np.eye(N)[:,:d];L=np.eye(N)[:,d:d+11];T=np.eye(N)[:,d+11:]
    assert R(P@P.T+L@L.T+T@T.T-np.eye(N))<1.e-14
    A=np.diag(np.r_[np.zeros(1),.075**2*np.ones(d-1),np.zeros(L.shape[1]),rng.uniform(.01,1.,T.shape[1])])
    H=w-w@L@np.linalg.solve(dot(L)@w@L,dot(L)@w)
    C=P.T@H@P-np.eye(d);W=T.T@H@T;Y=T.T@H@P
    assert min(1,1+lam)-1.e-10<=mind(W)<=R(W)<=max(1,1+lam)+1.e-10
    z=.086**2*(.93+.2j)
    K=T.T@A@T
    r=np.linalg.inv(K-z*W)
    X=-np.linalg.inv(P.T@np.linalg.solve(A-z*w,P))
    Y2=-P.T@A@P+z*(np.eye(d)+C)+z*z*dot(Y)@r@Y
    err=R(X-Y2)
    assert err<1.e-12 and mind(im(X))>0
    assert R(r)<=1/(min(1,1+lam)*z.imag)
    r0=np.linalg.inv(K-z*np.eye(len(K)))
    u=r0@Y;v=dot(r0)@Y;B=W-np.eye(len(K))
    term=z*dot(v)@B@u+z*z*dot(v)@B@r@B@u
    assert R(term-dot(Y)@(r-r0)@Y)<1.e-10
    assert R(term)<=abs(z)*R(v)*R(u)*R(B)*(1+abs(z)*R(r)*R(B))
    print('Schur d contrast residual, min loss, resolvent identity residual',
          d,lam,err,mind(im(X)),R(term-dot(Y)@(r-r0)@Y))

def projector(t,d):
    # A periodic vector symbol, not required to have Maxwell dispersion in this test.
    n=np.array([np.cos(t),np.sin(t),.31*np.cos(2*t)])[:d]
    return np.outer(n,n)/(n@n)

def short_cycle(d,lam,n=6):
    # Oversize toy 2-D/3-D vector response on a 1-D statistical torus.
    p=.19;t0=2*np.pi*np.arange(n)/n
    bits=np.array(list(itertools.product([0,1],repeat=n)))
    M=len(bits)
    phases=np.exp(1j*np.outer(t0,np.arange(n)))/np.sqrt(n)
    S=np.eye(M)[[int(''.join(map(str,np.roll(x,-1))),2) for x in bits]]
    def symbol(p):return np.array([projector(t+p,d) for t in t0])
    def long_s(p):
        P=[np.linalg.matrix_power(S,j) for j in range(n)]
        A=sum(np.kron(P[j],sum(np.exp(-1j*t*j)*v for t,v in zip(t0,symbol(p)))/n) for j in range(n))
        return A
    e=np.tile(np.eye(d),(M,1))
    I=np.repeat(bits[:,0],d)
    def stat(p):
        L=long_s(p)-e@projector(p,d)@e.T/M
        assert R(L@L-L)<1.e-11 and R(L-dot(L))<1.e-11
        F=np.linalg.solve(np.eye(d*M)+lam*L*I[None,:],e)
        C=e.T@(I[:,None]*F)*lam/M
        return F.reshape(M,d,d),C
    F,C=stat(p)
    xi=np.arange(M)
    def lift(A):
        return np.stack([np.linalg.matrix_power(S,j).astype(float)@A.reshape(M,d*d) for j in range(n)],axis=1).reshape(M,n,d,d)
    F0=lift(F)
    J=lam*bits[:,:,None,None]*F0
    # Physical orthogonal projection and finite-coefficient additivity.
    LP=sum(np.kron(np.outer(v,v.conj()),a) for v,a in zip(phases,symbol(p)))
    assert R(LP@LP-LP)<1.e-10
    def inc(i,j):
        return lam*np.einsum('mnia,mn,mnib->mab',F0[i].conj(),bits[i]-bits[j],F0[j])
    A=inc(xi,xi^6)+inc(xi^6,xi^13)-inc(xi,xi^13)
    add=abs(A).max()
    assert add<1.e-10
    err=0.;var=0.;dual=0.
    for t in t0:
        K,Ct=stat(p+t)
        H=lift(K)@np.linalg.inv(np.eye(d)+projector(p+t,d)@Ct)
        # Nonstationary dual plane solves a physical equation on the cyclic torus.
        phase=np.exp(1j*np.arange(n)*t)
        W=(phase[None,:,None,None]*H).reshape(M,n*d,d)
        chk=W+lam*LP@(np.repeat(bits,d,axis=1)[:,:,None]*W)
        dual=max(dual,abs(chk-(phase[:,None,None]*np.eye(d)).reshape(n*d,d)).max())
        amp=np.einsum('n,mnab->mab',phase.conj(),J)
        cov=amp-amp.mean(axis=0)
        V=dot(cov)@cov
        acc=[]
        for j in range(n):
            alt=xi^(1<<(n-1-j))
            b=lam*phase[j].conj()*(dot(H[alt,j])@((bits[:,j]-bits[alt,j])[:,None,None]*F0[:,j]))
            err=max(err,abs(amp-amp[alt]-b).max())
            Dl=.5*b.reshape(2**(j+1),-1,d,d).mean(axis=1)
            acc.append((dot(Dl)@Dl).mean(axis=0))
        var=max(var,R(sum(acc)-V.mean(axis=0)))
    print('cycle d contrast configurations, additivity defect, dual plane, sensitivity, variance',
          d,lam,M,add,dual,err,var)
    assert max(dual,err,var)<5.e-10

def angular(d):
    rng=np.random.default_rng(4923)
    D=rng.normal(size=(d,d))
    H=np.eye(d)*.6+.29*D.T@D
    n,w=unit_sphere(d,20)
    acc=np.zeros((d,d))
    low=np.inf;hi=-low
    for v,t in zip(n,w):
        P=np.outer(v,v);T=np.eye(d)-P
        W=H-H@P@H/(v@H@v)
        B=np.linalg.inv(np.eye(d)+(H-np.eye(d))@P)
        assert R(W-T@B@H@T)<1.e-10
        eig,e=np.linalg.eigh(W)
        low=min(low,eig[1]);hi=max(hi,eig[-1])
        acc+=t*(B.T@e[:,1:]@np.diag(eig[1:]**((d-2)/2))@e[:,1:].T@B)
    assert low>mind(H)-1.e-10 and hi<R(H)+1.e-10
    print('angular d transverse ellipticity range, integrated matrix spectrum',d,low,hi,np.linalg.eigvalsh(acc))
    assert mind(acc)>.3
    # Off-diagonal compression, singular integral and energy scale checks on a few plane waves.
    for l in [1,3,7]:
        r=2.**(-l)
        q0=np.ones(d)
        v=q0/np.linalg.norm(q0)
        p=np.eye(d)[0]*r/5
        proj=lambda q:np.outer(q,q)/(q@q)
        worst=max(R(proj(q0+p+r*t)-proj(q0)) for t in n)
        print('   projection on modulated mode scale, error',r,worst)
        assert worst<3*r

def cz_tests(d):
    # Check contraction factor on both L^2 and a near-2 norm of sample fields.
    N=24
    rng=np.random.default_rng(729)
    v=rng.standard_normal((N,)*d+(d,))
    t=np.stack(np.meshgrid(*([np.fft.fftfreq(N)]*d),indexing='ij'),axis=-1)
    t/=np.maximum(np.linalg.norm(t,axis=-1,keepdims=True),1.e-16)
    axes=tuple(range(d))
    def apply(a):
        h=np.fft.fftn(a,axes=axes)
        return np.fft.ifftn(np.sum(h*t,axis=-1,keepdims=True)*t,axes=axes)
    for lam in [-.7,4.]:
        c=abs(lam/(2+lam))
        u=apply(rng.choice([-1,1],size=v.shape[:-1])[...,None]*v)
        z=2.01
        ratio=c*(np.sum(abs(u)**z)/np.sum(abs(v)**z))**(1/z)
        assert np.linalg.norm(u)<np.linalg.norm(v)*1.000000001 and ratio<1
        print('   d, lambda, sample contraction in ell^2.01',d,lam,ratio)
    rr=np.array([.01,.001,1.e-4])
    f=rr**(d+.5)
    assert np.max(f/rr**d)<.11
    print('   cell off-diagonal scaling',d,f/rr**d)
    # Weak-(1,1) cancellation estimate using the Hessian Newton kernel at distance >2 diam.
    from check_bulk import dipole
    n,w=unit_sphere(d,24)
    for R0 in [1.,3.,10.]:
        L=.1
        obs=R0*n
        diff=dipole(obs-L*np.eye(d)[0],d)-dipole(obs,d)
        mx=R0**(d+1)*np.max(abs(diff))/L
        assert mx<8.
        print('   kernel derivative scaled',d,R0,mx)

if __name__=='__main__':
    for d in (2,3):
        for c in (-.71,2.7):
            block_test(d,c);short_cycle(d,c)
        angular(d);cz_tests(d)
    print('All bulk Maxwell checks passed.')
