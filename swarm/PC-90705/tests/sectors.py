"""Checks for nonzero winding, spin rotations and the full symmetry argument."""
from spin import *
from scipy.linalg import expm
from twist import twist

def permutations(n):
    b=bits(n)
    m=2**n
    z=0.5-b
    # conventional z with bit 1 *up*, conjugating transverse components by G
    xp=np.zeros((m,m))
    for i in range(n):
        x=np.flatnonzero(b[:,i]==0)
        xp[x|(1<<(n-i-1)),x]=(-1)**(i+1)
    return (xp+xp.T)/2,(xp-xp.T)/(2j),np.diag(-z.sum(axis=1))

def tests(n,k,rng):
    b=bits(n)
    sel=np.flatnonzero(b.sum(axis=1)==n//2-k)
    g=marshall(n)[sel]
    h=H(n)[sel][:,sel].toarray()*g[:,None]*g[None,:]
    e,v=np.linalg.eigh(h)
    en=e[0]
    v=v[:,0]*np.sign(v[0,0])
    gap=e[1]-en
    assert v.min()>0
    ix=np.ix_(sel,sel)
    t=T(n)[ix]
    lam=v@(t@v)
    assert np.allclose(v,t@v/lam)
    p=t/lam*v[None,:]/v[:,None]
    assert np.allclose(p.sum(axis=1),1.) and np.allclose(v**2@p,v**2)
    assert np.allclose((v**2)[:,None]*p,(v**2)[None,:]*p.T)
    d=en-ground(n)[0]
    check=np.zeros(4)
    x=np.arange(n)/n
    for a in [np.ones(n)/n, (np.cos(2*np.pi*x)+.2)/n,rng.uniform(-1,1,n)/n]:
        assert np.sum(abs(a))/2<1
        expected=(v**2)@(((b[sel]-.5)@a)**2)
        Yavg=-k*np.sum(a)/n
        bd=Yavg**2+np.sum((a-np.roll(a,1))**2)/(4*gap)
        assert expected<=bd+1e-10
        u=twist(n,.5,a)[ix]/lam
        one=1-np.real(v@u@v)
        # norm at the center compared first to the global maximum
        lam0=ground(n)[1]*marshall(n)
        lam0=lam0@(T(n)@lam0)
        alt=1-np.real(v@u@v)*lam/lam0
        ub=bd+4*(2*d+.5*np.sum(a*a))/np.pi
        assert one<=alt+1e-12 and alt<ub+1e-9
        # first two increment moments with finite difference step
        delta=1e-3
        M=twist(n,.5,delta*a)[ix]/lam
        B=1j*(M-M.conj())/(2*delta)
        assert np.allclose(B,-B.T)
        bmean=B@v
        u0=t/lam
        var=2*(1-(v@M@v).real)/delta**2
        assert var<3*one+1e-6
        for s in [2,3,6,9]:
            total=2*(1-np.real(v@np.linalg.matrix_power(M,s)@v))/delta**2
            # pairs h steps apart contribute minus the reversible kernel
            pred=s*var-2*sum((s-hh)*(bmean@np.linalg.matrix_power(u0,hh-1)@bmean).real
                              for hh in range(1,s))
            assert abs(total-pred)<3e-5
            assert 0<=total<=s*var+1e-7
            check=np.maximum(check,(expected/(bd+1e-14),one/(ub+1e-14),var/(3*one+1e-14),total/(s*var+1e-14)))
        # local uplift through a seam, allowing a nonzero winding
        q=np.c_[np.zeros(len(sel)),-np.cumsum(b[sel]-.5,axis=1)]
        assert np.all(q[:,-1]==k)
        w=rng.normal(size=3)
        w=w-w.mean()+2*np.pi/3
        qseam=np.stack([q[:,n-1],q[:,n],q[:,1]+k],axis=1)
        qlocal=np.stack([.5*np.ones(len(sel)),1-b[sel,-1],1.5-b[sel,-1]-b[sel,0]],axis=1)
        assert np.allclose(np.exp(1j*qseam@w), np.exp(1j*qlocal@w))
    print(f"   {n}    {k:2}     {n*(en-ground(n)[0])/V:9.5f}",' '.join(f'{u:.6g}' for u in check))

def spin(n):
    x,y,z=permutations(n)
    h=H(n).toarray()*marshall(n)[:,None]*marshall(n)[None,:]
    assert np.allclose(x@y-y@x,1j*z)
    assert np.allclose(h@x,x@h) and np.allclose(h@y,y@h)
    # orbit of the total-z zero sector spans all of the ring
    ix=np.flatnonzero(np.diag(z)==0)
    R=expm(1j*y*.8119)
    P=expm(1j*z*(2*np.pi/(n+1)))
    W=R[:,ix]
    columns=[]
    for i in range(n+1):
        columns.append(W)
        W=P@W
    U=np.c_[tuple(columns)]
    val=np.linalg.eigvalsh(U@U.conj().T)[0]
    assert val>1e-6
    print('SU(2) rotations from weight zero, min eigenvalue',f'{val:.6g}')

def phases(rng):
    # If b_k^* b b_k is independent of k for all b, the induced D_k commutes with b.
    # Test the spanning isometry and exact removal of arbitrary phases in finite sections.
    n=4
    bs=[randmat(rng,n,n) for j in range(6)]
    u=randmat(rng,n,n)
    u=np.linalg.qr(u)[0]
    b=randmat(rng,n,n)
    assert opnorm((u@bs[0]).conj().T@(u@bs[1])-bs[0].conj().T@bs[1])<1e-11
    assert opnorm((u@bs[0]).conj().T@b@(u@bs[1])-bs[0].conj().T@b@bs[1])>1e-4
    X=np.column_stack(bs)
    d=np.exp(1j*rng.normal(size=2*n));d[n]=1
    p=np.ones(2*n+1,dtype=complex)
    for k in range(n,2*n): p[k+1]=p[k]*np.conj(d[k])
    for k in range(n-1,-1,-1): p[k]=p[k+1]*d[k]
    for k in range(2*n):
        D=(d[k]*X)@np.linalg.pinv(X)
        assert opnorm(p[k+1]*np.conj(p[k])*D-np.eye(n))<1e-10
    print('Bimodule spanning isometry and sector phase removal verified in finite model')

rng=np.random.default_rng(6954)
print('   N     k      N*gap/v   second moment, defect, one-step, multi-step ratios')
for n in [4,6,8]:
    for k in range(-min(n//2-1,2),min(n//2-1,2)+1):
        tests(n,k,rng)
    spin(n)
phases(rng)
print('PASS')
