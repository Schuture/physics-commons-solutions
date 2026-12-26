"""Rank cap on the equatorial core and weight comparison."""
from trap_pilot import axial,np,eigh
from scipy.linalg import svdvals
rng=np.random.default_rng(3407)
def n(A):return np.minimum(1,svdvals(A)**2).sum()
def test(delta,d0,r):
    Y=np.log(2/delta)
    k=np.sqrt(delta)/(8*Y)
    A=3*Y
    radius=int(np.ceil(3*d0/k))
    z,T,V=axial(radius,.2,A,k)
    e,F=eigh(T+V)
    shifts=np.array([0,2,-2,4,-4])
    W=sum(np.diag(np.ones(len(z)-abs(j)),j)*rng.choice([-1.,1.]) for j in shifts)*.1
    Z=F.conj().T@W@F
    # Sample all arrays near the reversed pair of unit plane vectors
    Q=np.sqrt(4-d0**2/3.)
    B=(Q*Q*(1-Q*Q/4)-Q*Q*(e[None,:]+e[:,None])/2-(e[None,:]-e[:,None])**2/4)
    m=abs(B)<4*delta
    assert np.max(np.where(m,e[None,:],0))<=10*d0**2
    t=delta**2
    sums=np.zeros(4)
    for _ in range(40):
        x=-Q*.5+rng.uniform(-d0**2,d0**2)
        y=rng.uniform(-d0,d0)
        h=e+x*x+y*y-1
        g=e+(x+Q)**2+y*y-1
        f=np.minimum(abs(h)[:,None],abs(g)[None,:])
        X=delta*Z/np.sqrt((t+abs(h)[:,None])*(t+abs(g)[None,:]))
        take=m&(f<=r)
        rank=np.sum(np.any(take,axis=1)&(abs(h)<=r))+np.sum(np.any(take,axis=0)&(abs(g)<=r))
        H=np.linalg.norm(X*(~take))**2
        G=np.linalg.norm(X*(~m))**2
        assert n(X)<rank+H+1.e-8
        assert np.linalg.matrix_rank(X*take,tol=1.e-9)<=rank
        large=X*(m&(~take))
        R=delta*Z/np.sqrt((r+abs(h)[:,None])*(r+abs(g)[None,:]))
        assert np.linalg.norm(large)<=2*np.linalg.norm(R*m)+1.e-10
        sums+=[n(X),rank,H,G]
    # The planar integral of axial rows is 2 pi r for E<1-r.
    cen=(e<10*d0*d0)
    assert sum(cen)<=2*4*d0/k+2
    print('delta %.4g r %.4g mean n, rank, remaining HS^2, high disc HS^2'%(delta,r),sums/40)
def scaling():
    for ep in [1.e-4,1.e-12,1.e-50]:
        for b in [1,ep**.05,ep**.125,ep**.25]:
            r=ep**(4./3.)*max(ep**.125,b)**(4./3.)
            c=np.sqrt(ep)*r+ep**2*b*b*np.sqrt(ep/r)
            d=ep**2+ep**(11./6.)*b**(4./3.)
            assert c<=2.01*d
    print('power optimization checked')
if __name__=='__main__':
    for eps in [.01,.003,.001]:test(eps,2*np.sqrt(eps),eps**(4./3.))
    scaling()
    print('PASS')
