"""Check a determinant flux inequality using additive compound matrices."""
from cayley_flux import rng,herm,norm,svd,eigh,np
from scipy.linalg import expm
from itertools import combinations
def compound(a,m):
    n=len(a)
    k=list(combinations(range(n),m))
    d={t:j for j,t in enumerate(k)}
    b=np.zeros((len(k),len(k)),complex)
    for j,S in enumerate(k):
        for r,y in enumerate(S):
            for x in range(n):
                T=list(S)
                T[r]=x
                if len(set(T))<m:continue
                T.sort()
                b[d[tuple(T)],j]+=a[x,y]*(-1)**(r-T.index(x))
    return b,k
def sample(n,m,T):
    a=herm(n)
    v=np.sort(rng.uniform(-2,2,n))
    if m>=2 and n>m+1:
        v[1]=v[0];v[-1]=v[-2]
    v[n-m:]+=.2
    take=slice(n-m,None)
    out=slice(0,n-m)
    c=np.sum(abs(a[take,out])**2/(v[take,None]-v[None,out]))
    A,idx=compound(a,m)
    D=compound(np.diag(v),m)[0]
    H=A-A[-1,-1]*np.eye(len(A))
    F=D-D[-1,-1]*np.eye(len(D))
    diag=np.diag(F).real
    cv=np.sum(abs(H[:-1,-1])**2/(-diag[:-1]))
    assert abs(c-cv)<1.e-12
    def lifted(z):
        return expm(-1j*T*(H+z*F))[-1,-1]
    err=0.
    for z in [.05,.2j,.71+.48j,-1.3+.86j]:
        U=expm(-1j*T*(a+z*np.diag(v)))
        f=np.linalg.det(U[take,take])*np.exp(1j*T*(A[-1,-1]+z*D[-1,-1]))
        err=max(err,abs(f-lifted(z)))
        assert abs(f)<=1+1.e-11
    assert err<1.e-10
    val=1.e4
    est=-val*np.log(abs(lifted(1j*val)))/T
    assert abs(est/c-1)<.02
    # integrate on [-90,90], use midpoints, positivity permits truncation
    xx=np.linspace(-90.,90.,30001)
    leak=[];log=[];vel=[];cales=[]
    for x in np.array_split(xx,31):
        e,u=eigh(a+x[:,None,None]*np.diag(v))
        U=(u*np.exp(-1j*T*e)[:,None,:])@u.conjugate().transpose(0,2,1)
        P=U[:,take,take]
        leak.extend((abs(U[:,take,out])**2).sum(axis=(1,2)))
        log.extend(-np.linalg.slogdet(P)[1])
        vel.extend((abs(U*(v[:,None]-v[None,:]))**2).sum(axis=(1,2)))
        cales.extend((abs(U)**2*abs(v[:,None]-v[None,:])).sum(axis=(1,2)))
    leak,log,vel,cales=map(np.array,(leak,log,vel,cales))
    def integ(f):return np.trapezoid(f,xx)
    assert np.max(leak-2*log)<2.e-12
    upper=2*np.pi*T*norm(a-np.diag(np.diag(a)))**2
    ratio=integ(log)/(np.pi*T*c)
    assert ratio<1.00001
    for y in [.5,2.,8.]:
        assert integ(log*y/(xx**2+y*y))/np.pi<=-np.log(abs(lifted(1j*y)))+.001
    assert integ(cales)<upper and integ(vel)<=np.ptp(v)*upper
    print('n m T',n,m,T,'wedge err %.3g high-y ratio %.7f Jensen integral/bound %.6f leakage/bound %.6f all cuts %.6f velocity %.6f'%(
        err,est/c,ratio,integ(leak)/(2*np.pi*T*c),integ(cales)/upper,integ(vel)/np.ptp(v)/upper))
def comm(n):
    a=herm(n)
    v=rng.normal(size=n)
    e,u=eigh(a)
    gap=e[:,None]-e
    b=u.conjugate().T@(v[:,None]*u)
    for t in [.1,.05,.01]:
        T=1/t
        hi=np.sum(abs(b)**2*(abs(gap)>=2*t))
        avg=np.sum(2*abs(b)**2*(1-np.sinc(T*gap/np.pi)))
        samples=np.linspace(0,T,2001)
        U=(u*np.exp(-1j*samples[:,None]*e)[:,None,:])@u.conjugate().T
        meas=np.trapezoid(np.sum(abs(U*(v[:,None]-v))**2,axis=(1,2)),samples)/T
        assert hi<=avg and abs(meas-avg)<5.e-6
        print('n t',n,t,'large-jump/time ratio %.5g mean error %.5g'%(hi/avg,abs(meas-avg)))
if __name__=='__main__':
    for v in [(2,1,.03),(3,1,.85),(5,2,1.5),(7,3,3.2),(7,4,1.7)]:
        sample(*v)
    comm(9)
    print('PASS')
