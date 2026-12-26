"""Small checks of the common derivative for a regularized binary response."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.linalg import norm
from scipy.special import roots_hermitenorm,erf,ndtr,j0
from sphere_average import unit,gram
from grating_martingale import hilbert
rng=np.random.default_rng(521462)
def characteristic():
    v=np.linspace(.001,8.,1000)
    z,w=roots_hermitenorm(140);w=w/np.sqrt(2*np.pi)
    for s in [1/64,.007,1.e-5,1.e-8]:
        low=[]
        for a in [.525,1.07,1.4,1.89,2.45]:
            b=(np.cos(a+z*np.sqrt(s))-np.cos(a))/np.sqrt(s)
            cf=np.exp(1j*v[:,None]*b)@w
            low.append(np.min(-np.log(abs(cf))/np.minimum(1,v**2)))
            assert np.max(abs(cf)-np.exp(-1.e-5*np.minimum(1,v**2)))<0
        print('s %.3g min decay %.5f'%(s,min(low)))
    u=np.linspace(.0001,200,100000)
    assert np.all(abs(j0(u))<np.exp(-1.e-5*np.minimum(1,u*u)))
    assert np.min((1-abs(np.sinc(u/(4*np.pi))))/np.minimum(u*u,1))>.009
def density():
    # Numerical inversion and common density formula with averages in the other coordinates.
    z,w=roots_hermitenorm(80);w=w/np.sqrt(2*np.pi)
    for m,s in [(8,1/64),(16,.004),(31,.001),(40,.0001)]:
        e=.18*np.sqrt(s)
        b=rng.uniform(.55,1.4,m//2)
        phases=np.concatenate([b,np.pi-b,[np.pi/2] if m%2 else []])
        u=np.linspace(.0,18/np.sqrt(s),2200)
        val=np.cos(phases[:,None]+np.sqrt(s)*z)
        der=np.sin(phases[:,None]+np.sqrt(s)*z)
        CF=np.stack([np.exp(1j*u[:,None]*(v-np.mean(v)))@w*np.exp(1j*u*np.mean(v)) for v in val],axis=0)
        prod=CF.prod(axis=0)*np.exp(-e*e*m*u*u/2)
        total=np.trapezoid(prod.real,u)/np.pi
        assert total>=0
        density=0.;density_der=0.; maxerr=0.
        grad=[]
        for j in range(m):
            cf=np.delete(CF,j,axis=0).prod(axis=0)*np.exp(-e*e*m*u*u/2)
            density=max(density,np.trapezoid(abs(cf),u)/np.pi)
            bound=np.trapezoid(abs(cf)*u,u)/np.pi
            density_der=max(density_der,bound)
            mat=np.exp(1j*u[:,None]*val[j])
            d=np.trapezoid((cf[:,None]*mat).real,u,axis=0)/np.pi
            assert abs(d@w-total)<1.e-10
            a=-2*(d*der[j])@w
            g=-2*total*np.exp(-s/2)*np.sin(phases[j])
            assert abs(a-g)<=2*bound*s+1.e-10
            grad.append(a)
            maxerr=max(maxerr,abs(a-g)*m)
        diff=1.e-5*np.sqrt(s)
        def smooth(t):
            mat=CF.copy()
            mat[0]=np.exp(1j*u[:,None]*np.cos(phases[0]+np.sqrt(s)*z+t))@w
            integrand=(mat.prod(axis=0)*np.exp(-e*e*m*u*u/2)).imag
            integrand[1:]/=u[1:];integrand[0]=np.exp(-s/2)*(np.cos(phases[0]+t)+np.cos(phases[1:]).sum())
            return 2/np.pi*np.trapezoid(integrand,u)
        fd=(smooth(diff)-smooth(-diff))/(2*diff)
        err=abs(fd-grad[0])/abs(grad[0]);assert err<1.e-5
        print('m %2d s %.3g normal density %.6f derivative %.6f error*m %.5g finite diff %.2g'%(
               m,s,density*np.sqrt(m*s),density_der*m*s,maxerr,err))
        assert density*np.sqrt(m*s)<4 and density_der*m*s<5
def lifting():
    m=120;n=30
    x=rng.normal(size=(n,3))*[4,5,12]
    q=unit(m)*2
    phase=x@q.T
    T=hilbert(gram(x))
    g=rng.normal(size=(m,4000))
    beta=2*np.pi*ndtr(g)
    w=rng.normal(size=m)
    s=.01
    z=phase+beta[:,0]+np.sqrt(s)*w
    b=rng.uniform(-2.,2.,n)
    good=(abs(np.sin(z))>=.5).sum(axis=1)>=m/4
    # Deliberately include a bad point for the summed error test.
    z[0]=0.; good[0]=False
    B=T@(b[:,None]*np.sin(z)/np.sqrt(m))
    complex_matrix=T@((b*np.exp(0j))[:,None]*np.exp(1j*phase)/np.sqrt(m))
    assert norm(B[1:])**2<=2*norm(complex_matrix)**2+norm(T,2)**2*4
    c=b*good
    main=T@(c[:,None]*np.sin(z)/np.sqrt(m))
    p=T@(c[:,None]*np.exp(1j*phase)/np.sqrt(m))
    assert norm(main)<=norm(p)+1.e-10
    E=rng.uniform(-1,1,(n,m))*np.where(good[:,None],1/m,1)
    assert norm(T@E)**2<=norm(T,2)**2*(n/m+m*np.sum(~good))
    assert norm(main+T@E)**2<=2*(norm(p)**2+norm(T@E)**2)+1.e-10
    print('phase lift %.5f empirical %.5f correction %.5f'%(norm(main),norm(p),norm(T@E)))
    for m in [8,30,150]:
        beta=rng.random((m,40000))*2*np.pi
        cb=np.mean((abs(np.sin(beta))>=.5).sum(axis=0)<m/4)
        assert cb<=np.exp(-m/5)
        S=np.cos(beta).sum(axis=0)/np.sqrt(m)
        s=.001
        D=np.cos(beta+np.sqrt(s)*rng.normal(size=beta.shape)).sum(axis=0)/np.sqrt(m)
        assert np.mean((S-D)**2)<s
        prob=np.mean(abs(D)<.05)/.05
        assert prob<2
        print('m %d bad %.5f phase error/s %.6f density ratio %.6f'%(m,cb,np.mean((S-D)**2)/s,prob))
if __name__=='__main__':
    characteristic();density();lifting();print('PASS')
