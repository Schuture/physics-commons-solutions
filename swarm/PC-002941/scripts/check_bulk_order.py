"""Sections 38–40. Tests of spectral projection, high-order recurrence,
polarization contraction, and angular inversion in finite dimensions.
"""
import numpy as np
from numpy.linalg import norm
from scipy.linalg import eigh
from scipy.special import eval_legendre
from numpy.polynomial.legendre import leggauss
import math
rng=np.random.default_rng(382941)
def block_trial(d,vector,order):
    # Multiplication replaced by a Hermitian contraction on an orthogonal
    # direct sum. One distinguished low transverse channel, order-1 far bins.
    m=d if vector else 1
    p=np.zeros(d)
    p[0]=.3
    E=p[0]**2
    q=rng.uniform(-1.,1.,(order,d))
    q=q/norm(q,axis=1)[:,None]*np.arange(2,2+order)[:,None]
    q[-1]*=.3/norm(q[-1])
    H=np.diag(np.repeat((q*q).sum(axis=1),m))
    if vector:
        for j in range(order):
            H[j*m:j*m+m,j*m:j*m+m]-=np.outer(q[j],q[j])
    V=np.zeros((m*order,m*order))
    for j in range(1,order):
        a=rng.uniform(.1,.3)
        V[m*j:m*(j+1),m*j-m:m*j]=np.eye(m)*a
    V+=V.T
    V+=np.eye(m*order)*.35
    g=np.zeros(m*order)
    g[m-1]=.25
    proj=np.eye(m)
    if vector: proj-=np.outer(q[-1],q[-1])/E
    S=H-E*np.eye(len(H))
    f=g.copy()
    for _ in range(order-1):
        w=np.zeros(len(g))
        w[:-m]=np.linalg.solve(S[:-m,:-m],f[:-m])
        f=V@w
    coefficient=math.pi*E**(2*order)*norm(proj@f[-m:])**2
    output=[]
    for v in [.145,.058,.019,.009]:
        w=np.eye(len(H))+v*V
        lam,u=eigh(H,w)
        a=np.abs(lam-E)<E/2
        exact=np.pi*v**2*np.sum((lam[a]*(g@u[:,a]))**2)
        ratio=exact/(v**(2*order)*coefficient)
        output.append(ratio)
        # The passive wedge in the logarithmic energy variable.
        for t in [.015,.12]:
            z=E*np.exp(1j*t)
            vp=v+.125j*t
            R=np.linalg.inv(H-z*(np.eye(len(H))+vp*V))
            assert t*norm(z*R,2)<2.
    print('d, vector, order, mass, measured/leading',d,vector,order,'%.5g'%coefficient,np.array(output))
    assert abs(output[-1]-1.)<.05
def polarization(d):
    def actual(r,q,k):
        p=r-q
        K=r+k
        R0=((r@r)*np.eye(d)-np.outer(K,K))/(K@K-r@r)
        a=0.
        for i in range(d):
            for j in range(i):
                J=np.zeros((d,d))
                J[i,j]=1.
                J[j,i]=-1.
                a+=(J@r)@R0@(J@p)
        return a
    def formula(r,q,k):
        p=r-q
        t=norm(r);n=r/t;z=n@k
        num=(d-1)*t**4+t**3*(2*z-(d-1)*n@q)+t**2*(z**2-z*(n@q)-k@q)-t*z*(k@q)
        return num/(k@k+2*t*z)-r@p
    residual=0.;residual_coeff=0.
    for _ in range(220):
        q=rng.normal(scale=.005,size=d)
        k=rng.normal(size=d)
        k=k/norm(k)*rng.uniform(1.,3.)
        r=rng.normal(size=d)
        r=r/norm(r)*rng.uniform(.01,.25)
        residual=max(residual,abs(actual(r,q,k)-formula(r,q,k)))
        s=k/(k@k);omega=s/norm(s)
        t=norm(r);n=r/t;X=n@omega;z=n@k;w=n@q
        for m in range(2,12):
            a=(d-1)*X**(m-2)-4*X**m+4*X**(m+2)
            b=w*(2*(d-1)*X**(m-1)-4*X**(m+1))+(omega@q)*(-4*X**m+8*X**(m+2))
            coeff=norm(s)**m*(a+norm(s)*b)
            # Collect exact denominator powers before the angular rearrangement.
            t0=-2*z/(k@k)
            expected=((d-1)*t0**(m-2)+(2*z-(d-1)*w)*t0**(m-1)+
                      (z**2-z*w-k@q)*t0**m-z*(k@q)*t0**(m+1))/(k@k)/(-2)**(m-2)
            residual_coeff=max(residual_coeff,abs(coeff-expected))
    print('d, contraction and coefficient residual',d,residual,residual_coeff)
    assert max(residual,residual_coeff)<5.e-14
def angular(d):
    def c(a,l):
        if l<0 or a<l or (a-l)%2:return 0.
        n=(a-l)//2
        return (math.factorial(a)/((2**n)*math.factorial(n)*
                            math.prod(range(d,d+2*((a+l)//2),2))))
    if d==2:
        t=np.pi*(2*np.arange(1024)+1)/1024
        x=np.cos(t);w=np.ones_like(t)/len(t)
    else:
        x,w=leggauss(96)
        w=w/2
    err=0
    for a in range(24):
        for l in range(26):
            f=np.cos(l*t) if d==2 else eval_legendre(l,x)
            err=max(err,abs(w@(x**a*f)-c(a,l)))
    a_min=np.inf; b_max=0.
    for m in range(16,161):
        for l in range(m%2,m+3,2):
            alpha=(d-1)*c(m-2,l)-4*c(m,l)+4*c(m+2,l)
            a_min=min(a_min,alpha/c(m+2,l))
            b=max(c(m,l),c(m+2,l),*(c(a,j) for a in (m-1,m+1) for j in [l-1,l+1]))
            b_max=max(b_max,b/alpha)
    print('d, angular quadrature error, minimum diagonal ratio, maximum neighbor ratio',d,
          err,a_min,b_max)
    assert err<1.e-13 and a_min>.5 and b_max<10.
def transform(d):
    # Check inversion by finitely many probes, unknowns are values on high frequencies.
    q=rng.normal(size=d)*.0001
    n=8
    h=rng.normal(size=(n,d))
    h=h/norm(h,axis=1)[:,None]
    p=rng.uniform(-.6,.6,(256,d))
    p=p/norm(p,axis=1)[:,None]*rng.uniform(.2,.48,(len(p),1))
    r=p+q
    U=(h*h).sum(axis=1)+2*p@h.T-q@q-2*p@q[:,None]
    sc=1/U
    E=(r*r).sum(axis=1)
    z=r@(h-q).T
    R=(r*p).sum(axis=1)
    vc=((d-1)*E[:,None]*R[:,None]-R[:,None]*(E[:,None]+U)+
        (E[:,None]+z)*(R[:,None]+p@(h-q).T))/U
    for v in [sc,vc]:
        s=np.linalg.svd(v,compute_uv=False)
        y=rng.normal(size=n)
        err=norm(np.linalg.lstsq(v,v@y,rcond=None)[0]-y)
        print('  finite recovery, d, smallest singular value, error',d,s[-1],err)
        assert s[-1]>0 and err<1.e-7
for d in (2,3):
    for vc in (False,True):
        for r in (2,3):block_trial(d,vc,r)
    polarization(d)
    angular(d)
    transform(d)
