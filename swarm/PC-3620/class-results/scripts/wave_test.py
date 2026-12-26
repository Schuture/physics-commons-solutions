"""Small tests for the exponential wave and its Maxwell lift. No proof by sampling."""
import os
for var in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[var]='1'
from itertools import product
import numpy as np
from scipy.linalg import eigvalsh

def norm(x):
    return np.sqrt(np.sum(abs(x)**2))

def angular():
    # Integral for d=3: |q|+2r n.s has density 1/(4r) on [|q|-2r,|q|+2r].
    # Run samples including thresholds at a tangency and extremely short waves.
    xi=(np.arange(100001)+.5)/100001*2-1
    mx=np.zeros(3)
    for r in [np.sqrt(.5),1,np.sqrt(1.5)]:
        for q in [1.e-7,.91,2*r,2*r+.01,4.,300]:
            d=np.abs(q+2*r*xi)
            for t in [.0005,.01,.3,.5,1.]:
                reject=(d<t)
                # midpoint discretization of an interval: additive error at most 2/N
                inverse=1/np.maximum(d,t)
                x=[max(0,reject.mean()-2/len(xi))/(t/(2*r)),
                   inverse.mean()/(1+(1+np.log(1/t))/(2*r)),
                   np.max(q/(d+2*r))]
                mx=np.maximum(mx,x)
    print('3D cap probability, truncated integral, Hessian factor max ratios',mx)
    assert max(mx)<1+1.e-9
    # 2d anti-concentration and 3d caps for avoiding M denominators
    th=(np.arange(200000)+.5)*np.pi/200000
    mx=0
    for r in [np.sqrt(.5),1,np.sqrt(1.5)]:
        for t in np.geomspace(.0001,1.,12):
            for q in [0,.07,2*r-t,2*r,2*r+t/2]:
                d=abs(q+2*r*np.cos(th))
                mx=max(mx,np.mean(d<t)/np.sqrt(t/(2*r)))
    print('circle |d|<t / sqrt(t/(2r)) max ratio (including cap at endpoint)',mx)
    assert mx<=1+2.e-4

def coeffs(idx,z):
    return {tuple(row):val for row,val in zip(idx,z)}

def gal(idx,z,m,delta,B,k,rad):
    # Exact entries of two generalized inverse-density pencils in the chosen subspace.
    # Maxwell electric formulation includes a longitudinal null space.
    v=coeffs(idx,z)
    box=np.array(list(product(range(-rad,rad+1),repeat=3)))
    rho=np.array([[delta*v.get(tuple(a-b),0.) for b in box] for a in box])
    mu=1+delta*m
    rho+=np.eye(len(box))*mu
    p=box@B+k
    p2=(p**2).sum(axis=1)
    sc=eigvalsh(np.diag(p2),rho)
    A=np.kron(np.diag(p2),np.eye(3))
    for j,w in enumerate(p):
        A[3*j:3*j+3,3*j:3*j+3]-=np.outer(w,w)
    em=eigvalsh(A,np.kron(rho,np.eye(3)))
    return np.array([min(abs(sc-1)),min(abs(em-1))])

def test(B,idx,z,delta,m,N,seed,galerkin=False):
    # A real nonnegative profile bounded by 1, so both pencils are admissible.
    idx=np.r_[idx,-idx]
    z=np.r_[z,np.conj(z)]
    a=np.sum(abs(z))
    assert m-a>=-1.e-12 and m+a<=1+1.e-12
    q=idx@B
    l=np.linalg.norm(q,axis=1)
    mu=1+delta*m
    r=mu**.5
    rng=np.random.default_rng(seed)
    n=rng.normal(size=(2048,3))
    n/=np.linalg.norm(n,axis=1)[:,None]
    d=l+2*r*n@(q/l[:,None]).T
    score=(1/np.maximum(abs(d),delta))@abs(z)
    L=1+(1+np.log(1/delta))/(2*r)
    ok=np.flatnonzero(score<=a*L)
    assert len(ok)
    # use first acceptable direction, also try one with a deletion
    j=ok[0]
    alt=ok[np.any(abs(d[ok])<delta,axis=1)]
    if seed%2 and len(alt): j=alt[0]
    k=n[j]*r
    mask=abs(d[j])>=delta
    fc=np.zeros_like(z)
    fc[mask]=delta*z[mask]/(l[mask]*d[j,mask])
    G=np.sum(l*abs(fc))
    T=np.sum(l*l*abs(fc))
    R=delta*np.sum(abs(z[~mask]))
    assert G+R/delta<=delta*a*L+1.e-12
    assert T<=delta*a+2*r*G+1.e-12
    p=np.cross(n[j],np.eye(3)[np.argmin(abs(n[j]))])
    p/=norm(p)
    def samples(c):
        f=np.zeros((N,N,N),complex)
        np.add.at(f,tuple(idx.T),c)
        return np.fft.ifftn(f)*N**3
    f=samples(fc)
    u=np.exp(f-np.max(f.real))
    rho=(1+delta*(m+samples(z))).real
    g=np.stack([samples(fc*q[:,i]) for i in range(3)],axis=-1)
    H=np.stack([samples(fc*(q@p)*q[:,i]) for i in range(3)],axis=-1)
    h=H+(k+g)*(g@p)[...,None]
    rhs=(np.sum(g*g,axis=-1)-delta*samples(z*(~mask)))*u
    E=u[...,None]*(p-h/mu)
    lift=rhs[...,None]*p+((rho-mu)*u/mu)[...,None]*h
    hb=T+(r+G)*G
    rb=R+G**2
    eb=rb+delta*hb/mu
    assert np.max(np.linalg.norm(g,axis=-1))<=G+1.e-12
    assert np.max(np.linalg.norm(h,axis=-1))<=hb+1.e-12
    assert norm(rhs)<=norm(u)*(rb+1.e-12)
    assert norm(lift)<=norm(u)*(eb+1.e-12)
    assert norm(E)>=norm(u)*(1-hb/mu-1.e-12)
    assert norm(E)>=norm(u)*(1-G**2/mu-1.e-10)
    # Direct Bloch differentiation via FFT, independent of pointwise formula.
    b=np.fft.fftfreq(N)*N
    P=np.stack(np.meshgrid(b,b,b,indexing='ij'),axis=-1)@B+k
    p2=np.sum(P**2,axis=-1)
    rs=np.fft.ifftn(np.fft.fftn(u)*p2)-rho*u
    ehat=np.fft.fftn(E,axes=(0,1,2))
    curl2=ehat*p2[...,None]-P*np.sum(P*ehat,axis=-1)[...,None]
    re=np.fft.ifftn(curl2,axes=(0,1,2))-rho[...,None]*E
    err=np.array([norm(rs-rhs),norm(re-lift)])/norm(u)
    assert max(err)<1.e-8,err
    ratios=np.array([norm(rhs)/rb,norm(lift)/eb])/norm(u)
    print('N=%3d min|q|=%9.2g delta=%6g drop=%2d max|Im F|=%9.3g G=%.5g'%(N,l.min(),delta,sum(~mask),abs(f.imag).max(),G))
    print('    score/bound %.5g; residual/bound scalar,Maxwell'% (score[j]/(a*L)),ratios,'; FFT identity errors',err)
    if galerkin:
        cellres=np.array([norm(rs/np.sqrt(rho))/norm(u*np.sqrt(rho)),
                        norm(re/np.sqrt(rho)[...,None])/norm(E*np.sqrt(rho)[...,None])])
        print('    weighted spectral residuals',cellres)
        for rad in [1,2,3]:
            gdist=gal(idx,z,m,delta,B,k,rad)
            print('    radius',rad,'Galerkin dist(1, spectrum)',gdist)
        assert np.all(gdist<=cellres+1.e-8)

def main():
    np.set_printoptions(precision=5)
    angular()
    idx=np.array([[1,0,0],[0,1,0],[0,0,1],[1,1,1],[1,-1,0]])
    z=np.array([.085,.056,.039,.037,.031])*np.exp(1j*np.arange(5)**2)
    B=np.array([[.91,.03,.00],[.06,.85,.04],[.03,.07,1.13]])
    test(B,idx,z,.09,.5,32,12,True)
    test(B,idx,z,.07,.5,32,13,True)
    test(B*np.array([[.013],[.38],[2.6]]),idx,z,.052,.5,56,16)
    test(B*.00018,idx,z,.011,.5,128,18)
    test(B*np.array([[.02],[9.],[121.]]),idx,z,.12,.5,64,22)
    print('PASS')
if __name__=='__main__': main()
