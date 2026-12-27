"""Independent small tests of on-shell sources, harmonic mean and powers."""
import numpy as np
from scipy.integrate import quad_vec
from ewald import entries,coeffs,field,lattice,diagonal,gen_long,pi

def direct(d,L=16):
    rng=np.random.default_rng(29417100+d)
    k=pi/8
    T=.26
    m=6
    cut=32
    a=.01/3**(d-1)
    A=rng.uniform(a,2*a,(L,)*d)
    c=lattice(A,order=10)
    pts=np.indices(A.shape).reshape(d,-1).T
    S=np.tile(pts,(2,1)).astype(float)
    S[:,0]+=np.r_[(c-A).ravel(),(c+A).ravel()]
    H=coeffs(d,L,k,T,m,cut)
    # Check the short and long parts independently at two targets.
    nc=len(entries(d))
    hs=np.zeros_like(H)
    dx=np.stack([2*np.pi*np.fft.fftfreq(L)]*d,axis=-1)
    for g,N in gen_long(d,L,k,T,m,cut):
        b=[N]+[N*((i==j)-g[i]*g[j]/k**2) for i,j in entries(d)[1:]]
        scale=1.
        for j in range(m+1):
            hs[:,j]+=np.stack(b)*scale
            scale=scale*1j*g[0]/(1+j)
    q0=diagonal(d,A,k,T)
    # Heat integral of a single pair via log scale quadrature
    x=2*A.flat[0]
    def integrand(u):
        t=T*np.exp(u)
        f=np.exp(k*k*t-x*x/(4*t))/(4*pi*t)**(d/2)*t
        return f*np.array([1.]+[float(i==j)*(1.+((x/(2*t))**2*(i==0)-.5/t)/k**2)
                                 for i,j in entries(d)[1:]])
    pair=quad_vec(integrand,-52.,0.,epsabs=1e-11,epsrel=1e-13)[0]
    delta=np.abs(pair-[np.asarray(h).flat[0] for h in q0])
    print('pair relative error d',d,delta/np.maximum(1.,abs(pair)))
    assert np.max(delta/np.maximum(1.,abs(pair)))<1.e-12
    smooth=list(field(A,c,k,T,hs))
    short=list(field(A,c,k,T,H-hs))
    obs=[0,S.shape[0]-3]
    # Reciprocal: explicit plane amplitudes. For d=3 reduce complexity by
    # summing nonuniform x1 directly, then using a transverse FFT.
    N=2*pi/L
    out=np.zeros((len(obs),nc),complex)
    w=int(np.ceil((np.sqrt(cut/T+k*k)+k)/N))
    for ix in range(-w,w+1):
        qx=ix*N
        plane=np.exp(-1j*qx*S[:,0]).reshape(2,*A.shape).sum((0,1))
        rho=np.fft.fftn(plane)
        tr=np.indices((2*w+1,)*(d-1)).reshape(d-1,-1).T-w
        q=np.c_[np.full(len(tr),ix),tr]*N
        G=q.copy();G[:,-1]+=k
        s=(G*G).sum(1)-k*k
        keep=((q*q).sum(1)>=1.) & (s*T<=cut)
        G,s,q,tr=[z[keep] for z in (G,s,q,tr)]
        val=rho[tuple((tr%L).T)]*np.exp(-s*T)/(s*L**d)
        out+=(np.exp(1j*S[obs]@q.T)*val)@np.vstack([np.ones(len(s))]+[
                     (i==j)-G[:,i]*G[:,j]/k**2 for i,j in entries(d)[1:]]).T
    nodes,weights=np.polynomial.legendre.leggauss(113)
    t=(nodes+1.)*T/2
    for ind,site in enumerate(obs):
        side,j=divmod(site,A.size)
        # Only distinct lattice sites in the short calculation.
        x=(S[site]-S+L/2)%L-L/2
        y=np.rint(x)
        keep=((y*y).sum(1)<=4*T*cut)&((y*y).sum(1)>0.)
        x=x[keep]
        ker=(np.exp(k*k*t-(x*x).sum(1)[:,None]/(4*t))*
               (4*pi*t)**(-d/2)*weights*T/2)
        f=np.exp(-1j*k*x[:,-1])
        R=[f@ker.sum(1)]
        for i,l in entries(d)[1:]:
            h=x[:,i,None]*x[:,l,None]/(4*t**2)-float(i==l)/ (2*t)
            R.append(f@(ker*((i==l)+h/k**2)).sum(1))
        # Subtract pair before comparing.
        def get(values):
            return np.array([val[side].flat[j]-np.asarray(q).reshape(-1)[j%np.size(q)]
                             for val,q in zip(values,q0)])
        diff1=np.abs(get(smooth)-out[ind])
        diff2=np.abs(get(short)-R)
        print('d, site, abs errors after subtracting close pair in smooth and short',d,site,diff1.max(),diff2.max())
        # cancellation costs about 1e-8 absolute in 3D (close vector ~1e8)
        assert diff1.max()<5.e-8 and diff2.max()<5.e-8

def constants(d):
    rng=np.random.default_rng(29417120+d)
    v=rng.normal(size=(120000,d))
    u=v/np.linalg.norm(v,axis=1)[:,None]
    H=d*u[:,:,None]*u[:,None,:]-np.eye(d)
    R=np.einsum('lij,ljk->ik',H,H)/len(u)
    print('isotropic E H^2 discrepancy',np.max(abs(R-(d-1)*np.eye(d))))
    assert np.max(abs(R-(d-1)*np.eye(d)))<.02
    for r in [.35,.91]:
        x=u*r
        x[:,0]+=2.
        y=np.linalg.norm(x,axis=1)
        T=d*x[:,:,None]*x[:,None,:]/y[:,None,None]**2-np.eye(d)
        F=(np.log(y) if d==2 else 1/y).mean()
        err=max(abs(F-(np.log(2) if d==2 else .5)),np.abs(
             (T/y[:,None,None]**d).mean(0)-np.diag([d-1]+[-1.]*(d-1))/2**d).max())
        print('d, r, harmonic average error',d,r,err)
        assert err<.005
    e=np.linalg.eigvalsh(np.diag([d-1]+[-1.]*(d-1))**2)
    assert min(e)==1

if __name__=="__main__":
    for d in (2,3):
        constants(d)
        direct(d)
    print('all small Ewald tests passed')
