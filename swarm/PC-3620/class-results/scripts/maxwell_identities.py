"""Finite Fourier identities for the supersymmetric test and the shifted carrier symbol."""
from maxwell_pilot import np,eye,U,norm,data,Z,product
rng=np.random.default_rng(129823)
def wit():
    # smooth periodic trigonometric polynomials, with envelope supported well inside the FFT box
    n=32
    k0=rng.normal(size=3)
    S=np.arange(n)*2*np.pi/n
    xyz=np.stack(np.meshgrid(S,S,S,indexing='ij'),axis=-1)
    D=np.stack(np.meshgrid(*([np.fft.fftfreq(n)*n]*3),indexing='ij'),axis=-1)+k0
    sd=np.sum(D**2,axis=-1)
    def dx(f,j):
        m=1j*D[...,j]
        if f.ndim==4:m=m[...,None]
        return np.fft.ifftn(np.fft.fftn(f,axes=(0,1,2))*m,axes=(0,1,2))
    def lap(f):
        m=sd if f.ndim==3 else sd[...,None]
        return np.fft.ifftn(np.fft.fftn(f,axes=(0,1,2))*m,axes=(0,1,2))
    def grad(f):
        return np.stack([dx(f,i) for i in range(3)],axis=-1)
    def div(v):
        return sum(dx(v[...,i],i) for i in range(3))
    def dot(a,b):return np.sum(a*b,axis=-1)
    def mul(a,f):return a*f[...,None]
    def size(f):return norm(f.ravel())/n**1.5
    def vec(i):
        A=0.
        for q in range(4):
            u=rng.integers(-1,2,3)
            c=rng.normal(size=3)+1j*rng.normal(size=3)
            A+=np.exp(1j*dot(xyz,u))[...,None]*c
        return A
    v=vec(1)
    f=v[...,2]
    for b in [.15,.007]:
        a=b*(np.sin(xyz)+.2*np.cos(2*xyz))
        ap=b*(np.cos(xyz)-.4*np.sin(2*xyz))
        app=b*(-np.sin(xyz)-.8*np.cos(2*xyz))
        Q=np.sum(a*a-ap,axis=-1)
        def d(f):return grad(f)+mul(a,f)
        def adj(v):return -div(v)+dot(a,v)
        def L0(f):return lap(f)+Q*f
        def L1(v):return lap(v)+mul(v,Q)+2*ap*v
        def T(v):return L1(v)-v
        def B(v):return T(v)-d(adj(v))
        def K(v):return T(v)+grad(div(v))
        def R(v):return mul(a,dot(a,v))
        def S(v):return v-d(dot(a,v))
        def Sadj(v):return v-mul(a,adj(v))
        def Corr(v):
            P=-ap*ap*v+.5*(mul(a,dot(app,v))-mul(app,dot(a,v)))
            for i in range(3):
                w=dx(v,i)
                P+=mul(a,ap[...,i]*w[...,i])-mul(eye[i],ap[...,i]*dot(a,w))
            P+=mul(ap*a,dot(a,v))+mul(a,dot(a*ap,v))
            return P
        e0=size(adj(d(f))-L0(f))
        e1=size(L1(d(f))-d(L0(f)))
        e2=size(B(d(f))+d(f))
        e3=size(Sadj(B(S(v)))-K(v)+.5*(R(T(v))+T(R(v)))-Corr(v))
        W=L1(v)-d(adj(v))
        e4=size(adj(W))
        print('Witten b',b,'errors d*d, intertwining, longitudinal, shear, co-closed',np.array([e0,e1,e2,e3,e4]))
        assert max(e0,e1,e2,e3,e4)<3.e-10
def symb(p):return np.outer(p,p)/(p@p)
def shifted():
    z=0.
    for t in [.1,.25,.5,1.,1.5,4.]:
        for _ in range(1000):
            p=rng.normal(size=3)
            p*=t/norm(p)
            e=eye[0]
            b=p-(p@e)*e
            C=np.outer(e,b)+np.outer(b,e)
            R=symb(e+p)-np.outer(e,e)-C
            z=max(z,norm(R,2)/t**2)
    print('largest projection expansion ratio',z)
    assert z<20.
def effective(K):
    b=.001
    a,Q,W,loc,F=data(b,K)
    p=np.array([.23,.81,.53])
    # Coefficients at slow outputs from all ordered pairs of opposite carriers.
    V={}
    E={}
    for q,f in F.items():
        for t,y in F.items():
            o=tuple(np.add(q,t))
            if norm(o)>4.01:continue
            V[o]=V.get(o,0)+y@symb(p+q)@f
    for i in range(3):
        for j in range(3):
            for q,w in a[i].items():
                for t,y in a[j].items():
                    o=tuple(np.add(q,t))
                    d=eye[i,:,None]*eye[j]
                    val=-t[j]*p[j]+q[i]*p[i]+.5*(q[i]**2-t[j]**2)
                    if i==j:val=q[i]*t[j]
                    E[o]=E.get(o,0)+d*(w*y*val)
    err=max(norm(V.get(q,0.)+loc.get(q,0.)-E.get(q,0.)) if
        np.ndim(V.get(q,0.)+loc.get(q,0.)-E.get(q,0.)) else 0. for q in set(V)|set(E)|set(loc))
    print('K',K,'max slow Fourier coefficient error/b^2 %.7g  K*error/b^2 %.7g'%(err/b**2,err*K/b**2))
    assert err*K/b**2<4.
if __name__=='__main__':
    wit()
    shifted()
    for k in (16,64,256,1024):
        effective(k)
    print('PASS')
