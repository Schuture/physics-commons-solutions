"""Finite checks for the logarithmic mean, block records and rank identities in section 15."""
from identities import np, I, X, Y, Z, kron, pauli, pure, random_ket, ev, site
from itertools import product
from scipy.linalg import eigh, svdvals
from scipy.special import entr

rng = np.random.default_rng(188907)
adj = lambda u: u.T.conj()
op = lambda u: np.linalg.norm(u,2)
def complex_matrix(d,b):
    return rng.standard_normal((d,b))+1j*rng.standard_normal((d,b))

def logmean(a,b):
    if a*b == 0:
        return 0.
    if abs(a-b)<1.e-8*(a+b):
        return .5*(a+b)
    return (b-a)/(np.log(b)-np.log(a))

def ent(r):
    return np.sum(entr(np.maximum(np.linalg.eigvalsh(r),0)))

def logm(r):
    a,u = eigh(r)
    return (u*np.log(a))@adj(u)

def bkm_check():
    worst, dual, variation = 0.,0.,0.
    for d in [2,3,6,8]:
        for _ in range(80):
            q,_ = np.linalg.qr(complex_matrix(d,d))
            a = np.exp(rng.uniform(-8,0,d))
            a /= a.sum()
            r = (q*a)@adj(q)
            sr = (q*np.sqrt(a))@adj(q)
            h = complex_matrix(d,d)
            h += adj(h)
            w = sr@(np.eye(d)+.49*h/op(h))@sr
            w /= np.trace(w)
            kl = np.trace(w@(logm(w)-logm(r))).real
            v = complex_matrix(d,d)
            z = adj(q)@(w-r)@q
            vq = adj(q)@v@q
            weights = np.array([[logmean(x,y) for x in a] for y in a])
            quad = np.sum(abs(z)**2/weights)
            dq = np.sum(abs(vq)**2*weights)
            lm = logmean(ev(r,adj(v)@v),ev(r,v@adj(v)))
            worst = max(worst,abs(np.trace((w-r)@v))**2/(6*kl*lm))
            dual = max(dual,dq/lm)
            variation=max(variation,quad/(6*kl))
    assert max(worst,dual,variation)<=1+1e-9
    print('max ratios displacement, dual, Hessian',*(f'{u:.6f}' for u in (worst,dual,variation)))

vals=np.array([s*np.eye(3)[a] for a in range(3) for s in [1,-1]])
def effects(strength):
    return [(I+strength*sum(xi*op for xi,op in zip(x,pauli)))/6 for x in vals]
def one_sites(n):
    return np.array([site(n,{j:h}) for j in range(n) for h in pauli])
def means(r,obs):
    return np.einsum('ij,kji->k',r,obs).real

def record_check():
    # Left two spins, one outside site measured first, then the two rightmost spins.
    L=one_sites(2)
    F=effects(.5)
    psi = random_ket(32,rng)
    a=psi.reshape(4,8)
    r=a@adj(a)
    s=adj(a)@a
    M=rng.normal(size=(6,6))
    full=one_sites(5)
    mat=np.stack([o@psi for o in full],axis=1)
    direct=np.sum(M*(adj(mat)@mat).real[:6,9:])
    assert abs(np.trace(s)-1)<1e-12
    def partial(seq):
        if not seq: return r
        return a@kron(*(F[i] for i in seq),np.eye(2**(3-len(seq)))).T@adj(a)
    normalized={(): (1.,r)}
    predictable, noise, info=0.,0.,0.
    for i in range(3):
        for seq in product(range(6),repeat=i+1):
            h=partial(seq)
            p=h.trace().real
            h/=p
            _,old=normalized[seq[:-1]]
            normalized[seq]=(p,h)
            if i==0: continue
            x=means(h,L)
            pred=sum(np.trace(partial(seq[:-1]+(j,))).real*vals[j] for j in range(6))*6/normalized[seq[:-1]][0]
            out=6*vals[seq[-1]]
            W=M[:,3*(i-1):3*i]
            predictable+=p*x@W@pred
            noise+=p*(x-means(old,L))@W@(out-pred)
            info+=p*np.trace(h@(logm(h)-logm(old))).real
            assert np.linalg.eigvalsh(3*old-h).min()>-1e-11
    hi=sum(p*ent(h) for seq,(p,h) in normalized.items() if len(seq)==1)
    lo=sum(p*ent(h) for seq,(p,h) in normalized.items() if len(seq)==3)
    for Merror in [abs(direct-noise-predictable),abs(hi-lo-info)]:
        assert Merror<3e-12
    print('total energy and Holevo telescoping errors',f'{abs(direct-noise-predictable):.2e}',f'{abs(hi-lo-info):.2e}')

def normalized_record_check():
    worst=0.
    for rank in [1,2,4,7]:
        u,_=np.linalg.qr(complex_matrix(31,rank))
        v,_=np.linalg.qr(complex_matrix(19,rank))
        p=np.exp(rng.uniform(-5,0,rank))
        p/=p.sum()
        prob=abs((u*np.sqrt(p))@v.T)**2
        T=prob/np.sqrt(prob.sum(axis=1)[:,None]*prob.sum(axis=0)[None,:])
        assert op(T)<=1+1e-10
        assert svdvals(T).sum()<=rank+1e-10
        if rank>1: worst=max(worst,svdvals(T).sum()/rank)
    print('max normalized nuclear norm / rank (rank>1)',f'{worst:.6f}')

def replacement():
    worst=0.
    minimum=1.e9
    for n in [3,5,6]:
        psi=random_ket(2**n,rng)
        a=one_sites(n)
        mat=np.stack([o@psi for o in a],axis=1)
        x=(adj(mat)@psi).real
        C=(adj(mat)@mat).real-np.outer(x,x)
        j=rng.normal(size=C.shape)
        j=(j+j.T)/(2*np.sqrt(n))
        for i in range(n):
            r=slice(3*i,3*i+3)
            C[r,r]=0
            j[r,r]=0
        energy=.5*(x@j@x+np.sum(C*j))
        q=.5*x@j@x-energy
        new=delta=0.
        for i in range(n):
            r=slice(3*i,3*i+3)
            for f in effects(1):
                a1,u=eigh(f)
                K=site(n,{i:(u*np.sqrt(np.maximum(a1,0)))@adj(u)})
                vector=K@psi
                p=np.vdot(vector,vector).real
                vector/=np.sqrt(p)
                vectors=np.stack([o@vector for o in a],axis=1)
                y=(adj(vectors)@vector).real
                c=(adj(vectors)@vectors).real-np.outer(y,y)
                c[r,:]=0
                c[:,r]=0
                y[r]=x[r]
                # The reinserted site's random unit Bloch vector has squared length 1.
                delta+=p/n*(y@y-x@x+1-x[r]@x[r])
                new+=p/n*.5*(y@j@y+np.sum(c*j))
        worst=max(worst,abs(new-energy-2*q/n))
        minimum=min(minimum,delta*n*9/np.sum(C**2))
    assert worst<1.e-11 and minimum>=1-1.e-10
    print('replacement energy error and minimum deficit-drop ratio',f'{worst:.2e}',f'{minimum:.6f}')

def cut_flips():
    # Work in the generator basis, transforming back with normalized Hadamards.
    worst=0.
    for l,r in [(1,5),(3,4),(5,3)]:
        R=.12*rng.normal(size=(l,r))
        x=np.array(list(product([-1,1],repeat=l)))
        y=np.array(list(product([-1,1],repeat=r)))
        phase=np.exp(-1j*x@R@y.T)/np.sqrt(2**(l+r))
        W=kron(*([np.array([[1,1],[1,-1]])/np.sqrt(2)]*l))
        a=np.sum(abs(W@phase)**2,axis=1)
        p=np.sin(R@y.T)**2
        b=np.mean(np.prod(np.where(x[:,:,None]==1,p[None,:,:],1-p[None,:,:]),axis=1),axis=1)
        worst=max(worst,np.max(abs(a-b)))
        assert np.dot(a,np.sum(x==1,axis=1))<=np.sum(R**2)+1e-13
    assert worst<1.e-12
    print('largest error in conditional flip distribution',f'{worst:.2e}')

if __name__=='__main__':
    bkm_check()
    record_check()
    normalized_record_check()
    replacement()
    cut_flips()
