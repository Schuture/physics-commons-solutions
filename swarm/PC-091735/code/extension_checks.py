"""Finite-dimensional stress tests for the new lemmas. No Monte Carlo inequality is used as proof."""
from identities import np, X,Y,Z,I,site,kron,ev,pure,random_ket
from itertools import combinations, product
from scipy.linalg import expm, block_diag
from scipy.special import rel_entr

rng=np.random.default_rng(51082481)

def subsets(v):
    return [t for n in range(len(v)+1) for t in combinations(v,n)]

def difference_test():
    largest=0.
    for b,n in [(2,6),(3,4),(6,3)]:
        values=rng.standard_normal((b,)*n)
        for sample in range(80):
            start=rng.integers(0,b,n)
            shift=rng.integers(0,b,n)
            end=(start+shift)%b
            R=tuple(np.where(shift!=0)[0])
            def diff(k,rev):
                origin,direction=(end,-1) if rev else (start,1)
                result=0.
                for t in subsets(k):
                    z=origin.copy()
                    z[list(t)]=(z[list(t)]+direction*shift[list(t)])%b
                    result+=(-1)**(len(k)-len(t))*values[tuple(z)]
                return result
            ds={t:diff(t,False) for t in subsets(R) if t}
            es={t:diff(t,True) for t in subsets(R) if t}
            expect=(values[tuple(end)]-values[tuple(start)])**2
            # Separate the same-singleton case and collect all its supersets.
            result=-sum(x*y for i,x in ds.items() for j,y in es.items()
                        if len(set(i)|set(j))>=2)
            for i in R:
                result+=ds[i,]*sum(v for t,v in ds.items() if i in t)
            largest=max(largest,abs(result-expect))
    assert largest<1e-10
    print('flip expansion, max absolute error %.4g'%largest)

def spectator_test():
    a=5
    m=2
    n=a+m
    U=range(2)
    V=range(2,a)
    T=tuple(range(a,n))
    maximum=0.
    smallest=1.
    for k in (2,3,4):
        specs=list(combinations(V,k-2))
        h=len(specs)
        z=1-2*np.indices([2]*a).reshape(a,-1)
        words=np.array([np.prod(z[list(s)],axis=0) for s in specs])
        for _ in range(10):
            left=random_ket(2**a,rng)
            right=random_ket(2**m,rng)
            phi=kron(left,right)
            G=rng.normal(size=(len(U),h,m))
            p=abs(left)**2
            op=[site(m,{j:X}) for j in range(m)]
            R=np.array([[ev(pure(right),x@y) for y in op] for x in op])
            W=rng.normal(size=G.shape)
            Wp=rng.normal(size=G.shape)
            K=np.zeros((2**n,2**n),complex)
            H=K.copy()
            predicted=0.
            for i in U:
                ell=rng.normal(size=len(V))@z[list(V)]
                Yactive=site(a,{i:Y})
                for s in range(h):
                    for j in range(m):
                        diag=(W[i,s,j]*np.sin(ell)+Wp[i,s,j]*np.cos(ell))*words[s]
                        K+=kron(Yactive*diag,op[j])
                        H+=G[i,s,j]*kron(site(a,{i:X})*words[s],op[j])
                for effect,w in ((np.sin(ell),W[i]),(np.cos(ell),Wp[i])):
                    B=(words*(2*z[i]*effect*p))@words.T
                    smallest=min(smallest,np.min(np.linalg.eigvalsh(B)))
                    predicted+=np.sum(w*(B@G[i]@R))
            direct=-2*np.vdot(K@phi,H@phi).imag
            maximum=max(maximum,abs(direct-predicted))
    assert maximum<1e-10 and smallest<-.01
    print('spectator derivative, max absolute error %.4g, lowest signed eigenvalue %.4g'%(maximum,smallest))

def gaussian_factorization():
    # A small finite family of basis strings. Independently integrate the
    # unnormalized product vectors, not a Monte Carlo estimate.
    from numpy.polynomial.hermite import hermgauss
    xx,ww=hermgauss(24)
    grid=np.array(list(product(np.sqrt(2)*xx,repeat=2)))
    weights=np.outer(ww,ww).ravel()/np.pi
    worst=0.
    partial=1.
    for t in (.01,.1,.25):
        for _ in range(6):
            U,V=(rng.uniform(-1,1,size=(n,2)) for n in (5,4))
            L,R=(rng.normal(size=n) for n in (5,4))
            left,right=random_ket(5,rng),random_ket(4,rng)
            psi=kron(left,right)
            f=-(L[:,None]+R[None,:]+U@V.T).ravel()
            val=psi*np.exp(-t*f/2)
            normalizer=np.linalg.norm(val)
            K=(U[:,None,:]+V[None,:,:]).reshape(-1,2)
            dist=np.sum((K[:,None]-K[None,:])**2,axis=-1)
            exact=pure(val/normalizer)*np.exp(-t*dist/8)
            def components(field,b,x):
                return x*np.exp(t*b/2-t*np.sum(field*field,axis=1)/4
                                  +np.sqrt(t)/2*(grid@field.T))
            u=components(U,L,left)
            v=components(V,R,right)
            prodvec=(u[:,:,None]*v[:,None,:]).reshape(len(grid),-1)/normalizer
            approx=(prodvec.T*weights)@prodvec.conj()
            worst=max(worst,np.max(abs(exact-approx)),abs(np.trace(exact)-1))
            pt=exact.reshape(5,4,5,4).transpose(0,3,2,1).reshape(20,20)
            partial=min(partial,np.linalg.eigvalsh(pt)[0])
    print('Gaussian product integral, max error %.4g, lowest partial-transpose eigenvalue %.4g'%(worst,partial))
    assert worst<1e-11 and partial>-1e-12

def measurement_test():
    # Conditional resampling across a four-versus-three partition,
    # enumerating all selector masks. Local outcomes are classical, as in
    # the selection identity. A strictly positive joint law suffices.
    def mi(p):
        return rel_entr(p,p.sum(1)[:,None]*p.sum(0)[None,:]).sum()
    def two(a,b):
        return rng.normal(size=(a,b))
    A=np.array(list(product((-1,1),repeat=4)))
    B=np.array(list(product((-1,1),repeat=3)))
    subset=(A+1)//2
    worst=0.
    for theta in [.13,.27,.48]:
        p=np.exp(two(len(A),len(B)))
        p/=p.sum()
        q=np.zeros((len(subset),)+p.shape)
        probs=theta**subset.sum(1)*(1-theta)**(4-subset.sum(1))
        gain=correction=0.
        for ind,(w,s) in enumerate(zip(probs,subset)):
            ids=A@(s*2**np.arange(4))
            for r in set(ids):
                mat=p[ids==r]
                pr=mat.sum()
                q[ind,ids==r]=w*np.outer(mat.sum(1),mat.sum(0))/pr
                gain+=w*pr*mi(mat/pr)
                correction+=w*pr*(mi(p)-mi(mat/pr))
        base=q.sum(0)
        kl=rel_entr(q,probs[:,None,None]*base[None,:,:]).sum()
        err=abs(kl+mi(base)-correction)
        worst=max(worst,err,np.max(abs(q.sum(1)-probs[:,None]*p.sum(0)[None,:])),
                  np.max(abs(q.sum(2)-probs[:,None]*p.sum(1)[None,:])))
        assert -1e-11<kl<mi(p)+1e-11
    print('selector mutual information identity, max error %.4g'%worst)
    assert worst<1e-11

def localization_test():
    # Directly compare the localized mixed-difference identity and the IMS sum.
    worst=0.
    for n in (3,4,5,6):
        dim=2**n
        signs=1-2*np.indices((2,)*n).reshape(n,-1).T
        h=rng.normal(size=(dim,5))
        fields=[]
        for a in range(n):
            y=h[np.arange(dim)^(1<<a)]-h
            q=np.sum(y*y,axis=1)
            fields.append(np.sqrt(q)*np.maximum(0,1-6/(q+1)))
        L=np.stack(fields)
        L=np.concatenate((L,np.sqrt(np.max((L*L).sum(0))+1-(L*L).sum(0))[None,:]),axis=0)
        op=rng.normal(size=(dim,dim))+1j*rng.normal(size=(dim,dim))
        op=(op+op.conj().T)/dim
        B=(L[:,0]**2).sum()
        dbl=np.zeros_like(op)
        formed=np.zeros_like(op)
        for vec in L:
            D=np.diag(vec)
            comm=D@op-op@D
            dbl+=D@comm-comm@D
            formed+=D@op@D
        worst=max(worst,np.max(abs(B*op-.5*dbl-formed)))
    print('localization operator identity, max error %.4g'%worst)
    assert worst<1e-10

if __name__=='__main__':
    difference_test()
    spectator_test()
    gaussian_factorization()
    measurement_test()
    localization_test()
