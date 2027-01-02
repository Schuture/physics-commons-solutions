"""Direct finite checks of tree and block decompositions, dilation, and weak measurement."""
from identities import np, I, X, Y, Z, kron, site, random_ket, pauli, pure, ev
from itertools import product, combinations
from scipy.special import entr, rel_entr
from scipy.linalg import eigvalsh

rng=np.random.default_rng(510807)

def record_model(n):
    # Enumerate all 6**n records. Build the one-qubit isometry in eigenbases.
    v=np.vstack([np.linalg.eigh(s)[1].conj().T for s in pauli])/np.sqrt(3)
    u=kron(*([v]*n))
    outcomes=np.array(list(product(range(6),repeat=n)))
    signs=(outcomes%2)*2-1
    x=3*np.eye(3)[outcomes//2]*signs[:,:,None]
    return u,x,outcomes

def shannon(p):
    return np.sum(entr(p))

def tree_check():
    n=5
    dim=2**n
    U,x,ids=record_model(n)
    ket=random_ket(dim,rng)
    p=abs(U@ket)**2
    def mean_on(values,sites):
        key=ids[:,sites]@(6**np.arange(len(sites)))
        mass=np.bincount(key,p)
        weighted=np.stack([np.bincount(key,p*v) for v in values.T]).T
        return (weighted/mass[:,None])[key]
    def entropy(sites):
        key=ids[:,sites]@(6**np.arange(len(sites)))
        return shannon(np.bincount(key,p))
    pred=np.array([mean_on(x[:,i],list(range(i))) for i in range(n)]).transpose(1,0,2)
    assert np.max(np.linalg.norm(pred,axis=2))<1+1e-10
    groups=[[0,1],[2],[3,4]]
    d=pred.copy()
    margins=[]
    for G in groups:
        pre=list(range(G[0]))
        post=list(range(G[-1]+1,n))
        for i in G:
            d[:,i]=mean_on(x[:,i],list(range(i))+post)-pred[:,i]
        info=entropy(pre+G)+entropy(pre+post)-entropy(pre)-entropy(list(range(n)))
        q=np.dot(p,np.sum(d[:,G]**2,axis=(1,2)))
        # Bounds in nats, ||X_i||=3
        margins.append(18*info-q)
        perm=G+pre+post
        mat=ket.reshape([2]*n).transpose(perm).reshape(2**len(G),-1)
        assert info<=shannon(np.linalg.eigvalsh(mat@mat.conj().T))+1e-10
    assert min(margins)>-1e-10
    direct=reconstructed=0.
    for indices in product(*groups):
        i,j,k=indices
        for a,b,c in product(range(3),repeat=3):
            g=rng.normal()
            ordinary=ev(pure(ket),site(n,{i:pauli[a],j:pauli[b],k:pauli[c]}))
            direct+=g*(ordinary-np.dot(p,pred[:,i,a]*pred[:,j,b]*pred[:,k,c]))
            first=d[:,i,a]*x[:,j,b]*x[:,k,c]
            second=pred[:,i,a]*d[:,j,b]*x[:,k,c]
            reconstructed+=g*np.dot(p,first+second)
    assert abs(direct-reconstructed)<1e-10
    print('tree telescoping, absolute error %.5g, worst Pinsker violation %.3g'%(
        abs(direct-reconstructed),max(0,-min(margins))))

def centered_pairs():
    n=7
    labels=np.array([0,0,0,1,1,2,2])
    psi=kron(random_ket(8,rng),random_ket(4,rng),random_ket(4,rng))
    mats=[site(n,{i:pauli[a]}) for i,a in enumerate(rng.integers(0,3,n))]
    means=np.array([np.vdot(psi,M@psi).real for M in mats])
    centered=[M-m*np.eye(2**n) for m,M in zip(means,mats)]
    def moment(A,acting):
        w=psi.copy()
        for i in acting:
            w=A[i]@w
        return np.vdot(psi,w).real
    worst=0.
    for trial in range(180):
        q=int(rng.integers(2,n+1))
        sites=tuple(rng.permutation(n)[:q])
        direct=moment(mats,sites)-means[list(sites)].prod()
        result=0.
        for d in range(2,q+1):
            for picked in combinations(sites,d):
                anchor=picked[0]
                tail=means[[i for i in sites if i not in picked]].prod()
                amp=moment(centered,picked)*tail
                for partner in picked[1:]:
                    if labels[partner]!=labels[anchor]:
                        continue
                    t=sum(labels[s]==labels[anchor] for s in picked[1:] if s!=partner)
                    result+=amp/(1+t)
        worst=max(worst,abs(direct-result))
    assert worst<1e-11
    print('block covariance exact weight reconstruction, max error %.5g'%worst)

def transfer():
    n=4
    V,x,_=record_model(n)
    H=np.zeros((2**n,)*2,dtype=complex)
    h=np.zeros(len(V))
    for q in range(1,n+1):
        for sites in combinations(range(n),q):
            for axes in product(range(3),repeat=q):
                g=rng.normal()/n**((q-1)/2)
                H+=g*site(n,{i:pauli[a] for i,a in zip(sites,axes)})
                h+=g*np.prod(x[:,sites,axes],axis=1)
    assert np.linalg.norm(V.conj().T@(V*h[:,None])-H)<1e-10
    vals,vecs=np.linalg.eigh(H)
    T=V
    worst=0.
    for degree in range(1,6):
        T=h[:,None]*T-T@H
        exact=(h[:,None]-vals[None,:])**degree*(V@vecs)
        worst=max(worst,np.linalg.norm(T@vecs-exact)/np.linalg.norm(exact))
        for floor in (-1.,-5.,-10.):
            for diff in (1,5,12):
                Vcut=V[h>=floor+diff]@vecs[:,vals<=floor]
                Tcut=T[h>=floor+diff]@vecs[:,vals<=floor]
                assert np.linalg.norm(Tcut,2)>=diff**degree*np.linalg.norm(Vcut,2)-1e-8
    print('Pauli dilation spectral recurrence, max relative error %.4g'%worst)
    assert worst<1e-12

def weak_steps():
    # A weakly perturbed pure two-side product, including nearly polarized F.
    m=3
    l=2
    n=m+l
    H=np.zeros((2**n,)*2,complex)
    for i,j in combinations(range(n),2):
        for A,B in product(pauli,repeat=2):
            H+=rng.normal()/np.sqrt(n)*site(n,{i:A,j:B})
    H0=H.copy()
    for i in range(l):
        H0+=site(n,{i:Z})*0.1
    worst=0.
    min_fraction=1e6
    for _ in range(24):
        j=int(rng.integers(m))
        T=site(m,{j:pauli[rng.integers(3)]})
        F=sum(rng.normal()*site(l,{i:A}) for i,A in product(range(l),pauli))
        F/=np.linalg.norm(F,2)
        G=np.kron(F,np.eye(2**m))
        A=H0
        dbl=G@(G@A-A@G)-(G@A-A@G)@G
        p,U=np.linalg.eigh(F)
        r=np.zeros(2**m); r[0]=1
        ket=kron(random_ket(2**l,rng),r)+10**rng.uniform(-1.6,.3)*random_ket(2**n,rng)
        ket/=np.linalg.norm(ket)
        M=ket.reshape(2**l,2**m)
        rho=M.T@M.conj()
        u=np.vdot(ket,np.kron(F,T)@ket).real-ev(rho,T)*np.vdot(ket,G@ket).real
        d=1-np.linalg.norm([ev(rho,site(m,{j:A})) for A in pauli])
        def S(rho):
            return shannon(np.clip(eigvalsh(rho),0,1))
        for e in (.04,.02):
            E=np.zeros_like(H0)
            ent=0.
            for sign in (1,-1):
                B=(U*np.sqrt((1+sign*e*p)/2))@U.conj().T
                W=B@M
                D=W.T@W.conj()
                w=D.trace().real
                ent+=w*S(D/w)
                BB=np.kron(B,np.eye(2**m))
                E+=BB@A@BB
            worst=max(worst,np.linalg.norm(E-H0+e**2*dbl/8,2)/e**4)
            assert S(rho)-ent>-1e-12
            if abs(u)>1e-4:
                min_fraction=min(min_fraction,(S(rho)-ent)/(e**2*u**2*np.log(np.e/d)))
    assert worst<10 and min_fraction>1e-3
    print('weak measurement fourth-order error coefficient %.4g, smallest entropy ratio %.4g'%(
        worst,min_fraction))

if __name__=='__main__':
    tree_check()
    centered_pairs()
    transfer()
    weak_steps()
