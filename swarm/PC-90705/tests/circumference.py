"""Reflection for low excitations and comparisons between circumferences."""
from spin import *
from scipy.linalg import eigh
rng=np.random.default_rng(812)

def matrix(n,a):
    return np.kron(a,np.eye((1<<n)//len(a)))
def row(n):
    t=T(n)
    w,v=eigh(t)
    U=t/w[-1]
    d=-np.log(max(abs(w[:-1])/w[-1]))
    return U,v[:,-1],d,np.log(w[-1])+n*np.log(2)

print("Low-energy version of reflection and variance truncation")
for n,m in [(8,4),(8,6)]:
    U,g,d,f=row(n)
    W,h,e,a=row(m)
    # pressure difference using rotation for row size p=2N-m
    p=2*n-m
    v=ground(p)[1]*marshall(p)
    lam=v@T(p)@v
    press=a+np.log(lam)+p*np.log(2)-2*f
    en,V=eigh(H(n).toarray())
    V=V*marshall(n)[:,None]
    low=V[:,en<en.min()+.7]
    # the projection commutes with U
    assert opnorm(U@low-low@(low.T@U@low))<1e-9
    Dmax=-np.log(np.min(np.abs(np.linalg.eigvalsh(low.T@U@low))))
    checks=np.zeros(4)
    for rep in range(12):
        dim=1<<(m//2)
        R=randmat(rng,dim,1+(rep%3))
        A=R@R.conj().T
        A/=opnorm(A)
        Y=matrix(n,A)
        Q=h@matrix(m,A)@h
        prob=np.linalg.eigvalsh(low.T@Y@low)[-1]
        for k in [1,3,6]:
            B=np.linalg.matrix_power(U,k)
            norm_s=opnorm(B@Y@B)
            fst=prob/(np.exp(2*Dmax*k)*norm_s)
            snd=prob**2/(np.exp((4*Dmax+2*press)*k)*(Q.real+3*np.exp(-k*e)))
            checks[:2]=np.maximum(checks[:2],(fst,snd))
        # Center and normalize by the vacuum standard deviation
        Y-=np.eye(1<<n)*(g@Y@g).real
        Y/=np.linalg.norm(Y@g)
        w,Vy=eigh(Y)
        for L in [1.25,2,3]:
            rare=Vy[:,abs(w)>L]
            if rare.shape[1]==0: continue
            q=rare@rare.conj().T
            Mark=np.linalg.norm(q@g)**2 * L**2
            low_mass=opnorm(rare.conj().T@low)
            tail=np.linalg.norm(low.T@q@Y@g)
            checks[2:]=np.maximum(checks[2:],(Mark,tail/(low_mass+1e-12)))
        # One uniform time average to check the variance multiplier.
        # The proof uses a smooth density and larger scales.
        c=V.T@Y@g
        T0=2.
        cut=.7
        err=np.linalg.norm(c*np.sinc(T0*(en-en.min())/np.pi))
        assert err<np.linalg.norm(low.T@Y@g)+1/(cut*T0)+1e-9
    assert max(checks)<1+1e-8
    print(f"N={n} m={m} Ranks={low.shape[1]} max ratios {np.array2string(checks,precision=5)}")
def ss(n):
    e,v=ground(n)
    return [ent(reduce(v,n,range(i))) for i in range(n//2+1)]
print("m N length  trace difference  entropy difference  chord correction difference")
for m,n in [(6,8),(8,12),(10,16),(12,16),(14,16)]:
    u,v=ground(m)[1],ground(n)[1]
    sm,sn=ss(m),ss(n)
    for r in range(1,m//2+1):
        d=trnorm(reduce(u,m,range(r))-reduce(v,n,range(r)))
        de=abs(sm[r]-sn[r])
        chord=np.log(n*np.sin(np.pi*r/n)/(m*np.sin(np.pi*r/m)))/3
        assert d<=2+1e-10
        if r>=3:
            b=r//3
            l=r-2*b
            # unequal gap identity with one length equal to the first arc
            for N,S,VEC in [(m,sm,u),(n,sn,v)]:
                gap_sites=[*range(b),*range(2*b,r)]
                sg=ent(reduce(VEC,N,gap_sites))
                Ibd=S[b]+S[r]-sg
                Ig=S[b]+S[l]-sg
                assert min(Ibd,Ig)>-1e-10
                assert abs(Ibd-Ig-S[r]+S[l])<1e-12
        if r in [1,m//4,m//2]:
            print(f"{m:2} {n:2} {r:5}     {d:12.8f}     {de:12.8f}        {chord:12.8f}")
print("PASS")
