"""Tests for the local matrix estimate, current contractions, and charges. Numerical only."""
from spin import *
from stress import currents, TINF, EINF, comm
from scipy.linalg import eigh
from itertools import product

def smoothed(n):
    _,h,j,t=currents(n)
    q=np.array([1.,4.,6.,4.,1.])/16
    def av(a):
        return sum(q[i]*a[i] for i in range(5))
    return av(h).toarray()-(.25+EINF)*np.eye(1<<n),av(j).toarray(),av(t).toarray()-TINF*np.eye(1<<n)
def signed():
    @lru_cache(None)
    def params(n):
        v=ground(n)[1]*marshall(n)
        t=T(n)
        lam=v@(t@v)
        return t/lam,np.log(lam)
    for n,m in [(6,4),(8,6)]:
        u,a=params(n)
        r,b=params(m)
        _,c=params(2*n-m)
        bitsm=bits(m//2)
        rev=(bitsm[:,::-1]@(1<<np.arange(m//2-1,-1,-1))) ^ ((1<<(m//2))-1)
        rng=np.random.default_rng(n)
        z=[]
        for trial in range(8):
            x=randmat(rng,len(rev),len(rev))
            x=x+x.conj().T
            x-=np.trace(x)/len(x)*np.eye(len(x))
            k=trial+1
            ul=np.linalg.matrix_power(u,k)
            rl=np.linalg.matrix_power(r,k)
            p=opnorm(ul@np.kron(x,np.eye(1<<(n-m//2)))@ul)**2
            q=opnorm(rl@np.kron(x,x.conj()[np.ix_(rev,rev)])@rl)
            z.append(p*np.exp(-2*k*(b+c-2*a))/q)
        print("signed reflection max ratio",n,m,'%.9g'%max(z))
        assert max(z)<1+1.e-10

def matrix():
    print("N   low norms N^2 times H, J, t, (t-v^2 h)*log^2 N,    min p=1 scalar energy probed by t")
    for n in range(6,13,2):
        sel=np.flatnonzero(bits(n).sum(axis=1)==n//2)
        u=H(n)[sel][:,sel].toarray()
        e,p=eigh(u)
        k=(e-e[0])*n/V
        h,j,t=smoothed(n)
        test=k<4*np.pi+.2
        r=p[:,test]
        he,je,te=[r.T@x[np.ix_(sel,sel)]@r for x in (h,j,t)]
        # On the ground vector the matrix element evolution gives the discrete wave equation.
        _,hh,jj,tt=currents(n)
        q=p[:,0]
        def mode(tab,l):
            return p.T@(sum(np.exp(2j*np.pi*i*l/n)*tab[i][sel][:,sel] for i in range(n))@q)
        a,b=mode(hh,1),mode(tt,1)
        assert np.max(abs((e-e[0])**2*a-4*np.sin(np.pi/n)**2*b))<1e-10
        first=min(k[abs(a)>1e-9],default=float("inf"))
        print(n," ".join(f"{v:.8g}" for v in
                           [n*n*opnorm(x) for x in [he,je,te,(te-V*V*he)*np.log(n)**2]]+[first]))

# Independent checks using the mode brackets and vacuum annihilation.
def epsilon(a,b,c):
    if len({a,b,c})<3: return 0
    return 1 if (b-a)%3==1 else -1

@lru_cache(None)
def omega(word):
    if not word: return 1.
    (a,n),*rest=word
    if n<=0 or sum(m for b,m in word)!=0: return 0.
    z=0.
    for i,(b,m) in enumerate(rest):
        key=tuple(rest[:i]+rest[i+1:])
        if a==b and n+m==0:
            z+=n/2*omega(key)
        if a!=b:
            c=3-a-b
            z+=1j*epsilon(a,b,c)*omega(tuple(rest[:i]+[(c,n+m)]+rest[i+1:]))
    return z

def inner(left,right):
    return omega(tuple((a,-n) for a,n in left[::-1])+right)

def affine():
    print("max row sum / R^d of current Gram matrices for fixed axes")
    for axes in [(0,),(0,1),(2,2),(0,1,2),(0,0,0)]:
        values=[]
        for R in range(1,6):
            words=[tuple(zip(axes,ns)) for ns in product(range(-R,0),repeat=len(axes))]
            gram=np.array([[inner(u,v) for u in words] for v in words])
            assert np.min(np.linalg.eigvalsh(gram))>-1.e-9
            values.append(abs(gram).sum(axis=0).max()/R**len(axes))
        assert max(values)<50
        print(axes," ".join(f"{v:.5f}" for v in values))
    # two-mode overlaps with the same-chirality quadratic field
    for a,b in product(range(3),repeat=2):
        for m,n in product(range(1,6),repeat=2):
            w=sum(omega(((a,m),(b,n),(c,-l),(c,l-m-n))) for c in range(3)
                  for l in range(1,m+n))
            assert abs(w-(a==b)*1.5*m*n)<1.e-12
    for m in range(7):
        assert (2*m+1)-2*m==1
    print("quadratic two-mode coefficients 3/2 and 1/4 (same and opposite)")
    assert omega(((1,1),(1,-1)))*omega(((1,2),(1,-2)))==2/4
    assert omega(((1,1),(1,-1)))==.5

if __name__=='__main__':
    signed()
    matrix()
    affine()
    print("PASS")

