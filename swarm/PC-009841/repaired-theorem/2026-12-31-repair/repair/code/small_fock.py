"""Independent inclusion/exclusion versus repeated-hafnian occupation sums."""
import mpmath as p
from functools import cache
from itertools import combinations_with_replacement
p.mp.dps=72
# A 4x4 passive circuit from phase shifters and Givens rotations.
m=4
U=p.eye(m)
for i,j,a,b in [(0,1,2,7),(2,3,3,8),(1,3,1,3),(0,2,3,11),(1,2,2,9),(2,3,1,6),(0,3,3,7)]:
    x=p.pi*a/b
    G=p.eye(m)
    G[i,i]=G[j,j]=p.cos(x)
    G[i,j]=p.exp(1j*2*x)*p.sin(x)
    G[j,i]=-G[i,j].conjugate()
    U=G*U
assert p.norm(U*U.H-p.eye(m))<p.mpf('1e-69')

def run(k,nu,count):
    lam=p.sqrt(nu/(1+nu))
    norm=(1+nu)**(-p.mpf(k)/2)
    R=U[:,:k]
    pair=lam*R*R.T
    # Direct mixed differences via the submask formula.
    mass=[]
    for mask in range(1<<m):
        subset=[i for i in range(m) if mask>>i&1]
        h=len(subset)
        if h:
            D=p.matrix([[pair[i,j] for i in subset] for j in subset])
            f=p.det(p.eye(h)-D.H*D)
            assert abs(p.im(f))<p.mpf('1e-60')
            mass.append(norm/p.sqrt(p.re(f)))
        else: mass.append(norm)
    click=[sum((-1)**((x-s).bit_count())*mass[s] for s in range(1<<m) if x&s==s) for x in range(1<<m)]
    # Match the first index of the repeated hafnian to one other photon.
    @cache
    def haf(occ):
        if not any(occ): return p.mpf(1)
        i=next(i for i,n in enumerate(occ) if n)
        v=list(occ)
        v[i]-=1
        val=p.mpc(0)
        for j,n in enumerate(v):
            if n:
                v[j]-=1
                val+=n*pair[i,j]*haf(tuple(v))
                v[j]+=1
        return val
    fock=[p.mpf(0) for _ in click]
    sector=norm
    for t in range(count+1):
        if t: sector*=lam**2*(t-1+p.mpf(k)/2)/t
        covered=0
        for z in combinations_with_replacement(range(m),2*t):
            occ=tuple(z.count(i) for i in range(m))
            prob=norm*abs(haf(occ))**2/p.fprod(p.factorial(i) for i in occ)
            covered+=prob
            fock[sum(1<<i for i in set(z))]+=prob
        assert abs(covered-sector)<p.mpf('1e-63')
    diff=[a-b for a,b in zip(click,fock)]
    tail=p.betainc(count+1,p.mpf(k)/2,0,lam**2,regularized=True)
    assert min(diff)>-p.mpf('1e-62') and abs(sum(diff)-tail)<p.mpf('1e-61')
    print('m k nu max_photons  tail max_gap mass_residual',m,k,nu,2*count,*[p.nstr(x,12) for x in (tail,max(diff),abs(sum(diff)-tail))])
    print('mask  determinant  hafnian-partial')
    for i,(a,b) in enumerate(zip(click,fock)): print(f'{i:04b}',p.nstr(a,23),p.nstr(b,23))
for k in [2,4]: run(k,p.mpf(1)/4,14)
