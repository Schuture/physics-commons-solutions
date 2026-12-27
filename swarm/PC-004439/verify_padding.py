#!/usr/bin/env python3
"""Numerical checks for arbitrary diagonal bonds in the multiscale representation."""
from verify_hierarchy import np,pi,X,Z,Id,tensor,configs,unitary,norm,eigen,gap
from verify_free import onsite
from scipy.linalg import expm
from scipy.optimize import linear_sum_assignment
seed=443917
rng=np.random.default_rng(seed)

def anchored(n,l,r):
    h=rng.uniform(-pi,pi,n)
    j=rng.uniform(-pi,pi,n-1)
    g=rng.uniform(-.2,.2,n)
    s=configs(n)
    # Sum the retained padded terms, then compare the frame propagator
    # to the physical period with no transverse kicks on cut endpoints.
    size=r+1-l
    h1=h[l:r+1]
    g1=g[l:r+1].copy()
    e=s[:0]  # spin order fixed by configs
    H=np.zeros((2**size,2**size),dtype=complex)
    D=0
    for x in range(l,r+1):
        D=D+h[x]*onsite(size,x-l,Z)
        if x<r: D+=j[x]*onsite(size,x-l,Z)@onsite(size,x+1-l,Z)
        dom=range(max(x-1,0),min(x+2,n))
        if min(dom)<l or max(dom)>r: continue
        # Each flip is extended by diagonal entries of the two
        # adjacent spins. All changed strong bonds are included.
        basis=configs(size)
        idx=np.arange(2**size)
        for sig in configs(len(dom)):
            match=np.all(basis[:,[y-l for y in dom]]==sig,axis=1)
            H[idx[match],idx[match]^(1<<(r-x))]+=g[x]
            diff=0
            for y in (x-1,x):
                if l<=y<r: diff+=2*j[y]*sig[y-min(dom)]*sig[y-min(dom)+1]
            gap0=2*h[x]*sig[x-min(dom)]+diff
            a=np.diag(D) if x==r else None
            diagonal=basis@h1+(basis[:,1:]*basis[:,:-1])@j[l:r]
            assert max(abs(gap0-(diagonal[match]-diagonal[idx[match]^(1<<(r-x))])))<1e-12
    if l>0: g1[0]=0
    if r<n-1: g1[-1]=0
    want=unitary(h1,j[l:r],g1)
    assert norm(want-expm(-1j*H)@expm(-1j*D),2)<1e-12
    # Fixed endpoint sectors are smaller physical periods with shifted fields.
    if size<=2: return 0.,0.,0.
    frozen=tuple(sorted(({0} if l>0 else set())|({size-1} if r<n-1 else set())))
    ids=[x for x in range(size) if x not in frozen]
    if not ids: return 0.,0.,0.
    basis=configs(size)
    residual=[0.,0.,0.]
    for vals in configs(len(frozen)):
        mask=np.all(basis[:,list(frozen)]==vals,axis=1)
        sub=want[mask][:,mask]
        phase=np.exp(-1j*sum(h1[x]*v for x,v in zip(frozen,vals)))
        hh=h1[ids].copy()
        if l>0: hh[0]+=vals[0]*j[l]
        if r<n-1: hh[-1]+=vals[-1]*j[r-1]
        ref=unitary(hh,j[l+ids[0]:l+ids[-1]],g1[ids])
        residual[0]=max(residual[0],norm(sub-phase*ref,2))
        y,v=eigen(sub)
        w,u=eigen(ref)
        ii,jj=linear_sum_assignment(abs(y[:,None]-phase*w[None,:]))
        residual[1]=max(residual[1],max(abs(y-phase*w[jj])))
        grad=(abs(v)**2).T@basis[mask]
        target=(abs(u[:,jj])**2).T@configs(len(ids))
        residual[2]=max(residual[2],np.max(abs(grad[:,ids]-target)))
        if frozen: residual[2]=max(residual[2],np.max(abs(grad[:,list(frozen)]-vals)))
    return tuple(residual)

def covers():
    # Enumerate possible active sets before, after local products and
    # re-expression, for small intervals. Test that no active bond exits.
    n=8
    s=list(range(n))
    intervals=[set(range(l,r+1)) for l in s for r in range(l,n)]
    def expand(a):
        return {j for i in a for j in (i-1,i,i+1) if j in s}
    allowed=[]
    for dom in intervals:
        for i in dom:
            if expand({i})<=dom: allowed.append((dom,{i}))
    tests=0
    for d,a in allowed:
        for e,b in allowed:
            assert expand(a^b)<=d|e
            tests+=1
        for J1 in intervals:
            # A treatment unitary preserving J2\J1 sectors cannot change labels
            # beyond J1, and bare terms off J2 commute if disjoint from J1.
            J2=expand(J1)
            if d&J2:
                assert expand(a|J1)<=d|J2
                tests+=1
            assert all((not {i,i+1}&J1) or {i,i+1}<=J2 for i in range(n-1))
    print("support tests",tests)

def smallball():
    th=np.arange(50001)*2*pi/50001
    mx=0.
    for v in [.001,.012,.18]:
        for d in [.5,1.,3.,4.]:
            diff=np.mean(abs(np.exp(2j*th)-np.exp(1j*d))<v)
            mx=max(mx,diff/(.5*v+2/len(th)))
            assert diff<.5*v+2/len(th)
    print("frozen-sector cross-gap bound ratio %.5f"%mx)

if __name__=="__main__":
    print("seed",seed)
    errors=[anchored(n,l,r) for n in range(1,7) for l in range(n) for r in range(l,n)]
    peak=np.max(errors,axis=0)
    print("matrix, spectrum, velocity errors",np.array2string(peak,precision=5))
    assert max(peak)<1e-9
    covers()
    smallball()
