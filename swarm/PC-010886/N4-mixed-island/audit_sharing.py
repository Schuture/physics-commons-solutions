from flint import fmpq as Q,arb_mat as Mat,ctx
from radial import require
from sharing import SharedModel,shared
from certify import Model
from audit_fourier import audit
import verify as v
def tables():
    sizes=[(5,8),(7,11),(9,14),(5,11)]
    for ell in range(13):
        sizes1=[k for k in sizes if ell<k[1]-1]
        for key,data in shared(ell,sizes1):
            L,K=key
            raw=Model(L,K,[ell])
            group=SharedModel(L,K,[])
            group.add_spin(ell,data)
            (X,Y),N,Z=group.odd[ell]
            count=0
            if ell in (0,1,2,K-2):audit(L,K,[ell],group,short=True)
            for u,w in zip((X,Y),raw.odd[ell][0]):
                if not ell:
                    for k in range(N+1):
                        a,b=[Mat([[t[i*(N+1)+k,j] for j in range(raw.m)] for i in range(Z+1)]) for t in (u,w)]
                        require((group.scalar_shift*a).overlaps(b),'shift')
                else:require(u.overlaps(w),'same spin',ell,L)
                count+=u.nrows()*u.ncols()
            if not ell:
                require(raw.sigma[0][0].overlaps(X) and raw.sigma[0][1].overlaps(Y))
                require(raw.epsilon.overlaps(group.epsilon) and raw.den==group.den)
                require((group.scalar_shift*group.even[0]).overlaps(raw.even[0]))
            elif ell%2==0:require(raw.even[ell].overlaps(group.even[ell]))
            print('Moment comparison',L,K,ell,count,flush=True)
if __name__=='__main__':
    ctx.threads=1
    ctx.prec=160
    tables()
    jobs=[(t,r) for t,r in v.readfiles(['edge','inner']) if t in ['edge#2','inner#1']]
    print('Trial',[(t,r['L']) for t,r in jobs],flush=True)
    from collections import defaultdict
    batches=defaultdict(list)
    for tag,r in jobs[:2]:
        batches[r['L'],r['K']].append((tag,r))
    out=v.by_spin(batches,2)
    for k,b in batches.items():
        require([r[1] for r in out[k]]==[v.expected_groups(t) for _,t in b])
        print(out[k])
    print('SHARING AUDIT PASSED')
