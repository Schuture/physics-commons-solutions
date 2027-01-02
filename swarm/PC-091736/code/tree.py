"""Finite transcript identity test for the actual tagged state.
This is numerical. No simulation and no pairwise independence assumption.
We compare the direct Legendre derivative with the integrated score split
on a randomized history-dependent, nonconsecutive measurement tree.
"""
from functools import cache
from itertools import product
from collections import defaultdict
from random import Random
from mpmath import mp
from check_optics import visibility,show
mp.dps=65
m=3
delta=mp.mpf('.21')
times=tuple(map(mp.mpf,("0",".010",".015",".18",".201",".216")))
blocks=((0,1,2),(3,4,5))
N=len(times)
cell={i:c for c,I in enumerate(blocks) for i in I}

def tree(q):
    random=Random(877)
    def branch(left,path):
        if not left:
            yield path
            return
        if q==2:
            if not path:
                # One link between the latent supports. The next grouping
                # either stays local or crosses again, according to its outcome.
                group=(0,5)
            elif len(path)==1:
                group=(1,2) if path[0][1]==0 else (1,4)
            else:
                group=left
        else:
            group=(random.choice(left),)
        n=m**len(group)
        # A binary rank-one test vs its orthogonal complement. The settings
        # and permutation of untouched tags depend on all earlier bits.
        u=mp.matrix([mp.mpc(random.randint(-9,9),random.randint(-9,9)) for _ in range(n)])
        P=u*u.H/mp.fdot(u,u,conjugate=True)
        for bit,A in enumerate([P,mp.eye(n)-P]):
            yield from branch(tuple(x for x in left if x not in group),path+((group,bit,A),))
    return list(branch(tuple(range(N)),()))

def compute(a,q):
    branches=tree(q)
    charge=tuple(tuple(int(A==c)-int(B==c) for c in range(m)) for A,B in product(range(m),repeat=2))
    dv=[(i-j)*delta/(m-1) for i,j in product(range(m),repeat=2)]
    base=[visibility(x).real for x in dv]
    ratios={k:[visibility(x,k)/v/delta**k for x,v in zip(dv,base)] for k in range(2,5)}
    distances=[[abs(s-t)**a for t in times] for s in times]
    # A strictly positive innovation variance on the two sets can be extracted
    # using either side of their common boundary. Verify the PSD remainder.
    K=mp.matrix([[distances[i+1][j]+distances[i][j+1]-distances[i][j]-distances[i+1][j+1]
                  for j in range(N-1)] for i in range(N-1)])
    var=min(mp.eigsy(K,eigvals_only=True))/4
    K[2,2]-=2*var
    assert min(mp.eigsy(K,eigvals_only=True))>0
    @cache
    def taper(chars):
        # Station-by-station characteristic function of the complete record.
        return mp.exp(mp.fsum(distances[i][j]*chars[i]*chars[j]
                              for i in range(N) for j in range(i)))
    @cache
    def terms(labels,partition):
        # H at target slot t for the derivative at a given station k is
        # sum_{l>k} r_{kl} i[P_l,sigma]. The common derivative also acts on
        # the partner, so its extra commutator goes into the direct term B.
        Q=[charge[l] for l in labels]
        u=[[mp.j*mp.fsum(ratios[4][m*k+l]*Q[t][l] for l in range(k+1,m))
            for k in range(m-1)] for t in range(N)]
        prior=direct=other=diag=mp.zero
        for G in partition:
            for k in range(m-1):
                for t in G:
                    direct-=u[t][k]*mp.j*sum(Q[s][k] for s in G if s!=t)
                H=sum(u[t][k] for t in G)
                for b in {cell[t] for t in G}:
                    # E[xi exp(i w xi)]/var = i w E[exp(i w xi)].
                    prior+=mp.j*H*sum(Q[s][k] for s in blocks[b])
                    for G2 in partition:
                        cross=-mp.j*H*sum(Q[s][k] for s in G2 if cell[s]==b)
                        if G==G2:
                            diag+=cross
                        else:
                            other+=cross
        return prior+direct+other,diag
    # Many different station words give the same charges when the slot is
    # diagonal, so reuse the insertion ratios after setting its label to zero.
    records=defaultdict(list)
    for x in product(range(m),repeat=N):
        records[tuple(sorted(x))].append(x)
    leaves=[mp.matrix(6,1) for _ in branches]
    partitions={tuple(G for G,_,_ in path) for path in branches}
    @cache
    def idx(x,G):
        return sum(x[t]*m**i for i,t in enumerate(reversed(G)))
    for words in records.values():
        for x,y in product(words,repeat=2):
            labels=tuple(i*m+j if i!=j else 0 for i,j in zip(x,y))
            wt=mp.fprod(base[l] for l in labels)/m**N
            wt*=mp.fprod(taper(tuple(charge[l][station] for l in labels)) for station in range(m))
            direct=[mp.one]+[mp.fsum(ratios[k][l] for l in labels) for k in range(2,5)]
            additions={partition:terms(labels,partition) for partition in partitions}
            for out,path in zip(leaves,branches):
                weight=wt*mp.fprod(A[idx(y,G),idx(x,G)] for G,_,A in path)
                extra=additions[tuple(G for G,_,_ in path)]
                for i,h in enumerate((*direct,*extra)):
                    out[i]+=weight*h
    assert abs(sum(x[0] for x in leaves)-1)<mp.mpf('1e-45')
    assert all(abs(sum(x[i] for x in leaves))<mp.mpf('1e-45') for i in range(1,5))
    assert all(x[0].real>0 and max(abs(y.imag) for y in x)<mp.mpf("1e-45") for x in leaves)
    error=max(abs(x[3]-x[4]) for x in leaves)
    wrong=max(abs(x[3]-x[4]-x[5]) for x in leaves)
    assert error<mp.mpf('1e-45') and wrong>mp.mpf('1e-20')
    # Independently check the projected scalar information in this tree.
    F=mp.zeros(3)
    for x in leaves:
        v=mp.matrix([x[i].real*delta**(i+1) for i in (1,2,3)])
        F+=v*v.T/(N*x[0].real)
    assert min(mp.eigsy(F,eigvals_only=True))>0
    show(a,q,len(branches),error,wrong,1/(F**-1)[2,2])

if __name__=="__main__":
    print("alpha q leaves max-absolute-scaled-score-error wrong-with-diagonal efficient-fourth-per-photon",
          flush=True)
    for a in (mp.one,mp.mpf(5)/3):
        for q in (1,2):
            compute(a,q)

