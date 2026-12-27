#!/usr/bin/env python3
"""Check the re-centered scalar polynomials at and above the new endpoint."""
import enclose, argparse
from enclose import Model,scalar,Q,Mat,ctx,require,read
from audit_fourier import exact_moments,denominator
from audit_fourier import encloses

def test(M,Delta,d):
    G=enclose.G
    # Compare with a separate z-series recursion, with no translation.
    (U,V),N,Z=M.odd[0]
    expect=exact_moments(M.L,Delta,0,d,N)
    den=denominator(Delta,0,N)
    require(den>0 and G<=Delta and N==M.K-1)
    x=Delta-G
    F=Mat([[x**i*d**(2*j) for i in range(Z+1) for j in range(N+1)]])
    data=[(F*U,0),(F*V,1)]
    if not d:
        data.append((Mat([[x**i for i in range(Z+1)]])*M.even[0],0))
    checks=0
    for W,k in data:
        require(W.nrows()==1 and W.ncols()==len(expect[k]))
        for i,(a,b) in enumerate(expect[k]):
            require(encloses(W[0,i],a*den,b*den),'moment',M.L,Delta,d,k,i)
            checks+=1
    print('Pass scalar L',M.L,'Delta',Delta,'d',d,'moments',checks,flush=True)
    return checks


def run():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--lower',action='store_true')
    if ap.parse_args().lower:enclose.lower()
    G=enclose.G
    ctx.prec=160
    ctx.threads=1
    count=0
    for L,K in sorted({(r['L'],r['K']) for label,r in read()}):
        model=Model(L,K,spins=[0])
        scalar(model)
        for dimension in [G,Q(3),Q(13,3)]:
            for d in [Q(0),Q(9,10)]:
                count+=test(model,dimension,d)
    print('SHIFTED SCALAR AUDIT PASSED',count,'moments')

if __name__=='__main__':run()
