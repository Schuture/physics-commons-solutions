"""Exact, two-variable polynomial substitution in the alternating-order Casimir.

Independent of the angular transitions used to construct the bivariate weights.
D and z=(y-x)^2 both remain symbolic in this check. See FOURIER.md.
"""
import argparse
import multiprocessing as mp
import time
from math import comb
from radial import levels,require,times_linear


def centered(L):
    return [comb(2*i,i)*comb(2*(L-i),L-i) for i in range(L+1)]


def residual(ell,K,alter=False):
    C,fac,T=levels(ell,K,True)
    d=len(fac)
    initial=[C]
    for a in fac:initial=times_linear(initial,a,2)
    require(C>0 and T[0]=={ell:[initial]},'leading term')
    require(set(T)==set(range(K+1)),'level range')
    M=max(abs(t) for row in T.values() for w in row.values() for p in w for t in p)+1
    J=ell+K
    N=J+1
    # The coefficient bound is shown in FOURIER.md.
    width=((512*N**3*M*4**J).bit_length()+8)//8
    b=8*width
    r=b*(d+2)
    midpoint=1<<(b-1)
    padding=midpoint.to_bytes(width,'little')
    def at(v,i):
        return v[i] if 0<=i<len(v) else 0
    # Save the quantities needed from the two preceding total degrees.
    old_v=old_s=[]
    history=[([],[],[],[])]*2
    checks=terms=0
    for n in range(K+1):
        m=ell+n
        require(set(T[n])==set(range(m,max(0,ell-n)-1,-2)),'angular range')
        bias=int.from_bytes(padding*((n+1)*(d+2)),'little')
        V=[0]*(m+1)
        for h,A in T[n].items():
            require(len(A)==n+1 and all(len(q)==d+1 for q in A),'bidegree')
            terms+=len(A)*(d+1)
            # Evaluate this polynomial at (2^b, 2^r) with signed digits.
            raw=b''.join(b''.join((midpoint+v).to_bytes(width,'little') for v in p)+padding for p in A)
            P=int.from_bytes(raw,'little')-bias
            if alter and n==K and h==m:P+=1
            Q=P<<(2*(J-h))
            if m%2:Q=-Q
            offset=(m-h)//2
            for i,u in enumerate(centered(h)[:h//2+1]):
                V[offset+i]+=u*Q
        for i in range(m//2+1,m+1):V[i]=V[m-i]
        v,s,e,gain=history[n%2]
        S=[];E=[]
        for i in range(m+1):
            S.append(-at(old_v,i-1)-2*at(old_s,i-1)-at(s,i-2))
            w=at(v,i-2)
            E.append(at(e,i-2)+(w<<b)+(2*i-4-ell)*w)
        minus=[];plus=[]
        for i,w in enumerate(V):
            j=m-i
            p=2*i-ell
            q=2*j-ell
            c=p*(p-2)+q*(q-2)-2*ell*(ell+1)
            U=c*w+((4*n+2)*w<<b)-4*(E[i]+E[j])-((S[i]+S[j])<<(r+2))
            minus.append(U-2*((w<<b)+q*w))
            plus.append(U+2*((w<<b)+p*w))
        for a in range(m+2):
            value=at(minus,a-1)-at(minus,m-a)+at(gain,m-1-a)-at(gain,a-2)
            require(value==0,('PDE',ell,K,n,a))
            checks+=1
        history[n%2]=(V,S,E,plus)
        old_v,old_s=V,S
    return terms,checks,b


def run(z):
    ell,K=z
    t=time.monotonic()
    a,b,c=residual(ell,K)
    levels.cache_clear()
    print('PASS',ell,K,'numerator coefficients',a,'residual polynomials',b,'radix bits',c,
          'seconds',round(time.monotonic()-t,2),flush=True)
    return a,b


def main():
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('--workers',type=int,default=2)
    args.add_argument('--small',action='store_true')
    o=args.parse_args()
    require(1<=o.workers<=8,'worker count')
    t=time.monotonic()
    for j,k in ((0,2),(2,7),(10,5)):
        run((j,k))
        try:residual(j,k,True)
        except ArithmeticError as e:
            require(e.args[0][0]=='PDE','wrong rejection')
            print('PASS rejected altered term',j,k)
        else:raise ArithmeticError('altered term passed')
    if o.small:return
    jobs=[(ell,min(52,55-ell+int(ell in (32,33)))) for ell in range(49)]
    with mp.get_context('fork').Pool(o.workers) as p:
        all_results=p.map(run,jobs,chunksize=1)
    print('PASS 49 mixed spins, totals',*map(sum,zip(*all_results)),
          'wall seconds',round(time.monotonic()-t,2))
if __name__=='__main__':main()
