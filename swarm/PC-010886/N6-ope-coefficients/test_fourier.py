"""Cross-check the compact proof with the main proof and numerical Taylor series."""
from fourier import *
import radial as r
import sample
from decimal import Decimal as D


def compare():
    n=m=j=0
    scale=4**L*8**(2*L)*fac(L)**5
    bases=[]
    for site in ORDERS:
        v=[int(site==w) for w in r.indices(L)]
        bases.append(r.leg(L,v))
    S,_,v=r.state_jets(L)
    for h,U in enumerate(bases):
        for t,T in enumerate(v):
            V=r.mul(U,T)
            for a,b,c in product(GRID,repeat=3):
                q=V[c][b*(L+1)+a]
                y=0 if a+b+c>L else taylor()[a,b,c][t][h]
                need(q*scale==y*fac(L)*S,'full state jet')
                n+=1
    print('PASS all order-13 state components for odd total derivatives',n,flush=True)
    for ell in EVEN:
        common,G=block(ell)
        C,F0,T=r.direct_levels(ell,K,False)
        d=len(F0)
        need(sorted(factors(ell))==sorted(F0),'common denominator')
        A=4**(ell+2*K)*fac(2*(ell+K)+2)**2*fac(d)
        need(G.keys()=={(a,b) for a,w in T.items() for b in w},'support')
        for (a,b),u in G.items():
            v=T[a][b][0]
            need(len(v)==len(u)==d+1,'polynomial sizes')
            for x,y in zip(u,v):
                need(x*common*C==y*A,'level identity')
                m+=1
        B,H,J=r.direct_jets(L,ell,K,False)
        need(H==F0,'jet denominator')
        W=fixed(ell)
        for i,U in enumerate(bases):
            for t,M in enumerate(J):
                V=r.mul(U,M)
                for a,row in enumerate(V):
                    need(len(row)==len(W[a]),'D degrees')
                    for b,x in enumerate(row):
                        need(x*scale*A==W[a][b][i][t]*fac(L)*B*common,'jet identity')
                        j+=1
        print('PASS spin',ell,'all levels through',K,'terms',len(G),flush=True)
    print('PASS exact radial polynomial coefficients',m,'full finite jet components',j)


def numerical(rows):
    scale=D(4**L*8**(2*L)*fac(L)**5)
    ids=[sample.indices(L).index(z) for z in ORDERS]
    count=0
    for k,row in enumerate(rows):
        a,b,c,d=map(F,row[:4])
        x=sample.dec((a+b)/2)
        W=weights(row[5])
        for E,j in ((0,0),(20,2),(D('20.5'),20),(D('105.9'),74)):
            v=sample.jet(L,x,D(E),j)
            expected=sum(v[i]*u for i,u in zip(ids,row[5]))
            # Use Horner for h, and avoid Decimal(0)**0 on the other axes.
            def power(x,n):return x**n if n else 1
            z=sum((p+sample.root2*q)*power(E,u)*power(j,w)*power(x,h)
                  for (u,w,h),(p,q) in W.items())/scale
            need(z>0 and expected>0 and abs(z-expected)<max(1,abs(z))*D('1e-37'),'power check')
            count+=1
    print('PASS numerical state comparisons',count)


def reject(rows):
    boxes=[tuple(map(F,t[:4])) for t in rows]
    cover(boxes)
    tests=[]
    tests.append(lambda:cover(boxes[1:]))
    tests.append(lambda:cover([q for q in boxes if q[3]!=3]))
    tests.append(lambda:signs(rows[0][:5]+[[-u for u in rows[0][5]]]))
    tests.append(lambda:signs(rows[0][:4]+[[13,18,0,20,0,20],rows[0][5]]))
    tests.append(lambda:curve([[1],[-2],[1]]))
    tests.append(lambda:curve([[0],[2]],True))
    for fn in tests:
        try:fn()
        except ArithmeticError:pass
        else:raise ArithmeticError('bad test was not rejected')
    print('PASS rejected',len(tests),'modified steps')


if __name__=='__main__':
    rows=json.loads((ROOT/'certificates'/'outer.json').read_text())
    reject(rows)
    numerical(rows)
    compare()
