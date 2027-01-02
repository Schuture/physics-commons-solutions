"""Exact, multi-boundary test of section 34. See README for the phase gauge."""
from projective import one,zero,im,G,sq,Q,xi,tau,known,upper,err,invert
from collections import defaultdict,Counter
from math import factorial,prod
from functools import cache
from itertools import product

# Use the Fock vector z^2/(1+i) instead of z^2/sqrt(2), a unit phase.
def norm(a):
    assert a in (0,1,2)
    return one+im if a==2 else one
edge=[(-1,j) for j in range(3)]+[(0,1),(0,2),(1,2)]
neigh={i:[-1]+[j for j in range(3) if i!=j] for i in range(3)}
f=[{(0,2,0):2*one/5,(0,0,2):4*im/5,(1,1,0):one/5,(1,0,1):2*im/5},
   {(1,0,0):2*one/3,(0,1,0):2*im/3,(0,0,1):one/3},
   {(1,0,0):im/3,(0,1,0):2*im/3,(0,0,1):2*one/3}]
for q in f: assert sum(map(sq,q.values()))==1

@cache
def gate(e,a,b):
    # Raw output coefficients for normalized inputs
    state={(0,0):one/(norm(a)*norm(b))}
    for j in [0]*a+[1]*b:
        q=defaultdict(lambda:zero)
        for (x,y),p in state.items():
            q[x+1,y]+=p*(3 if not j else 4)/5
            q[x,y+1]+=p*(4 if not j else -3)*im**edge.index(e)/5
        state=dict(q)
    assert sum(sq(x)*factorial(u)*factorial(v) for (u,v),x in state.items())==1
    return state

def direct(bound):
    # Directly multiply linear forms in all 12 variables.
    D=defaultdict(lambda:zero)
    for xs in product(*f):
        setting={**bound,**{(i,j):a for i,x in enumerate(xs) for j,a in zip(neigh[i],x)}}
        c=prod(f[i][x] for i,x in enumerate(xs))/prod(norm(a) for a in setting.values())
        vec={(0,)*12:c}
        for idx,(i,j) in enumerate(edge):
            for l,count in enumerate([setting[i,j],setting[j,i]]):
                for _ in range(count):
                    t=defaultdict(lambda:zero)
                    amps=(3,4) if l==0 else (4,-3)
                    for a,w in vec.items():
                        for k,d in enumerate(amps):
                            b=list(a)
                            b[2*idx+k]+=1
                            t[tuple(b)]+=w*d*im**(idx*k)/5
                    vec=t
        for y,p in vec.items(): D[tuple(zip(y[::2],y[1::2]))]+=p
    assert sum(sq(w)*prod(factorial(a) for z in y for a in z) for y,w in D.items())==1
    return D

def combine(mp):
    v,z=Q(0),zero
    for c,(a,b) in mp:
        v+=upper(sq(c))*a
        z+=c*b
    return v,z
cnt=Counter()
def form(left,B,C,Y,k):
    assert B.keys()==C.keys() and sum(B.values())==sum(C.values())
    mis=[p for p in B if B[p]!=C[p]]
    cnt[len(mis)]+=1
    if not mis: return known(one,one)
    if not k: return Q(1),zero
    _,v=min(mis)
    after=left-{v}
    def terms(bs):
        new=[]
        for x,amp in f[v].items():
            cut={p:a for p,a in bs.items() if p[1]!=v}
            for i,a in zip(neigh[v],x):
                if i in after: cut[v,i]=a
                else:
                    e=tuple(sorted((v,i)))
                    inputs=(bs[i,v],a) if v>i else (a,bs[i,v])
                    amp*=gate(e,*inputs).get(Y[e],zero)
            if amp: new.append((amp,cut))
        return new
    u,w=terms(B),terms(C)
    if not u or not w: return known(G(bool(u)),G(bool(w)))
    cnt['both']+=int(len(u)>1 and len(w)>1)
    return invert(combine([(a,invert(combine([(b,form(after,s,t,Y,k-1)) for b,t in w]))) for a,s in u]))

B,C=[dict(zip(edge[:3],x)) for x in ((0,1,0),(1,0,0))]
D,E=direct(B),direct(C)
costs=[Q(0)]*4
for y in set(D)|set(E):
    weight=prod(factorial(a) for z in y for a in z)
    for k in range(4):
        h=form(set(range(3)),B,C,dict(zip(edge,y)),k)
        costs[k]+=weight*err(D[y],E[y],h)
assert costs[0]==2 and cnt[3]>0 and cnt['both']>0
# First vertex is always 0, c_0(1)=18/25. The other two have c<=2/3
# on every port. At depth three no unequal boundary can remain.
b=Q(1)
w=Q(0)
for k,q in enumerate((Q(18,25),Q(2,3),Q(2,3)),1):
    w+=2*tau*b
    b*=q*(1+xi)**2
    assert costs[k]<=w+2*b*(tau if k==3 else 1)
print('output support union',len(set(D)|set(E)), 'multi-mismatch calls',cnt[3],'two-list branches',cnt['both'])
print('integrated costs', [round(float(x),10) for x in costs])
