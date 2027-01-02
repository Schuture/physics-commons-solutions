"""Exact finite check of the determinant-one form recursion in section 22."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import prod, factorial, isqrt
from sympy import QQ_I as G

one,zero,im=G(1),G(0),G(0,1)
def bar(x):
    return G(x.x,-x.y)
def rat(x):
    assert x.y==0
    return Q(int(x.x.numerator),int(x.x.denominator))
def sq(x):
    return rat(x*bar(x))
def field(q):
    return G(q.numerator)/q.denominator

# Three mode gates with rational complex entries.
@cache
def column(v,bits):
    u=[one,im+v,2-im*v]
    h=sum(x*bar(x) for x in u)
    gate=[[(one if i==a else zero)-2*u[i]*bar(u[a])/h for a in range(3)] for i in range(3)]
    state={(0,0,0):one}
    for j,t in enumerate(bits):
        if not t: continue
        result=defaultdict(lambda:zero)
        for a,mass in state.items():
            for i in range(3):
                k=list(a)
                k[i]+=1
                result[tuple(k)]+=mass*gate[i][j]
        state=dict(result)
    return state

def direct(nv,edges,A,B,bit,fixed):
    vec=defaultdict(lambda:zero)
    for string in product((0,1),repeat=len(edges)):
        x={**fixed,A:bit,B:1-bit}
        coef=one
        for s,(p,q,amp) in zip(string,edges):
            x[p],x[q]=s,1-s
            coef*=amp[s]
        terms=[column(v,tuple(x[v,i] for i in range(3))) for v in range(nv)]
        for y in product(*terms):
            vec[y]+=coef*prod(t[z] for t,z in zip(terms,y))
    return vec

tau=Q(1,8192)
xi=Q(1,64)

# Store Q by (v,z). The cost is v|u|^2 + |w-zu|^2/v.
def invert(f):
    v,z=f
    return v/(v*v+sq(z)),bar(z)/field(v*v+sq(z))
def err(u,w,f):
    v,z=f
    return v*sq(u)+sq(w-z*u)/v
def known(u,w):
    t=sq(u)+sq(w)
    if not t: return Q(1),zero
    v=t/(tau*sq(w)+sq(u)/tau)
    z=w*bar(u)*field((1/tau-tau)*v/t)
    assert err(u,w,(v,z))==tau*t
    return v,z
def upper(q):
    if not q: return Q(0)
    s=1
    while s*s*q<64**2: s*=2
    w=Q(isqrt(int(s*s*q))+1,s)
    assert q<=w*w<=(1+xi)**2*q
    return w
def rec(y,edges,A,B,fixed,depth):
    if not depth: return Q(1),zero
    v=A[0]
    here,other=[],[]
    for p,q,amp in edges:
        if p[0]==v: here.append((p,q,amp))
        elif q[0]==v: here.append((q,p,amp[::-1]))
        else: other.append((p,q,amp))
    # Brute enumeration of node-compatible assignments, including zeros.
    branch=[[],[]]
    for s in range(2):
        for data in product((0,1),repeat=len(here)):
            x={**fixed,A:s}
            if B[0]==v: x[B]=1-s
            for (p,q,amp),a in zip(here,data): x[p]=a
            inp=tuple(x[v,i] for i in range(3))
            if sum(inp)!=sum(y[v]): continue
            z=column(v,inp).get(y[v],zero)*prod(a[b] for (_,_,a),b in zip(here,data))
            branch[s].append((z,data))
    if not branch[0] or not branch[1]:
        return known(G(bool(branch[0])),G(bool(branch[1])))
    if B[0]==v:
        assert len(branch[0])==len(branch[1])==1 and branch[0][0][1]==branch[1][0][1]
        return known(branch[0][0][0],branch[1][0][0])
    s=int(len(branch[0])>1)
    (L,x),=branch[s]
    if not L or all(not z for z,_ in branch[1-s]):
        return known(G(bool(L)),G(not L))
    vv,zz=Q(0),zero
    for M,q in branch[1-s]:
        if not M: continue
        j,=[i for i in range(len(x)) if x[i]!=q[i]]
        F=here[j][1]
        fixes={**fixed,**{u[1]:1-x[i] for i,u in enumerate(here) if i!=j}}
        f=rec(y,other,F,B,fixes,depth-1)
        assert 1-x[j]==s
        v1,z1=invert(f) if s else f
        vv+=upper(sq(M/L))*v1
        zz+=M/L*z1
    return invert((vv,zz)) if s else (vv,zz)

def check(nv,links,A,B,fixed):
    sums=[Q(0) for _ in range(nv+1)]
    eta=Q(4,5)
    cases=0
    for bits in product((0,1),repeat=len(links)):
        prob=prod(eta if b else 1-eta for b in bits)
        x=dict(fixed)
        edges=[]
        for i,((p,q),bit) in enumerate(zip(links,bits)):
            if bit:
                edges.append((p,q,(3*im**i/5,4*im/5)))
            else:
                x[p]=x[q]=0
        D,E=[direct(nv,edges,A,B,t,x) for t in range(2)]
        for y in set(D)|set(E):
            fac=prod(factorial(k) for z in y for k in z)
            u,w=D[y],E[y]
            for depth in range(nv+1):
                f=rec(y,edges,A,B,x,depth)
                sums[depth]+=prob*fac*err(u,w,f)
                cases+=1
    assert sums[0]==2
    for d,a in enumerate(sums):
        assert a<=2*(Q(24,25)*eta*(1+xi))**d+2*tau*d
    assert sums[-1]<=2*tau*nv
    print(cases, [round(float(s),8) for s in sums])

if __name__=='__main__':
    check(2,[((0,1),(1,0)),((0,2),(1,1))],(0,0),(1,2),{})
    check(3,[((0,1),(1,0)),((0,2),(2,0)),((1,2),(2,1))],(0,0),(2,2),{(1,1):1})
