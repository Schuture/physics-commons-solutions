"""Formal determinant identity versus independently expanded optical amplitudes.
All coefficient comparisons are symbolic. No sampling of the random angles is used.
"""
import sympy as sp
from math import prod
from collections import defaultdict
from itertools import product

def cm(l,p,q):
    if l==q==0:return sp.sqrt(p+1)
    if l==1 and q==0:return 1/sp.sqrt(p+1)
    return int((l,q,p)==(1,1,0))

def check(A,K):
    m,n=A.shape
    x=sp.symbols('x:'+str(m))
    y=sp.symbols('y:'+str(n))
    d=sp.symbols('d:'+str(n))
    t=sp.Symbol('t')
    true=sp.Poly(prod(x[i]+t*sum(A[j,i]*x[j] for j in range(m)) for i in range(n)),t,*x)
    ref=defaultdict(int)
    for power,z in true.terms():
        degree=power[0]
        c=power[1:]
        p=tuple(max(v-1,0) for v in c[:n])+c[n:]
        q=tuple(int(not v) for v in c[:n])
        ref[degree,p,q]+=z*sp.sqrt(prod(max(1,v) for v in c[:n]))
    gens=x+y+d
    def poly(v):
        return sp.Poly(v,*gens,domain=sp.QQ_I)
    B=A*sp.diag(*d)
    C=B[:n,:]
    D=sp.eye(n)
    log_der=[poly(0)]
    series=[poly(1)]
    alt=defaultdict(int)
    num=0
    for j in range(K+1):
        if j:
            term=(sp.Matrix([x])*B*D*sp.Matrix(y))[0]
            D=D*C
            log_der.append(poly(sp.trace(D)+j*term))
            series.append(sum((log_der[i]*series[j-i] for i in range(1,j+1)),poly(0)).mul_ground(sp.Rational(1,j)))
        for power,z in series[j].terms():
            p=power[:m]
            q=power[m:m+n]
            l=power[m+n:]
            assert sum(l)==j
            weight=prod(cm(a,b,c) for a,b,c in zip(l,p,q))
            if weight!=0:alt[j,p,q]+=z*weight
            num+=1
    for key in ref.keys() | alt.keys():
        assert sp.expand(alt[key]-ref[key])==0,(key,ref[key],alt[key])
    print('formal resolvent',n,m,K,num,len(ref))

def grid(K):
    L=2*K+1
    vec=list(product(range(K+1),repeat=3))
    freq=defaultdict(int)
    for j in vec:
        v=cm(*j)/sp.Integer(16)**sum(j)
        freq[j]=v
        if sum(j):
            freq[tuple(-u%L for u in j)]=v
    assert 1+sp.Rational(0)>sum(v for j,v in freq.items() if sum(j))
    positive=0
    for j in vec:
        assert sp.simplify(freq[j]*16**sum(j)-cm(*j))==0
        positive+=int(cm(*j)!=0)
    print('phase grid moments',len(vec),positive)

if __name__=='__main__':
    grid(8)
    check(sp.Matrix([[1,2*sp.I],[-2,1],[sp.I,-1]]),5)
    check(sp.Matrix([[1,-1,sp.I],[2*sp.I,1,1],[0,1,2]]),4)
