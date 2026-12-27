#!/usr/bin/env python3
"""An independent, full-degree integer check of the infinite-state signs.

Uses Fourier interpolation and Q[sqrt(2)] from alternate/equations.py.
No high-order Taylor remainder, floating point, Arb, Casimir calculation
or primary verifier is involved. Applies to the state tails only.
"""
import argparse
from collections import defaultdict
from functools import lru_cache
import json
from math import comb,isqrt,lcm
from pathlib import Path
import sys
from time import perf_counter
from flint import fmpz_mat as Matrix,ctx

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'alternate'))
from equations import derivatives,ensure,monomials,table

U=1<<256
Q=isqrt(2*U*U)
ensure(Q*Q<2*U*U<(Q+1)**2)
D=10**9
BOX={'full':[518147220,518151105,1412605580,1412645680],
     'quick':[517930000,518640000,1409000000,1417000000]}


@lru_cache(maxsize=2)
def transform(L,parity):
    """In indices (i,j) = exponents of (1-u),(1-t).

    K^n u^(L-n) t^b * (u+(1-u))^n * (t+(1-t))^(h-b).
    The factor K^n is dealt with separately.
    """
    h=L//2
    terms=monomials(L)
    use=[(k,a+2*b,b) for k,(a,b) in enumerate(terms) if a%2==parity]
    ensure(all(0<=2*b<=n<=L for _,n,b in use))
    return use,Matrix([[comb(n,i)*comb(h-b,j) for _,n,b in use]
                       for i in range(L+1) for j in range(h+1)])


def actions(r):
    """Exact single-variable polynomials for each control and channel."""
    L,K=r['L'],r['K']
    n=(L+1)*(L+3)//8
    alpha=r['alpha']
    ensure(len(alpha) in (n,5*n) and all(type(c) is int for c in alpha))
    F=[derivatives(L,alpha[j*n:(j+1)*n],int(j<4)) for j in range(len(alpha)//n)]
    if len(F)==1:forms=F
    else:
        a,b,c,d,f=F
        forms=[a,[x+y for x,y in zip(c,f)],b]
        forms.extend([[x-y+sign*z for x,y,z in zip(c,f,d)] for sign in (1,-1)])
    den=lcm(*(int(p.denom()) for f in forms for p in f))
    ensure(den>0)
    out=[]
    for par in (0,1):
        indices,T=transform(L,par)
        def col(p,scale):
            mul,rem=divmod(scale,int(p.denom()))
            ensure(not rem and p.degree()<=L)
            v=p.numer()*mul
            return [v[i] for i in range(L+1)]
        values=[T*Matrix([col(f[k],den*K**n) for k,n,b in indices]) for f in forms]
        out.append(values)
    return list(zip(*out))


def parameters(box,scale):
    """Return center and half-width of s, h, e, h, h in common units."""
    a,b,c,d=box
    s=(2*(a+b),2*(b-a))
    e=(2*(c+d),2*(d-c))
    h=(a+b+c+d,b-a+d-c)
    return [s,h,e,h,h],4*scale


@lru_cache(maxsize=5)
def shift(L,c,w,d):
    """Power coefficients for d^L ((c+w X)/d)^i."""
    ensure(w>=0 and d>0)
    return Matrix([[d**(L-i)*comb(i,k)*c**(i-k)*w**k if i>=k else 0
                    for k in range(L+1)] for i in range(L+1)])


def ranges(data,box,scale):
    """Enclose each Taylor sum on [-1,1] after a common positive scaling."""
    centers,d=parameters(box,scale)
    columns=[]
    for (A,B),(c,w) in zip(data,centers):
        H=shift(A.ncols()-1,c,w,d)
        X,Y=A*H,B*H
        # The exact scaled value for one coefficient is within |b|
        # of a*U + b*Q, since 0 < U*sqrt(2)-Q < 1.
        M=U*X+Q*Y
        col=[]
        for m,y in zip(M.tolist(),Y.tolist()):
            delta=sum(abs(z) for z in y)+sum(abs(z) for z in m[1:])
            col.append((m[0]-delta,m[0]+delta))
        columns.append(col)
    return list(zip(*columns))


def valid(row):
    if len(row)==1:return row[0][0]>0
    x,y,z,p,q=row
    return (x[0]>0 and z[0]>0 and 4*x[0]*z[0]>max(abs(y[0]),abs(y[1]))**2
            and p[0]>0 and q[0]>0)


def check(data,box,scale=D,depth=0):
    tests=ranges(data,box,scale)
    bad=[i for i,row in enumerate(tests) if not valid(row)]
    if not bad:return 0,depth
    ensure(depth<20,'tail sign',box,scale,bad[:3])
    def part(M):return Matrix([[M[i,j] for j in range(M.ncols())] for i in bad])
    subset=[(part(x),part(y)) for x,y in data]
    a,b,c,d=box
    if len(data)==1 or b-a>=d-c:
        halves=[[2*a,a+b,2*c,2*d],[a+b,2*b,2*c,2*d]]
    else:
        halves=[[2*a,2*b,2*c,c+d],[2*a,2*b,c+d,2*d]]
    first,second=[check(subset,h,2*scale,depth+1) for h in halves]
    return 1+first[0]+second[0],max(first[1],second[1])


def inputs(stability=False,strip=False):
    folders=('stability',) if stability else ('','alternate','certificates','projection','threshold')
    if strip:folders=('extension',)
    files=sorted(p for folder in folders
                 for p in (HERE/folder).glob('*.jsonl'))
    for p in files:
        for i,line in enumerate(p.read_text().splitlines(),1):
            r=json.loads(line)
            if p.parent.name=='projection':
                ensure('box' not in r)
                r['box']=BOX[p.stem]
            yield str(p.relative_to(HERE).with_suffix(''))+'#'+str(i),r


def self_test():
    L,K=5,11
    for parity in (0,1):
        items,T=transform(L,parity)
        for u,v in [(0,1),(3,7),(5,4),(10,0)]:
            for k,(_,n,b) in enumerate(items):
                h=L//2
                z=sum(T[i*(h+1)+j,k]*(10-u)**i*u**(L-i)*(10-v)**j*v**(h-j)
                      for i in range(L+1) for j in range(h+1))
                ensure(z*K**n==K**n*10**(n+h-b)*u**(L-n)*v**b)
    R=shift(3,8,5,2)
    for i in range(4):
        for t in (-1,0,1):ensure(sum(R[i,k]*t**k for k in range(4))==2**(3-i)*(8+5*t)**i)
    M=Matrix([[1,0,0]])
    O=Matrix([[0,0,0]])
    A,B=(M,O),(O,M)
    box=[0,2,5,7]
    signs=ranges([A,B,A,B,A],box,1)
    ensure(valid(signs[0]) and not valid(ranges([A,(3*M,O),A,B,A],box,1)[0]))
    ensure(not valid(ranges([A,A,A,(-M,O),A],box,1)[0]))
    f=Matrix([[2,-2,1]])
    ensure(check([(f,O)],box,1)[0]>0)
    print('Homogeneous identities, ranges, subdivision, rejection tests OK',flush=True)


def run(args):
    ctx.threads=1
    self_test()
    groups=defaultdict(list)
    total=controls=divisions=depth=0
    t=perf_counter()
    for name,r in inputs(args.stability,args.strip):
        if args.id and name not in args.id:continue
        if args.L and r['L'] not in args.L:continue
        groups[r['L'],r['K']].append((name,r))
    ensure(groups)
    if args.id:ensure({n for g in groups.values() for n,r in g}==set(args.id))
    for (L,K),tasks in sorted(groups.items(),reverse=True):
        print('Checking',L,K,len(tasks),'rows',flush=True)
        for name,r in tasks:
            z=perf_counter()
            data=actions(r)
            count=(L+1)*(L//2+1)
            ensure(len(data) in (1,5) and all(x.nrows()==count and x.ncols()==L+1
                    for pair in data for x in pair))
            n,d=check(data,r['box'])
            num=count*(3 if len(data)>1 else 1)
            controls+=num
            divisions+=n
            depth=max(depth,d)
            total+=1
            print('PASS',name,'controls',num,'splits',n,'depth',d,'s',round(perf_counter()-z,3),flush=True)
        table.cache_clear()
    print('INTEGER TAIL AUDIT PASSED',total,'rows',controls,'controls',divisions,'splits max depth',
          depth,round(perf_counter()-t,3),'s')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    subset=ap.add_mutually_exclusive_group()
    subset.add_argument('--strip',action='store_true',help='only the extra outer strip of Section 16')
    subset.add_argument('--stability',action='store_true',help='check only the additional rows of Section 16')
    ap.add_argument('--id',action='append')
    ap.add_argument('--L',type=int,action='append')
    run(ap.parse_args())
