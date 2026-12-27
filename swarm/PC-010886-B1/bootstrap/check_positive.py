"""Check a rational positivity witness by exact polynomial arithmetic.
Run with --test [rows] to verify individual rows. Default also checks coverage."""
import json
from pathlib import Path
from math import comb as C, lcm, prod
from itertools import product
from functools import cache
from fractions import Fraction as Q
from sys import argv
import polys as P
if not __debug__:raise RuntimeError("assertions required")

@cache
def matrix(n,interval):
    """Power to degree n Bernstein controls over the interval, times a positive integer."""
    L,H=map(Q,interval)
    assert 0<=L<H
    d=lcm(L.denominator,H.denominator)
    a,b=int(L*d),int((H-L)*d)
    common=lcm(*(C(n,j) for j in range(n+1)))
    return [[sum(C(j,h)*a**(j-h)*b**h*C(i,h)*(common//C(n,h))
                 for h in range(min(i,j)+1))*d**(n-j)
             for j in range(n+1)] for i in range(n+1)]

def lines(shape,axis):
    n=shape[axis]
    step=prod(shape[axis+1:])
    width=n*step
    for u in range(0,prod(shape),width):
        for v in range(u,u+step):yield slice(v,v+width,step)

def controls(poly,box):
    assert poly and all(len(key)==len(box) and min(key)>=0 for key in poly)
    shape=tuple(max(u)+1 for u in zip(*poly))
    A=[poly.get(t,0) for t in product(*(range(s) for s in shape))]
    for i,n in enumerate(shape):
        mat=matrix(n-1,box[i])
        for sl in lines(shape,i):
            a=A[sl]
            if any(a):
                A[sl]=[sum(x*y for x,y in zip(r,a) if x and y) for r in mat]
    return A,shape

def split(A,shape,i):
    """Exact de Casteljau at 1/2 with the whole child array scaled by 2^(size-1)."""
    L,R=list(A),list(A)
    for sl in lines(shape,i):
        v=A[sl]
        left,right=[],[]
        while v:
            left.append(v[0]<<(len(v)-1))
            right.append(v[-1]<<(len(v)-1))
            v=[x+y for x,y in zip(v,v[1:])]
        L[sl],R[sl]=left,right[::-1]
    return L,R

def spread(A,shape,i):
    n=shape[i]
    if n==1:return 0
    return max(max(abs(x-y) for x,y in zip(a,a[1:])) for sl in lines(shape,i)
               for a in (A[sl],))*(n-1)

def positive(poly,box,tag,verbose=False):
    A,shape=controls(poly,box)
    corners=[sum(u*prod(shape[i+1:]) for i,u in enumerate(v)) for v in
             product(*((0,s-1) for s in shape))]
    count=0
    depth=0
    stack=[(A,box,0)]
    while stack:
        A,box,d=stack.pop()
        depth=max(d,depth)
        if min(A)>0:
            count+=1
            continue
        if d>48 or count>150000 or min(A[k] for k in corners)<=0:
            print("Box",tag,[(float(a),float(b)) for a,b in box],"depth",d,"leaves",count,flush=True)
            raise ArithmeticError("strict positivity not certified")
        i=max(range(len(shape)),key=lambda i:spread(A,shape,i))
        left,right=split(A,shape,i)
        a,b=map(Q,box[i])
        mid=(a+b)/2
        for v,sub in [(right,(mid,b)),(left,(a,mid))]:
            bb=box.copy()
            bb[i]=sub
            stack.append((v,bb,d+1))
    if verbose:print(" ",tag,'shape',shape,'leaves',count,'depth',depth,flush=True)
    return count,depth

def verify(row,verbose=False):
    a,b,k,M,g=map(row.__getitem__,('a','b','k','M','gap'))
    assert all(isinstance(v,int) for v in (a,b,k,M,g))
    assert 10**6<=a<b<=1500000 and k>=1 and k%2 and M>=1
    assert 3000000<g<=3000000+a
    top=2*M+3
    L=row.get("L",4*M+8)
    assert isinstance(L,int) and L>=top-1 and L%2==0
    p=(Q(a,10**6),Q(b,10**6))
    gap=Q(g,3*10**6)
    B,_=P.crossing(row)
    F={j:P.fixed(B,j) for j in range(0,max(4*M+2,L),2)}
    totals=[]
    def check(tag,R,*box):
        totals.append(positive(R,[*box,p],tag,verbose))
    check('id',P.identity(B))
    for l in range(0,top-1,2):
        check(('block',l),P.block_poly(F,l,M),(gap if not l else l+1,top))
    for j in range(0,L,2):
        check(('single',j),P.tail(F[j],k),(0,Q(1,max(top,j+1))))
    check(('large',L),P.large(B,k),(0,1),(0,Q(1,L+1)))
    print("PASS",a,b,"order",k,"M",M,"L",L,"polynomials",len(totals),
          "leaves",sum(n for n,d in totals),"depth",max(d for n,d in totals),flush=True)
    return a,b

if __name__=="__main__":
    single=argv[1:2]==["--test"]
    if single: files=map(Path,argv[2:])
    else: files=sorted((Path(__file__).parent/'rows').glob('*.json'))
    stop=10**6
    for path in files:
        row=json.loads(path.read_text())
        a,b=verify(row,single)
        if not single:assert a<=stop
        stop=max(stop,b)
    if not single:
        assert stop>=1028650
        print("Covered 1 <= p <=",Q(stop,10**6))
