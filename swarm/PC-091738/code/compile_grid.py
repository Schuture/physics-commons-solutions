"""Executable realization of the reductions in Sections 4-8.
Input strengths are dyadic or rational spin-dot-product coefficients, in
row-major order, each right bond before the down bond. This driver starts
after normalization to |J| <= 1/2 and an even rectangular area. It also
runs with Python integers without gmpy2 (slower).
"""
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from collections import deque
from pathlib import Path
from layout import rectangle, audit, short, design, review
from argparse import ArgumentParser
import json

try:
    from gmpy2 import mpz as Z, isqrt
except ImportError:
    from math import isqrt
    Z=int
if not __debug__:
    raise RuntimeError("Enable assertions")


def pow2bits(r):
    """Least integer k>=0 with 2^-k<=r for 0<r<=1."""
    assert 0<r<=1
    k=max(0,r.denominator.bit_length()-r.numerator.bit_length())
    return k+int(r.numerator<<k < r.denominator)


def dyadic(r):
    return Q(1,1<<pow2bits(r))


def spin(weights,a0,b0,layout=short):
    assert a0<b0 and max(map(abs,weights))<=Q(1,2)
    eta=min(Q(1),b0-a0)
    step=dyadic(eta/(4096*len(weights)))
    w=[(round(v/step) or 1)*step for v in weights]
    assert sum(abs(x-y) for x,y in zip(weights,w))<eta/1000
    signs=[1 if v>0 else -1 for v in w]
    L,_,marks,*_=layout
    holes=[set(marks if v>0 else marks[:1]) for v in w]
    n=len(w)
    alpha=Q(1)
    shift=cut=Q(0)
    error=Q(0)
    layer=[[v] for v in w]
    span=L
    qbits=[]
    while span>1:
        nedges=sum(map(len,layer))
        q=dyadic(alpha*eta/((1<<30)*nedges**3))
        qbits.append(pow2bits(q))
        scale=2*q*q
        alpha*=scale
        shift*=scale
        cut*=scale
        error=scale*error+12*(4*nedges*q)**3
        out=[[] for _ in range(n)]
        for i,Jlist in enumerate(layer):
            for j,J in enumerate(Jlist):
                pos=j*span
                count=[sum(pos+k*(span//3)<=t<pos+(k+1)*(span//3)
                           for t in holes[i]) for k in range(3)]
                assert count[1]==0
                l=2*q*(-1)**count[0]
                r=2*q*abs(J)*(-1)**count[2]
                assert l*r/2==scale*J
                out[i].extend([l,Q(1),r])
                shift-=Q(3,4)+Q(3,16)*(l*l+r*r)
                cut-=Q(3,4)+Q(3,16)*(l*l*(count[0]==0)+r*r*(count[2]==0))
        layer=out
        span//=3
    assert all({j for j,v in enumerate(lst) if v<0}==neg for lst,neg in zip(layer,holes))
    assert all(0<abs(j)<=1 for lst in layer for j in lst)
    A=shift+alpha*(a0+eta/16)
    B=shift+alpha*(b0-eta/16)
    assert error <= 6*alpha*eta/(1<<20) < (B-A)/100
    marked=sum(-j for lst in layer for j in lst if j<0)
    return dict(J=layer, signs=signs, alpha=alpha, A=A, B=B, shift=shift, cut=cut,
                err=error, marked=marked, qbits=qbits)


class Box:
    """Outward bounds in units of 2^-P. Nonnegative values only."""
    __slots__=('l','u')
    def __init__(self,l,u):
        assert 0<=l<=u
        self.l,self.u=l,u
    def __add__(self,b):
        return Box(self.l+b.l,self.u+b.u)
    def __sub__(self,b):
        return Box(self.l-b.u,self.u-b.l)
    def __mul__(self,b):
        return Box((self.l*b.l)>>P,-((-self.u*b.u)>>P))
    def __truediv__(self,b):
        assert b.l>0
        return Box((self.l<<P)//b.u,-((-self.u<<P)//b.l))
    def sqrt(self):
        l=isqrt(self.l<<P)
        u=isqrt(self.u<<P)
        return Box(l,u+int(u*u!=self.u<<P))


def fixed(q):
    q=Q(q)
    num=Z(q.numerator)<<P
    l,r=divmod(num,Z(q.denominator))
    return Box(l,l+int(r!=0))


def bounds_for_ports(graph,h,k,slow):
    """Bound 1+zeta by eliminating leaves on tiny induced forests.
    The tail bound uses the internal exterior scale x^ell and covers
    all paths leaving a fixed-radius ball (see README).
    """
    one=fixed(1)
    zero=fixed(0)
    leaf=fixed(Q(3,4))
    radius,ell=(22,2) if slow else (17,1)
    nsteps=2*(radius+1)
    # 16*x^2*(8*x^ell)^nsteps < 2^-P for these k.
    assert (2+ell*nsteps)*k-4-3*nsteps>P
    m=graph.graph
    tree=m['tree']
    dimer={t[3] for t in m['anchors']}
    leaves={t[4] for t in m['anchors']}
    def weight(u,v):
        return h[tuple(sorted((u,v)))]
    out={a:one for a in tree}
    for a in sorted(tree):
        ports=[u for u in graph[a] if u not in tree]
        if not ports:
            continue
        ball={p:0 for p in ports}
        q=deque(ports)
        while q:
            u=q.popleft()
            if ball[u]==radius:
                continue
            for v in graph[u]:
                if v not in tree and v not in leaves and v not in ball:
                    ball[v]=ball[u]+1
                    q.append(v)
        V=set(ball)
        E={u:set(graph[u])&V for u in V}
        diag={u:(leaf if u in dimer else one) for u in V}
        rhs={u:(weight(u,a) if u in ports else zero) for u in V}
        value=zero
        todo=deque(sorted(u for u in V if len(E[u])<=1))
        while todo:
            u=todo.popleft()
            assert u in V and len(E[u])<=1 and diag[u].l>=(1<<(P-1))
            V.remove(u)
            value+=rhs[u]*rhs[u]/diag[u]
            if E[u]:
                v=next(iter(E[u]))
                w=weight(u,v)
                diag[v]-=w*w/diag[u]
                rhs[v]+=w*rhs[u]/diag[u]
                E[v].remove(u)
                if len(E[v])==1:
                    todo.append(v)
        assert not V
        out[a]=one-Box(value.l,value.u+1)
        assert out[a].l>=(1<<P)-(48<<(P-2*k))
    return out


def enclosing_square(vertices):
    left=min(x for x,y in vertices)
    top=min(y for x,y in vertices)
    n=max(max(x for x,y in vertices)-left,max(y for x,y in vertices)-top)+1
    return left,top,n+n%2


def compile_instance(width,height,weights,a0,b0,layout=short,slow=False,full=False):
    """Return active dyadic numerators and diagnostic data. Padding is streamed separately."""
    global P
    assert width>=2 and height>=2 and width*height%2==0
    assert len(weights)==2*width*height-width-height
    assert not slow or layout in (review,design)
    s=spin(weights,a0,b0,layout)
    g=rectangle(width,height,s['signs'],layout)
    counts=audit(g,layout)
    r,m,u_power=(64,12,4) if slow else (8,6,1)
    N=enclosing_square(g)[2]**2 if full else len(g)
    if full:
        counts=(N,*counts[1:])
    A,B=s['A'],s['B']
    gap=B-A
    k=(pow2bits(min(Q(1),gap)/((1<<200)*N**2))+1)//2
    x=Q(1,1<<k)
    P=(r+24)*k+128
    h={}
    @lru_cache(maxsize=None)
    def basic(role,J):
        if role=='ordinary':
            assert J>0
            return fixed(J/4).sqrt()*fixed(x*x)
        if role=='bridge':
            assert J>0
            t=fixed(J/2).sqrt().sqrt()
            if not slow:
                t=t/fixed(1+x).sqrt()
            return t*fixed(x)
        if role=='leaf':
            return fixed(Q(1,2))
        assert J<0
        if slow:
            return fixed(-3*J/4).sqrt().sqrt()*fixed(x**14)
        if role=='bc':
            return fixed(-3*J*x**3/4)
        assert role in ['ab','cd','da']
        return fixed(x)
    for u,v,a in g.edges(data=True):
        if 'wire' in a:
            h[tuple(sorted((u,v)))]=basic(a['kind'],s['J'][a['wire']][a['at']])
    potential=bounds_for_ports(g,h,k,slow)
    tree=g.graph['tree']
    private=g.graph['root']
    mate=g.graph['mate']
    # Factor x^i out of each flow sum before taking any roots.
    # Even the outgoing private link now uses a radicand of order one.
    power={u:0 if private in (u,mate[u]) else m for u in tree}
    count={u:sum(v in tree and mate[u]!=v for v in g[u]) for u in tree}
    @lru_cache(maxsize=None)
    def row(i,n):
        return fixed(1+n*x**(m+u_power-i))
    @lru_cache(maxsize=None)
    def xp(i):
        return fixed(x**i)
    @lru_cache(maxsize=None)
    def edge(p,R,S,zu,zv):
        return xp(p)*((zu*zv)/(R*S)).sqrt()
    for u in tree:
        for v in g[u]:
            if u<v and v in tree:
                p,q=power[u],power[v]
                r0=p if mate[u]==v else m+u_power
                R,S=row(p,count[u]),row(q,count[v])
                h[u,v]=edge(r0-(p+q)//2,R,S,potential[u],potential[v])
    assert len(h)==g.number_of_edges()
    # Relative masses at all anchors (intervals, without taking square roots).
    @lru_cache(maxsize=None)
    def mass_at(zeta,i,n):
        return xp(i)*row(i,n)/zeta
    mass={u:mass_at(potential[u],power[u],count[u]) for u in tree}
    volume=sum(mass.values(),fixed(0))
    for a,*_ in g.graph['anchors']:
        rel=mass[a]/volume/fixed(x**m/2)
        slack=(256*N)<<(P-2*k)
        assert (1<<P)-slack<=rel.l<=rel.u<=(1<<P)+slack
    # Physical hopping x^r h on the grid of mesh x^(2r+20).
    shift=P-(r+20)*k
    @lru_cache(maxsize=None)
    def rounded(d):
        b=max(Z(1), (d.l+(1<<(shift-1))) >> shift)
        assert (b-2)<<shift <= d.l <= d.u <= (b+2)<<shift
        return b
    numerators={uv:rounded(d) for uv,d in sorted(h.items())}
    denom=1<<((2*r+20)*k)
    cap=Z(denom)//6
    assert cap>=4
    for u in g:
        padding_bound=4-g.degree(u) if full else 0
        assert sum(numerators[tuple(sorted((u,v)))] for v in g[u])+padding_bound<=cap
    assert min(numerators.values())>0
    h0sq=1/(1+x**(m+u_power))
    T=x**r
    mu=x**(2*r+4)
    C=Q(1,2)-T+4*T*T*h0sq+mu*(3*s['marked']/4-s['cut'])
    ae=C+mu*(A+gap/4)
    be=C+mu*(B-gap/4)
    a,b=round(ae*denom),round(be*denom)
    assert Q(b-a,denom)>=mu*gap/3
    budget=mu*((1<<38)*N**2*x*x+s['err'])+Q(16*N+1,denom)
    assert budget<mu*gap/10
    return counts,k,s['qbits'],numerators,a,b


def padded(bonds):
    left,top,L=enclosing_square({u for pair in bonds for u in pair})
    count=0
    for y in range(top,top+L):
        for x in range(left,left+L):
            for u,v in [(x+1,y),(x,y+1)]:
                if u<left+L and v<top+L:
                    key=((x,y),(u,v))
                    count+=int(key in bonds)
                    yield ((x-left,y-top),(u-left,v-top)),bonds.get(key,1)
    assert count==len(bonds)


def run(data,path=None,layout=short,slow=False,full=False):
    vals=list(map(Q,data['weights']))
    counts,k,qbits,bonds,a,b=compile_instance(data['width'],data['height'],vals,Q(data['a']),Q(data['b']),layout,slow,full)
    exponent=(148 if slow else 36)*k
    size=2*(counts[0]-int(isqrt(counts[0]))) if full else len(bonds)
    print('vertices, marks, crossings, separation:',counts)
    print('edge count, subdivision exponents, x exponent:',size,qbits,k)
    print('denominator exponent:',exponent,'gap numerator bits:',(b-a).bit_length())
    H=sha256()
    def lines():
        yield f'{counts[0]} {size} {exponent} {a:x} {b:x}\n'
        for ((i,j),(u,v)),w in (padded(bonds) if full else bonds.items()):
            yield f'{i} {j} {u} {v} {w:x}\n'
    out=None
    if path:
        out=Path(path).open('xb')
    for line in lines():
        raw=line.encode('ascii')
        H.update(raw)
        if out:out.write(raw)
    if out:out.close()
    print('output SHA256:',H.hexdigest())


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--input',help='JSON signed-spin input (else a small example)')
    p.add_argument('--write',help='create a new output file (hex numerators)')
    p.add_argument("--full-square",action="store_true",help="include all sites and positive hoppings of the enclosing even-sided square")
    p.add_argument("--layout", choices=["short","review","design"],default="short")
    p.add_argument("--scale", choices=["I","II"],help="defaults to I for the long layouts, II for short")
    args=p.parse_args()
    scale=args.scale or ("II" if args.layout=="short" else "I")
    if args.layout=="short" and scale=="I":
        p.error("Scale I requires a 729-bond layout.")
    config={"short":short,"review":review,"design":design}[args.layout]
    demo=dict(width=2,height=2,weights=['-1/4','1/2','3/8','-1/8'],a='-1/2',b='-3/8')
    run(json.loads(Path(args.input).read_text()) if args.input else demo,args.write,config,scale=="I",args.full_square)
