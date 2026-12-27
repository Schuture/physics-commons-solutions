"""Retain common Bernstein coordinates of several separate low inequalities."""
from fractions import Fraction as F
from math import lcm
from itertools import product
from radial import require
from known import low_values
from positive import make_legs

SCALE=10**20
DEGREE=9

def axes(domain):
    """All variables increase from their lower to upper limit, including 1/c."""
    require(len(domain) in (8,10) and all(0<a<b for a,b in zip(domain[::2],domain[1::2])),
            'positive joint box')
    if len(domain)==10:
        return (*domain[:8],1/domain[9],1/domain[8])
    return tuple(domain)


def degrees(domain):
    return (DEGREE,DEGREE,2,2)+((1,) if len(domain)==10 else ())


def coordinates(domain):
    v=axes(domain)
    return product(*[tuple(a+(b-a)*k/d for k in range(1+d))
                     for a,b,d in zip(v[::2],v[1::2],degrees(domain))])


def lower_controls(domain,I,E,W=None):
    """Positive rescaling and downward integer rounding of a lower polynomial."""
    V=axes(domain)
    require((W is not None)==(len(V)==10),'inverse charge term')
    require(len(I)==(1+DEGREE)**2 and len(E)==3 and all(len(q)==len(I) for q in E),'shape')
    if W is None:
        W=[(0,0)]*len(I)
        h=(F(0),)
    else:
        require(len(W)==len(I),'missing Ward controls')
        h=V[8:]
    D=lcm(*(x.denominator for x in V[4:8]))
    a,b,c,d=[int(x*D) for x in V[4:8]]
    B=lcm(*(x.denominator for x in h))
    hv=[int(x*B) for x in h]
    tc,uc=[2*a,a+b,2*b],[2*c,c+d,2*d]
    tq,uq=[a*a,a*b,b*b],[c*c,c*d,d*d]
    z=[]
    for i,(x,_),(y,_),(w,_),(r,_) in zip(I,*E,W):
        for j in range(3):
            for k in range(3):
                g=4*(D*D*i+x*tq[j]+w*uq[k])+y*tc[j]*uc[k]
                for p in hv:
                    z.append(g*B+4*D*D*r*p)
    m=max(map(abs,z)) or 1
    return tuple(p*SCALE//m for p in z)


def controls(row,domain):
    from paving import within,rectangle
    require(within(domain[:4],rectangle(row[:4])),'joint coverage')
    L,ke,ko,He,Ho,J=row[4]
    require(He and Ho and ko and any(a for q in row[5][1:] for a in q),'mixed row required')
    data=low_values(L,domain[:4],*make_legs(L,row[5]),ke,ko,False,
                    degree=DEGREE,ward=len(domain)==10)
    return lower_controls(domain,*data)


DEN=10**22


def prove(domain,claim,weights,grids):
    """Show d.v < b by checking b - d.v + sum(beta_i*lower_i)>0."""
    require(len(claim)==len(degrees(domain))+1,'direction size')
    require(len(weights)>0 and all(type(w)==int and w>0 for w in weights.values()),
            'positive multipliers')
    q=tuple(claim)
    rhs=q[-1]
    v=list(coordinates(domain))
    require(all(len(grids[k])==len(v) for k in weights),'size mismatch')
    smallest=None
    for j,a in enumerate(v):
        r=rhs-sum(w*x for w,x in zip(q[:-1],a))
        h=sum(w*grids[k][j] for k,w in weights.items())
        numerator=r.numerator*DEN*SCALE+h*r.denominator
        require(numerator>0,('combination failure',j))
        if smallest is None or numerator<smallest:smallest=numerator
    return smallest


def direction(i,b,domain):
    """An upper or lower limit with alternating indices. The c axis is reversed."""
    n=len(degrees(domain))
    require(0<=i<2*n and b>0,'axis limit')
    if i>=8:
        b=1/b
        i^=1
    s=F(1 if i%2 else -1)
    return tuple(s if j==i//2 else F(0) for j in range(n))+(s*b,)


def work(item):
    tag,row,domain=item
    return tag,controls(row,domain)


def identify(label):
    file,k=label
    return file.removesuffix('.json')+'_'+str(k)


class Combination:
    def __init__(self,p,name,box,ope,charge=(),bands=()):
        """Construct requests referring only to already scheduled spectral tests."""
        from atlas import GAP,FREE
        from paving import within
        import json
        from pathlib import Path
        current=p.box+p.bounds+(p.stress_limits or ())
        self.name=name
        data=json.loads((Path(__file__).parent/name).read_text())
        self.domain=tuple(map(F,data['domain']))
        self.limits=box+ope+charge
        require(self.limits==tuple(map(F,data['limits'])),'wrong projection target')
        axes(self.domain)
        axes(self.limits)
        require(len(self.limits)==len(self.domain) and
                ((p.threshold==GAP and len(self.domain)==10) or
                 (p.threshold==FREE and len(self.domain)==8)),'branch mismatch')
        require(len(current)==len(self.domain),'input size')
        for outer,inner in [(self.domain,current),(current,self.limits)]:
            require(all(a<=x<y<=b for a,b,x,y in zip(outer[::2],outer[1::2],
                    inner[::2],inner[1::2])),'nesting')
        self.bounds=[]
        for j,(old,new) in enumerate(zip(current,self.limits)):
            if old!=new:self.bounds.append((direction(j,new,self.domain),data['weights'][str(j)]))
        require(set(data['weights'])=={str(i) for i,(a,b) in enumerate(zip(current,self.limits))
                                        if a!=b},'target list')
        self.axis_count=len(self.bounds)
        expected=tuple(tuple(map(F,x)) for x in data.get('bands',[]))
        require(bands==expected,'wrong directions')
        factors=data.get('band_weights',[])
        require(len(factors)==2*len(bands),'missing pair')
        for j,item in enumerate(bands):
            *vec,a,b=item
            require(len(vec)==len(degrees(self.domain)) and a<b,'invalid affine band')
            self.bounds.append((tuple(-x for x in vec)+(-a,),factors[2*j]))
            self.bounds.append((tuple(vec)+(b,),factors[2*j+1]))
        p.bands=bands
        self.names=set(k for _,w in self.bounds for k in w)
        require(self.names,'no rows')
        found={}
        for label,(row,mode,_,gap) in p.jobs[p.start:]:
            k=identify(label)
            if k not in self.names:continue
            require(gap==p.threshold and k not in found,'ambiguous joint row')
            require(within(self.domain[:4],tuple(map(F,row[:4]))),'joint region')
            found[k]=row
        require(self.names==set(found),'no prior sign tests')
        self.tasks=[((name,k),row,self.domain) for k,row in found.items()]
        p.box,p.bounds=box,ope
        if charge:p.stress_limits=charge
        p.combination=self

    def check(self,results):
        grids={k:results[self.name,k] for k in self.names}
        for q,weights in self.bounds:
            prove(self.domain,q,weights,grids)
        print('PASS',self.name,'axis bounds',self.axis_count,
              'extra affine bounds',len(self.bounds)-self.axis_count,'from',len(grids),'rows',flush=True)
