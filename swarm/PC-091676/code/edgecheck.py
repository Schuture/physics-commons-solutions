"""Rigorous check for selected examples of extra shallow roots from a cut.
Default mode reads the stored binary64 instances. --create builds these
from numerical samples first. Proof decisions use Arb balls and fractions.
"""
from ensemble import draw,get_seed,np,OUT,Path
from ballcheck import ac,direct,ctx,arb,acb
from flint import acb_poly
from fractions import Fraction as F
from argparse import ArgumentParser
import json,time
ctx.threads=1
def check(x):
    if not x:raise ArithmeticError('check failed')

class Exact:
    def __init__(self,z,zet,y,L):
        n=len(z)
        prec=8*n+512
        self.L=arb(float(L))
        # ctx.prec >= 53 at entry, enough to input the exact binary64 length
        check(self.L.is_exact() and self.L>0)
        def factors(x):
            h=[]
            q=direct(z,zet,y,0.,x,prec,h)
            check(q is not None and q.is_finite() and q.rad()<arb('1e-20'))
            return h
        A,B=factors(-L/2),factors(L/2)
        ctx.prec=3*n+256
        nodes=list(map(ac,z))
        check(all(t.imag>arb(7)/10 for t in nodes))
        check(all(abs(t-u)>0 for j,t in enumerate(nodes) for u in nodes[:j]))
        check(arb(7)/2/self.L<arb(7)/10)
        def matrix(h,l,r):
            if r-l==1:
                z=nodes[l]
                c=acb(0,-2*z.imag)
                w=-z.conjugate()
                a,b,d=h[l]
                return (acb_poly([w+c*a,1]),acb_poly([c*b]),
                        acb_poly([c*b.conjugate()]),acb_poly([w+c*d,1]))
            m=(l+r)//2
            a,b,c,d=matrix(h,m,r)
            e,f,g,k=matrix(h,l,m)
            return a*e+b*g,a*f+b*k,c*e+d*g,c*f+d*k
        a,b,c,d=matrix(A,0,n)
        e,f,g,k=matrix(B,0,n)
        self.first=e*d;self.second=f*c
        def denominator(l,r):
            if r-l==1:
                t=nodes[l]
                return acb_poly([t*t.conjugate(),-2*t.real,1])
            m=(l+r)//2
            return denominator(l,m)*denominator(m,r)
        self.den=denominator(0,n)
    def __call__(self,t):
        # Scaled coordinate t = ell * spectral argument
        z=t/self.L
        a=(self.first(z)-(2j*t).exp()*self.second(z))/self.den(z)
        check(a.is_finite())
        return a

def ball(x):return arb(x.numerator)/x.denominator
def winding(exact,L):
    # Scaled rectangle with real width 2 ell. Homotopy to an integer polygon.
    unit=1<<48
    eps=F(1,1<<43)
    length=F.from_float(float(L))
    corners=[(-length,F(1,10)),(length,F(1,10)),(length,F(7,2)),(-length,F(7,2))]
    def vertex(x):
        v=exact(acb(*map(ball,x)))
        p=tuple(int(round(float(z.mid())*unit)) for z in (v.real,v.imag))
        check(abs(v-acb(*p)/unit)<ball(eps))
        return p
    def norm2(a):return a[0]**2+a[1]**2
    def sub(a,b):return a[0]-b[0],a[1]-b[1]
    def cross(p,q):return p[0]*q[1]-p[1]*q[0]
    def dist2(p,q):
        a=sub(q,p)
        h=norm2(a)
        s=-(a[0]*p[0]+a[1]*p[1])
        if s<=0:return F(norm2(p))
        if s>=h:return F(norm2(q))
        return F(cross(p,q)**2,h)
    def segment(x,y,p,q,depth=0):
        check(depth<48)
        # sup |a_xx| <= 4 in the scaled coordinate, hence deviation from
        # the chord <= (4/8) * length^2 throughout the segment.
        r=eps+norm2(sub(x,y))/2
        if dist2(p,q)>(unit*r)**2:
            if p[1]<=0<q[1] and cross(p,q)>0:return 1,1
            if q[1]<=0<p[1] and cross(p,q)<0:return -1,1
            return 0,1
        m=tuple((u+v)/2 for u,v in zip(x,y))
        t=vertex(m)
        u,b=segment(x,m,p,t,depth+1)
        v,c=segment(m,y,t,q,depth+1)
        return u+v,b+c
    c=0;size=0
    for j,x in enumerate(corners):
        y=corners[(j+1)%4]
        n,k=segment(x,y,vertex(x),vertex(y))
        c+=n;size+=k
    return c,size

def calc(exact,z):
    h=arb(1)/100000
    x=ac(z)*exact.L
    y=exact(x)
    derivative=(exact(x+h)-exact(x-h))/(2*h)
    return x,y,derivative

def locate(exact,initial):
    centers=[]
    for z in initial:
        for _ in range(4):
            x,y,d=calc(exact,z)
            v=(x-y/d)/exact.L
            z=complex(float(v.real.mid()),float(v.imag.mid()))
            if abs(y)<arb('1e-11'):break
        centers.append(z)
    return np.array(centers,complex)

def certify(exact,centers):
    r=arb(1)/1000000
    h=arb(1)/100000
    checked=[]
    for z in centers:
        x,y,d=calc(exact,z)
        check(abs(x.real)+r<exact.L and x.imag-r>arb(1)/10 and x.imag+r<arb(7)/2)
        check(all(abs(t-x)>2*r for t in checked))
        check(abs(y)+2*r*r<r*(abs(d)-4*h*h/3))
        checked.append(x)
    return len(checked)

def new(n):
    with np.load(OUT/f'edges_{n}.npz') as h:
        cuts=h['offsets']
        counts=[sum(h['predicted'][j:k]) for j,k in zip(cuts,cuts[1:])]
        i=int(np.argmax(counts[:32]))
        sl=slice(cuts[i],cuts[i+1])
        z0=h['z'][sl][h['keep'][sl]]
        L=float(h['l'][i])
    z,zet,data=draw(n,get_seed(n,i))
    return z,zet,data[1][0],L,z0,i

def run(n,create=False):
    path=OUT/f'edge_instance_{n}.npz'
    ctx.prec=160
    if create:
        z,zet,y,L,initial,i=new(n)
        a=Exact(z,zet,y,L)
        centers=locate(a,initial)
        np.savez(path,poles=z,zet=zet,positions=y,length=L,index=i,centers=centers)
    else:
        with np.load(path) as h:
            L=float(h['length']);i=int(h['index']);centers=h['centers']
            a=Exact(h['poles'],h['zet'],h['positions'],L)
    nroots=certify(a,centers)
    print('verified disjoint disks',n,i,nroots,flush=True)
    count,size=winding(a,L)
    print('verified winding',count,'polygon sides',size,flush=True)
    check(count==nroots and nroots>0)
    return dict(n=n,index=i,ell=L,certified_disks=nroots,scaled_radius='1/1000000',
                total_by_argument_principle=count,polygon_segments=size)

if __name__=='__main__':
    ap=ArgumentParser()
    ap.add_argument('--n',type=int,nargs='+',default=[128,512])
    ap.add_argument('--create',action='store_true')
    args=ap.parse_args()
    r=[]
    for n in args.n:r.append(run(n,args.create))
    print(json.dumps(r,indent=1))
    if args.create:
        with open(OUT/'edge_proof.json','w') as f:json.dump(r,f,indent=1)
