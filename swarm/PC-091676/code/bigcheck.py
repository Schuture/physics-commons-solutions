"""Rigorous large-cell measurements. Exact inputs are binary64 arrays.
The design mode supplies trial orientations. Verification accepts any signs
that pass the residual checks. Every pole enters the error bounds.
"""
from paircheck import (OUT,ac,acb,arb,ctx,check,tight,np,draw,get_seed,TF,M,
                       time,argparse,json,CENTERS)
from flint import acb_mat
from fractions import Fraction
from math import prod
ctx.threads=1
JU=acb(0,1)
DEG=192
THRESH=200
NEAR=1_000_000_000
R0=Fraction(1,5)
RM=Fraction(49,200)
R1=Fraction(29,100)
TESTS=[(j,t,x) for j in (0,1) for t in (0,1) for x in (-1,0,1)]

def rat(v):return arb(v.numerator)/v.denominator
def msg(*v):print(*v,time.strftime('%T'),flush=True)
def trial(n,idx):
    z,r,data=draw(n,get_seed(n,idx))
    L=n/M
    y=np.stack([data[s][0] for s in (1,-1)])
    g=np.empty((n,n))
    for i in range(0,n,128):
        w=z[i:i+128,None]
        a=abs(z-w)
        a[np.arange(len(w)),np.arange(i,i+len(w))]=1.
        g[i:i+128]=np.log(abs(w-z.conj())/a)
    np.fill_diagonal(g,0.)
    signs=[]
    for j,t,x in TESTS:
        h=2*z.imag*(x*L+4*z.real*t*TF*L-y[j])-np.log(abs(r))
        s=np.where(h>0,1.,-1.)
        d=h-g@s
        for it in range(30*n):
            b=s*d
            i=b.argmin()
            if b[i]>-1.e-6:break
            s[i]*=-1;d-=2*s[i]*g[i]
        check((s*d).min()>-1.e-5)
        signs.append(s.astype(np.int8))
    return dict(poles=z,zeta=r,y=y,L=L,signs=np.array(signs))
def norm2(z):return z.real*z.real+z.imag*z.imag
def tree(f):
    while len(f)>1:f=[f[j]*f[j+1] for j in range(0,len(f)-1,2)]+(f[-1:] if len(f)%2 else [])
    return f[0] if f else acb(1)
def absmat(A):
    return max(sum(a.abs_upper() for a in row).upper() for row in A.tolist())

class Input:
    def __init__(self,values):
        ctx.prec=DEG
        self.z=list(map(ac,values['poles']))
        self.zeta=list(map(ac,values['zeta']))
        self.y=[[arb(float(x)) for x in w] for w in values['y']]
        self.s=values['signs']
        self.L=arb(float(values['L']))
        self.n=n=len(self.z)
        check(self.L>0 and self.L.is_exact())
        check(n>=1 and len(self.zeta)==n and len(self.y)==2 and all(len(q)==n for q in self.y))
        check(all(a.imag>arb(3)/4 and a.imag<arb(5)/4 and a.is_finite() and a.is_exact() for a in self.z))
        check(all(abs(a)>0 and a.is_finite() and a.is_exact() for a in self.zeta))
        check(all(a.is_finite() and a.is_exact() for q in self.y for a in q))
        check(self.s.shape==(len(TESTS),n) and ((self.s==1)|(self.s==-1)).all())
        by={}
        for j,t in enumerate(self.s.T):by.setdefault(tuple(t),[]).append(j)
        self.groups=[([int(j) for j in a],b) for a,b in by.items()]
        msg('groups',len(self.groups))
    def real_shifts(self):
        """Check mutual separation, classify margins and evaluate real shifts.
        Combine labels having the same vector of signs across all cuts.
        """
        ctx.prec=112
        n=self.n
        X=[v.real for v in self.z];Y=[v.imag for v in self.z]
        den=arb(1)/NEAR**2
        active=[[] for _ in TESTS]
        self.d=[[] for _ in TESTS]
        for i,(x,h) in enumerate(zip(X,Y)):
            terms=[]
            hy=4*h
            for pat,group in self.groups:
                f=arb(1)
                for j in group:
                    if j==i:continue
                    dx=x-X[j];dy=h-Y[j]
                    a=dx*dx+dy*dy
                    check(a>den)
                    f*=a/(a+hy*Y[j])
                check(f>0)
                terms.append(f.log()/2)
            norm=abs(self.zeta[i]).log()
            for u,(j,t,r) in enumerate(TESTS):
                shift=sum(b*pat[u] for b,(pat,_) in zip(terms,self.groups))
                v=(2*h*((r+2*t*x)*self.L-self.y[j][i])-norm+shift)*int(self.s[u,i])
                check(v.is_finite() and v>-1)
                self.d[u].append(v)
                if not v>THRESH:active[u].append(i)
            if (i+1)%1024==0:msg('real',i+1)
        self.active=active
        ctx.prec=DEG
        msg('active',list(map(len,active)))
    def residues(self):
        """Balanced complex products avoid exponential loss to rectangular
        interval wrapping. Evaluate only the active log ratios as complex data.
        """
        ctx.prec=DEG
        self.res=[{} for _ in TESTS]
        rev={}
        for u,ids in enumerate(self.active):
            for i in ids:rev.setdefault(i,[]).append(u)
        Z=self.z
        conj=[v.conjugate() for v in Z]
        for n,(i,us) in enumerate(rev.items()):
            z=Z[i]
            parts=[tree([(z-Z[j])/(z-conj[j]) for j in group if j!=i]) for _,group in self.groups]
            for u in us:
                j,t,r=TESTS[u]
                a=prod((w if p[u]>0 else 1/w) for w,(p,_) in zip(parts,self.groups))
                v=(-2*JU*z*self.L*(r+z*t)-2*z.imag*self.y[j][i]).exp()/self.zeta[i]
                h=a*v
                c=-2*JU*z.imag*((1/h) if self.s[u,i]>0 else h.conjugate())
                check(c.is_finite() and abs(c)>0 and c.rad()<abs(c)*arb('1e-20'))
                self.res[u][i]=c
            if (n+1)%256==0:msg('complex',n+1,len(rev))
        msg('products',len(rev))
    def disks(self):
        gap=[]
        for c in CENTERS:
            d=[abs(z-c) for z in self.z]
            check(all(x<rat(R0) or x>rat(R1) for x in d))
            gap.append(min(((rat(R0)-x) if x<rat(R0) else (x-rat(R1))).lower() for x in d))
        self.gap=min(gap)
        check(self.gap>arb(1)/100000000)
        msg('annular separation',float(self.gap))

class Boundary:
    def __init__(self,data,u):
        n=data.n
        ids=data.active[u]
        s=data.s[u]
        k=len(ids)
        check(k>0)
        alpha=[data.z[i] if s[i]>0 else data.z[i].conjugate() for i in ids]
        def root(q):return q.sqrt() if not q.real<0 else JU*(-q).sqrt()
        c=[root(data.res[u][i]) for i in ids]
        check(all(x.is_finite() and abs(x)<3 for x in c))
        y=acb_mat([[x] for x in c])
        B=acb_mat([[e*f.conjugate()/(a-b.conjugate()) for f,b in zip(c,alpha)] for e,a in zip(c,alpha)])
        S=B*B.conjugate()
        for j in range(k):S[j,j]+=1
        J=S.inv()
        inv=(1+(1+absmat(B))**2*absmat(J)).upper()
        r1=-(J*(B*y.conjugate()))
        r2=J*y
        v1=y.conjugate()+B.conjugate()*r1
        v2=B.conjugate()*r2
        norm=max(absmat(a) for a in [r1,r2,v1,v2])
        small=2*arb(-THRESH//2).exp()
        err=n*3*small*NEAR
        check(inv*err<arb(1)/2)
        delta=inv*(small+norm*err)/(1-inv*err)
        tail=3*n*delta
        check(tail.is_finite() and tail<arb('1e-14'))
        residues=[(a,b*r1[j,0],b*r2[j,0]) for j,(a,b) in enumerate(zip(alpha,c))]
        self.total_res=(sum(abs(f)+abs(g) for z,f,g in residues)+tail).upper()
        # E_11(z)=1+sum f_i/(z-alpha_i). Its first Laurent coefficient
        # plus that of B_+ is the first coefficient of D_11.
        self.charge=(4*sum(z.imag for i,z in enumerate(data.z) if s[i]>0)
                     -2*sum(f.imag for z,f,g in residues)+arb(0,2*tail))
        check(self.charge.rad()<arb('1e-11'))
        self.q=-2*JU*sum(g.conjugate() for z,f,g in residues)+acb(arb(0,2*tail),arb(0,2*tail))
        # Keep only the larger residues for contour evaluation; charge above
        # used the complete active system.
        self.r=[]
        for z,f,g in residues:
            if abs(f)<arb('1e-26'):tail+=abs(f)
            else:self.r.append((z,f))
        self.eps=(tail/data.gap).upper()
        self.M=(1+self.total_res/data.gap).upper()
        self.diagnostic=[k,len(self.r),float(inv),float(self.eps)]
        msg('solved',TESTS[u],self.diagnostic)
    def winding(self,c,radius,channel):
        # Angular parameters in turns. Work in the reflected pole list for 22.
        rr=self.r if channel==1 else [(z.conjugate(),f.conjugate()) for z,f in self.r]
        r=rat(radius)
        pi=arb.pi()
        def zeta(frac):return c+r*(2*JU*pi*rat(frac)).exp()
        def evaluate(z):
            v=1+sum(f/(z-a) for a,f in rr)
            # In the empty sum case force an acb value as well
            return acb(v)+acb(arb(0,self.eps),arb(0,self.eps))
        zero=Fraction(0);one=Fraction(1)
        f0=evaluate(zeta(zero))
        def visit(p,q,x,y,depth):
            if depth>90:raise ArithmeticError('unable to resolve contour')
            m=(p+q)/2
            z=zeta(m)
            rad=pi*r*rat(q-p)
            val=acb(1)
            err=self.eps
            for a,f in rr:
                w=z-a
                d=abs(w)
                if not d>rad:break
                v=f/w
                val+=v
                err+=abs(v)*rad/(d-rad)
            else:
                lower=(abs(val)-err).lower()
                if lower>0:
                    angle=(y/x).arg()
                    if angle.is_finite() and abs(angle)<pi:
                        return angle,lower,1
            t=evaluate(z)
            a,b,g=visit(p,m,x,t,depth+1)
            d,e,h=visit(m,q,t,y,depth+1)
            return a+d,min(b,e),g+h
        theta,low,steps=visit(zero,one,f0,f0,0)
        n=(theta/(2*pi)).unique_fmpz()
        check(n is not None and low>0)
        return int(n),low,steps


def propagation_bound(c,data,delta,split):
    # Upper bound on positive Green terms over every point of the
    # whole test annulus, using angular and radial cells.
    upper=None
    a=rat(R0);b=rat(R1)
    zplus=[(z,abs(z-c)) for z,d in zip(data.z,delta) if d>0]
    for i in range(split):
        ang=JU*arb.pi()*(2*i+1)/split
        e=ang.exp()
        # For a trial of one sector, also allow a crude enclosing disk.
        sub=1 if split==1 else (2 if split<=16 else 4)
        for j in range(sub):
            inner=a+(b-a)*j/sub
            outer=a+(b-a)*(j+1)/sub
            if split==1:
                mid=c;pad=b
            else:
                mid=c+e*(inner+outer)/2
                pad=(outer-inner)/2+arb.pi()*outer/split
            eta=max((1-outer).lower(),(mid.imag-pad).lower())
            q=arb(1)
            for z,d in zplus:
                near=((inner-d) if d<a else (d-outer)).lower()
                dis=max(near,(abs(mid-z)-pad).lower())
                check(dis>0)
                q*=(abs(mid-z.conjugate())+pad)/dis
            gap=(eta*data.L-q.log()).lower()
            if upper is None or gap<upper:upper=gap
    return upper

def population(c,data,delta,A,B):
    gap=arb(-1)
    for split in (1,12,32,64):
        gap=propagation_bound(c,data,delta,split)
        if gap>60:break
    check(gap>20)
    count=sum(int(s) for s,z in zip(delta,data.z) if abs(z-c)<rat(R0))
    diagnostics=[]
    def hard(r):
        wa,a,sa=A.winding(c,r,2)
        wb,b,sb=B.winding(c,r,1)
        safety=(2*gap+(a*b).log()-(A.M*B.M).log()).lower()
        check(safety>0)
        num=count+wa+wb
        check(num>=0)
        diagnostics.append((float(safety),sa+sb))
        return num
    # Integrate the monotone closed-disk counting function against d log r.
    def integral(r,t,ar,at,depth=0):
        check(ar<=at)
        if ar==at or depth>=34:
            return (rat(t/r)).log()*arb(ar).union(arb(at))
        mid=(r+t)/2
        am=hard(mid)
        return integral(r,mid,ar,am,depth+1)+integral(mid,t,am,at,depth+1)
    low,center,high=[hard(r) for r in [R0,RM,R1]]
    value=(integral(R0,RM,low,center)+integral(RM,R1,center,high))/rat(R1/R0).log()
    val=tight(value/data.L)
    return [low,center,high],val,[len(diagnostics),min(a for a,b in diagnostics),max(b for a,b in diagnostics)]

def verify(values,partial=False,backend=Input):
    d=backend(values)
    d.disks()
    d.real_shifts()
    d.residues()
    pool=[Boundary(d,u) for u in range(len(TESTS))]
    if partial:return
    hard=[];measure=[];diag=[]
    for a in range(0,len(pool),3):
        for j in (a,a+1):
            A,B=pool[j],pool[j+1]
            delta=(d.s[j+1]-d.s[j])//2
            tests=[population(c,d,delta,A,B) for c in CENTERS]
            num=[u[0] for u in tests]
            w=[u[1] for u in tests]
            x=tight((B.charge-A.charge)/d.L)
            hard.append(num);measure.append(w+[x]);diag.append([u[2] for u in tests])
            msg('test',TESTS[j],num,w,x)
    hard=np.array(hard).reshape(2,2,2,3,3)
    m=np.array(measure).reshape(2,2,2,4)
    num=hard[:,:,:, :,1]
    k=(num[0,:,0,2]-num[0,:,1,0])-(num[1,:,0,2]-num[1,:,1,0])
    msg('hard numerator',k,'min log margin',np.min(np.array(diag)[...,1]))
    ans=dict(n=d.n,charges=m.tolist(),counts=hard.tolist(),details=diag,
      solves=[h.diagnostic for h in pool],hard_numerator=k.tolist(),q0=[[tight(h.q.real),tight(h.q.imag)] for h in pool])
    return ans

def types(n,d):
    check(d['poles'].shape==(n,) and d['zeta'].shape==(n,) and d['y'].shape==(2,n))
    check(d['poles'].dtype==d['zeta'].dtype==np.dtype('complex128') and
          d['y'].dtype==d['L'].dtype==np.dtype('float64') and d['signs'].dtype==np.dtype('int8'))

def run(n,i,args):
    file=OUT/f'big_input_{n}_{i}.npz'
    if args.design:
        v=trial(n,i);np.savez_compressed(file,**v)
    with np.load(file) as f:d=dict(f)
    types(n,d)
    ans=verify(d,args.partial)
    if args.partial:return
    output=OUT/f'big_proof_{n}_{i}.json'
    if args.record:
        with open(output,'w') as f:json.dump(ans,f,indent=1)
    else:
        with open(output) as f:old=json.load(f)
        for key in ('n','counts','hard_numerator'):check(old[key]==ans[key])
        for key in ('charges','q0'):
            check(np.shape(old[key])==np.shape(ans[key]))
            for a,b in zip(np.ravel(old[key]),np.ravel(ans[key])):
                check(abs(arb(float(a))-arb(float(b)))<arb('4e-11'))
        msg('PASS',n,i,'all counts, integrated tests/length and point values')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',nargs='+',type=int,default=[4096])
    p.add_argument('--i',type=int,default=0)
    p.add_argument('--design',action='store_true')
    p.add_argument('--record',action='store_true')
    p.add_argument('--partial',action='store_true')
    args=p.parse_args()
    for n in args.n:run(n,args.i,args)

