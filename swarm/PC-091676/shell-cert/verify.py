"""Ball arithmetic proof of a finite, all-free-null transport signal.
The only input to the mathematical decision is a table of integers.
See README.md for the derivation. Requires python-flint 0.9.
"""
from pathlib import Path
from flint import arb,acb,ctx,arb_mat
import gzip,argparse
from math import comb
from functools import lru_cache
ctx.prec=144
ctx.threads=1
def check(ok):
    if not ok:raise ArithmeticError('unverified inequality')
def rat(x,y):return arb(x)/y
ZERO,ONE=arb(0),arb(1)
a=rat(3,10)
lo=(ZERO,rat(3,5))
span=rat(2,5)
base=[rat(39,400)]*2+[rat(21,400)]*2
coef=[rat(x,1000) for x in (-94,94,47,-47)]
rhomax=[x+abs(y) for x,y in zip(base,coef)]
masses=[5*x for x in base]
def height(i):return 1+i//2
# w is the density in radius r and normalized angle on the unit disk.
inner=rat(4,25)
q=rat(9,25)
cw=60/(1-q)**5
poly=[{1:6/inner,3:-12/inner**2,5:6/inner**3},
      {1:cw*q*q,3:-2*cw*q*(1+q),5:cw*(1+4*q+q*q),7:-2*cw*(1+q),9:cw}]
W=[6/inner,60/(1-q)/16] # sup w(r)/r
def normmax(values):return max(x.abs_upper() for x in values)
def specsum(row,power=0):
    return sum((x.abs_upper()*(m**power) for m,x in enumerate(row)),ZERO).upper()

def elementary(r,pow1,logarithm):
    # primitive at r of r**(pow1-1) [times log r when requested]
    if r.is_zero():
        check(pow1>0)
        return ZERO
    if pow1==0:
        check(not logarithm)
        return r.log()
    v=r**pow1/pow1
    return v*(r.log()-ONE/pow1) if logarithm else v

@lru_cache(None)
def rule(j,m,logarithm,n):
    # Spline endpoint weights on successive radial panels for w(r)*r**m
    # times 1 or log(r). A divergent first panel is never used.
    rows=[]
    w=poly[j]
    h=span/n
    def moment(r,p):
        return sum((f*elementary(r,p+k+1,logarithm) for k,f in w.items()),ZERO)
    for l in range(n):
        if not j and m<0 and l==0:
            rows.append(None);continue
        x,y=lo[j]+h*l,lo[j]+h*(l+1)
        c=moment(y,m)-moment(x,m)
        d=moment(y,m+1)-moment(x,m+1)
        rows.append(((y*c-d)/h,(d-x*c)/h))
    return rows

class Radial:
    def __init__(self,j,rows):
        n=len(rows)-1
        self.n=n
        self.j=j
        self.lo=lo[j];self.h=span/n
        self.r=[self.lo+self.h*l for l in range(n+1)]
        self.cap=specsum([normmax(c) for c in zip(*rows)])
        self.mass=[]
        self.pref=[];self.suff=[]
        self.rad2=ZERO
        self.ang2=ZERO
        for m,col in enumerate(zip(*rows)):
            if not j and m:check(col[0].is_zero())
            pos=rule(j,m,False,n)
            neg=rule(j,-m,m==0,n)
            A=[acb(0)]
            B=[acb(0)]*(n+1)
            for l,(b,c) in enumerate(pos):
                A.append(A[-1]+b*col[l]+c*col[l+1])
            for l in range(n-1,-1,-1):
                if neg[l] is None:continue
                b,c=neg[l];B[l]=B[l+1]+b*col[l]+c*col[l+1]
            self.mass.append(A[-1].conjugate()/(2 if m else 1))
            self.pref.append(A);self.suff.append(B)
            U=normmax(col)
            if m==0:
                self.rad2+=rat(3,2)*W[j]*U
            else:
                cost=ZERO
                for l,terms in enumerate(rule(j,-2,False,n)):
                    if terms is None:
                        # |p_m(t)|=|p_m(h)| t/h, and w(t)<=W t on (0,h)
                        cost+=W[j]*col[1].abs_upper()
                    else:
                        cost+=sum(terms)*max(col[l].abs_upper(),col[l+1].abs_upper())
                self.rad2+=W[j]*U+rat(m+1,2)*cost
                self.ang2+=rat(m,2)*U
        # Uniform second derivative bounds for the direct log potential
        self.rad2=self.rad2.upper();self.ang2=self.ang2.upper()
    def direct(self,j,l):
        # Same height, receiving radial type j and knot l.
        r=lo[j]+self.h*l
        center=(not j and not l)
        out=[]
        for m,(A,B) in enumerate(zip(self.pref,self.suff)):
            x,y=(A[l],B[l]) if j==self.j else ((A[-1],acb(0)) if j else (acb(0),B[0]))
            if m==0:
                out.append((y if center else x*r.log()+y)+self.mass[0]*a.log())
            elif center:out.append(acb(0))
            else:
                h=r**m
                out.append(-(x/h+y*h)/(2*m))
        return out

def exterior(mass,offset,image,J):
    # Log potential from another height or an image at r e^{i theta}.
    d=acb(0,offset)
    check(abs(offset)>=1)
    h=a/d
    z=[acb(0)]+[(v.conjugate() if image else v)*h**m/m for m,v in enumerate(mass) if m]
    ext=[mass[0]*arb(abs(offset)).log()-sum(z)]
    for k in range(1,J+1):
        ext.append(-(-h)**k*(mass[0]/k+sum(x*comb(m+k-1,k) for m,x in enumerate(z[1:],1))))
    return ext

def addrow(out,other,sgn=1):
    for i,x in enumerate(other):out[i]+=sgn*x

def combine(f,i,J):
    # Fourier coefficients on the receiving patch i at every knot.
    h=height(i)
    M=max(J,max(len(x.mass)-1 for x in f))
    n=f[0].n
    row=[acb(0)]*(M+1)
    tail=ZERO
    for j,F in enumerate(f):
        addrow(row,exterior(F.mass,h+height(j),True,J))
        tail+=F.cap
        if height(j)!=h:
            addrow(row,exterior(F.mass,h-height(j),False,J),-1)
            tail+=F.cap
    out=[]
    for l in range(n+1):
        r=f[i].r[l]
        p=[row[0]]+[v*r**m for m,v in enumerate(row[1:],1)]
        for j,F in enumerate(f):
            if height(j)==h:addrow(p,F.direct(i%2,l),-1)
        out.append(p)
    q=rat(3,7)
    return out,(tail*q**(J+1)/((J+1)*(1-q))).upper()

# Exact integrated radial Green means and a uniform filling bound
def log_in(r):
    # log radius potential at physical radius r; caller specifies comparison
    R=rat(3,25)
    t=((r/R)**2).min(ONE)
    return r.max(R).log()+3*(t-1)/2-3*(t*t-1)/4+(t**3-1)/6

def cap_bound(H,x,y):
    # x,y lower/upper physical radii in the receiving disk. Both source
    # bands have smaller Green mean than the inner one, at a common center.
    self=(2*H+y).log()-log_in(x)
    other=((3+y)/(1-y)).log()
    G=[self if height(j)==H else other for j in range(4)]
    hi=(sum(a*b for a,b in zip(G,base))/(H-y)).upper()
    check(hi<rat(9,10))
    return hi,G

def bump(U,flat):
    # Integral of the cap of width 1/2, constant on [-flat,flat].
    x=abs(U)
    y=(2*(x-flat)).min(ONE).max(ZERO)
    r=x.min(flat)+y*(1-y**3*(rat(5,2)-y*(3-y)))/2
    if U>0:return flat+rat(1,4)+r
    if U<0:return flat+rat(1,4)-r
    return flat+rat(1,4)+arb(0,r.abs_upper())

def rho(U,sign):
    g=bump(U,rat(9,4))
    d=sign*(bump(U,rat(1,4))-(bump(U-rat(3,2),rat(1,4))+bump(U+rat(3,2),rat(1,4)))/2)
    return [x*g+y*d for x,y in zip(base,coef)]

def derivative_cost(i,l,U,P,F,G,angular):
    j=i%2;H=height(i);n=F[i].n
    rtop=F[i].r[l+1]
    radius=a*rtop
    L=radius if angular else a
    L2=radius if angular else ZERO
    eta=H+radius
    def rowcost(A,k):return max(specsum(A[l],k),specsum(A[l+1],k))
    U0=rowcost(U,0)
    U1=rowcost(U,1) if angular else specsum([s-t for s,t in zip(U[l],U[l+1])])/F[i].h
    U2=rowcost(U,2) if angular else ZERO
    P2=rowcost(P,2) if angular else ZERO
    curv=U2+rat(15,4)*U1**2
    e=P2+rhomax[i]*curv
    Q=L2*(U0+6*radius+rat(1,2))+2*L*(U1+6*L)+eta*(U2+6*L2)
    for k,f in enumerate(F):
        u=H+height(k)-radius
        v=u-a*f.r[-1]
        dG=L/u;ddG=L2/u+(L/u)**2
        ddF=f.cap*(L2/v+(L/v)**2)
        if H==height(k):
            if angular:ddF+=f.ang2
            else:
                dG+=(W[k%2]/2).sqrt()
                ddG+=rat(3,2)*W[k%2]
                ddF+=f.rad2
        else:
            u=1-radius
            v=u-a*f.r[-1]
            dG+=L/u;ddG+=L2/u+(L/u)**2
            ddF+=f.cap*(L2/v+(L/v)**2)
        Q+=ddF+ddG*masses[k]+rhomax[k]*(2*dG*U1+G[k]*curv)
    return e.upper(),Q.upper()

class Fourier:
    def __init__(self,M,nt):
        self.M=M;self.nt=nt
        nodes=[rat(2*k,nt).sin_cos_pi() for k in range(nt)]
        self.Y=[p[0] for p in nodes]
        self.X=[p[1] for p in nodes]
        self.basis=arb_mat([[self.X[m*k%nt] for k in range(nt)] for m in range(M+1)]+
                       [[-self.Y[m*k%nt] for k in range(nt)] for m in range(1,M+1)])
    def apply(self,table):
        def row(q):
            x=list(q)+[acb(0)]*(self.M+1-len(q))
            return [y.real for y in x]+[y.imag for y in x[1:]]
        return arb_mat([row(q) for q in table])*self.basis

def load(file):
    with gzip.open(file,'rt') as f:
        n,M,scale=map(int,f.readline().split())
        check(n>0 and M>=1 and scale>0)
        def read(i):
            rows=[]
            for l in range(n+1):
                a=list(map(int,f.readline().split()))
                check(len(a)==2*(M+1) and not a[1])
                if i%2==0 and l==0:check(not any(a[1:]))
                rows.append([acb(rat(x,scale),rat(y,scale)) for x,y in zip(a[::2],a[1::2])])
            return rows
        trials=[[(read(i),read(i)) for i in range(4)] for j in range(2)]
        check(f.read().strip()=='')
    return n,M,trials

def rounded(x,scale=10**8):
    # integer floor,ceil with final comparisons in ball arithmetic
    y=x*scale
    l=int(y.lower().floor().unique_fmpz())-1
    u=int(y.upper().ceil().unique_fmpz())+1
    check(y>l and y<u)
    return l,u

def panel_error(i,sign,U,P,F,uniform,J,basis):
    n=F[i].n;nt=basis.nt;H=height(i)
    combined,tail=combine(F,i,J)
    Ug=basis.apply(U);Pg=basis.apply(P);potential=basis.apply(combined)
    # Corner residuals averaged over the angular grid. The direct
    # same-height uniform log potential is independent of theta.
    errors=[]
    for l,r in enumerate(F[i].r):
        direct=[f.direct(i%2,l)[0].real for f in uniform]
        sr=sq=ZERO
        for t in range(nt):
            x=a*r*basis.X[t]
            y=H+a*r*basis.Y[t]
            D=3-H
            x2=x*x
            image=(x2+(y+H)**2).log()/2
            other=((x2+(y+D)**2)/(x2+(y-D)**2)).log()/2
            g=[image-direct[j%2] if height(j)==H else other for j in range(4)]
            u=Ug[l,t]
            F0=rho(u,sign)
            Q=y*(u-6*x-rat(1,2))+potential[l,t]-sum(v*h for v,h in zip(F0,g))
            sr+=(Pg[l,t]-F0[i]).abs_upper()
            sq+=Q.abs_upper()
        errors.append(((sr/nt).upper(),(sq/nt+tail).upper()))
    h=F[i].h
    k=2*arb.pi()/nt
    err=er=ea=en=ZERO
    fill=ZERO
    for l,terms in enumerate(rule(i%2,0,False,n)):
        weight=sum(terms)
        check(weight>0)
        x,y=F[i].r[l:l+2]
        bound,G=cap_bound(H,a*x,a*y)
        fill=fill.max(bound)
        inv=rhomax[i]/(1-bound)
        eta=H+a*y
        er2,qr2=derivative_cost(i,l,U,P,F,G,False)
        et2,qt2=derivative_cost(i,l,U,P,F,G,True)
        er+=weight*(eta*er2+inv*qr2)*h*h/8
        ea+=weight*(eta*et2+inv*qt2)*k*k/8
        en+=weight*(eta*max(errors[l][0],errors[l+1][0])+inv*max(errors[l][1],errors[l+1][1]))
    err=(er+ea+en).upper()
    print('  patch',i,'Kf upper',rounded(fill)[1],'weighted error upper at knots, radial, angular',
          *[rounded(v)[1] for v in (en,er,ea)],flush=True)
    return err

def verify(file,nt):
    n,M,trials=load(file)
    J=36
    print('All bounds in units 1/100000000. Knots',n+1,'modes',M+1,
          'angular grid',nt,'exterior order',J,'precision',ctx.prec,flush=True)
    check(nt>=16)
    basis=Fourier(max(J,M),nt)
    uniform=[Radial(t,[[acb(1)] for _ in range(n+1)]) for t in (0,1)]
    signal=core=ZERO
    for sign,table in zip((1,-1),trials):
        print('sign',sign,flush=True)
        F=[Radial(i%2,P) for i,(U,P) in enumerate(table)]
        err=sum(panel_error(i,sign,U,P,F,uniform,J,basis) for i,(U,P) in enumerate(table))
        mass=sum(height(i)*f.mass[0].real+a*f.mass[1].imag for i,f in enumerate(F))
        sig=mass+arb(0,err)
        low=F[0].mass[0].real+arb(0,(err/rat(7,10)).upper())
        print(' weighted CDF',*rounded(sig),'core CDF',*rounded(low),flush=True)
        signal+=sign*8*sig
        core-=sign*2*low
    print('central intensity difference A-B',*rounded(signal))
    print('height-one inner difference B-A',*rounded(core))
    check(signal>rat(15,100) and signal<rat(36,100))
    check(core>rat(3,100) and core<rat(12,100))
    print('PASS')

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--table',type=Path,default=Path(__file__).with_name('trial.gz'))
    ap.add_argument('--nt',type=int,default=1024)
    args=ap.parse_args()
    verify(args.table,args.nt)
