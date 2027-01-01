"""Verify a compact, piecewise linear pair with exactly prescribed soliton
data by Newton contraction. No floating point design code enters the proof.
Only inputs are dyadic values, integer indices and optional dyadic corrections.
"""
import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):os.environ[v]="1"
from pathlib import Path
import argparse, json, time, math
import numpy as np
from flint import arb, acb, arb_mat, acb_mat, ctx

ctx.threads=1
ctx.prec=288
OUT=Path(__file__).resolve().parents[1]/'results'
I=acb(0,1)
def check(c):
    if not c:raise ArithmeticError("certificate not established")
def ac(z):
    w=acb(float(z.real),float(z.imag))
    check(w.is_finite() and w.is_exact())
    return w
def norm(a):
    return max(sum(abs(v).upper() for v in row).upper() for row in a.tolist())
def power(x):
    # A display number, explicitly checked against the bound.
    if not x>0: return None
    b=int(float(x.upper().log().mid()/arb(2).log().mid()))+2
    check(x<arb(2)**b)
    return b
def pad(w):
    a=acb(arb(0,w),arb(0,w))
    return acb_mat([[a,a],[a,a]])
def gen(p,q):return acb_mat([[p,q],[-q.conjugate(),-p]])
def rev(t):return acb_mat([[t[1,1],-t[0,1]],[-t[1,0],t[0,0]]])
E=acb_mat([[1,0],[0,1]])
Z=acb_mat([[0,0],[0,0]])
DEG=72
R=arb(2)**(-80)
RAD=R/2
BITS=220
INVS=[1/arb(j) for j in range(1,DEG+1)]
def step(z,a,b,h,co,left,n):
    # Transfer for a single segment and derivatives in selected coordinates.
    # co is a list of (variable number, endpoint number, perturbation direction).
    P=gen(-I*z*h,h*a)
    Q=gen(0,h*(b-a))
    extra=1 if co or n<64 else 0
    A=h*(abs(z)+abs(a)+extra)
    B=h*(abs(b-a)+extra)
    # At larger n, choose a shorter power series if it certifies the error.
    deg=DEG
    rad=arb(13)
    if n>=64:
        a0,b0=float(A),float(B)
        k,x=min((((144+a0*j+b0*j*j/2)/math.log(j)),j) for j in (15,20,25,35,50,90,160,260,420))
        if k<DEG:deg=math.ceil(k);rad=arb(x)
    err=((A*rad+B*rad**2/2).exp()/rad**(deg+1)).upper()
    check(0<deg<=DEG and rad>1 and err<arb('1e-48'))
    enclosure=pad(err)
    v,w,acc=E,Z,E
    ds=[(k,gen(0,h*u if j==0 else 0),gen(0,-h*u if j==0 else h*u))
        for k,j,u in co]
    deriv={k:(Z,Z,Z) for k,_,_ in ds}
    for iv in INVS[:deg]:
        for k,DP,DQ in ds:
            x,y,s=deriv[k]
            r=(P*x+Q*y+DP*v+DQ*w)*iv
            deriv[k]=(r,x,s+r)
        t=(P*v+Q*w)*iv
        v,w,acc=t,v,acc+t
    A0=acc+enclosure
    d={k:s+enclosure for k,(_,_,s) in deriv.items()}
    if not left:
        A0=rev(A0)
        d={k:rev(a) for k,a in d.items()}
    if co:
        e=(h*(abs(z)+max(abs(a).upper(),abs(b).upper())+2)).exp().upper()
        # Sum of coefficient norms of degree 1 and weighted sum from degree 2.
        c1=(e*(2*h)).upper()
        c2=(e*(2*h)**2).upper()
    else:c1=c2=arb(0)
    return A0,norm(A0),d,c1,c2

def product(b,a):
    # b followed in the formula by a, so that a acts first.
    B,v,db,f,g=b
    A,w,da,k,l=a
    M=B*A
    d={i:B*t for i,t in da.items()}
    for i,t in db.items():
        m=t*A
        d[i]=d[i]+m if i in d else m
    return M,norm(M),d,(v*k+w*f).upper(),(v*l+w*g+(f+R*g)*(k+R*l)).upper()

class Check:
    def __init__(self,n,arm,idx=0):
        suffix=f'_i{idx}' if idx else ''
        file=OUT/f'drive_{n}_{arm}{suffix}.npz'
        self.file=file
        self.n=n
        global R,RAD
        R=arb(2)**(-80 if n==32 else -104)
        RAD=R/2
        with np.load(file) as w:
            for k in ('z','zet','q'):
                check(w[k].dtype==np.complex128 and w[k].ndim==1)
            check(w['h'].dtype==w['y'].dtype==np.float64 and w['h'].shape==())
            for k in ('z','zet','y','scale','cuts'):check(w[k].shape==(n,))
            for k in ('scale','cuts','sel'):check(w[k].dtype==np.int32)
            self.z=[ac(z) for z in w['z']]
            self.q=[ac(z) for z in w['q']]
            self.h=h=arb(float(w['h']))
            self.cuts=list(map(int,w['cuts']))
            sel=list(map(int,w['sel']))
            m=self.m=len(self.q)-1
            check(n>0 and h>0 and self.q[0]==0 and self.q[-1]==0)
            check(all(0<c<m for c in self.cuts) and len(set(sel))==len(sel)==4*n)
            check(all(2<=s<2*m for s in sel))
            self.le=[];self.ri=[];self.b=[]
            for i,(z,zet,y,u) in enumerate(zip(self.z,w['zet'],w['y'],w['scale'])):
                check(z.imag>0 and all(abs(a-z)>0 for a in self.z[:i]))
                left=arb(2)**(-int(u))
                b=ac(zet)*(2*z.imag*arb(float(y))).exp()
                check(b.is_finite() and abs(b)>0)
                self.b.append(b)
                self.le.append(acb(left));self.ri.append(left*b)
        self.sel=sel
        self.parts=[[] for i in range(m)]
        for i,s in enumerate(sel):
            t=I if s%2 else acb(1)
            j=s//2
            self.parts[j-1].append((i,1,t))
            self.parts[j].append((i,0,t))
        self.save={}
        self.zero=[0]*(4*n)
        self.cfile=OUT/f'drive_witness_{n}_{arm}{suffix}.json'

    def profile(self,base):
        check(len(base)==4*self.n and all(type(k) is int for k in base))
        q=self.q.copy()
        for a,s in zip(base,self.sel):
            q[s//2]+=(I if s%2 else acb(1))*arb(a)/(1<<BITS)
        check(all(t.is_exact() for t in q))
        return q

    def block(self,i,q,lo,hi,left):
        key=(i,lo,hi)
        if key in self.save:return self.save[key]
        if hi-lo==1:
            value=step(self.z[i],q[lo],q[hi],self.h,self.parts[lo],left,self.n)
        else:
            j=(lo+hi)//2
            a=self.block(i,q,lo,j,left)
            b=self.block(i,q,j,hi,left)
            value=product(b,a) if left else product(a,b)
        if not value[2]:
            self.save[key]=value
            if hi-lo>1:
                del self.save[i,lo,j],self.save[i,j,hi]
        return value

    def compute(self,base,count=None):
        start=time.time()
        q=self.profile(base)
        f=[];J=[];bound=arb(0)
        for i in range(self.n if count is None else count):
            cut=self.cuts[i]
            a=self.block(i,q,0,cut,True)
            b=self.block(i,q,cut,self.m,False)
            c,d=self.le[i],self.ri[i]
            bound=max(bound,(abs(c)*a[4]+abs(d)*b[4]).upper())
            for t in [0,1]:
                val=c*a[0][t,0]+d*b[0][t,1]
                f.extend([[val.real],[val.imag]])
                row=[acb(0) for j in range(4*self.n)]
                for k,M in a[2].items():row[k]+=c*M[t,0]
                for k,M in b[2].items():row[k]+=d*M[t,1]
                J.extend([[x.real for x in row],[x.imag for x in row]])
            if (i+1)%4==0 or not i:
                print(i+1,'of',self.n,'largest majorant',float(bound),
                      'seconds',round(time.time()-start,1),flush=True)
        return arb_mat(f),arb_mat(J),bound

    def prove(self,base,refine=False):
        f,J,A=self.compute(base)
        K=J.inv()
        inv=norm(K)
        inc=K*f
        size=norm(inc)
        print("inverse",float(inv),"update",float(size),"update rad",
              max(float(a.rad()) for a in inc.entries()),"residual",float(norm(f)),
              "slope",float(2*RAD*inv*A),flush=True)
        if refine:
            return [v-int((u.mid()*(1<<BITS)).floor().unique_fmpz())
                            for v,u in zip(base,inc.entries())]
        check(size<RAD/2 and 2*RAD*inv*A<arb(1)/2)
        delta=max(abs(arb(v)/(1<<BITS)).upper() for v in base)+RAD
        q=self.profile(base)
        for s in self.sel:
            q[s//2]+=acb(0,arb(0,RAD)) if s%2 else acb(arb(0,RAD))
        en=self.h/3*sum(abs(a)**2+abs(b)**2+(a*b.conjugate()).real
                        for a,b in zip(q,q[1:]))
        gap=(en-4*sum(z.imag for z in self.z))*(self.h*self.m)
        check(gap>0 and gap<arb(1)/4)
        lo=int((gap.lower()*1000000).floor().unique_fmpz())-1
        check(gap>arb(lo)/1000000 and gap<arb(lo+3)/1000000)
        return dict(n=self.n,segments=self.m,degree=DEG,prec=ctx.prec,
                    center_denominator_bits=BITS,radius_log2=(-81 if self.n==32 else -105),
                    coordinate_change_log2_upper=power(delta),
                    inverse_log2_upper=power(inv),update_log2_upper=power(size),
                    quadratic_log2_upper=power(A),error_times_length_millionths=[lo,lo+3])

    def run(self,iterations):
        if iterations:
            base=self.zero
            for i in range(iterations):
                base=self.prove(base,True)
                print('refinement',i,'bits',max(abs(a).bit_length() for a in base),flush=True)
                with open(self.cfile,'w') as f:json.dump(dict(base=base),f)
        with open(self.cfile) as g:data=json.load(g)
        base=data['base']
        result=self.prove(base)
        if iterations or 'proof' not in data:
            data.update(proof=result)
            with open(self.cfile,'w') as f:json.dump(data,f,indent=1)
        else:
            check(result==data['proof'])
        print('PASS',self.file.name,result,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=32)
    p.add_argument('--i',type=int,default=0)
    p.add_argument('--refine',type=int,default=0)
    p.add_argument('--arms',nargs='+',default=['A','B'])
    p.add_argument('--bench',type=int,default=0)
    a=p.parse_args();prev=None
    for s in a.arms:
        check(s in ('A','B'))
        v=Check(a.n,s,a.i)
        if prev is not None:check(all(x==y for x,y in zip(v.z,prev)))
        prev=v.z
        if a.bench:
            f,J,A=v.compute(v.zero,a.bench)
            print('bench',norm(f),norm(J),A)
        else:v.run(a.refine)

