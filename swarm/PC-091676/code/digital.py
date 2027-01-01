"""Robust propagation of rounded compact commands. Verify drivecheck.py,
driveout.py and digitinput.py first on these inputs. No simulation step.
All tests in this file use complex or real balls, including the comparison
to the exact unrounded wave's archived counts."""
from drivecheck import (Check,arb,acb,check,ctx,np,json,time,argparse,OUT)
from digitinput import path
from driveout import boundary,probe,beta_norm,enclose,CENTERS,M,prod,acb_poly
from functools import lru_cache

def up(x):
    u=float(x.upper())*(1+2**-28)
    check(0<x and x<arb(u) and arb(u).is_finite())
    return u

class Pair:
    def __init__(self,n,i,arm):
        ctx.prec=320
        p=self.v=Check(n,arm,i)
        self.z=p.z;self.n=n
        with open(p.cfile) as f:self.wit=json.load(f)
        with open(path(p)) as f:self.bds=json.load(f)
        check(len(self.bds)==n and all(len(x)==5 for x in self.bds))
        with np.load(p.file) as f:self.design=[f[k] for k in ('z','zet','y')]
        self.W=p.h*p.m
        # Composition in the circle parameter can require all the precision
        # of the subsequent polynomial positivity check.
        ctx.prec=3*self.n+384
        self.r=arb(49)/200
        ctx.prec=320
        self.suffix=p.file.stem.replace('drive_','')
        self.L0=n/M
        self.L=arb(self.L0)
    def first(self,bits):
        n=self.n;z=self.z;W=self.W
        a=self.wit['proof'];v=self.v
        gap=arb(a['error_times_length_millionths'][1])/1000000
        delta=gap/W
        rho=2*arb(2)**(-81 if n==32 else -105)
        e=arb(2)**(-bits)
        E=delta+4*sum(t.imag for t in z)
        check(gap>0 and gap<arb(1)/4)
        r=[];rel=[]
        for t,row in zip(z,self.bds):
            k,l,u,w,y=map(lambda x:arb(float(x)),row)
            check(min(k,l,u,w,y)>0)
            r.append((3*e*y*(u+w)).upper())
            d=(max(k,l)*(r[-1]+e+rho)).upper()
            check(d<arb(1)/40)
            rel.append((2*d/(1-2*d)).upper())
        sig=[]
        for i,(t,b) in enumerate(zip(z,r)):
            check(b<t.imag)
            d0=(delta/(4*(t.imag-b))).sqrt()
            check(d0<1)
            L=2*t.imag/(2*t.imag+b)
            S=1+b/(2*t.imag-b)
            for j,y in enumerate(z):
                if i==j:continue
                dif=abs(t-y);im=abs(t-y.conjugate())
                check(dif>b+r[j] and im>b+r[j])
                L*=(1-b/dif)/(1+b/im)
                S*=(1+r[j]/(dif-b-r[j]))*(1+r[j]/(im-b))
            check((1-d0)**2*L*arb(9)/10 > arb(6)/5*(W*b).exp()/3)
            sig.append(S.upper())
        change=2*e*(E*W).sqrt()+W*e*e+4*sum(r)
        new=(delta+change).upper()
        check(new*W<arb(1)/4)
        self.eps=e;self.rd=r;self.rel=rel;self.sig=sig;self.new=new
        return dict(digits=bits,pole_error=up(max(r)),norming_relative=up(max(rel)),
                    surplus_times_W=up(new*W),per_pole=[up(t) for t in r],
                    per_norming=[up(t) for t in rel])

    @lru_cache(maxsize=None)
    def data(self,x,t):
        p,b=boundary(*self.design,t,x)
        ctx.prec=3*self.n+384
        J=beta_norm(p,self.z)
        # Coefficient norms after translating the polynomial argument.
        xl=arb(x);time_s=arb(t)
        constants=[]
        for j,z in enumerate(self.z):
            tr=self.v.b[j]*(acb(0,2)*(z*xl+2*z*z*time_s)).exp()
            h=acb_poly([z,1])
            poly=[a(h) for a in p]
            def size(k,u):
                return (abs(poly[k][u]).upper()**2+abs(poly[k+2][u]).upper()**2).sqrt().upper()
            # Use the exact kernel relation to avoid cancellation in a very small column.
            right=(size(0,0)**2+size(1,0)**2).sqrt()/(1+abs(tr)**2).sqrt()
            lower=2*z.imag*prod(abs(z-u)*abs(z-u.conjugate()) for i,u in enumerate(self.z) if i!=j)
            check(lower>0 and right>0)
            # |det P|' at z_j equals |d(z_j)| times product of the other distances.
            c=[(size(0,m)+abs(tr)*size(1,m)).upper() for m in range(1,self.n+1)]
            constants.append((right.upper(),abs(tr).upper(),lower.lower(),c,abs(xl+4*z*time_s).upper()))
        return p,b,J,constants

    def transfer(self,x,t):
        n=self.n
        p,b,J,coeff=self.data(x,t)
        z=self.z
        omega=[]
        for j,(y,tau,H,c,g) in enumerate(coeff):
            u=self.rd[j]
            d=((1+self.rel[j])*(2*u*(g+2*u*abs(arb(t)))).exp()-1).upper()
            tail=arb(0)
            for h in c[:0:-1]:tail=(tail+h)*u
            denom=H-y*(d*c[0]+(1+d)*tail)
            check(denom>0)
            omega.append((y*(tau*d*y+u*(1+d)*(c[0]+tail))/denom).upper())
        lower=[(v*(a+r)).upper() for v,a,r in zip(self.sig,omega,self.rd)]
        q=arb(0)
        for i,t0 in enumerate(z):
            y=sum(a/(abs(w-t0)-self.rd[i]) for j,(a,w) in enumerate(zip(omega,z)) if j!=i)
            y+=sum(v/(abs(w.conjugate()-t0)-self.rd[i]-r) for w,r,v in zip(z,self.rd,lower))
            q=max(q,y.upper())
        check(q<1)
        mass=((sum(omega)+sum(lower))/(1-q)).upper()
        minh=min((w.imag-r).lower() for w,r in zip(z,self.rd))
        check(minh>0)
        # Bound the change of the two end matrices on each of the three contours.
        m=[]
        for center in CENTERS:
            d=[abs(abs(w-center)-self.r) for w in z]
            check(min(d)>0)
            v=sum(a/d0 for a,d0 in zip(omega,d))+sum(lower)/(minh+center.imag-self.r)
            mu=(v/(1-q)).upper()
            d0=(self.new/(4*(center.imag-self.r))).sqrt()
            m.append((mu+d0*(1+mu)).upper())
        err=(2*mass+2*(2*self.new).sqrt()*(J.sqrt()+mass/minh.sqrt())).upper()
        return p,b,err,m,dict(majorant=up(q),residue_sum=up(mass),matrix_bound=[up(v) for v in m])


    def command(self,bits):
        ctx.prec=320
        q=self.v.profile(self.wit['base'])
        rho=arb(2)**(-81 if self.n==32 else -105)
        u=1<<bits
        def word(x):
            k=int((x*u+arb(1)/2).floor().unique_fmpz())
            check((abs(x-arb(k)/u)+rho)**2*2<self.eps**2)
            check(abs(k)<(1<<62))
            return k
        return np.array([[word(v.real),word(v.imag)] for v in q],dtype=np.int64)

def test(pool,n,i,bits,preflight):
    ctx.prec=320
    with open(OUT/f'drive_output_{n}_{i}.json') as f:nominal=json.load(f)
    R=[];vals=[]
    for w in pool:
        d=w.first(bits)
        d['ends']=[]
        R.append(d)
        print(w.suffix,bits,'location',d['pole_error'],'norming',d['norming_relative'],'budget',d['surplus_times_W'],flush=True)
        ctx.prec=3*n+384
        L=w.L;L0=w.L0
        for k,t in enumerate([0.,L0/2]):
            ends=[w.transfer(x,t) for x in (-L0,0.,L0)]
            d['ends'].append([e[-1] for e in ends])
            print('plane',k,'residue',[round(e[-1]['residue_sum'],9) for e in ends],
                  'loss',max(max(e[-1]['matrix_bound']) for e in ends),flush=True)
            row=nominal['records'][len(vals)]
            intensities=[]
            for j in range(2):
                U,a,b,m,_=ends[j]
                V,c,f,g,_=ends[j+1]
                diff=b+f+w.new
                intensities.append((c-a+arb(0,diff))/L)
                if not preflight:
                    for l,center in enumerate(CENTERS):
                        h,steps=probe(U,V,L,w.z,w.new,center,w.r,max(m[l],g[l]))
                        check(h==row['cells'][j]['counts'][l])
            vals.append(intensities[0]-intensities[1])
    C=[enclose(vals[0]-vals[2]),enclose(vals[1]-vals[3])]
    print('C',C,flush=True)
    return dict(n=n,i=i,digits=bits,C=C,S_numerator=nominal['S_numerator'],bounds=R)

def main(a):
    n,i,bits=a.n,a.i,a.bits
    pool=[Pair(n,i,s) for s in ('A','B')]
    check(all(u==v for u,v in zip(pool[0].z,pool[1].z)))
    doc=OUT/f'digital_{n}_{i}.json'
    codes=doc.with_suffix('.npz')
    if not a.record and not a.preflight:
        with open(doc) as f:proof=json.load(f)
        bits=proof['digits']
    check(10<=bits<=57)
    result=test(pool,n,i,bits,a.preflight)
    if a.preflight:return
    w=np.stack([p.command(bits) for p in pool])
    h=float(pool[0].v.h)
    check(pool[0].v.h==pool[1].v.h==arb(h))
    if a.record:
        with open(doc,'w') as f:json.dump(result,f,indent=1)
        np.savez_compressed(codes,I=w[:,:,0],Q=w[:,:,1],h=h,bits=bits)
    else:
        check(result==proof)
        with np.load(codes) as z:
            check(float(z['h'])==h and int(z['bits'])==bits)
            check(np.array_equal(z['I'],w[:,:,0]) and np.array_equal(z['Q'],w[:,:,1]))
    print('PASS',doc.name,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=32)
    p.add_argument('--i',type=int,default=0)
    p.add_argument('--bits',type=int,default=28)
    p.add_argument('--preflight',action='store_true')
    p.add_argument('--record',action='store_true')
    main(p.parse_args())

