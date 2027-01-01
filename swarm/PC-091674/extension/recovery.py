"""Recovery veto and count perturbations for the four-strip experiment, D8.
All probability and design inequalities use exact rational arithmetic.
"""
from fractions import Fraction as Q
from math import comb
import sys
import folds as f
import forecast as g
from drift import ceilings

def root(x,p):
    den=10**24
    q=Q(x)
    assert p>=1 and q>=0
    y=q.numerator*den**p//q.denominator
    lo,hi=0,1
    while hi**p<=y:
        lo,hi=hi,2*hi
    while hi>lo+1:
        k=(hi+lo)//2
        if k**p>y:
            hi=k
        else:
            lo=k
    assert Q(hi,den)**p>q
    return Q(hi,den)

def extra(eps,p):
    N=min([f.n_scene]+f.n_ref)
    h=[3*f.sqrt_up(q)/N for q in f.weights2]
    # Worst noncentered moment of sum of weighted counts
    k=[None]+[sum(x**j*b*N/3 for x,b in zip(h,eps)) for j in range(1,p+1)]
    a=[Q(1)]
    for i in range(1,p+1):
        a.append(sum(comb(i-1,j-1)*k[j]*a[i-j] for j in range(1,i+1)))
    return root(a[-1],p)

def robust(eps,t=f.limit_cut,verbose=True):
    delta=Q('.065')
    resid=Q('.00905')
    N=f.n_ref
    V=f.drift_nodes
    J=3*f.sqrt_up(max(f.weights2))
    L=sum(f.sqrt_up(x) for x in f.slopes2)
    B=Q("1.81")
    ve=sum(x*y/n for x,y,n in zip(f.slopes2,V,N))
    je=max(J*f.sqrt_up(x)/n for x,n in zip(f.slopes2,N))
    vpoly=f.mix([f.mul(p,p) for p in f.lagrange],[Q(x,n) for x,n in zip(V,N)])
    v=Q(V[0],f.n_scene)+f.bernstein(vpoly,pieces=32)[1]
    j=max([J/f.n_scene]+[J*f.sup(p)/n for p,n in zip(f.lagrange,N)])
    mr4=f.centered_moment(v,j,4)+6*resid**2*v+4*resid*j*v+resid**4
    d={p:extra(eps,p) for p in (2,4,12)}
    e={p:root(f.centered_moment(ve,je,p),p)+L*d[p] for p in d}
    r2=root(v+resid**2,2)+(1+B)*d[2]
    r4=root(mr4,4)+(1+B)*d[4]
    prob=(e[12]/(t-delta))**12
    risk=(r2**2+2*e[2]*r4**2/(1-t)+e[4]**2*r4**2/(1-t)**2)/(1-delta)**2+24*prob
    if verbose:
        print("bound on extra vector L2 L4 L12",*[float(z) for z in d.values()])
        print("bounds on slope L2 L4 L12, residual L2 L4",*[float(z) for z in e.values()],
              float(r2),float(r4))
        print("bound on calibration failure, risk before timeout",float(prob),float(risk))
    return risk


tick=Q(1,100)                  # exposure of a 1 ns tick
ledger=f.n_total
dead={100:(Q(".025"),Q(".0238"),Q(".511")),
      500:(Q(".05"),Q(".0097"),Q(".018"))}
L=512                          # maximum stretches per command
Tmin=min(f.n_ref)//3
rates=list(map(Q,[".0007",".004",".0007",".004",".012",".012",".004",".004"]))

def costs():
    c=Q('.00051')
    lo=Q('.001')
    d=Q('2.2e-6')
    gain=Q('.51')
    radius=Q('1.001')
    a=c+((radius+Q('.75'))/8)**2
    b=c+((radius+Q('.8'))/16)**2
    o=c+(radius/8)**2
    E=gain*(a*(1+7*b)/8+lo*Q(9,32))+2*d
    O=gain*(o+Q('.01')+lo*Q('0.505'))+4*d
    print("total average seed ceiling before allowance",float((2*E+O)/3))
    assert (2*E+O)/3<Q(".007")
    assert (2*E+O+sum(ceilings)*Q('1e-6')+8*Q('0.5e-9'))/3<Q(".008")
    assert gain+4*d<dead[100][2]
    # Local sign-tilt realization. sin(.023) > sqrt(c).
    sig=Q('.023')
    assert (sig-sig**3/6)**2>c
    a=((radius+Q('.75'))/8+sig)**2
    b=((radius+Q('.8'))/16+sig)**2
    o=(radius/8+sig)**2
    assert gain*a*b+d<rates[0] and gain*a/8+d<rates[1]
    assert gain*o+d<rates[4] and gain*(Q(1,2)+radius/16+sig)/100+d<rates[6]
    assert gain*(o+Q('.01'))+4*d<dead[500][2]
    assert gain*a*(1+7*b)/8+2*d<dead[500][2]
    z=Q('1.02')
    # geometric cluster domination up to stopping at threshold
    for guard,(alpha,limit,peak) in dead.items():
        slack=Q('.001')+18*L*tick/ledger+(guard+Q(1,2))*tick*limit
        assert slack<alpha
        decay=limit*(1-1/z)-(Q('.008')+peak*alpha)*(z-1)/(1-Q('.05')*z)
        assert decay*ledger>60
        cap=(1+alpha)*ledger
        ratio=f.camera_lower(False)/cap
        assert cap.denominator==1 and ratio>(Q("3.07") if guard==100 else Q(3))
        print("recovery ns, charged cap, advantage lower, failure exponent lower",
              guard,cap,float(ratio),float(decay*ledger))
    # Conditional hit offsets and independent-clock bounds.
    q=Q('.018')
    cap=dead[100][1]*ledger
    mu=q*(1+tick*(L+cap/2)/Tmin)
    z=Q('1.05')
    assert mu<Q('.0181') and (Q('.02')*(1-1/z)-mu*(z-1))*Tmin>60
    frac=tick*(Q(L,Tmin)+Q('.02')*q*tick+root(Q(30)*Q('.02')/Tmin,2))
    print("per-port exposure mismatch, fraction of peak upper",float(frac))
    assert frac<Q('.5e-6')
    assert all(frac*pk<Q('.5e-9')+Q('1.5e-6')*ce for pk,ce in zip(rates,ceilings))
    # For reset, rT >= 6000. The two attenuated O ports have large ideal signal.
    assert Q('.5')*Q('.125')*Q('.001')/4+Q('.000002')>Q(6000,Tmin)
    assert Q('.5')*Q('.01')*Q('.999')*(1-Q(1,64))*Q(7,16)>Q(6000,Tmin)
    assert f.dark_ref*Tmin>=700
    for pk,mn in [(q,700),(Q('.511'),6000)]:
        z=Q('1.5')
        h=1+pk*tick*(Q(L,mn)+1)
        assert h<Q('1.01') and mn*(2*(1-1/z)-h*(z-1))>60
        rel=tick*pk*(Q(L,mn)+2*pk*tick+root(Q(60,mn),2))
        print("relative compensator mismatch upper",mn,float(rel))
        assert rel<Q('.001')
    assert 200*Q(1,2)**60<Q('1e-14')

def band(d,q,price,camera=False):
    def bounds(row,epsilon):
        vlo,vhi,U,w,*_=row
        b=f.sqrt_up(10*(1+epsilon)*U/ledger)+5*w/(3*ledger)
        return vlo*(1-epsilon)-b,vhi*(1+epsilon)+b
    lo,hi=bounds(q,Q('.001'))
    l,h=bounds(d,Q(0) if camera else Q('.001'))
    assert lo>0 and l>0
    return l/hi/price,h/lo/price

def check():
    costs()
    eps=[Q("2e-9")+Q('5e-6')*v for v in ceilings]
    assert robust(eps)+96*Q('1e-14')<Q('.00983')
    print("Digital registered statistics after cap charging, 95 percent per comparison")
    assert Q(4)*(Q(3,8))**5+Q(2,10**14)<Q(1,20)  # e > 8/3
    for s in [1,-1]:
        q=g.mode(s)
        d=g.camera(s)
        reset=g.mode(s,4,*g.correlated())
        for ns in [100,500]:
            price=1+dead[ns][0]
            print(s,ns,"camera/local",g.outward(band(d,q,price,True),4))
        print(s,100,"reset/local",g.outward(band(reset,q,1),4))
    replay_tests()


from itertools import product
from math import factorial,ceil
from functools import lru_cache
import camera_bins as cam
import csv
from drift import names,settings
ports={"E+":(0,1),"E-":(2,3),"O":(4,5,6,7)}

@lru_cache(None)
def cmul(p,q):
    # enclose cos(pi*p/q)
    a=p%(2*q)
    a=min(a,2*q-a)
    if 2*a>q:
        v,e=cmul(q-a,q)
        return -v,e
    x=Q(a,q)*cam.pi_lo
    assert 0<=x<=2
    y=sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(19))
    e=Q(2**37,factorial(37))+cam.pi_hi-cam.pi_lo
    v=cam.ratround(y,10**26)
    err=e+Q(1,2*10**26)
    assert err<Q(1,10**25)
    return v,err

def plan(law,profile):
    assert law in ('local','reset') and profile in ('plus','minus','unknown')
    phase=([("L"+s,"L"+t,Q(1,4)) for s,t in product('+-',repeat=2)] if law=='local' else
           [('0','0',Q(999,1000))]+[(s,t,Q(1,4000)) for s,t in product(('0','pi'),repeat=2)])
    assert sum(q for a,b,q in phase)==1
    inputs=[f.n_scene]+f.n_ref
    rows=[]
    for idx,(N,name) in enumerate(zip(inputs,names)):
        if idx>0 or profile=='unknown':
            mix=[(name,Q(1),Q(0))]
        else:
            sign=1 if profile=='plus' else -1
            mix=[]
            for j in range(32):
                co,e=cmul(2*j+1,16)
                mix.append(('k'+str(j),(1+sign*Q(3,4)*co)/32,e/32))
        assert len(mix)*len(phase)<=L
        for setting in settings:
            for k,p,e in mix:
                for a,b,q in phase:
                    n=Q(N,3)*2/tick
                    target=ceil(n*p*q)
                    assert target>0 and ceil(n*(p-e)*q)==ceil(n*(p+e)*q)==target
                    rows.append((len(rows)+1,name,setting,k,a,b,target))
    return rows

def segment(records,seq,count,threshold,guard):
    """Check a segment of compressed hit masks. Time advances past a tick
    t at t+1. Force a terminator at exactly the last required boundary."""
    y=[0]*count
    a=[0]*count
    end=restart=raw=0
    for v,t,mask in records:
        if v!=seq or t<end or not 0<=mask<(1<<count):
            raise ValueError(f"bad order, time or mask near stretch {seq}")
        gap=max(0,t-max(end,restart))
        need=(max(threshold-x for x in a)+1)//2
        if need<=0:
            if mask!=0 or t!=end:
                raise ValueError(f"late log end at stretch {seq}")
            return y,raw,t
        if mask==0 or gap>=need:
            if mask!=0 or t!=max(end,restart)+need:
                raise ValueError(f"wrong stopping tick at stretch {seq}")
            return y,raw,t
        a=[x+2*gap for x in a]
        raw+=mask.bit_count()
        if t>=restart:
            for j,x in enumerate(a):
                if x<threshold:
                    hit=(mask>>j)&1
                    y[j]+=hit
                    a[j]+=2-hit
        restart=t+1+guard
        end=t+1
    raise ValueError(f"missing terminator at stretch {seq}")

def reduce_events(steps,source,guard):
    records=iter(source)
    alpha,limit,_=dead[guard]
    data={k:[0]*8 for k in names}
    total=raw=0
    for seq,k,s,*_,h in steps:
        y,r,duration=segment(records,seq,len(ports[s]),h,guard)
        total+=duration
        raw+=r
        for ix,c in zip(ports[s],y):
            data[k][ix]+=c
        if total*tick>(1+alpha)*ledger or raw>=limit*ledger:
            raise OverflowError("safety cap, report a zero estimate")
    if next(records,None) is not None:
        raise ValueError("extraneous observations")
    return data,total,raw

def replay_tests():
    for law,prof in product(('local','reset'),('plus','minus','unknown')):
        steps=plan(law,prof)
        assert len(steps)==(18 if prof=='unknown' else (32+5)*3)*(4 if law=='local' else 5)
        rows=((i,(h+1)//2,0) for i,*_,h in steps)
        data,t,n=reduce_events(steps,rows,100)
        assert not n and ledger<=t*tick<ledger+20
        assert all(sum(row)==0 for row in data.values())
    y,n,t=segment(iter([(1,1,1),(1,2,3),(1,4,1),(1,7,3),(1,11,0)]),1,2,6,2)
    # eligible ticks are 0,1,7,10, others vetoed
    assert y==[2,1] and n==6 and t==11
    # An already finished port can trigger the veto but is not counted twice.
    y,n,t=segment(iter([(1,0,1),(1,3,2),(1,4,0)]),1,2,2,2)
    assert y==[1,0] and n==2 and t==4
    for bad in [[],[(1,0,0)],[(1,0,4)],[(1,1,1)],[(1,0,1),(1,3,0)]]:
        try:
            segment(iter(bad),1,2,2,2)
        except ValueError:
            pass
        else:
            raise AssertionError
    print("recovery controller and private schedules passed")

def cli():
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['plan','reduce'])
    p.add_argument('law',choices=['local','reset'])
    p.add_argument('profile',choices=['plus','minus','unknown'])
    p.add_argument('guard',type=int,choices=[100,500])
    p.add_argument('log',nargs='?')
    a=p.parse_args()
    if a.guard==500 and a.law=='reset':
        p.error("use the 100 ns guard for the reset trial")
    steps=plan(a.law,a.profile)
    out=csv.writer(sys.stdout,lineterminator='\n')
    if a.action=='plan':
        if a.log: p.error("omit log path for plan")
        out.writerow(['stretch','input','setting','source','phase1','phase2','half_ticks'])
        out.writerows(steps)
    else:
        if not a.log: p.error("provide a raw log for reduction")
        with open(a.log,newline='') as fp:
            samples=(tuple(map(int,row)) for row in csv.reader(fp))
            data,t,n=reduce_events(steps,samples,a.guard)
        print("record ticks, raw occupied port ticks",t,n,file=sys.stderr)
        for label,row in data.items():
            out.writerow([label]+row)

if __name__=="__main__":
    if not __debug__: raise SystemExit("assertions required")
    if len(sys.argv)>1:
        cli()
    else:
        check()

