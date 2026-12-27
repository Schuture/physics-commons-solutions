"""Optional cross-check for (C1), adapted from the supplied wg3-lower2d.
Read the candidate core vectors
and box definitions, ignore every reported bound and all trial iterates.
Run python3 submission/scripts/recheck.py from the project root.
Uses Python integers / fractions and vectorized NumPy integer arithmetic.
The main proof uses primary.py, junction_certificate.py and chords.cpp. See chords.md.
"""
from fractions import Fraction as Q
import gzip
import os
from math import ceil, isqrt
from pathlib import Path
import re
import numpy as np

G, H, F, W = 10**6, 10**12, 10**9, 10**8
def require(b, reason):
    if not b:
        raise ArithmeticError(reason)
def up(n, d):
    return (n+d-1)//d

class Maxima:
    """Disjoint sparse table. Find the highest differing bit to split a query."""
    def __init__(self, v):
        n = len(v)
        self.n = n
        m = (n-1).bit_length()
        h = 1 << m
        w = np.zeros(h, dtype=v.dtype)
        w[:n] = v
        self.log = np.zeros(h, dtype=np.int32)
        self.val = np.empty((m+1,h), dtype=v.dtype)
        self.val[0] = w
        for j in range(m):
            r = 2**j
            self.log[r:2*r] = j+1
            g = w.reshape(-1,2*r)
            z = self.val[j+1].reshape(-1,2*r)
            z[:,r:] = np.maximum.accumulate(g[:,r:],axis=1)
            z[:,r-1::-1] = np.maximum.accumulate(g[:,r-1::-1],axis=1)
    def get(self, l, r):
        j = self.log[l ^ r]
        return np.maximum(self.val[j,l],self.val[j,r])

def centers(x0,x1,sign,left,right):
    """Vector batches of all candidate centers in [left,right] in microunits.
    Tighter end rounding than in the C++ calculation. We use the full
    product divided into integer and remainder parts before multiplying."""
    require(0<=x0<x1<=500010 and sign in (-1,1),'x box')
    for orient in (-1,1):
        # sign of center is orient. Distances >= |index|-.51.
        size = right if orient>0 else -left
        if size<0:
            continue
        bound = up(size,G)+1
        # 2(t-.51)(j-.51) <= bound. The larger |j| is at least t+1.
        for t in range(1,isqrt(bound)+3):
            jmax = bound*100//(200*t-102)+2
            if jmax<=t:
                continue
            require((t+1)*(jmax+1)<10**9,'index size')
            for i in (-t,t):
                for j0 in range(t+1,jmax+1,2**20):
                    j = np.arange(j0,min(jmax+1,j0+2**20),2,dtype=np.int64)
                    j *= (1 if i>0 else -1)*sign*orient
                    def both(x):
                        a = sign*2*(x-i*G)
                        z = sign*518000-a*j + (a*x//G)
                        return z,z+int((a*x)%G!=0)
                    a,b = both(x0)
                    c,d = both(x1)
                    lo,hi = np.minimum(a,c),np.maximum(b,d)
                    if x0<G//2<x1:
                        # Only an interior stationary point if i+j=1.
                        at = j==1-i
                        v,w = both(G//2)
                        lo[at] = np.minimum(lo[at],v[at])
                        hi[at] = np.maximum(hi[at],w[at])
                    lo -= 10
                    hi += 10
                    keep = (lo<=right)&(hi>=left)
                    if np.any(keep):
                        yield lo[keep],hi[keep],np.abs(i-j[keep])

def mdata(s,u,shift=0):
    """Use exact constants in (A2). B0 is used only for the location of the bins."""
    if u==0:
        require(s==1,'pair sign')
        return None,None,292000
    tau=Q(35,100) if shift else (Q(9,25) if s>0 else Q(23,25))
    theta=tau/(1+tau)
    a=Q((300000+shift)**2)
    v,w=(1+1/tau)*a/u,u*(1-theta/4)
    B,K=v-w,a/tau+theta*u*u/4
    B0=ceil(v)-int(w)
    require(u%2==0 and K-u*u//4>=8*H//100 and B0<6*G,'majorant')
    return B,K,B0

def layers(mode,P,D,C):
    if mode==0:
        entries=[(-500000,500000,100),(-G,G,40),(-3*G,4*G,19),(-6*G,8*G,12)]
    elif mode==1:
        entries=[(-750000,750000,100),(-2100000,2500000,45),(-6*G,8*G,20)]
    elif mode==3:
        entries=[(-170000,190000,100),(-240000,410000,64),
                 (-300000,670000,46),(-350000,2180000,34),
                 (-450000,2600000,20),(-6*G,8*G,12)]
    else:
        require(mode==2,'mode')
        entries=[(-6*G,6*G,100),(-6*G,8*G,35)]
    v=[(a,b,t*(H//100)) for a,b,t in entries]
    r=8
    while r<P:
        v.append((-6*G,2*r*G,min(v[-1][-1],18*H//(25*r) if mode==3 else 3*H//(2*r))))
        r*=2
    while r<2*D:
        v.append((-6*G,2*r*G,up(C,r)))
        r*=2
    for e,f in zip(v,v[1:]):
        require(e[0]>=f[0] and e[1]<=f[1] and e[2]>=f[2] and
                (f[1]<=6*G or f[2]*f[1]<=3*H*G),'invalid layer')
    return v

def grid(D):
    cuts=[(0,G//16),(32768,G//4),(65536,G),(131072,2*G),(262144,4*G),
          (524288,8*G),(2097152,16*G)]
    end=2*D+64
    v=[c for c in cuts if c[0]<end]+[(end,0)]
    return np.concatenate([np.arange(l*G,r*G,step,dtype=np.int64)
                    for (l,step),(r,_) in zip(v,v[1:])]+[np.array([end*G])])

def specs(s,u,x0,x1):
    pos=[(469900,500010,0),(0,250100,220000),(249900,400100,185000),(399900,500010,180900),
         (496900,500010,181200)]
    neg=[(0,90100,40900),(89900,200100,65000),(199900,300100,120000),
         (299900,400100,160000),(399900,500010,180000)]
    return any(l<=x0<x1<=r and u==v for l,r,v in (pos if s==1 else neg))
def middle(x0,x1,s,u,mode,P,D,shift=0):
    if shift:
        require((x0,x1,s)==(0,10,1) and (shift,u) in [(150000,230000),(75000,220000)],'junction case')
    else:
        require(specs(s,u,x0,x1),'gap outside table')
    require(64<=P<=2048 and 200*P<=D and
            (2**20 if s>0 else 2**17)<=D<=2**24 and
            P&(P-1)==D&(D-1)==0,'cutoffs')
    C=H*(120 if s>0 else 48)//100
    beta=Q(2 if s>0 else 1,1 if s>0 else 4)
    phi=layers(mode,P,D,C)
    g=grid(D)
    st,en=map(int,np.searchsorted(g,[P*G,D*G]))
    require(g[st]==P*G and g[en]==D*G,'grid')
    # Count packed histograms on the common grid. Check integer capacity by
    # adding their total as Python ints in batches before any histograms.
    lh=np.zeros((2,len(g)),dtype=np.int64)
    total=0
    for a,b,dist in centers(x0,x1,s,(P-6)*G,2*D*G):
        w=up(191*H//1000,dist)
        require(len(w)*int(np.max(w))<2**62,'batch sum')
        total+=int(np.sum(w))
        require(total<2**63,'histogram')
        for row,ab in zip(lh,(a,b)):
            j=np.clip(np.searchsorted(g,ab,side='right'),1,len(g)-1)
            np.add.at(row,j,w)
    lower,upper=np.cumsum(lh,axis=1)
    aa,bb=g[st:en],g[st+1:en+1]
    # Histograms are cumulative. At this point use arrays of Python ints.
    # U below is in 1/H^2 units. Use the single rational term from (C5).
    rem=ceil(Q(201,100)*C*H*beta/isqrt(2*D))
    U=np.full(len(aa),rem,dtype=object)
    prev=0
    for a,b,v in reversed(phi):
        jj=np.clip(np.searchsorted(g,bb+b,side='right'),1,len(g)-1)
        ii=np.clip(np.searchsorted(g,aa+a,side='right'),1,len(g)-1)-1
        U+=(lower[jj]-upper[ii]).astype(object)*(v-prev)
        prev=v
    # m at each left endpoint, times 1.003 * U / H for a value in 1/H.
    B,K,B0=mdata(s,u,shift)
    yy=aa.astype(object)-shift
    if u==0:
        nm,dm=G,yy-1050000
    else:
        nm=G*(B.denominator*yy+B.numerator)*K.denominator
        dm=B.denominator*((yy-u)*yy*K.denominator+K.numerator)
    f=up(1003*U*nm,1000*H*dm)
    require(np.min(f)>0 and np.max(f*bb.astype(object))<=G*C,'middle cap')
    tab=Maxima(f.astype(np.int64))
    cuts=[G//2,G]+[j*G for j in sorted({min(P,t) for t in [2,8,32,128,max(128,P//2),P]})]
    rem=ceil(Q(101,100)*C*H*beta/isqrt(D-7))
    fb=[rem]*len(cuts)
    for a,b,dist in centers(x0,x1,s,0,(D+P)*G):
        w=up(191*H//1000,dist)
        for j,q in enumerate(cuts):
            lo,hi=np.maximum(a-q,P*G),np.minimum(b+q,D*G-1)
            ok=lo<=hi
            ii=np.searchsorted(g,lo[ok],side='right')-st-1
            jj=np.searchsorted(g,hi[ok],side='right')-st-1
            require(np.all((ii>=0)&(ii<=jj)&(jj<en-st)),'feedback')
            # np.dot on arrays of Python integers preserves arbitrary precision.
            fb[j]+=int(w[ok].astype(object)@tab.get(ii,jj).astype(object))
    return B,K,B0,phi,list(zip(cuts,fb))

def pair(a,b):
    # In the first range maximize by evaluating at the two ends and at
    # the central plateau, if present. Use 12 fractional places for sqrt.
    caps=[]
    for y in (a,b,max(a,min(b,8990)),max(a,min(b,9910))):
        if -292000<=y<=309910:
            t=min(abs(y-8990),abs(y-9910)) if y<8990 or y>9910 else 0
            val=isqrt((190980**2+t*t)*G**2)
            caps.append(Q(val,G)-47010)
    cuts=[308990,910000,1550000,3100000,6600000,2048*G]
    for l,r,z in zip(cuts,cuts[1:],[113000,530000,910000,1410000,1050000]):
        if max(l,a)<=min(r,b):
            caps.append(Q(max(l,a)-z))
    require(min(caps)>0,'pair cost')
    return G/min(caps)

def core(x0,x1,s,u,P,step,maxstep,data,v,shift=0):
    B,K,B0,phi,fb=data
    require(0<step<=maxstep,'grid steps')
    y=[shift-B0]
    while y[-1]<P*G:
        b=min(P*G,y[-1]+max(step,min(maxstep,step*abs(y[-1])//G)))
        y.append(b)
        require(len(y)<100000,'mesh length')
    n=len(y)-1
    require(len(v)==n and 0<min(v)<=max(v)<=F,'vector length or sign')
    cap=np.zeros(n,dtype=np.int64)
    ys=np.asarray(y,dtype=np.int64)
    for a,b,w in reversed(phi):
        cap[(ys[:-1]>=a)&(ys[1:]<=b)]=w*F//H
    require(np.all(v<=cap),'core cap')
    tab=Maxima(np.array(v,dtype=np.uint32))
    abw=np.concatenate([np.stack((a,b,up(191*W//1000,d)))
                       for a,b,d in centers(x0,x1,s,-12*G,2*P*G)],axis=1)
    require(sum(map(int,abw[2]))*F<2**64,'unsigned integral sum')
    sums=np.zeros(n,dtype=np.uint64)
    for a,b,w in np.array_split(abw,max(1,abw.shape[1]*n//300000),axis=1):
        l=np.searchsorted(ys,a[:,None]-ys[None,1:],side='right')-1
        r=np.searchsorted(ys,b[:,None]-ys[None,:-1],side='right')-1
        require(np.all(l<=r),'core endpoints')
        vals=tab.get(l.clip(0,n-1),r.clip(0,n-1))
        vals[(l>=n)|(r<0)]=0
        sums+=w.astype(np.uint64)@vals.astype(np.uint64)
    worst=0
    loc=None
    for a,b,V,S in zip(y,y[1:],v,sums):
        d=max(abs(a),abs(b))
        t=next(val for lim,val in fb if d<=lim)
        def m(z):
            z-=shift
            return max(Q(0),G*(z+B)/(z*(z-u)+K))
        j=max(a,min(b,u//2+shift))-shift
        ext=pair(a,b) if u==0 else max(m(a),m(b))*(1+Q((b-a)**2,4)/(j*(j-u)+K))
        # Bounds in unscaled units before multiplying by m.
        penalty=200*(G+d) if shift else (17050 if s>0 else 3050)*G+2050*d
        ratio=ext*((Q(int(S),W)+Q(F*t,H*H))/int(V)+Q(penalty,H))
        if ratio>worst:
            worst,loc=ratio,a
    require(worst<=Q(9999,10000),'(C1)')
    return ceil(worst*10**9),loc,n

def samples():
    v=np.array([9,2,6,3,8,2,0,11,23,4,7,29,1],dtype=int)
    l,r=np.triu_indices(len(v))
    require(np.all(Maxima(v).get(l,r)==[max(v[i:j+1]) for i,j in zip(l,r)]),'maxima')
    for x0,x1 in [(0,20000),(426001,452627),(499600,500003)]:
        for s in (1,-1):
            vals=[]
            for a,b,d in centers(x0,x1,s,-12*G,50*G):
                vals+=list(zip(a.tolist(),b.tolist(),d.tolist()))
            # Direct exhaustive enumeration of each exact endpoint and vertex.
            brute=[]
            for i in list(range(-12,0))+list(range(1,13)):
                for j in range(-60,61):
                    if abs(j)<=abs(i) or (j-i)%2==0: continue
                    x=[x0,x1,max(x0,min(x1,(i+j)*G//2))]
                    c=[s*(518000*G+2*(y-G*i)*(y-G*j)) for y in x]
                    lo=min(c)//G-10
                    hi=up(max(c),G)+10
                    if lo<=50*G and hi>=-12*G:
                        brute.append((lo,hi,abs(i-j)))
            require(sorted(brute)==sorted(vals),'sampled centers')
    print('All disjoint-table and exact center tests passed.',flush=True)

def groups(src):
    shift=0
    tasks=[]
    with gzip.open(src,'rt',encoding='ascii') as fh:
        for line in fh:
            ints=lambda:[int(t) for t in re.findall(r'-?\d+',line)]
            if line.startswith('Junction '):
                shift=ints()[0]
            elif line.startswith('Regular '):
                shift=0
            elif line.startswith('Tail '):
                tasks.append((ints()[:7],shift,[]))
            elif line.startswith('Core '):
                a,b,h,r=ints()[:4]
            elif line.startswith('vector '):
                tasks[-1][2].append((a,b,h,r,np.array(ints(),dtype=np.int64)))
    return tasks

def check_group(task):
    params,shift,cases=task
    x0,x1,s,u,mode,P,D=params
    data=middle(x0,x1,s,u,mode,P,D,shift)
    results=[]
    for a,b,h,r,v in cases:
        require(x0<=a<b<=x1,'subdivision')
        rat,y,n=core(a,b,s,u,P,h,r,data,v,shift)
        results.append((a,b,rat,y,n))
    require(len(results)>0,'missing core')
    return [up(t*F,H*H) for l,t in data[-1]],results

def checks(tasks):
    workers=int(os.environ.get('RECHECK_WORKERS','1'))
    require(1<=workers<=4,'worker count')
    if workers==1:
        yield from map(check_group,tasks)
    else:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=workers) as pool:
            # Long tasks first. Print results in file order.
            jobs={i:pool.submit(check_group,tasks[i]) for i in
                  sorted(range(len(tasks)),key=lambda i:-tasks[i][0][-1])}
            for i in range(len(tasks)):
                yield jobs[i].result()

def main():
    samples()
    # No reported ratio, tail bound or core size from the file is trusted.
    src=Path(__file__).resolve().parent.parent/'output/witness.txt.gz'
    seen={1:[],-1:[]}
    junctions=[]
    highest=(0,0)
    size=0
    tasks=groups(src)
    for (params,shift,_),(feedback,results) in zip(tasks,checks(tasks)):
        x0,x1,s=params[:3]
        print('Group',s,x0,x1,'feedback in billionths',*feedback,flush=True)
        for a,b,rat,y,n in results:
            print('box',a,b,'factor in billionths',rat,'at',y,flush=True)
            if shift:
                require((a,b)==(0,10),'junction coverage')
                junctions.append(shift)
            else:
                seen[s].append((a,b))
            size+=n
            highest=max(highest,(rat,y))
    require(sorted(junctions)==[75000,150000],'junction cases')
    for s,boxes in seen.items():
        at=-1
        for a,b in sorted(boxes):
            require(a==0 if at<0 else a+2<=at and a*a+105000<=at*at,'coverage')
            at=max(at,b)
        require(at>=500002 and len(boxes)<=50,'box range')
        sep=min(f[0]-e[1] for e,f in zip(boxes,boxes[2:]))
        print('Sign',s,'covered by',len(boxes),'boxes through',at,
              'second starts at',boxes[1][0],'two apart clearance',sep)
        require(sep>0 and boxes[1][0]>=700,'overlap multiplicity')
    print('Verified',size,'core bins. Peak upper bound in billionths',highest[0])
if __name__=='__main__':
    main()
