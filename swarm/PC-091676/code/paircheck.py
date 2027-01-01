"""All-pole certificate of intensity, hard counts, and Jensen spectral sums
for the two central unit cells, in a pair of finite fields. --create stores
dyadic data and the numerical comparisons, default verifies the dyadic data.
All proof inequalities use complex and real balls. No sampling of a circle.
"""
from edgecheck import check,ac,acb,arb,acb_poly,ctx,direct
from ensemble import OUT,draw,get_seed,SIZES,field,np,TF,M,ZC,read,probe_grid
import time,argparse,json
ctx.threads=1
def rational(x):return arb(x[0])/x[1]
CENTERS=[acb(-.5,1),acb(0,1),acb(.5,1)]
RADII=[(1,5),(49,200),(29,100)]
def matrix(nodes,h,l,r):
    if r-l==1:
        z=nodes[l]
        c=acb(0,-2*z.imag)
        w=-z.conjugate()
        a,b,d=h[l]
        return (acb_poly([w+c*a,1]),acb_poly([c*b]),
                acb_poly([c*b.conjugate()]),acb_poly([w+c*d,1]))
    m=(l+r)//2
    a,b,c,d=matrix(nodes,h,m,r)
    e,f,g,k=matrix(nodes,h,l,m)
    return a*e+b*g,a*f+b*k,c*e+d*g,c*f+d*k
def boundary(poles,zet,y,t,x):
    n=len(poles)
    ctx.prec=8*n+512
    h=[]
    q=direct(poles,zet,y,t,x,ctx.prec,h)
    check(q is not None and q.is_finite() and q.rad()<arb('1e-20') and len(h)==n)
    nodes=list(map(ac,poles))
    ctx.prec=3*n+384
    accum=sum(4*z.imag*P[0].real for z,P in zip(nodes,h))
    check(accum.rad()<arb('1e-20'))
    return matrix(nodes,h,0,n),accum

def logmaximum(q):
    return sum(abs(a) for a in q.coeffs()).log().upper()
def pellet(q,off,steps=23,multiply=3):
    # If q_j(w^2^j) is the denominator, multiply off by q_j(-w^2^j)
    # up to 'multiply' times. Then propagate an l1 upper bound instead.
    best=None;count=None
    num=off
    for j in range(steps+1):
        Q=q.coeffs()
        w=list(map(abs,Q))
        A=sum(w)
        check(A.is_finite() and A>0)
        if j<=multiply:upper=logmaximum(num)
        k=max(range(len(w)),key=lambda i:w[i].mid())
        lower=2*w[k]-A
        if lower>0:
            t=(lower.log()-upper).lower()
            if best is None or t>best:best=t
            if count is not None:check(k==count)
            count=k
            mean=(lower.log().union(A.log()))/(1<<j)
            if mean.rad()<arb('1e-13'):return k,best,mean,j
        if j<multiply:
            neg=[acb(0)]*((len(Q)-1)*(1<<j)+1)
            neg[::(1<<j)]=[(-1 if i%2 else 1)*a for i,a in enumerate(Q)]
            num*=acb_poly(neg)
        else:
            upper+=A.log().upper()
        a,b=acb_poly(Q[::2]),acb_poly(Q[1::2])
        q=a*a-(b*b).left_shift(1)
    raise ArithmeticError(('non-dominance',count))
def weight(L,r):
    t=L*r
    a=[acb(1)]
    while len(a)<5*float(t)+32:
        a.append(a[-1]*acb(0,t)/len(a))
    rem=abs(a[-1])*t/len(a)/(1-t/(len(a)+1))
    check(rem>0 and 2*rem<(-t).exp())
    return acb_poly(a)
def evalpoly(M,p,z,r,expo,multiply=3):
    lin=acb_poly([z,r])
    return pellet(M[p](lin),M[p^1](lin)*expo,multiply=multiply)

def pair(A,B,L,poles,details=False):
    P,m=A;Q,n=B
    intensity=(n-m)/L
    rings=[];hard=[];least=None;maxdepth=0
    for z in CENTERS:
        data=[]
        for j,t in enumerate(RADII):
            r=rational(t)
            check(z.imag>r)
            expo=weight(L,r)
            for multiply in [2,4,6]:
                k,a,u,jp=evalpoly(P,3,z,r,expo,multiply)
                l,b,v,jq=evalpoly(Q,0,z,r,expo,multiply)
                lower=(2*L*z.imag+a+b-arb(4).log()).lower()
                if lower>(1 if j==1 else 31):break
            maxdepth=max(maxdepth,jp,jq)
            dis=[abs(p-z) for p in poles]
            check(all(d<r or d>r for d in dis))
            num=k+l-sum(int(d<r) for d in dis)
            lower=(2*L*z.imag+a+b-arb(4).log()).lower()
            if details:print(complex(z),t,num,'margin',float(lower),'Graeffe depth',jp,jq,'mul',multiply,flush=True)
            if least is None or lower<least:least=lower
            check(lower>(0 if j==1 else 30) and num>=0)
            if j==1:hard.append(num)
            else:
                den=sum((r if d<r else d).log()+abs(z-p.conjugate()).log() for d,p in zip(dis,poles))
                data.append(u+v-den+arb(0,2*(-lower).exp()))
        rings.append((data[1]-data[0])/(rational(RADII[-1])/rational(RADII[0])).log())
    return intensity,rings,hard,least,maxdepth

def inputs(n,i):
    z,zet,data=draw(n,get_seed(n,i));L=n/M
    out=dict(poles=z,zet=zet,length=L,t=TF*L,index=i)
    if n==128 and i==0:
        with np.load(OUT/'launch_pair.npz') as f:
            check((z==f['poles']).all() and (zet==f['zet']).all() and L==f['L'])
            for s,name in [(1,'A'),(-1,'B')]:check((data[s][0]==f['dressing_positions_'+name]).all())
    values=[]
    for s,name in [(1,'A'),(-1,'B')]:
        y=data[s][0];out['y'+name]=y
        for t in (0.,TF*L):
            for den,ang in ((24,48),(48,192),(96,384)):
                dx=L/(n*den)
                x=np.arange(-n*den,n*den+1)*dx
                q=field(z,zet,y,t,x,cutoff=50)
                values.append(read(q,dx,[(0,n*den),(n*den,2*n*den)],probe_grid(ZC,ang)))
    out['numeric']=np.array(values).reshape(2,2,3,2,4)
    return out

def tight(x,eps='5e-11'):
    check(x.is_finite() and x.rad()<arb('1e-11'))
    a=float(x.mid())
    check(abs(arb(a)-x)<arb(eps))
    return a

def run(n,i,make=False,details=False,replay=False):
    if make:np.savez(OUT/f'pair_instance_{n}_{i}.npz',**inputs(n,i))
    with np.load(OUT/f'pair_instance_{n}_{i}.npz') as f:
        if replay:
            for k,v in inputs(n,i).items():
                print('numerical replay max abs diff',k,np.max(abs(f[k]-v)))
        L=float(f['length']);T=float(f['t']);poles=f['poles'];zet=f['zet']
        y=[f['yA'],f['yB']]
        numeric=f['numeric']
    ctx.prec=256
    R=arb(L);zs=list(map(ac,poles))
    check(n==len(zs)==len(zet)==len(y[0])==len(y[1]) and n>=1)
    check(R>0 and arb(T)==R/2 and all(z.imag>0 for z in zs))
    check(all(abs(z-w)>0 for k,z in enumerate(zs) for w in zs[:k]))
    check(all(abs(ac(c))>0 for c in zet))
    cells=[];depth=0;least=None
    for s in range(2):
        for t in (0.,T):
            row=[]
            A=boundary(poles,zet,y[s],t,-L)
            for x in [0.,L]:
                B=boundary(poles,zet,y[s],t,x)
                v=pair(A,B,R,zs,details)
                if least is None or v[3]<least:least=v[3]
                depth=max(depth,v[4])
                row.append(v);A=B
            cells.append(row)
            print(n,i,'profile','AB'[s],'time',t,
                  [(tight(r[0]),r[2]) for r in row],'min log margin',float(least),time.strftime('%T'),flush=True)
    def contrast(stage):
        def prof(row):
            a,b=row
            return ((a[0]-b[0]),(a[1][2]-b[1][0])/R,(a[2][2]-b[2][0]))
        a,b=prof(cells[stage]),prof(cells[2+stage])
        ans=[a[j]-b[j] for j in range(3)]
        return dict(C=tight(ans[0]),S=tight(ans[1]),hard_numerator=ans[2],hard_S=tight(ans[2]/R))
    meters=[[[tight(h/R) for h in c[1]]+[tight(c[0])] for c in row] for row in cells]
    measures=np.array(meters).reshape(2,2,2,4)
    delta=numeric-measures[:,:,None,:,:]
    d=dict(n=n,index=i,length=L,launch=contrast(0),propagated=contrast(1),abs_error='1e-10',
           hard_counts=np.array([[r[2] for r in row] for row in cells]).reshape(2,2,2,3).tolist(),
           values=measures.tolist(),max_depth=depth,log_margin_floor=int(least.lower().floor().unique_fmpz()),
           numerical_max_delta=np.max(abs(delta),axis=(0,1,3)).tolist())
    print('contrast and error',d['launch'],d['propagated'],d['numerical_max_delta'],flush=True)
    return d

def verify_stored(d):
    with open(OUT/f"pair_proof_{d['n']}_{d['index']}.json") as f:old=json.load(f)
    for k in ('n','index','length','hard_counts','abs_error'):
        check(old[k]==d[k])
    for stage in ('launch','propagated'):
        check(old[stage]['hard_numerator']==d[stage]['hard_numerator'])
        for k in ('C','S','hard_S'):
            check(abs(arb(old[stage][k])-arb(d[stage][k]))<arb('4e-11'))
    check(np.shape(old['values'])==np.shape(d['values']))
    for x,y in zip(np.ravel(old['values']),np.ravel(d['values'])):
        check(abs(arb(float(x))-arb(float(y)))<arb('4e-11'))
    # Numerical method diagnostic only
    check(np.max(abs(np.array(old['numerical_max_delta'])-d['numerical_max_delta']))<1.e-10)
    print('PASS: stored integer counts exact and stored finite meters to abs 1e-10')
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--n',nargs='+',type=int,default=[128,512])
    ap.add_argument('--i',nargs='+',type=int,default=[0])
    ap.add_argument('--create',action='store_true')
    ap.add_argument('--details',action='store_true')
    ap.add_argument('--replay',action='store_true',help='compare floating synthesis and q-only readout')
    args=ap.parse_args()
    for n in args.n:
        for i in args.i:
            d=run(n,i,args.create,args.details,args.replay)
            if args.create:
                with open(OUT/f'pair_proof_{n}_{i}.json','w') as f:json.dump(d,f,indent=1)
            else:verify_stored(d)
