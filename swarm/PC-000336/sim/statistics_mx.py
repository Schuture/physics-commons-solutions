"""Aggregate tagged spectral averages, matched controls, and sensitivity fits.
Usage after the sampling programs: python3 submission/sim/statistics_mx.py
"""
import numpy as np
import json, argparse, csv, zlib
from pathlib import Path

BASE=Path(__file__).resolve().parents[1]
DATA=BASE/'data'
TW=2*np.pi*np.sqrt(3)
RANDOM=4096
SEED=263361
def rng(label):
    return np.random.default_rng(np.random.SeedSequence([SEED,zlib.crc32(str(label).encode())]))
def quant(v):
    return np.quantile(v,[.025,.975],axis=0)
def write(directory,name,rows):
    f=directory/(name+'.csv')
    assert len(rows)
    with open(f,'w',newline='') as stream:
        c=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n')
        c.writeheader()
        c.writerows(rows)
def draw(z):
    # All roots for one conditional draw. Empty draws retain zero weight.
    if len(z)==0:return np.zeros(8)
    z=np.asarray(z)
    eta=z[:,0]
    a=z[:,1]
    nu=np.linalg.norm(z[:,2:5],axis=1)/a/TW
    assert (eta>=.125).all() and (a>0).all() and (nu>0).all()
    w=a/(8*eta**2)
    ipr,mass=z[:,6],z[:,5]
    assert ipr.min()>0 and mass.min()>0 and max(ipr.max(),mass.max())<=1+1e-8
    return np.array([sum(w), w@nu, w@np.log(nu), w@ipr,
                (w*nu)@ipr,w@mass,len(eta),min(abs(eta-.125))])
def ordinary(z,n,P):
    z=np.asarray(z)
    w=z[:,1]/(8*z[:,0]**2)
    vel=np.linalg.norm(z[:,2:5],axis=1)/z[:,1]/TW
    assert min(w)>0 and min(vel)>0
    return dict(count=len(z),dos=w.sum()/P**3,g=w@vel,
            typ=w.sum()*np.exp(w@np.log(vel)/w.sum()),ipr=1/n,
            eta_min=min(abs(z[:,0]-.125)),velocity_min=min(vel))
def isotype(meta,z):
    a=draw(z)
    return dict(dos_per_p=a[0],g_per_p=a[1]*meta['P']**3,
            typ_per_p=a[0]*meta['P']**3*np.exp(a[2]/a[0]),nroot=len(z),
            eta_min=a[7])
def read(f):
    with open(f) as stream:
        meta=json.loads(next(stream))
        dat=list(map(json.loads,stream))
        return meta,dat
def key(m,mode,name,p):
    return dict(group=name,law=mode,N=m['N'],P=m['P'],A=m.get('A',1),p=p,
        f=m['f'],theta=' '.join(map(str,m['theta'])),order=m.get('order',6))
def ordkey(m,name):
    return dict(group=name,N=m['N'],P=m['P'],A=m.get('A',1),f=m['f'],
        theta=' '.join(map(str,m['theta'])),order=m.get('order',6))
def resample(z,r):
    # rows = sum of root contributions in one draw with a fixed tag
    if len(z)==1:return np.broadcast_to(z[0],(RANDOM,len(z[0])))
    mult=r.multinomial(len(z),np.full(len(z),1/len(z)),size=RANDOM)
    return mult@z/len(z)
def moments(z,p,A,P):
    W,G,L,I,GI,T=z.T[:6]
    scale=p*(P/A)**3
    return np.array([scale*G,scale*W*np.exp(L/W),p*W/A**3,I/W,GI/G,T/W]).T
fields=['g','typ','dos','ipr','ipr_g','tag']
class Ensemble:
    def __init__(self,m,x,root,p,n):
        self.m=m;self.root=root;self.p=p
        self.P=P=m['P'];self.N=m['N'];self.A=m.get('A',1)
        a=[(j,size,z) for pp,j,size,z in x if pp==p]
        assert len(a)==n and all(j==i for i,(j,_,_) in enumerate(a))
        self.n=n
        self.data=data=np.array([draw(z) for _,size,z in a])
        weights=data[:,1]/data[:,1].sum()
        nonempty=np.flatnonzero(data[:,6]>0)
        allroots=np.array([r for _,size,z in a for r in z])
        speed=np.linalg.norm(allroots[:,2:5],axis=1)/allroots[:,1]/TW
        self.row=row=key(m,'random',root,p)
        row.update(draws=n,empty=n-len(nonempty),roots=int(data[:,6].sum()),
            sites=np.mean([size for _,size,z in a]),eff_draws=1/sum(weights**2),largest_fraction=max(weights),
            max_by_mean=n*max(weights),min_eta_margin=min(data[nonempty,7]),min_tag=min(allroots[:,5]),
            min_velocity=min(speed),se_g=(p*(P/self.A)**3*data[:,1].std(ddof=1)/np.sqrt(n) if n>1 else 0.))
        x0=moments(data.mean(0),p,self.A,P)
        self.boot=t=moments(resample(data[:,:6],rng((root,p,self.N,P))),p,self.A,P)
        assert np.isfinite(t).all()
        lo,hi=quant(t)
        for i,k in enumerate(fields):
            row[k]=x0[i]
            row[k+'_lo']=lo[i];row[k+'_hi']=hi[i]
        row['g_per_p']=row['g']/p
        row['dos_per_p']=row['dos']/p
        row['leave_largest']=row['g']*(1-row['largest_fraction'])*n/(n-1) if n>1 else row['g']
def paired(a,b):
    # Full ratio distribution with the COMMON prefix of samples only.
    assert a.p==b.p and a.P==b.P and a.A==b.A and a.m['seed']==b.m['seed']
    n=min(a.n,b.n)
    z=np.column_stack([a.data[:n,:6],b.data[:n,:6]])
    r=rng((a.root,b.root,a.N,b.N,a.P,n,a.p,'paired'))
    vals=resample(z,r)
    o=dict(first=a.root,N1=a.N,second=b.root,N2=b.N,P=a.P,p=a.p,A=a.A,draws=n)
    fn=lambda v:moments(v,a.p,a.A,a.P)
    x=fn(z.mean(0)[:6])/fn(z.mean(0)[6:])
    lo,hi=quant(fn(vals[:,:6])/fn(vals[:,6:]))
    for i,k in enumerate(fields[:4]):
        o[k+'_ratio']=x[i];o[k+'_ratio_lo']=lo[i];o[k+'_ratio_hi']=hi[i]
    return o
def fit(meta,x,y,boot,family,order):
    # Uniform log response fit. No weighting by the inferred errors.
    d={k:v for k,v in meta.items() if k in ('group','N','p','A','f','law')}
    d.update(quantity=family,fit=order,Pmin=min(x),Pmax=max(x),sizes=len(x))
    x=np.array(x,dtype=float)
    if order=='power':x=np.log(x)
    a=np.log(np.array(y))
    u=x-x.mean()
    slope=a@u/(u@u)
    intercept=a.mean()-slope*x.mean()
    res=a-(intercept+slope*x)
    ss=boot
    if boot is not None:
        ss=np.log(np.array(ss)).T@u/(u@u)
        lo,hi=quant(ss)
    else:lo,hi='',''
    d.update(slope=slope,slope_lo=lo,slope_hi=hi,intercept=intercept,
        length=(-1/slope if order=='exp' and slope<0 else ''),
        rmse_log=np.sqrt(np.mean(res**2)),maxabs_log=max(abs(res)))
    return d
def allfits(rows,kind):
    output=[]
    groups=sorted(set((r['group'],r['N'],r['p']) for r,_ in rows))
    for root,N,p in groups:
        v=sorted([(r,t) for r,t in rows if r['group']==root and r['N']==N and r['p']==p],
            key=lambda pair:pair[0]['P'])
        A=v[0][0]['A']
        maxP=v[-1][0]['P']
        grids=set([(0,999),(8,16),(8,18),(10,18),(10,999),(12,999),(6,12),(4,10),(6,18)])
        if A!=1:grids|={(2*A,999),(3*A,999),(A,4*A)}
        used=set()
        for lower,upper in sorted(grids):
            pieces=[(r,t) for r,t in v if lower<=r['P']<=upper]
            k=tuple(r['P'] for r,_ in pieces)
            if len(k)<3 or k in used:continue
            used.add(k)
            for i,f in enumerate(fields[:2]):
                y=[r[f] for r,_ in pieces]
                bt=None if pieces[0][1] is None else [t[:,i] for _,t in pieces]
                for method in ['exp','power']:
                    output.append(fit(pieces[0][0],k,y,bt,f,method))
    return output

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--partial',action='store_true',help='skip incomplete files during calculation')
    p.add_argument('--output',type=Path,default=BASE/'results')
    p.add_argument('--input',type=Path,default=DATA)
    a=p.parse_args()
    a.output.mkdir(exist_ok=True,parents=True)
    ensembles={}
    isos={}
    caps={}
    common=[]
    grid_max=0.
    for f in sorted(a.input.glob('*/*.jsonl')):
        if f.name[0]!='N':continue
        root=f.parent.name
        if a.partial and f.stat().st_size==0:continue
        try:m,x=read(f)
        except (json.JSONDecodeError,StopIteration):
            if a.partial:continue
            raise
        N=m['N'];P=m['P']
        if root=='ordered':
            if a.partial and len(x)!=P**3:continue
            assert len(x)==P**3
            k=ordkey(m,root)
            out=ordinary([row for y in x for row in y[1]],P**3,P)
            caps[N,P]=[max(y[3][0] for y in x),max(np.linalg.norm(y[3][1:]) for y in x)]
            common.append({**k,**out,'host_lo':max(y[2][0] for y in x),'host_hi':min(y[2][1] for y in x)})
        elif root=='isolated':
            assert len(x)==1
            z=isotype(m,x[0][3])
            isos['isolated',N,P]={**ordkey(m,root),**z}
            caps[N,P]=m['max_frob']
        else:
            lines=sum(int(y[1]) for y in m['spec'])
            if a.partial and len(x)<lines+int('ordered' not in m):continue
            assert len(x)==lines+int('ordered' not in m),f
            grid_max=max(grid_max,m['asym'])
            if 'ordered' in m:
                cm=ordinary(m['ordered'],m['L']**3,P)
                common.append({**ordkey(m,root),**cm,'host_lo':'','host_hi':''})
            else:
                pp,j,sites,row=x[0]
                assert pp==0. and sites==1
                isos[root,N,P]={**ordkey(m,root),**isotype(m,row)}
            for pp,num in m['spec']:
                key0=(root,N,P,pp)
                assert key0 not in ensembles
                ensembles[key0]=Ensemble(m,x,root,pp,num)
    rows=[e.row for e in ensembles.values()]
    write(a.output,'random',rows)
    write(a.output,'ordered',common)
    write(a.output,'isolated',list(isos.values()))
    # Perturbation of the finite discrete ensemble by a further rare activation.
    # The inflated Frobenius bounds are numerical diagnostics only.
    dilute=[]
    for (N,P),(df,dt) in sorted(caps.items()):
        iso=isos.get(('isolated',N,P),isos.get(('velocity',N,P)))
        if iso is None:continue
        B=next((e.m['B'] for e in ensembles.values() if e.N==N and
                not e.m.get('registration',0.)),None)
        if not B:
            from maxwell import Host
            B=Host(N).B
        prob=(P**3-1)*1e-21
        dc=8*B*df
        gc=8*B*dt*P**2/TW
        dilute.append({**iso,'B':B,'f_bound':df,'k_bound':dt,'other_prob_bound':prob,
            'relative_dos_bound':prob*max(1,dc/iso['dos_per_p']),
            'relative_g_bound':prob*max(1,gc/iso['g_per_p'])})
    write(a.output,'dilute',dilute)
    checks=[]
    for (root,N,P,p),e in ensembles.items():
        for (other,M,Q,v),t in ensembles.items():
            if P!=Q or p!=v or e.A!=t.A:continue
            if (other==root and N<M) or (N==M and other!=root and root in ('velocity','spaced3')):
                checks.append(paired(e,t))
    write(a.output,'pairs',checks)

    f1=allfits([(a.row,a.boot) for a in ensembles.values()],'random')
    # For the isolated curve we fit the p-linear coefficient. The mean
    # spacing factor changes by p, leaving both slopes unchanged.
    f2=allfits([({**r,'law':'isolated','p':0.,'g':r['g_per_p'],'typ':r['typ_per_p']},None)
        for r in isos.values()],'isolated')
    f3=allfits([({**r,'law':'ordered','p':1.},None) for r in common],'ordered')
    write(a.output,'fits',f1+f2+f3)
    print('tagged ensembles, draws, empty draws, total roots',len(rows),sum(o['draws'] for o in rows),
        sum(o['empty'] for o in rows),sum(o['roots'] for o in rows))
    print('N, P, arithmetic g and bootstrap, typical g, DOS, IPR, maximum draw fraction')
    for o in rows:
        if (o['group']=='velocity' and o['p']==.006 and o['P']%2==0) or o['A']>1:
            print(o['group'],o['N'],o['P'],' '.join('%.8g'%o[t] for t in ('g','g_lo','g_hi','typ','dos','ipr','largest_fraction')))
    print('geometry, N, p, P range, quantity, semi-log slope, CI, log rmse')
    for f in f1:
        if (f['Pmin'],f['Pmax']) not in [(8,18),(6,12),(10,18),(4,10),(12,24),(6,15),(6,18),(6,21)]: continue
        if f['fit']=='power':continue
        print(f['group'],f['N'],f['p'],f['Pmin'],f['Pmax'],f['quantity'],
            *['%.6g'%f[t] for t in ('slope','slope_lo','slope_hi','rmse_log')])
    print('largest Hermitian discrepancy %.7g'%grid_max)
    print('worst perturbation at p=1e-21 (DOS,g) among %.0f with bounds'%len(dilute),
        max(o['relative_dos_bound'] for o in dilute),max(o['relative_g_bound'] for o in dilute))
    print('bootstrap replicates, seed',RANDOM,SEED)
if __name__=='__main__':main()
