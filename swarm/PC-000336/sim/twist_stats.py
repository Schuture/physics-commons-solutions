"""Uniform-phase study. Resampling units are entire phase clusters.
Includes ordered control at the same phases. Cluster sizes can differ
between system sizes but are required to be equal within one size.
"""
import argparse
from pathlib import Path
import numpy as np
from statistics_mx import DATA, BASE, draw, read, ordinary, fields, fit, moments, quant, resample, rng, write
from twists import tw, N, A, F0, method

def cluster(m,x):
    L=m['L']
    n=m['draws']
    j=m['cluster']
    assert m['A']==A and m['N']==N and m['f']==F0 and m['limit']==method(L)
    assert m['P']==A*L and m['theta']==tw(L,j,m['seed']).tolist() and m['order']==6
    for k,(i,y,diag) in enumerate(x):
        assert i==k and len(diag)==8 and 0<=diag[5]<.99 and 0<=diag[6]<1.e-8
    P=A*L
    a=np.array([draw(y) for _,y,_ in x])
    mean=a.mean(0)
    W=mean[0]
    z=np.r_[mean[:6]]
    o=ordinary(m['ordered'],L**3,P)
    # Make the ordered kernel weights comparable. At every L the number
    # of sites is L**3, hence W = D*P**3/L**3 = D*A**3 here.
    co=o['dos']*A**3
    y=np.r_[co,o['g']/L**3,co*np.log(o['typ']/(co*L**3)),co/L**3,
               o['g']/L**6,co/L**3]
    t=dict(N=N,L=L,P=P,cluster=j,theta=' '.join(map(str,m['theta'])),
         n=n,roots=int(sum(a[:,6])),empty=int(sum(a[:,6]==0)),q=m['q'],
         asym=m['asym'],margin_error=x[-1][2][5],residual=x[-1][2][6],
         largest_in_cluster=np.max(a[:,1])/np.sum(a[:,1]),seed=m['seed'])
    q0=moments(z,1.,A,P)
    assert W>0 and np.allclose(moments(y,1.,A,P)[:4],[o[k] for k in fields[:4]])
    for k,h in zip(fields,q0):t[k]=h
    for k in fields[:4]:t['common_'+k]=o[k]
    return t,np.r_[z,y]

def aggregate(pairs):
    t=pairs[0][0]
    P,L=t['P'],t['L']
    nc=len(pairs)
    assert all(c['n']==t['n'] for c,x in pairs)
    data=np.stack([x for _,x in pairs])
    point=data.mean(0)
    bt=resample(data,rng(('twist',N,L,nc)))
    def calc(x):
        g=moments(x[...,:6],1.,A,P)
        ordered=moments(x[...,6:],1.,A,P)
        a=np.concatenate([g,ordered[...,:4],(ordered[...,0]/L**2)[...,None],
              (g[...,0]/ordered[...,0])[...,None]],axis=-1)
        assert np.isfinite(a).all()
        return a
    v=calc(point)
    boots=calc(bt)
    r=dict(N=N,L=L,P=P,clusters=nc,draws=t['n']*nc,roots=sum(c['roots'] for c,_ in pairs),
        empty=sum(c['empty'] for c,_ in pairs),max_q=max(c['q'] for c,_ in pairs),
        max_asym=max(c['asym'] for c,_ in pairs),max_residual=max(c['residual'] for c,_ in pairs),
        max_margin_error=max(c['margin_error'] for c,_ in pairs))
    names=fields+['common_'+k for k in fields[:4]]+['folded_g','ratio']
    lo,hi=quant(boots)
    for i,k in enumerate(names):
        r[k]=v[i]
        r[k+'_lo']=lo[i]
        r[k+'_hi']=hi[i]
    q=data[:,1]/data[:,1].sum()
    r.update(largest_cluster=max(q),largest_draw=max(a*c['largest_in_cluster'] for a,(c,_) in zip(q,pairs)),
        eff_clusters=1/(q@q),se_g=np.std(data[:,1]*L**3,ddof=1)/np.sqrt(nc) if nc>1 else '',
        leave_largest=r['g']*(1-max(q))*nc/(nc-1) if nc>1 else '')
    return r,dict(zip(names,boots.T))

def run(path,output,partial):
    groups={}
    clusters=[]
    for f in sorted(path.glob('T*.jsonl')):
        if partial and f.stat().st_size==0:continue
        m,x=read(f)
        if partial and len(x)!=m['draws']:continue
        assert len(x)==m['draws']
        t,v=cluster(m,x)
        clusters.append(t)
        groups.setdefault(t['L'],[]).append((t,v))
    write(output,'phase_clusters',clusters)
    results=[]
    for L,data in sorted(groups.items()):
        assert len(set(t['cluster'] for t,_ in data))==len(data)
        if not partial:assert sorted(t['cluster'] for t,_ in data)==list(range(len(data)))
        results.append(aggregate(data))
    rows=[r for r,b in results]
    write(output,'phase',rows)
    print('phase clusters, iid draws, empty, roots',len(clusters),sum(r['draws'] for r in rows),
          sum(r['empty'] for r in rows),sum(r['roots'] for r in rows))
    print('maximum asymmetric error, amplitude margin error ratio, residual',
          *(max(r[k] for r in rows) for k in ['max_asym','max_margin_error','max_residual']))
    print('P clusters draws g g_lo g_hi typ DOS IPR max_cluster max_draw ordered g g/L^2')
    for r in rows:
        print(r['P'],r['clusters'],r['draws'],*['%.8g'%r[k] for k in
                ['g','g_lo','g_hi','typ','dos','ipr','largest_cluster','largest_draw','common_g','folded_g']])
    fits=[]
    used=set()
    for a,b in [(2,100),(3,100),(4,100),(2,4),(2,5)]:
        sub=[t for t in results if a<=t[0]['L']<=b]
        s=tuple(t['P'] for t,_ in sub)
        if len(s)<3 or s in used:continue
        used.add(s)
        for k in ['g','typ','common_g','common_typ','ratio']:
            for method in ['exp','power']:
                f=fit(dict(law='phase',N=N,A=A,f=F0),s,[r[k] for r,x in sub],
                  [x[k] for r,x in sub],k,method)
                fits.append(f)
                print(a,b,k,method,'slope and bounds, rmse',
                    *['%.7g'%f[i] for i in ['slope','slope_lo','slope_hi','rmse_log']])
    if fits:write(output,'phase_fits',fits)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,default=DATA/'phase')
    p.add_argument('--output',type=Path,default=BASE/'results')
    p.add_argument('--partial',action='store_true')
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    run(a.input,a.output,a.partial)
