"""Ball summaries of the certified ensemble. Input certificate replay required
separately. The reported bounds concern a fixed finite data set, not RNG law.
"""
from batchcheck import (OUT,read,ctx,arb,check,np,archive,ZipFile,
                         argparse,io,json,SIZES)
from ensemble import M,draw,get_seed
from analyze import ensemble,bands

ctx.prec=160
def rounded(v):
    a=float(v.mid())
    check(abs(v-arb(a))<arb('1e-8'))
    return a
def up(v):
    a=float(v.upper())*(1+1e-12)+1e-17
    check(arb(a)>=v.upper() and arb(a)-v.upper()<arb('1e-10'))
    return a
def estimates(a):
    n=len(a)
    m=sum(a)/n
    v=sum((x-m)**2 for x in a)/(n-1)
    return dict(mean=rounded(m),sd=rounded(v.sqrt()),se=rounded((v/n).sqrt()))
def err(a):
    return dict(bias=rounded(sum(a)/len(a)),max_abs_up=up(max(abs(x).upper() for x in a)),
                rms_up=up((sum(abs(x).upper()**2 for x in a)/len(a)).sqrt()))
def wins(a,b):
    u=arb(b)
    return [sum(x>u for x in a),sum(not x<=u for x in a)]
def summary(n,test=False,replay=False):
    raw=bands(ensemble(n),1.)[:,:,:2,1:3]
    data=read(n)
    ids=sorted(data)
    if not test:check(len(ids)==256 and ids==list(range(256)))
    check(len(ids)>=2 and max(ids)<len(raw))
    with ZipFile(archive(n)) as zf:
        check(sorted(zf.namelist())==sorted(f'{i}.npz' for i in ids))
        for i in ids:
            with np.load(io.BytesIO(zf.read(f'{i}.npz'))) as k:
                check(k['L'].dtype==np.dtype('float64') and k['L'].shape==() and float(k['L'])==n/M)
                if replay:
                    poles,zet,coords=draw(n,get_seed(n,i))
                    for name,v in [('poles',poles),('zeta',zet),('y',np.stack([coords[s][0] for s in (1,-1)]))]:
                        check(np.array_equal(k[name],v))
    y=np.stack([data[i]['charges'] for i in ids])
    h=np.stack([data[i]['counts'] for i in ids])
    check(y.shape==(len(ids),2,2,2,4) and h.shape==y.shape[:-1]+(3,3))
    check(h.dtype.kind=='i' and h.min()>=0 and h.max()<=n*5)
    check((h[...,0]<=h[...,1]).all() and (h[...,1]<=h[...,2]).all())
    if ids[0]==0:
        if n>=512:
            with open(OUT/f'big_proof_{n}_0.json') as f:first=json.load(f)
            check(np.array_equal(h[0],first['counts']))
            check(np.max(abs(y[0]-first['charges']))<2e-10)
        if n<=512:
            with open(OUT/f'pair_proof_{n}_0.json') as f:first=json.load(f)
            check(np.array_equal(h[0,...,1],first['hard_counts']))
    L=arb(n/M)
    u=np.vectorize(lambda v:arb(float(v),arb('1e-10')),otypes=[object])(y)
    a=np.vectorize(lambda v:arb(float(v)),otypes=[object])(raw[ids])
    def contrasts(x):
        g=x[:,0]-x[:,1]
        return (g[:,:,0,3]-g[:,:,1,3],g[:,:,0,2]-g[:,:,1,0])
    c,s=contrasts(u)
    cc,ss=contrasts(a)
    v=h[:,0,...,1]-h[:,1,...,1]
    m=v[:,:,0,2]-v[:,:,1,0]
    check(np.array_equal(m,[data[i]['hard_numerator'] for i in ids]))
    sh=np.vectorize(lambda q:arb(int(q))/L,otypes=[object])(m)
    step=np.sum(h[...,2]!=h[...,0])
    out=dict(n=n,pairs=len(ids),hard_readings=h[...,1].size,
             annulus_nonempty=int(step),annulus_total=int(np.sum(h[...,2]-h[...,0])),
             alternate_mode=sum(k['mode']==1 for k in data.values()))
    for stage,name in enumerate(['launch','propagated']):
        r={}
        for label,d,e,t in [('C',c,cc,'0.225'),('S',s,ss,'0.0425'),('hard_S',sh,ss,'0.0425')]:
            x=d[:,stage]
            stat=estimates(x)
            stat['positive']=wins(x,0)
            if stage:stat['above_half_upper_prediction']=wins(x,t)
            stat['direct_minus_certified']=err(e[:,stage]-x)
            r[label]=stat
        r['both_positive']=[
          sum(x>0 and y>0 for x,y in zip(c[:,stage],s[:,stage])),
          sum(not (x<=0 or y<=0) for x,y in zip(c[:,stage],s[:,stage]))]
        out[name]=r
    out['direct_errors']=dict(pop=err((a-u)[...,:3].ravel()),intensity=err((a-u)[...,3].ravel()))
    print(n, 'certified pairs',len(ids),'nonempty annuli',int(step),flush=True)
    print('propagated',out['propagated'],flush=True)
    print('direct errors',out['direct_errors'],flush=True)
    return out

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,nargs='+',default=list(SIZES))
    p.add_argument('--test',action='store_true')
    p.add_argument('--replay',action='store_true')
    a=p.parse_args()
    result={str(n):summary(n,a.test,a.replay) for n in a.n}
    if not a.test:
        with open(OUT/'certified_summary.json','w') as f:json.dump(result,f,indent=1,allow_nan=False)

