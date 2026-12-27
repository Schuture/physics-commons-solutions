"""Summaries for all-root disorder scans. Bootstraps resample whole samples.
Independent across L. Within a side, use paired replicates across widths.
"""
import numpy as np
import argparse
from pathlib import Path
from statistics_mx import BASE, DATA, read, write, rng, resample, quant, fit
from scan import common, TW

def one(x,k):
    if not len(x):return np.zeros(5)
    a=np.array(x)
    w=a[:,1]/(2*k)
    v=np.linalg.norm(a[:,2:5],axis=1)/a[:,1]/TW
    assert min(v)>0 and min(w)>0 and min(a[:,5])>0 and max(a[:,5])<=1+1.e-9
    return np.array([np.sum(w), w@v, w@np.log(v), w@a[:,5],(v*w)@a[:,5]])
def statistics(Z,P):
    w,g,vg,wi,gi=np.moveaxis(Z,-1,0)
    with np.errstate(divide='ignore',invalid='ignore'):
        return np.stack([w/P**3,g,w*np.exp(vg/w),wi/w,gi/g],axis=-1)
def one_size(m,x,jobs):
    N,P,L=m['N'],m['P'],m['L']
    n=m['draws']
    widths=m['widths']
    r=len(widths)
    assert len(x)==r*n
    for t,(i,w,_,_) in enumerate(x):
        assert (i,w)==(t//r,widths[t%r])
    div=m['kappa']
    a=np.array([one(y[2],div) for y in x]).reshape(n,r,5)
    sample=resample(a.reshape(n,r*5),rng(('scan',L,n))).reshape(-1,r,5)
    z=statistics(a.mean(axis=0),P)
    vals=statistics(sample,P)
    assert np.isfinite(z).all() and np.isfinite(vals).all()
    bounds=quant(vals)
    for j,w in enumerate(widths):
        b=x[j::r]
        co=common(m['ordered'],w)
        eta=m['eta']
        sd=(1/(eta**2-w**2)-(np.log((eta+w)/(eta-w))/(2*w))**2)**.5
        largest=np.max(a[:,j,1])/np.sum(a[:,j,1])
        base=dict(N=N,P=P,L=L,w=w,sigma_central=sd,draws=n,roots=sum(len(o[2]) for o in b),
            empty=sum(not len(o[2]) for o in b),largest_fraction=largest,
            q=m['q'],sep=m['sep'],common_dos=co[0]/P**3,common_g=co[1],
            common_typ=co[0]*np.exp(co[2]/co[0]),common_ipr=L**-3)
        for key in ('margin','mindiff','clearance','outer_margin'):
            base['min_'+key]=min(o[3].get(key,1.) for o in b)
        for key in ('residual','gram','d_solve','graph','norm2','imag'):
            base['max_'+key]=max(o[3][key] for o in b)
        base.update(min_resolved_ratio=min(min(d['mindiff'],d['margin'],d.get('outer_margin',1.))/d['residual']
                        for _,_,_,d in b if d['residual']>0.))
        for i,k in enumerate(['dos','g','typ','ipr','ipr_g']):
            base[k]=z[j,i];base[k+'_lo']=bounds[0,j,i];base[k+'_hi']=bounds[1,j,i]
        jobs[N,L,w]=base,vals[:,j,:]
def analyze(path,output,partial=False):
    jobs={}
    for f in sorted(path.glob('S*.jsonl')):
        m,x=read(f)
        if partial and len(x)!=len(m['widths'])*m['draws']:continue
        one_size(m,x,jobs)
    rows=[j[0] for j in jobs.values()]
    print('samples including widths, empty, roots',sum(j['draws'] for j in rows),
        sum(j['empty'] for j in rows),sum(j['roots'] for j in rows))
    print('N L w nroot DOS g glo ghi typ IPR common_g maximum_fraction')
    for v in rows:
        print(v['N'],v['L'],v['w'],v['roots'],
            *['%.6g'%v[k] for k in ['dos','g','g_lo','g_hi','typ','ipr','common_g','largest_fraction']])
    for s in ['min_mindiff','min_margin','min_clearance','min_outer_margin','min_resolved_ratio']:
        print(s,min(v[s] for v in rows))
    for s in ['max_residual','max_gram','max_d_solve','max_graph','max_imag']:
        print(s,max(v[s] for v in rows))
    write(output,'scan',rows)
    fits=[]
    for N,w in sorted(set((N,w) for N,L,w in jobs)):
        used=set()
        for a,b in [(2,999),(3,999),(4,999),(2,4),(2,5),(3,5),(4,6),(4,7)]:
            v=[jobs[n,l,d] for n,l,d in sorted(jobs) if n==N and d==w and a<=l<=b]
            if len(v)<3:continue
            sizes=tuple(o['P'] for o,_ in v)
            if sizes in used:continue
            used.add(sizes)
            for law in ('iid_offsets','common'):
                for i,k in [(1,'g'),(2,'typ'),(3,'ipr')]:
                    y=[o[k if law=='iid_offsets' else 'common_'+k] for o,_ in v]
                    boot=[bt[:,i] for _,bt in v] if law=='iid_offsets' else None
                    for method in ['exp','power']:
                        fits.append(dict(w=w,**fit(dict(law=law,N=N),sizes,y,boot,k,method)))
    if fits:write(output,'scan_fits',fits)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,default=DATA/'scan')
    p.add_argument('--output',type=Path,default=BASE/'results')
    p.add_argument('--partial',action='store_true')
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    analyze(a.input,a.output,a.partial)
