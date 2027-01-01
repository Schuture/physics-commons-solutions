"""Paired estimates, shifts, and convergence checks for the launch experiments.
A single unit of replication is an input pair. No fit to an output is made.
"""
from analyze import (OUT, np, M, compare, contrasts, rms, se, get_pred,
                     pred_cells, tojson, student)
from transmit import SUITES
import json
def with_uncertainty(x):
    m=x.mean(axis=0)
    err=se(x)
    ci=student.ppf(.975,len(x)-1)*err
    return dict(mean=m,se=err,ci95=np.stack((m-ci,m+ci),axis=-1),
                sd=x.std(axis=0,ddof=1),max_abs=abs(x).max(axis=0),rms=np.mean(x*x,axis=0)**.5)
def con(x):return contrasts(x[...,16:20,:])
def diff(x,y):
    e=x-y
    def summary(d):
        return dict(mean_rmse=rms(d.mean(axis=0)),rms_se=rms(se(d)),
                    draw_rmse=rms(d),max_abs=abs(d).max())
    return dict(contrast=with_uncertainty(con(e)),bands=summary(e[...,:16,:3]),
                intensity=summary(e[...,:16,3]))
def results(v,ref,pred,n,period):
    first=v[:,:,:,:16,:]
    tar=pred_cells(pred,.25)[:,:2,:,:4]
    free=pred_cells(pred,.25)[:,2,:,:4]
    d=dict(contrast=with_uncertainty(con(v)),shift=diff(v,ref))
    for stage in [0,1]:
        d[['launch','propagated'][stage]]=dict(
            band=compare(first[:,:,stage,:,:3],tar[:,stage,:,:3]),
            intensity=compare(first[:,:,stage,:,3],tar[:,stage,:,3]))
    d['free']=dict(band=compare(first[:,:,1,:,:3],free[...,:3]),
                   intensity=compare(first[:,:,1,:,3],free[...,3]))
    # Full-period Jensen population differences in counts, not densities.
    g=v[...,-1,:3]*(period*n/M)
    g0=ref[...,-1,:3]*(period*n/M)
    d['full_period']=dict(vs_ref_rms=np.mean((g-g0)**2,axis=(0,1,3))**.5,
        pair_gap_rms=np.mean((g[:,0]-g[:,1])**2,axis=(0,2))**.5,
        ref_pair_gap_rms=np.mean((g0[:,0]-g0[:,1])**2,axis=(0,2))**.5)
    return d
def format_summary(name,row):
    a,b=row['contrast'],row['shift']['contrast']
    x=np.array([a['mean'],a['se'],b['mean'],b['se']])[:,1]
    print('  ',name,'propagated estimates, SE, shift, SE',np.round(x.reshape(-1),8),flush=True)
def stats(checks):
    flat=checks.reshape(-1,checks.shape[-1])
    return dict(mean=flat.mean(axis=0),rms=np.mean(flat**2,axis=0)**.5,max_abs=abs(flat).max(axis=0),
                quantiles=np.quantile(flat,[.5,.95,.99],axis=0))
def digest(key,group,pred):
    pilot=(key=='pilot')
    z=OUT/f'{key}_{group}.npz'
    with np.load(z) as f:data=dict(f)
    s=len(data['val'])
    if pilot:
        from pilot import N,GRIDS,CONDITIONS
        n,period=N,8
        den,steps,pairs=GRIDS[group]
        assert s==pairs
        names=tuple(data['conditions'])
        assert names==CONDITIONS
        arrays={k:data[k].swapaxes(1,2) for k in ('val','checks','rx')}
        ref=data['ref']
        checks=stats(data['design'])
    else:
        n,pairs,names,den,steps,order,period=SUITES[group]
        assert names==tuple(data['cases']) and s==pairs
        arrays=data
        ref=data['ref'][:,0]
        assert np.max(abs(data['ref']-ref[:,None]))<1e-11
        checks=None
    print(key,group,'N',n,'pairs',s)
    d=dict(n=n,pairs=s,period=period,density=den,steps_per_N=steps,design=checks,
           reference=results(ref,ref,pred,n,period))
    format_summary('dressed',d['reference'])
    rows={}
    for j,name in enumerate(names):
        v=arrays['val'][:,j]
        r=results(v,ref,pred,n,period)
        r['checks']=stats(arrays['checks'][:,j])
        format_summary(name,r)
        d[name]=r
        rows[name]=v
        if pilot:
            rx=arrays['rx'][:,j]
            r=results(rx,ref,pred,n,period)
            r['receiver_effect']=diff(rx,v)
            d[name+'_received']=r
            rows[name+'_received']=rx
            format_summary(name+'_received',r)
    return d,rows
def describe(key,pred):
    groups=['main','strang','time','fine','guard','large'] if key=='tx' else ['main','fine']
    out={};data={}
    for g in groups:out[g],data[g]=digest(key,g,pred)
    checks={}
    for g in groups[1:]:
        if g=='large':continue
        for base in (('main','time') if g=='fine' and key=='tx' else ('main',)):
            check={}
            for name,v in data[g].items():
                # A longer period has a different spectral noise grid but the
                # same macroscopic observation cells. Compare those only.
                u=data[base][name][:len(v)]
                d=diff(v,u);check[name]=d
                a=d['contrast']
                print('  comparison',g,'minus',base,name,'mean',a['mean'][1],'rms',a['rms'][1])
            checks[g+'_minus_'+base]=check
    out['comparisons']=checks
    if key=='tx':
        # Preliminary noise schedule shared a draw at lag two. Only raw means
        # are compared here. All noisy estimates above use separate streams.
        orig={}
        for g in groups:
            path=OUT/f'tx_legacy_{g}.npz'
            if not path.exists():continue
            orig[g]={}
            with np.load(path) as z:
                for i,name in enumerate(z['cases']):
                    v=data[g][name];a=z['val'][:,i]
                    if 'p0' not in name:
                        assert np.allclose(v,a,atol=1e-11,rtol=0.)
                        continue
                    assert np.allclose(v[:,0],a[:,0],atol=1e-11,rtol=0.)
                    orig[g][name]=dict(initial_mean=con(a).mean(axis=0),
                                     corrected_minus_initial=con(v-a).mean(axis=0))
        out['legacy']=orig
    return out
def scale(n,k,bw):
    # In ps, W, km, ns, GHz. Identification of x and t in the documentation.
    tau=k/(2*np.pi*bw*.001)
    p=22/(1.3*tau**2)
    return dict(n=n,k=k,bandwidth_GHz=bw,time_unit_ps=tau,power_unit_W=p,
        km=n/(M*1.3*p),period_ns=8*n/M*tau*.001,
        IQ_rate_GSa_s=1000*8*M/tau,cell_ns=n/M*tau/1000)
def save(name,value):
    with open(OUT/f'{name}.json','w') as f:json.dump(value,f,indent=1,default=tojson)
if __name__=='__main__':
    from argparse import ArgumentParser
    ap=ArgumentParser()
    ap.add_argument('--experiments',nargs='+',default=['pilot','tx'])
    a=ap.parse_args()
    pred=get_pred()[1]
    for key in a.experiments:save(key+'_summary',describe(key,pred))
    from pilot import T,TAU,K,KR,KM,PS,NDAC,NADC,PERIOD
    info=dict(physical_examples=[scale(n,k,bw) for n in (128,256) for k in (6,10,14) for bw in (15,50,100)],
              pilot=dict(t=T,tau_ps=TAU,period_ns=TAU*PERIOD*.001,power_unit_W=PS,
                         k=K,kr=KR,km=KM,TX_rate_GSa_s=1000*NDAC/PERIOD/TAU,
                         RX_rate_GSa_s=1000*NADC/PERIOD/TAU))
    save('physical',info)
