"""Summaries for the direct field readout. All uncertainty is across independent
paired draws; different windows and A/B in one draw are never treated as replicates.
"""
from ensemble import np, OUT, SIZES, M, get_seed
from scipy.stats import t as student
from scipy.stats import binomtest
import json,csv

NAMES=['right','stationary','left','intensity','right_core','stationary_core','left_core']
STAGE=['launch','propagated','isolated']
def rms(a):return np.sqrt(np.mean(np.square(a)))
def se(x):return x.std(axis=0,ddof=1)/np.sqrt(len(x))
def compare(x,y):
    difference=x-y
    bias=difference.mean(axis=0)
    err=se(difference)
    return dict(mean_rmse=rms(bias),rms_se=rms(err),draw_rmse=rms(difference),
                max_mean_gap=abs(bias).max(),mean_absolute_error=np.mean(abs(bias)),
                signed_bias=np.mean(bias),max_se=err.max())

def get_pred(idx=-1):
    with np.load(OUT/'predictions.npz') as f:
        return f['edges'],f['cdf'][idx],f['clt_cov'][idx]

def pred_cells(pred,width,extent=2.):
    i=np.arange(int((4-extent)*8),int((4+extent)*8)+1,int(width*8))
    return np.diff(pred[:,:,i,:],axis=2)/width

def bands(raw,width):
    if width==.25:
        return raw['main'][:,:,:,8:24,:4]
    sl={.125:slice(0,32),.5:slice(32,40),1.:slice(40,44)}
    return raw['aux'][:,:,:,sl[width],:]

def contrasts(unit):
    # input ends in [two signs, stage, four unit windows covering [-2,2], obs]
    I,S=unit[...,1,3]-unit[...,2,3],unit[...,1,2]-unit[...,2,0]
    return np.stack((I[...,0,:]-I[...,1,:],S[...,0,:]-S[...,1,:]),axis=-1)

def wins(mask):
    n=len(mask)
    yes=int(np.sum(mask))
    a=binomtest(yes,n).proportion_ci(method='exact')
    return dict(total=n,yes=yes,ci95=[a.low,a.high])

def compare_direction(x,requested,alternative):
    """One coefficient per paired draw. A projection above .5 is closer in
    squared error to the requested profile than to the competing one."""
    d=requested-alternative
    a=((x-alternative)*d).reshape(len(x),-1).sum(axis=1)/np.sum(d*d)
    return dict(mean=a.mean(),se=se(a),sd=a.std(ddof=1),gap_rms=rms(d),
                closer=wins(a>.5))

def measures(raw,pred):
    ref=pred_cells(pred,.25)
    x=bands(raw,.25)
    C=contrasts(bands(raw,1.))
    E=contrasts(pred_cells(pred,1.))
    result=dict(draws=len(x),contrasts=C.mean(axis=0),se=se(C))
    for j,name in enumerate(('intensity','populations')):
        y=C[:,1,j]
        result[name]=dict(positive=wins(y>0),closer_than_free=wins(y>.5*(E[1,j]+E[2,j])),
                          quantiles=np.quantile(y,[.025,.5,.975]))
    result['joint_positive']=wins(np.all(C[:,1]>0,axis=1))
    for lab,sl in [('bands',slice(0,3)),('intensity',slice(3,4))]:
        launch,transport,free,iso=[ref[:,k,:,sl] for k in range(4)]
        result['projection_'+lab]=dict(
            launch=compare_direction(x[:,:,0,:,sl],launch,iso),
            isolated=compare_direction(x[:,:,2,:,sl],iso,launch),
            downstream=compare_direction(x[:,:,1,:,sl],transport,free),
            downstream_paired=compare_direction(x[:,0,1,:,sl]-x[:,1,1,:,sl],
                               transport[0]-transport[1],free[0]-free[1]))
    return result

def ensemble(n):
    ns=SIZES[n]
    old=OUT/f'ensemble_{n}_{ns}.npz'
    full=OUT/f'ensemble_{n}_256.npz'
    path=full if full.exists() else old
    with np.load(path) as f:
        data=dict(f)
    count=len(data['seed'])
    assert count==(256 if path==full else ns)
    assert np.array_equal(data['seed'],get_seed(n,np.arange(count)))
    if path!=old and old.exists():
        with np.load(old) as f:
            for k,v in data.items():assert np.array_equal(f[k],v[:ns]),(k,n)
    return data

def summarize_data(raw,n,pred,cov,writer=None):
    main=raw['main']
    ns=len(main)
    out=dict(n=n,pairs=ns)
    out['draws']=measures(raw,pred)
    initial=SIZES[n]
    if initial<ns:
        out['initial']=measures({k:a[:initial] for k,a in raw.items()},pred)
        out['fresh']=measures({k:a[initial:] for k,a in raw.items()},pred)
    for w in (.125,.25,.5,1.):
        x=bands(raw,w)
        ref=pred_cells(pred,w)
        sub={}
        for k,stage in enumerate(STAGE):
            y=ref[:,[0,1,3][k],:,:]
            sub[stage]=dict(bands=compare(x[:,:,k,:,:3],y[:,:,:3]),
                            intensity=compare(x[:,:,k,:,3],y[:,:,3]))
        sub['free_comparison']=dict(bands=compare(x[:,:,1,:,:3],ref[:,2,:,:3]),
                                    intensity=compare(x[:,:,1,:,3],ref[:,2,:,3]))
        sub['isolated_vs_requested']=dict(bands=compare(x[:,:,2,:,:3],ref[:,0,:,:3]),
                                          intensity=compare(x[:,:,2,:,3],ref[:,0,:,3]))
        if w==.25:
            sub['taper_drift']=compare(raw['taper'][:,:,:2,:,:3]-x[:,:,:2,:,:3],0.)
            sub['taper_vs_target']=compare(raw['taper'][:,:,:2,:,:3],ref[:,:2,:,:3])
            sub['core_launch']=compare(main[:,:,0,8:24,4:],ref[:,0,:,4:])
            sub['core_propagated']=compare(main[:,:,1,8:24,4:],ref[:,1,:,4:])
        out[f'width_{w}']=sub
    C=contrasts(bands(raw,1.))
    theory=contrasts(pred_cells(pred,1.))
    bar=C.mean(axis=0)
    err=se(C)
    h=student.ppf(.975,ns-1)*err
    out.update(contrast_mean=bar,contrast_se=err,contrast_ci95=np.stack([bar-h,bar+h],axis=-1),
               contrast_target=theory[[0,1,3]],contrast_free=theory[2],
               scaled_sd=C.std(axis=0,ddof=1)*np.sqrt(n/M),
               scaled_sd_prediction=np.diagonal(cov,axis1=1,axis2=2)**.5,
               scaled_cov=np.array([np.cov(C[:,j].T,ddof=1)*n/M for j in (0,1)]),
               predicted_cov=cov,check_max=np.max(abs(raw['checks']),axis=(0,1,2)))
    if writer is not None:
        predmain=pred_cells(pred,.25,4.)
        mn=main.mean(axis=0)
        std=se(main)
        for a,prof in enumerate('AB'):
            for k,stage in enumerate(STAGE):
                for j in range(32):
                    for v,label in enumerate(NAMES):
                        writer.writerow([n,ns,prof,stage,-4+.25*j,-3.75+.25*j,label,
                            *[f'{c:.10g}' for c in [predmain[a,[0,1,3][k],j,v],
                                                   predmain[a,[0,2,0][k],j,v],
                                                   mn[a,k,j,v],std[a,k,j,v]]]])
    return out

def tojson(obj):
    if isinstance(obj,(np.integer,np.floating)):return obj.item()
    if isinstance(obj,np.ndarray):return obj.tolist()
    raise TypeError(type(obj))

def main():
    e,pred,cov=get_pred()
    e,predpre,covpre=get_pred(-2)
    summary=dict(quadrature_change=dict(
        quarter_max=np.max(abs(pred_cells(pred,.25,4.)-pred_cells(predpre,.25,4.)),axis=(0,1,2)),
        contrasts=contrasts(pred_cells(pred,1.))-contrasts(pred_cells(predpre,1.)),
        cov=cov-covpre))
    print('quadrature change',summary['quadrature_change'])
    with open(OUT/'cells.csv','w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['N','paired_draws','profile','stage','X_left','X_right','quantity',
                         'prediction','alternative','field_mean','field_se'])
        for n,ns in SIZES.items():
            if not any((OUT/f'ensemble_{n}_{s}.npz').exists() for s in (ns,256)):continue
            obj=summarize_data(ensemble(n),n,pred,cov,writer)
            summary[n]=obj
            print('N, pairs, diagnostics',n,obj['pairs'],obj['check_max'])
            for key in ('contrast_mean','contrast_target','contrast_free','contrast_se','scaled_sd','scaled_sd_prediction'):
                print(key,np.round(obj[key],6))
            for key,row in obj['width_0.25'].items():
                if 'bands' in row:
                    print(key, [np.round([row[obs][k] for k in ['mean_rmse','rms_se','draw_rmse']],6) for obs in ['bands','intensity']])
                else: print(key,np.round([row[k] for k in ['mean_rmse','rms_se','draw_rmse']],6))
    with open(OUT/'summary.json','w') as f:json.dump(summary,f,indent=1,default=tojson)

if __name__=='__main__':main()
