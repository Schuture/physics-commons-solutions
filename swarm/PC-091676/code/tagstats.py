"""Descriptive tracer noise and time-variance diagnostics. One pair of
endpoints per independent background, standard errors across backgrounds.
"""
from tag import OUT,np,json,tojson,argparse,SCHEDULE
from analyze import rms,se
def stats(x):
    return dict(mean=x.mean(axis=0),se=se(x),sd=x.std(axis=0,ddof=1))
def summary(a,t):
    lo,mid,base,y,z=a.T
    inc=np.diff(a,axis=1)/np.sqrt(t/2)
    scaled=a/np.sqrt(t)
    return dict(samples=len(a),positions=stats(a),moment2=stats(scaled**2),
        rate=stats((lo*lo+z*z)/(2*t)),half_time_rate=stats((mid*mid+y*y)/t),
        increment_rate=stats(np.mean(inc*inc,axis=1)),
        vs_actual_origin=stats(((lo-base)**2+(z-base)**2)/(2*t)),
        difference_rate=stats((z-lo)**2/(2*t)),
        pinned_msd=stats(base**2),
        covariances=stats(scaled[:,:,None]*scaled[:,None,:]),
        increments=stats(inc[:,:,None]*inc[:,None,:]),
        end_gaussian=stats((lo**4+z**4)/(6*t*t)),
        end_quantiles=np.quantile(np.r_[lo,z]/np.sqrt(t),[.025,.1,.5,.9,.975]))
def comparison(a,b):
    d=abs(a-b)
    return dict(maximum=d.max(),rms=rms(d),median=np.median(d),q99=np.quantile(d,.99),
                over_1=int(np.sum(d>1)),over_point01=int(np.sum(d>.01)))
def analyze(n):
    out=dict(n=n,t=n/8)
    values={}
    for g,(total,den,wide,cut) in SCHEDULE.items():
        with np.load(OUT/f'tag_{n}_{g}.npz') as f:v=dict(f)
        assert len(v['jost'])==total
        row=dict(den=den,width=wide,cutoff=cut,draws=total,max_field_check=v['check'].max(),
           max_det_error=v['info'][:,1].max(), max_endpoint_mass=v['predensity'][:,:,4].max(),
           max_jost_endpoint_mass=v['jost'][:,:,4].max(),
           max_jost_mismatch=v['jost'][:,:,5].max(),sd_width_mean=v['jost'][:,:,3].mean(axis=0))
        for lab in ('predensity','jost','coarse','fourth'):
            a=v[lab][:,:,0]
            row[lab]=summary(a,n/8)
            if lab!='predensity':
                row[lab+'_error']=comparison(a,v['predensity'][:,:,0])
        for j,s in ((1,'max'),(2,'median')):
            row['jost_'+s]=summary(v['jost'][:,:,j],n/8)
        out[g]=row
        values[g]=v
        print(n,g,'direct rate',row['jost']['rate'],'half',row['jost']['half_time_rate'],
              'vs origin',row['jost']['vs_actual_origin'],'error',row['jost_error'],flush=True)
        print('coarse',row['coarse_error'],'fourth',row['fourth_error'],flush=True)
    d=values['fine']
    out['fine_vs_prod']={k:comparison(d[k][:,:,0],values['prod'][k][:len(d[k]),:,0])
                         for k in ('predensity','jost')}
    print(n,out['fine_vs_prod'],flush=True)
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',nargs='+',type=int,default=[512,1024])
    a=p.parse_args()
    data={str(n):analyze(n) for n in a.n}
    with open(OUT/'tag_summary.json','w') as f:json.dump(data,f,default=tojson,indent=1,allow_nan=False)

