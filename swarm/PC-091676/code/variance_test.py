"""Does the variance predicted by the displaced threshold vary with the
field residual? Post hoc paired-distribution check. Within a trial all
observables, both profiles and both time points form one cluster."""
from innovations import (np,load,STEPS,COUNTS,ensemble,measures,bands,OUT,M,
                         SIZES,json,tojson)

def pooled(V,Q):
    m=len(V)
    # Center each column and divide each by its own mean prediction.
    # The common slope is sum covariance divided by sum variance.
    def estimate(w):
        v,q,vs,vq,qs=[x for x in w]
        cov=np.sum((vq-v*q)/(v*v),axis=-1)
        var=np.sum((vs-v*v)/(v*v),axis=-1)
        assert np.all(var>0)
        return np.stack((cov/var,cov/V.shape[1],var/V.shape[1]),axis=-1)
    x=np.stack([V,Q,V*V,V*Q,Q*Q])
    t=x.sum(axis=1)
    # Delete all columns of one paired draw.
    z=estimate((t[:,None,:]-x)/(m-1))
    se=np.sqrt((m-1)*np.var(z,axis=0))
    est=estimate(t/m)
    return dict(slope=est[0],slope_se=se[0],covariance=est[1],
                covariance_se=se[1],prediction=est[2],prediction_se=se[2])

def calc(settings,n):
    d=load(settings,n,COUNTS)
    x=measures(bands(ensemble(n),1.))
    v=d['variance']
    q=((x-d['true']-d['linear'])*(n/M)**.75)**2
    assert np.all(v>0) and np.isfinite(q).all()
    row={}
    for t,s in enumerate(('launch','downstream')):
        f=row[s]={}
        for k,sl in [('cells',slice(0,8)),('contrasts',slice(8,10))]:
            u=v[:,t,sl]; w=q[:,t,sl]
            f[k]=pooled(u,w)
            f[k]['first']=pooled(u[:128],w[:128])
            f[k]['last']=pooled(u[128:],w[128:])
    return row
if __name__=='__main__':
    out={}
    for n in SIZES:
        out[n]={}
        for g,k in enumerate(('coarse','standard')):
            d=out[n][k]=calc(STEPS[g],n)
            for key in d:
                print(n,k,key,[(round(h['slope'],4),round(h['slope_se'],4))
                               for h in d[key].values()])
    with open(OUT/'variance_test.json','w') as f:json.dump(out,f,indent=1,default=tojson)

