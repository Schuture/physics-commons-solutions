"""Paired configuration bootstrap for the two relative fits.

The 16 protocols stay fixed. At each protocol draw large boxes with
replacement for B3, B3_pw, and w0, keeping those observations together.
Independently resample the full list of accepted small boxes with replacement.
Re-bin their modes at the redrawn w0 and recompute the shear IQR on
the same sampled indices. A draw can have zero modes.
"""
import numpy as np
from regression import MODELS


def _fit(y,p,x):
    u,v = p/y,x/y
    uu,vv,uv = (u*u).sum(1), (v*v).sum(1), (u*v).sum(1)
    s,t = u.sum(1), v.sum(1)
    det=uu*vv-uv*uv
    det=np.where(det>np.finfo(float).eps*uu*vv,det,np.nan)
    return (vv*s-uv*t)/det, (uu*t-uv*s)/det


def bootstrap(inputs,labels,nb):
    rng=np.random.default_rng(11568)
    y,p,n,A,iqr=np.zeros((5,nb,len(inputs)))
    for col,(rates,ids,modes,moduli) in enumerate(inputs):
        i=rng.integers(len(rates),size=(nb,len(rates)))
        scale=rates.w0.to_numpy()[i].mean(1)
        y[:,col]=rates.B3.to_numpy()[i].mean(1)*scale**2
        p[:,col]=rates.B3_pw.to_numpy()[i].mean(1)*scale**2
        j=rng.integers(len(ids),size=(nb,len(ids)))
        quantiles=np.quantile(moduli[j],[.25,.50,.75],axis=1)
        width=(quantiles[2]-quantiles[0])/1.3489795
        iqr[:,col]=1024*np.mean((width/quantiles[1])**2,axis=1)
        top=[]; bot=[]
        for key in ids:
            w=np.sort(modes.omega.to_numpy()[modes.seed.to_numpy()==key])
            top.append(np.searchsorted(w,.50*scale,side="right"))
            bot.append(np.searchsorted(w,.15*scale,side="left"))
        def density(count):
            return np.take_along_axis(np.asarray(count).T,j,axis=1).mean(1)/1024
        n[:,col]=density(top)
        A[:,col]=(n[:,col]-density(bot))*5/(.50**5-.15**5)

    result=[]
    for label,x in (("n",n),("A4",A)):
        def save(key,arr):
            vals=arr[np.isfinite(arr)]
            limits=np.percentile(vals,[2.5,50.,97.5]) if len(vals) else [np.nan]*3
            result.append(dict(variable=label,statistic=key,B=nb,valid=len(vals),
                               invalid=nb-len(vals),p025=limits[0],median=limits[1],p975=limits[2]))
        a,b=_fit(y,p,x)
        save("a",a)
        save("b",b)
        held=np.empty_like(y)
        singles=np.empty_like(y)
        alone=np.empty_like(y)
        shear=np.empty_like(y)
        for model in MODELS:
            test=labels==model
            train=~test
            aa,bb=_fit(y[:,train],p[:,train],x[:,train])
            held[:,test]=aa[:,None]*p[:,test]+bb[:,None]*x[:,test]
            for z,arr in ((x,singles),(p,alone),(iqr,shear)):
                v=z[:,train]/y[:,train]
                coeff=v.sum(1)/(v*v).sum(1)
                arr[:,test]=coeff[:,None]*z[:,test]
        def score(pred):
            return np.abs(np.log10(np.where(pred>0,pred/y,np.nan))).mean(1)
        cv=score(held)
        save("lomo_dex",cv)
        save("delta_vs_local_relative",cv-score(singles))
        save("delta_vs_PW_relative",cv-score(alone))
        save("IQR_relative_dex",score(shear))
        save("delta_vs_IQR_relative",cv-score(shear))
        # With no positive x at a state, a 16-state log slope is undefined.
        lx=np.log10(np.where(x>0,x,np.nan))
        lx-=lx.mean(1,keepdims=True)
        save("slope", (lx*np.log10(y)).sum(1)/(lx**2).sum(1))
    return result
