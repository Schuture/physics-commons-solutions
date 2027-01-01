"""Change spatial/angle sampling and cutoff; cross-check a with counts via winding."""
from ensemble import np,OUT,TMP,ANG,RAD,draw,M,TF,grid,field,get_seed,probe_grid,read,intervals,ZC
from field import loga
import time,json
from analyze import tojson,rms

def winding(phase):
    step=np.angle(np.exp(1j*(np.roll(phase,-1,axis=-1)-phase)))
    return np.rint(np.sum(step,axis=-1)/(2*np.pi)),np.max(abs(step),axis=-1)

def diagnostic(x):
    return dict(rms=rms(x),peak=abs(x).max(),mean=np.mean(x))

def audit(n,i,sign,stage):
    seed=get_seed(n,i)
    z,zet,y=draw(n,seed)
    y=y[sign][0]
    t=TF*n/M if stage else 0.
    xf,h=grid(n,48)
    x=xf[::2]
    actual=field(z,zet,y,t,x)
    fine=field(z,zet,y,t,xf,cutoff=52)
    chopped=field(z,zet,y,t,x,cutoff=30)
    p=probe_grid(ZC,ANG,RAD)
    p2=probe_grid(ZC,4*ANG,RAD,alpha=.741)
    p3=probe_grid(ZC,2*ANG,(.21,.275),alpha=.718)
    b1=intervals(n,.25)
    b2=intervals(n,.25,48)
    nom=read(actual,2*h,b1,p)
    finegrid=read(fine,h,b2,p)
    changed=read(actual,2*h,b1,p2)
    changed_bin=read(actual,2*h,b1,p3)
    # Count zeros by the winding of a at radius .245 (away from both patches).
    # Use decimation on the same probe circle for the aliasing diagnostic.
    count=[];stability=[];maxangle=[]
    nang=max(1024,n)
    for a,b in b1:
        phase=loga(actual[a:b+1],2*h,probe_grid(ZC,nang,(.245,))[:,0]).imag
        num,inc=winding(phase)
        low,_=winding(phase[:,::2])
        count.append(num/((b-a)*2*h))
        stability.append(num-low)
        maxangle.append(inc)
    return dict(n=n,seed=seed,sign=sign,stage=stage,
                synth=np.array([abs(actual-fine[::2]).max(),abs(actual-chopped).max(),
                                np.linalg.norm(actual-fine[::2])/np.linalg.norm(actual)]),
                grid=finegrid-nom,angular=changed-nom,shell=changed_bin[:,:3]-nom[:,:3],
                hard=np.array(count)-nom[:,:3],winding_delta=np.array(stability),
                winding_max=np.array(maxangle),observed=nom)

COUNTS={128:6,512:4,2048:2,4096:1}
def main():
    out={}
    work=TMP.parent/'audit'
    work.mkdir(exist_ok=True)
    for n,ns in COUNTS.items():
        rows=[]
        for i in range(ns):
            for sign in [1,-1]:
                for stage in [0,1]:
                    f=work/f'{n}_{i}_{sign}_{stage}.npz'
                    if not f.exists():
                        row=audit(n,i,sign,stage)
                        np.savez(f,**row)
                    with np.load(f) as v:rows.append(dict(v))
                    print(n,i,sign,stage,time.strftime('%T'),flush=True)
        raw={k:np.stack([row[k] for row in rows]) for k in rows[0]}
        np.savez_compressed(OUT/f'audit_{n}.npz',**raw)
        dct=out[n]=dict(windows=len(rows)*16,field_max=np.max(raw['synth'],axis=0))
        for k in ['grid','angular']:
            dct[k]=dict(bands=diagnostic(raw[k][:,:,:3]),intensity=diagnostic(raw[k][:,:,3]),
                        core=diagnostic(raw[k][:,:,4:]))
        for k in ['shell','hard']:dct[k]=diagnostic(raw[k])
        dct['unstable_windings']=np.count_nonzero(raw['winding_delta'])
        dct['n_windings']=raw['winding_max'].size
        dct['max_adjacent_angle']=abs(raw['winding_max']).max()
        with open(OUT/'audit.json','w') as f:json.dump(out,f,indent=1,default=tojson)
        print(json.dumps(dct,default=tojson),flush=True)
if __name__=='__main__':main()
