"""Quick numerical audit of archived observations. Only NumPy is required.
No field synthesis or transport solver is imported. This verifies the
bookkeeping and uses the certificate midpoints as supplied. For the proofs
of these midpoints use the separate verifiers in reproduce.sh.
"""
from pathlib import Path
import json,subprocess,sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'results'
def require(x):
    if not x:raise ArithmeticError("archive comparison failed")
def load(name):
    return json.loads((DATA/(name+'.json')).read_text())
def samples(name,key):
    with np.load(DATA/(name+'.npz'),allow_pickle=False) as f:return f[key]
def con(v):
    # pair, arm, plane, cell, observable. Two cells meeting at X=0.
    d=v[:,0]-v[:,1]
    return np.stack([d[:,:,0,3]-d[:,:,1,3],d[:,:,0,2]-d[:,:,1,0]],axis=-1)
def pair_stats(x):
    return np.stack([x.mean(axis=0),x.std(axis=0,ddof=1)/len(x)**.5],axis=1)
def rms(x):
    return np.sqrt(np.mean(x*x,axis=0))
def fmt(x):
    return ' '.join(f'{v:.8g}' for v in np.ravel(x))

def audit():
    calc=json.loads(subprocess.check_output([sys.executable,str(ROOT/'certificate'/'compare.py')]))
    require(calc==load('comparison'))
    print("Exact arithmetic comparison of archived bounds agrees")
    print("N     C          SE         S          SE         RMS differences vs midpoints")
    for n in (128,512,2048,4096):
        x=samples(f'ensemble_{n}_256','aux')[:,:,:2,41:43,:]
        require(x.shape==(256,2,2,2,4))
        rx=con(x)[:,1]
        trials=load(f'certified_{n}')
        require(len(trials)==256 and all(j['i']==i for i,j in enumerate(trials)))
        mid=con(np.array([j['charges'] for j in trials]))[:,1]
        print(f'{n:<5}',fmt(pair_stats(rx)),fmt(rms(rx-mid)))
        if n==512:observed=rx[:64]
        if n>=512:require(np.all(mid-4e-10>[.225,.0425]))
        if n==4096:
            require(np.all(rms(abs(rx-mid)+4e-10)<[4.24e-7,1.598e-6]))
            np.testing.assert_allclose(pair_stats(rx),[[.44222,.00147],[.08354,.00022]],rtol=0,atol=.000005)
    for name in ('main','refine'):
        pred=con(samples('forecast_'+name,'val'))[:,2]
        err=rms(pred-observed)
        corr=[np.corrcoef(x,y)[0,1] for x,y in zip(pred.T,observed.T)]
        ref=load('forecast')[name]['kinetic']
        np.testing.assert_allclose(err,ref['error']['rms'],rtol=1e-10)
        np.testing.assert_allclose(corr,ref['corr'],rtol=1e-10)
        print('Launch forecast',name,'RMS',fmt(err),'correlation',fmt(corr))
    counts=np.array(load('big_proof_512_0')['counts'])[...,1]
    require(counts.size==24)
    for grid in ('coarse','base','fine'):
        v=[]
        for arm in range(2):
            with np.load(DATA/f'forward_{grid}_{arm}.npz') as f:
                for col in (0,2):require(np.array_equal(f['winding'][...,col,:],counts[arm]))
                v.append(f['val'])
        cs=con(np.array([v]))[0]
        np.testing.assert_allclose(cs,load('forward')[grid]['contrasts'],rtol=1e-10)
        print('Time stepper',grid,'24 counts agree at both angular spacings, output',fmt(cs[1]))
    with np.load(DATA/'stitch_main.npz') as f:
        j=list(f['cases']).index('noisy')
        value=pair_stats(con(f['rx'][:,j,:,:,17:19,:])[:,1])
        np.testing.assert_allclose(value,[[.38748,.02891],[.07824,.00488]],rtol=0,atol=.000005)
        print('Four slices / combined errors, C SE S SE',fmt(value))
    print('PASS')

if __name__=='__main__':audit()

