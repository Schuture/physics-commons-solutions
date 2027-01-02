"""Use preassigned independent streams. Report unconditional order statistics
as well as deliberately selected matches to five-decimal bins."""
from optics import *
from review_scan import targets
import json
import multiprocessing as mp
import argparse

COUNT = 32768

def example(k,index):
    # Return the full frame at the specified zero-based trial.
    rng = np.random.default_rng(20261231+k)
    rng.standard_normal(128*index)
    return frame(8,8,rng)

def run(k):
    r = np.random.default_rng(20261231+k)
    z = np.empty(COUNT)
    err = 0.
    low = 1.
    for i in range(COUNT):
        b = pair(frame(8,k,r))
        p = mass(b)
        low = min(low,p.min())
        if p.min()<2e-13:
            p = mass_mp(b)
        assert p.min()>0
        z[i], e = spectrum(p)
        err = max(err,e)
    target = targets[k]
    trip = z[:3*(COUNT//3)].reshape((-1,3))
    wins = np.flatnonzero(np.round(trip.min(1),5)==target)
    groups = []
    for j in wins[:2]:
        idx = int(j*3+np.argmin(trip[j]))
        b = pair(example(k,idx)[:,:k])
        check = checked(b, high=True,dense=True)
        assert abs(check['gap']-z[idx])<1e-10
        groups.append(dict(first=int(j*3),values=trip[j].tolist(),index=idx,check=check))
    best = int(np.argmin(z))
    chk = checked(pair(example(k,best)[:,:k]), high=True,dense=True)
    assert abs(chk['gap']-z[best])<1e-10
    return dict(k=k, seed=20261231+k, n=COUNT, target=target, best_index=best, best=chk,
                max_residual=err, min_p=float(low), below=int((z<target-.000005).sum()),
                rounded_hits=int(np.sum(np.round(z,5)==target)), triple_hits=len(wins),
                matches=groups, quantiles={str(a):float(np.quantile(z,a))
                   for a in [0,.01,.05,.25,.5,.75,.95,.99,1.]})

if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--workers',type=int,default=3)
    args = p.parse_args()
    with mp.Pool(args.workers) as pool:
        out = pool.map(run,(2,4,8))
    text = json.dumps(out,indent=2)
    (DATA/'haar.json').write_text(text+'\n')
    print(text)
