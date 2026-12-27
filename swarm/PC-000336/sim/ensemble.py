"""Compute tagged spectral averages. One row per draw, including empty draws.
Examples in README. Set OPENBLAS_NUM_THREADS=1 before running.
"""
from maxwell import *
import argparse
from pathlib import Path
import time, json

def single_seed(seed,P,j,pp):
    # Arrays coincide across grid refinements and twists, and sample prefixes agree.
    return np.random.default_rng(np.random.SeedSequence([seed,P,j,round(pp*10**8)]))
def draw(seed,P,j,p):
    rng=single_seed(seed,P,j,p)
    # Tag site 0 is always present. Integrate its strength analytically.
    n=rng.binomial(P**3-1,p)
    others=rng.choice(P**3-1,n,replace=False)+1
    pos=np.stack(np.unravel_index(np.r_[0,others],(P,P,P)),axis=1)
    return pos,8*rng.random(n)
def run(N,P,order,theta,f,spec,seed,path,progress=False,registration=0.):
    host=Host(N,order=order,registration=registration)
    t=time.time()
    kern=Kernel(host,P,theta,f)
    print('kernel',N,P,host.B,'s',round(time.time()-t,1),'asymmetry %.2g'%kern.hermitian,flush=True)
    with open(path,'w') as stream:
        info=dict(N=N,P=P,order=order,theta=theta,f=f,
            spec=spec,seed=seed,asym=kern.hermitian,B=host.B)
        if registration:info.update(registration=registration)
        stream.write(json.dumps(info)+'\n')
        for p,n in [(0.,1)]+spec:
            for j in range(n):
                pos,u=draw(seed,P,j,p)
                roots=kern.roots(pos,u,diagnostic=(j%25==0))
                stream.write(json.dumps([p,j,len(pos),roots.tolist()],separators=(',',':'))+'\n')
                if progress and (j+1)%64==0:
                    stream.flush()
                    print('draws',N,P,p,j+1,round(time.time()-t,2),flush=True)
        print('total',N,P,round(time.time()-t,2),flush=True)
def load(path):
    with open(path) as stream:
        meta=json.loads(next(stream))
        lines=list(map(json.loads,stream))
    return meta,lines
def main():
    p=argparse.ArgumentParser()
    p.add_argument('dir',type=Path)
    p.add_argument('N',type=int)
    p.add_argument('minside',type=int)
    p.add_argument('maxside',type=int)
    p.add_argument('--spec',type=str,nargs='*',default=['0.006,256'])
    p.add_argument('--seed',type=int,default=3362026)
    p.add_argument('--f',type=float,default=F0)
    p.add_argument('--theta',type=float,nargs=3,default=[.25]*3)
    p.add_argument('--order',type=int,default=6)
    p.add_argument('--registration',type=float,default=0.)
    p.add_argument('--step',type=int,default=1)
    p.add_argument('--progress',action='store_true')
    a=p.parse_args()
    a.dir.mkdir(exist_ok=True,parents=True)
    spec=[(float(s.split(',')[0]),int(s.split(',')[1])) for s in a.spec]
    for P in range(a.minside,a.maxside+1,a.step):
        run(a.N,P,a.order,a.theta,a.f,spec,a.seed,
            a.dir/('N%02dP%02d.jsonl'%(a.N,P)),a.progress,a.registration)
if __name__=='__main__':main()
