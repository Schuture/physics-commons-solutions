"""Replay the first large certified pairs by direct field-only measurements.
No analytic scattering data enter measure(). Files contain q, dx only in
profile-index then time-index order. See large-pairs.md.
"""
from ensemble import OUT,np,get_seed,M,draw,ZC,TF,field,read,probe_grid,loga,time,argparse
from audit import winding
from analyze import tojson
import json

def save(n,i):
    with np.load(OUT/f'big_input_{n}_{i}.npz') as f:d=dict(f)
    length=float(d['L']);z,zet,y=d['poles'],d['zeta'],d['y']
    nx=48*n
    dx=length/nx
    x=np.arange(-nx,nx+1)*dx
    q=np.stack([[field(z,zet,w,t,x,cutoff=50) for t in (0.,length/2)] for w in y])
    np.savez_compressed(OUT/f'big_fields_{n}_{i}.npz',q=q,dx=dx)
    print(n,i,'synthesized',time.strftime('%T'),flush=True)

def instrument(v,dx,nang):
    # set the number of angular samples by the measured length
    a=int(len(v)//2)
    o=read(v,dx,[(0,a),(a,2*a)],probe_grid(ZC,nang))
    return o
def hard(v,dx,refine=1):
    a=int(len(v)//2)
    n=max(1024,2**int(np.ceil(np.log2(a*dx))))*refine
    p=probe_grid(ZC,n,(.245,))
    x=[]
    for i in [0,a]:
        t=loga(v[i:i+a+1],dx,p[:,0]).imag
        x.append([winding(t[:,::j]) for j in [1,2]])
    return np.array(x)
def measure(q,dx,detail=False):
    assert q.shape[:2]==(2,2) and q.ndim==3
    raw=[];hh=[];steps=[]
    for row in q.reshape(4,-1):
        raw.append([instrument(row[::2],2*dx,48),
                    instrument(row[::2],2*dx,192),
                    instrument(row,dx,192)])
        h=1
        while True:
            ans=hard(row[::2],dx*2,h)
            if np.max(abs(ans[:,0,0]-ans[:,1,0]))==0. and np.max(ans[:,0,1])<2.:
                break
            if h>=4:break
            h*=2
        steps.append(h)
        hh.append(ans)
        if detail:print('direct scans',len(hh),time.strftime('%T'),flush=True)
    a=np.array(hh).reshape(2,2,2,2,2,3)
    return dict(soft=np.array(raw).reshape(2,2,3,2,4),hard=a[:,:,:,0,0],half=a[:,:,:,1,0],
                largest_increment=a[:,:,:,0,1],half_increment=a[:,:,:,1,1],
                angular_multiplier=steps,q0=q[:,:,[0,q.shape[-1]//2,-1]])
def compare(n,i,raw):
    with open(OUT/f'big_proof_{n}_{i}.json') as f:d=json.load(f)
    hard=np.array(d['counts'])[...,1]
    target=np.array(d['charges'])
    err=abs(raw['soft']-target[:,:,None,:,:])
    h=np.array(d['q0']).reshape(2,2,3,2)
    errpoint=abs(raw['q0']-h[...,0]-1j*h[...,1])
    result=dict(max_errors=err.max(axis=(0,1,3)),hard_disagree=np.sum(raw['hard']!=hard),
                half_disagree=np.sum(raw['half']!=hard),max_increment=raw['largest_increment'].max(),
                max_half_increment=raw['half_increment'].max(),max_point_error=errpoint.max(),
                angular_multiplier=raw['angular_multiplier'])
    if i==0:
        from analyze import ensemble,bands
        obs=bands(ensemble(n),1.)[0,:,:2,1:3]
        result['production_max_delta']=abs(obs-target).max(axis=(0,1,2))
    print(n,result,flush=True)
    np.savez_compressed(OUT/f'big_scans_{n}_{i}.npz',**raw)
    with open(OUT/f'big_read_{n}_{i}.json','w') as f:json.dump(result,f,indent=1,default=tojson)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,nargs='+',default=[4096])
    p.add_argument('--i',type=int,default=0)
    p.add_argument('--synthesize',action='store_true')
    p.add_argument('--summary',action='store_true')
    args=p.parse_args()
    for n in args.n:
        i=args.i
        if args.synthesize:save(n,i)
        if args.summary:
            with np.load(OUT/f'big_scans_{n}_{i}.npz') as f:a=dict(f)
        else:
            with np.load(OUT/f'big_fields_{n}_{i}.npz') as f:a=measure(f['q'],float(f['dx']),True)
        compare(n,i,a)

