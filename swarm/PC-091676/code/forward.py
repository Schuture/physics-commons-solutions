"""Independent propagation and receiver check for a single large pair.
Separate stages. The forward stage reads q, dx and t only. The comparison
stage has the certified observations and the high-resolution reference.
"""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
from pathlib import Path
import numpy as np
import argparse,multiprocessing as mp,time,json
from propagate import evolve
from field import read,probe_grid,loga

OUT=Path(__file__).resolve().parents[1]/'results'
G={'base':(16,512),'fine':(16,768),'coarse':(12,512)}
N=512
def launch():
    from field import field
    with np.load(OUT/'big_input_512_0.npz') as z:
        L=float(z['L'])
        for den in sorted(set(a[0] for a in G.values())):
            dx=L/(N*den)
            x=np.arange(-4*den*N,4*den*N)*dx
            w=np.stack([field(z['poles'],z['zeta'],u,0.,x,cutoff=50) for u in z['y']])
            np.savez_compressed(OUT/f'forward_input_{den}.npz',q=w,dx=dx,t=L/2)

def measurement(w,dx):
    """Takes just the two consecutive central cells, including endpoints."""
    Z=[-.5+1j,1j,.5+1j]; n=(len(w)-1)//2
    assert len(w)==2*n+1 and n%2==0
    val=read(w,dx,[(0,n),(n,2*n)],probe_grid(Z,192))
    arg=[]
    for k in (0,n):
        m=1024
        while True:
            phi=loga(w[k:k+n+1],dx,probe_grid(Z,m,(.245,))[:,0]).imag
            row=[]
            for inc in (1,2):
                v=phi[:,::inc]
                h=np.angle(np.exp(1j*(np.roll(v,-1,axis=-1)-v)))
                row.extend([np.rint(h.sum(axis=-1)/(2*np.pi)),np.max(abs(h),axis=-1)])
            if np.array_equal(row[0],row[2]) and np.max(row[1])<2.:break
            if m>=8192:break
            m*=2
        arg.append(np.stack(row+[np.full(3,m)]))
    return val,np.stack(arg)

def job(key,resume=False):
    name,j=key
    den,fac=G[name]
    path=OUT/f'forward_{name}_{j}.npz'
    with np.load(OUT/f'forward_input_{den}.npz') as z:
        assert set(z.files)=={'q','dx','t'}
        q=z['q'][j];dx=float(z['dx']);t=float(z['t'])
    a=time.time()
    # Restart the same solver at equally spaced checkpoints. The fractional
    # substep count is held fixed within each run.
    m=fac*N; n=len(q)//8
    assert len(q)==n*8 and m%32==0 and abs(n*dx-2*t)<1e-10
    w=q.copy()
    scratch=OUT.parents[1]/'.tmp'/'steps'
    scratch.mkdir(parents=True,exist_ok=True)
    cache=scratch/path.name
    offset=0
    if resume and cache.exists():
        with np.load(cache) as c:
            assert np.array_equal(c['q'],q) and c['dx']==dx and c['t']==t and c['steps']==m
            offset=int(c['offset']);w=c['w']
            assert 0<=offset<=32 and w.shape==q.shape
    for i in range(offset,32):
        w=evolve(w,dx,t/32,m//32,4)
        temp=cache.with_suffix('.tmp.npz')
        np.savez(temp,q=q,dx=dx,t=t,steps=m,w=w,offset=i+1)
        temp.replace(cache)
        if not i or (i+1)%4==0:
            print(name,j,i+1,'of',32,'seconds',round(time.time()-a,2),time.strftime('%T'),flush=True)
    values=[];counts=[]
    for f in [q,w]:
        v,r=measurement(f[3*n:5*n+1],dx)
        values.append(v);counts.append(r)
    np.savez_compressed(path,output=w,dx=dx,t=t,steps=m,val=values,winding=counts)
    print('saved',name,j,time.strftime('%T'),flush=True)

def stats(X):
    h=X[0]-X[1]
    return np.stack([h[:,0,3]-h[:,1,3],h[:,0,2]-h[:,1,0]],axis=1)
def single(name,proof,qfine):
    den,_=G[name];n=den*N
    with np.load(OUT/f'forward_input_{den}.npz') as z:q=z['q']
    fields=[];val=[];wind=[]
    for j in (0,1):
        with np.load(OUT/f'forward_{name}_{j}.npz') as z:
            fields.append(z['output'])
            val.append(z['val']);wind.append(z['winding'])
    sol=np.stack([q,np.stack(fields)],axis=1)
    y=np.stack(val);h=np.stack(wind)
    target=np.array(proof['charges'])
    counts=np.array(proof['counts'])[...,1]
    err=np.abs(y-target)
    qref=qfine[...,::48//den]
    diff=np.linalg.norm(sol[...,3*n:5*n+1]-qref,axis=-1)/np.linalg.norm(qref,axis=-1)
    mass=np.linalg.norm(sol[:,1],axis=-1)/np.linalg.norm(sol[:,0],axis=-1)-1
    return dict(contrasts=stats(y),change=stats(y)-stats(target),
            counts_different=(h[...,0,:]!=counts).sum(axis=(0,2,3)),
            half_counts_different=(h[...,2,:]!=counts).sum(axis=(0,2,3)),
            max_step=h[...,1,:].max(),ang=h[...,4,:].max(),
            max_S_error=err[...,:3].max(axis=(0,2,3)),max_I_error=err[...,3].max(axis=(0,2)),
            central_field_relative_error=diff,mass_error=mass)
def report():
    with open(OUT/'big_proof_512_0.json') as g:d=json.load(g)
    with np.load(OUT/'big_fields_512_0.npz') as f:qref=f['q']
    out=dict(reference=stats(np.array(d['charges'])))
    for k in G:out[k]=single(k,d,qref)
    text=json.dumps(out,indent=1,default=lambda x:x.tolist(),allow_nan=False)
    print(text)
    with open(OUT/'forward.json','w') as f:f.write(text+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('task',choices=['launch','run','report'])
    p.add_argument('--cases',nargs='+',default=list(G))
    p.add_argument('--arms',type=int,nargs='+',default=[0,1])
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('--resume',action='store_true',help='Use local split-step checkpoints for identical inputs')
    a=p.parse_args();assert 1<=a.workers<=8
    if a.task=='launch':launch()
    if a.task=='run':
        items=[(n,j) for n in a.cases for j in a.arms]
        from functools import partial
        solve=partial(job,resume=a.resume)
        if a.workers==1:
            for item in items:solve(item)
        else:
            with mp.Pool(a.workers) as pool:pool.map(solve,items)
    if a.task=='report':report()

