"""Ordered comparison: same smooth dielectric, same sites, one common amplitude.
Perform the amplitude integral by spectral flow in each primitive (unit-cube)
Bloch problem separately. Root data saved for independent reanalysis.
"""
import json,time,argparse
from pathlib import Path
from maxwell import *

def ordered_rows(host,P,theta,f):
    th=np.broadcast_to(theta,(3,))
    for l in np.ndindex((P,)*3):
        k=(np.array(l)+th)/P
        z=host.local(k,f)
        eta,U=la.eigh(z[0],subset_by_value=(.125,np.inf))
        if len(eta):
            values=np.stack([np.einsum('ir,ir->r',U.conj(),a@U).real for a in z[1:]],axis=1)
            assert np.all(values[:,0]>0)
            values[:,1:]/=P
            roots=np.column_stack([eta,values])
        else: roots=np.empty((0,5))
        # In the *unperturbed* host a few frequencies suffice to
        # monitor the strict separation from singular k points.
        bands=host.bands(k,5)
        yield l,roots.tolist(),bands[7:9].tolist(),[
            float(la.norm(w,'fro')) for w in z[1:]]
def run(path,N,P,theta,f):
    host=Host(N)
    start=time.time()
    z=[]
    maxlo=0;minhi=1e9
    data=[]
    with open(path,'w') as stream:
        stream.write(json.dumps(dict(N=N,P=P,theta=theta,f=f))+'\n')
        for l,roots,bands,dnorm in ordered_rows(host,P,theta,f):
            maxlo=max(maxlo,bands[0]);minhi=min(minhi,bands[1])
            stream.write(json.dumps([l,roots,bands,dnorm],separators=(',',':'))+'\n')
            z.extend(roots)
            data.append(dnorm)
    assert maxlo<f and minhi>f
    A=np.array(z)
    wt=A[:,1]/(8*A[:,0]**2)
    vel=la.norm(A[:,2:],axis=1)/(2*pi*np.sqrt(3)*A[:,1])
    d=np.array(data)
    print('N P n',N,P,len(vel),'gap %.7f %.7f'%(maxlo,minhi),
        'f k Frobenius upper %.6g %.6g'%(d[:,0].max(),la.norm(d[:,1:],axis=1).max()),
        'DOS/P^3 g gtyp %.7g %.7g %.7g'%(wt.sum()/P**3,wt@vel,
        wt.sum()*np.exp(wt@np.log(vel)/wt.sum())),
        'seconds %.2f'%(time.time()-start),flush=True)
def main():
    p=argparse.ArgumentParser()
    p.add_argument('dir',type=Path)
    p.add_argument('N',type=int)
    p.add_argument('minside',type=int)
    p.add_argument('maxside',type=int)
    p.add_argument('--f',type=float,default=F0)
    p.add_argument('--theta',type=float,nargs=3,default=[.25]*3)
    p.add_argument('--step',type=int,default=1)
    a=p.parse_args();a.dir.mkdir(exist_ok=True,parents=True)
    for P in range(a.minside,a.maxside+1,a.step):
        run(a.dir/('N%02dP%02d.jsonl'%(a.N,P)),a.N,P,a.theta,a.f)
if __name__=='__main__':main()
