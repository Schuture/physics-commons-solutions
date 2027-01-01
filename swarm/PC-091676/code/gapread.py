"""A direct field receiver at a circle in a gap. Numerical test, including a
comparison against phase winding at the SAME angles. Only the verification
phase after measurement uses the known answer.
"""
from ensemble import OUT,np,loga,ZC,time,argparse
from audit import winding
from analyze import tojson
import json
angles=(8,16,32,64,128,256)
eps=(1/256,1/4096)
def measure(q,dx):
    k=angles[-1]
    e=np.array([0]+[-h for h in eps]+list(eps))
    probes=ZC[:,None,None]+.245*np.exp(e[None,:,None]+(2j*np.pi/k)*(np.arange(k)+.318309886))
    ans=[]
    for row in q.reshape(4,-1):
        mid=len(row)//2
        for a in (0,mid):
            v=loga(row[a:a+mid+1],dx,probes)
            w=v[:,0].imag
            y=(v[:,3:].real-v[:,1:3].real)/(2*np.array(eps)[None,:,None])
            ans.append(np.stack([np.column_stack([winding(w[:,::k//n])[0],
                                   y[:,:,::k//n].mean(axis=-1)]) for n in angles]))
    return np.transpose(np.array(ans),(0,2,1,3)).reshape(24,len(angles),3)

def run(n,i):
    with np.load(OUT/f'big_fields_{n}_{i}.npz') as z:
        v=z['q'];h=float(z['dx'])
        # 12 and 24 spatial steps per N. Both grids use the same angles.
        a=np.stack([measure(v[:,:,::j],h*j) for j in (4,2)])
    with open(OUT/f'big_proof_{n}_{i}.json') as f:c=np.array(json.load(f)['counts'])[...,1].ravel()
    check=a-c[None,:,None,None]
    d=dict(n=n,trial=i,counts=c,angles=angles,log_steps=eps,
        axes=['density 12 or 24','angular order','phase winding, log step 1, log step 2'],
        disagreements=(np.rint(a)!=c[None,:,None,None]).sum(axis=1),max_abs=abs(check).max(axis=1))
    print(n,time.strftime('%T'),'24',d['disagreements'][1],d['max_abs'][1],flush=True)
    np.savez_compressed(OUT/f'gap_{n}_{i}.npz',readings=a,counts=c)
    with open(OUT/f'gap_{n}_{i}.json','w') as f:json.dump(d,f,default=tojson,indent=1)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,nargs='+',default=[512,2048,4096])
    p.add_argument('--i',type=int,default=0)
    a=p.parse_args()
    for n in a.n:run(n,a.i)

