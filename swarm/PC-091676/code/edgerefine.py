"""Resolution study of the real-axis and direct readouts on the two
certified cuts. Precision of the reference is in the scaled coordinate."""
from edges import np, OUT, synth, diagnose, refine, winding, Y0,Y1,LIMIT, json, tojson
def dist(ref,pts):
    if not len(pts): return None
    x=np.abs(ref[:,None]-pts[None,:]);a=x.min(axis=1);b=x.min(axis=0)
    j=x.argmin(axis=1)
    err=ref-pts[j]
    return dict(unmatched=len(ref)-len(np.unique(j)),
                max_both=max(a.max(),b.max()),med=np.median(a),rms=(np.mean(a*a))**.5,
                max_horizontal=max(abs(err.real)),max_vertical=max(abs(err.imag)))

def check(n):
    with np.load(OUT/f'edge_instance_{n}.npz') as f:
        i=int(f['index']);l=float(f['length'])
        ref=l*f['centers']
    print(n,i,l,len(ref),flush=True)
    answers=[]
    for dens,grid,mults in ((20,8,(1,)),(40,8,(1,2,4,8)),(80,8,(2,8)),(80,16,(4,16)),(160,16,())):
        q,dx=synth(n,i,dens)
        assert (len(q)-1)*dx==l
        p=diagnose(q,dx,grid)
        z0=p[:,0]+1j*p[:,1]/l
        z,r=refine(q,dx,z0)
        def inside(zz):return (abs(zz.real)<LIMIT)&(zz.imag*l>Y0)&(zz.imag*l<Y1)
        p0=z0[inside(z0)]*l
        z1=z[inside(z)&(r<1e-7)]*l
        cur=dict(density=dens,grid=grid,count_real=len(p0),count_complex=len(z1),
                 real_axis=dist(ref,p0),after_newton=dist(ref,z1),
                 winds={str(k):winding(q,dx,k) for k in mults})
        print(json.dumps(cur,default=tojson),flush=True)
        answers.append(cur)
    return dict(n=n,index=i,ell=l,ncert=len(ref),tests=answers)

if __name__=='__main__':
    out=list(map(check,[128,512]))
    with open(OUT/'edgerefine.json','w') as f:json.dump(out,f,indent=1,default=tojson)
