"""Sum the one-site block directly to extend dilute-limit mesh refinement.
No full position-space transform is needed for the diagonal block.
"""
from ensemble import *
def isolated(N,P,f=F0):
    H=Host(N)
    Z=np.zeros((5,H.B,H.B),complex)
    C=np.zeros_like(Z)
    ix,iy=np.triu_indices(H.B)
    env=np.sqrt(H.b[:,None]*H.b)
    count=0
    derivmax=np.zeros(2)
    for l in combinations_with_replacement(range(P),3):
        x=np.array(l)
        Y=H.bare_kernel((x+.25)/P,f)
        bound=np.sqrt(np.sum(abs(Y[1:])**2,axis=(1,2)))
        derivmax=np.maximum(derivmax,[bound[0],la.norm(bound[1:])])
        Y[2:]/=P
        cells=set()
        for o,idx in H.maps:
            y=tuple(x[o])
            if y in cells:continue
            cells.add(y)
            V=Y[:,idx[:,None],idx]
            V[2:]=V[2+o]
            # Compensated accumulation of the small derivatives.
            temp=V-C
            W=Z+temp
            C=(W-Z)-temp
            Z=W
            count+=1
    assert count==P**3
    Z*=env/count
    asym=float(abs(Z-Z.conj().transpose(0,2,1)).max())
    eta,U=la.eigh((Z[0]+Z[0].T.conj())*.5,subset_by_value=(.125,np.inf))
    v=np.stack([np.einsum('ar,ar->r',U.conj(),A@U).real for A in Z[1:]],axis=1)
    vals=np.column_stack([eta,v,np.ones((len(eta),2))])
    return vals,asym,derivmax
def main():
    q=argparse.ArgumentParser()
    q.add_argument('dir',type=Path)
    q.add_argument('N',type=int)
    q.add_argument('sizes',nargs='+',type=int)
    a=q.parse_args()
    a.dir.mkdir(exist_ok=True,parents=True)
    for P in a.sizes:
        t=time.time()
        z,d,m=isolated(a.N,P)
        g=P**3*np.sum(la.norm(z[:,2:5],axis=1)/(8*z[:,0]**2))/(2*pi*np.sqrt(3))
        print('N P g/p asym upper F derivatives, seconds',a.N,P,'%.10g %.3g %.8g %.8g %.2f'%(g,d,*m,time.time()-t),flush=True)
        path=a.dir/('N%02dP%02d.jsonl'%(a.N,P))
        with open(path,'w') as stream:
            stream.write(json.dumps(dict(N=a.N,P=P,order=6,f=F0,theta=[.25]*3,asym=d,
                max_frob=m.tolist()))+'\n')
            stream.write(json.dumps([0.,0,1,z.tolist()])+'\n')
        base=a.dir.parent/'velocity'/path.name
        if base.exists():
            z0=load(base)[1][0][3]
            diff=abs(np.array(z0)-z).max()
            print('comparison with full transform, absolute difference',float(diff),flush=True)
            assert diff<1e-8
if __name__=='__main__':main()
