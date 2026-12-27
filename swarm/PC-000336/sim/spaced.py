"""Matched comparison at the SAME site density and with the same marginal law.
One ellipsoid on each site of A*Z^3. Coarse sampling by an exact alias sum.
"""
from ensemble import *
def coarse(H,A,L,f=F0,theta=.25):
    P=A*L
    b=H.B
    order=H.order
    ker=Kernel.__new__(Kernel)
    ker.B=b
    ker.P=L
    ker.host=H
    ker.nd=5
    th=ker.theta=np.broadcast_to(theta,(3,)).astype(float)
    ker.f=f
    ix,iy=ker.ix,ker.iy=np.triu_indices(b)
    env=np.sqrt(H.b[ix]*H.b[iy])
    Z=np.zeros((5,L,L,L,len(ix)),complex)
    visited=np.zeros((P,P,P),np.uint8)
    maps=[(p,u) for p,u in H.maps if np.all(th[p]==th)]
    err=0.
    for x in np.ndindex((P,)*3):
        if visited[x]:continue
        Y=H.bare_kernel((np.array(x)+th)/P,f)
        err=max(err,abs(Y-Y.conj().transpose(0,2,1)).max())
        Y[2:]/=P
        for q,u in maps:
            y=tuple(np.array(x)[q])
            if visited[y]:continue
            visited[y]=1
            i=tuple(np.array(y)%L)
            V=Y[:,u[ix],u[iy]]
            V[2:]=V[2+q]
            Z[(slice(None),)+i]+=V*env/A**3
    assert visited.min() and err<1e-8
    ker.hermitian=float(err)
    roots=[]
    whole=np.empty((5,b,b),complex)
    for k in np.ndindex((L,)*3):
        m=Z[(slice(None),)+k]
        whole[:,ix,iy]=m
        whole[:,iy,ix]=m.conj()
        eta,X=la.eigh(whole[0],subset_by_value=(.125,np.inf))
        s=[np.einsum('ir,ir->r',X.conj(),w@X).real for w in whole[1:]]
        a=np.column_stack([eta,*s])
        assert np.all(a[:,1]>0)
        roots.extend(a.tolist())
    ker.a=ifftn(Z,axes=(1,2,3),overwrite_x=True).reshape(5,L**3,-1)
    ker.diag=ker.sub(0,np.zeros((1,3),int))
    return ker,roots

def sample(A,L,j,seed):
    return 8*np.random.default_rng(np.random.SeedSequence([seed,A,L,j])).random(L**3-1)
def periodic(N,A,L,n,path,seed=339766,f=F0,theta=.25,test=False,method='direct',resume=False,max_entries=5000000,order=6,registration=0.):
    th=np.broadcast_to(theta,(3,)).astype(float)
    tic=time.time()
    H=Host(N,order=order,registration=registration)
    K,z=coarse(H,A,L,f,th)
    pos=np.indices((L,)*3).reshape(3,-1).T
    if test:
        V=Kernel(H,A*L,th,f)
        t=V.a.reshape(5,A*L,A*L,A*L,-1)[:,::A,::A,::A].reshape(K.a.shape)
        print('alias error',abs(t-K.a).max())
        assert abs(t-K.a).max()<1e-10
        x=sample(A,L,0,seed)
        a=V.roots(pos*A,x)
        b=K.roots(pos,x)
        print('root errors',np.max(abs(a-b),initial=0.))
        assert np.allclose(a,b,atol=1e-9)
        del V,t
    if method!='direct':
        from eliminate import Solver
        solver=Solver(K,max_entries=max_entries)
    r=np.array(z)
    g=np.sum(la.norm(r[:,2:5],axis=1)/(8*r[:,0]**2))/(2*pi*np.sqrt(3))
    print('N A L',N,A,L,'ordered g %.9g count %d kernel seconds %.2f'%(g,len(z),time.time()-tic),flush=True)
    meta=dict(N=N,P=A*L,A=A,L=L,seed=seed,order=order,f=f,theta=th.tolist(),B=H.B,
          spec=[[1.,n]],ordered=z,asym=K.hermitian,method=method)
    if registration:meta.update(registration=registration)
    if max_entries!=5000000:meta.update(max_entries=max_entries)
    start=0
    if resume and path.exists():
        with open(path) as stream:
            old=json.loads(next(stream))
            for key in meta:
                if key not in ('ordered','asym'): assert old[key]==meta[key]
            assert np.allclose(old['ordered'],z,atol=2.e-10,rtol=1.e-9)
            for line in stream:
                assert json.loads(line)[:3]==[1.,start,len(pos)]
                start+=1
        assert start<=n
        print('previously recorded',start,'of',n,'draws')
    with open(path,'a' if start else 'w') as stream:
        if not start:
            stream.write(json.dumps(meta,separators=(',',':'))+'\n')
            stream.flush()
        for j in range(start,n):
            x=sample(A,L,j,seed)
            if method=='direct':
                vals=K.roots(pos,x,diagnostic=(j%16==0))
            else:
                vals=solver.roots(x,diagnostic=(j%16==0))
            stream.write(json.dumps([1.,j,len(pos),vals.tolist()],separators=(',',':'))+'\n')
            stream.flush()
            if j==0 or (j+1)%32==0 or j+1==n:
                print('N A L j seconds',N,A,L,j+1,round(time.time()-tic,1),flush=True)
def main():
    p=argparse.ArgumentParser()
    p.add_argument('dir',type=Path)
    p.add_argument('N',type=int)
    p.add_argument('A',type=int)
    p.add_argument('sides',nargs='+',help='L,draws')
    p.add_argument('--theta',type=float,nargs=3,default=[.25]*3)
    p.add_argument('--resume',action='store_true')
    p.add_argument('--test',action='store_true')
    p.add_argument('--method',default='direct')
    p.add_argument('--max-entries',type=int,default=5000000)
    p.add_argument('--order',type=int,default=6)
    p.add_argument('--registration',type=float,default=0.)
    a=p.parse_args()
    a.dir.mkdir(exist_ok=True,parents=True)
    for spec in a.sides:
        L,n=map(int,spec.split(','))
        periodic(a.N,a.A,L,n,a.dir/('N%02dP%02d.jsonl'%(a.N,a.A*L)),
                theta=a.theta,test=a.test,method=a.method,resume=a.resume,max_entries=a.max_entries,
                order=a.order,registration=a.registration)
if __name__=='__main__':
    main()
