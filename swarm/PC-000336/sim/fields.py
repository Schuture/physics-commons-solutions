"""Reconstruct full E and H on the entire twisted Yee torus at tagged roots.
Each group of A=3 samples uses the same prefix of draws as spaced.py."""
import argparse,csv,json,time
from pathlib import Path
import numpy as np
import scipy.linalg as la
from scipy.fft import fftn,ifftn
from maxwell import Host,pi,symbol
from spaced import coarse,sample
from eliminate import Solver

def cells(v,N,P):
    return v.reshape(P,N,P,N,P,N,3).transpose(0,2,4,1,3,5,6).reshape(P**3,N**3,3)
def combined(host,P,A,f,th,V):
    """Input V[site, edge, root]. Return Fourier E on global edge phases."""
    N=host.N
    M=N*P
    L=P//A
    cols=V.shape[-1]
    src=fftn(V.reshape(L,L,L,-1,cols),axes=(0,1,2))/P**1.5
    spec=np.empty((M**3,3,cols),complex)
    matrices=[np.ascontiguousarray(U[:,host.maps[0][1]]) for U in host.U]
    # Linear solve with real symmetric host. Splitting real and imaginary parts
    # keeps factorization costs low without using any material symmetry between cells.
    for l in np.ndindex(P,P,P):
        k=(np.array(l)+th)/P
        loc=np.sqrt(host.b)*np.exp(-2j*pi*(host.r@k))*f**2
        a=src[tuple(np.array(l)%L)]*loc[:,None]
        for h,m in enumerate(host.ms):
            mat=host.matrix(k,h,f)
            b=matrices[h]@a
            both=np.asfortranarray(np.concatenate([b.real,b.imag],axis=1))
            w=la.solve(mat,both,assume_a='sym',check_finite=False,overwrite_a=True,overwrite_b=True)
            idx=(m*P+l)%M
            spec[idx@(np.array([M*M,M,1]))]=(w[:,:cols]+1j*w[:,cols:]).reshape(-1,3,cols)
    return spec
def phasors(P,N,th):
    M=P*N
    # Each folded label is represented once, with m in [-N/2,N/2).
    p=((np.arange(M)+M//2)%M-M//2)[:,None]/P+th[None,:]/P
    q=symbol(p,N)[0]
    edge=np.exp(1j*pi*p/N)
    # Start FFT output at conventional cell zero, voxel index -N/2.
    cen=np.exp(-1j*pi*p)
    return q,edge,cen
def inverse(Y,params,P,N,f,mag=False):
    q,s,c=params
    M=P*N
    field=np.empty((M,M,M,3),complex)
    spec=Y.reshape(M,M,M,3)
    def mul(a,j):
        return a[:,j].reshape((1,)*j+(M,)+(1,)*(2-j))
    for j in range(3):
        # The common gauge exp(2 pi i theta . m/(NP)) on the FFT
        # index m is omitted. It does not affect energy.
        b,d=(j+1)%3,(j+2)%3
        if mag:
            comp=mul(q,b)*spec[...,d]-mul(q,d)*spec[...,b]
            comp*=1j/f
            comp*=mul(s,b)
            comp*=mul(s,d)
        else:
            comp=spec[...,j]*mul(s,j)
        for a in range(3):comp*=mul(c,a)
        field[...,j]=ifftn(comp,norm='ortho',overwrite_x=True)
    return field
def metrics(H,P,A,f,th,S,rest,root,spec,params,test=False):
    N=H.N
    L=P//A
    x=np.indices((L,)*3).reshape(3,-1).T*A
    loc=x@np.array([P*P,P,1])
    u=np.r_[1/root[0],rest]
    E=inverse(spec,params,P,N,f)
    Eflat=cells(E,N,P).reshape(P**3,-1)
    tag=Eflat[loc[:,None],H.sel[None,:]]
    # The residual phase in E on the conventional cell is the intra-edge twist.
    cells0=H.r+.5-np.eye(3)[H.sel%3]/(2*N)
    intra=np.exp(-2j*pi*(cells0@th)/P)
    recovered=u[:,None]*np.sqrt(H.b)*tag/intra
    match=la.norm(recovered-S)
    assert match<1e-8,match
    mass=(abs(Eflat)**2)@H.e.ravel()
    mass[loc]+=u*((abs(tag)**2)@H.b)
    totalE=mass.sum()
    if not test:del E,Eflat
    field=inverse(spec,params,P,N,f,mag=True)
    hflat=cells(field,N,P).reshape(P**3,-1)
    massH=(abs(hflat)**2).sum(1)
    totalH=massH.sum()
    normerr=max(abs(totalE/totalH-1.),abs(2*totalE/(f*root[1])-1.))
    assert normerr<1e-8,normerr
    if test:
        import validate
        v,eps=validate.field(H,P,f,th,x,S.ravel(),u)
        t=validate.curl(v,N,th)/f
        R=np.indices((P*N,)*3)
        phase=np.exp(2j*pi*np.einsum('i,ijkl->jkl',th,R)/(P*N))
        err=max(la.norm(E*phase[...,None]-v),la.norm(field*phase[...,None]-t))
        print('independent E,H with local stencil, absolute L2 error',err)
        assert err<1e-9
        assert abs(totalE-np.vdot(v,v*eps).real)<1e-8
    del field,hflat
    a=((mass+massH)/(totalE+totalH)).reshape(P,P,P)
    dist=np.minimum(np.arange(P),P-np.arange(P))**2
    sep2=dist[:,None,None]+dist[None,:,None]+dist[None,None,:]
    C=ifftn(abs(fftn(a))**2).real
    assert abs(C.sum()-1.)<1e-10 and C.min()>-1e-10
    ipr=C[0,0,0]
    assert abs(ipr-(a*a).sum())<1e-10
    assert P**-3-1e-10<=ipr<=1+1e-10
    rms2=(C*sep2).sum()
    tail=C[sep2>(P/4)**2].sum()
    # integer-shell distribution for pairs of independent energy readings
    bins=np.bincount(np.floor(np.sqrt(sep2)).astype(int).ravel(),C.ravel())
    peak=np.array(np.unravel_index(a.argmax(),a.shape))
    rolled=np.roll(a,P//2-peak,axis=(0,1,2))
    return [ipr,rms2,tail,match,normerr],bins,rolled
def compute(N,L,n,out,test=False):
    start=time.time()
    f=.612
    A=3
    P=A*L
    th=np.full(3,.25)
    name='N%02dP%02d'%(N,P)
    path=Path(__file__).resolve().parents[1]/'data'/'spaced3'/(name+'.jsonl')
    print('fields, name, prefix',name,n,flush=True)
    H=Host(N)
    K,_=coarse(H,A,L,f,th)
    # Split count does not affect the exact lift, but can change small rounding errors.
    solver=Solver(K,max_entries=42000000)
    V=[]
    states=[]
    with path.open() as stream:
        meta=json.loads(next(stream))
        for i in range(n):
            other=sample(A,L,i,meta['seed'])
            z,u=solver.roots(other,vectors=True)
            row=json.loads(next(stream))
            assert row[:3]==[1.,i,L**3]
            tmp=np.array(row[3]).reshape(-1,7)
            assert np.allclose(z,tmp,atol=1.e-9,rtol=1.e-8)
            for j,r in enumerate(z):
                V.append(u[:,:,j])
                states.append((i,j,other,r))
    del solver,K
    print('all roots recomputed',len(V),'seconds',time.time()-start,flush=True)
    params=phasors(P,N,th)
    out.mkdir(parents=True,exist_ok=True)
    target=out/(name+'.csv')
    batch=max(1,135000000//(3*(N*P)**3))
    with target.open('w',newline='') as stream:
        w=csv.writer(stream)
        header=['N','P','draws','draw','root','weight','speed','source_ipr','ipr','rms2','tail','match','normerr']
        for left in range(0,len(V),batch):
            s=np.stack(V[left:left+batch],axis=-1)
            F=combined(H,P,A,f,th,s)
            print('Fourier solve',left,'batch',s.shape[-1],'seconds',time.time()-start,flush=True)
            for j in range(s.shape[-1]):
                idx=left+j
                draw,jj,rest,r=states[idx]
                z,bins,a=metrics(H,P,A,f,th,V[idx],rest,r,F[:,:,j],params,test and idx==0)
                if idx==0:
                    w.writerow(header+['shell_%02d'%b for b in range(len(bins))])
                    # First mode of first nonempty tagged draw, for visual inspection.
                    np.savetxt(out/(name+'_first.txt'),a.reshape(P,-1),fmt='%.15e')
                W=r[1]/(8*r[0]**2)
                v=la.norm(r[2:5])/(r[1]*2*pi*np.sqrt(3))
                w.writerow([N,P,n,draw,jj,W,v,r[6],*z,*bins])
                stream.flush()
            del F
    print('finished',name,'in seconds',time.time()-start,flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('out',type=Path)
    parser.add_argument('N',type=int)
    parser.add_argument('jobs',nargs='+',help='L,n')
    parser.add_argument('--test',action='store_true')
    a=parser.parse_args()
    for job in a.jobs:
        L,n=map(int,job.split(','))
        compute(a.N,L,n,a.out,a.test)
