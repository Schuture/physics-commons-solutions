"""Independent complex-step derivatives and paired changes at planted records."""
import json
if not __debug__:
    raise RuntimeError('Assertions are required')
from conditional import record,haar
import numpy as np
from pathlib import Path
from scalars import point
q,z,a,L=point(.1,1)
t,d,lam=1-a,10/11,1/np.sqrt(2)
lines=Path(__file__).resolve().with_name('conditional.jsonl').read_text().splitlines()
for index in (2,3):
    doc=json.loads(lines[index])
    m=doc['cfg'][-1]
    pt,k,w,click,B,Y,LY,X,O,*_=record(*doc['cfg'])
    h=int(sum(click))
    y=np.r_[w[click]/np.sqrt(d),np.zeros(h)]
    def site(y,v):
        T=(1-v)*(y[:h]**2+y[h:]**2)
        R=(1-v)*np.exp(-T)
        return y/np.tile(1-R,2), v/(1-v)/m*np.sum((1-R-T*R)/(1-R)**2)
    step=1.e-20
    jac=np.column_stack([site(y+1j*step*e,a)[0].imag/step for e in np.eye(2*h)])
    mm,x=site(y,a)
    ms=site(y,a*np.exp(1j*step))[0].imag/step
    sel=np.flatnonzero(np.tile(click,2))
    vals=[]
    invtests=[]
    # Analytic derivatives on real site axes, used only to change labels.
    amps=w/np.sqrt(d)
    T=t*amps**2
    R=t*np.exp(-T)
    slopes=np.r_[1/(1-R)-2*T*R/(1-R)**2,1/(1-R)]
    for j in range(doc['n']):
        rng=np.random.default_rng([doc['seed'],sum((r+1)*ord(c) for r,c in enumerate('conditional')),index,j])
        V=haar(rng,m-2)
        U=O[:,:2]@X[:k,:2].conj().T+(O[:,2:]@V)@X[:k,2:].conj().T
        K=lam*U@U.T
        D=np.block([[K.real,K.imag],[K.imag,-K.real]])-a*np.eye(2*m)
        Delta=D[np.ix_(sel,sel)]
        J=t*np.eye(2*h)-Delta@jac
        dy=np.linalg.solve(J,a*(y-mm)+Delta@ms)
        xp=site(y+1j*step*dy,a*np.exp(1j*step))[1].imag/step
        slope=1-(1/(x*(1+x))-.05/(x*(.1+x)))*xp
        P=D[:,sel]
        Qc=P@jac@np.linalg.inv(J)
        ids=np.arange(2*m).reshape(2,m).T
        blocks=(D[ids[:,:,None],ids[:,None,:]]+Qc[ids]@P[ids].transpose(0,2,1))/t
        norms=np.linalg.svd(blocks,compute_uv=False)[:,0]
        count=click[np.argsort(norms)[-round(.01*m):]].sum()
        chosen=np.argsort(norms)[-round(.01*m):]
        reset=click.copy()
        reset[chosen]=False
        toggle=click.copy()
        toggle[chosen]=~toggle[chosen]
        C0=np.eye(2*m)-(1-z)*D/t
        def invnorm(mask):
            # (tI - D M')^{-1}(tI-cD) via the smaller clicked solve.
            ind=np.flatnonzero(np.tile(mask,2))
            A=D[:,ind]*slopes[ind]
            B0=t*np.eye(len(ind))-A[ind]
            full=C0+A@np.linalg.solve(B0,C0[ind])
            return np.linalg.norm(full,2)
        norm0=invnorm(click)
        norm1=invnorm(reset) if count else norm0
        norm2=invnorm(toggle)
        invtests.append([norm0,norm1,norm2])
        vals.append([norms[0],abs(blocks[0,0,0]),norms.max(),slope,count])
    single,quad,worst,slope,flips=np.array(vals).T
    print('m, n, number of true changes histogram',m,doc['n'],np.bincount(flips.astype(int)))
    n0,n1,n2=np.median(invtests,axis=0)
    print('median invnorm, reset to dark, actual toggles',n0,n1,n2)
    for key,b in [('invnorm',n0),('pert_norm',n1),('dark_single',np.median(single)),('dark_quad',np.median(quad)),('max_single',np.median(worst)),('slope',np.median(slope)),('slope_bad',np.mean(slope<=0))]:
        ref=doc['stats'][key]['mean' if key=='slope_bad' else 'median']
        print(key, 'mine, study, difference', b, ref, b-ref)
        assert abs(b-ref)<1e-8
