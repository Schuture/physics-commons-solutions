"""All crossings in a finite interval of inverse amplitude, at fixed frequency.
A single additive common shift s is integrated out. Site offsets are iid.
The solver reduces a Hermitian pencil by congruence and lifts an invariant
subspace. No mode-spacing assumption is made inside the subspace.
"""
import argparse, time, json
from pathlib import Path
import numpy as np
import scipy.linalg as la
from spaced import coarse
from maxwell import Host,F0
from eliminate import Solver

CENTER=.1625
KAPPA=.0015
WIDTHS=(.001,.004,.010,.020,.035)
SEED=711336
TW=2*np.pi*np.sqrt(3)

def iid(n, j):
    return 2*np.random.default_rng(np.random.SeedSequence([SEED,n,j])).random(n)-1

def herm(A):
    return (A+A.conj().T)*.5
def common(ordered,w):
    # exact same marginal for each site
    r=np.asarray(ordered)
    x=np.abs(r[:,0]-CENTER)
    if w:
        dens=np.clip(w+KAPPA-x,0,2*min(w,KAPPA))/(4*w*KAPPA)
    else:
        dens=(x<=KAPPA)/(2*KAPPA)
    v=la.norm(r[:,2:],axis=1)/r[:,1]/TW
    p=dens*r[:,1]
    return [np.sum(p), p@v, p@np.log(v)]

class Sweep:
    def __init__(self,K):
        self.solver=t=Solver(K,verbose=False)
        n,b=self.n,self.b=t.n,t.b
        self.h=h=b-2
        self.HH=np.ascontiguousarray(t.E[:,2:,2:])
        self.A=t.X[t.idx,:2,:2].transpose(0,2,1,3).reshape(2*n,2*n)
        self.B=t.X[t.idx,2:,:2].transpose(0,2,1,3).reshape(n,h,2*n)
        self.eta_min=CENTER-max(WIDTHS)
        d=(self.eta_min-t.lam[2:])**-.5
        self.q=max(np.max(np.abs(la.eigvalsh(a))) for a in self.HH*d[:,None]*d[None,:])+1e-10
        self.sep=(1-self.q)*(self.eta_min-t.lam[2])
        assert self.q<.65 and self.sep>4*KAPPA
    def high(self,v):
        t=self.solver
        v=v.reshape(self.n,self.h,-1)
        return t.ft(self.HH@t.ft(v),inverse=True).reshape(self.n*self.h,-1)

    def reduce(self,eta):
        t=self.solver
        g=(eta[:,None]-t.lam[2:]).reshape(-1,1)
        r=2*self.n
        A=self.A+np.diag((t.lam[:2]-eta[:,None]).ravel())
        B=self.B.reshape(-1,r)
        # Y=D^{-1} B with D=HH-g. Relative q established at a uniform lower
        # bound for eta, using that all further scalings are contractions.
        Y=np.empty_like(B)
        chunk=max(1,min(r,1000000//len(B)))
        iterations=0
        for i in range(0,r,chunk):
            sl=slice(i,i+chunk)
            C=np.ascontiguousarray(B[:,sl])
            X=-C/g
            for k in range(1,100):
                Xnew=(self.high(X)-C)/g
                if la.norm(Xnew-X)<2e-13*len(C[0])/r: break
                X=Xnew
            else:raise ArithmeticError('high solve did not converge')
            Y[:,sl]=Xnew
            iterations=max(iterations,k)
        Ar=A-B.conj().T@Y
        assert np.max(np.abs(Ar-Ar.conj().T))<1e-11
        M=np.eye(r)+Y.conj().T@Y
        val,Z=la.eigh(herm(Ar),M,driver='gvd')
        # W'W=I-Z'Z for the generalized orthonormal eigenvectors.
        norm2=max(0.,1-la.eigvalsh(Z.conj().T@Z,subset_by_index=(0,0))[0])+1e-11
        W=Y@Z
        return val,Z,W,g,iterations,norm2

    def cut(self,val,norm2):
        # At endpoint s the ordered low eigenvalues are shifted upward by
        # at most s^2 ||W||^2/(sep-|s|). Pick well-separated safe endpoints
        # outside the measurement interval. They also help graph iteration.
        gaps=np.diff(val)
        mids=val[:-1]+gaps*.5
        def pick(sign):
            out=sign*mids
            mask=(out>KAPPA+1e-8)&(out<min(.65*self.sep,4*KAPPA))
            moved=mids**2*norm2/(self.sep-np.minimum(np.abs(mids),.7*self.sep))
            safe=mask&(gaps>2.2*moved+1e-9)
            # Among the first candidates take relatively wide gaps.
            candidates=np.flatnonzero(safe)
            if not len(candidates):
                # Handle a large gap spanning the whole sampling window.
                for extra in np.linspace(1.1,2.,400):
                    x=sign*extra*KAPPA
                    if np.min(abs(x-val))>x*x*norm2/(self.sep-abs(x))+1e-9:
                        return x
                raise ArithmeticError('no padded cut')
            candidates=candidates[::sign][:4]
            k=candidates[np.argmax(gaps[candidates]/out[candidates]**2)]
            return mids[k]
        ends=np.array([pick(-1),pick(1)])
        dist=np.min(abs(val[None,:]-ends[:,None]),axis=1)
        clearance=np.min(dist-ends**2*norm2/(self.sep-np.abs(ends)))
        assert ends[0]<-KAPPA and ends[1]>KAPPA and clearance>1e-10
        return (val>ends[0])&(val<ends[1]),ends,clearance

    def roots(self,eta):
        t=self.solver;n=self.n;h=self.h
        val,Z,W,g,iterations,norm2=self.reduce(eta)
        keep,ends,clearance=self.cut(val,norm2)
        z=val[keep]
        m=len(z)
        diag=dict(d_solve=iterations,count=m,ends=ends.tolist(),clearance=clearance,norm2=norm2,
            graph=0,residual=0.,gram=0.,margin=1.,mindiff=1.,imag=0.)
        if m==0:return np.empty((0,6)),diag
        # In congruence coordinates the low eigenbasis has mass I, the cross
        # metric is -W^*, the high block of the operator is D. Compute the
        # graph of an invariant subspace over the selected low columns.
        ind=np.flatnonzero(keep)
        other=np.flatnonzero(~keep)
        I=np.eye(m)
        c=np.zeros((2*n,m),complex)
        c[ind]=I
        den=val[other,None]-z[None,:]
        v=np.zeros((h*n,m),complex)
        for k in range(1,101):
            vnew=(self.high(v)-(v-W@c)@(z*I if k==1 else S))/g
            w=W.conj().T@vnew
            Snew=la.solve(I-w[ind],z*I)
            rhs=c[other]@(Snew-z*I)-w[other]@Snew
            Q=rhs/den
            err=max(la.norm(vnew-v),la.norm(Q-c[other]))
            v,S=vnew,Snew
            c[other]=Q
            if err<3e-12:break
        else:raise ArithmeticError('invariant graph did not converge')
        # Rayleigh-Ritz and a final residual test against the full kernel.
        diag['graph']=k
        U=Z@c
        V=v-W@c
        A=c.conj().T@(val[:,None]*c)+v.conj().T@(self.high(v)-g*v)
        M=U.conj().T@U+V.conj().T@V
        shifts,T=la.eigh(herm(A),herm(M))
        X=np.concatenate([(U@T).reshape(n,2,m),(V@T).reshape(n,h,m)],axis=1)
        X=t.U@X
        gram=la.norm(X.reshape(-1,m).conj().T@X.reshape(-1,m)-I)
        Zx=t.ft(X,unit=True)
        res=t.symbols[0]@Zx-t.ft((eta[:,None,None]+shifts)*X,unit=True)
        residual=la.norm(res)
        margin=min(abs(abs(shifts)-KAPPA))
        mindiff=np.min(np.diff(shifts),initial=1.)
        outer=min(min(shifts)-ends[0],ends[1]-max(shifts))
        assert outer>200*residual
        diag.update(outer_margin=outer)
        assert gram<1e-9 and residual<5e-11
        assert min(mindiff,margin)>200*residual
        diag.update(gram=gram,residual=residual,margin=margin,mindiff=mindiff)
        take=np.flatnonzero(abs(shifts)<KAPPA)
        if not len(take):return np.empty((0,6)),diag
        Zx=np.ascontiguousarray(Zx[:,:,take])
        cols=[]
        for j in range(1,5):
            a=np.sum(Zx.conj()*(t.symbols[j]@Zx),axis=(0,1))
            diag['imag']=max(diag['imag'],max(abs(a.imag)))
            cols.append(a.real)
        assert min(cols[0])>0 and diag['imag']<1e-10
        mass=np.sum(abs(X[:,:,take])**2,axis=1)
        ipr=(mass**2).sum(axis=0)
        return np.column_stack([shifts[take],*cols,ipr]),diag

def dense(K,eta):
    # Test with direct eigenvectors of the entire pencil.
    P,b=K.P,K.B
    pos=np.indices((P,)*3).reshape(3,-1).T
    Z=K.sub(0,pos)-np.diag(np.repeat(eta,b))
    shifts,V=la.eigh(Z,subset_by_value=(-KAPPA,KAPPA))
    if not len(shifts):return np.empty((0,6))
    cols=[np.sum(V.conj()*(K.sub(j,pos)@V),axis=0).real for j in range(1,5)]
    mass=np.sum(abs(V.reshape(-1,b,len(shifts)))**2,axis=1)
    return np.column_stack([shifts,*cols,(mass**2).sum(axis=0)])

def run(path,N,L,draws,widths=WIDTHS,test=False):
    t0=time.time()
    A=3
    H=Host(N)
    K,ordered=coarse(H,A,L)
    sl=Sweep(K)
    print('N L b q sep kernel seconds',N,L,sl.b,sl.q,sl.sep,round(time.time()-t0,2),flush=True)
    meta=dict(N=N,P=A*L,A=A,L=L,seed=SEED,f=F0,theta=K.theta.tolist(),B=H.B,asym=K.hermitian,
          order=H.order,eta=CENTER,kappa=KAPPA,draws=draws,widths=widths,
          ordered=ordered,q=sl.q,sep=sl.sep)
    start=0
    if path.exists():
        with open(path) as f:
            m=json.loads(next(f))
            for key in m:
                if key not in ('ordered','asym','q','sep'):
                    assert m[key]==json.loads(json.dumps(meta[key]))
            assert np.allclose(m['ordered'],ordered,atol=1e-9)
            for line in f:
                item=json.loads(line)
                assert item[:2]==[start//len(widths),widths[start%len(widths)]]
                start+=1
    with open(path,'a' if start else 'w') as stream:
        if not start:
            stream.write(json.dumps(meta,separators=(',',':'))+'\n')
            stream.flush()
        for j in range(draws):
            X=iid(L**3,j)
            for i,w in enumerate(widths):
                if j*len(widths)+i<start:continue
                assert 0<w<=max(WIDTHS)
                eta=CENTER+w*X
                z,d=sl.roots(eta)
                if test and j==0:
                    actual=dense(K,eta)
                    print('test',N,L,w,'roots',len(z),'max error',np.max(abs(actual-z),initial=0.))
                    assert actual.shape==z.shape and np.allclose(z,actual,rtol=2e-9,atol=1e-10)
                stream.write(json.dumps([j,w,z.tolist(),d],separators=(',',':'))+'\n')
                stream.flush()
                if j==0 or (j+1)%8==0 or j+1==draws:
                    print('sweep',N,L,w,j+1,'roots/target/iters',len(z),d['count'],d['d_solve'],d['graph'],
                        'res %.2g time %.2f'%(d['residual'],time.time()-t0),flush=True)

def main():
    q=argparse.ArgumentParser()
    q.add_argument('dir',type=Path)
    q.add_argument('N',type=int)
    q.add_argument('sides',nargs='+',help='L,draws')
    q.add_argument('--widths',nargs='+',type=float,default=list(WIDTHS))
    q.add_argument('--test',action='store_true')
    args=q.parse_args()
    args.dir.mkdir(parents=True,exist_ok=True)
    for spec in args.sides:
        L,draws=map(int,spec.split(','))
        run(args.dir/('S%02dP%02d.jsonl'%(args.N,3*L)),args.N,L,draws,args.widths,args.test)
if __name__=='__main__':main()
