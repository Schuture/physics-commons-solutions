"""Predict fluctuations of specified draws. Separate from the target-only means.
Run the predict mode without any ensemble field files. The report mode alone
uses observations. See second-order.md for the distributional theorem.
"""
from ensemble import np,OUT,TMP,mp,draw,get_seed,M,TF,SIZES,time,ZC,argparse
from targets import rho,Kbars,predict,MASS,RADIUS
from analyze import bands,get_pred,contrasts,pred_cells,se,tojson,rms,ensemble
from scipy.linalg import solve
import json

TMP=TMP.parent/'innovations'
COUNTS=256
STEPS=[(10,32),(14,48),(20,80)]
EDGES=np.array([-1.,0.,1.])
NAMES=['A_I_left','A_I_right','A_leftgoing_in_left','A_rightgoing_in_right',
       'B_I_left','B_I_right','B_leftgoing_in_left','B_rightgoing_in_right','C','S']

def coefficients():
    # shape [profile,cut,test,observable]
    c=np.zeros((2,3,3,10))
    for i in range(2):
        for v,(cut,test) in enumerate([(0,0),(1,0),(0,1),(1,2)]):
            c[i,cut:cut+2,test,4*i+v]=[-1,1]
    c[...,8]=c[...,0]-c[...,1]-c[...,4]+c[...,5]
    c[...,9]=c[...,2]-c[...,3]-c[...,6]+c[...,7]
    return c

def labels(n,j):
    # Match targets.draw, retaining the conditional quantile and disk number.
    seed=get_seed(n,j)
    rng=np.random.default_rng(seed)
    s=rng.choice(3,n,p=MASS/M)
    radius=RADIUS*np.sqrt(1-rng.random(n)**(1/3))
    z=ZC[s]+radius*np.exp(2j*np.pi*rng.random(n))
    rng.random((2,n))
    r=rng.random(n)
    if j==0:
        z0,_,d=draw(n,seed)
        assert np.array_equal(z,z0)
        for sign in [1,-1]:
            v=rho(d[sign][1]*M/n,s,sign)/MASS[s]
            assert abs(v-r).max()<2e-12
    return s,z,r

def tensor_lagrange(z,s,nr,nt,y,order=6):
    # Local Lagrange interpolation on a polar tensor grid. Data flattened in
    # disk, radius, angle order. No extrapolation beyond the tiny radial end gaps.
    u=np.abs(z-ZC[s])/RADIUS
    t=np.angle(z-ZC[s])*(nt/(2*np.pi))
    r=(np.polynomial.legendre.leggauss(nr)[0]+1)/2
    def interpolation(a,points):
        l=[]
        for i,pt in enumerate(points):
            v=1.
            for j,p in enumerate(points):
                if i!=j:v=v*((a-p)/(pt-p))
            l.append(v)
        return l
    m=order//2
    a=np.clip(np.searchsorted(r,u)-m,0,nr-order)
    k=np.floor(t).astype(int)-m+1
    xw=interpolation(u,[r[a+j] for j in range(order)])
    tw=interpolation(t-k,list(range(order)))
    q=np.zeros((len(z),y.shape[1]))
    for i in range(order):
        inner=np.zeros_like(q)
        idx=(s*nr+a+i)*nt
        for j in range(order):
            inner+=tw[j][:,None]*y[idx+(k+j)%nt]
        q+=xw[i][:,None]*inner
    return q

def kernels(z,w):
    # Real column evaluation. No pairwise coincidence in the numerical test.
    v=z.real[:,None]-w.real[None,:]
    u=z.imag[:,None]-w.imag[None,:]
    v*=v;u*=u
    v+=u
    assert v.min()>1.e-24
    f=z.imag[:,None]*(4*w.imag[None,:])
    f/=v
    f+=1.
    np.log(f,out=f)
    f*=.5/z.imag[:,None]
    return f

class Template:
    def __init__(self,nr,nt):
        self.nr,self.nt=nr,nt
        self.data=[]
        self.coef=coefficients()
        self.cells=predict(EDGES,nr,nt,callback=self.capture)
        # axis order [profile,stage,cut,grid]
        self.F,self.p=(np.stack([e[j] for e in self.data]) for j in range(2))
        self.b=self.F/MASS[self.s]
        self.mu=self.w*MASS[self.s]
        self.raw=np.column_stack([4*self.z.imag,1.*(self.s==2),1.*(self.s==0)])
        self.true=np.einsum("atcz,zo,acov,z->tv",self.F,self.raw,self.coef,self.w,optimize=True)
        self.D=np.empty(self.F.shape+(3,))
        self.offset=((self.F-.5*MASS[self.s])@self.K.T)
    def capture(self,sign,edges,z,w,s,K,u):
        self.z,self.w,self.s,self.K=z,w,s,K
        U=np.stack([np.broadcast_to(EDGES[:,None],(3,len(z))),u.T])
        kn=Kbars(z)
        F=rho(U,s[None,None,:],sign)
        p=rho(U,s[None,None,:],sign,False)/(1-sum(
            kn[:,j]*rho(U,j,sign,False) for j in range(3)))
        self.data.append((F,p))
    def displacement(self,z,indicator,L):
        # Return K applied to the centered first empirical measure, divided
        # by sqrt(L), for all 12 endpoints.
        out=np.zeros((len(self.z),12))
        for j in range(0,len(z),512):
            out+=kernels(self.z,z[j:j+512])@indicator[j:j+512]
        return (out.T.reshape(self.b.shape)-L*self.offset)/np.sqrt(L)
    def solve(self,R):
        # R has shape [profile,stage,cut,nodes,draw]
        A=self.K
        eta=self.z.imag
        identity=np.eye(len(self.z))
        for i in np.ndindex((2,2,3)):
            rhs=np.column_stack([self.raw/eta[:,None],-R[i]])
            r=solve(identity+A*self.p[i][None,:],rhs,assume_a='gen',check_finite=False)
            self.D[i]=eta[:,None]*r[:,:3]
            R[i]=r[:,3:]
        self.W=np.einsum('atczo,acov->atczv',self.D,self.coef)
        self.expect=np.einsum('atczv,atcz,z->tv',self.W,self.b-.5,self.mu,optimize=True)
    def variance(self,X,tol):
        # X = U/sqrt(L). Insert in Q3. The dyadic CDF equalities at
        # launch and all numerical tolerance effects are checked separately.
        var=np.zeros((X.shape[-1],2,10))
        for t in range(2):
            V=(self.p[:,t,:,:,None]*X[:,t]).reshape(6,len(self.z),-1)
            W=self.W[:,t].reshape(6,len(self.z),10)
            b=self.b[:,t].reshape(6,len(self.z))
            for a in range(6):
                var[:,t]+=abs(V[a]).T@(self.w[:,None]*W[a]**2)
                for j in range(a):
                    use=(abs(b[a]-b[j])<tol)
                    if not np.any(use):continue
                    u=V[a,use];v=V[j,use]
                    k2=abs(u)+abs(v)-abs(u-v)
                    var[:,t]+=k2.T@(self.w[use,None]*W[a,use]*W[j,use])
        assert var.min()>-1e-10
        return var

    def run(self,lens,ns):
        tic=time.time()
        records=[]
        R=np.empty(self.b.shape+(len(lens)*ns,))
        probs=self.b.reshape(12,-1).T.copy()
        for k,n in enumerate(lens):
            L=n/M
            for i in range(ns):
                s,z,r=labels(n,i)
                b=tensor_lagrange(z,s,self.nr,self.nt,probs)
                I=(r[:,None]<b)
                records.append((s,z,r,I))
                R[...,k*ns+i]=self.displacement(z,I-.5,L)
            print('potential',n,ns,'secs',time.time()-tic,flush=True)
        self.solve(R)
        print('inverse','secs',time.time()-tic,flush=True)
        var1=self.variance(R,1.e-10);var2=self.variance(R,1.e-6)
        print('tie tolerance change',np.max(abs(var1-var2)))
        data={}
        for k,n in enumerate(lens):
            sl=slice(k*ns,(k+1)*ns)
            L=n/M
            linear=[]
            w=self.D.transpose(3,0,1,2,4).reshape(len(self.z),-1).copy()
            for s,z,r,I in records[sl]:
                e=tensor_lagrange(z,s,self.nr,self.nt,w)
                H=np.einsum('dj,djo->jo',I-.5,e.reshape(n,12,3)).reshape(2,2,3,3)
                linear.append((np.einsum('atco,acov->tv',H,self.coef)-L*self.expect)/L)
            data[n]=dict(n=n,true=self.true,linear=np.array(linear),variance=var1[sl],
                         alt_tie=var2[sl],nr=self.nr,nt=self.nt,ns=ns)
            print('linearized',n,ns,'secs',time.time()-tic,flush=True)
        return data

def save(n,d):
    return OUT/f"innovation_{n}_{d['nr']}_{d['nt']}_{d['ns']}.npz"
def compute(settings,lens,ns):
    m=Template(*settings)
    for n,d in m.run(lens,ns).items():
        np.savez_compressed(save(n,d),**d)
        print('targets',d['true'][:,-2:], 'predicted SD second scale',d['variance'].mean(axis=0)**.5,flush=True)
def load(settings,n,ns):
    d=dict(nr=settings[0],nt=settings[1],ns=ns)
    with np.load(save(n,d)) as f:return dict(f)
def measures(a):
    y=a[:,:,:2,1:3,:]
    v=np.stack([y[:,:,:,0,3],y[:,:,:,1,3],y[:,:,:,0,2],y[:,:,:,1,0]],axis=3)
    x=contrasts(a)[:,:2]
    return np.concatenate((v[:,0],v[:,1],x),axis=2)

def score(x,d,n,start=0):
    L=n/M
    base=d['true']
    sl=slice(start,start+len(x))
    linear=d['linear'][sl]
    V=d['variance'][sl]
    z=x-base
    e=z-linear
    q=e*L**.75
    def norm(a):return np.sqrt(np.mean(a*a,axis=0))
    return dict(error_mean=z.mean(axis=0),rms_ratio=norm(e)/norm(z),
       first_sd=z.std(ddof=1,axis=0)*np.sqrt(L),
       first_correlation=np.mean((z-z.mean(axis=0))*(linear-linear.mean(axis=0)),axis=0)/
               (z.std(axis=0)*linear.std(axis=0)),
       second_mean=q.mean(axis=0),second_mean_se=se(q),second_rms=norm(q),
       second_mse=np.mean(q*q,axis=0),second_mse_se=se(q*q),
       prediction_rms=np.sqrt(V.mean(axis=0)),prediction_mse_se=se(V),
       calibration_mse=(q*q-V).mean(axis=0),calibration_se=se(q*q-V),
       standardized_rms=norm(q/np.sqrt(V)),
       standardized_mean=(q/np.sqrt(V)).mean(axis=0),
       Vmean=V.mean(axis=0),Vsd=V.std(axis=0),
       tie_sensitivity=np.max(abs(d['alt_tie'][sl]-V),axis=0))
def report():
    result=dict(names=NAMES)
    for n,ns in SIZES.items():
        d=load(STEPS[1],n,COUNTS)
        coarse=load(STEPS[0],n,COUNTS)
        fine=load(STEPS[2],n,16)
        tests=[]
        for v in (coarse,fine):
            num=len(v['linear'])
            tests.append(dict(draws=num,linear=(np.max(abs(d['linear'][:num]-v['linear']),axis=0)),
                 target=np.max(abs(d['true']-v['true'])),
                 variance_reference_rms=np.mean((d['variance'][:num]-v['variance'])**2,axis=0)**.5))
        x=measures(bands(ensemble(n),1.))
        r=score(x,d,n)
        print(n,len(x),'observed',r['second_rms'],'pred',r['prediction_rms'],'ratio',r['rms_ratio'],flush=True)
        result[n]=dict(all=r,checks=tests,draws=len(x))
        if len(x)>ns:
            result[n].update(initial=score(x[:ns],d,n),fresh=score(x[ns:],d,n,ns))
    with open(OUT/'innovation_summary.json','w') as f:json.dump(result,f,default=tojson,indent=1)

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('action',choices=['test','predict','report'])
    a.add_argument('--step',nargs='+',type=int,default=[0,1,2])
    a.add_argument('--n',nargs='+',type=int,default=list(SIZES))
    args=a.parse_args()
    if args.action=='test':compute(STEPS[0],args.n,4)
    if args.action=='predict':
        for k in args.step:compute(STEPS[k],args.n,COUNTS if k<2 else 16)
    if args.action=='report':report()

