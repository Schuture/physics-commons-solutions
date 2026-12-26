"""Test avoiding large peaks by moving the straight phases of closed orbits.
The auxiliary gap shapes and periods here differ from the proof constants.
"""
from ladder_period import dual,np,grid,pairlog
from ladder_demo import rhs,band_edges
from scipy.integrate import solve_ivp
from scipy.linalg import norm
from scipy.optimize import minimize
rng=np.random.default_rng(77271)
pi=np.pi
class Torus:
    def __init__(self,a,b,N=384):
        n=len(a)
        self.a,self.b=a,b
        self.N=N
        self.n=n
        nu,ja,jb,z,w,p,C,r=dual(a,b,True)
        self.nu=nu
        self.z=z
        self.mat=(np.eye(n)-C.T)*p[None,:]
        j=np.arange(n)
        self.j=j
        theta=np.arange(N)*2*pi/N
        mu=(a+b)[:,None]*.5+(b-a)[:,None]*.5*np.cos(theta[None,:])
        W=np.exp(pairlog(mu,a,b,z)[0])
        R=mu[:,:,None]-z
        R[j,:,j]=1.
        D=(mu-z[:,None])[:,:,None]/R
        D[j,:,j]=1.
        self.D=W[:,:,None]*D
        V=np.fft.fft(self.D,axis=1)
        v=np.fft.fftfreq(N)*N
        v[0]=1.
        V=V/(1j*v[None,:,None])
        V[:,0,:]=0.
        E=np.fft.ifft(V,axis=1).real
        self.c=E-E[:,0:1,:]
        self.Co=self.D-self.mat.T[:,None,:]/(2*pi)
    def jac(self,phi):
        u=(phi/(2*pi)%1)*self.N
        k=np.floor(u).astype(int)
        t=(u-k)[...,None]
        kp=(k+1)%self.N
        k=k%self.N
        c=self.c[self.j,k]
        c1=self.c[self.j,kp]
        d=self.Co[self.j,k]
        d1=self.Co[self.j,kp]
        dx=2*pi/self.N
        W=(c1-c)*(3-2*t)*t*t+c+dx*t*(1-t)*(d*(1-t)-d1*t)
        D=(c1-c)*(6-6*t)*t/dx+d*(1-4*t+3*t*t)+d1*(3*t*t-2*t)
        return W.sum(axis=1),D+self.mat.T[None,:,:]/(2*pi)
    def forward(self,phi):
        W,U=self.jac(phi)
        return phi/(2*pi)+np.linalg.solve(self.mat,W.T).T
    def inverse(self,y,init=None,grad=True):
        a,b=self.a,self.b
        n,m=y.shape
        phi=2*pi*y.copy() if init is None else init.copy()
        active=np.arange(n)
        for k in range(22):
            if len(active)==0:break
            sub=phi[active]
            W,U=self.jac(sub)
            D=(sub/(2*pi)-y[active])@self.mat.T+W
            step=np.linalg.solve(U.transpose(0,2,1),D[...,None])[...,0]
            err=np.max(abs(step),axis=1)
            phi[active]-=step/np.maximum(1.,err[:,None]/1.7)
            active=active[err>1.e-9]
        if len(active):raise ArithmeticError((len(active),err.max()))
        val=-(np.cos(phi)@(b-a))
        if not grad:return phi,val
        W,U=self.jac(phi)
        adj=np.linalg.solve(U,((b-a)*np.sin(phi))[...,None])[...,0]
        return phi,val,adj@self.mat
def close(n,t=.12,C=150):
    g,a,b=grid(n,t)
    T=n*C
    nu,A,B=dual(a,b)
    w=np.rint(T*nu)
    assert min(np.diff(w))>0
    a0,b0=a.copy(),b.copy()
    for l in range(10):
        x=w/T-nu
        if max(abs(x))<1.e-14:break
        a+=A@x;b+=B@x
        nu,A,B=dual(a,b)
    dev=max(max(abs(a-a0)),max(abs(b-b0)))/g
    return a,b,w,T,g,dev
def test(n):
    a,b,w,T,g,D=close(n)
    tor=Torus(a,b)
    y=rng.uniform(-.5,.5,(90,n))
    phi,z,G=tor.inverse(y)
    y1=tor.forward(phi)
    assert np.max(abs(y-y1))<1.e-8
    v=rng.normal(size=n)
    h=1.e-6
    u=tor.inverse(y+h*v,phi,False)[1]
    u1=tor.inverse(y-h*v,phi,False)[1]
    err=norm((u-u1)/(2*h)-G@v)/norm(G@v)
    assert err<1.e-6
    f=solve_ivp(rhs(a,b),(0,15.),phi[0],rtol=1.e-11,atol=2.e-12,method='DOP853',
                t_eval=np.linspace(0,15.,70))
    assert f.success
    yo=tor.forward(f.y.T)
    e=max(abs(yo-(y[0]+f.t[:,None]*tor.nu)).flat)
    print('n',n,'inverse deriv discrepancy %.4g orbit error %.4g'%(err,e))
    assert e<1.e-6
def optimize(n,C=150,rad=.12,bands=False):
    a,b,w,T,g,D=close(n,rad,C)
    print('ladder M',n,'period',T,'maximum movement/g %.5g'%D)
    tor=Torus(a,b)
    x=rng.uniform(-.5,.5,n)
    grid=2*T
    tau=(np.arange(grid)[:,None]*w[None,:]/grid)%1-.5
    scale=np.sqrt(n)
    def evaluate(at,ds,grad):
        v=[]
        mat=[]
        for pp in range(0,len(ds),256):
            r=tor.inverse(at[None,:]+ds[pp:pp+256],grad=grad)
            v.append(r[1])
            if grad:mat.append(r[2])
        F=np.concatenate(v)*scale
        if grad:return F,np.concatenate(mat)*scale
        return F
    H=evaluate(x,tau,False)
    H0=max(abs(H))
    m0=np.sqrt(np.mean(H*H))
    print('  initial max and rms times sqrt(M) %.6f %.6f'%(H0,m0))
    for step in range(5):
        mask=abs(H).argsort()[-24*n:]
        y=tau[mask]
        phi=tor.inverse(x[None,:]+y)[0]
        last=x.copy()
        p=10.+step*30
        def fun(z):
            nonlocal last,phi
            ph=phi+2*pi*(z-last)[None,:]
            phi,F,G=tor.inverse(z[None,:]+y,ph)
            last=z.copy()
            K=abs(F)*scale
            m=max(K)
            w=np.exp((K-m)*p)
            return m+np.log(w.sum())/p,scale*(w*np.sign(F))@G/w.sum()
        res=minimize(fun,x,jac=True,method='L-BFGS-B',
                     bounds=list(zip(x-.025,x+.025)),options={'maxiter':35,'maxcor':12})
        x=res.x
        H=evaluate(x,tau,False)
        print('  cycle',step,'max %.6g rms %.6g'%(max(abs(H)),norm(H)/np.sqrt(len(H))))
    # Finer independent ODE sample, and small case plane-wave check
    N=8*T
    ph=tor.inverse(x[None,:]-.5)[0][0]
    sol=solve_ivp(rhs(a,b),(0,T),ph,method='DOP853',rtol=1.e-10,atol=1.e-11,t_eval=np.arange(N)*T/N)
    sig=-(b-a)@np.cos(sol.y)
    err=max(abs(H-sig[::4]*scale))
    print('  fine max %.6g  orbit disagreement %.4g'%(max(abs(sig))*scale,err))
    assert err<2.e-4
    if bands:
        P=int(np.ceil(4.5*T/(2*pi)))
        ev=np.sort(np.r_[band_edges(sig,T,P,0.,b[-1]+.25),band_edges(sig,T,P,1.,b[-1]+.25)])
        pairs=np.c_[ev[2*w.astype(int)-1],ev[2*w.astype(int)]]
        error=max(abs(ev[0]),abs(pairs-np.c_[a,b]).max())
        print('  plane waves',2*P+1,'edge error %.5g g'%(error/g))
        assert error<.002*g
if __name__=='__main__':
    for n in [4,16,50]:
        test(n)
    optimize(8,120,bands=True)
    optimize(16)
    optimize(32)
    print('PASS on numerical identities only')
