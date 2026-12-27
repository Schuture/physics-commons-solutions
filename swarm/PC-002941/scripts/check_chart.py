"""Tests for Section 4S. Small complete charts with all the free modes.
Deterministic seed, finite matrices and self-normalized importance estimates."""
import numpy as np
from scipy.integrate import quad
from scipy.linalg import null_space, svdvals
from stealth import pY,cutoff

seed=29410419
rng=np.random.default_rng(seed)

class Chart:
    def __init__(self,N):
        self.N=N
        self.t=2*np.pi*np.fft.fftfreq(N)
        self.chi=cutoff(self.t)
        self.klo=(abs(self.t)<=1.)
        self.phase=np.exp(-1j*self.t[:,None]*np.arange(N))
        self.P=(self.phase.conj().T@np.diag(self.klo)@self.phase).real/N
        self.Q=null_space(self.P,rcond=1.e-9)
        self.D=N+self.Q.shape[1]
    def solve(self,x,Y,a,diagnostic=False):
        # x normalized separation coordinate, Y normalized free center.
        u=a*Y;A=a*(1.5+x)
        c=u.copy()
        t=self.t[:,None]
        # all nonzero Fourier modes evaluated by explicit exponentials
        it=-1j*t
        ca=np.cos(t*A)
        for _ in range(18):
            v=np.exp(it*c)*ca
            mode=np.divide(v-1.,it,out=np.zeros_like(v),where=it!=0.)
            mode[0]=c
            hf=self.chi*np.sum(self.phase*(mode-c),axis=1)
            cn=u-np.fft.ifft(hf).real
            if np.max(abs(c-cn))<1.e-16:
                c=cn
                break
            c=cn
        v=np.exp(it*c)*ca
        J=np.eye(len(c))+np.fft.ifft(self.phase*self.chi[:,None]*(v-1.),axis=0).real
        JA=np.fft.ifft(-1j*self.phase*self.chi[:,None]*np.exp(it*c)*np.sin(t*A),axis=0).real
        sign,logdet=np.linalg.slogdet(J)
        R=.5*((c@c)/a**2-Y@Y)+logdet
        assert sign>0. and abs(c).max()<=a/2
        if diagnostic:
            modes=np.sum(((v-1)*self.phase),axis=1)
            err=max(abs(modes[self.klo]).max(),abs(c.sum()),abs((c-u)+np.fft.ifft(hf).real).max())
            assert err<5.e-13
            assert svdvals(J-np.eye(len(c)))[0]<.24
            return c,A,J,JA,err
        return R,c,A
    def f(self,z,a):
        x=z[:self.N];Y=self.Q@z[self.N:]
        return self.solve(x,Y,a)[0]
    def get(self):
        x=rng.uniform(-.5,.5,self.N)
        while True:
            z=(np.eye(self.N)-self.P)@rng.uniform(-.125,.125,self.N)
            if abs(z).max()<=.125:return x,z

def differences(C,a):
    x,Y=C.get()
    c,A,J,JA,err=C.solve(x,Y,a,True)
    z=np.r_[x,C.Q.T@Y]
    e=np.eye(len(z))*3.e-4
    f=lambda X:C.f(X,a)
    d=np.array([f(z+h)-f(z-h) for h in e])/(6.e-4)
    H=np.array([[(f(z+h+k)-f(z+h-k)-f(z-h+k)+f(z-h-k))/3.6e-7 for h in e] for k in e])
    h=1.e-6
    JAcheck=np.array([(C.solve(x+h*j,Y,a)[1]-C.solve(x-h*j,Y,a)[1])/(2*a*h) for j in np.eye(C.N)]).T
    e1=np.max(abs(JAcheck+np.linalg.solve(J,JA)))
    assert e1<1.e-6 and svdvals(H)[0]<15*a and max(abs(d))<10*a
    q=.86
    B=lambda x,s:pY(A+a*x,c+a*s,a,q/2)
    b=1.e-4
    D1=(B(b,0)-B(-b,0))/(2*b*a)
    D2=(B(0,b)-B(0,-b))/(2*b*a)
    e2=max(abs(D1+1j*np.exp(-.5j*q)))+max(abs(D2))
    assert e2<25*a
    print("n dim a gap derivative_error B_gradient_error/a Hessian_norm/a minimum_curvature",C.N,C.D,a,err,e1,e2/a,svdvals(H)[0]/a,1+np.linalg.eigvalsh(H)[0])

def section(C,M):
    # Uniform with respect to Euclidean volume in the high-mode subspace.
    n=C.N;d=C.Q.shape[1]
    out=[]
    total=0
    while total<M:
        Z=rng.normal(size=(4096,d))
        Z*=((n**.5/8)*rng.random(4096)**(1/d)/np.linalg.norm(Z,axis=1))[:,None]
        Y=Z@C.Q.T
        Y=Y[np.max(abs(Y),axis=1)<=.125]
        total+=len(Y)
        out.append(Y)
    return np.vstack(out)[:M]

def sample(C,a,M):
    Z=quad(lambda x:np.exp(-x*x/2),-.5,.5)[0]
    var=quad(lambda x:x*x*np.exp(-x*x/2),-.5,.5)[0]/Z
    w=[];X=[];Y0=[];B=[]
    for Y in section(C,M):
        x=rng.uniform(-.5,.5,C.N)
        r,c,A=C.solve(x,Y,a)
        w.append(np.exp(-.5*(x@x+Y@Y)-r))
        X.append(x);Y0.append(Y)
        B.append([(pY(A,c,a,q/2)-pY(.015*a/.01,0.,a,q/2))/a for q in [0.,.52,.99]])
    w=np.asarray(w);w/=w.sum()
    def eig(x):
        z=x-w@x
        return np.linalg.eigvalsh(z.conj().T@(z*w[:,None]))
    sp=eig(np.array(X))
    assert sp[0]>.7*var and sp[-1]<1.3*var
    print("seed n a samples ESS expected_var min_max_cov",seed,C.N,a,M,1/(w@w),var,sp[[0,-1]])
    for b in np.array(B).transpose(1,0,2):
        sb=eig(b)
        print("B/a min_max_cov",sb[[0,-1]])
        assert sb[0]>.6*var and sb[-1]<1.3*var
    yy=np.array(Y0)
    assert abs(C.P@yy.T).max()<1.e-11
    print("Poincare linear test norm",eig(yy)[-1])
    norm=(yy**2).sum(axis=1)**.5
    print("Poincare norm test",w@(norm**2)-(w@norm)**2)
    assert w@(norm**2)-(w@norm)**2<1.
    for f in [np.array(X)[:,0],norm]:
        for t in [0.1,1.,5.]:
            z=t*(f-w@f)
            assert np.log(w@np.exp(z))+np.log(w@np.exp(-z))<2*t*t
    print("two-sided moment checks passed")
    # truncated normal Stein identity
    for v in [0.,.15,1.4]:
        weight=lambda t:np.exp(-t*t/2-a*t*t*t)
        left=quad(lambda t:t*np.exp(v*t)*weight(t),-.5,.5)[0]
        right=quad(lambda t:(1-np.exp(.5*t*t-.125))*(v-3*a*t*t)*np.exp(v*t)*weight(t),-.5,.5)[0]
        assert abs(left-right)<1.e-14
    print("Stein checks passed")
if __name__=="__main__":
    for n in (7,12):
        for a in (.001,.004,.01):differences(Chart(n),a)
    sample(Chart(9),.004,10000)
