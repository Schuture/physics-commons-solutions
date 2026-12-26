"""Local vertical-link and tangent-area formulas in the deformation."""
import numpy as np
from scipy.linalg import expm
from trace_checks import vec
from uv_checks import symbols
rng=np.random.default_rng(54331)
def unit(q):
    return q/np.linalg.norm(q,axis=-1,keepdims=True)
def loglink():
    err={}
    for s in (-1,1):
        trials=rng.normal(size=(50,4,3))
        for h in [.03,.01,.003,.001]:
            errors=[]
            for q0,q1,v,w in trials:
                i,j=unit([0.,0.,1.]+h*np.array([q0,q1]))
                def pin(q):
                    return (np.eye(2)+s*vec(q))/2
                V=h*np.cross(i,v);W=h*np.cross(j,w)
                A=np.cross(i,V);B=np.cross(j,W)
                r=np.trace(pin(j)@expm(-vec(B)/2)@expm(vec(A)/2)@pin(i))/np.trace(pin(j)@pin(i))
                exact=-4*np.log(abs(r))
                lead=-s*(A+B)@(j-i)-.5*np.sum((V-W)**2)
                errors.append(abs(exact-lead))
            err[s,h]=max(errors)
            print('link s,h,maximum remainder and remainder/h^4',s,h,max(errors),max(errors)/h**4)
            assert max(errors)<=1000*h**4
def matrix(n,tau):
    k,t=np.meshgrid(np.fft.fftfreq(n)*2*np.pi,np.fft.fftfreq(n)*2*np.pi)
    d,dp,m,w,y=symbols(k,t,tau)
    def op(a):
        r=np.fft.ifft2(a[...,None]*np.fft.fft2(np.eye(n*n).reshape(n,n,n*n),axes=(0,1)),axes=(0,1))
        return r.real.reshape(n*n,n*n)
    D,W=op(d),op(w)
    P=((-1)**np.arange(n*n))[:,None]*op(-1j*m)
    return D,W,P
def areas():
    n=4;N=n*n;D,W,P=matrix(n,.09)
    T=W@P
    par=rng.normal(size=(N,3))
    for h in [.002,.02,.08]:
        q=unit([0.,0.,1.]+par*h)
        e=unit(np.cross(q,[1.,0.,0.]))
        f=np.cross(q,e)
        def deform(q):
            v=-np.cross(q,T@q)
            u=np.linalg.norm(v,axis=-1,keepdims=True)
            return np.cosh(u)*q+1j*np.sinh(u)/u*v,v
        r,v=deform(q)
        assert np.max(abs(np.sum(r*r,axis=-1)-1))<1.e-13
        frame=np.stack([e,f],axis=-1)
        A=np.cross(q,v)
        R=np.array([expm(1j*np.cross(x,np.eye(3)).T) for x in A])
        assert np.max(abs(R@q[...,None]-r[...,None]))<1.e-13
        V=R@frame
        assert np.max(abs(np.cross(V[...,0],V[...,1])-r))<1.e-13
        def diff(u):
            a=1.e-6
            return (deform(unit(q+a*u))[0]-deform(unit(q-a*u))[0])/(2*a)
        M=np.array([diff((e if k<N else f)*(np.arange(N)[:,None]==k%N)) for k in range(2*N)])
        G=np.vstack([np.sum(M*V[...,j],axis=2).T for j in (0,1)])
        E=G-np.eye(2*N)
        norm=np.linalg.norm(E,2)
        assert norm<.95
        power=np.eye(2*N);logdet=0.
        for k in range(1,300):
            power=-power@E
            logdet-=np.trace(power)/k
        error=abs(np.exp(logdet)/np.linalg.det(G)-1)
        print('tangent h,norm,relative determinant error',h,norm,error)
        assert error<1.e-10
if __name__=='__main__':
    loglink()
    areas()

