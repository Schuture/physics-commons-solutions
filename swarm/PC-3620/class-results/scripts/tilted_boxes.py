"""Anisotropic averages at small relative angle, including angles below sqrt(delta)."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.linalg import eigh,norm
from scipy.linalg import block_diag
from scipy.optimize import root
from sector_curved import rotation,frame
rng=np.random.default_rng(13313)
def herm(n):
    A=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    H=A+A.conj().T
    return H/norm(H,2)
def unit(x):return x/norm(x,axis=-1,keepdims=True)
def mag(theta,s):
    z=s@theta
    return -z+np.sqrt(1-(s*s).sum(axis=-1)+z*z)
def tophys(theta,s):return mag(theta,s)[...,None]*theta+s
def geometry(b,delta):
    # Test the change to (m_C,s_perp), covering by boxes and frozen shells.
    theta=unit(rng.normal(size=3))
    eye=np.eye(3)
    D=unit(np.cross(theta,eye[np.argmin(abs(theta))]))
    E=np.cross(theta,D)
    om=max(delta,b*b)
    s=rng.uniform(-.001,.001,3)
    c=mag(theta,s)
    n=tophys(theta,s)
    p=unit(np.cross(n,E))
    e=unit(-n+1.3*b*p)
    theta2=unit(e-s)
    assert norm(tophys(theta2,s)-e)<1.e-12
    eps=.001
    R=rng.uniform(-eps,eps,(4000,3))
    m=c+R[:,0]*om
    y=s-(s@theta)*theta+b*R[:,1:]@np.stack([D,E])
    S=y+(np.sqrt(1-(y*y).sum(axis=1))-m)[:,None]*theta
    assert max(abs(mag(theta,S)-m))<1.e-12
    ext=norm(S-s,axis=1)/b/eps
    height=abs((S-s)@n)/om/eps
    assert max(ext)<5 and max(height)<5
    rho=norm(tophys(theta,S)+tophys(theta2,S),axis=1)
    assert min(rho)>.8*b and max(rho)<2.1*b
    largest=0
    for u in (theta,theta2):
        d=rng.uniform(-1.,1.,(len(S),3))*b/100
        L=(10**rng.uniform(np.log10(om),max(np.log10(om),-1),len(S)))
        a=mag(u,s)+rng.uniform(-1,1,len(S))*L
        P=unit(u+d)*a[:,None]
        f0=((P+s)**2).sum(axis=1)-1
        fs=((P+S)**2).sum(axis=1)-1
        ratio=max(abs(fs-f0)/eps/(om+b*abs(f0)))
        largest=max(largest,ratio)
        assert ratio<100
        assert np.all(abs(fs)<=2*(abs(f0)+om))
    print('b %.5g omega %.5g chart radius %.5g axial %.5g variation %.5g'%(b,om,max(ext),max(height),largest))
def mixed(b,delta,m):
    # Deliberately large radial spread and shifted angular axes.
    z=np.array([.0001,.053,.001])
    omega=max(b*b,delta)
    P0=np.array([1.,0,0])
    Q0=np.array([-np.sqrt(1-b*b),b,0])
    y=delta*np.array([.017,-.004,.011])
    n=4
    def side(c):
        e=unit(c-z)
        p=np.stack([c-z+v*e for v in [0.,.035*delta,.014,-.022]])
        J0=[frame(u) for u in p]
        H=herm(n)
        G=H if m==1 else np.kron(H,np.eye(3))
        split=.1*herm(n*m)
        def V(s):
            if m==1:return G+split
            J=block_diag(*[rotation(q,s)@v for q,v in zip(p,J0)])
            return J.T@G@J+split
        def F(s):
            return np.diag(np.repeat(((p+s-c)*(p+s+c)+2*(p+s)*y).sum(axis=1),m))-delta*V(s)
        def sec(s,t,u):
            q,w=np.polynomial.legendre.leggauss(3)
            M=np.zeros_like(split)
            for v,a in zip((1+q)/2,w/2):
                S=v*s+(1-v)*t
                M+=a*(V(S+1.e-5*u)-V(S-1.e-5*u))/(2.e-5)
            return np.diag(np.repeat((2*p+s+t+2*y)@u,m))-delta*M
        def state(s):
            lam,U=eigh(F(s))
            # high radial expansion in the variable s-z
            f0=((p+z-c)*(p+z+c)).sum(axis=1)
            f1=((p+s-c)*(p+s+c)+2*(p+s)*y).sum(axis=1)
            for i in range(m,3*m):
                a=U[:,i]
                ids=np.where(abs(np.repeat(f0,m))>.01)[0]
                r=np.repeat(lam[i]+f0-f1,m)[ids]/np.repeat(f0,m)[ids]
                v=delta/np.repeat(f0,m)[ids]*(V(s)@a)[ids]
                assert norm(a[ids]-v/(1-r))<1.e-11
                assert norm(a[ids])<500*delta
            return lam,U
        return F,sec,state
    X,xsec,xstate=side(P0);Y,ysec,ystate=side(Q0)
    n1=np.array([1.,0,0]);n2=np.array([0.,1.,0])
    mid=m+m//2
    ex=eigh(X(z))[0][mid];ey=eigh(Y(z))[0][mid]
    found=[]
    def vec(r):return z+r[0]*delta*n1+r[1]*delta/b*n2
    for i in range(m,3*m):
        for j in range(m,3*m):
            def err(r):
                s=vec(r)
                return np.array([eigh(X(s))[0][i]-ex,eigh(Y(s))[0][j]-ey])/delta
            ans=root(err,np.zeros(2),options={'eps':1.e-8})
            s=vec(ans.x)
            if norm(err(ans.x))>5.e-5 or abs(s[0]-z[0])>.03*omega or abs(s[1]-z[1])>.03*b:continue
            _,U=xstate(s);_,V=ystate(s)
            found.append((s,U[:,i],V[:,j]))
    assert len(found)
    mat=np.zeros((len(found),len(found)),complex)
    for i,(s,u,v) in enumerate(found):
        for j,(t,r,w) in enumerate(found):
            a,bx=[np.vdot(u,xsec(s,t,n)@r) for n in (n1,n2)]
            c,d=[np.vdot(v,ysec(s,t,n)@w).conj() for n in (n1,n2)]
            mat[i,j]=a*d-bx*c
    jac=mat.diagonal().real
    Z=np.stack([np.kron(u,v.conj())/np.sqrt(j) for (_,u,v),j in zip(found,jac)],axis=1)
    errmix=norm(mat/np.sqrt(np.outer(jac,jac))-np.eye(len(jac)),2)
    print('b %.6g pol %d roots %2d min jac/b %.7g Gram %.4g Bessel*b %.6g'%(b,m,len(found),min(jac/b),errmix,norm(Z,2)**2*b))
    assert min(jac/b)>2 and norm(Z,2)**2*b<1 and errmix<.01
def volume():
    a=10.**rng.uniform(-5,-.3,100000)
    delta=a*rng.uniform(.00001,.05,len(a))
    b=10.**rng.uniform(np.log10(a),0)
    w=np.maximum(delta,b*b)
    J=w*10**rng.uniform(0,2,len(a));L=J*10**rng.uniform(0,2,len(a))
    trial=(w/L)**2*(w/J)**2*J*(b+L)**2/(w*b*b)
    assert max(trial)<4
    h=10.**rng.uniform(-15,-.4,len(a))
    r=10.**rng.uniform(np.log10(h),-.35)
    v=r**(2./3)*1.e-4
    assert max(v*(1+v*v/r**2))<3
    Z=rng.random(len(r))**4
    K=1./np.sqrt(v)/np.maximum(Z,np.sqrt(v))
    U=1+Z/np.sqrt(v)
    assert max(1/(K*v*U))<=1+1.e-12 and max(K*Z**2/U)<1
    t=1.e2*h*h*U
    assert max(h**4*(1+v*v/r**2)*Z**2/t**2)<.0003
    print('volume product maximum %.7g, interface and interaction ratio %.7g'%(max(trial),max((1/(v*K)+K*Z**2)/U)))
if __name__=='__main__':
    for b in [3.e-5,.0004,.001,.012,.22]:geometry(b,2.e-7)
    for m in (1,2):
        for b in [.03,.003,.00075]:mixed(b,1.e-6,m)
    volume()
    print('PASS')
