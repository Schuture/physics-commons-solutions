"""Check the geometric counting, slope determinant, and compression in the sector estimates."""
import os
for item in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[item]='1'
import numpy as np
from scipy.linalg import norm,block_diag
rng=np.random.default_rng(619)
def random_dir(n):
    v=rng.normal(size=(n,3))
    return v/np.linalg.norm(v,axis=1)[:,None]
def random_matrix(n):
    V=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    V=V+V.T.conj()
    return V/norm(V,2)
def geometric():
    h=.15
    eta=h/100
    rad=h**2/1000
    m=300000
    for low,top in [(h,h+.01),(.8,1.1),(2-h-.02,2-h)]:
        q=rng.uniform(low,top,m)
        r=np.sqrt(1+rng.uniform(-rad,rad,m))
        t=np.sqrt(1+rng.uniform(-rad,rad,m))
        x=(r*r+t*t-q*q)/(2*r*t)
        s=np.sqrt(1-x*x)
        d=np.c_[np.ones(m),np.zeros((m,2))]
        e=np.c_[x,s,np.zeros(m)]
        nr=d+eta*.85*random_dir(m)
        nr/=np.linalg.norm(nr,axis=1,keepdims=True)
        nt=e+eta*.85*random_dir(m)
        nt/=np.linalg.norm(nt,axis=1,keepdims=True)
        axis=np.cross(nr,nt)
        axis/=np.linalg.norm(axis,axis=1,keepdims=True)
        a=(nr+.8*eta*random_dir(m))*r[:,None]
        b=(nt+.8*eta*random_dir(m))*t[:,None]
        det=4*(np.cross(a,b)*axis).sum(axis=1)
        print('length interval',low,top,'minimum sine/h %.6g other-pair determinant/h %.6g'%(min(s)/h,min(det)/h))
        assert min(s)>h/2 and min(det)>h
    # Spherical cap and two-shell volume tests by drawing p from a shell.
    for L,H,Q,d in [(.025,.03,.011,.6),(.06,.06,.003,1.984),(.045,.04,.025,2.),(.005,.009,.03,1.2)]:
        r=rng.uniform((1-L)**1.5,(1+L)**1.5,m)**(1/3)
        p=r[:,None]*random_dir(m)
        q=p+np.array([d,0.,0.])
        q2=q+Q*random_dir(m)
        msk=abs((q2*q2).sum(axis=1)-1)<=H
        assert np.all(abs((q[msk]*q[msk]).sum(axis=1)-1)<=H+10*Q)
        area=4*np.pi*((1+L)**1.5-(1-L)**1.5)/3
        joint=area*(abs((q*q).sum(axis=1)-1)<=H).mean()
        translated=area*(abs((q*q).sum(axis=1)-1)<=H+10*Q).mean()
        orig=area*(abs(p[:,0])<=Q).mean()
        rs=np.sqrt(np.linspace(1-L,1+L,801))
        cross=lambda H0:np.maximum(0,np.minimum((rs+d)**2,1+H0)-np.maximum((rs-d)**2,1-H0)).mean()/(2*H0)
        print('    deterministic shell ratio, expanded, sampled angular belt',cross(H),cross(H+10*Q),orig/(L*Q))
        assert max(cross(H),cross(H+10*Q))<=1+1.e-12
        assert joint<9*L*H/d and translated<10*L*(H+10*Q)/d and orig<20*L*Q

def frames(p):
    v=p/np.linalg.norm(p)
    a=np.eye(3)[np.argmin(abs(v))]
    b=np.cross(a,v)
    b/=norm(b)
    return np.column_stack((b,np.cross(v,b)))
def rot(p,q):
    a=p/norm(p)
    b=q/norm(q)
    w=np.outer(b,a)-np.outer(a,b)
    return np.eye(3)+w+w@w/(1+a@b)

def lifting():
    m,n=13,8
    for d in [1.e-3,1.e-4,1.e-6]:
        h=.2
        rad=h*h/1000
        p=random_dir(m)*np.sqrt(1+rng.uniform(-rad,rad,(m,1)))
        po=random_dir(n)*np.sqrt(1+rng.uniform(.04,.8,(n,1)))
        P=np.r_[p,po]
        v=random_matrix(m+n)
        V=np.kron(v,np.eye(3))
        F0=block_diag(*[frames(a) for a in p])
        s=random_dir(1)[0]*10*d
        F=block_diag(*[rot(a,a+s)@frames(a) for a in p])
        assert norm(F,2)<1+1.e-12 and norm(F-F0,2)<3*norm(s)
        F=np.r_[F,np.zeros((3*n,2*m))]
        F0=np.r_[F0,np.zeros((3*n,2*m))]
        H=np.diag(np.repeat((p*p).sum(axis=1)-1+2*p@s,2))-d*F0.T@V@F0
        C=block_diag(*[(a@a-1)*np.eye(3)-np.outer(a,a) for a in P+s])
        E=np.eye(3*(m+n))-F@F.T
        inv=np.linalg.inv(E@C@E+F@F.T)
        shift=d*inv@E@V@F
        err=norm((C-d*V)@(F+shift)-F@H,2)
        print('d',d,'rotation/s',norm(F-F0,2)/norm(s),'outside/d',norm(shift,2)/d,'residual cost/d^2',err/d**2)
        assert err<500*d*d and norm(F.T@shift)<1.e-11

def constants():
    for h in [.25,.1,.05,1.e-4]:
        A=1.e5/h
        assert 16/(h/100)**2 < A**2
        assert 512**2*2 < A**3
        assert 512**4/h<A**4
        assert 1.e7*64*100<A**20
        for y in (1000.,2000.,1.e8):
            assert 2+y/np.log(2)<4*y and 2+(y+np.log(8))/np.log(2)<4*y
    print('constant checks passed')
if __name__=='__main__':
    geometric()
    lifting()
    constants()
    print('PASS')
