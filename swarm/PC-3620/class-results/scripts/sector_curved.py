"""Spectral averaging on displaced quadratic shells. Test the vector-polarization correction too."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from scipy.linalg import block_diag, norm
rng=np.random.default_rng(6425)

def rotation(p,s):
    # Regular also for small complex s. No conjugation in this analytic continuation.
    a=p/norm(p)
    b=(p+s)/np.sqrt((p+s)@(p+s))
    K=np.outer(b,a)-np.outer(a,b)
    return np.eye(3)+K+K@K/(1+a@b)
def frame(p):
    a=p/norm(p)
    b=np.cross(a,np.eye(3)[2])
    b/=norm(b)
    return np.c_[b,np.cross(a,b)]
def herm(n):
    v=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    v+=v.conj().T
    return v/norm(v,2)

def pencil(P,d,y,mode):
    V=herm(len(P))
    if mode==2:V=np.kron(V,np.eye(3))
    # A small constant perturbation splits double polarization levels, as in the averaging proof.
    splitting=0.001*d*herm(2*len(P)) if mode==2 else 0.
    frames=[frame(p) for p in P]
    def F(s):
        return np.eye(len(P)) if mode==1 else block_diag(*[rotation(p,s)@f for p,f in zip(P,frames)])
    def X(s):
        G=F(s)
        return np.diag(np.repeat(((P+s)**2).sum(axis=1)-1+2*(P+s)@y,mode))-d*G.T@V@G+splitting
    def vel(s):
        # symmetric difference in a purely imaginary parameter
        E=1.e-5
        return np.array([(X(s+1j*E*v)-X(s-1j*E*v))/(2j*E) for v in np.eye(3)[:2]])
    def point(s,i):
        a,U=np.linalg.eigh(X(s))
        u=U[:,i]
        w=(u.conj()@vel(s)@u).real
        return a[i],w,u
    return F,X,vel,point

def test(q,mode,anti=False):
    n=3
    p0=np.array([1.,0.,0.])
    p1=np.array([1-.5*q*q,q*np.sqrt(1-.25*q*q),0])
    P=p0+rng.normal(size=(n,3))*q*.00015
    Q=p1+rng.normal(size=(n,3))*q*.00015
    d=q*1.e-5
    if anti:
        p0=np.array([np.sqrt(1.-q*q),q,0.])
        p1=np.array([-p0[0],q,0.])
        P=p0+rng.normal(size=(n,3))*q*q*.00025
        Q=p1+rng.normal(size=(n,3))*q*q*.00025
        d=q*q*.000045
    y=rng.uniform(-1.,1.,3)*d
    F,X,V,U=pencil(P,d,y,mode)
    G,Y,W,T=pencil(Q,d,y,mode)
    det=4*(P[:,0,None]*Q[:,1]-P[:,1,None]*Q[:,0])
    dd=np.repeat(np.repeat(det,mode,axis=0),mode,axis=1).ravel()
    assert min(dd)>q*.5
    vec=[]
    param=[]
    jac=[]
    maxerr=0.
    for i in range(n*mode):
        for j in range(n*mode):
            s=np.zeros(3)
            for it in range(12):
                e,v,u=U(s,i)
                f,w,z=T(s,j)
                mat=np.array([v,w])
                if max(abs(e),abs(f))<1.e-15:break
                s[:2]-=np.linalg.solve(mat,[e,f])
            maxerr=max(maxerr,abs(e),abs(f))
            param.append(s)
            vec.append(np.kron(u,z.conj()))
            jac.append(np.linalg.det(mat))
    L=np.array(vec).T
    Z=L/np.sqrt(jac)
    I0=Z.T.conj()@(dd[:,None]*Z)
    lim=norm(Z,2)**2*min(dd)
    assert lim<=2 and norm(I0-np.eye(len(jac)),2)<.01
    points=np.array(param)
    assert np.max(abs(points))<.006
    if anti: assert np.max(abs(points[:,1]))<.003*q
    off=0.
    # Cross-secants computed by midpoint analytic derivative. Quadratic part exact.
    # Sample several pairs of different roots, integrate the varying polarization.
    nodes,weights=np.polynomial.legendre.leggauss(4)
    for i in range(1,len(param)):
        j=rng.integers(i)
        R0=sum(w*V((a+1)*param[i]/2+(1-a)*param[j]/2) for a,w in zip(nodes,weights))/2
        R1=sum(w*W((a+1)*param[i]/2+(1-a)*param[j]/2) for a,w in zip(nodes,weights))/2
        DD=np.kron(R0[0],R1[1].conj())-np.kron(R0[1],R1[0].conj())
        off=max(off,abs(Z[:,i].conj()@DD@Z[:,j]))
    print('q %.4g species %d det-min/q %.4g root err %.4g max secant product %.4g base Gram error %.4g Bessel d||Z||^2 %.7g'%(
        q,mode,min(dd)/q,maxerr,off,norm(I0-np.eye(len(jac)),2),lim))
    assert maxerr<1.e-11 and off<2.e-6
    if mode==2:
        # Analyticity and frame norm control in a larger complex polydisk.
        for a in range(30):
            s=rng.uniform(-.001,.001,3)+1j*rng.uniform(-.001,.001,3)
            R=F(s)
            assert norm(R.T@R-np.eye(R.shape[1]))<1.e-11 and norm(R,2)<1.1
    if anti:return
    # Radial alternative. Every pair of modes from two small separated cells.
    for s in rng.normal(size=(40,3))*.001:
        Q1=Q-p1+p0*(1+q)
        A=((P+s)**2).sum(axis=1)-1+2*(P+s)@y
        B=((Q1+s)**2).sum(axis=1)-1+2*(Q1+s)@y
        assert max(min(abs(A)),min(abs(B)))>.5*q
if __name__=='__main__':
    for q in (.18,.025,.004):
        for mode in (1,2):
            test(q,mode)
    print('PASS')
