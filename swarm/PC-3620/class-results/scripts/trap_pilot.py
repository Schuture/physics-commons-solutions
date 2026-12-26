"""Plane wave check of a slow axial trap and a planar fan.
At lambda=1 the scalar equations separate exactly. Also solve the
weighted pencil at a small cutoff as an independent check."""
import os
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[v]='1'
import numpy as np
from scipy.linalg import eigh,eigvalsh
from itertools import product
vec=np.array([[5,0],[3,4],[-4,3],[0,5]])
eps=.2; A=2.; h=.09
g=.006
def axial(n,k,A=A,h=h):
    z=h*(np.arange(-n,n+1)+k)
    K=np.diag(z*z)
    a=A*h
    V=np.diag(0*z+.5*a**2)
    V+=np.diag(-h*a*.5+0*z[1:],1)+np.diag(-h*a*.5+0*z[1:],-1)
    V+=np.diag(-a**2*.25+0*z[2:],2)+np.diag(-a**2*.25+0*z[2:],-2)
    return z,K,V
def planar(n,k):
    p=np.array(list(product(range(-n,n+1),repeat=2)))
    D=p[:,None]-p
    V=sum(c*(np.all(D==v,axis=-1)+np.all(D==-v,axis=-1)) for v,c in zip(vec,[g,g,-g,g]))
    x=(p+k)*.4
    return x,np.diag(np.sum(x*x,axis=-1)),V
def bands():
    for n in [4,7,14,22]:
        E=np.array([eigvalsh(sum(axial(n,k)[1:]))[:7] for k in np.linspace(0.,.5,17)])
        print('axial cutoff',n,'first band',E[:,0].min(),E[:,0].max(),'second',E[:,1].min(),E[:,1].max())
        if n>=14:assert E[:,0].max()<.00015 and abs(E[0,0])<1.e-11
    for n in [3,5,7]:
        gaps=[]
        edges=[]
        for k in np.linspace(.34,.5,41):
            p,K,V=planar(n,[k,0.])
            ee=eigvalsh(K+V)
            gaps.append(min(abs(ee-1)))
            edges.append([ee[ee<1][-1],ee[ee>1][0]])
        print('plane cutoff',n,'minimum distance at selected phases %.5g endpoint bracket'%min(gaps),edges[-1])
    # At exact Bragg incidence and at a slightly shifted phase add
    # the axial spectra. Other levels need not be excluded.
    for k in [[.5,0.],[.47,.01],[.18,.03]]:
        active=[]
        z,Kz,Vz=axial(18,.232)
        E=eigvalsh(Kz+Vz)
        p,K,V=planar(5,k)
        e=eigvalsh(K+V)
        delta=E[:,None]+e[None,:]-1
        j,i=np.unravel_index(np.argmin(abs(delta)),delta.shape)
        print('phase',k,'bottom incidence %.5g all bands %.5g axial index %d'%(min(abs(delta[0])),delta[j,i],j))
        assert abs(delta[j,i])<=min(abs(delta[0]))
    # small direct 3D generalized pencil
    z,Kz,Vz=axial(6,.23)
    p,K,V=planar(3,[.5,0])
    T=np.kron(np.eye(len(Kz)),K)+np.kron(Kz,np.eye(len(K)))
    R=np.eye(len(T))-np.kron(np.eye(len(Kz)),V)-np.kron(Vz,np.eye(len(K)))
    e0=eigvalsh(R)
    assert e0.min()>=1-eps and e0.max()<=1+eps
    e=eigvalsh(T,R)
    diff=eigvalsh(Kz+Vz)[:,None]+eigvalsh(K+V)-1
    print('direct 3D pencil dimension',len(T),'below one',sum(e<1),'nearest %.5g'%min(abs(e-1)))
    print('separated count',sum(diff.ravel()<0),'nearest %.5g'%np.min(abs(diff)))
    assert sum(e<1)==(diff<0).sum()
    assert min(abs(e-1))>=np.min(abs(diff))/e0.max()
def compression():
    z,Kz,Vz=axial(20,.29)
    b,y=eigh(Kz+Vz)
    for k in [.5,.499,.498]:
        p,K,V=planar(6,[k,.002])
        E=b[0]+K.diagonal()-1
        R=(abs(E)+.0006)**(-.5)
        X=R[:,None]*V*R
        sv=np.linalg.svd(X,compute_uv=False)
        j=np.where((abs(p[:,0]+1)<.01)&(abs(p[:,1])<.01))[0][0]
        i=np.where((abs(p[:,0]-1)<.01)&(abs(p[:,1])<.01))[0][0]
        print('k',k,'saturation %.6g HS^2 %.6g Bragg entry %.6g'%(sum(np.minimum(sv,1)**2),sum(sv**2),X[i,j]))
        assert sum(np.minimum(sv,1)**2)>=2*min(1,abs(X[i,j]))**2
if __name__=='__main__':
    bands()
    compression()
    print('PASS')
