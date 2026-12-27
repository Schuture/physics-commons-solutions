"""Small numerical tests of finite screening and the passage to noisy data."""
import os
for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):os.environ[name]="1"
import numpy as np
from itertools import product
from math import pi
def check(n,E):
    spins=np.array(list(product([-1,1],repeat=n)),dtype=float)
    field=np.zeros(n); field[-1]=-.37
    base=sum((.4+.2*(j%2))*spins[:,i]*spins[:,j] for i,j in E)
    def law(f):
        y=np.exp(base+spins@f)
        return y/y.sum()
    B=[0,1];U=[n-2,n-1]; L=[2,3]
    def masks(J):
        return np.array([np.all(spins[:,J]==u,axis=1)+0. for u in product([-1,1],repeat=len(J))])
    A=masks(B);D=masks(U)
    def cr(M):
        m=np.log(M)
        return np.ptp(m[:,:,None]-m[:,None,:],axis=0).max()
    print('n',n)
    low=1e10
    for z in (0.,.4,1.,3.,8.):
        h=np.zeros(n); h[L]=z
        P=law(h); C=(A*P)@D.T
        gh=C[[0,-1]][:,[0,-1]]
        gh/=gh.sum()
        v=4*(gh[0,0]*gh[1,1]-gh[0,1]*gh[1,0])
        assert abs(cr(C)-cr(gh))<1.e-10
        assert cr(C)<=v/(4*gh.min()**2)+1.e-10
        assert v>=-1e-12 and v<low
        low=v
        print('  field %.1f ghost covariance %.9g log cross %.9g'%(z,v,cr(C)))
    F=(spins[:,-1]+1)*.2+(spins[:,-2]+1)*.3
    b=np.zeros(n);b[L]=1
    P=law(field)
    def cov(P,Z,Y):
        return P@(Z*Y)-(P@Z)*(P@Y)
    def osc(P):
        return (P@(A[-1]*F))/(P@A[-1])-(P@(A[0]*F))/(P@A[0])
    Z=spins@b
    c=cov(P,F,Z)
    u=(spins.T*law(0*field))@spins
    d=osc(P)
    for tau in (.12,.6,1.25,3.):
        al=tau*max((u@b)[L])
        pts,w=np.polynomial.hermite.hermgauss(50)
        y=np.array(list(product(pts*np.sqrt(2),repeat=len(L))))
        weights=np.kron(w,w)/pi
        rn=np.exp(np.sqrt(tau)*y@spins[:,L].T-tau*len(L)/2)
        post=rn*P
        mass=post.sum(axis=1)
        pr=weights*mass
        post/=mass[:,None]
        assert abs(sum(pr)-1)<1e-12
        ex=pr@osc(post)
        kc=pr@cov(post,F,Z)
        assert ex<=d+1e-12 and kc<=c+1e-12 and kc>=c*np.exp(-al)-1e-12
        # squared norm under Gaussian measure and sum of moment squares
        ker=spins[:,L]@spins[:,L].T
        norm=weights@((rn@(P*F))**2)
        exact=(P*F)@np.exp(tau*ker)@(P*F)
        assert abs(norm-exact)<=2e-10*(1+norm)
        print('  precision %.3g osc ratio %.8f covariance ratio %.8f >= %.8f'%(tau,ex/d,kc/c,np.exp(-al)))
def main():
    # Enclose both endpoints of the observed strip by complete layers.
    check(6,[(i,i+1) for i in range(5)])
    check(6,[(0,1),(2,3),(4,5),(0,2),(1,3),(2,4),(3,5)])
if __name__=='__main__':main()

