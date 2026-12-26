"""Try inverse coordinate systems on spectral slit domains."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from period_tuning import Spectrum,grid,pi,np

def fixed(a,b):
    n=len(a)
    s=Spectrum(a,b)
    jac,V=s.get_jac()
    hj=[]
    for v in np.eye(2*n):
        p=1.e-5/n
        u=Spectrum(a+v[:n]*p,b+v[n:]*p).v_max()
        l=Spectrum(a-v[:n]*p,b-v[n:]*p).v_max()
        hj.append((u-l)/(2*p))
    J=np.vstack([jac*.5,np.array(hj).T])
    R=np.linalg.inv(J)[:,:n]/(2*np.sqrt(np.r_[a,b])[:,None])
    U=(np.linalg.inv(.5*(jac[:,:n]+jac[:,n:]))[:, :])
    S=V/np.sqrt(np.r_[a,b])[:,None]
    Z=np.linalg.inv(np.sqrt(a)*jac[:,:n]+np.sqrt(b)*jac[:,n:])
    def show(V):
        return np.round([V.min(),V.max(),abs(V).sum(1).max(),V.sum(1).max()],5)
    print('n',n,'fixed heights',show(R),'B method',show(S),'fixed energy width',show(U),'fixed momentum width',show(Z))
    if n==5:
        print('fixed heights',R)
        print('fixed width',Z)

if __name__=='__main__':
    for n in (2,5,15,24,40,60):
        a,b=grid(n,.876)
        fixed(a,b)
        rng=np.random.default_rng(911644)
        fixed(a+.03/n*rng.normal(size=n),b+.03/n*rng.normal(size=n))
