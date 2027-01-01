"""Produce trial polynomials. The verifier trusts no floating-point accuracy of this script."""
import sys
from pathlib import Path
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/"code"))
from targets import *
def solve(nr,nt,T=.5):
    z,w,s=quadrature(nr,nt)
    K=integral_matrix(z,w,s); kn=Kbars(z).T[:,:,None]; edges=np.array([-1,0,1])
    u0=edges[None,:]+4*z.real[:,None]*T
    out=[]
    for sign in [1,-1]:
        u=u0.copy()
        for step in range(100):
            new=u0-K@rho(u,s[:,None],sign)
            for j in range(3): new += kn[j]*rho(u,j,sign)
            diff=np.max(np.abs(new-u))
            u=.85*new+.15*u
            if diff<1e-13: break
        out.append(np.concatenate([u,rho(u,s[:,None],sign)],axis=1))
    return (z-ZC[s])/RADIUS,np.stack(out,axis=-1).reshape(3,nr*nt,2,3,2).transpose(1,2,3,4,0)
def basis(x,d):
    return np.stack([((x**m).imag if l else (x**m).real)*(abs(x)**(2*k)) for m in range(d+1) for k in range((d-m)//2+1) for l in range(int(m>0)+1)],axis=1)
if __name__=='__main__':
    x,b=solve(16,56)
    x=x[:16*56]
    bb=b.reshape(len(x),-1)
    d=12
    co=np.linalg.lstsq(basis(x,d),bb,rcond=None)[0]
    # trial data indexed by sign, cut, patch, (u/P), order m, radial power k, real/sine
    coef=co.reshape(-1,2,3,2,3).transpose(3,2,4,1,0)
    with open(root/'trial.txt','w') as fp:
        print(d,file=fp)
        for vec in coef.reshape(-1,coef.shape[-1]):
            print(*np.rint(vec*10**12).astype('int64'),file=fp)
