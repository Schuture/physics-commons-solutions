"""Compute all predictions from the two specified functions, independent of fields."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
from pathlib import Path
from targets import predict,MASS,M,rho,Kbars
import numpy as np
OUT=Path(__file__).resolve().parent.parent/'results'

class Contrast:
    """Dressed CLT at the three endpoints, for the intensity and band contrasts."""
    def __init__(self):
        self.records=[[],[]]
    def __call__(self,sign,edges,z,w,s,K,u):
        columns=[np.where(edges==xi)[0][0] for xi in (-1,0,1)]
        u=u[:,columns]
        eta=z.imag[:,None]
        bars=Kbars(z)
        for stage,V in enumerate([np.broadcast_to(edges[columns][None,:],u.shape),u]):
            c=rho(V,s[:,None],sign)/MASS[s,None]  # conditional CDF
            h0x=1-sum(bars[:,j,None]*rho(V,j,sign,False) for j in range(3))
            p=rho(V,s[:,None],sign,False)/h0x
            self.g=w*MASS[s]
            assert p.min()>-1.e-12
            # test coefficients, one column per cut. Scale of 1 per unit cell.
            testI=4*eta*np.array([[-1.,2.,-1.]])
            testS=np.stack([-(s==2).astype(float),1.*(s!=1),-(s==0).astype(float)],axis=1)
            rhs=np.hstack((testI,testS))/eta
            v=rhs.copy()
            for k in range(130):
                residual=rhs-v-K@(np.tile(p,(1,2))*v)
                v+=.45*residual
                if np.max(abs(residual))<1.e-12:break
            if k>=129: raise ArithmeticError('dressing iteration')
            self.records[stage].append((c,sign*(eta*v).reshape(-1,2,3)))
    def covariance(self):
        # Sum of the psi/2 terms of the cut functions vanishes identically.
        ans=[]
        for data in self.records:
            c=np.concatenate([r[0] for r in data],axis=1)
            a=np.concatenate([r[1] for r in data],axis=2)
            m1=np.einsum('n,nai,ni->a',self.g,a,c-.5)
            b=.25-.5*abs(c[:,:,None]-c[:,None,:])
            m2=np.einsum('n,nai,nij,nbj->ab',self.g,a,b,a)
            ans.append(m2-np.outer(m1,m1)/M)
        return np.array(ans)

if __name__=='__main__':
    edges=np.arange(-4.,4.0001,.125)
    results=[];cov=[]
    for nr,nt in [(4,16),(6,24),(8,36),(10,48)]:
        c=Contrast()
        f=predict(edges,nr,nt,split=True,callback=c)
        results.append(f)
        cov.append(c.covariance())
        print('max |delta| per width and component over all predicted cells, per cut and covariance')
        if len(results)>1:
            d=results[-1]-results[-2]
            print(np.max(abs(np.diff(d,axis=2)/.125),axis=(0,1,2)),np.max(abs(d)),np.max(abs(cov[-1]-cov[-2])))
        print('limiting sqrt(L) * standard deviation for I and S',np.diagonal(cov[-1],axis1=1,axis2=2)**.5,flush=True)
        np.savez(OUT/'predictions.npz',edges=edges,cdf=results,clt_cov=cov)
