import numpy as np
from scipy.special import digamma
from scipy.optimize import minimize_scalar as ms
def coeff(a,L,x,N):
    j=np.arange(1,N+1)[:,None]
    k=np.arange(1,20000)[None,:]
    inv=lambda t:2*L/(t*t-L*L)
    return inv(0)*0+inv(x)*-1-np.sum((j/(j+k))**a*inv(x-k)+np.where(k<j,(j/np.maximum(1,j-k))**a*inv(x+k),0.),axis=1)
if __name__=="__main__":
 for r in [.76,.78,.8,.82,.84,.88,.90,.93]:
    L=r/2
    j=np.arange(1,41)[:,None]
    k=np.arange(1,4000)[None,:]
    x=np.linspace(-L+.001,.001,202)
    inv=lambda t:2*L/(t*t-L*L)
    ans=-inv(x)[None,:]-(j/(j+k))@inv(x[:,None]-k).T-(np.where(k<j,(j/np.maximum(1,j-k)),0.))@inv(x[:,None]+k).T
    print(r,np.round(ans.min(axis=1)[:12],4),np.round(ans.min(axis=1)[-1],5))
