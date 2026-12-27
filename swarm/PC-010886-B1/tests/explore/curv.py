import numpy as np,sys
from scipy.optimize import minimize
from itertools import combinations
def calc(x,a,b,mode=False):
 # 6 variables lower triangular directions
 x=np.array(x)
 X=np.zeros((4,3))
 X[1:][np.tril_indices(3)]=x
 X-=X.mean(axis=0)
 X/=np.linalg.norm(X)
 w=np.sum(X**2,axis=1)
 A=X[0]-X[1:]
 v=A/(A*A).sum(axis=1)[:,None]
 r=np.linalg.norm(X[:,None]-X[None,:],axis=-1)
 np.fill_diagonal(r,1)
 p=2-3*(a+b)
 t=r.prod(axis=1)**(a-b)/r.prod()**(a/2)
 # weighted terms
 weights=np.full((4,3),float(a))
 weights[0,:]=b
 weights[1:]+=np.eye(3)*(b-a)
 V=weights@v
 C=weights@(v*v).sum(axis=1)-(V*V).sum(axis=1)
 D=C+p*(2.25-(2+p)*w[0]-2*V@X[0])
 val=D@t/t.sum()
 if mode:
  return val,D,t,w,r
 return val+max(0,w[0]-.5000001)*1000
def opt(a,b):
 rng=np.random.default_rng(2001)
 bounds=[(.002,1),(-1,1),(0,1),(-1,1),(-1,1),(0,1)]
 best=(1e8,0)
 for _ in range(12):
  z=rng.uniform(-1,1,6)
  z[0::2]=abs(z[0::2])
  res=minimize(calc,z,args=(a,b),method="SLSQP",constraints=[{'type':'ineq','fun':lambda x:0.5-calc(x,a,b,True)[3][0]}],bounds=bounds,options={'ftol':1e-10,'maxiter':200})
  if res.fun<best[0] and np.isfinite(res.fun):
    best=(res.fun,res.x)
 ans=calc(best[1],a,b,True)
 print(a,b,round(best[0],5),'w %.5f'%ans[3][0],np.round(ans[4][np.triu_indices(4,1)],4),flush=True)
if __name__=='__main__':
 for a in [.4,.42,.44,.45,.46,.47,.48,.49,.5]:
  for b in [0,.04,.08,.12,.15,2/3-a]:
    opt(a,b)
