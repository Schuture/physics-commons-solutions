"""Exploratory local shift overlaps. No proof uses these floating point optima."""
import numpy as np,itertools,math
from scipy.optimize import differential_evolution
def ck(a):
 x,y,z,d=a
 cx,cy,cz=np.cos([x,y,z]); sx,sy,sz=np.sin([x,y,z]); e=np.exp(1j*d)
 return np.array([[cx*cy,sx*cy,sy/e],[-sx*cz-cx*sz*sy*e,cx*cz-sx*sz*sy*e,sz*cy],[sx*sz-cx*cz*sy*e,-cx*sz-sx*cz*sy*e,cz*cy]])
def amplitudes(a):
 u=ck(a); return np.abs(np.prod(u[rr[:,None,:],perm[None,:,:]],axis=2).sum(axis=1)/norm)
def B(a,K=1):
 x=amplitudes(a)
 out=np.zeros((3,3))
 for i,j in itertools.combinations(range(3),2):
  dx=states[:,None,:]-states[None,:,:]
  if K==1:g=(dx[:,:,i]==1)&(dx[:,:,j]==-1)
  elif K==2:g=(dx[:,:,i]>0)&(dx[:,:,j]<0)
  elif K==3:g=(dx[:,:,i]>=1)&(dx[:,:,i]==-dx[:,:,j])
  out[i,j]=out[j,i]=x@(g@x)
 return out
def go(n):
 global states,rr,perm,norm
 states=np.array([x for x in itertools.product(range(n+1),repeat=3) if sum(x)==n])
 rr=np.array([[i for i,c in enumerate(x) for _ in range(c)] for x in states])
 perm=np.array(list(itertools.permutations(range(n))))
 norm=np.array([np.sqrt(math.prod(math.factorial(q) for q in x)) for x in states])
 for k in range(1,4):
  op=differential_evolution(lambda a:-np.linalg.eigvalsh(B(a,k))[-1],[(0,np.pi/2)]*3+[(0,np.pi)],seed=42,tol=1e-7,maxiter=400)
  print(n,k,round(-op.fun,6))
if __name__=='__main__':
 for n in (2,3): go(n)
