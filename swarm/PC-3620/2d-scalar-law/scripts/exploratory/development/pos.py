"""Exploratory calculation only, see README.md."""
from model import *
def zz(y):
    return np.where(y<1.55,.50*y+.1,np.where(y<3.1,.91,np.where(y<6.6,1.41,1.05)))
def sch(m,z):
    i=np.arange(m+1)
    t=i[:,None]+i[None,:]
    A=.191/np.maximum(2*t-1,1)
    A[0,0]=0
    t=2*(i+m)+1
    v=.191*np.sqrt(1/t**2+.5/t)
    return np.block([[A,v[:,None]],[v[None,:],np.array([[.3]])]])
def cost(m,Z,rest=1.05):
    A=sch(m,None)
    v=A[1:,0]
    H=np.diag(np.r_[Z,rest])-A[1:,1:]
    return v@np.linalg.solve(H,v)
def local(u,k=.259,S=.054,c0=.3,c1=.79):
    y=u+k-.25
    v=k-.25
    D=v+np.sqrt(.19095**2+u**2)-S
    D=np.where(u<-c0,np.inf,np.where(u>c0,y-.101,D))
    D=np.where(y>c1,y-zz(y),D)
    return 1/D
def testmod(n):
    H=grid(.5,n)
    for eps in [.007,.012,.016,.020]:
      for S in [.053,.054,.055,.056,.06]:
        f=lambda u:local(u,S=S)
        z=eval2(H,eps,f,np.arange(0,1.001,.05),it=45)
        print(n,eps,S,z.max(),np.round(z[:12],4),flush=True)
if __name__=='__main__':
    for m in [1,2,3,4,6,10,16,20]:
        Z=zz(2*np.arange(1,m+1))
        if m==4:Z[3]=1.05
        print(m,Z[:6],[(z,cost(m,np.r_[z,Z[1:]],min(1.05,zz(2*m+1.7)))) for z in [.55,.66,.84,.90,.91,.98]])
    for n in [1023,8191]:
        testmod(n)
