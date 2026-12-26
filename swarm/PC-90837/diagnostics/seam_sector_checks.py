"""Numerical checks of the half-turn sector splitting, interlacing and heat inequalities."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from math import comb
from scipy.linalg import expm

def build(b,n,p):
 w=(b+1)**np.arange(n-1,-1,-1)
 m=np.arange((b+1)**n)
 r=(m[:,None]//w)%(b+1)
 ok=r.sum(axis=1)%2==p
 r=r[ok];m=m[ok]
 rows=[np.arange(len(r))];cols=[rows[0]]
 z=b/2-r
 vals=[(z[:,1:]*z[:,:-1]).sum(axis=1)-z[:,0]*z[:,-1]]
 for i in range(n):
    j=(i+1)%n
    t=1 if j else -1
    ok=np.where((r[:,i]>0)&(r[:,j]<b if t==1 else r[:,j]>0))[0]
    a=r[ok,i].astype(float);c=r[ok,j].astype(float)
    if t==-1:c=b-c
    x=-.5*np.sqrt(a*(b-a+1)*(c+1)*(b-c))
    to=np.searchsorted(m,m[ok]-w[i]+t*w[j])
    rows+=[ok,to];cols+=[to,ok]; vals+=[x,x]
 H=coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(len(r),len(r))).tocsr()
 E,ps=eigsh(H,k=2,which='SA',v0=np.random.default_rng(492).normal(size=len(r)),tol=1.e-14)
 u=ps[:,0]*np.sign(ps[0,0]);assert u.min()>=-1.e-12
 mult=np.sqrt([comb(b,d) for d in range(b+1)])
 h=u*(-1.)**((r.sum(1)-p)//2+r[:,::2].sum(1))*np.prod(mult[r],axis=1)
 def eval1(ang,derivative=False):
    x=((-1.)**np.arange(n))*ang/2
    neel=np.where(np.arange(n)%2==0,r,b-r)
    c=np.cos(x);s=-np.sin(x)
    def f(a):
        return c**(b-a)*s**a
    W=f(neel)
    if not derivative:return h@np.prod(W,axis=1)
    D=np.where(neel>0,-neel*f(np.maximum(neel-1,0)),0)+np.where(neel<b,(b-neel)*f(np.minimum(neel+1,b)),0)
    out=[]
    for j in range(n):
        x1=W.copy();x1[:,j]=D[:,j]
        out.append(h@np.prod(x1,axis=1))
    return h@np.prod(W,axis=1),np.array(out)
 # Check annihilation by total Y after the diagonal phase change
 W=np.zeros((b+1)**n)
 for a in range(n):
    for sg in (-1,1):
        I=(r[:,a]>0) if sg<0 else (r[:,a]<b)
        z=r[I,a] if sg<0 else b-r[I,a]
        W[m[I]+sg*w[a]]+=((-1.)**(1+a))*.5*np.sqrt(z*(b+1-z))*u[I]
 assert np.linalg.norm(W)<2.e-8
 if b%2==0:
    J=np.roll(r,1,axis=1);J[:,0]=b-J[:,0]
    assert abs(u-u[np.searchsorted(m,J@w)]).max()<1.e-8
 return E,eval1,H,m,W.size

def testminors(b,n,data):
 if data[0][4]>800:return
 w=(b+1)**np.arange(n-1,-1,-1)
 allwords=np.arange((b+1)**n)
 r=(allwords[:,None]//w)%(b+1)
 den=np.sqrt([comb(b,i) for i in range(b+1)])[r].prod(axis=1)
 for t in (.04,.5,2.):
    D=np.zeros((len(r),len(r)))
    for E,g,H,m,_ in data:
        D[np.ix_(m,m)]=expm(-t*(H.toarray()-min(d[0][0] for d in data)*np.eye(len(m))))
    D/=den[:,None]*den[None,:]
    sl=[1.,1.]
    for a in range(n):
        for c in range(a,n):
            I=allwords[(r[:,a]<(b-int(a==c)))&(r[:,c]<b)]
            if not len(I): continue
            J=I+w[a];K=I+w[c];L=J+w[c]
            x=np.sqrt(D[J,J]*D[K,K]);y=np.sqrt(D[I,I]*D[L,L])
            major=D[J,K]+D[I,L]
            sl[0]=min(sl[0],np.min(major-abs(x-y)))
            sl[1]=min(sl[1],np.min(4*x*y-np.maximum(x*x-D[J,K]**2,y*y-D[I,L]**2)))
    assert min(sl)>-1.e-10
    print('thermal t, min slacks',t,*sl)

def trial(b,n):
 data=[build(b,n,p) for p in (0,1)]
 for p,(E,g,H,m,_) in enumerate(data):
    f,d=g(np.pi*np.arange(n)/n,True)
    print('b,n,p,E',b,n,p,np.round(E,8),'screw',round(f,7),'grad',round(d[0],8),'spread',np.ptp(d))
    assert np.ptp(d)<1.e-10
    if b%2==0:
        if p==(b//2)%2:assert abs(f)>1.e-6 and abs(d[0])<1.e-9
        else:assert abs(f)<1.e-9 and abs(d[0])>1.e-6
 V=np.array([q[0] for q in data])
 print('diff',V[1,0]-V[0,0])
 assert np.max(V[:,0])<=np.min(V[:,1])+1.e-10
 if b%2:assert abs(V[0,0]-V[1,0])<1.e-10
 if ((1+b)**n < 5000):
    # The derivative convention uses twice the site's angular derivative.
    for q in [np.pi/n,3*np.pi/n]:
        slopes=[]
        for t in np.arange(-90,91)/31:
            (f,df),(g,dg)=[h[1](q*np.arange(n)+t*(-1.)**np.arange(n),True) for h in data]
            sl=f*dg-g*df
            assert np.ptp(sl)<1.e-9
            slopes.append(sl[0])
        assert min(slopes)*max(slopes)>-1.e-16
        print('determinant range',q,min(slopes),max(slopes))
 testminors(b,n,data)
if __name__=='__main__':
 for b,n in [(1,4),(1,6),(2,4),(2,6),(2,8),(2,10),(3,6),(4,4),(4,6),(5,4),(6,4),(8,4)]:
    trial(b,n)
