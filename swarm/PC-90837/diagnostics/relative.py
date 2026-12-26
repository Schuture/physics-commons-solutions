"""Check the two-sided path comparison and the turned one-bit insertion."""
from itertools import product
from functools import reduce
from math import comb, factorial
import numpy as np
from scipy.linalg import eigh
from checkerboard_checks import pack,weights,shift,sym,spatial,tensorpow
from uv_checks import heisenberg

v=np.array([0,1,1,0])
D=np.outer(v,v)
I=np.eye(4)
flip=np.array([[0.,0.],[1.,0.]])

def poly(b):
 S=b/2; r=np.arange(b+1)
 z=S-r
 U=np.diag(np.sqrt(r[1:]*(b+1-r[1:])),-1)
 P=S*S*np.eye((b+1)**2)-np.diag(np.kron(z,z))+(np.kron(U,U.T)+np.kron(U.T,U))/2
 C=max(2,b**4)
 coeff=[]
 # brute force b-pair polynomial
 def gp(L):
    perm=np.arange(2*b).reshape(b,2).T.reshape(-1)
    idx=(np.arange(2**(2*b))[:,None]>>np.arange(2*b-1,-1,-1))%2
    p=idx@(2**(2*b-1-perm))
    x=reduce(np.kron,L)[np.ix_(p,p)]
    R=tensorpow(sym(b),2)
    return R.T@x@R
 for h in range(1,b+1):
    a=comb(b,h)*(b/2)**h*gp([D]*h+[I]*(b-h))
    y=np.linalg.matrix_power(P,h)
    assert a.min()>-1.e-9 and np.min(y*C**(h-1)-a)>-1.e-8
    if h==1:
        assert abs(a-y).max()<1.e-10
    coeff.append(np.max(a/np.maximum(y,1.e-10)))
 print("b, maxima of coefficient over power",b,np.round(coeff,6))
 return gp,P,U

def insert(b,J,n,tau):
 gp,P,U=poly(b)
 c=b*tau/2
 A=pack(I+c*D,b);R=np.sqrt(c)*I+(.5*(np.sqrt(c+2)-np.sqrt(c)))*D
 M=R@np.kron(flip,np.eye(2))@R
 def turn(x):return x.reshape(2,2,2,2)[:,::-1,::-1,:].transpose(0,2,1,3).reshape(4,4)
 assert np.max(abs(turn(R@R)-I-c*D))<1.e-10
 a=gp([turn(M)]+[I+c*D]*(b-1))
 a1=gp([turn(M.T)]+[I+c*D]*(b-1))
 ub=(np.kron(U,np.eye(b+1))+np.kron(np.eye(b+1),U))
 def bound(x,u):
    s=np.linalg.matrix_power(np.eye(len(P))+P,b)@u
    assert x.min()>-1.e-10 and x[s==0].max()<1.e-10
    return np.max(x/np.maximum(s,1.e-8))
 print(" gate bounds",bound(a,ub),bound(a1,ub.T))
 for u in (U,U.T):
    x=np.kron(u,np.eye(b+1));y=np.kron(np.eye(b+1),u)
    assert (2*(P@y+y@P)-x).min()>=-1.e-10
 if not J:return
 K,z=spatial(b,J,tau)
 N=n//2;L=N//2
 T=np.kron(flip,np.eye(2**(2*b*J-1)))
 assert np.max(abs(T*(z[:,None]-z[None,:]-1)))<1.e-10
 F=np.linalg.matrix_power(K,L);G=np.linalg.matrix_power(K,N-L)
 s=np.trace(T@F@T.T@G)
 E=np.linalg.eigvalsh(K)
 d,u=eigh(K[np.ix_(z==0,z==0)]);g,p=eigh(K[np.ix_(z==1,z==1)])
 e=np.zeros(len(z));e[z==0]=abs(u[:,-1]);a2=np.zeros(len(z));a2[z==1]=abs(p[:,-1])
 best=max(a2@np.kron(np.eye(2**k),np.kron(flip,np.eye(2**(2*J*b-1-k))))@e for k in range(2*b*J))
 assert best>=1./(2*J*b)-1.e-10
 w=a2@T@e
 assert s>=w*w*d[-1]**L*g[-1]**(N-L)-1.e-10
 R=shift(b+1,n);X=tensorpow(A,N);Y=X[np.ix_(R,R)]
 B=reduce(np.kron,[a]+[A]*(L-1)+[a1]+[A]*(N-1-L))
 t=np.trace(B@Y@np.linalg.matrix_power(X@Y,J-1))*np.exp(-n*tau*J*b*b/4)
 print(" J,n, spectral, turned, best",J,n,s,t,best)
 assert abs(s-t)<1.e-8*max(s,1.)

def count():
 for J in (2,3,10,101,1000):
    for h in (1,2,4,6,15,50):
      C=7
      agg=sum(comb(J,k)*comb(h-1,k-1)*C**(h-k)*factorial(h) for k in range(1,min(h,J)+1))
      assert agg<=J*(J+C*h)**(h-1)
      if h<=J:assert agg>=(J-h)**h
 print("ties and slot counts passed")

def check(b,n,T):
 H=heisenberg(b/2,n).toarray().real
 r=np.arange(len(H))[:,None]//(b+1)**np.arange(n-1,-1,-1)%(b+1)
 def word(p):
     a=r@np.arange(n)
     z=H*np.exp(1j*p*((a[:,None]-a[None,:]+n//2)%n-n//2)/n)
     return np.exp(-T*np.linalg.eigvalsh(z)).sum()
 s=np.arange(17)*2*np.pi/17
 z=np.array([word(p) for p in s])
 c1=np.mean(np.cos(s)*z)
 for J in [4,20,100,500]:
    y=np.array([np.trace(np.linalg.matrix_power(weights(b,n,T/J,t),J)) for t in s])
    print("b,n,T,J, Fourier and total ratios",b,n,T,J,np.mean(y.real*np.cos(s))/c1,y[0].real/z[0])
if __name__=="__main__":
 count()
 for b,J,n in [(1,2,6),(1,3,4),(1,4,4),(2,1,4),(2,2,6),(3,1,4),(4,0,4)]:
    insert(b,J,n,.11)
 for b in (1,2):check(b,4,1.5)
