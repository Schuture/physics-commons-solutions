"""Reflection packing, the two strips and the spectral estimate in XLVI."""
import numpy as np
from math import log
from scipy.linalg import eigh
from functools import reduce
from uv_checks import heisenberg
from scipy.integrate import quad_vec

def pack(n,k):
 l=n//(2*k)
 sites={(l-1)//2:1}
 while len(sites)<2*k:
    u=l*len(sites)
    assert u<=n//2 and max(sites)<u
    sites.update({2*u-1-i:-sg for i,sg in sites.items()})
    assert min(np.diff(sorted(sites)+[min(sites)+n]))>=max(1,l-1)
    yield sites.copy()
def run(b,n,k,filter_test=False):
 r=.3
 E,V=eigh(heisenberg(b/2,n).toarray().real)
 E-=E[0]
 y=V[:,0]
 x=np.arange(1,b+1)
 M=np.diag(np.sqrt(x*(b+1-x)),1)/(b+1)
 def product(choices):
    return reduce(np.kron,[M if choices.get(i,0)==1 else M.T if choices.get(i,0)==-1 else np.eye(b+1) for i in range(n)])
 def autocorr(X):
    return ((V.T@X@y)**2)@np.exp(-r*E)
 v=autocorr(product({0:1}))
 assert v>=np.exp(-r*E[1])/((b+1)*n)**2
 out=[v]
 for marks in pack(n,k):
    C=autocorr(product(marks))
    assert C>=v**2-1.e-12
    out.append(C)
    v=C
 print("b,n,k",b,n,k,"reflection lower tests",np.round(out,8))
 A=product({i:a for i,a in marks.items() if a>0})
 D=product({i:a for i,a in marks.items() if a<0})
 w=V.T@(A@D@y)
 c=np.exp(-r*E/2)
 assert abs(np.linalg.norm(c*w)**2-v)<1.e-10
 if not filter_test:return
 labels=np.arange((b+1)**n)[:,None]//(b+1)**np.arange(n)%(b+1)
 i=np.where(labels.sum(1)==b*n//2-k)[0]
 gap=np.linalg.eigvalsh(heisenberg(b/2,n).toarray().real[np.ix_(i,i)]).min()-np.dot(y,heisenberg(b/2,n)@y).real
 A=V.T@A@V;D=V.T@D@V
 # evaluate terms after deleting zero selection-rule entries
 vA=A[:,0].copy();vD=D[:,0].copy()
 vA[E<gap-1.e-7]=0.;vD[E<gap-1.e-7]=0.
 def F(z):
    return c*np.exp(1j*z*E/2)*(A@(np.exp(-1j*z*E)*vD))
 def G(z):
    return c*np.exp(-1j*z*E/2)*(D@(np.exp(1j*z*E)*vA))
 h=lambda z:np.exp(1-np.cosh(z/r))
 assert np.linalg.norm(F(0)-c*w)<2.e-10
 assert np.linalg.norm(G(0)-c*w)<2.e-10
 bound=np.exp(-r*gap)
 for x in np.arange(11)/5.:
    assert np.linalg.norm(F(x-1j*r))<=bound+1.e-10
    assert np.linalg.norm(G(x+1j*r))<=bound+1.e-10
    assert np.linalg.norm(F(x)-G(x))<= 2*k*k*6*(b+1)**2*x*np.exp(-n/(4*k)+6*(b+1)**2*x)+1.e-10
 def fun(x):
    a=x-1j*r;d=x+1j*r
    return h(x)*(F(x)-G(x))/x-h(a)*F(a)/a+h(d)*G(d)/d
 I=quad_vec(lambda x:fun(x)+fun(-x),0,8*r,epsabs=1.e-11,epsrel=1.e-11)[0]
 print(" gap, strip bound, residual",gap,bound,np.linalg.norm(I/(-2j*np.pi)-c*w))
 assert np.linalg.norm(I/(-2j*np.pi)-c*w)<1.e-9
def scalars():
 for b in [1,2,5,100,999]:
    for k in [1,2,4,8,1024]:
        n=4
        while n<1024*k*k*log((b+1)*n):n*=2
        D=n/(4*k);B=(b+1)**2;T=D/(20*B);r=T/(k+2*log(n))
        assert 2*k*log((b+1)*n)+2*k*r<D/4
        assert log(10*k*k*(1+D))-.7*D<-.5*D
        assert D>10
        for sets in pack(n,k):pass
 print("scalar and spacing tests passed")
if __name__=="__main__":
 for b,n,k in [(1,4,1),(1,6,2),(1,8,2),(2,4,2),(2,6,2),(1,10,4)]:
    run(b,n,k,(b+1)**n<=100)
 scalars()
