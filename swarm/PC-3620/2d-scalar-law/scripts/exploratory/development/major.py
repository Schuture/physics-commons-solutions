import numpy as np
import sys
import scipy.sparse as sp
from scipy.optimize import brentq,minimize_scalar
from math import pi
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from step_chain import edges
def m(d,A,u,t):
    tau=t/(1+t)
    return np.maximum(0,(d+(1+1/t)*A*A/u-u*(1-tau/4))/(d*d-d*u+A*A/t+tau*u*u/4))
def mat(x,A,k,L=25,h=.01,K=22,typ=0):
    d=np.arange(-L,L+h/2,h)
    i,j=np.triu_indices(2*K+1,1);i-=K;j-=K
    ok=((j-i)%2==1)
    if typ==0:
        ok &= ((i*j)!=0)
    if typ==1:
        ok &= ((i!=0)|(j!=1))
    i=i[ok];j=j[ok]
    centers=2*k+2*(x-i)*(x-j)
    keep=abs(centers)<2*L
    w=2*A/pi/(j-i)[keep]
    centers=centers[keep]
    mat=sp.csr_matrix((len(d),len(d)))
    diags,inv=np.unique(np.rint(centers/h).astype(int),return_inverse=True)
    vals=np.bincount(inv,weights=w)
    mat=sp.diags([v for v in vals],-diags,shape=(len(d),len(d)),format='csc')[:,::-1].tocsr()
    return d,mat
def testpar(par,A,k,x,sgn,L=25,h=.01,K=22,it=20,typ=0):
    d,M=mat(x,A,k,L,h,K,typ)
    if not typ:
        e=edges(A,x)
        u=k+x*x-e[0] if sgn>0 else e[1]-k-x*x
    else: u=2*A/pi+sgn*(k+x*x-x)
    if u<0:return 1.e3,0
    mv=m(sgn*d,A*(2/pi if typ==1 else 1.),u,par)
    v=np.sqrt(mv)
    f=v.copy()
    for _ in range(it):
        g=v*(M@(v*f))
        f=g/np.linalg.norm(g)+f/np.linalg.norm(f)
    g=v*(M@(v*f))
    return g@f/(f@f), d[f.argmax()]

if __name__=='__main__':
 for A,k in [(0.31,.228),(.28,.228),(.25,.22),(.34,.25),(.37,.26)]:
    print('A,k',A,k)
    for x in [0.,.05,.1,.15,.2,.25,.3,.35,.4,.45,.5]:
        out=[x]
        for typ in range(0 if x<.5 else 1,1 if x<.25 else 2):
            for sgn in [1,-1]:
                fun=lambda t:testpar(t,A,k,x,sgn,L=30,h=.025,it=50,typ=typ)[0]
                p=minimize_scalar(fun,bounds=(.01,4),method='bounded',options={'xatol':.03})
                out+=[float(round(p.fun,3)),float(round(p.x,2))]
        print(out,flush=True)
