"""Predict two cell charges at T from the sampled launch alone.
The forecast function reads a trace and the two physical scales. It has
no target, labels, learned coefficients or data from the second plane.
"""
import os
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[v]='1'
from pathlib import Path
import ctypes as ct
import numpy as np
import argparse,time,json
from scipy.optimize import isotonic_regression
from field import di,dd,cvec,rvec,loga
HERE=Path(__file__).resolve().parent
OUT=HERE.parent/'results'
lib=ct.CDLL(str(HERE/'libscan.so'))
lib.scan.argtypes=[di,cvec,dd,di,cvec,di,rvec]
lib.scan.restype=None

def data(q,dx,probes,stride,verify=False):
    q=np.ascontiguousarray(q,dtype='D')
    z=np.ascontiguousarray(probes,dtype='D').ravel()
    assert stride>0 and stride%2==0 and (len(q)-1)%stride==0
    n=(len(q)-1)//stride
    out=np.empty((n,len(z)))
    # Limit the size of the vector state for cache locality.
    for a in range(0,len(z),512):
        u=z[a:a+512];vals=np.empty((n,len(u)))
        lib.scan(len(q),q,dx,len(u),u,stride,vals)
        out[:,a:a+len(u)]=vals
    assert np.isfinite(out).all()
    if verify:
        for i in (1,n//2,n):
            idx=np.arange(0,len(z),max(1,len(z)//100))
            direct=loga(q[:i*stride+1],dx,z[idx])
            assert np.max(abs(out[i-1,idx]+direct.real))<1e-6
    return out.reshape((n,)+probes.shape)

def hats(q,dx,L,ds,sub,order,verify=False):
    # Rectangular tent grid. Sub specifies intervals per unit spectral length.
    r=round(.8125*sub);s=round(.3125*sub)
    X=np.arange(-r-1,r+2)/sub
    Y=1+np.arange(-s-1,s+2)/sub
    Z=X[:,None]+1j*Y[None,:]
    t,v=np.polynomial.legendre.leggauss(order)
    t=(1+t)/2;v=v/2
    x=(Z[:-1,:,None]+t/sub).ravel()
    y=(Z[:,:-1,None]+1j*t/sub).ravel()
    stride=round(ds*L/dx)
    H=data(q,dx,np.hstack((x,y)),stride,verify)/L
    A=H[:,:len(x)].reshape(len(H),len(X)-1,len(Y),order)
    B=H[:,len(x):].reshape(len(H),len(X),len(Y)-1,order)
    horizontal=A[:,1:]@(v*(1-t))+A[:,:-1]@(v*t)
    vertical=B[:,:,1:]@(v*(1-t))+B[:,:,:-1]@(v*t)
    m=-(np.diff(vertical,n=2,axis=1)+np.diff(horizontal,n=2,axis=2))/(2*np.pi)
    assert abs(dx*(len(q)-1)-6*L)<1e-9 and abs(dx*stride-ds*L)<1e-9
    u=np.linspace(-3,3,len(H)+1)
    return u,Z[1:-1,1:-1].ravel(),np.vstack((np.zeros((1,m.shape[1]*m.shape[2])),m.reshape(len(m),-1)))

def monotone(x):
    return np.column_stack([isotonic_regression(v).x for v in x.T])

def conservative(y):
    # A cumulative must be nondecreasing. Pin its two observed end values.
    total=np.maximum(y[-1],0)
    w=monotone(y)
    w=np.clip(w,0,total)
    w[0]=0;w[-1]=total
    return w

def potential(z,sub):
    d=abs(z[:,None]-z)
    np.fill_diagonal(d,.5/sub)
    return np.log(abs(z[:,None]-z.conj())/d)

def solve(G,eta,h,m,rhs):
    """Cyclic minimization. h and m are tabulated monotone graphs,
    one per column. rhs has one row per observation edge."""
    n=len(G)
    a=np.diag(G)
    s=eta*h+a*m
    base=eta*rhs
    ans=np.zeros_like(base)
    residual=np.zeros_like(base)
    for it in range(300):
        before=ans.copy()
        # Each update minimizes the scalar section of a convex function.
        for j in range(n):
            v=base[:,j]-ans@G[j]+a[j]*ans[:,j]
            ans[:,j]=np.interp(v,s[:,j],m[:,j])
            residual[:,j]=-base[:,j]+v-a[j]*ans[:,j]
        if np.max(abs(ans-before))<2e-13:
            residual+=ans@G
            return ans,np.linalg.norm(residual,axis=1),it+1
    raise ArithmeticError("coordinate solve did not converge")

def forecast(q,dx,L,T=.5,ds=.0625,sub=16,order=6,gap=.05,verify=False):
    x,z,y=hats(q,dx,L,ds,sub,order,verify)
    m=conservative(y)
    G=potential(z,sub)
    eta=z.imag
    h=x[:,None]-m@G/eta
    b=gap*x[:,None]
    w=monotone(h-b)+b
    # Observables are fixed before acquisition, independent of the target.
    Z=np.array([-.5+1j,1j,.5+1j])
    r=abs(z[:,None]-Z[None,:])
    weights=np.clip(np.log(.29/np.maximum(.20,r))/np.log(.29/.20),0,1)
    A=np.column_stack([weights,4*eta])
    X=np.arange(-1,2)[:,None]
    free=launch=None
    rhs=X+4*T*z.real[None,:]
    launch=np.stack([m[np.argmin(abs(x-u))] for u in (-1,0,1)])
    free=np.column_stack([np.interp(t,x,a) for t,a in zip(rhs.T,m.T)])
    pred,res,it=solve(G,eta,w,m,rhs)
    v=np.diff(np.stack([launch,free,pred])@A,axis=1)
    e=np.linalg.eigvalsh(G)[0]
    assert e>0
    checks=[np.max(abs(m-y)),np.max(abs(h-w)),np.mean(abs(h-w)),
            np.trapezoid(abs(q)**2)*dx/L,y[-1]@(4*eta),m[-1]@(4*eta),
            float(e),np.max(res)/e,it]
    return dict(val=v,checks=checks,U=x,z=z,mass=y)

def single(input_file,output_file):
    with np.load(input_file) as f:
        q,dx,L=f['q'],float(f['dx']),float(f['L'])
    rows=[forecast(w,dx,L,verify=True) for w in q]
    out={k:np.stack([a[k] for a in rows]) for k in rows[0]}
    v=out['val']
    d=v[0]-v[1]
    out['contrasts']=np.column_stack((d[:,0,3]-d[:,1,3],d[:,0,2]-d[:,1,0]))
    print('launch, free, kinetic',out['contrasts'])
    print('checks',out['checks'])
    np.savez_compressed(output_file,**out)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('input');ap.add_argument('output')
    a=ap.parse_args()
    single(a.input,a.output)

