"""Small rational fans. Check independence-free truncation, patch geometry,
HS loss under perturbation and integrated saturation on the bottom mode."""
import os
for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[v]='1'
from trap_pilot import axial,np,eigh
def op(M):return np.linalg.norm(M,2)
rng=np.random.default_rng(217483)
def directions(n):
    a=np.arange(n)*np.pi/n
    r=np.rint(1000*n*np.tan((a-np.pi/2)/2)).astype(np.int64)
    s=1000*n
    z=2*np.column_stack([-2*r*s,s*s-r*r])/(s*s+r*r)[:,None]
    den=s*s+r*r
    assert np.max(abs(np.linalg.norm(z,axis=-1)-2))<4.e-16*2
    assert np.max(abs(z-2*np.column_stack([np.cos(a),np.sin(a)])))<.01/n
    assert np.max(abs(z*den[:,None]-np.round(z*den[:,None])))<1.e-4
    full=np.vstack([z,-z])
    return z,full
def patches(n,s):
    z,Q=directions(n)
    u=Q[:,None,:]*.5
    a,b=rng.uniform(-1,1,(2,2*n,45,1))
    v=u[:,:,[1,0]]*np.array([1.,-1.])
    p=u*(1+a*s/10)+v*b*np.sqrt(s)/10
    err=np.max(abs((p*p).sum(-1)-1))
    out=p-Q[:,None,:]
    err=max(err,np.max(abs((out*out).sum(-1)-1)))
    y=np.inf
    for k in range(2*n):
        values=np.abs(((p-Q[k])**2).sum(-1)-1)
        values[k]=10.
        y=min(y,np.min(values))
    assert err<.25*s and y>2*s
    print('N',n,'shell deviation/s %.4g nearest other/s %.5g'%(err/s,y/s))
def trap(delta):
    Y=np.log(2/delta)
    k=np.sqrt(delta)/(20*Y)
    A=8*Y
    # dimensionless operator gets reweighted to remove the small scale
    z,K,B=axial(120,.314,A,k)
    E,P=eigh((K+B)/delta)
    g=P[:,0]
    w=abs(z)>1.1*np.sqrt(delta)
    out=np.linalg.norm(g[w])
    test=g.copy();test[w]=0
    res=np.linalg.norm((K+B)@test/delta)
    print('delta',delta,'lowest/delta %.4g tail %.3g residual/delta %.3g'%(E[0],out,res))
    assert abs(E[0])<1.e-11 and res<1.e-10
    # analytic positive solution and cut-off
    a=np.linspace(-np.pi,np.pi,20001)
    chi=np.clip(2-3*np.abs(a)/np.pi,0,1)
    v=np.exp(A*(np.cos(a)-1))
    ratio=k**2*np.sum(v**2*((chi>0)&(chi<1)))*(3/np.pi)**2/np.sum((chi*v)**2)
    assert ratio<10*k*k*np.exp(-.5*A)
def area(s):
    # integrate areas of overlapping planar annuli for tangential and generic transfers
    q=np.r_[.25,.45,1.2,1.91,2-s,2,2+s,2+2*s]
    x=q[:,None]*.5+(s/q)[:,None]*np.linspace(-1,1,20001)
    bot=np.maximum(0,1-s-np.minimum(x*x,(x-q[:,None])**2))
    top=np.maximum(0,1+s-np.maximum(x*x,(x-q[:,None])**2))
    F=2*np.maximum(0,np.sqrt(top)-np.sqrt(bot))
    w=np.trapezoid(F,x,axis=1)
    print('s',s,'overlap/s^1.5 %.6g'%(w.max()/s**1.5))
    assert w.max()<=100*s**1.5
def signs():
    # Stress clipped Fourier energy with an earlier truncation than in proof
    x=np.arange(8192)*2*np.pi/8192
    for n in (8,65,210):
        m=np.arange(1,n+1)
        r=rng.choice([-1.,1.],(48,n))@np.cos(m[:,None]*x)/np.sqrt(n)
        d=r-np.clip(r,-2.,2.)
        cost=np.mean(d*d)
        assert cost<4*np.exp(-2.)
        xhat=np.fft.fft(d,axis=1)
        hi=xhat*(abs(np.fft.fftfreq(len(x))*len(x))>=3)
        assert np.linalg.norm(hi)<=np.linalg.norm(xhat)
        print('clipping N',n,'average cost %.5g high share %.5g'%(cost,np.linalg.norm(hi)/np.linalg.norm(xhat)))
def count():
    n=80
    A=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    U,s,V=np.linalg.svd(A)
    A=U@V
    perturb=(rng.normal(size=(n,11))+1j*rng.normal(size=(n,11)))@(rng.normal(size=(11,n))+1j*rng.normal(size=(11,n)))
    perturb/=op(perturb)
    p=np.sqrt(.5+rng.random((n,1)))
    q=np.sqrt(.5+rng.random((1,n)))
    L=np.linalg.svd((A+perturb)/p/q,compute_uv=False)
    assert sum(L>=.25)>=n-4*np.linalg.norm(perturb)**2
    print('rank lower bound %.3f measured at 1/4 %d'%(n-4*np.linalg.norm(perturb)**2,sum(L>=.25)))
    # asymptotic constants using logarithms
    c=1.e-6
    for Y in [101,1.e3,1.e5,1.e8]:
        a=np.log(2)-Y
        for bb in [0,a/8]:
            m=a+bb
            ln=-2*m/3
            g=np.log(c/64)+m-ln/2
            assert 2*a+np.log(1000)<g
            k=a/2-np.log(20*Y)
            rank=k+ln+1.5*g-np.log(100)
            hs=k+ln+2*g-.5*(2*a+np.log(1000))-np.log(100)
            assert rank>11*a/6+4*bb/3-np.log(Y)-25*np.log(10.)
            assert hs>1.5*a+2*bb-np.log(Y)-30*np.log(10.)
    print('asymptotic constants PASS')
if __name__=='__main__':
    for n in [4,11,37,120]:
        for s in [.02/n**2,1.e-7/n**2]:patches(n,s)
    for d in [.1,.01,.001,.00001]:trap(d)
    for s in [.01,.0001,.000001]:area(s)
    signs()
    count()
    print('PASS')
