"""Conditional variance, norm tail, heat smoothing and binary grating checks."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.linalg import eigh,norm
from scipy.special import j0,erf
from sphere_average import gram,unit,total
rng=np.random.default_rng(4060216)
def hilbert(G):
    d,c=eigh(abs(G)**2/len(G))
    assert d.min()>-1.e-12
    return np.sqrt(d.clip(0))[:,None]*c.T
def trial():
    n=26
    x=rng.normal(size=(n,3))*[2,5,3]
    G=gram(x); T=hilbert(G)
    m=32;h=1/np.sqrt(m);t=1/m
    # Each row is an independent nonuniform conditional distribution of directions.
    pts=unit(m*3).reshape(m,3,3)*2
    J=j0(h); slope=norm(T,2)*np.sqrt(n)
    C=np.pi*2*np.arange(80)/80
    order=rng.permutation(m); current=np.zeros(n)
    worst=np.zeros(5)
    refcosh=0.
    lam=.2
    for i in range(m):
        r=m-i
        q=pts[order[i:]].reshape(-1,3)
        phase=x@q.T
        phi=(np.cos(phase[:,None,:]+C[None,:,None]))
        Z=T@(J**r*np.sin(current))
        Z1=J**(r-1)*np.sin(current[:,None,None]+h*phi)
        D=T@Z1.reshape(n,-1)-Z[:,None]
        B=J**(r-1)*np.cos(current)
        D0=h*T@(B[:,None]*phi.reshape(n,-1))
        err=norm(D-D0,axis=0).max()
        bias=norm(np.mean(D,axis=1))
        assert bias<=1.e-12 and err<=slope*h*h
        assert norm(D,axis=0).max()<=2*slope*h
        qvar=np.mean(norm(T@(B[:,None]*np.exp(1j*phase)),axis=0)**2)
        all_q=pts.reshape(-1,3)
        allvar=np.mean(norm(T@(B[:,None]*np.exp(1j*x@all_q.T)),axis=0)**2)
        assert abs(np.mean(norm(D0,axis=0)**2)-h*h*qvar/2)<1.e-10
        var=np.mean(norm(D,axis=0)**2)
        envelope=min(4*slope**2/m,allvar/r+2*slope**2/m**2)
        assert var<=envelope+1.e-12
        direction=np.sinh(lam*norm(Z))*lam*Z/(norm(Z)+1.e-40)
        f=np.cosh(lam*norm(Z))
        fd=np.cosh(lam*norm(Z[:,None]+D,axis=0))
        linear=direction@D
        b=norm(D,axis=0)
        assert (fd-f-linear-.5*lam**2*b**2*np.exp(lam*b)*f).max()<1.e-12
        cond=np.mean(fd)/f
        assert cond<=np.exp(.5*lam**2*np.exp(2*lam*slope*h)*envelope)
        worst=np.maximum(worst,[bias,err/(slope*h*h),var/envelope,cond,qvar/allvar])
        current+=h*phi[:,rng.integers(0,len(C)),rng.integers(0,3)]
    print('smooth bias %.2g Taylor ratio %.5f variance ratio %.5f cosh growth %.6f conditional ratio %.5f'%tuple(worst))
    assert norm(T@np.sin(current))<=slope
    for scale in [1,3,120]:
        M=m*scale; r=np.arange(1,M+1)
        assert np.sum(np.minimum(1/r,1/(M*t)))<=2+np.log(1/t)
def gaussian():
    n=24; m=60
    x=rng.normal(size=(n,3))*[1.5,4,4]
    G=gram(x); T=hilbert(G)
    q=unit(m)*2
    phase=x@q.T
    V=np.column_stack([np.cos(phase),np.sin(phase)])/np.sqrt(m)
    assert np.max(abs(np.sum(V**2,axis=1)-1))<1.e-13
    for s in [1,.25,.125,.02,.003]:
        current=V@rng.normal(size=2*m)*np.sqrt(1-s)
        a=rng.normal(size=(2*m,4000))
        b=rng.normal(size=(2*m,4000))
        # conditional expectation of the next binary Gaussian heat step
        F=lambda a:T@erf(current[:,None]/np.sqrt(s)+(V@a)/np.sqrt(2))
        DF=lambda a,v:T@((2/np.sqrt(np.pi))*np.exp(-(current[:,None]/np.sqrt(s)+(V@a)/np.sqrt(2))**2)*(V@v)/np.sqrt(2))
        mu=T@erf(current/np.sqrt(2*s))
        err=norm(F(a).mean(axis=1)-mu)
        assert err<.035
        theta=rng.uniform(0,1.5)
        y=np.cos(theta)*a+np.sin(theta)*b; z=np.cos(theta)*b-np.sin(theta)*a
        d=DF(y,z)
        e=2.e-6
        rel=norm((F(y+e*z)-F(y-e*z))/(2*e)-d)/norm(d)
        assert rel<1.e-8
        f=F(a)
        r=[]
        for p in [1,2,4]:
            # Pointwise derivative bound by the weighted complex exponential sum.
            grad=[]; bound=[]
            for g in y.T[:45]:
                l=np.sqrt(2/np.pi)*np.exp(-(current/np.sqrt(s)+(V@g)/np.sqrt(2))**2)
                val=norm(T@(l[:,None]*V),'fro')**2
                vv=np.mean(norm(T@(l[:,None]*np.exp(1j*phase)),axis=0)**2)
                assert abs(val-vv)<1.e-12
                grad.append(val); bound.append(norm(T,2)**2*n)
            variance=max(grad)
            centered=np.mean(norm(f-mu[:,None],axis=0)**(2*p))**(1/p)
            r.append(centered/((np.pi/2)**2*2*p*variance))
            assert max(r)<1.1 and max(grad)<=max(bound)
        print('Gaussian s %.4g mean error %.5g derivative error %.2g moment ratios'%(s,err,rel),np.round(r,6))
    for eps in [.04,.0001,1.e-6]:
        x=rng.normal(size=300000)
        a=x*np.sqrt(1-eps)
        b=a+rng.normal(size=len(x))*np.sqrt(eps)
        mse=np.mean((np.sign(b)-erf(a/np.sqrt(2*eps)))**2)
        assert mse<8*np.sqrt(eps)
        print('binary remainder eps %.1g MSE / sqrt(eps) %.5g'%(eps,mse/np.sqrt(eps)))
def rational():
    # One dictionary via projecting independent uniform face coordinates then rationalizing.
    n=8000
    x=rng.uniform(-1,1,size=(n,2))
    y=np.column_stack([x,np.ones(n)])
    a=y/norm(y,axis=1)[:,None]
    for s in [.09,.01,.0001]:
        R=int(np.ceil(100/s))
        b=np.rint(a[:,:2]/(1+a[:,2:])*R)
        d=np.sum(b*b,axis=1)
        q=2*np.column_stack([2*b*R,R*R-d])/(R*R+d)[:,None]
        dist=norm(q-2*a,axis=1).max()
        assert dist<.1*s
        assert np.max(abs(norm(q,axis=1)-2))<1.e-13
        print('rational mesh %.4g max error units %.6f'%(s,dist/s))
    for delta in [.5,.22,.04,.001,.00001]:
        Y=np.log(2/delta)
        p=int(np.ceil(40*Y))
        grids=int(np.ceil(1/delta**2))+1
        J=int(np.ceil(48*Y/np.log(2)))
        assert grids*(J*4.**(-p)+2*np.exp(-40*Y)+8*delta**22)<delta**10
        assert 2.**(-J)<=delta**48 and J<=71*Y
        print('delta %.4g Gaussian layers %d moment %d'%(delta,J,p))
if __name__=='__main__':
    trial();gaussian();rational();print('PASS')
