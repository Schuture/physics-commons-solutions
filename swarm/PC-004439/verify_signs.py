#!/usr/bin/env python3
"""Operator-norm checks of the one-resonance bounds and the retained signs."""
import math
import numpy as np
from numpy.linalg import norm
from scipy.linalg import expm,polar
from verify_hierarchy import X,Z,Id,tensor,configs,eigen,unitary
from verify_modulus import mean,modulus
seed=443939
rng=np.random.default_rng(seed)

def op(x):
    return norm(x,2)
def sign(x):
    z,v=np.linalg.eigh(x)
    return (v*np.sign(z))@v.conj().T
def local(a,j,n):
    t=[Id]*n;t[j]=a
    return tensor(t)
def operations():
    worst=np.zeros(7)
    for n in range(1,5):
        for i in range(25):
            j=i%n
            h=rng.uniform(-np.pi,np.pi,n)
            J=rng.uniform(-1,1,n-1)
            g=10**rng.uniform(-2,-.5)
            A=local(Z,j,n)
            v=np.zeros(n);v[j]=g
            U=unitary(h,J,v);V=unitary(h,J,g*np.ones(n))
            s=configs(n)
            ang=h[j]+(s[:,j-1]*J[j-1] if j else 0)+(s[:,j+1]*J[j] if j<n-1 else 0)
            w=np.sin(g)**2/(np.sin(g)**2+np.cos(g)**2*np.sin(ang)**2)
            T=mean(U,A,None);S=mean(V,A,None)
            err=abs(np.sqrt(np.max(w))-op(T-A))
            assert err<1.e-7
            gap=min(min(abs(np.linalg.eigvalsh(y))) for y in (S,T))
            ratio=op(sign(T)-sign(S))*gap/(op(T-S)+1.e-8)
            tmin=np.sqrt(1-np.max(w))
            r=op(sign(T)-A)
            sig=abs(r-np.sqrt(2-2*tmin))
            assert ratio<1+1e-6 and sig<1.e-7
            for N in (1,2,5,12):
                z=mean(V,A,N);b=mean(U,A,N)
                delta=op(z-b)
                hold=op(modulus(z)-modulus(b))/np.sqrt(2*delta+1.e-12)
                orbit=[A]
                for k in range(1,N): orbit.append(V.conj().T@orbit[-1]@V)
                ref=sum((y-z)@(y-z) for y in orbit)/N
                sqerr=op(np.eye(len(A))-z@z-ref)
                rad=max(op(y-A) for y in orbit)
                loss=op(np.eye(len(A))-modulus(z))/(rad**2+1.e-10)
                rorb=max(op(np.linalg.matrix_power(U,k).conj().T@A@np.linalg.matrix_power(U,k)-A) for k in range(N))/(2*np.sqrt(max(np.atleast_1d(w))))
                vals=np.array([err,ratio,sig,hold,sqerr,loss,rorb])
                worst=np.maximum(worst,vals)
    assert worst[3]<1.00001 and worst[4]<1e-8 and max(worst[5:])<1.001
    print("norm identity error, sign ratio, sign identity error, square root ratio, square error, loss and orbit ratios")
    print(*(f"{x:.5g}" for x in worst))

def multiple():
    n=5;d=1<<n
    z=[local(Z,j,n) for j in range(n)]
    x=[local(X,j,n) for j in range(n)]
    rot=np.eye(d,dtype='complex')
    theta=np.diag(z[0]@z[2])
    for j in (1,3):
        H=x[j]@(.41*z[j-1]-.61*z[j+1])
        rot=expm(1j*H)@rot
    ref=[rot@a@rot.conj().T for a in z]
    flips=[rot@a@rot.conj().T for a in x]
    a=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    a=a+a.conj().T
    R=expm(.035j*a/op(a))
    target=[R@p@R.conj().T for p in ref]
    cost=sum(op(a-b) for a,b in zip(target,ref))
    D=np.eye(d)
    for p,q in zip(ref,target): D=.5*(D+q@D@p)
    pol=polar(D)[0]
    delta=max(op(pol@p@pol.conj().T-q) for p,q in zip(ref,target))
    assert op(D-np.eye(d))<=cost/2 and op(pol-np.eye(d))<=cost and cost<1 and delta<1e-10
    worst=np.zeros(3)
    for j,f in enumerate(flips):
        y=f.copy(); err=0
        for k,q in enumerate(target):
            s=(-1)**(j==k)
            value=op(s*q@f@q-f)
            assert value<2*op(q-ref[k])+1e-10
            err+=value*.5
            y=.5*(y+s*q@y@q)
        h=polar(y)[0]
        assert op(y-f)<err and err<1
        act=max(op(h@q-(-1)**(k==j)*q@h) for k,q in enumerate(target))
        worst=np.maximum(worst,[err,op(y-f),act])
    assert worst[2]<1e-10
    print("joint cost %.6g, alignment error %.4g, flip budget %.6g, actual change %.6g, flip error %.4g"%(cost,delta,*worst))

def probabilities():
    checks=np.zeros(5)
    for g in (.01,.001,.0001):
        for u in (.2,.5,.75,.97):
            threshold=np.arcsin(np.tan(g)*np.sqrt(1-u**2)/u)
            t=np.tan(g)*np.sqrt(1-u*u)/u
            assert abs(threshold-t)<t**3
            raw=np.r_[0.,-.52,.1,.25]*g
            centers=np.sort(raw)
            true=2*threshold+np.minimum(2*threshold,np.diff(centers)).sum()
            y=np.linspace(-7*g,7*g,40003)
            w=1/(1+(np.sin(y[:,None]+raw[None,:])/np.tan(g))**2)
            got=np.mean(np.sqrt(w.max(axis=1))>=u)*14*g
            wmin=4*g**.22
            if wmin<.9:
                rad=np.arcsin(np.tan(g)*wmin/np.sqrt(1-wmin**2))
                assert rad<3*g*wmin
            y=np.maximum(checks,[abs(got-true)/g, threshold/g, abs(threshold/g-np.sqrt(1-u**2)/u), 
                          np.arcsin(np.tan(g)*np.sqrt(g**(-.4)-1))/g**.8,abs(threshold-t)/(t**3)])
            checks=y
    assert checks[0]<1e-3 and checks[3]<2
    print("threshold grid error / g, radius / g, asymptotic error, active probability scale, arcsin error ratio")
    print(*(f"{x:.6g}" for x in checks))
    p=.46-.002-np.log(4)/80
    nu=.326-np.log(2)/160
    assert nu>.32 and p+2*.32>1.03 and .9+.32/2>1.03
    assert 2*.8>1.03 and .32-.04>.2 and .2>1/500
    assert 8-2*math.log(2)/10>3*(1.03+.32)
    print("power budgets ok",round(p,7),round(nu,7))

if __name__=="__main__":
    print("seed",seed)
    operations()
    multiple()
    probabilities()
