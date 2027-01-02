"""Independent direct photon experiment, incl. a literal damped solver sample."""
from pathlib import Path
import ctypes as ct
import numpy as np
from optics import cp,rp,realify,haar
from truth import pilot,point,norm2,residual
from scipy.special import gammaln

lib=None
def photons(rng,U,n):
    global lib
    if lib is None:
        lib=ct.CDLL(str(Path(__file__).resolve().parents[2]/'.tmp'/'deletion.so'))
        ptr=lambda d:np.ctypeslib.ndpointer(dtype=d,flags='C_CONTIGUOUS')
        lib.photon.argtypes=(ct.c_int,ct.c_int,ct.c_int,ptr(complex),ptr(float),ptr(np.int32),ptr(float))
        lib.photon.restype=ct.c_int
    m,k=U.shape
    seq=np.empty(n,np.int32)
    err=np.zeros(1)
    code=lib.photon(n,k,m,np.ascontiguousarray(U),rng.random(n),seq,err)
    if code<0: raise ArithmeticError((m,k,n,code))
    if code: return None,code
    assert 0<=err[0]<1.e-5,err
    return np.bincount(seq,minlength=m),err[0]

def damp(U,S,pt,start):
    # Solve J x = F by Woodbury using the active realification.
    m,k=U.shape
    V=realify(U)
    st=pt.field()
    q,c,L=st['q'],st['c'],st['L']
    s=np.tile(L[:2]-L[2],k)
    iscale=np.diag(1/s)
    w=start.copy()
    fall=0
    for j in range(24*m+1):
        F=residual(U,S,pt,w)
        if np.sqrt(norm2(F))<1.e-7: break
        R=pt.d/(1-q)*np.exp(-abs(w)**2/(1-q))
        f=S/(1-R)
        e=np.exp(1j*np.angle(w))
        d=np.empty(2*m)
        d[1::2]=f-c
        d[::2]=d[1::2]-2*abs(w)**2/(1-q)*f*R/(1-R)
        # Local radial and tangential coordinates.
        W=realify(e[:,None].conj()*U)
        C=1-L[2]*d
        if np.min(abs(C))<1.e-11: break
        rhs=rp(e.conj()*F)
        T=iscale-W.T@((d/C)[:,None]*W)
        x=(rhs+W@np.linalg.solve(T,W.T@((d/C)*rhs)))/C
        delta=e*cp(x)
        if j==0:
            H=L[2]*np.eye(2*m)+(W*s)@W.T
            err=np.linalg.norm((np.eye(2*m)-H*d)@x-rhs)
            assert err <1.e-7
        if np.linalg.norm(x)>1.e6: break
        nw=w-delta/m
        if np.sqrt(norm2(residual(U,S,pt,nw)))>(1-.5/m)*np.sqrt(norm2(F)):
            fall+=1
        w=nw
    out=dict(steps=j,nondecrease=fall>0,reached=float(np.sqrt(norm2(F))<1.e-7),
             root_energy=norm2(w),nonzero=float(norm2(w)>q/10 and np.sqrt(norm2(F))<1.e-7),
             solver_error=np.sqrt(norm2(F)),root_shift=np.sqrt(norm2(w-start)))
    if out['reached']:
        D=realify(np.exp(1j*np.angle(w))[:,None]*np.eye(m))
        R=pt.d/(1-q)*np.exp(-abs(w)**2/(1-q))
        f=S/(1-R)
        d=np.empty(2*m)
        d[1::2]=f-c
        d[::2]=d[1::2]-2*abs(w)**2/(1-q)*f*R/(1-R)
        H=L[2]*np.eye(2*m)+(V*s)@V.T
        G=np.linalg.inv(np.eye(2*m)-H@((D*d)@D.T))
        A=G@H
        blocks=A.reshape(m,2,m,2)[np.arange(m),:,np.arange(m),:]
        out.update(root_inv=np.linalg.norm(G,2),
                   singleton=np.max(abs(np.linalg.eigvalsh(blocks))),
                   root_mark=np.mean(np.exp(-abs(w)**2/q)*(~S)))
    return out

def design():
    for a,nu,ms,n in [(.01,10.,[100,200,300,400],1200),(.02,.8,[50,100,200,400],1500),(.02,4.,[50,100,150,200],1000)]:
        for m in ms: yield n,(a,nu,m)

def sample(params,seed):
    a,nu,m=params
    k=round(m*a)
    pt=point(a,nu)
    rng=np.random.default_rng(seed)
    U=haar(rng,m,k)
    n=2*rng.negative_binomial(k/2,1/(1+nu))
    cnt,err=photons(rng,U,n)
    if cnt is None: return dict(abort='memory_or_n',n=n)
    S=cnt>0
    h=S.sum()
    expected=m*n/(n+m-1) if n else 0
    w,r=pilot(U,S,pt,.9)
    w0,r0=pilot(U,S,pt,.8)
    s1=S.copy()
    s1[0]=~s1[0]
    w1,_=pilot(U,s1,pt,.9)
    d1=min(norm2(w1-w),norm2(w1+w))
    d0=min(norm2(w0-w),norm2(w0+w))
    r.update(n=n,h=h,h_bias=h-expected,prefix=h/m,target=pt.p,uncond_energy=pt.fixed()[0],
             trace_err=err,dist=np.sqrt(d0),onemove=np.sqrt(d1),raw_res=np.sqrt(norm2(residual(U,S,pt,w))))
    if seed[-1]<48:
        r.update(damp(U,S,pt,w))
    return r

def check():
    # At n=2 direct ordered positions have probabilities |(U U^T)_ij|^2/k.
    rng=np.random.default_rng(42912)
    for k in (1,2,3,4,5,6,8):
        U=haar(rng,10,k)
        n=24000
        group=np.arange(10)<5
        prob=abs(U@U.T)**2/k
        ref=np.sum(prob[np.ix_(group,group)])
        cnt=sum(photons(rng,U,2)[0][:5].sum()==2 for _ in range(n))
        z=abs(cnt-n*ref)/np.sqrt(n*ref*(1-ref))
        print(k,'n=2 both in 0:5 measured %.6f ref %.6f abs_z %.3f'%(cnt/n,ref,z))
        assert z<6.
        for n0 in (4,6,8,10,12):
            cnt,err=photons(rng,U,n0)
            assert cnt.sum()==n0 and err<1.e-10
    print('normalization for n=4,6,8,10,12 ok')
if __name__=='__main__': check()
