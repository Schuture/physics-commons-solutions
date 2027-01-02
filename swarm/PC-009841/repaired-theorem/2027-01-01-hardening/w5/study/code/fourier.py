"""Mean error of the Fourier approximation, exact formulas in floating point.
The grid statistics sample one prescribed unread site per mixed experiment."""
import numpy as np
import ctypes as ct
from pathlib import Path
from optics import haar,Data,realify,cn,cp,lifted,subsets,Abort
from truth import point,norm2,info
from functools import lru_cache

@lru_cache(None)
def library():
    lib=ct.CDLL(str(Path(__file__).resolve().parents[2]/'.tmp'/'character.so'))
    ptr=np.ctypeslib.ndpointer(dtype=float,flags='C_CONTIGUOUS')
    lib.characteristic.argtypes=(ct.c_int,ptr,ptr,ptr,ptr)
    lib.characteristic.restype=ct.c_int
    return lib

def char(K,l,h):
    z=np.zeros(2)
    assert library().characteristic(len(K),np.ascontiguousarray(K,float),
           np.ascontiguousarray(l,float),np.ascontiguousarray(h,float),z)==0
    return z[0]+1j*z[1]

def formulas(ex,s,C):
    # Integrate the two coordinates at the first unread site conditional
    # on the continuous drawn/pinned readings and all bit integration variables.
    p0,mu,Sigma=ex.logmass(s,C,True)
    _,B=ex.coeff(s)
    A=ex.F[lifted(C)]
    G=ex.F[2*s:2*s+2]
    AB=A@B
    K=np.eye(len(A))-AB@A.T
    l=AB@ex.b
    L=AB@G.T
    Gb=G@(B@ex.b)
    Om=np.eye(2)+G@B@G.T
    den=subsets(K,l)[0]
    d=ex.pt.d
    def phi(x,center=True):
        z=np.sqrt(d/2)*np.array([x.real,x.imag])
        b=Gb-mu[:2] if center else Gb
        return np.exp(1j*z@b-.5*z@Om@z)*char(K,l,L@z)/den
    return phi,p0,np.sqrt(d/2)*cp(mu),d*.5*(Sigma[::2,::2]+Sigma[1::2,1::2]+1j*(Sigma[1::2,::2]-Sigma[::2,1::2]))

def selftest():
    import itertools
    rng=np.random.default_rng(451)
    pt=point(.25,1.4)
    errors=[]
    m=20
    for bits,het in ((4,0),(5,8)):
        for _ in range(3):
            ex=Data(rng,haar(rng,m,5),pt,bits,het)
            Sigma=np.eye(2*m)+(ex.F*ex.D)@ex.F.T
            for mask in itertools.product((0,1),repeat=bits):
                C=np.where(mask)[0]
                ph,p0,_,_=formulas(ex,bits,C)
                x=.85-.7j
                z=np.sqrt(pt.d/2)*np.array([x.real,x.imag])
                A=lifted([bits])
                ref=0.
                for take in itertools.product((False,True),repeat=len(C)):
                    D=list(np.where(np.logical_not(mask))[0])+list(C[np.array(take,bool)])
                    J=lifted(D+list(range(m-het,m)))
                    M=Sigma[np.ix_(J,J)]
                    y=np.r_[np.zeros(2*len(D)),ex.xh]
                    Mi=np.linalg.inv(M)
                    w=(-1)**sum(take)*np.exp(-.5*(np.linalg.slogdet(M)[1]+y@Mi@y-pt.d*ex.x2)-het*np.log(pt.d)-ex.loghet)
                    b=Sigma[np.ix_(A,J)]@Mi
                    V=Sigma[np.ix_(A,A)]-b@Sigma[np.ix_(J,A)]
                    ref+=w*np.exp(1j*z@b@y-.5*z@V@z)
                errors.append(abs(ref-np.exp(p0-ex.loghet)*ph(x,False)))
    print('conditional Fourier numerator checks',len(errors),'max abs',max(errors))
    assert max(errors)<1e-10

def sample(pars,seed):
    alpha,nu,m,f,g=pars
    rng=np.random.default_rng(seed)
    k=round(alpha*m)
    pt=point(alpha,nu)
    s,j=round(m*f),round(m*g)
    b=m-s-j
    assert abs(s-m*f)+abs(j-g*m)+abs(k-m*alpha)<1e-10
    U=haar(rng,m,k)
    ex=Data(rng,U,pt,s,j,18)
    try:
        ex.sample()
        phi,p0,v,C=formulas(ex,s,ex.C)
        q0=norm2(v); q=min(pt.p,q0)
        norm=ex.logratio/m
        pred=info(alpha,nu,f,g)
        dark=np.exp(ex.logmass(s+1,ex.C)-p0)
        cc=np.mean(abs(C)**2)
        out=dict(logratio=norm,pred=pred,absdev=abs(norm-pred),scaled=np.sqrt(m)*(norm-pred),
                 q0=q0,target=pt.fixed(f,g)[0],trC2=cc,scaled_T=b*cc,
                 dark_error=abs(dark-pt.d/(1-q)*np.exp(-abs(v[0])**2/(1-q))),
                 vCv=(v.conj()@C@v).real/b**2,scaled_vCv=(v.conj()@C@v).real/b)
        for z in (1,2,4):
            x=z*np.exp(1j*.7)
            a=phi(x)
            err=abs(a-np.exp(-z*z*(1-q)/4))
            out.update({f'char_ratio{z}':abs(a)*np.exp(pt.d*z*z/8),
                        f'error{z}':err,f'mse_scale{z}':m*err**2})
            if abs(a)*np.exp(pt.d*z*z/8)>1+1e-5: out['char_fail']=1.
        out.update(bad=ex.bad,rev=ex.rev)
        return out
    except Abort as err:
        return dict(abort=str(err))

def design():
    for pars in ((.1,1.,.2,.3),(.625,.32,.1,.35),(1.,.05,.2,.3)):
        a,nu,f,g=pars
        for m,n in ((80,1000),(160,800),(240,600),(400,500)):
            yield n,(a,nu,m,f,g)
if __name__=='__main__': selftest()
