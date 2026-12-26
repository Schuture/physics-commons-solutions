"""Finite ensembles testing the cyclic pair symmetrisation and the log-free estimate."""
import os
for var in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[var]='1'
import numpy as np
from scipy.integrate import quad

def angles():
    # Direct one-dimensional integration in the polar variable.
    print('Expected score components. Worst ratio to the three individual bounds')
    ratios=np.zeros(3)
    for R in [np.sqrt(.5),1,np.sqrt(1.5)]:
        for l in [1.e-6,R*.3,2*R-.003,2*R,2*R+.006,4,1.e3]:
            for B in [8,32**.5]:
                b=B/np.sqrt(np.e)
                for t in [.0004,.07,.5,3]:
                    for a in [1.e-4,.003,.3,1]:
                        # Conditional polar integral; all splits and singularities are explicit.
                        pts=sorted(set([-1,0,1]+[u for s in [-t,t,-a/b,a/b,0.] for h in (-1,1)
                                                 for u in [h*(s-l)/(2*R)] if -1<u<1]))
                        def Z(u):
                            d=abs(l+2*R*u)
                            return 1 if d<=a/b else (a/(b*d))**(4/3)
                        def F(u):
                            d,h=abs(l+2*R*u),abs(l-2*R*u)
                            return 0 if min(d,h)<t else 1/(d*h)
                        z,f,dr=0.,0.,0.
                        for x,y in zip(pts,pts[1:]):
                            z+=quad(Z,x,y,epsabs=1.e-12)[0]/2
                            f+=quad(F,x,y,epsabs=1.e-12)[0]/2
                            dr+=(y-x)*.5*(abs(l-R*abs(x+y))<t)
                        ratios=np.maximum(ratios,[z/(2*a/(R*b)),f*(2*R*t),dr*R/t])
    print(ratios)
    assert max(ratios)<1.0000001
    for B,r in ((8,np.sqrt(.5)),(32**.5,1)):
        combined=(2*np.sqrt(np.e)+2)/(B*r)
        print('  B=%.7f r>=%.6f E(total score)<=%.8f'%(B,r,combined))
        assert combined<1
    X=np.geomspace(1.e-10,1/32,10000)
    B=np.sqrt(32)
    H=np.sqrt(np.e)+3*np.sqrt(1.5)*B+B*B*X
    assert max(H)<24
    print('  max Hessian coefficient',max(H),'max Maxwell width coefficient',max(2*(32+H)/(1-32*X**2)))
    assert max(2*(32+H)/(1-32*X**2))<128
    assert 2*32<128

def wiener(label,I,c,T,delta,mean,em,rng):
    idx=np.r_[I,-I]
    v=np.r_[c,np.conj(c)]
    J=len(I)
    q=idx@T
    l=np.linalg.norm(q,axis=1)
    mu=1+delta*mean
    r=mu**.5
    B=32**.5 if em else 8
    b=B/np.sqrt(np.e)
    a=abs(v)
    A=a.sum()
    X=delta*A
    assert X<=1/32 and ((0<=mean-A and mean+A<=1) if em else abs(mean)+A<=1+1.e-12)
    t=B*X
    n=rng.normal(size=(10000,3))
    n/=np.linalg.norm(n,axis=1)[:,None]
    d=l+2*r*n@(q/l[:,None]).T
    h=np.roll(d,J,axis=1)
    kept=(np.minimum(abs(d),abs(h))>=t)
    scoreR=(~kept)@a*delta/(t*t)
    scoreF=np.sum(np.where(kept,2*delta*a/abs(d*h),0),axis=1)
    scoreZ=np.sum(np.minimum(1,(a/(b*A*abs(d)))**(4/3)),axis=1)
    score=scoreR+scoreF+scoreZ
    ok=np.flatnonzero(score<1)
    assert ok.size
    drop=ok[scoreR[ok]>1.e-12]
    j=(drop if drop.size else ok)[np.argmax(score[(drop if drop.size else ok)])]
    print(label,' pairs',J,'delta',delta,'score mean %.6f'%score.mean(),'acceptable',len(ok),'chosen %.6f'%score[j])
    keep=kept[j]
    k=r*n[j]
    p=np.cross(n[j],np.eye(3)[np.argmin(abs(n[j]))])
    p/=np.linalg.norm(p)
    def samples(c0):
        N=4*int(np.max(abs(I)))+6
        g=np.zeros((N,)*3,complex)
        np.add.at(g,tuple(idx.T),c0)
        return np.fft.ifftn(g)*N**3
    fc=np.where(keep,delta*v/(l*d[j]),0.)
    # Compute the real part by pairing even when |q| is far below machine epsilon.
    re=np.where(keep,delta*v/(d[j]*h[j]),0.)
    F=samples(re).real
    if min(l)>1.e-8:
        assert np.max(abs(samples(fc).real-F))<1.e-9
    assert max(abs(F.ravel()))<=scoreF[j]/2+1.e-12
    U=np.exp(F)
    W=U**2/np.mean(U**2)
    g=np.stack([samples(fc*q[:,i]) for i in range(3)],axis=-1)
    H=np.stack([samples(fc*(q@p)*q[:,i]) for i in range(3)],axis=-1)
    lg=np.linalg.norm(g,axis=-1)
    hess=H+(k+g)*(g@p)[...,None]
    def wnorm(x,power):
        return np.mean(W*abs(x)**power)**(1/power)
    fg=(sum((abs(fc)*l)**(4/3)))**.75
    assert fg<=b*X*scoreZ[j]**.75+1.e-12
    assert np.mean(lg**4)**.25<=fg+1.e-12
    assert wnorm(lg,4)<=B*X*scoreZ[j]**.75+1.e-12
    lop=np.linalg.norm(H,axis=-1)
    assert wnorm(lop,4)<=np.exp(.5)*X+2*r*B*X+1.e-12
    hbound=(np.sqrt(np.e)+3*r*B+B*B*X)*X
    hn=wnorm(np.linalg.norm(hess,axis=-1),2)
    assert hn<=hbound+1.e-12
    tail=samples(v*(~keep))
    g2=np.sum(g*g,axis=-1)
    err=g2-delta*tail
    norm=wnorm(err,2)
    assert norm<=t*t*(scoreR[j]+scoreZ[j]**1.5)+1.e-12
    assert norm<=t*t
    print('    dropped %3d max |Re F| %.5g; l4 gradient/limit %.6g; residual/limit %.6g'%(
        np.sum(~keep),abs(F).max(),wnorm(lg,4)/(B*X),norm/(t*t)))
    if em:
        e=p-hess/mu
        rho=mu+delta*samples(v).real
        ne=wnorm(np.linalg.norm(e,axis=-1),2)
        assert ne>=1-B**2*X**2-1.e-12
        re=err[...,None]*p+(rho-mu)[...,None]*hess/mu
        resid=wnorm(np.linalg.norm(re,axis=-1),2)
        assert resid<=t*t+X*hn+1.e-12
        print('    Maxwell norm ratio %.7f; width certificate / (128 X^2) %.6g'%(ne,2*resid/(ne*128*X**2)))
        assert 2*resid/ne<=128*X**2

def main():
    angles()
    rng=np.random.default_rng(34567)
    idx=np.array([(i,j,k) for i in range(1,6) for j in range(-3,4) for k in range(-3,4)])
    for n,(name,B) in enumerate([('dense',np.diag([.08,.12,.16])),
                    ('slow',1.e-6*np.eye(3)),
                    ('very slow',1.e-22*np.eye(3)),
                    ('nearly parallel',np.diag([.001,1.e-9,1.e-7])),
                    ('mixed',np.diag([.001,.26,5.0]))]):
        a=np.exp(1j*rng.uniform(0,np.pi*2,size=len(idx)))*np.geomspace(1,.2**(n%4),len(idx))
        a=a/(2.01*np.sum(abs(a)))
        wiener(name+' EM',idx,a*.47,B,.015 if n!=2 else .032,.51,True,rng)
        wiener(name+' scalar',idx,a*.57,B,.02,-.4,False,rng)
    print('PASS')
if __name__=='__main__': main()
