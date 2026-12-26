"""Tests on the line, independent transfer and quadrature, for the separable argument."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

# piecewise constant potential.  Matrices act on (u,u').
def transfer(E,Q,t):
    E=np.asarray(E,dtype=complex)
    a,b,c,d=np.ones_like(E),np.zeros_like(E),np.zeros_like(E),np.ones_like(E)
    for q,l in zip(Q,t):
        p=np.sqrt(E-q)
        cc=np.cos(l*p)
        ss=l*np.sinc(l*p/np.pi)
        a,b,c,d=cc*a+ss*c,cc*b+ss*d,-ss*(E-q)*a+cc*c,-ss*(E-q)*b+cc*d
    return a,b,c,d

def eta(E,Q,t):
    a,b,c,d=transfer(E,Q,t)
    return np.arccosh(np.maximum(1.,abs((a+d).real)/2))/sum(t)

def riccati(y,Q,t):
    # A positive fixed point at energy -y**2, obtained independently via the projective map.
    a,b,c,d=[w.real.item() for w in transfer(-y*y,Q,t)]
    v=(-(a-d)+np.sqrt((a-d)**2+4*b*c))/(2*b)
    v0=v
    m1,m2,m3=0.,0.,0.
    for q,l in zip(Q,t):
        p=(q+y*y)**.5
        def w(x):
            h=np.tanh(p*x)
            return (v+p*h)/(1+v*h/p)-y
        m1+=quad(w,0,l,epsabs=1.e-14)[0]
        m2+=quad(lambda x:w(x)**2,0,l,epsabs=1.e-14)[0]
        m3+=quad(lambda x:w(x)**3,0,l,epsabs=1.e-14)[0]
        v=w(l)+y
        assert y-1.e-12<=v<=np.sqrt(y**2+Q.max())+1.e-12
    m1,m2,m3=np.array([m1,m2,m3])/sum(t)
    q1,q2=np.average(Q,weights=t),np.average(Q*Q,weights=t)
    r=4*y*y*m2/q2
    assert abs(v-v0)<3.e-12
    assert abs(2*y*m1+m2-q1)<1.e-11
    assert abs(eta(-y*y,Q,t)-y-m1)<1.e-10
    assert 0<=r<=1+1.e-9
    return m1,r

def intervals(Q,t,emax):
    # Resolve |trace|=2 near every sampled change of sign, in the energy variable.
    # This is a floating-point diagnostic only and could miss tiny high gaps.
    es=np.linspace(0,emax,50001)
    def discr(E):
        a,_,_,d=transfer(E,Q,t)
        return abs((a+d).real)*.5-1
    f=discr(es)
    ii=np.flatnonzero(np.diff(f>0))
    roots=np.array([brentq(discr,es[i],es[i+1],xtol=1.e-14) for i in ii])
    assert len(roots)
    gaps=[(0.,roots[0])]
    gaps+=list(zip(roots[1::2],roots[2::2]))
    return gaps

def distances(E,gaps):
    dist=np.zeros_like(E)
    for lo,hi in gaps:
        d=np.minimum(E-lo,hi-E) if lo>0 else hi-E
        dist=np.maximum(d,dist)
    return dist

def run(label,Q,t,emax):
    print(label, 'Q=',Q,'lengths=',t)
    q2=np.average(Q**2,weights=t)
    gaps=intervals(Q,t,emax)
    gl=np.array(gaps)
    # cos change of variable integrates endpoints and square-root cusp
    nodes,weights=np.polynomial.legendre.leggauss(96)
    th=.5*np.pi*(1+nodes)
    l,r=np.sqrt(gl[:,0,None]),np.sqrt(gl[:,1,None])
    z=.5*(l+r)-.5*(r-l)*np.cos(th)
    W=.5*(r-l)*np.sin(th)*np.pi*.5*weights
    L=eta(z*z,Q,t)
    moment=np.sum(W*z**2*L)
    mratio=16*moment/(np.pi*q2)
    assert mratio<=1.00002
    print('    sampled gaps incl bottom',len(gaps),'moment through E=%.1f / bound %.8f'%(emax,mratio))
    for y in [.5,1.25,4.]:
        excess,r=riccati(y,Q,t)
        # even real boundary values and the Poisson kernel
        sub=2/np.pi*np.sum(W*L*y/(z*z+y*y))
        assert sub<=excess*1.0000001
        print('    y=%5.2f  Poisson integral truncated / (L(iy)-y) %.9f   4 y^2 <w^2>/<Q^2> %.8f'%(y,sub/excess,r))
    es=np.linspace(0.,1.5,8001)
    le=eta(es,Q,t)
    D=distances(es,gaps)
    use=le>1.e-8
    assert np.all(D<=5*le+1.e-10)
    assert np.all(D<=le*(2*np.sqrt(es+le**2)+le)+1.e-10)
    ix=np.flatnonzero(use)
    print('    max dist / (2L sqrt(E+L^2)+L^2) %.7f; max dist/(5L) %.7f'%(
        np.max(D[ix]/(le[ix]*(2*np.sqrt(es[ix]+le[ix]**2)+le[ix]))),np.max(D[ix]/(5*le[ix]))))
    return gaps

def assembly(x,y):
    gx,gy=x[-1],y[-1]
    print('Two-coordinate averaging')
    for s in [.5,.82,1.02,1.5]:
        es=np.linspace(0,s,20001)
        wt=np.sqrt(np.minimum(es,s-es))
        d=distances(es,gx)+distances(s-es,gy)
        wt_int=np.trapezoid(wt,es)
        ans=np.trapezoid(d*wt,es)
        raw=5*np.pi/8*sum(np.average(Q**2,weights=t) for Q,t,_ in [x,y])
        assert abs(wt_int-np.sqrt(2)/3*s**1.5)<1.e-6
        assert d.min()*wt_int<=ans+1.e-12<=raw+1.e-10
        print('   S=%.3g  min sum %.5g  mean sum %.5g  weighted integral/bound %.5g'%(
            s,d.min(),ans/wt_int,ans/raw))
    # largest sum of squares of two smallest oscillations
    B=np.random.default_rng(1003).dirichlet([.3,.3,.3],100000)*2
    B=np.vstack((B,[0,1,1],[2/3]*3,[0,0,2]))
    M=np.sum(np.sort(B)[:,:2]**2,axis=1)
    print('    max b1^2+b2^2 sorted, b1+b2+b3=2',M.max())
    assert M.max()<=1.00000001
    assert abs((15*np.pi/(4*np.sqrt(2)))/.5**2.5-15*np.pi)<1.e-12

def main():
    profiles=[('uniform',np.array([.15]),np.array([1.]),36.),
              ('binary',np.array([.3,0.]),np.array([2.,2.3]),64.),
              ('asymmetric',np.array([.0,.07,.01,.27,.12]),np.array([1.,1.3,1.,2.1,3.]),100.),
              ('long',np.array([.09,0.,.08,.03,.02,0.,.01,.08]),np.array([6.,11.,9.,4.,7.,5.,5.,3.]),25.)]
    tests=[]
    for label,Q,t,cap in profiles:
        gg=run(label,Q,t,cap)
        tests.append((Q,t,gg))
    assembly(tests[1],tests[2])
    print('PASS')
if __name__=='__main__': main()
