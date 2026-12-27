#!/usr/bin/env python3
"""Numerical checks for nonperiodic.md.
The spectral cutting test uses a cyclic scalar difference equation with
an exactly constant evanescent region, where both values at each cut
can be measured. This tests the cyclic estimates, not the Maxwell gap.
"""
import itertools
from math import pi,sqrt
import numpy as np
from scipy.linalg import eigh,eigvalsh,norm
from scipy.integrate import quad
def combinatorics():
    B='abcdefghijk'
    lo='m'*len(B)
    hi='p'*len(B)
    both=[B+lo,hi+B]
    allowed=[B+l+h for l,h in itertools.product(['',lo],['',hi])]
    found=set()
    for n in range(1,8):
        for word in itertools.product(both,repeat=n):
            s=''.join(word)
            for cut in range(len(B)):
                starts=[j for j,x in enumerate(s) if x==B[cut]]
                assert len(starts)==n
                for left,right in zip(starts,starts[1:]+[starts[0]+len(s)]):
                    arc=(s+s)[left:right]
                    form=arc[-cut:]+arc[:-cut] if cut else arc
                    assert form in allowed
                    found.add(form)
    print('all cyclic arcs through length 7 reduced to',len(found),'untwisted words')
    assert len(found)==4

def scalar(op,wall=16):
    # Discrete Laplacian with twisted last link.
    v,theta=op
    a=np.diag(2.+np.array(v)).astype(complex)
    for i in range(1,len(a)):
        a[i,i-1]=a[i-1,i]=-1.
    a[0,-1]=-np.exp(1j*theta)
    a[-1,0]=-np.exp(-1j*theta)
    return a
def cuts(nwall):
    m=nwall//2
    b=[.2,.15]+[2.]*nwall+[.5,.1]
    lo=[.15]*len(b);hi=[1.2]*len(b)
    types=[b+lo,hi+b]
    base=np.concatenate([eigvalsh(scalar((b+l+h,0))) for l,h in itertools.product([[],lo],[[],hi])])
    n=0;maxdist=0.;ratio=0.;mcut=0.
    for word in [(0,1,0),(1,0,1,1,0)]:
        for angle in [.2,1.6]:
            v=sum((types[k] for k in word),[])
            cuts=[2*len(b)*j+k*len(b)+m+2 for j,k in enumerate(word)]
            e,g=eigh(scalar((v,angle)),subset_by_value=(-1.,1.4))
            for val,u in zip(e,g.T):
                n+=1
                transfer=2*np.cosh(m*np.arccosh((4-val)/2))
                upper=0
                w=np.zeros_like(u)
                for k in cuts:
                    y=np.array([u[k],u[k-1]])
                    ends=np.array([u[k-m],u[k-m-1],u[k+m],u[k+m-1]])
                    assert norm(y)*transfer<sqrt(2)*norm(ends)+1.e-8
                    w[k-1:k+1]=u[k-1:k+1]
                    upper+=norm(ends)**2
                assert upper<1+1.e-12
                assert norm(w)<=sqrt(2)/transfer+1.e-11
                # Split at every cut and check periodic-arc residuals.
                res=0
                for k,l in zip(cuts,cuts[1:]+[cuts[0]+len(u)]):
                    uu=np.r_[u,u*np.exp(-1j*angle)][k:l]
                    a=scalar(((v+v)[k:l],0))
                    res+=norm(a@uu-val*uu)**2
                assert np.sqrt(res)<=2*norm(w)+1.e-11
                d=np.min(abs(base-val))
                assert d<np.sqrt(res)+1.e-11
                ratio=max(ratio,d*transfer)
                maxdist=max(maxdist,d)
                mcut=max(mcut,norm(w))
    print('wall, eigenvalues, maximum cut norm, maximum spectral distance, scaled ratio',
          nwall,n,mcut,maxdist,ratio)
def smooth():
    # Simultaneous ramps for a first or second order equation.
    x=np.linspace(0,1,201)
    A=np.array([1-x,x])
    M=np.array([[1.,0.,0.,0.],[0.,1.,0.,0.],[1.,1.,1.,1.],[0.,1.,2.,3.]])
    G=np.fromfunction(lambda i,j:1/(i+j+1),(4,4))
    D=np.diag([1.,2.,3.],1)
    H=G+D.T@G@D+(D@D).T@G@(D@D)
    X=np.linalg.inv(M)
    assert np.max(eigvalsh(X.T@H@X))<100
    # cosine envelope on a localization window
    assert sqrt(3)*pi/(2*pi*100)<.02
    rng=np.random.default_rng(386)
    worst=10.
    for rho in [.001,.00002,1.e-7]:
        t=2+rho*rng.uniform(-1,1,4000)
        l=np.r_[t,np.full_like(t,2-rho*1.65)]
        h=np.r_[np.full_like(t,2+rho*1.65),t]
        assert np.min(h-l)>.6499*rho
        c=lambda a:a+1.5*rho**2/a
        lower=((c(h)-c(l))/rho-9*(sqrt(1.005)-sqrt(.995)))/(2-13*rho)
        worst=min(worst,lower.min())
        assert lower.min()>.125
        assert (2+13*rho)/(2-13*rho)<=1+20*rho
    print('H2 cubic ramp squared constant, tested lower voxel separation / rho',
          np.max(eigvalsh(X.T@H@X)),worst)
def concentration():
    for n in [2,4,8,12,32,64,128]:
        # Fourier bound for sum of uniforms
        q=quad(lambda x:np.sinc(x)**n,0.,1.,epsabs=1.e-11)[0]
        bound=2*(q+pi**(-n)/(n-1))
        assert bound<2.4/sqrt(n)
    ep=1.e-6;d=1.e-9
    j=(((1+ep)*(1+d))/((1-ep)*(1-d)))**3
    assert 2*42*(j-1)+2/40<1/9
    assert 2*(.65/2-.1)>.125
    # coefficient difference at equal and unequal bias, geometric tail
    for m in (3,5,6,10):
        b=.001
        u=b/1.e9
        r=b*u**m/20000
        assert 2*u**(m+1)/(1-u)<r/200
    print('dispersion of lifted shifts, range and change-of-variables checks passed')
if __name__=='__main__':
    combinatorics()
    smooth()
    concentration()
    for n in (6,12,18):cuts(n)

