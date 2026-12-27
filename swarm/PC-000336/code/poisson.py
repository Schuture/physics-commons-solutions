#!/usr/bin/env python3
"""Numerical stress tests of the Poisson and electrostatic arguments.

The discrete projection test is a separate static toy problem, not the
transport simulation and not a premise of the continuum proof.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
from math import pi, log,log10,sqrt,exp,comb,factorial
from fractions import Fraction as Q
from itertools import permutations, product
from scipy.integrate import quad_vec
from scipy.special import logsumexp,gammaln
from scipy.spatial import cKDTree
rng=np.random.default_rng(3360003)

def bounds(m):
    S=10000*m
    R=4*m*S
    den=60*R**3*96**m*(16*(2*m*S)**3)**(m-1)
    n=3+(den-1).bit_length()
    # Lagrange cardinal polynomials in units of U/(2n), evaluated at 0
    weights=[(-1)**j*comb(n+j-1,j)*comb(2*n,n-j) for j in range(n+1)]
    assert sum(weights)==1 and sum(map(abs,weights))<12**n
    for q in (1,2,3,min(9,n)):
        assert not sum(w*(n+j)**q for j,w in enumerate(weights))
    # First excluded power, and exact remainder for the extremal series.
    assert abs(sum(w*(n+j)**(n+1) for j,w in enumerate(weights)))==factorial(2*n)//factorial(n-1)
    er=Q(2)
    for j in range(n+1):
        er*=Q(n+j,6*n-n-j)
    assert er<=3*Q(1,2)**(n+1)<Q(1,2*den)
    print('m=%d n=%d log10(b_m)=%.6f log10(guaranteed normalized difference)=%.6f'%
          (m,n,-log10(den),-log10(den*2*12**n)))
def sign(m,reps):
    S=10**4*m
    baseline=2+(-2)**(m-1)
    maxerr=0;mintrace=np.inf
    for _ in range(reps):
        t=rng.normal(size=(m,3))
        z=2.25*t/np.linalg.norm(t,axis=1,keepdims=True)
        z[:,0]+=np.arange(m)*S
        tests=permutations(range(m)) if m<=6 else [rng.permutation(m) for _ in range(60)]
        for p in tests:
            x=np.diff(z[list(p)],axis=0)
            x/=np.linalg.norm(x,axis=1,keepdims=True)
            H=np.eye(3)-3*x[:,:,None]*x[:,None,:]
            tr=np.trace(np.linalg.multi_dot(list(H)))
            assert np.sign(tr)==(-1)**(m-1)
            maxerr=max(maxerr,abs(tr-baseline)/abs(baseline))
            mintrace=min(mintrace,abs(tr))
            assert abs(tr-baseline)<=3*(m-1)*54/S*2**(m-2)
    print('dipole sign m=%d minimum absolute trace %.9g maximum relative deviation %.3g'%(m,mintrace,maxerr))

def heat():
    # Direct quadrature after t=e^x, compare off-diagonal projection kernel
    errors=[]
    for r in [.5,1,4,10,3000,1e5]:
        y=r*np.array([2.,1.,-2.])/3
        def fun(x):
            t=np.exp(x)
            return t*(np.eye(3)/(2*t)-np.outer(y,y)/(4*t**2))*np.exp(-r*r/(4*t))/(4*pi*t)**1.5
        K=(np.eye(3)-3*np.outer(y,y)/r**2)/(4*pi*r**3)
        G=quad_vec(fun,2*log(r)-10,2*log(r)+36,epsabs=1e-12/r**3)[0]
        errors.append(np.linalg.norm(G-K)/np.linalg.norm(K))
    print('heat-kernel maximum relative error %.4g'%max(errors))
    assert max(errors)<1e-10

def scalar_toy(m=3,n=32):
    # Static gradient projection for one random scalar at each of m sites.
    # Compare direct integration of the variational minimum with the first
    # contrast coefficient that sees the group signs.
    a=np.fft.fftfreq(n)
    v=np.array([(0,0,0),(2,0,0),(4,0,0),(6,0,0)])[:m]
    q=np.stack(np.meshgrid(a,a,a,indexing='ij'),axis=-1).reshape(-1,3)
    g=(np.exp(2j*np.pi*q)-1)[1:]
    g/=np.linalg.norm(g,axis=1,keepdims=True)
    X=(np.exp((2j*pi)*(v@q[1:].T))[:,:,None]*g[None,:,:]).transpose(0,2,1).reshape(3*m,-1)
    P=(X@X.T.conj()).real/n**3
    assert np.linalg.eigvalsh(P).min()>-1e-12 and np.linalg.eigvalsh(P).max()<1+1e-12
    leading=0.
    for idx in permutations(range(m)):
        mats=[P[3*i:3*i+3,3*j:3*j+3] for i,j in zip(idx[:-1],idx[1:])]
        leading+=np.trace(np.linalg.multi_dot(mats))
    leading*=(-1)**(m-1)/(3*6**m)
    u,w=leggauss(6)
    inds=np.array(list(product(range(6),repeat=m)))
    diffweights=np.prod((u*w/2)[inds],axis=1)
    marks=(1+u[inds])/2
    I=np.tile(np.eye(3),(m,1))
    coeff=[]
    for l in range(1,m+1):
        a0=marks.repeat(3,axis=1)[:,:,None]*I
        for _ in range(l-1):
            a0=-marks.repeat(3,axis=1)[:,:,None]*(P@a0)
        ql=np.einsum('ij,nij->n',I,a0)/3
        coeff.append(diffweights@ql)
    assert max(abs(np.array(coeff[:-1])))<1e-14
    assert abs(coeff[-1]-leading)<1e-16
    print('toy static m=%d coefficients of c+ minus c- times volume'%m,
          *['%.7g'%c for c in coeff])
    ratios=[]
    for z in [.4,.2,.1,.05]:
        b=marks.repeat(3,axis=1)[:,:,None]*z
        # T_b (1+P T_b)^{-1} computed directly
        sol=b*np.linalg.solve(np.eye(3*m)+P*b.transpose(0,2,1),np.broadcast_to(I,(len(b),)+I.shape))
        delta=diffweights@(np.einsum('ij,nij->n',I,sol)/3)
        ratios.append(delta/(leading*z**m))
    print('toy ratios to first term at contrasts .4 .2 .1 .05',*['%.5g'%x for x in ratios])
    assert ratios[-1]>.75 and abs(ratios[-1]-1)<abs(ratios[0]-1)

def packing():
    # First few stages in a small periodic box. Geometry check only.
    L=9.
    v=np.empty((0,3))
    for n in range(3):
        r=2-2**(-n)
        for j in range(2**(6*n)):
            a=rng.uniform(0,L,(rng.poisson(L**3/10),3))
            if not len(a):continue
            iso=cKDTree(a,boxsize=L).query(a,k=2)[0][:,1]>1
            ok=cKDTree(v,boxsize=L).query(a)[0]>r
            v=np.concatenate([v,a[iso&ok]])
        test=cKDTree(v,boxsize=L)
        sep=min(test.query(v,k=2)[0][:,1])
        d=max(test.query(rng.uniform(0,L,(5000,3)))[0])
        print('Poisson torus stage %d count %d separation %.6g sampled max nearest %.6g'%(n,len(v),sep,d))
        assert sep>1
    for n in range(20):
        z=2**(-n-4)
        assert 2*z+2-2**(-n)<2-2**(-n-1)
        prob=(4*pi*z**3/30)*exp(-4*pi*(1+z)**3/30)
        assert prob>2**(-3*n-16)
    for j in range(400,1000):
        T=2**j
        n=((j-12)//6)
        assert 2**(6*n)<=T/4096<2**(6*n+6)
        assert 2**(3*n)>sqrt(T)/512
        # log upper bound for a truncated box
        assert 18*log(2)+3*log(20*T+3)+.5*log(T)-sqrt(T)/2**25 < -500*log(T)
    sup=0
    for i in range(1,40):
        # mixing correction in (17)
        l=2**(i+32)
        big=2*l**1.5
        z=log(2)+12*log(3)+112*log(big)-200*log(l)+log(1+8*exp(-300*log(l)))
        sup=max(sup,z) if i>1 else z
    assert sup<log(.5)
    print('truncation and mixing checks passed, log cluster margin %.6g'%(-sup))
    mass=(1/sqrt(8)-202/4096-101*8*20*1e-6)/302
    assert pi/48/512>1e-4 and mass>1/2000
    print('mass lower estimate %.9g'%mass)
if __name__=='__main__':
    heat();packing()
    for m in (3,4,5,6,10):
        bounds(m);sign(m,4)
    scalar_toy(3);scalar_toy(4)
