"""Tests for the two-ended resolvent estimate and the spectral-count bounds.
No physical claim is inferred from the toy chain used for elimination.
"""
import numpy as np
import math
from math import log, exp, ceil, pi
import scipy.linalg as la
from itertools import product
rng=np.random.default_rng(241216)

def torus(potential,corner):
    n=len(potential)
    A=np.diag(potential.astype(complex))
    for j in range(n-1):
        A[j+1,j]=A[j,j+1]=.4
    A[0,-1]=.4*np.exp(1j*corner)
    A[-1,0]=A[0,-1].conjugate()
    return A

def transfers():
    ratios=[]
    for l in (2,3,5,8):
        R=2*l+2
        n=2*R+1
        for _ in range(50):
            pot=rng.normal(size=n)
            B=torus(pot,rng.uniform(-pi,pi))
            C=la.inv(B)
            a,b=rng.integers(n),0
            b=(a+R)%n
            def factor(x):
                p=(x+np.arange(-l,l+1))%n
                U=la.inv(torus(pot[p],0.))
                return la.norm(U[l,[0,-1]])
            # support of the commutator can be taken to be the two boundary
            # sites by keeping the nearest-neighbor bond just inside the cut.
            # The two exact boundary differences each have norm at most .8.
            ratios.append(abs(C[a,b])/(factor(a)*factor(b)*la.norm(C,2)))
    assert max(ratios)<1
    print('small chain sandwich with cyclic seam, largest ratio',max(ratios))
    # nested cyclic subarcs and non-contraction
    for n in [17,19,27]:
        sel=np.arange(n)
        for l in range(3,n-2,2):
            for offset in [0,1,n//2,n-1]:
                sub=sel[(offset+np.arange(l))%n]
                for u,v in product(range(l),repeat=2):
                    t=abs(u-v);d=abs(sub[u]-sub[v])
                    assert min(d,n-d)>=min(t,l-t)
    print('distance through cyclic cuts passed')
    for k in range(1,30):
        H=4+2*k
        x,y,z=[np.exp(rng.normal(size=3000)*4) for _ in range(3)]
        v=(np.mean((x*y*z)**(1/H)))**H
        b=(np.mean((x*y)**(1/(H-2))))**(H-2)*np.mean(z**.5)**2
        assert v<=b*(1+1.e-10)
    print('Holder factors passed')

def stabilized():
    # Numerical log comparisons for failure of a short-range determination.
    for k in [400.,411.,620.,900.]:
        t=2**k
        n=math.floor((k-12)/6)
        p=(24+3*n)*log(2)-2**(3*n-16)
        assert p<=-t**.5/2**26
        assert 5*2**(6*n)<t/800
        m=t/128
        raw=6*log(100*t)+m*log(343)+p*m/64
        assert -raw/t>=t**.25
    # critical factor as a function of integer level
    print('rare path log margins passed')
    z=max((j+1)**2.5*2**(-j/4) for j in range(1000))
    assert z<1.e4
    print('maximum power loss in stabilization',z)
    assert sum((1+j)**2*2**(-j) for j in range(1,500))<=11.00001

def parameters():
    loss=0.
    for w in [10000,20000,100000,1000000]:
        u=w*log(2)
        ld=-26*log(2)-103*u/200
        l0=12*log(10)+log(u)-ld
        assert l0<u
        # Strengthened start from independent color sums
        assert 40+1010*u < .25*exp(min(700,.1*u))
        assert (3*256-24)*u-12>u
        assert .4*u>log(1e14*u)
        gamma=1.
        total=0.
        for j in range(650):
            H=4+2*j
            if j:
                gamma*=1+.5/(j+1)**2+1.e-16
            assert gamma<2
            logR=l0+j*log(2)+log(gamma)
            v=1.e12*u*gamma*2.**j/(1024*H)
            cost=H*(log(2)+3*log(3)+3*logR)+log(4)+4000*u+12*logR
            assert cost<10000*(1+j)**2*u
            assert v>5000*u+30*logR
            assert log(4e6)+4003*u+15*logR<v
            assert log(100)+u+13*v-128*v < -100*v
            if j: total+=2.**(-j)*cost
            assert H<=4+3*(logR+ld)
            assert 2048*(4+3*(logR+ld))*30 < 2**24*max(1,logR+ld)/8
        loss=max(loss,total/(1.e12*u))
    print('maximum log loss ratio first 650 iterations',loss)
    assert loss<1e-5
    assert 1010*math.log(2)*1e4 < 1.e12
    for t in np.geomspace(1,1.e60,300):
        assert np.log(t+2)<=2*t**.5
    assert 100*math.factorial(6)*2.**(6*25)<2.**200
    print('summability and shell checks passed')

def patch():
    # A coarse example only for integer counting, the engineered scale is larger.
    for d in [1/16,1e-4,1e-10]:
        L=ceil(1e4/d)
        for h in [.01,.002]:
            a=1.02*h
            assert (L/(4*a)-2)>=L/(8*a)
            assert (L/(2*a)+2)<=L/a
            assert L/h+20<3*L/h
            assert 11/(2*pi*L)*np.sqrt(8*8**3)<d/50
    for x in [1.e-6,1.e-5,1.e-4]:
        for _ in range(100):
            a=rng.normal(size=(3,3))
            J=np.eye(3)+300*x*a/la.norm(a,2)
            Q=np.linalg.det(J)*la.inv(J)@la.inv(J).T
            assert la.norm(Q-np.eye(3),2)<1.e4*x
    assert .12<1/8 and .4/8==.05
    print('patch, center moves and count tests passed')
if __name__=='__main__':
    transfers();stabilized();parameters();patch()
