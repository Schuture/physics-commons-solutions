"""All-order corrections and adaptive resonances. Small independent exact tests."""
import itertools as it
from math import comb,log,ceil,pi
from fractions import Fraction as F
import sympy as sp
import numpy as np

rg=np.random.default_rng(349972)
def matrices(n):
    def rand():
        return rg.integers(-2,3,size=(n,n)).astype(object)
    a,b=rand(),rand()
    return a+a.T,b+b.T

def U(x):
    return np.block([[x*0,x],[x*0,x*0]])
def B(x):
    return U(x).T.copy() if np.array_equal(x,x.T) else np.block([[0*x,0*x],[x,0*x]])
def diag(x):
    return np.block([[x,0*x],[0*x,-x]])
def ad(a,n,b):
    for _ in range(n):
        b=a@b-b@a
    return b
def power(a,r):
    return np.linalg.matrix_power(a,r)
def check_pair_basis(n=3):
    I=np.eye(n,dtype=object)
    for j in range(10):
        # Columns j-a correspond to r=j-a commutators.
        Mat=sp.Matrix(j+1,j+1,lambda k,a:-(comb(2*(j-a),k) if k<=2*(j-a) else 0)
                 -(comb(2*(j-a),k-2*a) if k>=2*a else 0))
        # rows = coefficient of x^k y^(2j-k), k from 0 to j
        assert Mat.det()!=0
        assert abs(Mat.det())==2**(j+1)
        for _ in range(2):
            D,X=matrices(n)
            A=U(I)+B(D)
            powers=[power(D,r) for r in range(j+1)]
            data=[]
            for a in range(j+1):
                H=diag(powers[a])
                assert np.array_equal(ad(A,2*a+1,B(I)),4**a*H)
                g=ad(H,1,ad(A,2*(j-a),B(X)))
                data.append(g)
                expect=0*B(X)
                for k in range(2*j+1):
                    coef=int(Mat[min(k,2*j-k),a])
                    expect+=coef*(U if k%2 else B)(powers[k//2]@X@powers[(2*j-k)//2])
                assert np.array_equal(g,expect)
            for parity in ([0] if j==0 else [0,1]):
                coefs=Mat.inv()*sp.Matrix([int(t%2==parity) for t in range(j+1)])
                rhs=sum((F(int(c.p),int(c.q))*g for c,g in zip(coefs,data)),0*B(X))
                true=sum((powers[k]@X@powers[j-parity-k] for k in range(j-parity+1)),0*X)
                assert np.array_equal(rhs,(U if parity else B)(true))
            for t in [1,2,3]:
                # original gradient coordinates N=-t, L=-D/t.
                g=U(-F(1,t)*D)+B(-t*I)
                s=U(-F(1,t)*I)+B(I)
                inv=B(-t*I)+U(I)
                assert np.array_equal(s@g@inv,A)
                assert np.array_equal(s@U(X)@inv,B(-t*X))
                for a in range(1,j+1):
                    assert np.array_equal(s@ad(g,2*a-1,B(I))@inv,F(4**(a-1),t)*diag(powers[a]))
        print('order',j,'exact determinant',Mat.det())
def extraction():
    # Noncommuting coefficient extraction by finite polynomial arithmetic
    # verifies [b^(k-1)] derivative / k = [b^k] power.
    for _ in range(8):
        D,X=matrices(3)
        p=np.eye(3,dtype=object)
        coeff=[[p]]
        for r in range(1,13):
            prev=coeff[-1]
            curr=[u@D+v@X for u,v in zip(prev+[0*p],[0*p]+prev)]
            coeff.append(curr)
            for k in range(1,r+1):
                val=sum((u@X@v for j in range(r)
                         for a,u in enumerate(coeff[j])
                         for b,v in enumerate(coeff[r-j-1]) if a+b==k-1),0*p)
                assert np.array_equal(val,k*curr[k])
    print('exact coefficient identity through degree 12')
def words():
    for r in range(41):
        for k in range(1,r+2):
            for transverse in [0,1]:
                # target exponent n in each of I+P or N or Q; principal vs other
                for other in [0,1]:
                    for n in range(k,r+2-transverse-other):
                        j=n-1+other
                        for a in range(j+1):
                            grade0=(2*a+2 if transverse or not a else 2*a)
                            length=grade0+2*(j-a)+(1+2*transverse)+2*transverse*(k-1)
                            q=1+k*(1+transverse)
                            assert (length%2==1 and length<=2*r+1+2*k)
                            assert q-2*k<=2
                if r==0:
                    assert 1+2*transverse<=3 and 1+transverse<=2
    for m in [1,2,5,100]:
        x=F(1,32*m)
        J=24/x
        b=4+3*x
        R=F(19,2)+7*x
        g=22+16*x
        t=22+18*x
        a=22+32*x
        assert max(7,2*b+F(3,2))<R
        assert 3+2*R<g<t<a<=23 and t<J*x
        assert R<a*F(97,200)
        assert 48-x>2*t and 48>2*t and 24>t
        assert 120+a*F(97,200)<a*F(1298,200)<7*a
        assert F(25)<a*F(241,200)
        print('M, layer order, b, short period, spacing, exclusion, delivered',m,J,b,R,g,t,a)
    print('control costs, grade allowances and powers passed')
def barriers(subdiv):
    # Test shell mesh, coefficient contrast and quarter-wave bounds.
    worst=[1e9]*5
    for rho in 2.**-np.array([4,6,8,10,12]):
        for c in [0.,.25,.083]:
            th=rho*c
            for j in range(-1,int(np.log2(2/rho))+2):
                size=2.**j*rho
                q0=np.clip(1+np.linspace(-1,1,1053)*2*size,-1.,2.)
                for sgn in [1.,-1.]:
                    q=np.clip(q0+sgn*1e-5*rho*size,-1.,2.)
                    good=(np.abs(q-1)<=2.01*size)&((np.abs(q-1)>=.99*size)|(size<=rho))
                    if not good.any():continue
                    q,q0=q[good],q0[good]
                    p=q+th
                    xx=2+rho+th
                    yy=[2+rho*c0+th for c0 in [1/3,2/3]]
                    y=max(yy)
                    yy=np.array(yy)
                    det=np.array([abs((xx-y)*(p*(1/xx+1/y)-1)) for y in yy])
                    y=yy[det.argmax(axis=0)]
                    A=2+rho-q
                    kx,ky=np.sqrt(xx-p),np.sqrt(y-p)
                    G=rho*size
                    RR=2*pi*rho**4/subdiv
                    def angle(x,k):
                        return k*RR*np.rint(pi/(2*RR*np.sqrt(x-q0-th)))
                    ax,ay=angle(xx,kx),angle(y,ky)
                    z=xx*ky/(y*kx)
                    test=(z+1/z-2)*np.sin(ax)*np.sin(ay)-4*np.cos((ax+ay)*.5)**2
                    # Ignore loss of significance in the quadratic expression z+1/z-2
                    # and re-evaluate using (z-1)^2/z.
                    stable=(z-1)**2/z*np.sin(ax)*np.sin(ay)-4*np.cos((ax+ay)*.5)**2
                    assert np.max(abs(test-stable))<2e-14
                    vals=[np.max(det,axis=0)/G,abs(z-1/z)*A/G,
                          stable*(A/G)**2, kx**2/A,ky**2/A]
                    for a,w in enumerate(vals):worst[a]=min(worst[a],np.min(w))
    print('Brewster adaptivity sampled minima, rounding subdivisions',subdiv,list(map(float,worst)))
    if subdiv==1:
        assert worst[2]<0
        return
    assert min(worst)>1.e-7
    # Verify shrinking-band grid inequalities under controlled perturbations.
    for j in range(3,200):
        r=F(1,2**j)
        Z=sum(F(1,(2**k*r*r)**2)*(2**k*r)
              for k in range(j+1))
        assert Z<=2/r**3
        assert r**4<r**3/(j*j) or j<5
    print('geometric length count passed')
    for M in [1,2,10,25]:
        for r in [500,1000,5000,100000]:
            beta=22+F(1,M)
            n=200*ceil(beta*r/200)
            assert 22*r<=n<23*r+200 and n%200==0
            assert n>=10000 and 24+103*n/200>r+10
            assert (F(1298,200)-F(97,200))*n-120*r>100
            assert 103*n/200<n-26
            assert 127+10*np.log2(n)+.515*n<.56*n
    assert 3*F(1,22)<F(1,6)<F(1,4)
    assert -3*10000-2000>-22*10000/6
    print('enlargement, denominator, core and DB3 exponents passed')
if __name__=='__main__':
    check_pair_basis()
    extraction()
    words()
    barriers(1)
    barriers(1024)
