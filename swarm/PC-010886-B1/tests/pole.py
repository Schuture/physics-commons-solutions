"""Finite examples for the renewal decomposition and a radial pole.
The matrix signs and normalization are rational. Last tests use quadrature."""
from fractions import Fraction as Q
from itertools import product
from math import sqrt, log, exp, pi, cos, sin
from scipy.integrate import quad
from scipy.special import j0
def mv(A,x):
    return [sum(a*u for a,u in zip(row,x)) for row in A]
def dot(x,y):return sum(u*v for u,v in zip(x,y))
def sub(A,B):
    return [[u-v for u,v in zip(a,b)] for a,b in zip(A,B)]
def inv(A):
    n=len(A)
    a=[list(row)+[Q(i==j) for j in range(n)] for i,row in enumerate(A)]
    for i in range(n):
        a[i]=[v/a[i][i] for v in a[i]]
        for j in range(n):
            if j!=i:a[j]=[v-a[j][i]*u for u,v in zip(a[i],a[j])]
    for i in range(n):assert a[i][:n]==[int(j==i) for j in range(n)]
    return [row[n:] for row in a]
def matrix():
    h=[Q(2),Q(1),Q(3)]
    one=[Q(1)]*3
    I=[[Q(i==j) for j in range(3)] for i in range(3)]
    B=[Q(1,20),Q(1,15),Q(1,50)]
    for k in (5,20):
        for a in (Q(0),Q(1,1000),-Q(1,1000)):
            P0=[[Q(v,100)*u/w for v,w in zip(row,h)] for u,row in zip(h,
                    [[85,6,9],[20,55,25],[49,30,21]])]
            tails=[[a,-a*2,0],[0,-a*3,a],[-a,2*a,0]]
            P=[P0,tails]
            assert mv(P[0],h)==h and mv(P[1],h)==[0]*3
            A0=sub(P0,[B]*3)
            assert all(dot([abs(v)+abs(w) for v,w in zip(r,t)],h)<u
                       for r,t,u in zip(A0,tails,h))
            R=inv(sub(sub(I,A0),tails))
            r=mv(R,one)
            assert dot(B,r)==1 and [x*dot(B,h) for x in r]==h
            T=[[k*v+(k+1)*w for v,w in zip(row,t)] for row,t in zip(P0,tails)]
            T0=sub(T,[[k*x for x in B]]*3)
            direct=k+dot(B,mv(R,mv(T0,r)))
            assert direct==dot(B,mv(R,mv(T,h)))/dot(B,h)>0
            assert min(dot(B,r) for r in zip(*R))>0
            print('delay and atom derivative',k,a,direct)
def test():
    # Tilt on a uniform one-dimensional translation patch
    for r in (8,24,128):
        for d in (1.,1.5,2.,3.):
            for i in range(4,2*r):
                t=i*pi/(2*r)
                assert abs(sum(cos(t*j) for j in range(-r,r+1))/(2*r+1))<=1/((2*r+1)*sin(t/2))+1e-12
    print('Fourier contraction on translation patches OK')
    # Two isolated axial modes of a positive radial profile
    for u,k,s in product((1.,1.75),(.05,.4,.7),(1.,4.,10.)):
        exact=u*exp(-sqrt(u*u+k*k)*s)/sqrt(u*u+k*k)
        approx=quad(lambda r:u*exp(-u*r)*j0(k*sqrt(r*r-s*s)),s,100,epsabs=1e-14)[0]
        assert abs(exact-approx)<1e-10
    print('radial Fourier integral OK')
    for w in (0.,.1,.3,.6):
        f=sqrt(1+w*w)
        p=w/f
        deriv=p/sqrt(1-p*p)
        a=1/sqrt(1-p*p)
        det=1/(1-p*p)**2
        mass=sqrt(1-p*p)+p*w
        assert abs(deriv-w)<1e-14 and abs(a/sqrt(det)*f-1)<1e-14
        assert abs(mass-f)<1e-14
    print('directional exponent and amplitude OK')
if __name__=='__main__':
    matrix()
    test()
