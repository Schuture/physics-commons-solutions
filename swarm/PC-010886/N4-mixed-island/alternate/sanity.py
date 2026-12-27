#!/usr/bin/env python3
"""Small sanity checks and deliberately bad examples for the second proof."""
from itertools import product
from fractions import Fraction as F
from math import comb
from equations import ensure,Poly,legendre_powers,angular,raw_levels,monomials
from dyadic import B,Q,D,ROOT,Approx,Matrix,Forms,indices,linear,constant,light_factor,scale,quad
from control import Check,tensor,charts
from row import restrict,between,tail,GRID,magnitude_shift
from recheck import read,coverage,ray,reverse,magnitude_cover,TIGHTER,SLOPES


def reject(fn):
    try:fn()
    except ArithmeticError:return
    raise ArithmeticError('failed to reject a negative control')


def center(f,x,y):
    return sum((z*x**i*y**j for z,(i,j) in zip(f.c,indices(f.t))),Q(0))/B


def test():
    for n in range(5):
        for j in range(10):
            P=legendre_powers(j)
            ensure(sum(P[i]*angular(i,n) for i in range(j+1))==(j*(j+1))**n)
    d,h=raw_levels(0,10)
    # At the free point the first nonzero cleared x-coefficient gives
    # precisely P_n, with no smaller spin present.
    for n,layer in enumerate(h):
        expected=legendre_powers(n)
        for j,values in layer.items():
            ensure(Poly([u[1] for u in values])(Q(1,4))==d[1]*expected[j])
    print('Angular moments and free scalar OK')
    n=7
    den=2*n+1
    T=tail(n,11)
    for u,v in product((Q(1,3),Q(1)),(Q(0),Q(3,5),Q(1))):
        ids=[u**(n-i)*(1-u)**i*v**(n//2-j)*(1-v)**j for i in range(n+1) for j in range(n//2+1)]
        for col,(a,b) in enumerate(monomials(n)):
            ensure(sum(z*T.Z[i,col] for i,z in enumerate(ids))==B*11**(a+2*b)*v**b*u**(n-a-2*b))
    A=between(n,GRID//2+40,2*GRID)
    for z in (Q(0),Q(2,7),Q(4)):
        w=(40+z*3*GRID/2)/(1+z)
        for j in range(n+1):
            ensure(sum(z**i*A[i,j] for i in range(n+1))==w**j*(1+z)**n*GRID**(n-j))
        for H,(x,y) in zip(charts(n),((z,z+2),(2*z+1,Q(1)))):
            for j in range(n+1):
                ensure(sum(z**i*H[i,j] for i in range(n+1))==x**j*y**(n-j))
    print('Homogeneous controls, chart splits and tail monomials OK')
    count=0
    for t in (3,6,9):
        for exponent,a,b in ((Q(1,2),Q(1,2),Q(1,2)),(Q(1),Q(3,4),Q(1,2)),
                             (Q(3,2),Q(7,8),Q(5,8))):
            f=light_factor(constant(t,exponent))
            ensure(f.c[0]-f.r<=B*(a+Q(ROOT,D)*b))
            ensure(f.c[0]+f.r>=B*(a+Q(ROOT+1,D)*b))
        X=linear(t,0,1,0)
        Y=linear(t,0,0,1)
        cert=Check(t)
        cert.sign([[X*X+Y*Y+constant(t,Q(1,10))]],'good scalar')
        cert.sign([[X*X+1],[2*X],[Y*Y+1]],'good matrix')
        bad=constant(t,Q(21,10))*(constant(t,1)-X*X)
        reject(lambda:cert.sign([[1+Y*Y],[bad],[constant(t,1)]],'interior determinant'))
        reject(lambda:cert.sign([[constant(t,1),constant(t,Q(-201,100)),constant(t,1)]],'narrow dip'))
        reject(lambda:restrict(cert,[constant(t,1),constant(t,-4),constant(t,1)],('1','0','0','1')))
        # Direct substitutions into a product of two uncertain matrices
        # and a vector of truncated bivariate polynomials.
        s=linear(t,Q(5,9),Q(1,31),Q(-2,11))
        e=linear(t,Q(10,7),0,Q(1,100))
        a=[Q(-7,19),Q(3,23)]
        b=[[Q(11,2),Q(-8,7)],[Q(-1,3),Q(6,5)]]
        U=Approx(Matrix([list(map(scale,a))]))
        V=Approx(Matrix([list(map(scale,row)) for row in b]))
        for p in (0,1,3,8,12):
            y=(U@V).apply(Forms([s.power_list(p)[-1],e.power_list(2*p)[-1]]))[0]
            h=tensor([y])
            sc=tensor([constant(t,1)])[0,0]
            for x0,y0 in product((Q(-1),Q(-3,5),Q(0),Q(4,7),Q(1)),repeat=2):
                z,w=(x0+1)/2,(y0+1)/2
                weights=[comb(t,i)*z**i*(1-z)**(t-i)*comb(t,j)*w**j*(1-w)**(t-j)
                         for i in range(t+1) for j in range(t+1)]
                ensure((sum(h[0,k]*r for k,r in enumerate(weights))==sc*center(y,x0,y0)))
                powers=[(Q(5,9)+x0/31-2*y0/11)**p,(Q(10,7)+y0/100)**(2*p)]
                exact=sum(a[i]*b[i][j]*powers[j] for i in range(2) for j in range(2))
                ensure(abs(center(y,x0,y0)-exact)*B<=y.r)
                count+=1
    print('Three exact surd powers, determinant and wedge controls, dyadic products OK',count)
    # Check the homogeneous shift with a doubled off-diagonal and both signs.
    count=0
    for i,q,sgn in product((0,1),(Q(3,2),Q(9,10)),(-1,1)):
        x,y=Q(4,7),Q(-11,10)
        for k in range(7):
            z=[Q(k,9),Q(1-k,8),Q(2,7)]
            form=z[0]*x*x+z[1]*x*y+z[2]*y*y
            exact=(form+sgn*(x,y)[i]**2/q**2)*q.numerator**2
            a,b,d=magnitude_shift([constant(3,w) for w in z],constant(3,sgn),i,str(q))
            ret=a*constant(3,x*x)+b*constant(3,x*y)+d*constant(3,y*y)
            ensure(abs(exact-center(ret,Q(0),Q(0)))*B<=ret.r)
            count+=1
    print('OPE shifts including sign and scale OK',count)
    data=read()
    print('Grid',coverage(data))
    reject(lambda:coverage({k:v for k,v in data.items() if not k.startswith('directions')}))
    reject(lambda:coverage({k:v for k,v in data.items() if k!='edge#1'}))
    more=read(True)
    print('Refined',coverage(more,TIGHTER,SLOPES),magnitude_cover(more))
    reject(lambda:coverage({k:v for k,v in more.items() if not k.startswith('close')},TIGHTER,SLOPES))
    reject(lambda:magnitude_cover({k:v for k,v in more.items() if k!='magnitudes#2'}))
    ensure(ray([(None,F(0)),(F(0),None)],None))
    ensure(not ray(reverse([(None,F(0)),(F(1,10**15),None)]),None))
    print('ALTERNATE SANITY CHECKS PASSED')


if __name__=='__main__':test()
