"""A supporting half-space of the joint region from a single functional."""
from fractions import Fraction as F
from math import lcm
from radial import require
from positive import Reject


def normalize(variables,claim):
    """Put q=direction dot (x,y,t,u) - bound on the unit hypercube."""
    require(len(variables)==8 and len(claim)==5,'affine sizes')
    a,b=variables[::2],variables[1::2]
    require(all(v<=w for v,w in zip(a,b)),'backwards box')
    k=sum(v*m for v,m in zip(a,claim))-claim[4]
    return (k,*(m*(w-v) for m,v,w in zip(claim,a,b)))


def support(d,box,limits,I,E):
    """Look for beta > 0 with F - beta*q > 0 on all tensor controls.
    The claim is q<0. Each of F and q can be positively rescaled.
    """
    require(d>0 and len(limits)==9 and len(I)==(d+1)**2 and len(E)==3
            and all(len(v)==len(I) for v in E),'support format')
    D=lcm(*(p.denominator for p in limits[:4]))
    a,b,c,h=[int(p*D) for p in limits[:4]]
    require(0<a<b and 0<c<h,'OPE ranges')
    plane=normalize(tuple(box)+tuple(limits[:4]),limits[4:])
    m=lcm(*(p.denominator for p in plane))
    k,r,s,t,u=[int(p*m) for p in plane]
    T=[2*a,a+b,2*b]
    U=[2*c,c+h,2*h]
    T2=[a*a,a*b,b*b]
    U2=[c*c,c*h,h*h]
    # Strict bounds on beta. Initially 0 and positive infinity.
    lo,ld=0,1
    hi,hd=1,0
    for j,(v,(x,_),(y,_),(z,_)) in enumerate(zip(I,*E)):
        A,B=divmod(j,d+1)
        e=2*(d*k+r*A+s*B)
        for i in range(3):
            for n in range(3):
                q=e+d*(t*i+u*n)
                f=4*(v*D*D+x*T2[i]+z*U2[n])+y*T[i]*U[n]
                if not q:
                    if f<=0:raise Reject('affine zero')
                elif q>0:
                    if f*hd<hi*q:hi,hd=f,q
                elif -f*ld>lo*(-q):
                    lo,ld=-f,-q
    if not lo*hd<hi*ld:raise Reject('affine multiplier')
    return (lo,ld),(hi,hd)
