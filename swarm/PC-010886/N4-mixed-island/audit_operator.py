#!/usr/bin/env python3
"""Optional symbolic check using SymPy. This does not enter verify.py.

Check all distance powers in mixed crossing, the full conjugated
operator in each ordering directly from HOR (2.5),(2.7), and clearing
the denominator of the finite-width radial recurrence.
"""
from itertools import combinations
from sympy import symbols, QQ, Matrix
from sympy.polys.fields import field
from radial import require,recurrence_data


def prefactors():
    s,e=symbols('s e')
    pairs=list(combinations(range(4),2))
    def weight(i,j):
        return Matrix([int((a,b)==(min(i,j),max(i,j))) for a,b in pairs])
    def reduced(d,perm):
        i,j,k,l=perm
        return (-(d[i]+d[j])*weight(i,j)-(d[k]+d[l])*weight(k,l)
                 +(d[i]-d[j])*(weight(j,l)-weight(i,l))
                 +(d[k]-d[l])*(weight(i,l)-weight(i,k)))
    u=2*(weight(0,1)+weight(2,3)-weight(0,2)-weight(1,3))
    v=2*(weight(0,3)+weight(1,2)-weight(0,2)-weight(1,3))
    for d,p in [((s,s,s,s),s),((e,e,e,e),e),((s,s,e,e),(s+e)/2),((s,e,s,e),(s+e)/2)]:
        # Replace G by v^((Delta12-Delta34)/4) H on each leg
        # before comparing prefactors in the original ordering.
        n0=reduced(d,(0,1,2,3))+(d[0]-d[1]-d[2]+d[3])*v/4
        n1=reduced(d,(2,1,0,3))+(d[2]-d[1]-d[0]+d[3])*u/4
        require(all(x.expand()==0 for x in (n1-n0-p*(u-v))),'crossed prefactors',d)
    print('distance powers of all four crossing relations OK')


def casimir():
    _,r,t,x,y,d=field('r,t,x,y,d',QQ)
    eta=(t+1/t)/2
    B=(t-1/t)/2
    V=1+2*r*eta+r*r
    W=1-2*r*eta+r*r
    U=1-r*r
    z1,z2=[4*a/(1+a)**2 for a in (r*t,r/t)]
    # Test on r^x t^y with x,y indeterminate. This tests every
    # coefficient of the differential operator in these coordinates.
    for reflected in [0,1]:
        a,b=(1-2*reflected)*d/2,-d/2
        ans=0
        for sign in (1,-1):
            # E=z partial_z acting on G=(cross ratio v)^(d/2) H
            # for reflected, or G=H for alternating.
            A=r*t**sign
            z=4*A/(1+A)**2
            f=(x+sign*y)*(1+A)/(2*(1-A))-reflected*d*z/(2*(1-z))
            g=f**2+(1+A)/(1-A)*r*f.diff(r)
            single=(1-z)*g-(1+(a+b)*z)*f-a*b*z
            ans+=single
            ans+=sign*z1*z2/(z1-z2)*(1-z)*f/z
        diag=x*(x-3)+y*y+eta*y/B
        common=diag+4*r*r*((1-2*eta**2+r*r)/(V*W)-1/(2*U))*x
        common+=8*r*r*eta*(1-eta**2)*y/(B*V*W)
        side=-1 if reflected else 1
        source=4*side*d*d*r*((1+r*r)*eta+2*side*r)/(1+2*side*r*eta+r*r)**2
        require(2*ans==common+source,'conjugated Casimir',reflected)
        print('radial Casimir on formal powers OK, reflected',reflected)
    def polynomial(m):
        return sum(c*r**i*eta**j for (i,j),c in m.items())
    a,b,h,c,f=map(polynomial,recurrence_data())
    op=a*diag+(b+h)*x+c*(1-eta**2)*y/B+f*d*d
    require(diag-op==U*W**2*V*(common+source),'clearing')
    require(all(1<=k<=8 for m in recurrence_data() for k,j in m),'width')
    print('recurrence polynomials and width OK')


if __name__=='__main__':
    prefactors()
    casimir()
