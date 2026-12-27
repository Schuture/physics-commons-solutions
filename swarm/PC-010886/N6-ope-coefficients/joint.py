"""Linear outer bounds retaining the correlation h=(x+y)/2 in an external box."""
from radial import require
from positive import psd,screen
from fractions import Fraction as F

def chord(a):
    """For Bernstein coefficients a on [0,1], find endpoint pairs of
    parallel lower and upper lines, with common scale d (the degree).
    """
    d=len(a)-1
    require(d>0,'chord degree')
    p=d*a[0]
    q=d*a[-1]
    delta=a[-1]-a[0]
    diffs=[d*v-p-i*delta for i,v in enumerate(a)]
    l=min(diffs)
    u=max(diffs)
    return (p+l,q+l),(p+u,q+u)

def weights(box):
    x0,x1,y0,y1=box
    dx=x1-x0
    dy=y1-y0
    if dx+dy==0:return 1,0
    t=dx/(dx+dy)
    return t.numerator,t.denominator-t.numerator

def even_screen(box):
    s,t=weights(box)
    w=s+t
    def valid(row):
        if screen(row):return True
        z=len(row)//3
        require(len(row)==3*z and z%2==0,'joint size')
        # Entries are paired enclosures of each control. The two entries may
        # be in either order. They need not have a common interpolation weight.
        lo=[min(a,b) for a,b in zip(row[::2],row[1::2])]
        hi=[max(a,b) for a,b in zip(row[::2],row[1::2])]
        n=z//2
        a,_=chord(lo[:n])
        bl,_=chord(lo[n:2*n])
        _,bu=chord(hi[n:2*n])
        c,_=chord(lo[2*n:])
        for i in (0,1):
            for j in (0,1):
                k=s*i+t*j
                b=max(abs((w-k)*bl[0]+k*bl[1]),abs((w-k)*bu[0]+k*bu[1]))
                if not psd(a[i]*w,b,c[j]*w):return False
        return True
    return valid


def odd_screen(box,d=4,e=3):
    x0,x1,y0,y1=box
    s,t=weights(box)
    w=s+t
    require(y0>x1 and d>0 and e>0,'joint z')
    gamma=F((x1-x0)+(y1-y0),4*((y1-x0)+(y0-x1)))
    p,q=gamma.numerator,gamma.denominator
    def valid(v):
        if min(v)>=0:return True
        require(len(v)==(d+1)*(e+1),'curve size')
        a=v[d*(e+1)]-v[0]
        b=v[e]-v[0]
        z=min(d*e*u-e*(k//(e+1))*a-d*(k%(e+1))*b for k,u in enumerate(v))
        # normalized h=(s*i+t*j)/w. For z use the affine variable g
        # equal to (s*(1-i)+t*j)/w, with error in [-gamma,0].
        g=min(a*(s*i+t*j)+b*(s*(1-i)+t*j) for i in (0,1) for j in (0,1))
        return q*(w*z+d*e*g)>=w*d*e*p*max(0,b)
    return valid
