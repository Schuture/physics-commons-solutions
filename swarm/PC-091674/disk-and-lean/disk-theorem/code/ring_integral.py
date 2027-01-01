"""Direct high-precision Hankel quadrature on the disk against Lommel samples."""
import mpmath as mp
from rings import T


def direct(j,h,R):
    def f(x):
        H=2*(mp.acos(x)-x*mp.sqrt((1-x)*(1+x)))/mp.pi
        return x**(j+1)*H*mp.besselj(h,2*R*x)
    return mp.quad(f,[0,mp.mpf(".5"),1])


def lommel(j,h,R):
    t=T(j,h)
    J=mp.besselj(2,R)
    derivative=-2*J/R
    y=sum((mp.mpf(v.numerator)/v.denominator)*mp.besselj(l+2,R)/J
          for l,v in enumerate(t) if v)
    return (-1)**h*derivative**2*y/8


if __name__=="__main__":
    mp.mp.dps=60
    print("ring   cases    largest absolute error")
    for b in (1,3,7):
        R=mp.besseljzero(1,b)
        errors=[]
        for j,h in [(1,1),(2,0),(2,2),(3,1),(3,3),(6,4),(9,1),(10,0),
                    (13,5),(16,12),(20,20),(21,9),(22,0)]:
            errors.append(abs(direct(j,h,R)-lommel(j,h,R)))
        print(b,len(errors),mp.nstr(max(errors),6))
        assert max(errors)<mp.mpf('1e-50')
