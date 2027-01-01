"""Rational consequences of the affine steering certificate."""
from fractions import Fraction as Q
from math import factorial as f
from camera_witness import sqrt_up
from pulse_test import MU, SLOTS, POWER, MEAN, DIST, hh, N, test
from pair_test import compare, bin_upper
import affine_joint
import affine_bound

D=Q(1,4)
EPS=Q(".02")
OFFSET=Q(".005")
FIELD=Q(".0002")
H1=Q("6.307e-8")
H2=Q("3.203e-5")
RATE=Q("4.702e-7")
CAM=Q(".748")
CUT=171
ALT=Q(".912")


def camera(eps=EPS,h1=H1,h2=H2,power=POWER,mean=MEAN,dist=DIST):
    x=0
    for j in range(5):
        c=(j+MU)*(1+power)**j/(1-MU*power)
        k=(j*(j-1)+2*j*MU+MU**2)*(1+power)**j/(1-MU*power)
        rho=abs(j-MU)*mean+k*power**2/2
        ep=(c*power+rho)/(1-rho)
        assert rho<1 and ep<1
        h=sqrt_up([0,h1,h2,hh(3),hh(4)][j])
        if j>=3:
            h+=sqrt_up(j)*D*eps
        h+=sqrt_up(j)*(2*dist+2*ep*D*(1+eps)/(2-ep))
        x+=MU**j/f(j)/MU*(rho*rho/(1-rho)+(1+rho)*h*h)
    return x+2*MU**4*(1+power)**5/f(5)/(1-MU*(1+power)/6)


def optical(c=Q(".0006"),w=Q("1e-6"),off=OFFSET,eps=EPS,dist=DIST,
            field=FIELD,power=POWER,alpha=Q(".45"),beta=Q(".55"),dark=Q("3e-6")):
    assert 0<=c<=Q("0.001") and w>=0
    d=D
    r=eps*d+off
    assert d+r<=1 and d*d/2>d*r+r*r/2
    qa=(d*r+r*r/2)**2/24
    qc=(d+r)**4/96
    # Common affine errors cancel exactly through total degree three
    s4=(d**4/96)*(2-(1+eps)**4)
    qb=s4-qc*(d+r)**2/8
    Lgap=-2*c*(d**4/96*(1+eps)**4+2*(d+r)**6/288)
    gap=(1-4*c)*qb+Lgap
    assert qb>0
    low=w+c*(d+r)**2/4+qa
    high=w+c*(d+r)**2/4+qc
    assert high>=low
    s=dist+field
    gap-=2*s*(sqrt_up(low)+sqrt_up(high))+s*s
    b=beta*(sqrt_up(high)+s)**2+dark
    first=(1+power)*N*(alpha*(sqrt_up(low)+s)**2+dark)
    diff=N*alpha*(gap-power*((sqrt_up(low)+s)**2+(sqrt_up(high)+s)**2))
    assert diff>0
    win=compare((first+diff,)*2,(first,)*2)[0]
    loss=3*SLOTS*(MU*(1+power)*b)**2
    return first,diff,loss,win-loss


def check():
    affine_bound.airy_bound.tail()
    assert affine_bound.one(EPS)<H1
    assert affine_joint.two(affine_joint.bins(EPS),EPS)<H2
    x=camera()
    assert x<RATE and test(RATE,N,CAM)
    base,gap,penalty,win=optical()
    assert base<Q("2.698") and gap>Q("4.148") and penalty<Q("1.28e-5")
    assert win>ALT
    size,success=bin_upper(CUT,CAM),bin_upper(CUT,ALT)
    print("affine H^2 per incident mean",float(x),"first mean bound",
          float(base),"gap lower",float(gap),"binary penalty",float(penalty))
    print("affine win floor",float(win),"size and power bounds",
          float(size),float(success))
    assert size<Q(".000167") and success>Q(".9971")
    assert test(RATE,4*N,ALT)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    check()

