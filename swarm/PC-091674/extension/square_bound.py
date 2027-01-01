"""Rational Hellinger certificate for the all-position Airy camera, two squares."""
from fractions import Fraction as Q
from math import comb, factorial as fact
from airy_bound import R,d,H,K,N,W,lap,deriv,up,radius_value
from folds import add,scale
from functools import lru_cache


def core():
    A=4**N*fact(N+1)**2
    D=A*16**N
    rows=[[0]*(N+1) for _ in range(3)]
    for j in range(N+1):
        coeff=(-1)**j*comb(2*j+2,j)*(A//(4**j*fact(j+1)**2))
        for h in (0,4,8):
            for a in range(h,j+1):
                k=j-a+h//2
                v=coeff*comb(j,a)*comb(j,a-h)*16**(N-a+h//2)*R**(2*k)
                rows[h//4][k]+=v
    return [[[(v*comb(2*k,t)*W)//(D*R**t)
              for k,v in enumerate(row)][::-1] for t in range(K)] for row in rows]


def finite():
    rows=core()
    span=2*(R+d)
    err=sum(Q(2**t,fact(t))*span**(2*N+1-t)/fact(2*N+1-t)/(2*H)**t
            for t in range(K))
    err+=Q(1,H**K*fact(K))
    extra=up(err*W)
    rest=up(10*(2*d)**12/fact(12)*W)
    info=0
    for x in range(1,2*R*H,2):
        (p,dp),(g,dg),(a,da)=[radius_value(row,x) for row in rows]
        g=abs(g)+dg+extra
        a=abs(a)+da+extra
        low=p-dp-extra-2*(g+a)-rest
        assert low>0
        # mean square difference /4 <= (sqrt(2)*g+rest)^2
        high=14143*g+10000*rest
        info+=-((-x*high**2)//(4*H**2*low*10**8))
    return Q(info,W)


def rows_tail(indices=(0,4,8,12), degree=12, coefficients=False):
    zero=[[Q(1)],[Q(0)],[Q(0)]]
    for n in indices:
        row=[[0],[0],[0]]
        base=zero
        for i in range(1+(degree-n)//2):
            q=base
            for k in range(n):
                q=[add(a,[0]+scale(b,-k)) for a,b in zip(deriv(q),q)]
            mass=(d/2)**(2*i+n)/(fact(i)*fact(i+n))
            for j in range(3):
                row[j]=add(row[j],scale(q[j],mass))
            base=lap(base)
        a,b,c=row
        t=add(a,[0]+scale(b,Q(-3,2)),[0,0]+scale(c,Q(9,4)))
        u=add(b,[0]+scale(c,-3))
        if coefficients:
            yield [t,u,c]
            continue
        yield [(v[0],sum(abs(x)*Q(1,R**i) for i,x in enumerate(v) if i))
               for v in (t,u,c)]


def tail():
    # Same normalization, energy bound as airy_bound.tail
    dr=Q(2*300**2,16**14)*Q(16,15)
    p,g,a,b=rows_tail()
    low=lambda t:t[0]-t[1]
    up=lambda t:abs(t[0])+t[1]
    bound=lambda q:max(up(q[0]),up(q[2]))+up(q[1])/2
    pa=low(p[0])-up(p[1])/2-dr-2*(bound(g)+bound(a)+bound(b))
    pc=low(p[2])-up(p[1])/2-dr-2*(bound(g)+bound(a)+bound(b))
    gg=Q(14143,10000)*(bound(g)+bound(b))+dr
    sq=Q(16,100)
    assert pa>0 and pa*pc>=sq**2
    return Q(27,20)*gg**2/sq*(Q(1,R)+Q(22,7*R**2))/(1-Q(3,4*R**2))


@lru_cache(None)
def check():
    import airy_bound
    airy_bound.tail()
    i,j=finite(),tail()
    print("squares, all-position single photon Hellinger squared",
          "core and outer upper",float(i),float(j))
    return i+j


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    print(float(check()))

