"""All-position circular camera, Delta=1/4. Exact intervals, standard library."""
from fractions import Fraction as Q
from math import factorial as fact, comb
from folds import add, scale, sub, abscoef, ev

R = 64
d = Q(1,4)
e = Q(9,2500)
# double-check the hard family normalizations in check()
W = 2**164
N = 240                 # Taylor series through degree 2N
H = 64                  # grid cells per unit radius
K = 7                   # Taylor derivatives at the center through K-1


def moments(j):           # of radius to the power 2j
    return (Q(17,32)+Q(5,16*2**j)+Q(5,32)*(j==0),
            (1+e)/4-Q(1,2*2**j)+(1-e)/4*(j==0))


def up(x):
    return -((-x.numerator)//x.denominator)


def core():
    """Coefficient arrays for P and G in z=(r/R)^2. Common denominators."""
    B=32*4*e.denominator*2**N
    P,G=zip(*[(int(B*p),int(B*q)) for p,q in map(moments,range(N+1))])
    assert all(moments(j)==(Q(P[j],B),Q(G[j],B)) for j in range(N+1))
    A=4**N*fact(N+1)**2
    D=A*B*16**N
    rows=[[0]*(N+1) for _ in range(2)]
    for j in range(N+1):
        coeff=(-1)**j*comb(2*j+2,j)*(A//(4**j*fact(j+1)**2))
        for s in range(j+1):
            k=j-s
            v=coeff*comb(j,s)**2*16**(N-s)*R**(2*k)
            rows[0][k]+=v*P[s]
            rows[1][k]+=v*G[s]
    # Derivatives divided by factorial, then by R^t, in powers of r/R.
    return [[[(v*comb(2*k,t)*W)//(D*R**t)
              for k,v in enumerate(row)][::-1] for t in range(K)] for row in rows]


def radius_value(row,x):
    """Enclose P or G through degree 2N on a whole cell centered at x/(2H)."""
    a,b=x*x,(2*H*R)**2
    mid=0
    radius=0
    power=1
    for t in range(K):
        y=0
        for coeff in row[t]:
            y=coeff+(y*a)//b
        if not t:
            mid=y
        else:
            power*=x
            # multiply by (R/r)^t / (2H)^t
            radius+=((abs(y)+2*N+4)*R**t+power-1)//power
    return mid,radius+2*N+4


def finite():
    rows=core()
    span=2*(R+d)
    # errors in Taylor coefficients at a real center, divided by their factorial
    err=sum(Q(2**t,fact(t))*span**(2*N+1-t)/fact(2*N+1-t)/(2*H)**t
            for t in range(K))
    err+=Q(1,H**K*fact(K))
    extra=up(err*W)
    info=0
    ratio=0
    for x in range(1,2*R*H,2):
        p,ep=radius_value(rows[0],x)
        g,eg=radius_value(rows[1],x)
        low=p-ep-extra
        assert low>0
        high=abs(g)+eg+extra
        # sum ceiling-rounded W times each upper bound
        info+=-((-x*high**2)//(4*H**2*low))
        ratio=max(ratio,-((-high*W)//low))
    return Q(info,W),Q(ratio,W)


def deriv(row):
    """Differentiate a f^2 + b ff' + c f'^2. Polynomials in 1/r."""
    a,b,c=row
    def g(p):
        return [0]+[-i*x for i,x in enumerate(p)]
    return [sub(g(a),b),add(g(b),scale(a,2),[0]+scale(b,-3),scale(c,-2)),
            add(g(c),b,[0]+scale(c,-6))]


def lap(row):
    t=deriv(row)
    return [add(a,[0]+b) for a,b in zip(deriv(t),t)]


def tail_rows():
    q=[[Q(1)],[Q(0)],[Q(0)]]
    rows=[[[0],[0],[0]] for _ in range(2)]
    for j in range(7):
        for row,m in zip(rows,moments(j)):
            for i in range(3):
                row[i]=add(row[i],scale(q[i],m*(d*d/4)**j/fact(j)**2))
        q=lap(q)
    for a,b,c in rows:
        # f = r^-3/2 w, f'=r^-3/2 (w' - 1.5 w/r)
        t=add(a,[0]+scale(b,Q(-3,2)),[0,0]+scale(c,Q(9,4)))
        u=add(b,[0]+scale(c,-3))
        yield [(v[0],sum(abs(x)*Q(1,R**i) for i,x in enumerate(v) if i))
               for v in (t,u,c)]


def tail():
    # Bound the energy at R by the same unaveraged amplitude series.
    v=[Q((-1)**i*R**(2*i),4**i*fact(i)*fact(i+1)) for i in range(N+1)]
    f=sum(v)
    fp=sum(x*Q(2*i,R) for i,x in enumerate(v))
    err=max(Q(R**i,fact(i)) for i in (2*N,2*N+1))
    a=abs(f)+err
    b=abs(fp+Q(3,2*R)*f)+2*err
    energy=R**3*(a*a+b*b)/(1-Q(3,4*R))
    # Cauchy tail in the radial average, normalized by E/r^3
    dr=Q(2*300**2,16**14)*Q(16,15)
    p,g=tail_rows()
    lower=lambda t:t[0]-t[1]
    upper=lambda t:abs(t[0])+t[1]
    pa=lower(p[0])-upper(p[1])/2-dr
    pc=lower(p[2])-upper(p[1])/2-dr
    gg=max(upper(g[0]),upper(g[2]))+upper(g[1])/2+dr
    assert pa>=Q(95,100) and pc>=Q(16,1000) and energy<Q(27,10)
    # sqrt(pa*pc) >= sq
    sq=Q(123,1000)
    assert pa*pc>=sq**2
    info=(energy/2*gg**2/sq*(Q(1,R)+Q(22,7*R**2))/(1-Q(3,4*R**2)))
    return info,gg/min(pa,pc)


def check():
    assert moments(0)==(1,0)
    assert max((1+e)*8/17,Q(8,5),(1-e)*8/5)==Q(8,5)
    slope2=5*(6*(moments(2)[1]-moments(1)[1]))**2
    assert slope2==Q(45,16)
    i0,r0=finite()
    i1,r1=tail()
    B=Q(8,5)
    x=(max(r0,r1)/B)**2
    assert x<1
    I=(i0+i1)*(1+x/(7*(1-x)))
    L=(100*slope2-10*B**2)/I
    floor=int(L)
    print("Airy finite and tail information bounds",float(i0),float(i1),
          "max relative",float(max(r0,r1)))
    print("Airy prior information upper",float(I),"camera lower",floor)
    assert L>floor
    return floor


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    check()

