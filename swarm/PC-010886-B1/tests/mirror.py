"""Rational certificate of the shifted-plane inequality at 1.4999983 <= p < 1.5.
All estimates used for the contradiction are directed bounds."""
from fractions import Fraction as Q
from math import isqrt
if not __debug__:raise RuntimeError("assertions required")
S=10**16
N=2000
D=Q(17,10**7)
T=16
# Weights on the log-radius grid in thousandths.
Z=[(-840,560),(-1056,331),(-1271,109)]
P=list(zip([43,53,65,81,100,123,152,187,232,286,353,436,539,666,822,1016,1255,1550],
           [3,25,30,30,29,28,26,24,22,20,18,16,13,11,9,6,5,4]))
assert all(x<0 for x,a in Z) and all(x>0 for x,a in P)
assert all(a>0 and abs(t)<=1550 for t,a in Z+P)
assert max(sum(v for t,v in A) for A in [Z,P])<=1000
Z=[(t*(N//1000),v) for t,v in Z]
P=[(t*(N//1000),v) for t,v in P]
assert N%1000==0
def ceil(a,b):return -((-a)//b)
def root(x):return isqrt(x*S)
def sqrtup(x):
    return Q(1+isqrt(x.numerator*S*S//x.denominator),S)
# Integer brackets on r_t = exp(-t/2), using a rational bracket for the step.
E=max(abs(x) for x,v in P+Z)+T*N
h=Q(1,2*N)
rlo=[S];rhi=[S]
lo=1-h+h*h/2-h**3/6
hi=lo+h**4/24
for i in range(E):
    rlo.append(rlo[-1]*lo.numerator//lo.denominator)
    rhi.append(min(S,ceil(rhi[-1]*hi.numerator,hi.denominator)))
# K(t)=2 r_t^(3/2)/(sqrt(1+r_t^2)+sqrt(1-r_t^2)).
def bounds(i):
    l,u=rlo[i],rhi[i]
    dmax=isqrt(S*S+u*u)+isqrt(S*S-l*l)+2
    dmin=isqrt(S*S+l*l)+isqrt(S*S-u*u)
    return 2*l*root(l)//dmax,ceil(2*u*(root(u)+1),dmin)
tab=[bounds(j) for j in range(E+1)]
H=[a[1] for a in tab]
# log kernel bounds at shifted points, including nonzero delta.
def lower(t):return Q(tab[abs(t)][0],S)-2*D
def upper(t):
    assert abs(t)<=4*N
    return Q(H[abs(t)],S)*Q(100001,100000)
def inner(A,B,K):
    return sum(a*b*K(i-j) for i,a in A for j,b in B)/10**6
def row(t,A):
    return sum(a*upper(t-i) for i,a in A)/1000
# Integral on [-T,T] with maximum K on each grid cell.
def integrals():
    out=[[0,0] for _ in P]
    def km(s):return H[min(abs(s),abs(s+1))]
    for v in range(-T*N,T*N):
        hp=[km(v-i) for i,a in P]
        x=sum(a*km(v-i) for i,a in Z)**3
        y=sum(a*b for (i,a),b in zip(P,hp))**3
        for w,c in zip(out,hp):
            w[0]+=c*x
            w[1]+=c*y
    return [[Q(q,10**9*S**4*N)+Q(1,10**12) for q in u] for u in out]
def esc(t):
    # 2*sinh(t) >= 2t + t^3/3 + t^5/60.
    x=Q(t,N)
    y=2*x+x**3/3+x**5/60
    return Q(200002,100000)*sqrtup(1/y**3)
def main():
    C=lower(0)
    z=row(0,Z)
    val=inner(Z,[(-t,a) for t,a in Z],lower)-2*z*z/C
    val+=2*inner(Z,P,lower)-inner(P,P,upper)
    I=integrals()
    gap=Q(0)
    assert all(i>=0 for pair in I for i in pair)
    for (t,b),(i,j) in zip(P,I):
        factor=esc(t)*12*D*Q(1001,1000)
        u,w=row(t,Z),row(t,P)
        h=u
        for _ in range(12):
            h=min(u,sqrtup(sqrtup(factor*min(u,h+w/2)*i)+sqrtup(factor*w*j)/3))
        gap+=2*b*h/1000
    print('delta',D,'grid',N,'cutoff',T,'coefficients',len(Z),len(P))
    print('main term lower times 10^9, rounded down',int(10**9*val))
    print('error upper times 10^9, rounded up',int(10**9*gap)+1)
    print('slack lower times 10^9, rounded down',int((val-gap)*10**9))
    assert val>gap>0
    print('Strict contradiction passed.')
if __name__=='__main__':main()
