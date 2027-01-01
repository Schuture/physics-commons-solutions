"""Full Airy camera bound for two clicks in the same laser pulse, D12.
Rational intervals. Omit (-1)^h on all harmonics, a common half-turn.
"""
from math import comb, factorial as fact
from fractions import Fraction as Q
from functools import lru_cache
from airy_bound import N, W, H, R, d, K, up, tail as verify_energy
from square_bound import rows_tail

DEG=9
S=100            # discretize lower endpoint of F2/F0
M=10**7          # discretize F1/F0, F2/F0, ...
P=10**18         # round the integrals of the squares


def core():
    A=4**N*fact(N+1)**2
    D=A*16**N
    rows=[[0]*(N+1) for _ in range(DEG+1)]
    for j in range(N+1):
        coeff=(-1)**j*comb(2*j+2,j)*(A//(4**j*fact(j+1)**2))
        for h in range(DEG+1):
            for a in range(h,j+1):
                k=2*(j-a)+h
                v=coeff*comb(j,a)*comb(j,a-h)*4**(2*N-2*a+h)*R**k
                rows[h][k//2]+=v
    return [[[(v*comb(2*k+h%2,t)*W)//(D*R**t)
              for k,v in enumerate(row)][::-1] for t in range(K)]
            for h,row in enumerate(rows)]


def cell(row,x,odd):
    a,b=x*x,(2*H*R)**2
    v=[]
    err=0
    for t in range(K):
        y=0
        for c in row[t]:
            y=c+y*a//b
        mult,den=R**t,x**t
        if odd:
            mult*=x
            den*=2*H*R
        v.append(y*mult//den)
        err+=1+((2*N+4)*mult+den-1)//den
    return v,err


def floor(a,b):
    return a//b


def ceil(a,b):
    return -((-a)//b)


def box(data):
    """F_h = polynomial in normalized displacement, plus uniform error.
    Use cancellation for ratios. data contains harmonics 0..5 and residual."""
    A,E=data[0]
    a=A[0]
    lo=a-E-sum(map(abs,A[1:]))
    assert lo>0
    bounds=[]
    for B,e in data[1:]:
        b=B[0]
        dr=sum(abs(a*v-b*u) for u,v in zip(A,B))+a*e+abs(b)*E
        bounds.append((floor(M*(b*lo-dr),a*lo),ceil(M*(b*lo+dr),a*lo)))
    return lo,bounds


def register(groups,data):
    lo,bounds=box(data)
    v,u,w,z,y,re=[max(-a,b) for a,b in bounds]
    i=floor(bounds[1][0]*S,M)
    arr,tot=groups.setdefault(i,([0,i*M//S]+[0]*4,[0]*8))
    for j,x in enumerate([v,bounds[1][1],w,z,y,re]):
        arr[j]=max(arr[j],x)
    return lo,tot


def finite(groups):
    rows=core()
    span=2*(R+d)
    extra=up(W*(sum(Q(2**t,fact(t))*span**(2*N+1-t)/fact(2*N+1-t)/(2*H)**t
                     for t in range(K))+Q(1,H**K*fact(K))))
    rest=up(W*4*d**(DEG+1)/fact(DEG+1))
    for x in range(1,2*R*H,2):
        data=[]
        t=[]
        for h,row in enumerate(rows):
            v,e=cell(row,x,h%2)
            data.append((v,e+extra))
            t.append(sum(map(abs,v))+e+extra)
        rem=2*sum(t[6:])+rest
        lo,tot=register(groups,data[:6]+[([0],rem)])
        # integrals, aggregated by residue class modulo eight
        for i in range(8):
            hi=sum(t[abs(k)]**2 for k in range(-5,6) if k%8==i)+rem**2
            tot[i]+=ceil(P*x*hi,4*H*H*lo*W)


def outer(groups):
    verify_energy()
    dr=Q(2*300**2,16**14)*Q(16,15)
    rows=list(rows_tail(range(14),13))
    def high(v):
        return abs(v[0])+v[1]
    def low(v):
        return v[0]-v[1]
    a,b,c=rows[0]
    assert low(a)-high(b)/2-dr>=Q(96,100)
    assert low(c)-high(b)/2-dr>=Q(29,1000)
    sq=Q(16,100)
    assert sq**2<=Q(96,100)*Q(29,1000)
    def upper(row):
        return max(high(row[0]),high(row[2]))+high(row[1])/2
    t=[upper(row)+dr for row in rows]
    rem=2*sum(map(upper,rows[6:]))+12*dr
    # Enclose all angles by homogeneous coordinates (1,x) or (x,1).
    # t -> midpoint + t/(2*grid) on [-1,1].
    grid=512
    B=2*grid
    A=10**25
    e0=up(A*dr)
    coeff=[[(int(A*u),up(A*v)+1) for u,v in row] for row in rows[:6]]
    for reverse in (False,True):
        for k in range(1-B,B,2):
            data=[]
            for row in coeff:
                (a,ea),(b,eb),(c,ec)=row[::-1] if reverse else row
                m=abs(k)+1
                err=ea*B**2+eb*B*m+ec*m*m+e0*(B**2+m*m)
                data.append(([a*B*B+b*B*k+c*k*k,b*B+2*c*k,c],err))
            register(groups,data+[([0],up(A*rem)*(B*B+(abs(k)+1)**2))])
    factor=Q(27,20)/sq*(Q(1,R)+Q(22,7*R**2))/(1-Q(3,4*R**2))
    return [up(P*factor*(sum(t[abs(k)]**2 for k in range(-5,6) if k%8==i)+rem**2))
            for i in range(8)]


def lower(i,b,j,c):
    v,u,g,h,k,e=b
    w,y,f,n,l,a=c
    # harmonic indices with sum divisible by eight other than (0,0), (1,-1), (2,-2)
    subtract=2*(g*f+h*n+k*l+g*l+h*n+k*f)+M*(e+a)+5*e*a
    # convex quadratic in t = |cos(theta-phi)|
    def min_quad(z):
        if 4*z<=v*w:
            return M*M-2*v*w+2*z
        return M*M-2*z-ceil((v*w)**2,4*z)
    return min(min_quad(x*t) for x in (i*M//S,u)
               for t in (j*M//S,y))-subtract


def inner(x,y):
    return sum(x[k]*y[(4-k)%8] for k in range(8))


def aggregate(groups,t):
    m=M*M
    core=0
    ints=[0]*8
    for i,(b,X) in groups.items():
        ints=[x+y for x,y in zip(X,ints)]
        for j,(c,Y) in groups.items():
            p=lower(i,b,j,c)
            if p<m:
                m=p
                arg=i,j,b,c
            if p>0:
                core+=ceil(2*inner(X,Y)*M*M,P*p)
    print("pulse bins",len(groups),"min lower",m/(M*M),arg[:2])
    if m<=0:
        print(arg)
        raise ArithmeticError
    tail=ceil(2*(2*inner(ints,t)+inner(t,t))*M*M,P*m)
    print("pulse H2 squared upper, core and outer",core/P,tail/P)
    return Q(core+tail,P)


@lru_cache(None)
def check():
    assert M%S==0
    groups={}
    finite(groups)
    t=outer(groups)
    return aggregate(groups,t)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    print(float(check()))

