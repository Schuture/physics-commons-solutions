"""Alternative N6 proof on the #6652 rectangle with only scalar levels 0,1,2.
The only non-scalar block input is the leading stress tensor state.
Only Python's standard library and level2.json are required.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial as fact, comb, isqrt
from pathlib import Path
import json

L=11
CUT=4
BOX=tuple(map(F,('.5095','.526','1.26','1.48')))
LIMITS=(963, 1197, 395, 2820)  # in thousandths
JJ=range(L+1)
IND=[(k-j,j) for k in JJ for j in range(1+k//2)]
ONE=1<<420
SQ=isqrt(2*ONE**2)

def need(condition,why):
    if not condition:raise ArithmeticError(why)

def mul(a,b):
    return a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0]

def dot(m,v):
    need(len(m)==len(v),"dot product length")
    return sum(a*b for a,b in zip(m,v))

def multiply(A,B):
    need(len(A[0])==len(B),'matrix shape')
    Bt=list(zip(*B))
    return [[dot(r,c) for c in Bt] for r in A]

def conv(p,q):
    v=[0]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q):v[i+j]+=a*b
    return v

@lru_cache(None)
def interpolation(n,start):
    # Inverse Vandermonde at start,...,start+n times n!
    rows=[]
    for i in range(n+1):
        v=[(-1)**(n-i)*comb(n,i)]
        for j in range(n+1):
            if j!=i:v=conv(v,[-start-j,1])
        rows.append(v)
    return list(zip(*rows))

@lru_cache(None)
def control(n,left,right,den):
    # Convert the power basis to degree-n controls, scaled by den^n n!.
    # right=None means left + 6u/(1-u), cleared by (1-u)^n.
    a=left*den
    need(int(a)==a,'left endpoint scale')
    a=int(a)
    if right is None:
        return [[den**(n-j)*comb(j,i)*a**(j-i)*(6*den)**i*(fact(n)//comb(n,i))
                 if j>=i else 0 for j in range(n+1)] for i in range(n+1)]
    b=(right-left)*den
    need(int(b)==b,'width scale')
    b=int(b)
    return [[den**(n-j)*sum(comb(j,k)*comb(i,k)*b**k*a**(j-k)*(fact(n)//comb(n,k))
                            for k in range(min(i,j)+1))
             for j in range(n+1)] for i in range(n+1)]

@lru_cache(None)
def powers(t,h):
    # Integer coefficients with the factor n! 8^n on the nth coefficient.
    p=[(1,0)]
    for n in range(L):
        a,b=[sum(2**i*comb(2*i,i)*(fact(n)//fact(n-i))*p[n-i][k]
                 for i in range(n+1)) for k in (0,1)]
        p.append((8*t*b-8*n*p[n][0],4*t*a-8*n*p[n][1]))
    # Incorporate (1-a)^h and give all coefficients scale L! 8^L.
    return [tuple(sum((-1)**j*comb(h,j)*8**(L-n+j)*(fact(L)//fact(n-j))*p[n-j][k]
                      for j in range(n+1)) for k in (0,1)) for n in JJ]

def sampled(E,J,h):
    # Fourier formula for P_J. Integral spins suffice for interpolation.
    R=[[0]*2 for _ in IND]
    for j in range(J+1):
        c=comb(2*j,j)*comb(2*(J-j),J-j)*4**(L-J)
        a=powers(E+2*j-J,h)
        b=powers(E-2*j+J,h)
        for k,(m,n) in enumerate(IND):
            x,y=mul(a[m],b[n])
            R[k][0]+=c*x
            R[k][1]+=c*y
    return [q for r in R for q in r]

@lru_cache(None)
def master():
    data={k:sampled(*k) for k in product(JJ,repeat=3)}
    for _ in range(3):
        data={(i,j,k):r for i,j in product(JJ,repeat=2)
              for k,r in enumerate(multiply(interpolation(L,0),[data[z,i,j] for z in JJ]))}
    for k,r in data.items():
        if sum(k)>L:need(not any(r),'total degree of jets')
    return {k:r for k,r in data.items() if sum(k)<=L}

def polynomials(cols):
    # W(E,J,h) in powers, with common positive multiplier for all channels.
    need(len(cols)==4 and all(len(v)==len(IND) and all(type(a)==int for a in v)
                              for v in cols),'coefficient dimensions')
    A,B,C,Z=cols
    need(all(x==0 for r in (A,B,Z) for x,t in zip(r,IND) if sum(t)%2==0),
         'crossing difference parity')
    p=[(-1)**(sum(t)+1)*x for x,t in zip(C,IND)]
    vecs=A,C,B,[x+y for x,y in zip(p,Z)],[x-y for x,y in zip(p,Z)]
    return [{k:(dot(r[::2],v),dot(r[1::2],v)) for k,r in master().items()} for v in vecs]

def dyadic(a,b):
    t=ONE*a+SQ*b
    return t+min(0,b),t+max(0,b)

def hull(row):
    if len(row)==2*(L+1):return min(row)>=0
    m=2*(L+1)
    need(len(row)==3*m,'matrix controls')
    a=min(row[:m])
    c=min(row[2*m:])
    b=max(map(abs,row[m:2*m]))
    return a>=0 and c>=0 and b*b<=4*a*c

def certify(rows,depth=0):
    if all(map(hull,rows)):return 1
    need(depth<24 and hull(rows[0]) and hull(rows[-1]),'state hull')
    n=len(rows)-1
    def half(r):
        return [[(x+y) for x,y in zip(u,v)] for u,v in zip(r,r[1:])]
    a=[];b=[]
    for i in range(n+1):
        a.append([x<<(n-i) for x in rows[0]])
        b.append([x<<(n-i) for x in rows[-1]])
        rows=half(rows)
    return certify(a,depth+1)+certify(b[::-1],depth+1)

def states(w,identical):
    # For E,J >= 0 make lower/upper control pairs in the external leg.
    x,y,c,d=BOX
    h=(x+c)/2,(y+d)/2
    legs=[(x,y),h,(c,d),h,h]
    fixed={}
    for a in JJ:
        for b in range(L+1-a):
            rows=[]
            for poly,ab in zip(w,legs):
                V=[poly.get((a,b,i),(0,0)) for i in JJ]
                entries=multiply(control(L,*ab,8000),V)
                rows.append([q for xy in entries for q in dyadic(*xy)])
            fixed[a,b]=[rows[0]+rows[1]+rows[2],rows[3],rows[4]]
    count=0
    for sector in range(1 if identical else 3):
        values=[fixed[k][sector] for k in fixed]
        first=max(sector-1,0)
        for j in range(first,CUT,2):
            lo=(3,2,5,4)[j] if sector==0 else (3,2,3,F(7,2))[j]
            # Fix the spin and compactify the half-line in energy.
            proj=[[j**b if a==p else 0 for a,b in fixed] for p in JJ]
            count+=certify(multiply(control(L,lo,None,2),multiply(proj,values)))
        # E = CUT + 1/2 + R, J = CUT + s R. Clear 2^L.
        for k in JJ:
            def coefficient(a,b,i):
                if i>b or k-i>a:return 0
                return (comb(a,k-i)*(2*CUT+1)**(a-k+i)*2**(L-a+k-i)*
                        comb(b,i)*CUT**(b-i))
            proj=[[coefficient(a,b,i) for a,b in fixed] for i in range(k+1)]
            count+=certify(multiply(control(k,0,1,1),multiply(proj,values)))
    return count

@lru_cache(None)
def radius(n):
    return (1,0) if n==0 else mul((3,-2),radius(n-1))

def state_leg(w,E,J,n):
    g=[[0]*(L+1) for _ in range(2)]
    for (a,b,k),t in w.items():
        s=E**a * J**b * 2**(L-k)
        g[0][k]+=s*t[0]
        g[1][k]+=s*t[1]
    return list(zip(*(mul(radius(n),p) for p in zip(*g))))

def value(p,z):
    y=0
    for u in reversed(p):y=y*z+u
    return y


def scalar(D,z):
    # Numerators after multiplication by 3D(2D-1)(D+1), z=d^2.
    return {(0,0):3*D*(2*D-1)*(D+1), (1,1):6*z*(2*D-1)*(D+1),
            (2,0):(D-2*z)**2*(D+1), (2,2):4*(D+z)**2*(2*D-1)}

def grid(w):
    # Use integer nodes to recover the numerator polynomials.
    I=[state_leg(r,0,0,0) for r in w[:3]]
    T=[state_leg(r,3,2,0) for r in w[:3]]
    V=range(1,L+7)
    E={y:[[state_leg(r,y+n,j,n) for n,j in scalar(y,0)] for r in w[:3]] for y in V}
    for x in V:
        W=[state_leg(w[3+j%2],x+n,j,n) for n,j in scalar(x,0)]
        row=[]
        for y in V:
            h=(2*x,x+y,2*y)
            t=[sum(value(p[k],u) for p,u in zip(I,h)) for k in range(2)]
            t+=[sum(c*value(p[k],u) for p,u,c in zip(T,h,(x*x,x*y,y*y))) for k in range(2)]
            for i,(series,u) in enumerate(zip(E[y]+[W],h+(x+y,))):
                weights=scalar(x,(x-y)**2) if i==3 else scalar(y,0)
                t+=[sum(c*value(p[k],u) for p,c in zip(series,weights.values())) for k in range(2)]
            row.append(t)
        yield row

def coefficients(g):
    # Apply the inverse Vandermonde independently to each grid axis.
    N=len(g)
    H=interpolation(N-1,1)
    for _ in range(2):
        g=[multiply(H,t) for t in zip(*g)]
    # Common scale ((N-1)!)^2. Remove certified zero rows/columns.
    def extract(index):
        p=[[v[index] for v in r] for r in g]
        for _ in range(2):
            while len(p)>1 and not any(p[-1]):p.pop()
            p=list(zip(*p))
        return p
    return [extract(i) for i in range(12)]


@lru_cache(None)
def exps():
    # Positive c=4(3-2 sqrt(2)), z=(1-c)/(1+c), w=-log c.
    c0=12-F(8*(SQ+1),ONE)
    c1=12-F(8*SQ,ONE)
    need(0<c0<c1<1,'log range')
    def z(c):return (1-c)/(1+c)
    def first(t):return sum(2*t**j/j for j in range(1,40,2))
    s=1<<64
    a=first(z(c1))
    t=z(c0)
    b=first(t)+2*t**41/(41*(1-t*t))
    lo=a*s//1
    hi=-((-b*s)//1)
    need(0<lo<=hi<s,'log enclosure')
    den=s**17*fact(17)
    def exp(m,n):
        return tuple((-m)**k*s**(17-k)*(fact(17)//fact(k)) for k in range(n+1))
    return den,exp(hi,17),exp(lo,16)

@lru_cache(None)
def conversion(n,x,y,power,factor):
    # Controls in one variable after multiplication by a known polynomial.
    need(power+len(factor)-1<=n+1,'insufficient interpolation degree')
    W=control(n,x,y,8000)
    return [[dot(r[k:k+len(factor)],factor) for k in range(power)] for r in W]

def lift(p,fx,fy,n):
    a,b,c,d=BOX
    A=conversion(n,a,b,len(p),fx)
    B=conversion(n,c,d,len(p[0]),fy)
    t=multiply(A,p)
    columns=multiply(B,list(zip(*t)))
    return [v for r in columns for v in r]

def bracket(A,B,X,Y,n):
    rows=[list(map(dyadic,lift(A,x,y,n),lift(B,x,y,n))) for x in X for y in Y]
    return [(min(p[0] for p in r),max(p[1] for p in r)) for r in zip(*rows)]

def positive(a,b,c,left,right):
    # Positive at the two endpoints and at any interior minimum.
    values=[c+x*(b+x*a) for x in (left,right)]
    if a>0 and 2*a*left < -b < 2*a*right:
        values.append(4*a*c-b*b)
    return min(values)>0

def isolated(w,mode):
    single=mode in ('slo','sup')
    if single:
        need(all(all(a==b==0 for a,b in r.values()) for r in w[1:]),'single equation')
    I,i,T,t,A,a,B,b,G,g,O,o=coefficients(list(grid(w)))
    den,F0,F1=exps()
    Qx=Qy=((0,-3,3,6),)
    al,au,bl,bu=LIMITS
    Expo=F0,F1
    n=L+5+17
    one=((1,),)
    W=bracket(T,t,one,one,L+2)
    need(min(v for v,u in W)>=0,'T contraction')
    Identity=bracket(I,i,Qx,Qy,n)
    X=bracket(A,a,Qx,Expo,n)
    if single:
        for (x,_),(p,_) in zip(X,Identity):
            need((p>0 and 10**6*den*p+al**2*x>0) if mode=='slo' else
                 (x>=0 and 10**6*den*p+au**2*x>0),mode)
    else:
        Y=bracket(B,b,Qx,Expo,n)
        Z=bracket(G,g,Qx,Expo,n)
        U=bracket(O,o,Expo,Qy,n)
        h=bl if mode=='elo' else bu
        for (x,_),(y,v),(z,r),(u,_),(p,_) in zip(X,Y,Z,U,Identity):
            need(positive(x+u,h*y,10**6*den*p+h*h*z,al,au),mode+' boundary')
            need(z>=0,'convexity in u')
            for s in (al,au):
                need((s*v+2*h*r<=0) if mode=='elo' else (s*y+2*h*z>=0),mode+' slope')
    return len(W),len(X)


def verify(data):
    need(tuple(data['limits'])==LIMITS and tuple(map(F,data['box']))==BOX,'wrong data')
    for m in ('slo','sup','elo','eup'):
        w=polynomials(data[m])
        leaves=states(w,m in ('slo','sup'))
        print('PASS state tests',m,leaves,'leaves',flush=True)
        print('PASS isolated signs',m,isolated(w,m),flush=True)
    print('PASS endpoints in thousandths',*LIMITS)

if __name__=='__main__':
    verify(json.loads(Path(__file__).with_name('level2.json').read_text()))
