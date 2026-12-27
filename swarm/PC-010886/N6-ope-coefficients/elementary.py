"""Independent small N6 check on the earlier certified rectangle.
Only imports from the Python standard library. Only input is coarse.json.
No tabulated conformal blocks. Scalar overlaps and angular projection
replace the scalar Casimir recurrence throughout this program.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial as fact, comb, lcm, prod, isqrt
from pathlib import Path
import json

L=7
K=14
M=17
CUT=18
BOX=tuple(map(F,('.5095','.526','1.26','1.48')))
LIMITS=tuple(map(F,('.97','1.19','.5','2.4')))
JJ=range(L+1)
IND=[(k-j,j) for k in JJ for j in range(1+k//2)]
ONE=1<<420
SQ=isqrt(2*ONE**2)

def need(condition,why):
    if not condition:raise ArithmeticError(why)

def add(a,b):
    return a[0]+b[0],a[1]+b[1]

def mul(a,b):
    return a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0]

def dot(m,v):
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
    # (1-a)^h (rho((1+a)/2)/rho_*)^(t/2). Use the derivative of log rho.
    p=[(F(1),F(0))]
    for n in range(L):
        s=(F(0),F(0))
        for i in range(n+1):
            s=add(s,mul(p[n-i],(F(0),F(t*comb(2*i,i),2*4**i))))
        p.append(tuple((v-n*u)/(n+1) for v,u in zip(s,p[n])))
    return list(zip(*(conv(r,[(-1)**i*comb(h,i) for i in JJ])[:L+1] for r in zip(*p))))

def sampled(E,J,h):
    # Fourier formula for P_J. Integral spins suffice for interpolation.
    R=[[F(0)]*2 for _ in IND]
    for j in range(J+1):
        c=F(comb(2*j,j)*comb(2*(J-j),J-j),4**J)
        a=powers(E+2*j-J,h)
        b=powers(E-2*j+J,h)
        for k,(m,n) in enumerate(IND):
            x,y=mul(a[m],b[n])
            R[k][0]+=c*x
            R[k][1]+=c*y
    return [q for r in R for q in r]

@lru_cache(None)
def master():
    rows=[sampled(*v) for v in product(JJ,repeat=3)]
    den=lcm(*(x.denominator for r in rows for x in r))
    data={k:[int(x*den) for x in v] for k,v in zip(product(JJ,repeat=3),rows)}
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
            lo=3 if j==0 else (5 if sector==0 and j==2 else j+1)
            # Fix the spin and compactify the half-line in energy.
            proj=[[j**b if a==p else 0 for a,b in fixed] for p in JJ]
            count+=certify(multiply(control(L,lo,None,1),multiply(proj,values)))
        # E = CUT + 1/2 + R, J = CUT + s R. Clear 2^L.
        for k in JJ:
            def coefficient(a,b,i):
                if i>b or k-i>a:return 0
                return (comb(a,k-i)*(2*CUT+1)**(a-k+i)*2**(L-a+k-i)*
                        comb(b,i)*CUT**(b-i))
            proj=[[coefficient(a,b,i) for a,b in fixed] for i in range(k+1)]
            count+=certify(multiply(control(k,0,1,1),multiply(proj,values)))
    return count

def load():
    data=json.loads(Path(__file__).with_name('coarse.json').read_text())
    need(data['params']==[L,K,M,0,0,CUT] and tuple(map(F,data['box']))==BOX and
         tuple(map(F,data['bounds']))==LIMITS,'wrong data')
    return data['certs']

# Scalar overlaps. A common multiplier is used on all projections.
def proj(m,j):
    if j>m or (m-j)%2:return F(0)
    return F((2*j+1)*fact(m),prod(range(m-j,0,-2))*prod(range(m+j+1,0,-2)))

C=lcm(*((proj(m,j)/fact(n)).denominator
        for n in range(M+1) for m in range(n+1) for j in range(m+1)))
ODD=lcm(*range(1,2*M+2,2))
SCALE=ODD*C*C
PROJ={(n,j):[int(C*proj(m,j)/fact(n)) for m in range(n+1)]
      for n in range(M+1) for j in range(n%2,n+1,2)}

def overlap(D,d,k):
    """C times each angular projection of the OPE on scalar descendants."""
    v=[[1]]
    for n in range(1,k+1):
        # v[n] equals n! times the coefficient polynomial, in increasing eta powers.
        t=[0]*(n+1)
        def inc(m,s,f):
            if n>=m:
                for j,y in enumerate(v[n-m]):t[j+s]+=f*y
        inc(1,1,2*d)
        z=(D+n-2)*(n-1)
        inc(2,2,4*z)
        inc(2,0,-2*z)
        inc(3,1,-2*d*(n-1)*(n-2))
        inc(4,0,-(2*D+n-4)*(n-1)*(n-2)*(n-3))
        v.append(t)
    return {(n,j):dot(v[n],PROJ[n,j]) for n in range(k+1) for j in range(n%2,n+1,2)}

def Q(D,k):
    return prod(2*D+2*i for i in range(k))*prod(2*D-1+2*i for i in range(k//2))

@lru_cache(None)
def inverse_norm(D,k):
    # ODD times Q(D,k) divided by [(r^n P_j)](1-2r eta+r^2)^(-D).
    A={}
    for n in range(k+1):
        for j in range(n%2,n+1,2):
            a=(n+j)//2
            b=(n-j)//2
            A[n,j]=((ODD//(2*j+1))*fact(b)*prod(3+2*i for i in range(a))*2**b
                    *prod(2*D+2*i for i in range(a,k))
                    *prod(2*D-1+2*i for i in range(b,k//2)))
    return A

def audit_norm():
    # Norm formula is a polynomial identity of degree n. Check it exactly.
    for D in range(1,M+2):
        T=overlap(D,D,M)
        for nj,q in inverse_norm(D,M).items():
            need(T[nj]*q==C*ODD*Q(D,M),'norm formula')
    # Descendant overlap at n=1 is 2d and the norm coefficient is 2D.
    for d in range(-2,3):
        p=overlap(3,d,1)
        need(p[0,0]==C and p[1,1]==2*d*C,'level one')
    print('PASS scalar norm identity and level one')

@lru_cache(None)
def tensor():
    """Exact stress block through level K from ordinary polynomials in eta.
    Uses no common-denominator ansatz for the level recurrence.
    """
    leg=[[F(1)],[F(0),F(1)]]
    T=[[F(1)],[F(0),F(1)]]
    U=[[F(1)],[F(0),F(2)]]
    for n in range(1,K+2):
        leg.append([((2*n+1)*v-n*u)/(n+1)
                    for v,u in zip([F(0)]+leg[-1],leg[-2]+[F(0)]*2)])
        for W in T,U:
            W.append([2*v-u for v,u in zip([F(0)]+W[-1],W[-2]+[F(0)]*2)])
    vals={(0,2):F(1)}
    H={0:leg[2]}
    for n in range(2,K+1,2):
        out=[F(0)]*(n+3)
        for k in range(2,n+1,2):
            p=H[n-k]
            t=T[k].copy();t[0]+=F(1,2)
            radial=conv(p,t)
            angular=conv(conv([j*p[j] for j in range(1,len(p))],U[k-1]),[1,0,-1])
            for i,(u,v) in enumerate(zip(radial,angular)):
                out[i]+=4*((3+n-k)*u-v)
        H[n]=[F(0)]*(n+3)
        for j in range(0,n+3,2):
            scale=(3+n)*n+j*(j+1)-6
            a=sum(v*proj(m,j) for m,v in enumerate(out))/scale
            need(a>=0,'stress norm')
            vals[n,j]=a
            for m,v in enumerate(leg[j]):H[n][m]+=v*a
    den=lcm(*(v.denominator for v in vals.values()))
    return {key:int(den*v) for key,v in vals.items()}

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

def trace(w,v,d):
    # Return a pair of polynomials in 2h, scaled uniformly by 2^L.
    legs=[(state_leg(w,d+n,j,n),a) for (n,j),a in v.items() if a]
    return [[sum(a*f[t][k] for f,a in legs) for k in JJ] for t in range(2)]

def value(p,z):
    y=0
    for u in reversed(p):y=y*z+u
    return y

def grid(w,single):
    def identity(x,y):
        return [sum(value(r[t],z) for r,z in zip(I,[2*x,x+y,2*y])) for t in range(2)]
    def ward(x,y):
        return [sum(value(r[t],z)*b for r,z,b in zip(T,[2*x,x+y,2*y],[x*x,x*y,y*y]))
                for t in range(2)]
    I=[trace(r,{(0,0):SCALE},0) for r in w[:3]]
    T=[trace(r,tensor(),3) for r in w[:3]]
    def ev(y):
        p=overlap(y,0,K)
        A={nj:q*p[nj]**2 for nj,q in inverse_norm(y,K).items()}
        return [trace(r,A,y) for r in w[:3]]
    def odd(x,y,sigma):
        p=overlap(x,y-x,M)
        z=x+y
        r=[0,0]
        for nj,P,q in sigma:
            t=q*p[nj]**2
            for i in range(2):r[i]+=t*value(P[i],z)
        return r

    # Interpolate on the same integer grid in each coordinate.
    N=M+M//2+M+L
    if single:N=K+K//2+K+L
    V=range(1,N+2)
    A={y:ev(y) for y in V}
    for x in V:
        if not single:
            S=[(nj,state_leg(w[3+(nj[1]%2)],x+nj[0],nj[1],nj[0]),q)
               for nj,q in inverse_norm(x,M).items()]
        row=[]
        for y in V:
            t=identity(x,y)+ward(x,y)
            for r,z in zip(A[y],(2*x,x+y,2*y)):
                t.extend(value(p,z) for p in r)
            t+=([0,0] if single else odd(x,y,S))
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


def qpoly(k):
    r=[1]
    for c in [2*i for i in range(k)]+[2*i-1 for i in range(k//2)]:
        r=conv(r,[c,2])
    return tuple(r)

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
    I,i,T,t,A,a,B,b,G,g,O,o=coefficients(list(grid(w,single)))
    den,F0,F1=exps()
    Qx=(qpoly(M),)
    Qy=(qpoly(K),)
    Expo=F0,F1
    n=66
    one=((1,),)
    W=bracket(T,t,one,one,9)
    need(min(v for v,u in W)>=0,'T contraction')
    Identity=bracket(I,i,Qx,Qy,n)
    X=bracket(A,a,Qx,Expo,n)
    if single:
        for (x,_),(p,_) in zip(X,Identity):
            need((p>0 and 10000*den*p+97**2*x>0) if mode=='slo' else
                 (x>=0 and 10000*den*p+119**2*x>0),mode)
    else:
        Y=bracket(B,b,Qx,Expo,n)
        Z=bracket(G,g,Qx,Expo,n)
        U=bracket(O,o,Expo,Qy,n)
        h=50 if mode=='elo' else 240
        for (x,_),(y,v),(z,r),(u,_),(p,_) in zip(X,Y,Z,U,Identity):
            need(positive(x+u,h*y,10000*den*p+h*h*z,97,119),mode+' boundary')
            need(z>=0,'convexity in u')
            for s in (97,119):
                need((s*v+2*h*r<=0) if mode=='elo' else (s*y+2*h*z>=0),mode+' slope')
    return len(W),len(X)

def main():
    data=load()
    audit_norm()
    for mode in ('slo','sup','elo','eup'):
        w=polynomials(data[mode])
        n=states(w,mode in ('slo','sup'))
        print('PASS states',mode,n,'leaves',flush=True)
        print('PASS isolated',mode,isolated(w,mode),'controls',flush=True)
    print('PASS independent small check on',*BOX)
    print('0.97 < lambda_sse < 1.19     0.5 < lambda_eee < 2.4')

if __name__=='__main__':main()
