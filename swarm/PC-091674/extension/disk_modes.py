"""Interval and rational certificate for all 14 disk coordinates (D11)."""
from fractions import Fraction as Q
from math import factorial as fact, ceil, comb
import folds as f
from camera_witness import sqrt_up
from functools import lru_cache

# Angular component order. Each h>0 stands for a complex pair.
KEY=[(2,0),(1,1),(2,2),(3,1),(3,3),(4,0),(4,2),(4,4)]
PORT=[0,0,0,1,1,2,2,2]
G=[Q(j,10**7) for j in (71000,41800,35600,850,425,258,172,86)]
V=[[Q("0.0023"),0,Q("0.008")],
   [Q("0.00012"),0,Q("0.0007")],
   [Q("0.000005"),0,Q("0.000003"),0,Q("0.000028")]]
NS,N0,NT,N1=[n*10**9 for n in (17,2,5,12)]
MIDDLE=Q(7,10)
BIAS=Q("0.00005")
# Fixed map specified here in 10^-6 units.
W=[[0]*8 for _ in range(8)]
for h,row in enumerate([
        ((3428128,35963),(-13324529,13315050)),
        ((1974078,25910),(-5601812,8420459)),
        ((2424061,25422),(-9423137,12577478)),
        ((2822708,),),((3157800,),)]):
    J=[k for k,v in enumerate(KEY) if v[1]==h]
    for i,j in enumerate(J):
        for a,b in enumerate(J):
            W[j][b]=Q(row[i][a],10**6)
OFFSET=[Q(x,10**6) for x in (-1732048,0,0,0,0,2238336,0,0)]


def calc_z(j):
    # b_j=sqrt(j+1) z_j. First omitted term below 10^-24.
    t=6
    err=Q(1,8**(2*t+2+j)*fact(t+1)*fact(t+2+j))
    assert err<Q(1,10**20)
    return [0]*j+sum(([Q((-1)**i,8**(2*i+j)*fact(i)*fact(i+j+1)),0]
                    for i in range(t+1)),[])[:-1]


Z=[calc_z(j) for j in range(3)]
B=[f.mul(Z[i],Z[j]) for i,j in [(0,1),(1,1),(1,2),(2,2)]]
R=[f.scale(v,1/sum(v)) for v in B]


def rnd(q,k=16):
    return Q(round(q*10**k),10**k)


def rounded(p,k=16):
    q=[rnd(v,k) for v in p]
    while len(q)>1 and q[-1]==0:q.pop()
    return q,f.abscoef(f.sub(p,q))


def maxp(p,n=4):
    q,e=rounded(p,18)
    return f.bernstein(q,Q(0),Q(1),pieces=n)[1]+e


def norm(p,n=4):
    q,e=rounded(p,18)
    l,h=f.bernstein(q,Q(0),Q(1),pieces=n)
    return max(h,-l)+e


def intrinsic():
    radial=[[ -1,0,2],[0,1],[0,0,1],[0,-2,0,3],[0,0,0,1],
            [1,0,-6,0,6],[0,0,-3,0,4],[0,0,0,0,1]]
    loss=[0]
    err=0
    for (j,h),p,row,b in zip(KEY,radial,W,OFFSET):
        c=sqrt_up((j+1)*(2 if h else 1),10**16)
        z=f.sub(f.add([b],f.mix([R[i-1] for i,_ in KEY],row)),f.scale(p,c))
        y,e=rounded(z)
        loss=f.add(loss,f.mul(y,y))
        err+=e+Q(sum(map(abs,p)),10**16)
    sup=sqrt_up(maxp(loss,24))+err
    print("disk radial approximation, bias upper",float(sup))
    assert sup<Q(".017")
    return Q(".017")


def dot(x,y):
    return sum(t*u for t,u in zip(x,y))


@lru_cache(None)
def group(h):
    J=[i for i,v in enumerate(KEY) if v[1]==h]
    X=[R[KEY[i][0]-1] for i in J]
    refs=[MIDDLE,Q(1)] if len(J)==2 else [Q(1)]
    NN=[NT,N1] if len(J)==2 else [N1]
    Zm=[[f.ev(v,r) for r in refs] for v in X]
    U=f.inverse(Zm)
    l=[f.mix(X,row) for row in U]
    return J,refs,NN,U,l


def residual(p,h):
    J,refs,_,_,l=group(h)
    base=[p[0] if h==0 else Q(0)]
    pc=f.sub(p,base)
    return norm(f.sub(pc,f.mix(l,[f.ev(pc,r) for r in refs])),8)


def optics():
    # Validate tolerances using nominal amplitudes with throughput 0.49--0.51
    # and signal-independent offsets. Polynomial products miss <10^-18.
    a=Q(1,20)
    b=Q(24,25)
    c=Q(7,25)
    u=Q(5,13)
    v=Q(12,13)
    p0=f.mul(Z[0],Z[0])
    p1=f.scale(B[1],2)
    p2=f.scale(B[3],3)
    power=[f.add(f.scale(p0,a*a),f.scale(p1,2*b*b)),
           f.add(f.scale(p1,2*c*c),f.scale(p2,3*u*u)),f.scale(p2,3*v*v)]
    m=[power[0],f.scale(B[0],2*a*b*sqrt_up(2)),f.scale(p1,b*b),
       f.scale(B[2],4*c*u*sqrt_up(6)),f.scale(B[2],2*c*u*sqrt_up(6)),
       power[2],f.scale(p2,2*v*v),f.scale(p2,v*v)]
    offs=[Q(".0008"),Q(".00010"),Q(".000004")]
    for t,p,o in zip(V,power,offs):
        assert maxp(f.sub(f.add([o],f.scale(p,Q(".51"))),t)) < -Q(1,10**12)
    for h in range(5):
        J,refs,NN,U,l=group(h)
        assert all(norm(q)<=2 for q in l)
        assert max(map(f.abscoef,U))<20
        M=f.mm([[(f.ev(m[k],t)-(m[k][0] if h==0 else 0))/G[k]
                     for t in refs] for k in J],U)
        for i,row in enumerate(M):
            for j,x in enumerate(row):
                if i==j: assert x*Q(".49")>Q(".941")
                else: assert abs(x)*Q(".51")<Q(".001")
    # Automatic residual test for an arbitrary six-mode instrument with
    # these total rates at zero. Extra shapes are b0^2 and b0*b2.
    for h in (0,2):
        J,*_=group(h)
        for k in J:
            q=V[PORT[k]][0]
            extra=q*residual(p0,0) if h==0 else 0
            extra+=4*sqrt_up(q)*2*residual(f.mul(Z[0],Z[2]),h)
            bound=(extra+Q(1,10**15))/G[k]
            print("disk six-mode residual bound",KEY[k],float(bound))
            assert bound<=BIAS
    assert Q(1,10**15)/min(G)<BIAS


def abs_matrix(m):
    return [[abs(x) for x in row] for row in m]


def root4(x):
    return sqrt_up(sqrt_up(x,10**18),10**18)


def var4(v,j):
    return root4(3*v*v+v*j*j)


def prodv(x,M):
    return [dot(x,y) for y in f.transpose(M)]


def terms(h):
    J,refs,NN,U,l=group(h)
    k=len(J)
    wc=[sqrt_up(sum(row[i]**2 for row in W),10**14) for i in J]
    t=[f.sub([Q(1)],f.add(*l))] if not h else []
    Emax=[]
    E4=[]
    Vals=[]
    fourth=[]
    for i in J:
        p=V[PORT[i]]
        g=G[i]
        Vp=f.scale(p,1/(g*g*NS))
        jump=Q(1,NS)/g
        vv=[f.ev(p,r)/(g*g*n) for r,n in zip(refs,NN)]
        jj=[Q(1,n)/g for n in NN]
        for L,v,j in zip(l+t,vv+([p[0]/(g*g*N0)] if t else []),
                          jj+([Q(1,N0)/g] if t else [])):
            Vp=f.add(Vp,f.scale(f.mul(L,L),v))
            jump=max(jump,j*norm(L))
        Vals.append(Vp)
        v0=maxp(Vp,12)
        fourth.append(var4(v0,jump)+BIAS)
        # Entrywise deviations in raw normalized calibration at each node.
        emax=[10*sqrt_up(v,10**19) for v in vv]
        e4=[var4(v,j) for v,j in zip(vv,jj)]
        args=list(zip(vv,jj))
        if t:
            v=p[0]/(g*g*N0)
            j=Q(1,N0)/g
            emax=f.add(emax,[10*sqrt_up(v,10**19)]*k)
            e4=f.add(e4,[var4(v,j)]*k)
            args.append((v,j))
        for v,j in args:
            assert j*j<=Q(1,500)*v
        Emax.append(prodv(emax,abs_matrix(U)))
        E4.append(prodv(e4,abs_matrix(U)))
    # Comparison inverses for M and empirical M.
    D=[[Q(".94"),-Q(".015")],[-Q(".75"),Q(".94")]] if k==2 else [[Q(".94")]]
    R0=f.inverse(D)
    C=[f.sub(row,err) for row,err in zip(D,Emax)]
    R1=f.inverse(C)
    assert all(C[i][i]>0 for i in range(k))
    assert all(v>=0 for row in R1 for v in row)
    wc0=prodv(wc,R0)
    base=maxp(f.mix(Vals,[x*x for x in wc0]),12)
    bias=BIAS*sum(wc0)
    correction=dot(prodv(prodv(prodv(wc,R1),E4),R0),fourth)
    return R1,base,bias,correction


def check():
    b=intrinsic()
    optics()
    inverse,base,bias,extra=zip(*(terms(h) for h in range(5)))
    root=sqrt_up(sum(base)+(b+sqrt_up(dot(bias,bias)))**2)+sqrt_up(dot(extra,extra))
    # Use 10 sigma absolute for complex X. Bernstein exponent for either
    # part at 10/sqrt(2) stdev, with jump/sd<=1/sqrt(500), exceeds 22.
    assert 25/(1+Q(8,3*22))>22
    assert sum(Q(22**j,fact(j)) for j in range(40))>3*10**9
    fail=Q(4*16,3*10**9)
    risk=root*root+54*fail
    print("disk main variance, extra bias, rms correction, fallback P",
         float(sum(base)),float(sqrt_up(dot(bias,bias))),float(sqrt_up(dot(extra,extra))),float(fail))
    print("disk risk",float(risk),"incident",NS+N0+NT+N1)
    assert risk<Q(".00923") and 110498154573>3*(NS+N0+NT+N1)
    return risk


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    check()

