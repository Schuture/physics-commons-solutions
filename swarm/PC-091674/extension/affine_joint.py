"""Two-click extension for a shared linear steering error. Rational bounds."""
from fractions import Fraction as Q
from math import isqrt, factorial as f
from functools import lru_cache
from pulse_bound import lower, box, M, S, ceil
from affine_bound import R, W, H, d, cells, tail_row, factors, ceilroot, up
from airy_bound import tail as verify_energy
from camera_witness import sqrt_up

P=10**30
DEN=10**12
A=10**25
INDEX=[(k,h) for k in range(14) for h in range(k%2,k+1,2)]
NUM=len(INDEX)


def register(groups,data,rest):
    """For one radial cell, enter nominal ratios and return the table of integrals."""
    n=len(data[0][0])
    combined=[[[0]*n,rest] for _ in range(6)]
    residual=12*rest
    tops=[]
    for (k,h),(u,e) in zip(INDEX,data):
        hi=sum(map(abs,u))+e
        tops.append(hi)
        if h<=5:
            for j,a in enumerate(u):
                combined[h][0][j]+=a
            combined[h][1]+=e
        else:
            residual+=2*hi
    lo,bounds=box(combined+[([0],residual)])
    v,u,w,z,y,re=[max(-a,b) for a,b in bounds]
    assert re*1000<M  # truncated intensity discrepancy
    i=bounds[1][0]*S//M
    arr,tot=groups.setdefault(i,([0,i*M//S]+[0]*4,[0]*NUM))
    for j,x in enumerate([v,bounds[1][1],w,z,y,re]):
        arr[j]=max(arr[j],x)
    return lo,tot,tops


def finite(groups,allrows,eps):
    G=[allrows[key] for key in INDEX]
    rest=up(W*(2*d)**14/f(14))
    for x in range(1,2*R*H,2):
        rows=[g[x//2] for g in G]
        lo,tot,tops=register(groups,rows,rest)
        # Translation after the transformed command, both signs and both images.
        assert ((2*d*(1+eps))**14/f(14))*W*10**7<lo
        if x<6*H:
            # |f'| <= 1/2 globally
            assert 64**2*lo>=W*4**2
        else:
            # E=f^2+f'^2 <= (1+8/7*(1+8/9))f^2+(8/7)*32*c20
            u,e=rows[2]
            c20=u[0]+e+sum(map(abs,u[1:]))
            en=199*tops[0]+2304*c20
            assert 63*lo*1000>=23*en,(x,63*lo*1000/en)
        for i,hi in enumerate(tops):
            tot[i]+=ceil(P*x*hi**2,4*H*H*lo*W)


def outer(groups,eps):
    verify_energy()
    # t chart of the normalized w,w' coordinates with radius 1/D.
    D=1024
    dr=Q(2*300**2,16**14)*Q(16,15)
    du=2*300**2*((1+eps)/16)**14/(1-(1+eps)/16)
    c=[[(int(A*u),up(A*q)+1) for u,q in tail_row(k,h)] for k,h in INDEX]
    factor=Q(27,20)*(Q(1,R**2)+Q(1,3*R))/(1-Q(3,4*R**2))
    for rev in (False,True):
        for k in range(1-D,D,2):
            data=[]
            for row in c:
                (a,ea),(b,eb),(c0,ec)=row[::-1] if rev else row
                m=abs(k)+1
                err=ea*D**2+eb*D*m+ec*m*m
                data.append(([a*D*D+b*D*k+c0*k*k,b*D+2*c0*k,c0],err))
            scale=A*(D*D+(abs(k)+1)**2)
            lo,tot,tops=register(groups,data,up(dr*scale))
            assert du*scale*10**7<lo
            assert Q(23,1000)*(1+Q(3,2*R))**2*scale<=lo
            den=D*D+(abs(k)-1)**2
            for i,hi in enumerate(tops):
                tot[i]+=ceil(P*factor.numerator*2*D*hi**2,
                              factor.denominator*lo*A*den*den)


def check_slope():
    # d*|f'(r+s)|/sqrt(F0(r)) <= 9/4 for |s|<=0.27
    assert d**2*(1-Q(27,300))**(-6)*1000/23 < Q(9,4)**2


def coeffs(eps):
    # Sign symmetry. Each (l,j) ranges over the external angular pair.
    # Return groups of terms with the same absolute harmonic indices.
    out=[]
    for h in range(14):
        for g in range(-13,14):
            if (h+g)%2 or (h==0 and g<0):
                continue
            mult=1 if h==g==0 else 2
            row=[]
            for i,(k,a) in enumerate(INDEX):
                if a!=h:
                    continue
                for j,(l,b) in enumerate(INDEX):
                    if b!=abs(g):
                        continue
                    amp=up(DEN*factors(k+l,abs(h+g),eps)[1])
                    if amp:
                        row.append((i,j,amp))
            if row:
                out.append((mult,row))
    return out


def two(groups,eps,show=True):
    assert M%S==0 and 0<=eps<=Q(".08")
    # For eps<=.08 the slope range d*(1+eps) is covered.
    check_slope()
    co=coeffs(eps)
    norm={i:[ceilroot(v) for v in X] for i,(b,X) in groups.items()}
    dec=up((Q(9,4)*eps*(2*Q(1001,1000)+Q(9,4)*eps))*M)
    out=0
    minbr=M
    for i,(b,X) in groups.items():
        for j,(c,Y) in groups.items():
            if i>j:
                continue
            low=lower(i,b,j,c)
            br=isqrt(low)-dec
            minbr=min(minbr,br)
            if br<=0:
                raise ArithmeticError((i,j,br))
            x,y=norm[i],norm[j]
            total=0
            for count,row in co:
                v=sum(a*x[k]*y[l] for k,l,a in row)
                total+=count*v*v
            out+=(1 if i==j else 2)*ceil(2*total*M*M,br*br*P*DEN*DEN)
    # Half-difference of products. Truncation error in either intensity
    # <=1e-7*F0. Nominal F0 and all its products integrate to 1.
    # Need upper bound for mean transformed single profile / F0.
    ratio=Q(1,10**7)
    rms=Q(1001,1000)+Q(9,4)*eps
    err=Q(14143,10000)*(2*ratio*rms*rms+ratio**2)*M/minbr
    h=(sqrt_up(Q(out,P))+err)**2
    if show:
        print("affine same-command pairs",len(groups),"bins, norm",float(eps),
              "minimum root",float(minbr/M),"tail error",float(err),"H2 <=",float(h))
    return h


def bins(eps=Q(".05"),allrows=None):
    if allrows is None:
        allrows={t:cells(*t) for t in INDEX}
    groups={}
    finite(groups,allrows,eps)
    outer(groups,eps)
    return groups


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    g=bins()
    for e in ("0",".01",".02",".03"):
        two(g,Q(e))

