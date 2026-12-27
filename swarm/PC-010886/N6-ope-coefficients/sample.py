"""Numerical spot checks independent of the positivity implementation.

Compute state Taylor coefficients via the square root series and binomial
sums. In particular, do not use the verifier's angular derivative polynomials,
its leg map, any positive hull tests, or polynomial clearing in the variable D.
This is diagnostic only, and is deliberately separate from verify.py.
"""
import json
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from pathlib import Path
from test_blocks import project, two_point, mixed_overlap, evaluated
from radial import require

getcontext().prec=70
one=D(1)
half=D('0.5')
root2=D(2).sqrt()
r=3-2*root2
base=4*r
HERE=Path(__file__).resolve().parent


def dec(x):
    if isinstance(x,F):
        return D(x.numerator)/x.denominator
    return D(x)


def conv(a,b):
    return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(len(a))]


def binom(z,n):
    a=[one]
    for j in range(n):
        a.append(a[-1]*(z-j)/(j+1))
    return a


@lru_cache(None)
def rho_powers(L):
    # rho(z) = (1-sqrt(1-z))^2/z,  z=(1+a)/2.
    p=[(-1)**i*c/root2 for i,c in enumerate(binom(half,L))]
    p[0]-=one
    w=[2*c/r for c in conv(conv(p,p),[(-1)**j for j in range(L+1)])]
    require(abs(w[0]-1)<D('1e-60'),'rho')
    w[0]=0
    a=[[one]+[D(0)]*L]
    for k in range(L):
        a.append(conv(a[-1],w))
    return a


@lru_cache(20000)
def legged(L,h,q):
    terms=binom(q,L)
    un=[sum(t*x for t,x in zip(terms,col)) for col in zip(*rho_powers(L))]
    w=[(-1)**j*v for j,v in enumerate(binom(h,L))]
    return conv(w,un)


@lru_cache(None)
def indices(L):
    return [(m,n) for d in range(L+1) for n in range(d//2+1) for m in [d-n]]


@lru_cache(6000)
def jet(L,h,E,J):
    # Legendre Fourier modes, with no interpolation in spin.
    a=[D(0)]*len(indices(L))
    for k in range(J+1):
        s=J-2*k
        w=D(comb(2*k,k)*comb(2*J-2*k,J-k))/4**J
        p=legged(L,h,(E+s)/2)
        q=legged(L,h,(E-s)/2)
        for i,(m,n) in enumerate(indices(L)):
            a[i]+=p[m]*q[n]*w
    return a


def state(L,cols,x,y,E,j):
    A,B,C,Z=cols
    p=jet(L,x,E,j)
    q=jet(L,y,E,j)
    s=jet(L,(x+y)/2,E,j)
    a=sum(u*t for u,t in zip(A,p))
    b=sum(u*t for u,t in zip(C,s))
    c=sum(u*t for u,t in zip(B,q))
    d=sum(((-1)**(m+n+1)*v+(-1)**j*w)*t for v,w,t,(m,n) in zip(C,Z,s,indices(L)))
    return a,b,c,d


@lru_cache(None)
def radial(D0,j,K,d):
    if not j:
        a={}
        for n in range(K+1):
            if n%2 and not d:
                continue
            v=mixed_overlap(D0,d,n)
            for k in range(n%2,n+1,2):
                a[n,k]=project(v,k)**2/project(two_point(D0,n),k)
        return a
    return evaluated(D0,j,K,d,bool(d))


def block(L,cols,x,y,D0,j,K,odd=False):
    d=F(y-x) if odd else F(0)
    tab=radial(D0,j,K,d)
    values=[D(0)]*4
    for (n,k),v in tab.items():
        if not v:continue
        w=dec(v)*r**n
        t=state(L,cols,x,y,dec(D0)+n,k)
        values=[a+w*b for a,b in zip(values,t)]
    return values


def mineig(a,b,c):
    return (a+c-((a-c)**2+b*b).sqrt())/2


def low(L,ke,ko,cols,x,y,signed_ward=False):
    I=sum(state(L,cols,x,y,D(0),0)[:3])
    p,q,s=block(L,cols,x,y,F(3),2,ke)[:3]
    ward=x*x*p+x*y*q+y*y*s
    ex=base**y
    X,Y,Z=[ex*v for v in block(L,cols,x,y,F(y),0,ke)[:3]]
    if ko:
        X+=base**x*block(L,cols,x,y,F(x),0,ko,True)[-1]
    if not signed_ward:
        require(ward>0,'Ward test')
    return I,X,Y,Z,ward


def check_sign(mode,parameters,box,limits,cvec,points,gap=F(11,2)):
    L,ke,ko,he,ho,jmax=parameters
    scale=max(abs(v) for c in cvec for v in c)
    cols=tuple(tuple(D(v)/scale for v in col) for col in cvec)
    mixed=any(any(p) for p in cols[1:])
    minlow=[]; even=[]; odd=[]; stress=[]
    a,b,c,d=map(dec,limits[:4])
    signed=mode in ('cup','cbox')
    for x,y in points:
        x,y=dec(x),dec(y)
        require(dec(box[0])<=x<=dec(box[1]) and dec(box[2])<=y<=dec(box[3]),'coverage')
        I,X,Y,Z,W=low(L,ke,ko if mixed else 0,cols,x,y,signed)
        stress.append(W)
        if mode in ['slo','sup']:
            v=a if mode=='slo' else b
            if mixed:
                minlow.extend([I if mode=='slo' else mineig(X,Y,Z),mineig(X+I/(v*v),Y,Z)])
            else:
                minlow.extend([I if mode=='slo' else X,I+v*v*X])
        elif mode in ['elo','eup']:
            u=c if mode=='elo' else d
            sign=-1 if mode=='elo' else 1
            ts=[a,b]
            if X>0 and a< -u*Y/(2*X)<b:
                ts.append(-u*Y/(2*X))
            minlow.extend(I+X*t*t+Y*t*u+Z*u*u for t in ts)
            minlow.extend(sign*(t*Y+2*u*Z) for t in [a,b])
            minlow.append(Z)
        elif mode=='discard':
            minlow.extend(mineig(X+I/(v*v),Y,Z) for v in [a,b])
        elif mode in ('box','clo','cup','cbox'):
            edges=[]
            for t in (a,b):
                us=[c,d]
                if Z>0 and c< -t*Y/(2*Z)<d:us.append(-t*Y/(2*Z))
                edges.extend(I+X*t*t+Y*t*u+Z*u*u for u in us)
            for u in (c,d):
                ts=[a,b]
                if X>0 and a< -u*Y/(2*X)<b:ts.append(-u*Y/(2*X))
                edges.extend(I+X*t*t+Y*t*u+Z*u*u for t in ts)
            if mode in ('box','cup'):
                minlow.extend(edges)
            if mode!='box':
                w=base**3*W
                cc={'clo':limits[4:5],'cup':limits[5:],'cbox':limits[4:]}[mode]
                minlow.extend(w+dec(g)*v for v in edges for g in cc)
        elif mode=='exclude':
            minlow.extend([I,mineig(X,Y,Z) if mixed else X])
        else:raise KeyError(mode)
        for j in (0,1,2,4,7,12,jmax-1,jmax,jmax+1,2*jmax,53):
            for add in (D(0),D('1.3'),D(27)):
                if j%2==0:
                    lo=max(D(he),j+half) if he else D(3) if j==0 else D(5) if j==2 else j+(half if j>=jmax else one)
                    p,q,s,_=state(L,cols,x,y,lo+add,j)
                    even.append(mineig(p,q,s) if mixed else p)
                if mixed:
                    lo=max(D(ho),j+half) if ho else D(3) if j==0 else j+(half if j>=jmax else one)
                    odd.append(state(L,cols,x,y,lo+add,j)[-1])
        if he:
            for t,k in [(F(3),0),(gap,2),(F(5),4),(F('6.2'),4)]:
                p,q,s=block(L,cols,x,y,t,k,ke)[:3]
                even.append(mineig(p,q,s) if mixed else p)
        if ho and mixed:
            for t,k in [(F(3),0),(F('2.01'),1),(F('3.5'),2),(F('5.3'),3)]:
                odd.append(block(L,cols,x,y,t,k,ko,True)[-1])
    out=[min(minlow),min(stress),min(even)]
    if mixed:out.append(min(odd))
    check=out[:1]+out[2:] if signed else out
    require(min(check)>0,('nonpositive test value',mode,out))
    print('PASS',mode,'L',L,'samples',len(points),'minima',*(format(x,'.6E') for x in out),flush=True)


def coarse():
    data=json.loads((HERE/'coarse.json').read_text())
    box=tuple(map(F,data['box']))
    a,b,c,d=box
    points=[(a,c),(a,d),(b,c),(b,d),((a+b)/2,(c+d)/2)]
    print('minima in order of low tests, Ward contraction, even states/blocks, odd states/blocks if present')
    for mode in ('slo','sup','elo','eup'):
        check_sign(mode,data['params'],box,tuple(map(F,data['bounds'])),data['certs'][mode],points)


def larger():
    rows=json.loads((HERE/'certificates/base_e.json').read_text())
    for mode in ('elo','eup'):
        row=rows[mode]
        a,b,c,d=box=tuple(map(F,row[:4]))
        limits=tuple(map(F,['1.05','1.064','1.4','1.58']))
        check_sign(mode,row[4],box,limits,row[5],[((a+b)/2,(c+d)/2)])
    rows=json.loads((HERE/'certificates/reduce3.json').read_text())
    row=next(row for row in rows if row[4][2])
    a,b,c,d=box=tuple(map(F,row[:4]))
    check_sign('discard',row[4],box,limits,row[5],[((a+b)/2,(c+d)/2)])


if __name__=='__main__':
    coarse()
    larger()
