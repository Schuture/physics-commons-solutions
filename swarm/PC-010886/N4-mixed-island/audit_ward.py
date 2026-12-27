#!/usr/bin/env python3
"""Calibration of the optional stress bound.

Check the entire conserved-spin-two moment row by solving the equation
in ordinary angular powers and working in Q(sqrt(2)). Compose the
functional in that field at the center and corners of its tile.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'alternate'))
from equations import raw_levels, angular, monomials, derivatives
from flint import ctx,fmpq as Q,arb_mat as Mat
from radial import require
from certify import Model
from tiles import idx
from audit_wick import audit
import ward


def mul(x,y):
    a,b=x
    c,d=y
    return a*c+2*b*d,a*d+b*c


def add(x,y):
    return x[0]+y[0],x[1]+y[1]


def encloses(ball,exact):
    p,q=exact
    require(ball.is_finite())
    m=ball.mid().fmpq()-p
    e=ball.rad().fmpq()
    if q<0:m=-m
    a,b=m-e,m+e
    return b>=0 and b*b>=2*q*q and (a<=0 or a*a<=2*q*q)


def table(M):
    R=(Q(3),Q(-2))
    den,states=raw_levels(2,M.K-4)
    require(not den[0] and den[1]==ward.denominator(M.K))
    values=[]
    for i,(a,b) in enumerate(monomials(M.L)):
        z=(Q(0),Q(0))
        for n in range(len(states)-1,-1,-1):
            w=sum(V[0][1]*angular(j,b) for j,V in states[n].items())
            z=add(mul(z,R),(w*(3+n)**a,0))
        require(encloses(M.even[2][0,i],z),'spin-two moment',a,b)
        values.append(mul(z,mul((Q(64)/den[1],0),mul(R,mul(R,R)))))
    print('Conserved spin-two moments in Q(sqrt(2))',len(values),'OK',flush=True)
    return values


def check(row):
    M=Model(row['L'],row['K'],[2])
    values=table(M)
    F=ward.functional(row,M)
    h=M.n
    ker=[derivatives(M.L,row['alpha'][h*i:h*(i+1)],int(i!=4)) for i in (0,1,2,4)]
    coeff=ward.projected(F)
    for x,y in ((-1,-1),(-1,1),(1,-1),(1,1),(0,0)):
        s=F.box.sc+x*F.box.sw
        e=F.box.ec+y*F.box.ew
        w=(s+e)/2
        out=(0,0)
        for (a,b),(A,B,C,H),m in zip(monomials(M.L),zip(*ker),values):
            r=s*s*A(s)+e*e*B(e)+s*e*(C(w)+H(w))
            out=add(out,mul(m,(0,r) if a%2 else (r,0)))
        val=(coeff*Mat([[x**i*y**j] for i,j in idx(F.box.t)]))[0,0]
        require(encloses(val,out),'Ward normalization mismatch',x,y)
    print('Stress projection at four corners and center OK',flush=True)


def split_check():
    # Direct evaluations on signed test vectors (including a null direction).
    count=0
    for s,e,C in [(Q(1,2),Q(1),Q(1)),(Q(13,25),Q(7,5),Q(947,1000))]:
        for high in (C+Q(1,10**8),2*C,10**6*C):
            for x,y in ((1,0),(0,1),(1,1),(-2,1),(3,-7),(-e,s)):
                val=(x*s+y*e)**2
                rest=(1/C-1/high)*val
                require(rest>=0 and val/C==val/high+rest,'Ward split')
                count+=1
    print(count,'Ward Gram-splitting checks OK')


if __name__=='__main__':
    ctx.prec=160
    ctx.threads=1
    split_check()
    audit(5)
    for row in ward.rows():check(row)
    print('WARD AUDIT PASSED')
