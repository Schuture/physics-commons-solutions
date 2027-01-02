"""Exact rational degree checks of bridge and anchor on eight sites.
Uses the coefficient-by-coefficient positive Schur test of eight.py.
All coefficients after the charge step are built from Fock hops.
"""
import eight as aux
from eight import Q,v,add,sub,mul,scale,inv,root,projected,certify
from argparse import ArgumentParser

if not __debug__:
    raise RuntimeError("Run with assertions")


def example(shape,r):
    assert r in (8,64)
    aux.order=r+5
    a,u=(6,4) if r==64 else (3,1)
    one=v(1)
    H0=inv(add(one,v(1,2*a+u)))
    f=inv(add(one,v(1,u)))
    hs=mul(H0,f)
    if shape=="bridge":
        # 0---1---2===3---4===5, with 6 on top of 2 and 7 below 3.
        # J=1/8, so the normalized bridge weight is x*d_x/2.
        h=mul(v(Q(1,2),1),root(f) if r==8 else one)
        z=mul(h,h)
        p=sub(one,z)
        h12=mul(v(1,a+u),root(mul(hs,p)))
        h23=mul(p,f)
        h34=mul(v(1,u),mul(root(p),f))
        h45=root(f)
        links={(0,1):root(H0),(1,2):h12,(2,3):h23,(3,4):h34,(4,5):h45,
               (2,6):h,(3,7):h}
        # The crossing spin is a singlet at leading order in both sectors.
        g1=mul(h23,h23)
        g2=mul(h45,h45)
        y=mul(h34,h34)
        # Retain the denominator correction through x^5 in spin units.
        energy=scale(-4,add(g1,g2))
        energy=sub(energy,add(y,scale(2,z)))
        energy=sub(energy,scale(Q(3,4),add(scale(2,mul(mul(z,z),inv(g1))),
                                              mul(mul(y,y),inv(add(g1,g2))))))
        common=sub(energy,v(Q(3,32),4))
        e1=common
        e0=sub(common,scale(4,H0))
        expected=Q(0)
    else:
        # 0---1---2===3, square 3-4-5-6-3, pendant 6-7.
        # J=-1/12 so w=x^14/2 is rational in hierarchy I.
        j=Q(1,12)
        x=v(1,1)
        w=v(Q(1,2),14)
        bc=w if r==64 else v(Q(1,16),3)
        if r==8:
            w=x
        diag=sub(sub(one,mul(bc,bc)),scale(Q(4,3),mul(w,w)))
        src=mul(w,add(bc,scale(Q(4,3),w)))
        z=add(scale(Q(7,3),mul(w,w)),mul(mul(src,src),inv(diag)))
        h12=mul(v(1,a+u),root(hs))
        h23=root(mul(sub(one,z),f))
        links={(0,1):root(H0),(1,2):h12,(2,3):h23,(3,4):w,
               (4,5):bc,(5,6):w,(3,6):w,(6,7):v(Q(1,2))}
        g=scale(4,mul(h23,h23))
        W=mul(w,w)
        com=sub(sub(scale(-1,g),one),scale(3,W))
        com=sub(com,scale(3,mul(mul(W,W),add(one,add(inv(g),inv(add(one,g)))))))
        e0=sub(com,scale(4,H0))
        e1=add(com,v(j/2,4))
        expected=j/2
    assert len(links)==(7 if shape=="bridge" else 8)
    # h0^2 has no corrections up through x^5. e1-e0 is in units T^2
    # after the atomic and -T shifts.
    assert sub(e1,e0)[:5]==(4,0,0,0,expected)
    return links,e0[:6],e1[:6]


def check(shape,r):
    links,e0,e1=example(shape,r)
    print(shape,r,"reference",e0,e1,flush=True)
    for k,target in enumerate((e0,(-1,)+(0,)*(r-1)+e1)):
        A=projected(k,links=links,r=r)
        tab=certify(A,target)
        print("k",k,"nonzero pivot ranks",[row for row in tab if row[2]],flush=True)
        assert tab[-1][-1]>0
    print("PASS",shape,r,flush=True)


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--shape',choices=['bridge','anchor','both'],default='both')
    p.add_argument('--scale',choices=['I','II','both'],default='both')
    args=p.parse_args()
    for typ in (['bridge','anchor'] if args.shape=='both' else [args.shape]):
        for r in dict(I=[64],II=[8],both=[8,64])[args.scale]:
            check(typ,r)

