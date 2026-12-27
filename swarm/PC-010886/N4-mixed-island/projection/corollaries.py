#!/usr/bin/env python3
"""Short rational certificates in physical OPE coordinates.

Use the log from verify.py --workers 8, or the exact polygon file produced
from it. This calculation checks consequences, not the functional signs.
All arithmetic uses standard Python fractions.
"""
import argparse,json,re
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
if __package__:
    from . import volume
else:
    import volume


def need(test,*context):
    if not test:raise ValueError(context)


def pair(lo,hi):
    a,b=Q(lo),Q(hi)
    need(a<b)
    return a,b


S=pair('.51814722','.518151105')
E=pair('1.41260558','1.41264568')
R=pair('1.456836','1.456933')
A=pair('1.051841','1.0518645')
B=pair('1.53239','1.53249')
BOX=(S,E,R,(1/A[1]**2,1/A[0]**2))
FINE_A=pair('1.05184295','1.05186281')
FINE_B=pair('1.53239','1.53247783')
a0=Q('1.051853')
r0=Q('1.457')
err_a=Q('0.00000000021')
err_ab=Q('0.000000002')
MAX_AREA=Q('.26255')
MAX_VOLUME=Q('.0184')


def aff(c,g):
    """A form in physical coordinates converted to X in [-1,1]^4."""
    need(len(g)==4)
    x=[(h-l)*w/2 for w,(l,h) in zip(g,BOX)]
    b=Q(c)+sum((h+l)*w/2 for w,(l,h) in zip(g,BOX))
    return [b,*x]


def normalize(row):
    t=max(map(abs,row))
    need(t>0)
    return [Q(z,t) for z in row]


def sources(cuts):
    need(len(cuts)==9)
    D={}
    for i,k in enumerate('seru'):
        for sg,sgn in [('-',-1),('+',1)]:
            D[k+sg]=[-1]+[sgn*int(j==i) for j in range(4)]
    for i,row in enumerate(cuts,1):
        need(len(row)==5 and all(type(x) is int for x in row))
        D['c'+str(i)]=row
    l,h=R
    D['b-']=aff(l*h,[0,0,-(l+h),B[0]**2])
    m=(l+h)/2
    D['b+']=aff(-m*m,[0,0,2*m,-B[1]**2])
    return {k:normalize(y) for k,y in D.items()}


def residue(D,target,coeff):
    """Bound target from above by subtracting a nonnegative combination.
    Each input row is <= 0 on the feasible set. The remaining affine form
    has an elementary bound on the whole cube, including its boundary.
    """
    t=max(map(abs,target[1:]))
    need(t>0 and all(type(x) is int and x>0 for x in coeff.values()))
    out=[v-t*sum(w*D[k][j] for k,w in coeff.items())/10**7
         for j,v in enumerate(target)]
    return out[0]+sum(map(abs,out[1:]))


def nonlinear():
    """Check uniform errors of the two exact identities used below."""
    da=max(abs(x-a0) for x in A)
    dr=max(abs(x-r0) for x in R)
    need(0<A[0]<a0<A[1] and r0>0)
    need(da**2*(2*A[1]+a0)/(2*A[0]**2)<err_a)
    need(da*dr<err_ab)
    for i,j in product(range(11),repeat=2):
        a=A[0]+(A[1]-A[0])*i/10
        r=R[0]+(R[1]-R[0])*j/10
        u=1/a**2
        v=3*a0/2-a0**3*u/2
        need(0<=a-v==(a-a0)**2*(2*a+a0)/(2*a*a)<err_a)
        need(a*r-r0*a-a0*(r-r0)==(a-a0)*(r-r0))
        need(abs(a*r-r0*v-a0*(r-r0))<err_ab+r0*err_a)
        need(r*r<=(R[0]+R[1])*r-R[0]*R[1])
    print('Exact identities at 121 pairs and uniform remainder estimates OK')


def check(cuts,area):
    nonlinear()
    D=sources(cuts)
    need(0<area<MAX_AREA)
    need(A[0]<FINE_A[0]<FINE_A[1]<A[1] and B[0]==FINE_B[0]<FINE_B[1]<B[1])
    margins=[]
    def certify(c,g,weights,error=0):
        t=residue(D,aff(c,g),weights)+error
        need(t<0,'residual sign',weights,t)
        margins.append(-t)
    # u=1/a^2, b^2=r^2/u. Use the secant upper bound for r^2.
    certify(-1,[0,0,0,FINE_A[0]**2],{'e+':4002783,'r+':1156009,'c4':3931997,'c5':9999951})
    certify(1,[0,0,0,-FINE_A[1]**2],{'e-':5103150,'c7':9999833,'c8':2984248,'c9':418556})
    certify(-R[0]*R[1],[0,0,sum(R),-FINE_B[1]**2],
            {'r+':7416996,'c6':3229495,'c7':3355770,'c9':6083946})
    print('1.05184295 < a < 1.05186281 and 1.53239 < b < 1.53247783')

    def band(label,lo,hi,c,g,err,w1,w2):
        l,h=pair(lo,hi)
        certify(l-c,[-x for x in g],w1,err)
        certify(c-h,g,w2,err)
        print(lo,'<',label,'<',hi)
        return h-l

    # a = 3*a0/2 - a0^3*u/2 + error, b = r0*a + a0*(r-r0) + error.
    d=a0**3/2
    band('r+35.7s-5.57e','12.08647986','12.08649599',0,[Q('35.7'),Q('-5.57'),1,0],0,
         {'s+':454,'e+':802,'c4':9999092,'c7':125},
         {'c2':214,'c5':9,'c6':1260,'c9':10001169})
    va=band('a-1.55s+0.472e','0.91547676','0.91548396',3*a0/2,
         [Q('-1.55'),Q('.472'),0,-d],err_a,
         {'e-':14190,'c5':9777998,'c9':281267,'b-':661625},
         {'s+':10791,'c7':9999997,'c8':43320,'c9':408652})
    band('b+35.26s-5.1685e','12.50120078','12.50122808',a0*r0/2,
         [Q('35.26'),Q('-5.1685'),a0,-d*r0],err_ab+r0*err_a,
         {'c3':4404,'c4':11280833,'c5':1615621,'b-':108093},
         {'e-':73,'c7':1652024,'c8':150,'c9':11405003})
    vb=band('b-1.457a+37.55s-5.858e','11.18121339','11.18123036',-a0*r0,
         [Q('37.55'),Q('-5.858'),a0,0],err_ab,
         {'s+':90,'c3':293,'c4':9999818,'c7':125},
         {'s+':161,'r+':1333,'c5':9,'c9':9999993})
    # At each (s,e) the two strips in (a,b) have determinant 1.
    need(va==Q('.0000072') and vb==Q('.00001697'))
    need(MAX_AREA*va*vb<MAX_VOLUME*(FINE_A[1]-FINE_A[0])*(FINE_B[1]-FINE_B[0]))
    need(len(margins)==11 and min(margins)>0)
    print('Lower bound on the smallest slack, units of 10^-15:',min(margins)*10**15//1)
    print('JOINT BOUNDS VERIFIED with 11 combinations, physical volume fraction < 0.0184')
    volume.tests()
    volume.check(D,area,BOX,FINE_A,FINE_B)


def from_log(log):
    expected=tuple(int(x*10**9) for x in S+E)
    need(str(expected) in log and str(R) in log)
    for i,t in enumerate((A,B)):
        for sign,b in zip((1,-1),t):
            need(f'OPE bound {(i,sign)} {b} cells ' in log,'prior',i,b)
    need('PROJECTED ENCLOSURE VERIFIED full' in log)
    need(log.splitlines()[-1].startswith('VERIFIED 572 functionals; 198 projective wedges;'))
    cuts=re.findall(r'^Affine lower bound cut#(\d+) (\[.*\])$',log,re.M)
    need(len(cuts)==9 and sorted(int(k) for k,_ in cuts)==list(range(1,10)))
    area,=re.findall(r'^relative area <= ([0-9.]+)$',log,re.M)
    return [json.loads(z) for k,z in sorted(cuts,key=lambda x:int(x[0]))],Q(area)


def from_polygon(obj):
    need(obj['axes']==['s','e','b/a','1/a^2'] and tuple(map(Q,obj['b_interval']))==B)
    need(tuple(tuple(map(Q,v)) for v in obj['box'])==BOX)
    return obj['constraints'][8:-2],Q(obj['relative_area'])


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    group=ap.add_mutually_exclusive_group()
    group.add_argument('--log',type=Path,help='use the output from verify.py --workers 8')
    group.add_argument('--polygon',type=Path,default=Path(__file__).with_name('polygon.json'))
    args=ap.parse_args()
    if args.log:check(*from_log(args.log.read_text()))
    else:check(*from_polygon(json.loads(args.polygon.read_text())))
