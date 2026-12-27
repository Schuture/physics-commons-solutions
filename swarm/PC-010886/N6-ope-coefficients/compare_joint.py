"""Relate the certified consequences to one another and to Chang et al., Table 1.
The product of quoted uncertainties is only a diagnostic box for comparison.
"""
from fractions import Fraction as F
from radial import require
import verify as proof
from verify import show
from itertools import product


reference=(('.518148806','.000000024'),('1.41262528','.00000029'),
           ('1.05185373','.00000011'),('1.53244304','.00000058'),
           ('.946538675','.000000042'))


def values(v,X):
    require(len(v)==len(X),'size')
    return sum(a*x for a,x in zip(v,X))


def main():
    axes=tuple((F(a)-F(b),F(a)+F(b)) for a,b in reference)
    gap=proof.RJOINT+proof.OJOINT+proof.CJOINT
    nogap=proof.NGRJOINT+proof.NGOJOINT
    print('Comparison only, Chang et al., Table 1.')
    for j,box in enumerate((gap,nogap)):
        for k,(a,b) in enumerate(zip(box[::2],box[1::2])):
            p,q=axes[k]
            require(a<p<q<b,'range')
            print('gap' if not j else 'nogap',('x','y','t','u','c')[k],
                  show(a),'<',show(p),'<',show(q),'<',show(b))
    pts=list(product(*axes))
    for j,(*v,a,b) in enumerate(proof.BANDS):
        vals=[values(v,(*p[:4],1/p[4])) for p in pts]
        require(a<min(vals) and max(vals)<b,('band',j))
        print('band',j,'min and max',show(min(vals)),show(max(vals)))
    for j,(*v,b) in enumerate([*proof.PLANES7V,proof.bounds(0,0,'1.45657',-1,0)]):
        mx=max(values(v,p[:4]) for p in pts)
        require(mx<b,('early affine',j))
        print('early affine',j,'max',show(mx),'<',show(b))
    print('PASS all corners of numerical comparison box',len(pts))
    *v,a,b=proof.BANDS[-1]
    require(v==list(proof.bounds('2.4','0','1','0','0')),'slope')
    k=F('.51815')
    lo,hi=a-v[0]*k,b-v[0]*k
    require(gap[0]<k<gap[1] and gap[4]<lo<hi<gap[5],'interior example')
    print('Certified consequences of last band on N1.')
    print('If x <=',show(k),'then t >',show(lo))
    print('If x >=',show(k),'then t <',show(hi))


if __name__=='__main__':main()
