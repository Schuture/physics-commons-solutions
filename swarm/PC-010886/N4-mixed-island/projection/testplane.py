import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from itertools import product
import random
from flint import ctx
from halfspaces import *
from tiles import idx

def tests():
    prior=((Q(145,100),Q(146,100)),(Q(89,100),Q(91,100)))
    ctx.prec=160
    ctx.threads=1
    rng=random.Random(110)
    count=0
    for t in (1,3,6):
        for trial in range(4):
            A=[[Q(rng.randint(-555,555),13) for i,j in idx(t)] for k in range(4)]
            mats=[Mat([q]) for q in A]
            scale,g=gradient(mats,prior)
            c,*rest=plane(mats,t,prior,scale,g)
            require(rest==g)
            grid=[Q(-1),Q(-2,3),Q(0),Q(3,5),Q(1)]
            for x,y in product(grid,repeat=2):
                coeffs=[x**i*y**j for i,j in idx(t)]
                a,b,d,i=[sum(u*v for u,v in zip(row,coeffs)) for row in A]
                for z,w in product(grid,repeat=2):
                    r,u=[(l+h+v*(h-l))/2 for v,(l,h) in zip((z,w),prior)]
                    val=scale*(a+b*r+d*r*r+i*u)
                    require(val>c+g[0]*x+g[1]*y+g[2]*z+g[3]*w)
                    count+=1
    print('Rational checks against Bernstein planes',count)
if __name__=='__main__':tests()
