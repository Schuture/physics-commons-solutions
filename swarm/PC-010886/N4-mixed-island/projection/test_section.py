#!/usr/bin/env python3
"""Verify specific conditional examples. Run from the submission directory."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json
from section import vertices,section,b_squared,extrema,show
from corollaries import sources,from_polygon,BOX,need

HERE=Path(__file__).resolve().parent

def grid_tests(C,polygon):
    def xy(i,j):
        return tuple((l+h+(h-l)*Q(z,6))/2 for (l,h),z in zip(BOX[:2],(i,j)))
    def inside(x,y):
        return all((w[0]-v[0])*(y-v[1])>=(x-v[0])*(w[1]-v[1])
                   for v,w in zip(polygon,polygon[1:]+polygon[:1]))
    refs=(Q('.518148806'),Q('1.41262528'))
    pairs=[xy(i,j) for i,j in product(range(-6,7),repeat=2)]+[refs]
    nonempty=nv=0
    for x,y in pairs:
        v=section(C,(x,x),(y,y))
        need(bool(v)==inside(x,y))
        if v:
            nonempty+=1
            nv+=len(v)
            extrema(v)
    print('Dimension grid including reference',len(pairs),'sections,',nonempty,'nonempty,',nv,'vertices')
    need((nonempty,nv)==(42,172))
    for (x,y),(z,w) in zip(polygon,polygon[1:]+polygon[:1]):
        for s,e in [(x,y),((x+z)/2,(y+w)/2)]:
            v=section(C,(s,s),(e,e))
            need(v)
            extrema(v)
    print('Vertices and edge midpoints of the projected polygon have lifts')

def examples(C):
    s,e,a,b=map(Q,['.518148806','1.41262528','1.05185373','1.53244304'])
    r=b/a
    v=section(C,(s,s),(e,e),(r,r),(a,a))
    need(v==[(s,e,r,1/a**2)])
    need(extrema(v)['b^2']==(b*b,b*b))
    need(not section(C,(s,s),(e,e),(r,r),(a+1,a+1)))
    need(not section(C,(s,s),(e,e),(r,r),(Q('1.051844'),)*2))
    # Exact reference coordinates and separately a small illustrative
    # rectangle, using only numbers passed explicitly to section().
    for key,ds,de,counts,table in [
        ('Reference dimensions',Q(0),Q(0),4,[
         ('1.45689031687','1.45690641667'),
         ('1.05184893158','1.05185543237'),
         ('1.53242852404','1.53245492876')]),
        ('Small dimension rectangle',Q('0.000000024'),Q('0.00000029'),16,[
         ('1.45688784484','1.45690888925'),
         ('1.05184879432','1.05185560789'),
         ('1.53242612381','1.53245727383')])]:
        v=section(C,(s-ds,s+ds),(e-de,e+de))
        need(len(v)==counts)
        print(key,len(v),'vertices')
        out=extrema(v)
        show(out)
        for (k,power,x),pair in zip([('b/a',1,r),('a^2',2,a),('b^2',2,b)],table):
            l,h=map(Q,pair)
            lo,hi=out[k]
            need(l**power<=lo<=x**power<=hi<=h**power)
            eps=Q(1,10**11)
            need(lo<(l+eps)**power and (h-eps)**power<hi)

def main():
    need(vertices([[0],[1]])==set() and vertices([[0],[-1]])=={()})
    need(vertices([[0,-1],[0,1]])=={(0,)} and not vertices([[1,-1],[0,1]]))
    # On this triangle the minimum is at (r,u)=(4/3,2), inside an edge.
    need(b_squared({(1,1),(2,4),(2,1)})==(Q(8,9),Q(4)))
    need(b_squared({(1,2),(1,3)})==(Q(1,3),Q(1,2)))
    need(b_squared({(3,5)})==(Q(9,5),)*2)
    print('Small cases including a minimum in an edge OK')
    poly=json.loads((HERE/'polygon.json').read_text())
    cuts,_=from_polygon(poly)
    C=list(sources(cuts).values())
    V=section(C)
    need(V==sorted(tuple(map(Q,p)) for p in poly['vertices']))
    print('Unconditional relaxation')
    ex=extrema(V)
    show(ex)
    need(ex['b^2'][1]<=Q('1.53247782379')**2)
    grid_tests(C,[tuple(map(Q,row)) for row in poly['polygon']])
    examples(C)
    print('EXACT SECTIONS PASSED')

if __name__=='__main__':main()
