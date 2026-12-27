"""Exact check that the three root tetrahedra cover the wedge K: every random rational point of K lies in one of them, and interiors are disjoint."""
from fractions import Fraction as F
import random
O=(0,0,0);X=(8,0,0);W=(8,4,0);U=(8,2,2);A=(4,4,4);K=(6,6,0); T=[(O,X,W,U),(O,W,U,A),(O,W,A,K)]
def det(a,b,c): return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
def bary(t,p):   # apex is the origin: p = u*t1+v*t2+w*t3
    d=det(*t[1:]); u=F(det(p,t[2],t[3]),d); v=F(det(t[1],p,t[3]),d); w=F(det(t[1],t[2],p),d); return (1-u-v-w,u,v,w)
r=random.Random(3); miss=multi=n=0
while n<20000:
    m=r.choice([8,24,60,997]); q=sorted((F(r.randint(0,m)*8,m) for _ in range(3)),reverse=True)
    if sum(q)>12: continue
    n+=1; b=[bary(t,q) for t in T]; miss+=not any(min(x)>=0 for x in b); multi+=sum(min(x)>0 for x in b)>1
print("rational points of the wedge tested:",n," not covered:",miss," in two interiors:",multi)
