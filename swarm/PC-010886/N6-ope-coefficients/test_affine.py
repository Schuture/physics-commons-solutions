"""Small exact controls and an independent rational multiplier test."""
from random import Random
from math import comb
from fractions import Fraction as F
from affine import support
from positive import Reject
from radial import require


def basis(d,p):
    return [comb(d,k)*p**k*(1-p)**(d-k) for k in range(d+1)]


def trial():
    rng=Random(201611)
    def coeff():return rng.randrange(-100,101)
    ncases=0
    accepted=0
    for d in (1,2,4,6):
        for case in range(35):
            a,b,c,h,e,f,g,j=box=list(map(F,('1/2','7/12','6/5','8/5','1','7/5','7/8','5/3')))
            plane=[F(coeff(),5) for i in range(5)]
            x,y,t,u,w=plane
            I=[]
            E=[[],[],[]]
            lo,hi,valid=F(0),None,True
            for i in range(d+1):
                for k in range(d+1):
                    p=a+(b-a)*i/d
                    q=c+(h-c)*k/d
                    X,Y,Z=coeff(),coeff(),coeff()
                    value=coeff()+[0,600,-600,100,200][case%5]
                    I.append(value)
                    for l,m in zip(E,[X,Y,Z]):l.append((m,m+1))
                    R=x*p+y*q-w
                    for r,(s0,s1) in enumerate(((e,e),(e,f),(f,f))):
                        for s,(u0,u1) in enumerate(((g,g),(g,j),(j,j))):
                            m=(s0+s1)/2
                            v=(u0+u1)/2
                            A=R+t*m+u*v
                            B=value+X*s0*s1+Y*m*v+Z*u0*u1
                            if A>0:hi=min(B/A,hi) if hi is not None else B/A
                            elif A<0:lo=max(lo,B/A)
                            elif B<=0:valid=False
            ok=valid and (hi is None or lo<hi)
            try:
                support(d,box[:4],box[4:]+plane,I,E)
                check=True
            except Reject:check=False
            require(check==ok,'multiplier check')
            if ok:
                accepted+=1
                beta=lo+1 if hi is None else (lo+hi)/2
                for _ in range(5):
                    v=[F(rng.randrange(11),10) for _ in range(4)]
                    P=[u0+l*(u1-u0) for u0,u1,l in zip(box[::2],box[1::2],v)]
                    p0,p1,p2,p3=P
                    weights=[m*l for m in basis(d,v[0]) for l in basis(d,v[1])]
                    B=sum(r*(m+p2*p2*X+p2*p3*Y+p3*p3*Z) for r,m,(X,_),(Y,_),(Z,_) in zip(weights,I,*E))
                    require(B>beta*(sum(m*l for m,l in zip(plane,P))-w),'value check')
            ncases+=1
    print('PASS affine multiplier tests',ncases,'accepted',accepted)
if __name__=='__main__':trial()
