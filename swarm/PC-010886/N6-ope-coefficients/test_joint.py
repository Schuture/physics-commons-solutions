"""Tests for the correlated external-dimension inequalities in joint.py."""
from test_intervals import *
from joint import chord,weights,even_screen,odd_screen
from positive import psd


def pairs():
    rng=Random(530)
    L=5
    count=passed=more=0
    for box in [tuple(map(F,w)) for w in [('.5','.6','1','1.1'),('.5','.5','1','1.2'),('.51813','.518135','1.41238','1.41247')]]:
        e=even_screen(box)
        a,b=weights(box)
        for j in range(80):
            slope=rng.randrange(40,160)
            A=[10000+2*a*i*slope//(a+b) for i in range(L+1)]
            C=[10000+2*b*i*slope//(a+b) for i in range(L+1)]
            off=2*10000-rng.randrange(-450,1800)
            B=[off+2*i*slope for i in range(L+1)]
            z=[rng.randrange(-5,6)+v for v in A+B+C]
            row=[v+w for v in z for w in rng.sample((-2,2),2)]
            count+=1
            if e(row):
                passed+=1
                more+=not screen(row)
                for _ in range(8):
                    x=F(rng.randrange(17),16)
                    y=F(rng.randrange(17),16)
                    h=(a*x+b*y)/(a+b)
                    u,v,w=[dot(T,bary(L,t)) for T,t in zip([z[:6],z[6:12],z[12:]],[x,h,y])]
                    require(psd(u-2,abs(v)+2,w-2),'correlated PSD')
    require(passed>more>0 and passed<count,'PSD sample')
    print('PASS exact correlated PSD tests',passed,'of',count,'including',more,'beyond interval hulls')


def odd():
    rng=Random(48106)
    count=passed=more=0
    for box in [tuple(map(F,w)) for w in [('.5','.6','1','1.1'),('.5','.5','1','1.2'),('.51813','.518135','1.41238','1.41247')]]:
        x0,x1,y0,y1=box
        h0=x0+y0; h1=x1+y1
        z0=(y0-x1)**2; z1=(y1-x0)**2
        test=odd_screen(box)
        for j in range(100):
            a=rng.randrange(-1000,1001);b=rng.randrange(-1000,1001)
            low=rng.randrange(0,2200)
            row=[low+a*i+b*k+rng.randrange(-30,31) for i in range(5) for k in range(4)]
            count+=1
            if test(row):
                passed+=1
                more+=min(row)<0
                for _ in range(9):
                    x=x0+(x1-x0)*F(rng.randrange(17),16)
                    y=y0+(y1-y0)*F(rng.randrange(17),16)
                    h=(x+y-h0)/(h1-h0)
                    z=((y-x)**2-z0)/(z1-z0)
                    f=dot(row,[u*v for u in bary(4,h) for v in bary(3,z)])
                    require(f>=0,'correlated scalar')
    require(passed>more>0 and passed<count,'scalar sample')
    print('PASS exact correlated odd tests',passed,'of',count,'including',more,'beyond interval hulls')


if __name__=='__main__':
    pairs()
    odd()
