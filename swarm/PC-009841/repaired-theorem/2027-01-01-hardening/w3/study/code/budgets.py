#!/usr/bin/env python3
"""Exact rational checks of allowances used in the proof. No floating point."""
from fractions import Fraction as Q
from math import factorial as fac, comb
from itertools import product

tests = 0
def test(cond, name):
    global tests
    if not cond:
        raise ValueError(name)
    tests += 1

def exp_poly(x,k):
    return sum(x**j / fac(j) for j in range(k+1))

def tail(b,k,r,g):
    # Formula w3:tailtest, strictly increasing upper estimate for exp(-r*b).
    return g*(1+b)**k*Q(10,27)**int(r*b)/(r-Q(k,1+b))

def arithmetic():
    test(exp_poly(Q(7,10),3)>2, 'log 2')
    test(exp_poly(Q(1),4)>Q('2.7'), 'e lower')
    test(exp_poly(Q(1),4)+Q(1,120)*Q(6,5)<3, 'e upper')
    for k,i in product((13,21),range(1,4)):
        den=fac(k+i) if k==13 else k+i
        ratio=Q(k+1,8*(k-1))
        test(ratio<Q(1,4),('tail ratio',k,i))
        test(Q(4*comb(k,2),3*8**(k-2)*den)<Q(1,2**50),('series',k,i))
    for title,b,k,rate,g,n in [
            ('preliminary',160,1,Q(1),1,150),
            ('preliminary derivative',224,3,Q(1),4,150),
            ('ordinary',160,2,Q(1,2),20000,45),
            ('derivative',224,8,Q(63,64),10**18*3**8,45)]:
        bd=tail(b,k,rate,g)
        test(bd<Q(1,2**n),title)
        power=0
        while bd<Q(1,10**(power+1)):
            power+=1
        print(f"tail {title} < 10^-{power} < 2^-{n}")
    test(8*(1+3)+30+6*103+Q(3*144*27,2)<10000,'ordinary tail')
    test(2*10*100*3+10**2*2*3+10**2*15+130+300<10**4,'Lb norm')
    test(200*4+20*(1+2*3+15)+300<10**4,'Kb norm')
    test(220+220+110*(2+2*(110+110))<10**5,'V norm')
    test((440+110)*10**8*30000+110*(1+330)+(110+6*110*10**5)<10**18,'corner tail')

def endpoint():
    H=Q(1,2**60)
    eps=Q(1,10**18)
    t=1-eps
    delta=Q(4,10**17)
    test(H<eps and H*(2+60*Q(7,10))<delta,'small H')
    test((1-delta)*t>Q('.99') and 2*Q(5,3)*(1+eps)/t**2<Q('3.4'),'W')
    test((Q(5,3)*eps+Q(5,3)**2/2)/t**2<2,'R/e')
    test((2+Q('1.7'))**2<14,'U1 product')
    test(Q(3,16)*t**2*Q('.99')**2-14*eps>Q('.17') and Q('3.4')+14*eps<4,'U1')
    test(Q('1.7')+4*eps<2,'Yc')
    test((14+28*eps+8)/(1-2*eps)<30 and 4/(1-2*eps)<30,'2J+U1')
    test(30*eps*(1+1/Q('.17'))<1,'J negative')
    test((4+30*eps*5)/2<3,'J absolute')
    test(30*5+24*eps<200,'tj')
    test(20+2+Q(2,3)*200+32+1600*eps<400,'Cq error')
    test(-Q('.17')*(1-Q('.0001'))/3+400*eps<-Q('.05'),'Cq small q')
    test(-Q('.17')*Q('.01')/3+400*eps<-Q('.0005'),'Cq mid')
    test(Q('.999')*Q('.495')*Q('.99')*Q('.96')/2>Q('.2'),'restored term')
    r=Q('1.01')
    test(2*r*r/(1-2*eps)+r*r<4,'t1')
    test(14+12+r*(1+7+6)<41,'V')
    test(6+4+2*r*41+(2*r+r)*25*2<1000,'rough')
    test(sum(Q(comb(3,j)*fac(j))*Q(10,9)**(j+1) for j in range(4))<24,'moment')
    test(10**5*delta<Q('.0005')*Q('.0001'),'rough sign')
    test((2*Q('.0001')+delta)**2/t**2<Q('1e-6'),'w')
    test(2/Q('.999')**3<3 and (4/Q('.999')**2+3)/2<10,'root change')
    test(1+2*(20+3)<60 and 1+4*r*r*30+2*r*20<300,'tj,t1 change')
    test(1+Q('2.01')*(20+2*3)<100 and 1+30+2*4+r*30<100,'Xj,Zh change')
    test(1+3+r*(3*r*2+2*r*2+2*30*2+2*r*40)<300,'Lb change')
    test(2*(30*3+r*(1+2*(3+2*2)+40))<500,'Kb change')
    test(1+200+200+12+33*14+r*(100+100+12)<2000,'V change')
    first=4+2*2*r*41+300+2*(3*r*41+2*30*41+2*r*2000)
    last=2+2*r*12*300+r*(49+14*500)
    test(first+last<10**5 and 60*4+6*(1+3*r)+10**5<2*10**5,'A change')
    test(Q(3,2)/Q(5,8)<3 and Q(3,2)**2/2<2,'loss tangent')
    test(3*3*10**5+2*3+10**5+60<2*10**6,'Cm change')
    test(Q(6)/t**2<8 and Q(3)/t**2<6,'w integration')
    test(1/(1+t/(1+eps))<Q('.51'),'m0')
    test(Q('.06')*Q('.99')*Q('.49')/9>Q('.003'),'negative band')
    test(6*10**8*delta+24000*eps<Q('1e-6'),'q error')
    test(H**2*44**3<Q('1e-30') and 12*10**8*H**2*44**3<Q('1e-20'),'H error')

def legacy():
    # The old series bounds and final printed decimal charges.
    test(Q(2,8**17*fac(17))<Q('1e-28'),'old exp')
    test(Q(2,3**45*45)*Q(9,8)<Q('1e-22'),'old log')
    # Leading majorant k*2^(1-k) dominates k(k-1)*2^(1-k)/(k+i).
    test(Q(55,2**54)/(1-Q(56,110))<Q('1e-14'),'old L series')
    for i in (1,2,3):
        k=19-i
        initial=Q(comb(k,2),2**(k-2)*fac(19))
        test(2*initial<Q('1e-14'),'old phi series')
    test(tail(160,2,Q(1,2),2*10**6)<Q('1e-20'),'old ordinary tail')
    test(tail(224,8,Q(63,64),10**22*3**8)<Q('1e-20'),'old derivative tail')
    h=Q(1,2**68)
    l=2+68*Q(7,10)
    test(3*10**14*h*l+10**9*h<Q('5.05e-5'),'old q charge')
    test(6*10**14*h*h*l**3<Q('8.41e-22'),'old H charge')

if __name__=='__main__':
    arithmetic()
    endpoint()
    legacy()
    print("PASS",tests,"rational checks")
