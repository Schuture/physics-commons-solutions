"""Exact rational checks for the improved fast-decay endpoint."""
from fractions import Fraction as F
from math import comb
def r(x):
    return F(str(x))
def verify():
    L=500_000_000
    tau=F(1,10**7)
    h=r('.07')
    a,b=r('.16'),5
    lo=r('1.413')
    p,m=1+h,1-h
    assert 32**2/tau<110000**2
    assert 1-F(110000,L)>r('.9998')**2
    assert r('.00032')**2>tau
    assert r('1.4142')**2<2
    assert r('.9998')*(r('1.4142')-r('.00032'))>lo
    assert 6*r('1.001')**2/(1-F(110000,L))<r('6.1')
    # C0(3/4)= (sqrt(7/4)-1/2)/(3/4)
    assert (r('.5')+r('1.10')*F(3,4))**2>F(7,4)
    assert r('1.34')>F(4,3)
    assert r('1.34')**2<=a*r('3.35')**2
    assert r('1.415')/r('.9998')<r('1.42')
    assert 1/a< (r('2.51')*r('.9998'))**2
    # shift costs for H_l(1)
    assert (1+1+F(1,2)+F(1,6)+F(1,24))>r('2.7')
    assert 5*(1/(24*r('2.7')**2)+F(256,120*81)/r('2.7')**4)**2<r('.014')**2
    assert (1/p**2+1/m**2)/2 + h*r('.7')/4*(1/p**2-1/m**2)<r('1.012')
    assert 1+(a/p)**2<r('1.06')
    assert 1+(m/b)**2<r('1.06')
    assert 2/m**2<r('2.32') and (2+h)/p**2<r('2.32')
    assert (r('.8')/lo)**2/3<r('.11')
    # Escape bounds, including reflection distances on signed face diagonals.
    assert (2/r('1.60'))**2>F(3,2)
    assert 1+2*(r('1.415')-1)**2<F(3,2)
    assert (2/r('1.15'))**2>3
    for z,C,v,fac in [(r('1.6')*h,161,r('4.01'),6),(r('1.15')*h,526,r('4.73'),12)]:
        assert z**3*C*C>fac*fac
        assert v*v*z>r('1.34')**2
    print('record profile, potentials, shifts and escape estimates passed')
    # Logarithmic slopes of the explicit upper envelopes after the scale factor
    assert tau*25<F(1,10000)
    assert r('1.001')*(1-25*tau)>1
    # I_f
    def J(k):
        return sum(comb(3,i)*k**i*(F(1,3+2*i)+F(2,3+4*i)+a*a*(
                F(1,5+2*i)+(F(2,4*i-1) if i else 3))) for i in range(4))
    assert J(r('.42'))<r('1.92')
    assert J(1)<r('3.86')
    assert (r('3.86')-r('1.92'))*r('2.51')/r('.58')<r('8.5')
    assert 2*(1+a**2)**3<r('2.2')
    assert r('1.10')**3*(2*F(125,8)+r('2.2'))<45
    assert r('3.35')/r('1.10')<r('4.4') and r('8.5')/2<r('4.4')
    # I_l
    assert (F(15,8)+1+F(3,4)+F(3,7)+F(1,10))<r('4.16')
    assert m**-16<r('1.27')**5
    assert r('2.54')*r('1.04')**3/3+2+F(3,2)+F(3,4)+F(1,6)+F(8,3)<10
    assert r('4.16')*b*b+10<=114
    # I_P, four powers
    integral=sum(comb(4,i)*(F(1,3+2*i)+F(1,1+2*i)) for i in range(5))
    assert m**-49*integral**5<20**5
    print('integral bounds passed','J(.42)',J(r('.42')),'J(1)',J(1),'P integral factor',integral)
    # (a+b)^2 <= 1.12 a^2+(1+1/.12)b^2
    assert r('1.12')*r('1.06')<r('1.19')
    assert (1+1/r('.12'))*r('.11')**2*r('2.32')*20<r('5.25')
    assert r('4.73')/r('1.10')<r('4.4')
    assert r('6.1')*161*r('1.10')*(r('1.19')*45+r('5.25'))<r('16.1')**4
    assert r('6.1')*526*r('1.10')*(r('1.19')*114+r('5.25'))<27**4
    # Convex secant for exponent 5/4, concave tangent for 1/4
    assert r('16.1')**4*(1+r('4.4')*r('.6'))**5<(r('16.1')+110*r('.6'))**4
    assert 27*r('4.4')/4<30
    assert r('.903')**2 < p**-3
    for d in (0,2-lo):
        c=lo+d
        gap=(c-(r('2.014')+a*a*(c-1))**2/2)/r('.8')+r('1.903')-r('.8')*r('1.012')
        print('d',d,'required error lower bound',gap)
        assert gap>r('.297')+r('1.18')*d
    assert 149**4<L and 149*r('.297')>r('43.1') and 149*r('1.18')>140
    print('PASS excluding D >=',L)
if __name__=='__main__':verify()
