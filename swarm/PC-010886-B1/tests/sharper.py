"""Rational checks for the stronger analytic reflection estimate. Standard library."""
from fractions import Fraction as F
import math
def f(s): return F(str(s))
def check():
    # q in the window [exp(-15000),exp(T+6)]
    T=60_000_000
    q=f('.000612')
    rho=f('.000001')
    c=f('.0015')
    lam=f('.081')
    # Tetrahedron on the stereographic chart. pi > 3.14, 0.61 < a < 0.62.
    assert f('.61')**2<F(3,8)<f('.62')**2
    assert 4/(f('3.14')**2*f('.61')**3)<2
    assert 16*f('.62')**3/(3*f('3.14')*20**3) + 4*F(4*22,7*3)*2*F(1,10**9)<f('.001')
    assert (1+q)/f('.9999')<f('1.001')
    assert ((1+q)/f('.9999'))**2 < f('1.002')
    # M6 uses a weaker factor than U1. eps=10^-60.
    assert F(3,2)*(1+q)**2+401*4*F(22,7)*10**48*F(1,10**60)*(1+q)**2<f('1.504')
    assert f('.999')**2/(8*f('1.002')**2*f('1.504'))>lam*(1+rho)
    assert lam*rho/4>f('1.002')/T
    assert f('1.002')/lam < 13
    assert 52**3<150000
    assert 1+c*(11000-2)>13
    # Reflected derivatives and centered cubic test
    assert 6/f('.9999')**8<f('6.01')
    assert f('6.01')*F(3,4)**5*15*f('1.001')**3/4 < f('2.35')**2
    target=f('.000095')
    assert f('2.35')**2*q/T < (lam*target)**2
    assert (q*f('.99')-q*q/2)/(T+15006)>F(1,10**11)
    print('tetrahedron, window, RP and final strict margin verified')
    # Projection inequalities
    assert f('.577')**2<F(1,3) and f('.816')**2<F(2,3)
    assert f('1.414')**2<2<f('1.415')**2
    assert (1+2*(f('1.415')-1)**2)<F(3,2)
    assert 6*f('.577')>2+f('1.415')
    assert f('.373')**2>F(5,36)
    assert (1-f('.28')**2)/2 > (f('.28')*(1+f('1.415')))**2
    assert f('1.414')*(f('.577')-F(1,6))-f('.373')*(1+f('.28')/3)>f('.17')
    assert f('.577')-F(2,6)>f('.17')
    assert F(2,3)*(f('.86')**2-F(1,3)) > (f('.18')+F(1,3))**2
    # W differentiated. |grad(W)| <= 2rho, Delta(W) <= 4.25rho.
    assert 8*f('4.25')==34 and F(8)*f('1.415')<f('11.4')
    # Angles at the tested point. 2.38= a rational lower bound for 1.5*4^(1/3)
    assert (f('2.38')/F(3,2))**3<4
    assert (1+(f('.86')**(-2)-1)/3)**3 / f('.86')>f('1.17')**3
    # Inactive correction and h >= D/6
    assert (34+f('11.4')*6)*rho < f('.01')*F(1,4)**2/6
    # Use a common conservative factor of 0.989.
    assert (34+f('11.4')*6)*rho < f('.011')*F(1,4)**2/6
    def inactive(h,r,gain=1):
        return f('.989')*f('2.38')*r*h**3*min(2*h/3,r/2)*gain/9
    near=inactive(F(1,6),f('.636'),f('1.17'))
    big=inactive(f('.18'),f('.636'))
    small=inactive(f('.566'),f('.25'))
    assert min(near,big,small)>target
    print('inactive at maximal gap, lower bounds', near,big,small)
    # Two pairs at t <= .373
    assert lam*f('.8')**2/f('1.002')>f('.22')**2
    assert f('.22')**3 < f('.1')
    assert f('.71')**3<f('.373')
    assert min(f('.22')*(1-F(3,2)*f('.22')**3)**2,f('.71')*(1-F(3,2)*f('.373'))**2)>f('.13')
    assert (34*f('.373')**2+f('11.4')*f('.373')/f('.28'))*rho < f('.011')*2*(1-F(3,2)*f('.373'))**2/9
    pairs=f('.989')*2*f('.13')*f('.28')**3*f('.17')/9
    assert pairs>target
    print('two-pair lower bound',pairs)
    # Activation of the log correction. R>=1, R' <= c, R'-R'' >= -c/3.
    assert F(1)-c>=f('.998')
    assert (34+f('11.4')*F(3,2))*rho*f('1.01')<f('.00006')
    assert sum(F(6**i,math.factorial(i)) for i in range(12))>400*F(9,10)
    assert 1+c*6<f('1.01')
    assert F(1,360*3)<f('.001')
    assert (34+f('11.4')/f('.999'))*rho*13<f('.0006')
    large_R=(c*(1-F(1,360))*(1-3*F(1,360))*f('.999')**2-f('.0006'))*f('.815')**3/2
    assert large_R>target
    bounds=[large_R]
    for a,b in [(0,'.04'),('.04','.06'),('.06','.1'),('.1','.14'),('.14',F(1,3))]:
        a,b=f(a),f(b)
        z=3*b/(1-b)
        right=c*((1-z)*(1-3*z)*(1-b)**2 if b<=f('.1') else -F(1,3)/(1-b)**2)
        lower=(f('.998')*a*a/6+right-f('.00006'))*(f('.816')-b)**3/2
        bounds.append(lower)
        assert lower>target,(a,b,lower)
    print('active log correction, lower bounds',*bounds)
    print('weakest geometric bound',min(near,big,small,pairs,*bounds),'target',target)
    print('PASS')
if __name__=='__main__':check()
