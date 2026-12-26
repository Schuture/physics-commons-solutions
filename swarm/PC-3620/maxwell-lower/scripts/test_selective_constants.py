"""Numerical checks of constants in the selective construction. Logs natural."""
from math import log,pi,ceil
import numpy as np
least={}
def test(s,ratio):
    assert ratio>=1-1e-9,(s,ratio)
    least[s]=min(least.get(s,1.e50),ratio)
for H in np.geomspace(1e6,1e30,90):
    h=float(H); z=log(h)
    test('power reserve',(h-1)*.15/(10000*z))
    test('K',(7*z)/(log(1.e12)+5*z))
    test('r',(6*z)/(log(2.e11)+4*z))
    test('J bound',h/((2*h+500*z)/(log(1e11)+4*z)+1))
    test('offset levels',400*z+200*z>500*z)
    test('length L',(5*(h-1))/(4*h+707*z))
    test('sampling duty',(1-50/(100*h))*(1-1/h)/((1-2/h)*(1+.25/h)))
    test('site reserve',10*z/log(8*2.**64))
    test('product T ratio',((200-135-22)*z-log(1.e12))/(18*log(10)+2*z))
    test('packing',.5/((2*(2048+10)/32768)+4/(1024*h)+1.e-6))
    test('smoothing cutoff length',h**2/65536)
    test('step derivative',h**3/(1.e10*h))
    test('homological inverse',h/1.e4)
    test('carrier contraction',h**6/(2.e4*(102*h**4+100)))
    test('residual gain',100*h*6*z/(3000*h+500*z))
    test('slow contraction',h**4/1e4)
    test('complex phase residue',h/100)
    test('inactive length reserve',(96*z)/(log(8)+92*z))
    test('carrier count per sweep',6*z/log(2000*1e12))
    test('carrier length logarithmic cost',(20*z)/(log(2000*1e12)+5*z))
    test('offset jumps',60*z/(log(202)+49*z))
    test('growth exponent active',(h**3/1000)/(500*h))
    test('growth exponent inactive',(1e-8*h**5/100)/(500*h))
    test('grids near min physical momentum',h/16)
    test('two-point derivative loss',(.49*.98/.69-.51*1.02/1.31)/.25)
    test('LLL triple margin',2000*z/((370+590+50)*z+log(100)))
    test('LLL pair margin',1000*z/((370+220+50)*z+log(100)))
    test('Rolle roots',(h**6-1)*log(50)/(h**4+10*h))
# Baseline primary core comparison and power constants.
for eta in np.geomspace(1e-7,1e-12,50):
    test('Floquet expansion',1e-4/(2.e-5*pi/4+10*eta))
for key,num in least.items():print('%-39s %.9g'%(key,num))
