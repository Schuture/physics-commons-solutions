"""Arithmetic audit, including rigorous interval comparisons. No estimate is needed by a proof."""
from mpmath import mp, iv
mp.dps=80
iv.dps=65
v=iv.mpf
sqm=iv.sqrt
def compare(tag,left,right):
    assert left > right, (tag,left,right)
    print('pass',tag)
def h2(x):
    return -(x*iv.log(x)+(1-x)*iv.log(1-x))/iv.log(v(2))

compare('matrix norm tail against net',v(25),3*iv.log(9))
compare('Hamming net constant', v('0.1'),iv.log(201)/iv.log(2)/1000+h2(v('0.0004')))
compare('basis overlap m=1',sqm(v('.99'))-v('.1'),v(2)**v('-.4'))
compare('absolute two-body Gaussian tilt error budget',v(400000),36+28800*sqm(v(27))+v(315000)/2)
compare('Taylor coefficient of small inverse square root',v(5),
        v(3)+v(3)/8*(v(8)/7)**v('2.5')*v('1.5')**2)
compare('two-body row union, worst m=1',-iv.log(iv.e*v('1e-8'))/8,iv.log(4))
lam=v(1)/2000
compare('internal sign gain',lam/(40*sqm(v(3)))-10*lam**2,v('4e-6'))
compare('cross gain',v('1e-4')/(5*sqm(v(3))),v('1e-5'))
compare('uniform gamma, small t',v('1e-5')-25*v('2e-7'),v('1e-13')*(1+v('2e-7')))
compare('uniform gamma, larger t',v('4e-6')*v('2e-7')/(1+v('2e-7')),v('1e-13'))
compare('controlled signal',v(1)/(72**2 * 400),v('1e-7'))
compare('polarized signal',2/(sqm(v(3))*80**2),v('1e-7'))
compare('feasibility',v(1)/4,v(1)/16+v(96)/1024)
compare('two-body remainder',v(2000),v(20)*32*(1+sqm(v(3)/2)))
compare('rotation gain / mu^2',v(1)/(8*32000)-v(2000)/32000**2,v('1e-6'))
compare('net and grid losses',1-v(81)/200-v(60)/240,v(1)/4)
for gam,goal in [('1e-6','1e-57'),('1e-13','1e-85')]:
    mu=v('1e-6')*v('1e-7')*v(gam)**2
    compare('gap '+goal,v('1e-6')*mu**2/4,v(goal))
    delta=mp.mpf(goal)/(6*mp.sqrt(3))
    s=(delta/18000)**2/mp.log(2)
    print('balanced half gap delta, entropy bound',mp.nstr(delta,14),mp.nstr(s,14))
for h,tst in [(61,'1e-25'),(89,'1e-39')]:
    mu=v(tst); n=v(10)**(h+5)
    compare('explicit derivative coefficient '+str(h),2*mu**2/(iv.pi**2*8**2*8000**2),4*v(10)**(-h))
    compare('size for Chebyshev '+str(h),n*mu**2,v(128000))
    compare('prefactors '+str(h),n*v(10)**(-h),v(1000)+6*iv.log(n))
compare('row tail margin',-iv.log(iv.e*v('1e-8'))/8-iv.log(4),v('0.5'))
# Independent evaluation of the input's constants.
L=mp.mpf(20)
gamma=1/(36*mp.sqrt(6)*L)
a=gamma/144
eta=a/L**2
b=min(gamma/(3*L),a**2*eta**2)
c4=b*mp.mpf('1e-6')/24
C2=3*L*100
gap=c4**2/(16*C2)
print('referee delta and s',mp.nstr(gap/2,14),mp.nstr((gap/(60*L))**4,14))
