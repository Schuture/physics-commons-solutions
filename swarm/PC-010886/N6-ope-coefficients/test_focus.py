"""Direct check of the shifted coefficients and outward bounds."""
from focus import *
from radial import direct_jets
from positive import highs,lows
import time

def compare(L,ell,K,n):
    t=time.monotonic()
    C,fac,T=levels(ell,K,True)
    A,B,p,s=centered(T,K,n)
    err=radii(L,ell,K,B)
    scale,f,blocks=series(L,ell,K,True,C*s,fac,A,n+1)
    P=L+len(fac)+1
    assert len(err)==P
    a,b=CENTER.numerator,CENTER.denominator
    den=RADIUS.denominator
    count=0
    for sign,h in enumerate(blocks):
        S,g,ref=direct_jets(L,ell,K,True,bool(sign))
        assert f==g and S*s>0
        for x,y,r,q in zip(*h,*ref):
            for i in range(P):
                radius=0
                for j in range(K+1):
                    u,v=(sum(w[i+m*P]*comb(m,j)*a**(m-j)*b**(K-m+j) for m in range(j,K+1)) for w in (r,q))
                    if j<=n:
                        assert x[i+j*P]*S*s==scale*u and y[i+j*P]*S*s==scale*v
                        count+=2
                    else:
                        radius+=max(abs(lows(u,v)),abs(highs(u,v)))*den**(K-j)
                # Independently bound the neglected series in the original scale.
                assert radius*scale*64**K<=err[i]*S*s*UNIT
    print('PASS',L,ell,K,n,'exact coefficients',count,'and tails',round(time.monotonic()-t,2),flush=True)

def lower_check():
    # Exercise the same branch at smaller sizes for an independent exact comparison.
    from test_intervals import bary,dot,eval2
    from positive import make_legs
    from continuum import odd_combination
    from paired import short_legs,local_controls,lower,tables
    from random import Random
    import focus
    L,K,n=7,14,5
    h1,h2=F(43,45),F(29,30)
    z1,z2=CENTER,CENTER+RADIUS
    rng=Random(7371516)
    alpha=[[rng.randrange(-90,90) if k==2 or (m+v)%2 else 0 for m,v in indices(L)] for k in range(4)]
    ev,od=make_legs(L,alpha)
    # Temporarily select the short path. All test data are cleared afterwards.
    import paired
    precision=focus.mixed_digits,paired.mixed_digits
    old=focus.focused,focus.ORDER
    focus.focused=lambda *x: True
    focus.ORDER=n
    try:
        count=0
        for ell in (1,2,8):
            focus.mixed_digits=paired.mixed_digits=lambda L,ell:202 if ell==8 else 126
            A=direct_jets(L,ell,K,True)
            B=direct_jets(L,ell,K,True,True)
            W=odd_combination(A[2],B[2],od)
            ht=short_legs(L,(h1,h2),od,4)
            zt=zcontrols(L,K,ell,z1,z2,3)
            Q=lower(L,K,ell,ht,zt)
            P=L+len(A[1])+1
            factor=local_controls(L,h1,h2,4)[2]*zt[2]
            C,fac,T=levels(ell,K,True)
            e,_=triangular(L)
            ratio=F(C*e**2*4**(ell+K)*2**((L+1)//2)*CENTER.denominator**K,A[0])
            for s,t in [(F(0),F(0)),(F(1),F(1)),(F(3,7),F(2,3)),(F(2,5),F(9,10))]:
                h,z=h1+s*(h2-h1),z1+t*(z2-z1)
                w=[u*v for u in bary(4,s) for v in bary(3,t)]
                for k in range(P):
                    a,b=(eval2([row[k::P] for row in comp],h,z) for comp in W)
                    val=dot(w,Q[k])
                    require(val<=factor*ratio*lows(a,b),'end-to-end tail enclosure')
                    count+=1
        for a,b in ((z1-F(1,10**12),z2),(z1,z2+F(1,10**12))):
            try:zcontrols(L,K,1,a,b,3)
            except ArithmeticError:continue
            raise ArithmeticError('outside radius')
        print('PASS',count,'lower controls and rejection outside the radius')
    finally:
        tables.clear()
        focus.focused,focus.ORDER=old
        focus.mixed_digits,paired.mixed_digits=precision


if __name__=='__main__':
    for args in [(4,1,5,1),(7,2,8,4),(11,4,12,5),(13,5,16,7),(17,3,21,11)]:compare(*args)
    lower_check()
