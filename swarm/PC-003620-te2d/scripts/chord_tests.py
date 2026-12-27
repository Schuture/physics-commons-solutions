"""Small checks on the infinite tails and box constants."""
import numpy as np
from math import log,sqrt
from fractions import Fraction as F
rng=np.random.default_rng(81921)
def bounds():
    for r in (180,700):
        k=2*np.log2(r)
        minus=.382*(1.03+.36*(3*k+14)/r)
        plus=.382*(.56+2.05+.056+(.18+(1+log(2*r))/14+(1.875+.175*k)/4)*(3*k+14)/r)
        print('weighted interval mass majorants using R',r, 'minus',minus,'plus',plus)
        assert minus<.45
        if r>=700:assert plus<1.11
    assert sum(2**(-j-1)*(1.44+.175*(j+5)) for j in range(6,100))<.056
    r=180
    a=.382*1.42*((3+8.7+1/179)*180/(4*179)+(3+8.7)/(4*180)+.7/2+8.7*180/(4*179**2))
    b=.382*1.42*1.00001*(180/(8*179**2)+.7*180/(4*179)+181/180*(.5/180+.25))
    print('reciprocal mass times root Z, coarse upper bounds',a,b)
    assert a<2 and b<.25
    assert (1.001*.46/.48+.0026)<.9999
    assert (1.001*1.12/1.2+.0026)<.9999
    assert (1/1.003+.0026)<.9999
    assert 1.1*(.01705/64+.00205)<.0026
    print('high-row factors',1.001*.46/.48+.0026,1.001*1.12/1.2+.0026,1/1.003+.0026)
def boxes():
    pars=[(u,.92,.3,0.) for u in (.0409,.065,.12,.16,.18)]+[(u,.36,.3,0.) for u in (.22,.185,.1809,.1812)]+[(.23,.35,.45,.15),(.22,.35,.375,.075)]
    score=0
    for u,t,A,c in pars:
        th=t/(1+t)
        B=(1+1/t)*A*A/u-u*(1-th/4)
        K=A*A/t+th*u*u/4
        assert B<6 and K-u*u/4>.08
        def m(y):
            z=y-c
            return np.maximum(0,(z+B)/(z*(z-u)+K))
        y=np.geomspace(64,1e15,400)
        assert np.max(m(y)*y)<1.1
        assert m(y[y>=131072])[0]*y[y>=131072][0]<1.001
        a=rng.uniform(-B+c,50,10000)
        b=a+rng.uniform(.00001,.4,10000)
        v=a+(b-a)*rng.uniform(size=len(a))
        p=np.clip(c+.5*u,a,b)-c
        bd=np.maximum(m(a),m(b))*(1+(a-b)**2/(4*(p*(p-u)+K)))
        score=max(score,(m(v)/bd).max())
        assert np.all(m(v)<=bd+1e-12)
    print('worst interpolation ratio in sampled bins',score)
def center():
    # Fixed i,l with x in narrow and wide boxes. Sample the enclosure endpoints.
    n=10000
    m=rng.integers(-1000,1000,n)
    l=m+2*rng.integers(-10000,10000,n)+1
    s=2*rng.integers(2,size=n)-1
    for a,b in [(0,10),(0,10010),(199999,300001),(499599,500003)]:
        def v(x): return s*(518000+2*10**6*m*l-2*x*(m+l)+2*x*x//10**6)
        low=np.minimum(v(a),v(b))
        hi=np.maximum(v(a),v(b))
        if a<500000<b:
            use=m+l==1
            low[use]=np.minimum(low[use],v(500000)[use])
            hi[use]=np.maximum(hi[use],v(500000)[use])
        x=rng.uniform(a,b,n)*1e-6
        exact=s*(.518+2*(x-m)*(x-l))*1e6
        assert np.all(exact+10.001<=hi+12) and np.all(exact-10.001>=low-12)
    print('sampled stationary-point enclosures passed')
if __name__=='__main__':
    bounds(); boxes(); center()
