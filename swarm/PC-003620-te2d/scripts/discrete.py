"""Small independent diagnostics for discrete.md. No proof depends on this code.

Enumerate local terms of order 2m with 4m+2 exposed signs, one
chosen charge vector and a fixed location x of the cancelling pair.
Only shared transfers changing orientation contribute in the local limit.
Evaluate the leading coefficients after division by (2*.3/pi)^(2m)
and including the angular Fourier phases. For a B step the local factor
is i*(-1)^(c-u)/(c-b), for a G step it is -i/(v-u). Include
the common factor i^(2m). Offsets are in the direction of the chosen vertex.
Separately check examples of actual rounded paths and rational approximation.
"""
import itertools
import math
import mpmath as mp
from collections import Counter, defaultdict
from fractions import Fraction as F

def alias(x,m=4):
    pos=Counter([1,2]*m+[x])
    neg=Counter([0,3]*m+[x])
    cnt={1:pos,-1:neg}
    def walk(s,u,steps,w,pth,q):
        for b,c in itertools.combinations(tuple(cnt[s]),2):
            if not cnt[s][b] or not cnt[s][c] or b==u or c==u or (b-c)%2==0: continue
            v=b+c-u
            a=w*F(1 if (c-u)%2==0 else -1,c-b)
            d=q-s*(b-u)*(c-u)
            cnt[s][b]-=1
            cnt[s][c]-=1
            word=pth+[(s,u,b,c,v,d)]
            if steps>1:
                yield from walk(-s,v,steps-1,a,word,d)
            if steps!=2 and cnt[-s][v]>0:
                cnt[-s][v]-=1
                if steps==1:
                    assert all(not val for z in [pos,neg] for val in z.values())
                    assert d==-2*m
                    yield a,word
                else:
                    for vv in tuple(cnt[-s]):
                        if cnt[-s][vv]>0 and (v-vv)%2==1:
                            cnt[-s][vv]-=1
                            yield from walk(s,vv,steps-2,a*F(1,v-vv),word+['S'],d)
                            cnt[-s][vv]+=1
                cnt[-s][v]+=1
            cnt[s][b]+=1
            cnt[s][c]+=1
    for sign in [1,-1]:
        for i in tuple(cnt[-sign]):
            cnt[-sign][i]-=1
            yield from walk(sign,i,2*m,F((-1)**m),[],0)
            cnt[-sign][i]+=1
def paths():
    overall=defaultdict(F)
    for x in range(-8,12):
        out=list(alias(x))
        rec=defaultdict(F)
        for a,v in out:
            rec[8-v.count('S')]+=a
            overall[8-v.count('S')]+=a
        print(x,len(out),'%.7f'%float(sum(rec.values())),{k:round(float(y),6) for k,y in rec.items()})
    print('total',float(sum(overall.values())),{k:round(float(y),6) for k,y in overall.items()})
    for x in [-400,-50,-11,11,12,33,101,501,1000]:
        cases=list(alias(x))
        large=[]
        for a,word in cases:
            if 'S' not in word and word[0][1]==x and word[-1][4]==x:
                assert a==F(1,81)
                large.append(a)
            else:
                # Here the normalization removed 2*.3/pi from every step.
                assert abs(a)<=F(2,abs(x))
        assert len(large)==2
        print('x',x,'positive repeats',len(large),'other terms',len(cases)-2,'sum',round(float(sum(a for a,_ in cases)),8))
    assert 2**16*5**18<10**18
    for t in (80,90,130,200):
        lower=10**(-10+t//2)/20
        assert lower-10**18*(23+2*(math.log(4*10**7)+t*math.log(10)))>1
    for m in range(2,9):
        cnt=0
        sz=2**(4*m)*5**(4*m+2)
        assert sz==25*10**(4*m)
        diff=F(10**(7*m),20*m)-sz*124*m
        assert diff>4
        assert 23+2*(math.log(8*m*10**6)+20*m*math.log(10))<124*m
        for x in [-42,-11,-1,1,4,6,11,13,52]:
            large=0
            for a,w in alias(x,m):
                cnt+=1
                if abs(x)>10:
                    if 'S' not in w and w[0][1]==x and w[-1][4]==x:
                        assert a==F((-1)**m,3**m)
                        large+=1
                    else:assert abs(a)<=F(2,abs(x))
            if abs(x)>10: assert large==2
        # Test the only other possible mass, 2m+1 per sign.
        swaps=0
        for u,v,w in itertools.permutations([i for i in range(-15,16) if i],3):
            # Negative masses at 0 (m) and w (m+1). Positive at u,v.
            if m*u+(m+1)*(v-w):continue
            swaps+=1
            assert abs(abs(m*u*u+(m+1)*(v*v-w*w))-4*m)>=m
        print('moment',m,'sampled local terms',cnt,'other mass configurations',swaps)

def actual(order=4):
    mp.mp.dps=60
    n=10**13+1
    h=mp.pi/n
    r=mp.sqrt(1+mp.mpf('.259')*h*h)
    c=mp.mpf('1e-6')
    gam=c*h*h
    def v(j):
        p=r*mp.exp(1j*(j%(2*n))*h)/gam
        return gam*mp.mpc(mp.nint(p.real),mp.nint(p.imag))
    def g(l):
        return mp.mpf('.3')*(-1)**((abs(l)-1)//2)/(n*mp.sin(abs(l)*h/2))
    worst=mp.mpf(0)
    least=mp.mpf(1)
    nr=0
    # Include both sides of both semicircle cuts.
    for a in (0,17,n//3,n-2,n+1,2*n-16):
        for x in (11,24,125,999):
            for ori in (1,-1):
                j=a+x+(0 if ori==1 else n)
                start=j
                ell=0
                p=v(j)
                ex=Counter()
                wt=mp.mpf(1)
                for it in range(2*order):
                    sign=ori*(-1)**it
                    u=x if it%2==0 else 3-x
                    b,d=(1,2) if sign==1 else (0,3)
                    i,l=b-u,d-u
                    assert i*l!=0 and (i-l)%2==1
                    j1=j+n+i+l
                    for q,mul in ((j,-1),(j+i,1),(j+l,1),(j1,1)):
                        ex[q%n]+=mul*(-1)**(q//n)
                    delta=(v(j)+v(j+i+l)-v(j+i)-v(j+l))/(h*h)
                    assert abs(delta)<2*x*x
                    ell+=delta
                    p1=p-v(j+i)-v(j+l)
                    assert abs(p1-v(j1)-h*h*ell)<mp.mpf('1e-45')
                    dot=(p.conjugate()*p1).real/abs(p*p1)
                    assert dot<mp.mpf('-.99999')
                    wt*=g(l-i)*dot
                    j,p=j1,p1
                assert all(val%order==0 for val in ex.values())
                assert sum(abs(val) for val in ex.values())==4*order
                assert j%(2*n)==start%(2*n)
                assert abs(sum(k*v(q) for q,k in ex.items())+h*h*ell)<mp.mpf('1e-45')
                assert abs(ell/c-mp.mpc(mp.nint(ell.real/c),mp.nint(ell.imag/c)))<mp.mpf('1e-20')
                worst=max(worst,abs(ell+2*order*mp.exp(1j*a*h)))
                least=min(least,(-1)**order*wt)
                nr+=1
    assert worst<.000005*order and least>10**(-3*order)
    print('moment',order,'checked',nr,'rounded paths. Maximum shift error',float(worst),'minimum signed product',float(least))

def resolvent(order=4):
    # The full rational approximation with scaled-down parameters.
    D=F(1)
    b=F(3,4)
    w=F(1,10)
    C=F(2)
    n=0
    bound=lambda n:2*order*D**(2*order)*(1-b*b/(D+1)**2)**(n+1)
    while bound(n)>1/(8*C):n+=1
    for x in [F(z,100) for z in range(-100,101)]:
        if abs(x-w)<b:continue
        t=1/(x-w)
        q=b*b*t*sum((1-b*b*t*t)**j for j in range(n+1))
        assert abs((q*(1+w*t))**(2*order)-x**(2*order))<=bound(n)
    a=F(1,10**4)
    for j in range(1,13):
        nodes=[w+r*a for r in range(j)]
        coeff=[1/math.prod(z-y for y in nodes if y!=z) if j>1 else F(1) for z in nodes]
        assert sum(map(abs,coeff))==(2/a)**(j-1)/math.factorial(j-1)
        for x in [F(-1),F(-4,5),F(9,10),F(1)]:
            p=1/math.prod(x-y for y in nodes)
            assert p==sum(v/(x-z) for v,z in zip(coeff,nodes))
            assert abs(p-(x-w)**(-j))<=a*j*j*b**(-j-1)
    print('resolvent approximation n',n,'error bound',float(bound(n)),'partial fractions checked through degree 12')
def phase_test():
    import numpy as np
    rng=np.random.default_rng(6143)
    for p in range(1,9):
        theta=2*np.pi*np.arange(200)/200
        powers=np.exp(1j*np.outer(np.arange(1,p+1),theta))
        a=(rng.uniform(-1,1,p)+1j*rng.uniform(-1,1,p))/(8*p)
        density=1+2*np.real(a@powers.conj())
        assert min(density)>.5 and max(abs(powers@density/len(theta)-a))<1e-14
    for n in (3,5):
        # An arbitrary non-symmetric independent phase law on 5th roots.
        # Check centering and the paired-support variance bound for a
        # toy polynomial by summing over all assignments.
        ids=np.array(list(itertools.product(range(5),repeat=n)))
        mu=np.array([.1,.04,.18,.39,.29])
        probs=np.prod(mu[ids],axis=1)
        ex=rng.integers(-2,3,(40,n))
        ex[abs(rng.standard_normal(ex.shape))<.8]=0
        ex[0]=0
        q=np.exp(2j*np.pi/5)
        chars=q**(ids@ex.T)
        a=probs@chars
        calc=np.prod(q**(ex[:,:,None]*np.arange(5))@mu,axis=1)
        assert max(abs(calc-a))<1e-13
        cov=(chars-a).T.conj()@(probs[:,None]*(chars-a))
        overlap=abs(ex)@abs(ex).T>0
        assert np.max(abs(cov[~overlap]))<1e-13 and np.max(abs(cov))<=2
    print('Fourier interpolation cube and centered disjoint-support tests passed')
if __name__=='__main__':
    paths()
    for order in (2,3,4,6):
        actual(order)
        resolvent(order)
    phase_test()
