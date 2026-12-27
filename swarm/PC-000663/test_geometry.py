"""Checks for the dyadic activation argument using disjoint witnesses.

Enumerate disjoint certificates in a finite product law (including repeated
labels). Also exercise path and collar estimates and the dyadic tail bounds.
"""
from collections import defaultdict
from itertools import product
import numpy as np
from math import exp,expm1,log,sqrt

def disjoint():
    # Toy interval witnesses on a Bernoulli line. Each has a dyadic weight.
    n=9
    laws=np.array([.06,.1,.13,.07,.08,.05,.13,.03,.07])
    event_count=defaultdict(float)
    witness_count=defaultdict(float)
    moment=0.
    lam=.035
    for x in product(range(2),repeat=n):
        prob=np.prod(np.where(x,laws,1.-laws))
        w=[]
        for j in range(n):
            for z,seq in [(2,(1,0)),(4,(0,1)),(4,(1,0,1))]:
                if x[j:j+len(seq)]==seq:
                    w.append(((j//z,z),z,((1<<len(seq))-1)<<j))
        for t in {y[0] for y in w}: event_count[t]+=prob
        certs={()}
        def visit(tags,mask,i):
            for j in range(i,len(w)):
                t,z,A=w[j]
                if A&mask: continue
                row=tuple(sorted(tags+(t,)))
                certs.add(row)
                visit(row,mask|A,j+1)
        visit((),0,0)
        for a in certs: witness_count[a]+=prob
        weight=max(sum(z for i,z in a) for a in certs)
        moment+=prob*exp(lam*weight)
    mx=0.
    for tags,p in witness_count.items():
        upper=np.prod([event_count[t] for t in tags])
        assert p<=upper+1.e-12
        if len(tags)>=2: mx=max(mx,p/upper)
    bound=1.
    for key,p in event_count.items():
        z=key[1]
        assert p*exp(2*lam*z)<1.
        bound*=1.+p*expm1(2*lam*z)/(1.-p*exp(2*lam*z))
    assert 1<moment<bound
    assert any(len(set(x))<len(x) for x in witness_count)
    print("BKR disjoint arrays",len(witness_count),"largest multi ratio %.8g weighted max %.8g bound %.8g"%(mx,moment,bound))

def path():
    rng=np.random.default_rng(543141)
    K=100
    count=0
    for R in (1.,1.95,3.8,6.,26.,57.,123.):
        for _ in range(300):
            H=500
            # Disjoint active family via random consecutive lengths.
            start=0; old=[]; new=[]
            while start<H:
                i=start+rng.integers(0,20)
                if i>=H: break
                end=min(H,i+rng.integers(1,50))
                old.append((i,end)); start=end
            start=0
            while start<H:
                i=start+rng.integers(0,30)
                if i>=H: break
                end=min(H,i+rng.integers(1,55))
                new.append((i,end)); start=end
            if not new: continue
            def w(x): return max(R/2.,x[1]-x[0])
            def cover(S):
                return {i for a,b in S for i in range(a,b)}
            if not old: continue
            primary=max(old,key=w)
            C=cover([primary])
            others=[s for s in old if s!=primary]
            separate=[s for s in new if not C&cover([s])]
            vmax=max(max(R,s[1]-s[0]) for s in new)
            wu=max(len(cover(old+new)),R/2.)
            charged=max(sum(w(s) for s in others),sum(max(R,s[1]-s[0]) for s in separate))
            assert wu<=w(primary)+2*charged+2*vmax
            # Fusion with an arbitrary primary.
            gaps=rng.uniform(0,100*K*R,len(others))
            assert max(len(cover(old))+sum(gaps),R)<=w(primary)+(1+200*K)*sum(w(s) for s in others)+R
            # If the central spot is light, it alone bounds a bad-collar output.
            added=rng.uniform((K-2)*R,50*K*R)
            central=rng.uniform(0,2*R)
            assert central+added<=(4+100*K)*max(central,R/2.)
            assert added-24*R>added/2.
            count+=1
    for R in np.geomspace(1,1.e12,200):
        seq=1.9**np.arange(int(log(R)/log(1.9))+1)
        assert sum(np.sqrt(seq))<4*np.sqrt(R)
    print(count,"overlap/union, collar, and geometric path bounds passed")

def tails():
    # Test actual size hierarchies in logs to avoid tiny probabilities.
    rho=1./(5000.*100)
    B=4./rho
    eta=1.e-14
    assert 2*B*eta<.5
    rng=np.random.default_rng(77009)
    largest=0.
    for alpha in [1.,2.,7.,.35]:
        for power in (60,100,300,500,740):
            j=np.arange(power-46)
            if not len(j): continue
            u=np.exp2(j-power)
            assert max(u)<eta
            for p in [1.e-64/(1.+j)**1.002,1.e-70*2.**(-.01*j),1.e-71*rng.random(len(j))]:
                a=np.logaddexp.reduce(np.log(p)+alpha*np.log(u))
                tL=-B*a
                g=p*np.exp(2.*u*tL)
                assert np.max(g)<.5
                assert np.max(g/(p**(1.-2.*B*u)*np.exp(-2.*B*alpha*u*np.log(u))))<1.+1.e-11
                cost=np.sum((3/u+2)*np.log1p(p*np.expm1(2.*u*tL)/(1.-g)))
                assert cost<rho*tL/2.
                assert cost-rho*tL<=2*a
                largest=max(largest,cost/(rho*tL))
    h=np.arange(601)
    F=1e-9*np.exp2(-h/40)
    A=np.array([sum(F[:i+1]*2.**(-.2*(i-np.arange(i+1)))) for i in h])
    assert np.sum(A)<=np.sum(F)/(1.-2.**-.2)+1.e-20
    assert np.sum(A*A)<np.sum(A)**2
    print("tilt and convolution estimates passed, largest relative cost %.6g"%largest)

if __name__=="__main__":
    disjoint()
    path()
    tails()

