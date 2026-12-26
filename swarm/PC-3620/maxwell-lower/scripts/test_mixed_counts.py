"""Quantitative checks for horizontal phase reuse and vertical density counting."""
from math import log,pi,sqrt
import numpy as np
def count():
    for d in [.16,.09,.05,.03,.02]:
        a=d**2.02
        M=int(a**-2);N=int(d**-3)
        s=(np.arange(N+1)/N*1.1)**2
        # Displace frequencies by d. Near s=1 displace by d^2 only.
        rng=np.random.default_rng(2026)
        S=np.sqrt(s)
        S+=rng.uniform(-1,1,len(s))*np.where(s<.8,d,d**2)
        s=S*S
        q=0;w=0;actual=0
        for k in np.geomspace(d**1.6,1.01,70):
            center=1.-s-k*k
            B=2*k*a
            lo=np.sqrt(np.maximum(0,center-B));hi=np.minimum(2*k,np.sqrt(np.maximum(0,center+B)))
            good=(lo<=2*k)&(center>=-B)
            # integer free labels, resolution a with tolerance O(k*a)
            num=np.maximum(0,np.floor((hi+a)*M)-np.ceil(np.maximum(0,lo-a)*M)+1)
            ratio=num[good].sum()/(N*M*k*d*sqrt(a))
            q=max(q,ratio)
            w=max(w,((1-s>=-d*d)&(1-s<=5*k*k)).sum()/(N*k))
            actual+=num[good].sum()
        print("d",d,"M",M,"N",N,"max count / (MNkd√a)",q,"max other-axis count / Nk",w)
        assert q<1e3 and w<1e2 and actual>0
def budgets():
    for R in [100,1000,100000]:
        K=20*R
        # At a much smaller scale than the theorem's threshold, check log inequalities
        for h in [1.e12,1.e30,1.e100]:
            L=log(h)
            assert 1.e6*L<h/10
            assert (2*R+2-1.6*R)*(h-1)>1.e5*L
            assert (.2*R-1)*(h-1)>1.e5*L
            assert 15*R*(h-1)>(9*R+10)*h
            assert (K-2)*(h-1)> (9*R+20)*h
            # log lengths, coarse growth and counts
            assert 1.e-12*h**3>100*K
            assert log(10**80)+10*L<40*L
            assert log(10**18)+3*L<10*L
            assert 15*L<1.e-3*h
            assert 100*K*L>60*K
        print("R",R,"power at t^(9R+12)",9+12/R,"residual degrees left",K-2-(9*R+12))
def carrier_grid():
    # dyadic primary and flat compensation zones scaled to a tractable model
    for d in [.02,.012,.008]:
        grid=[];D=3*d
        while D<1:
            for sg in [1,-1]:
                x=np.linspace(D,2*D,int(np.ceil(5/d))+1)
                y=.5+sg*x
                grid.extend((v,D) for v in y if d/5<=v<=1.2)
            D*=2
        cost=sum(1/(d*D) for _,D in grid)
        for r in [0,.5*d,d]:
            for s in np.linspace(d,1.08,130):
                if abs(s+r-.5)<3*d:continue
                z=min(abs(v-s-r)/(d*D) for v,D in grid)
                assert z<.3
        print("scaled TM grid d",d,"cost*d^3",cost*d**3)
        assert cost*d**3<20
if __name__=='__main__':count();budgets();carrier_grid()

