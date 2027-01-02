"""Exact summation with numerical evaluation of two grouped readouts sharing
the same phase estimate. Three stations, including all nuisance columns.
Each pilot batch is a cluster (continuous coalescent-tag limit). The two
batches, and the two groups that share them, are at separate times.
"""
from functools import cache
from itertools import product
from math import comb,prod
from mpmath import mp
from check_optics import visibility,show
from pilot_moments import moments,multiset
import argparse

def add(v,w):
    return tuple(r+s for r,s in zip(v,w))

def test(q,alpha,delta):
    d=delta**2
    lam=d**(-2/alpha)
    L=1/lam
    H=lam**(-1/(alpha+1))
    v=H**alpha
    n=max(1,int(mp.floor(1/(8*v)+mp.sqrt(mp.eps))))
    dt=[0,L/8,7*L/8][:q]
    group=tuple(tuple(s*H/8+x for x in dt) for s in (5,7))
    assert group[0][-1]<group[1][0] and group[1][-1]<H
    # The variance convention matches local Gaussian simulation with four dilations.
    m=3
    cols=(2,3,4)
    pilot=(0,H/4)
    pm=moments(m,n,delta,cols)
    @cache
    def split(powers):
        # Average over two equal, independent batches conditional on their phases.
        # Coefficients are stored by the second batch's phase frequency.
        data={}
        for idx in product(*(range(a+1) for a in powers)):
            left=tuple(a-b for a,b in zip(powers,idx))
            f,fx,fy,fz=pm(left)
            g,gx,gy,gz=pm(idx)
            if not f or not g:continue
            w=mp.mpf(prod(comb(a,b) for a,b in zip(powers,idx)))/2**sum(powers)
            p,r=idx[0]-idx[2],idx[1]-idx[3]
            key=(-p-r,p,r)
            row=data.setdefault(key,[mp.zero]*4)
            row[0]+=w*f*g
            for j,(a,b) in enumerate(((fx,gx),(fy,gy),(fz,gz)),1):
                row[j]+=w*(f*b+g*a)
        return tuple((z,tuple(val)) for z,val in data.items())
    a=multiset(m,q,1)
    b=multiset(m,q,2)
    labels=tuple(sorted(set(a)|set(b)))
    u=mp.matrix([mp.mpf(a.get(x,0)) for x in labels])
    w=mp.matrix([mp.mpf(b.get(x,0)) for x in labels])
    rows=[u*u.T,mp.j*(u*w.T-w*u.T),w*w.T]
    cnt=[(x.count(1),x.count(2)) for x in labels]
    @cache
    def entry(ix,iy):
        x,y=labels[ix],labels[iy]
        args=[delta*(s-t)/2 for s,t in zip(y,x)]
        f=[visibility(t).real for t in args]
        val=mp.fprod(f)/3**q
        der=tuple(val*mp.fsum(visibility(x0,l)/b for x0,b in zip(args,f)) for l in cols)
        charges=tuple(tuple(int(s==c)-int(t==c) for c in range(3)) for s,t in zip(y,x))
        return cnt[ix]+cnt[iy],charges,val,der

    @cache
    def kernel(x,y):
        return 4**alpha*(x**alpha+y**alpha-abs(x-y)**alpha)
    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))
    @cache
    def attenuation(times,charges):
        # Half the within-readout variance, and cross terms coupling it to
        # each unit station charge of the second pilot batch.
        h=mp.fsum(kernel(t,u)*dot(a,b) for t,a in zip(times,charges)
                   for u,b in zip(times,charges))/2
        return h,tuple(mp.fsum(kernel(t,pilot[1])*q[i] for t,q in zip(times,charges))
                       for i in range(3))
    @cache
    def average(times,charges,powers,grad=False):
        h,slopes=attenuation(times,charges)
        t=kernel(pilot[1],pilot[1])/2
        row=[mp.zero]*(4 if grad else 1)
        for z,vals in split(powers):
            factor=mp.exp(-h-t*dot(z,z)-dot(slopes,z))
            for j in range(len(row)):row[j]+=factor*vals[j]
        return row
    pairs=list(product(range(len(labels)),repeat=2))
    def solve(times):
        J=mp.zeros(3)
        mean=mp.zeros(3,1)
        for x,y in pairs:
            powers,Q,f,df=entry(x,y)
            base,*grad=average(times,Q,powers,True)
            for i,A in enumerate(rows):
                mean[i]+=A[x,y]*f*base
                for j,l in enumerate(cols):
                    J[i,j]+=A[x,y]*(df[j]*base+grad[j]*f)/delta**l
        assert max(abs(t.imag) for t in J)<mp.sqrt(mp.eps)
        J=J.apply(mp.re)
        assert abs(J[0,1])+abs(J[2,1])<mp.sqrt(mp.eps)
        h=J**-1
        assert mp.norm(h*J-mp.eye(3))<mp.sqrt(mp.eps)
        a=sum((h[2,i]*A for i,A in enumerate(rows)),mp.zeros(len(labels)))
        mu=(h*mean)[2]
        # Measure the actual Hermitian sum spectrally, with conditional second
        # moment containing one extra |g|^2 factor for the intermediate word.
        sec=mp.zero
        for x,y in pairs:
            powers,Q,f,_=entry(x,y)
            for t0,c in enumerate(cnt):
                sec+=a[x,t0]*a[t0,y]*f*average(times,Q,add(powers,c+c))[0]
        var=sec-mu**2
        assert abs(var.imag)<mp.sqrt(mp.eps) and var.real>0
        return a,mu,var.real
    A,mu,x=solve(group[0])
    B,nu,y=solve(group[1])
    joint=mp.zero
    for i,j in pairs:
        first,P,f,_=entry(i,j)
        if not A[i,j]:continue
        for k,l in pairs:
            second,Q,g,_=entry(k,l)
            if B[k,l]:
                joint+=A[i,j]*B[k,l]*f*g*average(group[0]+group[1],P+Q,add(first,second))[0]
    cov=joint-mu*nu
    assert abs(cov.imag)<mp.sqrt(mp.eps) and cov.real**2<=x*y
    corr=cov.real/mp.sqrt(x*y)
    scale=(d*d+d*v if q==2 else d*d)
    show(q,alpha,delta,n,x/scale,y/scale,corr,corr/v,4*scale/(x+y+2*cov.real))
    for func in (average,attenuation,kernel,entry,split,pm):func.cache_clear()

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--dps',type=int,default=130)
    ap.add_argument('--deltas',nargs='+',default=['1e-2','1e-4','1e-8','1e-12'])
    a=ap.parse_args()
    mp.dps=a.dps
    print("q alpha delta pilots-per-batch var1-scaled var2-scaled correlation corr-over-v info-scaled")
    for q,alpha in [(2,mp.one),(2,mp.mpf(5)/3),(3,mp.mpf(5)/3)]:
        # Include a test with just one pilot per batch, hence no coincident tags.
        test(q,alpha,mp.mpf(8)**(-(1+alpha)/4))
        for delta in a.deltas:test(q,alpha,mp.mpf(delta))
