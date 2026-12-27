"""Certify the OPE ratio, polar angle and squared norm on both branches.

Default --part full includes the spectral checks in verify.py.
"""
from fractions import Fraction as F
from math import isqrt
from itertools import product
import argparse
import json
from pathlib import Path
from collections import defaultdict
import multiprocessing as mp

from radial import require
import envelope as e
import verify

def controls(domain,ratio):
    """Common Bernstein controls of u-r*t for a given ratio r or of t^2+u^2."""
    if ratio is not None:
        return [v[3]-ratio*v[2] for v in e.coordinates(domain)]
    a,b,c,d=domain[4:8]
    s=(a*a,a*b,b*b)
    t=(c*c,c*d,d*d)
    return [s[j]+t[k] for i,l,j,k,*_ in product(*[range(n+1) for n in e.degrees(domain)])]


def certify(domain,kind,end,sign,weights,grids):
    """Bound a polynomial by the low inequalities rechecked on that domain."""
    require(kind in ('ratio','norm2') and sign in (-1,1) and end>0,'target')
    require(weights and all(type(w)==int and w>0 for w in weights.values()),'multipliers')
    v=controls(domain,end if kind=='ratio' else None)
    require(len(v)>0 and all(len(grids[k])==len(v) for k in weights),'shape')
    rhs=F(0) if kind=='ratio' else end
    for j,r in enumerate(v):
        z=sign*(rhs-r)
        h=sum(w*grids[k][j] for k,w in weights.items())
        require(z.numerator*e.DEN*e.SCALE+h*z.denominator>0,('polar sign',kind,j))


def atan_small(x):
    """Bracket arctan(x) with two successive alternating Taylor polynomials."""
    require(0<=x<=F(1,2),'argument')
    lo=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(40))
    return lo,lo+x**81/81


def angle(v):
    require(1<v<3,'slope')
    terms=[atan_small(x) for x in (F(1,2),F(1,3),(v-1)/(v+1))]
    return tuple(map(sum,zip(*terms)))


def convert(data):
    """Exact outward rounding for the two transformations, with consistency tests."""
    for k,branch in data.items():
        r,s=map(F,branch['ratio']['interval'])
        l,h=map(F,branch['norm2']['interval'])
        require(1<r<s<3 and 1<l<h,'order')
        z=10**10
        a,b=angle(r)[0],angle(s)[1]
        angle_bounds=F(a*z//1,z),F(b*z//1+1,z)
        radius=F(isqrt(l*z*z//1),z),F(isqrt(h*z*z//1)+1,z)
        require(0<radius[0]**2<=l<h<radius[1]**2,'sqrt')
        print(k,'ratio',*map(verify.show,(r,s)))
        print(k,'angle_rad',*map(verify.show,angle_bounds))
        print(k,'norm2',*map(verify.show,(l,h)))
        print(k,'norm',*map(verify.show,radius))
        # Numerical inputs for comparison only.
        for t,u in product(map(F,('1.05185362','1.05185384')),map(F,('1.53244246','1.53244362'))):
            require(r*t<u<s*t and l<t*t+u*u<h,'Chang comparison')
        require(r<F('1.456839')<F('1.456939')<s,'Kos comparison')
    print('PASS intervals include both numerical ratio comparisons and the norm from Chang et al.')


class PolarCheck:
    """Share exactly the low grids of the final joint step. No other spectral rows."""
    def __init__(self,combination,certificate):
        self.plan=combination
        self.tasks=self.plan.tasks
        self.certificate=certificate
        self.keys=set()
        require(set(certificate)=={'ratio','norm2'},'both polar bounds')
        for kind,row in certificate.items():
            require(len(row['weights'])==len(row['interval'])==2,'both endpoints')
            self.keys.update(k for w in row['weights'] for k in w)
        require(self.keys<=self.plan.names,'missing grid')

    def check(self,results,full=True):
        if full:self.plan.check(results)
        d={k:results[self.plan.name,k] for k in self.keys}
        for kind,row in self.certificate.items():
            for sign,lim,w in zip((-1,1),row['interval'],row['weights']):
                certify(self.plan.domain,kind,F(lim),sign,w,d)
        print('PASS polar inequalities on',self.plan.name,'using',len(d),'of its spectral rows',flush=True)


def main():
    opt=argparse.ArgumentParser(description=__doc__)
    opt.add_argument('--workers',type=int,default=8)
    opt.add_argument('--part',choices=('full','controls','convert'),default='full')
    args=opt.parse_args()
    require(1<=args.workers<=8,'worker count')
    data=json.loads(Path(__file__).with_name('polar.json').read_text())
    require(set(data)=={'gap','nogap'},'branch names')
    if args.part!='convert':
        jobs=[]
        if args.part=='full':verify.coarse()
        plans=[verify.original(jobs),verify.no_gap(jobs)]
        checks=[PolarCheck(p.combination,data[k]) for p,k in zip(plans,('gap','nogap'))]
        if args.part=='full':
            verify.one_channel_transition(jobs)
            verify.replay(jobs,args.workers,checks)
            for p in plans:verify.report(p)
        else:
            from project_only import collect
            groups=defaultdict(list)
            for c in checks:
                for tag,row,domain in c.tasks:
                    if tag[1] in c.keys:groups[tuple(row[4][:3])].append((tag,row,domain))
            values={}
            with mp.get_context('fork').Pool(args.workers) as pool:
                for got in pool.imap_unordered(collect,sorted(groups.items(),reverse=True)):
                    values.update(got)
            for c in checks:c.check(values,False)
            print('The low polynomial calculation alone assumes the earlier spectral checks.')
    else:print('Conversion only, conditional on the ratio and norm squared bounds.')
    convert(data)


if __name__=='__main__':main()
