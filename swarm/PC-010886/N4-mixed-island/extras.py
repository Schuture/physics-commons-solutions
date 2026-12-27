"""Optional extra inequalities, checked on the same spin batches.

The tests on the additional functionals are independent of the main
ones. The supplemental conclusions use only the final enclosure.
"""
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import json,sys
from flint import fmpq as Q
from radial import require
import verify as v
import ward
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'projection'))
from halfspaces import Supporting
from enclose import inputs,reference
from hull import summary
from certify import Box


class Supplement:
    def __init__(self):
        self.rows=defaultdict(list)
        self.ward_keys=set()
        self.output=defaultdict(list)
        self.inputs=inputs(False)
        X,limits,b=self.inputs
        self.prior=limits[2:]
        for k,line in enumerate((HERE/'projection'/'full.jsonl').read_text().splitlines(),1):
            r=json.loads(line)
            require(set(r)=={'alpha','L','K','t'})
            r['box']=X
            v.validate(r)
            require(len(r['alpha'])==5*(r['L']+1)*(r['L']+3)//8)
            self.rows[r['L'],r['K']].append(('cut#'+str(k),r))
        require(self.rows and ward.BOUND>0,'supplement data')
        W=ward.rows()
        require(W and ward.BOUND<Fraction('0.946538675'))
        cells=v.cover(W,X,lambda g:v.covers_angle(g,v.RATIO,inside=True))
        print('Extra stress check on',X,'cells',cells,'threshold',ward.BOUND,flush=True)
        for k,r in enumerate(W,1):
            key=r['L'],r['K']
            self.ward_keys.add(key)
            self.rows[key].append(('stress#'+str(k),r))
        require(all(21<=L<=49 for L,K in self.rows))

    def run(self,M):
        out=[]
        for name,r in self.rows.get((M.L,M.K),[]):
            if name.startswith('stress#'):
                if 0 in M.odd:require(2 in M.even)
                proof=ward.functional(r,M)
            else:
                region=Box(*[Q(x,v.D) for x in r['box']],r['t'])
                proof=Supporting(M,region,r['alpha'])
                proof.prior=self.prior
            stats=proof.check()
            out.append((name,sorted(M.odd),stats.groups,getattr(proof,'plane',None)))
        return out

    def collect(self,records):
        for name,spins,n,plane in records:
            self.output[name].append((spins,n,plane))

    def totals(self):
        planes=[]
        for key,rows in sorted(self.rows.items()):
            L,K=key
            for name,r in rows:
                data=self.output.pop(name)
                require(sorted(i for spins,n,p in data for i in spins)==list(range(K-1)),
                        'supplement spin coverage',name)
                count=sum(n for spins,n,p in data)
                found=[(spins,p) for spins,n,p in data if p is not None]
                if name.startswith('stress#'):
                    require(count==v.expected_groups(r) and not found)
                else:
                    require(count==K//2+(K-1)+3 and len(found)==1 and 0 in found[0][0])
                    planes.append(found[0][1])
                    print('Affine lower bound',name,planes[-1])
                print('Extra PASS',name,'L',L,'K',K,'groups',count,flush=True)
        require(planes and not self.output)
        return planes

    def finish(self):
        planes=self.totals()
        print('WARD VERIFIED c_T/c_B >',ward.BOUND)
        X,limits,b=self.inputs
        reference(limits,planes)
        V,W,f=summary(limits,planes,b)
        require(0<10*f<3,'projected area claim')
        print('PROJECTED ENCLOSURE VERIFIED full',flush=True)
        # These consequences require only the checked affine inequalities.
        # Check their entire input domain explicitly before using them.
        import corollaries
        require(tuple(tuple(Fraction(str(z)) for z in pair) for pair in limits)==corollaries.BOX)
        require(tuple(Fraction(str(z)) for z in b)==corollaries.B)
        corollaries.check(planes,Fraction(str(f)))
