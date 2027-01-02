"""Offline integrity checks for the optical tables, the rate scan and the divided differences."""
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal
from all_rates import claimed

root=Path(__file__).resolve().parent
def lines(name):
    return (root/name).read_text().splitlines()[1:]
for lab in ('diffusion','rough'):
    x=lines('higher_'+lab+'.txt')
    y=lines('precision_'+lab+'.txt')
    assert len(x)==15 and len(y)==10
    def keyvalues(rows):
        result={}
        for line in rows:
            m,a,d,b,lam,error,eff=line.split(maxsplit=6)
            assert Decimal(lam)>0 and Decimal(error)<Decimal('1e-18')
            assert len(eff[1:-1].split(', '))==7
            result[m,a,d,b]=lam,eff
        return result
    p=keyvalues(x);q=keyvalues(y)
    overlap=p.keys()&q.keys()
    assert len(overlap)==5
    for i in overlap:assert p[i]==q[i]
    print(lab,'exact agreement at displayed precision for',len(overlap),
          'smallest eigenvalues and',len(overlap)*7,'efficient entries')
data=[x.split() for x in lines('all_rates.txt')]
assert [F(a[0]) for a in data]==sorted({F(a,b) for b in range(2,21) for a in range(b+1,2*b)})
for alpha,n,out in data:
    assert len(out)==96
    assert [int(x) for x in out]==[claimed(F(alpha),k) for k in range(1,97)]
print('all-rate scan',len(data),'rational exponents and',sum(int(a[1]) for a in data),'cases')

# The complex arithmetic in the projector tests leaves small imaginary parts.
# Check their actual size, and compare all four real values at printed precision.
import re
def read_contrasts(name):
    result={}
    max_imag=Decimal(0)
    for row in lines(name):
        *vals,z=row.split(maxsplit=8)
        key=tuple(vals[:7])
        triples=re.findall(r'\(([\de+.-]+) [+-] ([\de+.-]+)j\)',z)
        assert len(triples)==3 and key not in result
        max_imag=max(max_imag,*(abs(Decimal(b)) for a,b in triples))
        realparts=[Decimal(vals[7]),*(Decimal(a) for a,b in triples)]
        assert all(v.is_finite() for v in realparts)
        assert realparts[0]>0 and realparts[-1]>0
        result[key]=realparts
    assert len(result)==15
    return result,max_imag
for lab,tag in [('even','split'),('odd','odd')]:
    p,m1=read_contrasts('tracked_'+tag+'.txt')
    q,m2=read_contrasts('tracked_'+lab+'_265.txt')
    assert p==q and m1<Decimal('1e-165') and m2<Decimal('1e-230')
    print(lab,'contrast comparison',4*len(p),'real entries agree. Largest absolute printed imaginary parts',m1,m2)
