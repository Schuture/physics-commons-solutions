"""Rational check of final interval endpoints and deductions.
This is a separate small test of the input domain, not a positivity test.
"""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
import json
if not __debug__:raise RuntimeError('assertions required')
base=Path(__file__).resolve().parents[1]/"bootstrap"
def unique(values):
    assert len(values)==len(dict(values))
    return dict(values)
rows=[]
for f in (base/'rows').glob('*.json'):
    data=f.read_bytes()
    x=json.loads(data,object_pairs_hook=unique)
    assert set(x)-{'L'}=={'a','b','gap','M','k','weights'}
    a=Q(x['a'],10**6)
    b=Q(x['b'],10**6)
    gap=Q(x['gap'],3*10**6)
    k,M=x['k'],x['M']
    assert 1<=a<b and 1<gap<=1+a/3 and k%2==1 and k>0
    assert type(M) is int and M>0 and str(k)==f.stem
    top=2*M+3
    ell=x.get('L',4*M+8)
    assert ell%2==0 and ell+1>=top
    assert gap+2*(M+1)>top
    assert len(x['weights'])==1
    assert len(x['weights'][0])==sum(1 for m in range(1,k+1) for n in range(m) if m+n<=k and (m+n)%2==1)
    for u,v in x['weights'][0]:
        assert type(u) is int and type(v) is int and v>0
    rows.append((a,b,gap,k,sha256(data).hexdigest()))
assert len(rows)==13
end=Q(1)
for a,b,g,k,digest in sorted(rows):
    assert end==a
    print(k,a,b,g,digest)
    end=b
assert end==Q(1029,1000)
assert end-1==Q(29,1000)
upperY=2-end/3
assert 1/upperY==Q(1000,1657)
assert end/(2*upperY)==Q(1029,3314)
print('closed range [1, %s]'%end)
print('strict lower endpoints eta, nu, beta_mag',end-1,1/upperY,end/(2*upperY))
print('strict upper endpoint Y',upperY)
