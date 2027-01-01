"""Compare the two separately verified quantities. Run paircheck.py --n 128
and verified_receiver.py before using the archived certificate values."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import json
d=Path(__file__).resolve().parents[1]/'results'
def check(v):
    if not v:raise ArithmeticError('comparison failed')

with np.load(d/'launch_pair.npz') as q, np.load(d/'receiver_windows.npz') as s:
    h=F(float(s['dx']))
    m=s['q'].shape[-1]//2
    check(h==F(float(q['dx'])) and q['q0_A'].shape==(8*m,))
    for a,t in product(range(2),repeat=2):
        check(np.array_equal(s['q'][a,t],q['q'+'0T'[t]+'_'+'AB'[a]][3*m:5*m+1]))
with open(d/'pair_proof_128_0.json') as f:p=json.load(f)
with open(d/'receiver_proof.json') as f:r=json.load(f)
check(m*h==F(p['length']) and len(r)==8)
maxerr=F(0);num=0
for j,(a,t,c) in enumerate(product(range(2),repeat=3)):
    u=p['hard_counts'][a][t][c];v=r[j]['counts']
    check(len(u)==3==len(v) and r[j]['steps']==m)
    num+=sum(x==y for x,y in zip(u,v))
    target=F(p['values'][a][t][c][3])
    b=max(abs(target-F(x,10**10)) for x in r[j]['intensity_in_1e10'])+F(p['abs_error'])
    maxerr=max(maxerr,b)
    print('AB'[a],t,c,'ideal',u,'linear',v,'mean intensity error <=',float(b))
print(num,'of 24 counts agree. All absolute mean intensity errors below',
      (maxerr*10**7).__floor__()+1,'times 10^-7')
for j in (0,2):
    l,u=0,0
    for row,sgn in zip([j,j+1,j+4,j+5],[1,-1,-1,1]):
        a,b=r[row]['intensity_in_1e10']
        l,u=l+min(sgn*a,sgn*b),u+max(sgn*a,sgn*b)
    def eta(i):return r[i]['counts'][2]-r[i+1]['counts'][0]
    print(['launch','downstream'][j//2],'intensity contrast 1e-10 units',l,u,
          'population numerator',eta(j)-eta(j+4))

