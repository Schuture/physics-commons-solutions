"""Check the uniform power conversions and the examples in NOTES.md."""
import sys
from pathlib import Path
from math import log,exp,e
from fractions import Fraction as F
import numpy as np
path=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(path/'example'))
from combine import table

Ls=np.unique(np.r_[np.logspace(log(log(4),10),12,10000), np.array([log(4),8,80,228,303,1.e5])])
for eta in [1.e-8,1.e-6,.0002,.01,.1,1/e,.5,1.,2.,5.]:
    assert np.max(Ls*np.exp(-eta*Ls))<=1/(e*eta)+1.e-12
    if eta<=1/e:
        assert np.max(np.log(Ls)*np.exp(-eta*Ls))<=log(1/eta)
        print('excess exponent, double-log power coefficient, single-log smooth power coefficient',
              eta,.000625*2**(-eta)/log(1/eta),.0027*e*eta*2**(-eta))
assert np.max(np.log(Ls)/(1+1.e-6*Ls))<10.513
assert log(1.e5)-1<10.513 and .000625/10.513/2**(1.e-6)>.0000594
assert 6*6000*log(10)<83000
assert .00375/83000>.000000045
print('p=2.000001 tangent lower coefficient',.000625/10.513/2**(1.e-6))
assert .0027/log(2/.133)>.00067 and .0064/8>.00067
assert max((Ls+8)*np.exp(-.01*Ls))<=100*exp(-.92)+1.e-13
assert .02722*exp(.92)*.01/2**.01>.00067
print('p=2.01 large L coefficient',.02722*exp(.92)*.01/2**.01)
assert .0076/(.133*log(2/.133))>.0143
rows=[t for t in table if float(t[1])>=.132256]
for row,right in zip(rows,rows[1:]+[(None,'0.5')]):
    c=F(row[2])/F(right[1])**3
    assert c>F('.0143')
    print('p=3 row',row[0],'coefficient',float(c))
print('all conversions passed')
