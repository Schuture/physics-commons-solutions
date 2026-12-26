"""Combine the already integer-verified rows at different admissible contrasts.
Checks rational display bounds on the example data and log coefficients.
Use verify.py on the JSON files for the spectral assertions.
"""
import json
from fractions import Fraction as F
from pathlib import Path
from math import log
path=Path(__file__).resolve().parent
table=[
('1920','.103834','.00007770',6982,7750),
('1152','.132256','.00012410',3879,4432),
('704','.179423','.00032287',2686,3221),
('400b','.248957','.00075101',1826,2356),
('230','.336891','.00129203',1019,1447),
('140','.415954','.00164646',519,810),
('128','.485792','.00270341',670,1140)]
def bound(x):
    t=(2-x)/(2+x)
    return sum(2*t**(2*j+1)/(2*j+1) for j in range(60))

def check(table):
    limits=[F(row[1]) for row in table]+[F(1,2)]
    for i,(n,d,b,L,H) in enumerate(table):
        out=(path/f'verify{n}.out').read_text().strip().splitlines()
        assert out[-1]=='PASS'
        d0=F(out[-4].split()[-2])
        gap=F(out[-3].split()[-2])
        a,c=map(int,out[-2].split()[-2:])
        assert d0<=F(d) and gap>=F(b) and L<=a<c<=H
        upper=limits[i+1]
        v=F(b)*bound(upper)/(upper*upper)
        print('design',n,'contrasts',d,'to',float(upper),'log coefficient greater than',float(v)-1.e-14)
        assert v>F('.00929')
        assert float(v)<float(F(b))*log(2./float(upper))/float(upper)**2+1.e-13
if __name__=='__main__':
    check(table)
