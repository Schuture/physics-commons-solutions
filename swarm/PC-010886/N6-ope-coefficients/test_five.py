"""Use the main checker's signs for the independent gap-5 localization data."""
from pathlib import Path
from fractions import Fraction as F
from test_fourier import numerical
import json
from radial import require
from paving import inflate,rectangle,read,cover
from positive import make_legs,common_bern
from continuum import even_check
from targets import verify_alpha
from level2 import BOX
from fourier import ROOT

def main():
    rows=json.loads((ROOT/'five.json').read_text())
    B=[rectangle(row[:4]) for row in rows]
    a=F('.5005'),F(1),F('.5'),F(3)
    require(cover(a,[BOX]+B)>0,'whole area')
    require(cover((F('.58'),*a[1:]),B)>0,'high strip')
    print('PASS main covering test including high strip')
    numerical(rows)
    leaves=0
    for row,box in zip(rows,B):
        L,K=row[4][:2]
        cols=inflate(L,row[5])
        verify_alpha(box,'exclude',None,row[4],cols,F(11,2))
        ev,od=make_legs(L,cols)
        stats=[0]*4
        even_check(L,K,ev,common_bern(L,box),True,2,F(5),F(11,2),stats,'extra spin-2')
        leaves+=stats[3]
    print('PASS independent order-13 replay',len(rows),'spectral rows, extra leaves',leaves)
if __name__=='__main__':main()
