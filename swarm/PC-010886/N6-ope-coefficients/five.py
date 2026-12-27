"""Shorter N6 proof with a next even spin-two operator allowed at dimension 5.
See FOURIER.md. Needs fourier.py, level2.py, all_odd.py and three JSON files.
"""
import fourier as f
import json
from fractions import Fraction as F
import time

def signs(row):
    # Use the same primary checks as in fourier.py and additionally allow
    # spin two throughout [5, 5.5]. All levels after 20 are state-positive.
    box,count=f.signs(row)
    f.need(all(10+c>0 for c in f.factors(2)),'denominator')
    X=f.interval(f.L,*box[:2])
    P=f.cleared(2,row[5],X)
    count+=f.curve(f.multiply(f.interval(len(P)-1,5,F(11,2)),P))
    return box,count

def main():
    import all_odd
    t=time.monotonic()
    f.XWIN=F('.5005'),F(1)
    rows=json.loads((f.ROOT/'five.json').read_text())
    boxes=[]
    for i,r in enumerate(rows):
        box,n=signs(r)
        boxes.append(box)
        print('PASS',i,'even spin-two continuum from 5, leaves',n,flush=True)
    print('PASS',len(rows),'tiles including no scalar, grid',f.cover(boxes))
    print('PASS dimensions in [0.5095,0.526] x [1.26,1.48]')
    all_odd.verify()
    print('If sigma is the only relevant odd scalar, strengthen the bounds as follows.')
    f.two.verify(json.loads((f.ROOT/'level2.json').read_text()))
    print('PASS .963 < lambda_sse < 1.197 and .395 < lambda_eee < 2.82')
    print('PASS from .5005 <= Delta_sigma <= 1, seconds',round(time.monotonic()-t,2))
if __name__=='__main__':main()
