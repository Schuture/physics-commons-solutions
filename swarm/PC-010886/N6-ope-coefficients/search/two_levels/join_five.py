"""Collect spin-two 5 search vectors up to x=1."""
from pathlib import Path
from fractions import Fraction as F
import json,sys
P=Path(__file__).resolve().parent
def read(p):return json.loads(p.read_text())
def main():
    originals=read(P.parents[1]/'certificates'/'outer.json')
    one=read(P/'five_1.json')
    two={}
    for i in range(4):two.update(read(P/('five_2_'+str(i)+'.json')))
    rows=[]
    for j,o in enumerate(originals):
        if F(o[0])>=1:continue
        r=[one[str(j)]] if str(j) in one else two[str(j)]
        rows.extend(r)
    out=P.parents[1]/'five.json'
    data=json.dumps(rows,separators=(',',':'))+'\n'
    if '--write' in sys.argv:out.write_text(data)
    if out.read_text()!=data:raise ArithmeticError('file mismatch')
    print('PASS',len(rows),'order 13 vectors',len(data),'bytes')
if __name__=='__main__':main()
