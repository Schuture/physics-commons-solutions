"""Collect the extra spin-two threshold 5 vectors on 1 <= x <= 1.1."""
from pathlib import Path
import json,sys
P=Path(__file__).resolve().parent
def read(name):return json.loads((P/name).read_text())
def main():
    rows=[]
    for i in (36,37,38,39,40,56,57):
        if i in (37,40):rows.append(read('high_21_5000_'+str(int(i==37))+'.json')[str(i)])
        else:rows+=read('top_'+str(i)+'.json')
    out=P.parents[1]/'five_high.json'
    data=json.dumps(rows,separators=(',',':'))+'\n'
    if '--write' in sys.argv:out.write_text(data)
    if out.read_text()!=data:raise ArithmeticError('file mismatch')
    print('PASS',len(rows),'order 21 vectors',len(data),'bytes')
if __name__=='__main__':main()
