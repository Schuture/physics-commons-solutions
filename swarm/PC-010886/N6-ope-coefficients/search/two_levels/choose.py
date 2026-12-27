"""Recover the two mixed functionals for all_odd.py from numerical candidates."""
import sys,json
from pathlib import Path
from fractions import Fraction as F

root=Path(__file__).resolve().parent
out=root.parents[1]/'all_odd.json'
d={}
for name,mode,key,end,J in (('q20','elo',2,50,16),('q11','eup',3,3850,12)):
    s=json.loads((root/(name+'.json')).read_text())
    assert s['order']==11 and s['J']==J and s['cuts']==[2,0] and s['gap']=='0.5'
    if not d:d.update(box=s['box'],limits=[963,1197,50,3850])
    assert s['box']==d['box']
    assert all(F(s['limits'][j])*1000==d['limits'][j] for j in (0,1,key))
    d[mode]=s['rows'][mode]
if sys.argv[1:]==['--write']:
    out.write_text(json.dumps(d,separators=(',',':'))+'\n')
if d!=json.loads(out.read_text()):raise ArithmeticError('mismatch')
print('PASS the two mixed rows of all_odd.json match q20 elo and q11 eup')
