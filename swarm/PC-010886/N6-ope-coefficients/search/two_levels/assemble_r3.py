"""Recover the supplemental proofs from the individual saved searches."""
from pathlib import Path
import json,sys
path=Path(__file__).resolve().parent
target=path.parents[1]/'relaxed.json'

def row(stem,mode):
    return json.loads((path/(stem+'.json')).read_text())['rows'][mode]

def pair(a,b=None):
    return {'elo':row(a,'elo'),'eup':row(b or a,'eup')}

def route(name,a,b=None):
    tiles=[row(name+'_reduce3_L17_'+str(j),'discard') for j in (0,1,2,3,4,13,14)]
    return dict(tiles=tiles,end=pair(a,b))

def data():
    return dict(quick=pair('flex15_ward_500_50_3'),
             ward=route('loose_50','loose_50_r3b_L17_2'),
             independent=route('solo_1370','solo_1370_r3b_L17_0'))

if __name__=='__main__':
    out=data()
    if sys.argv[1:]==['--write']:target.write_text(json.dumps(out,separators=(',',':'))+'\n')
    if out!=json.loads(target.read_text()):raise ArithmeticError('saved data')
    print('PASS relaxed.json rebuilt from the individual numerical candidates')
