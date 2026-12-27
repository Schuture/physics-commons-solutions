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
    ans=dict(quick=pair('flex15_ward_500_50_3'),
             ward=route('loose_50','loose_50_r3b_L17_2'),
             independent=route('solo_1370','solo_1370_r3_L17_1','solo_1370_r3b_L17_0'))
    for k,name in [('ward','loose_50'),('independent','solo_1370')]:
        ans[k]['more']=[row(name+'_box_L19_'+str(j),'box') for j in (2,3,4,5,7)]
    ans['ward']['last']=pair('loose_50_b0_L19_0')
    ans['independent']['last']=pair('solo_1370_b0_L19_2','solo_1370_b0_L19_1')
    singles=json.loads((path/'singles23.json').read_text())
    ans['sigma']=[singles[k][2] for k in ('0_1.0515','0_1.0545')]
    ans['ward']['edge']=[row('loose_50_tile_L21_'+str(i)+'_0','box') for i in (6,1)]
    ans['ward']['four']=pair('loose_50_b1_L21_2','loose_50_b1_L21_0')
    ans['sigma4']=[singles[k][2] for k in ('1_1.0515','1_1.054')]
    ans['independent']['edge']=[row('solo_1370_new6_0_L21','box')]
    ans['independent']['four']=pair('solo_1370_fresh0_2_L21','solo_1370_fresh0_0_L21')
    ans['ward']['final']=[row('loose_50_tile_L21_0_1','box'),row('loose_50_new0_0_L23','box')]
    ans['ward']['finish']=pair('loose_50_fresh1_1_L23')
    ans['independent']['final']=[row('solo_1370_finalx1_0_L23','box'),row('solo_1370_finalx0_2_L23','box')]
    ans['independent']['finish']=pair('solo_1370_finalo1_0_L23','solo_1370_finalo1_1_L23')
    return ans

if __name__=='__main__':
    out=data()
    if sys.argv[1:]==['--write']:target.write_text(json.dumps(out,separators=(',',':'))+'\n')
    if out!=json.loads(target.read_text()):raise ArithmeticError('saved data')
    print('PASS relaxed.json rebuilt from the individual numerical candidates')
