"""Single-correlator searches for the extra relaxations."""
import sys,json,time
from pathlib import Path
from singlehigh import RichSingle,asbox
def search(L):
    t=time.monotonic()
    m=RichSingle(L,L+7,L+7,L+9,dep=5)
    print('ready',L,m.params,m.base.shape,round(time.monotonic()-t,3),flush=True)
    q={}
    for j,b in enumerate(((.5178,.518225,1.4061,1.4139),(.5179,.518225,1.4079,1.4139),(.5174,.518225,1.3987,1.415))):
        b=asbox(b)
        for lim in [1.0545,1.054,1.0535,1.053,1.055,1.0555,1.056,1.0515,1.0516,1.0514]:
            mode='sup' if lim>1.052 else 'slo'
            row,info=m.tryone(b,mode,lim,pre=2)
            print(j,lim,mode,'OK' if row else 'failed',info,round(time.monotonic()-t,2),flush=True)
            if row:
                q[f'{j}_{lim}']=[mode,str(lim),row]
                Path('singles'+str(L)+'.json').write_text(json.dumps(q,separators=(',',':'))+'\n')
if __name__=='__main__':search(int(sys.argv[1]))
