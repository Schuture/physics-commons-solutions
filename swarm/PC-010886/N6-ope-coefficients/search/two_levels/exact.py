"""Only for checking trials. Recompute signs using the proof library."""
from pathlib import Path
import json,sys,time
from fractions import Fraction as F
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from targets import verify_alpha

def check(p):
    a=json.loads(Path(p+'.json').read_text())
    L,K=a['order'],a['cuts'][0]
    He,Ho=a['H']
    b=tuple(map(F,a['box']))
    v=tuple(map(F,a['limits']))
    for mode,row in a['rows'].items():
        t=time.monotonic()
        params=(L,K,K if mode.startswith('e') else 0,He,Ho if mode.startswith('e') else 0,a['J'])
        try:res=verify_alpha(b,mode,v,params,row,3)
        except Exception as e:print('rejected',p,params,mode,repr(e),flush=True)
        else:print('PASS',p,params,mode,res,round(time.monotonic()-t,2),flush=True)
if __name__=='__main__':
    for p in sys.argv[1:]:check(p)
