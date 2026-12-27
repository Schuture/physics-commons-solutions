"""Allow arbitrary other scalar states and check the additional positivity constraints."""
from scalar_extra import *
from relaxed import unobserved
from targets import verify_alpha
import json
def check(path):
    d=json.loads(Path(path).read_text())
    b=tuple(map(F,d['limits']))
    spin=F(d['name'].split('_')[1])/10
    for mode,row in d['rows'].items():
        box=rectangle(row[:4])
        try:
            extra=unobserved(box,*row[4:],F(1,2),spin)
            stats=verify_alpha(box,mode,b,*row[4:])
        except Reject as e:print(path,mode,'failed',repr(e),flush=True)
        else:print(path,mode,'PASS',b,extra,stats,flush=True)
if __name__=='__main__':
    for p in sys.argv[1:]:check(p)
