"""Test the saved candidates with full exact single primary and state checks."""
from scalar_extra import *
from paving import inflate
from targets import verify_alpha
import json
def test(name):
    for k,(m,t,r) in json.loads(Path(name).read_text()).items():
        b=[F(1),F(2),F(1),F(2)]
        b[m=='sup']=F(t)
        c=inflate(r[4][0],r[5])
        try:stats=verify_alpha(rectangle(r[:4]),m,tuple(b),r[4],c)
        except Reject as e:print(k,m,'failed',repr(e),flush=True)
        else:print(k,m,'PASS',stats,flush=True)
if __name__=='__main__':
    for x in sys.argv[1:]:test(x)
