from open_odd import *
from targets import verify_alpha
import json
def check(p):
    a=json.loads(Path(p).read_text())
    q=tuple(map(F,a['limits']))
    box=rectangle(a['box'])
    for name,v in a['rows'].items():
        # state proof at H_o=1 plus E>=1/2 for the odd spin-zero ray
        k=a['cuts']
        if k[1]<1:continue
        L=a['order']
        H=a['H'][0]
        J=a['J']
        try:
            extra(box,L,make_legs(L,v)[1],1)
            res=verify_alpha(box,name,q,[L,*k,H,1,J],v)
        except Reject as e:print(p,name,'failed',repr(e),flush=True)
        else:print(p,name,'PASS',q,res,flush=True)
if __name__=='__main__':
    for p in sys.argv[1:]:check(p)
