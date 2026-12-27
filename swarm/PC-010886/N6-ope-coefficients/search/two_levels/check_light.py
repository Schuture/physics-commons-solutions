"""Test the relaxed odd sector. Numerical choices are outside this exact check."""
from inspect_trial import *
def test(name):
    a=json.loads(Path(name+'.json').read_text())
    S=a['rows']
    print('file',name,flush=True)
    for mode,v in S.items():
        try:q=check(tuple(map(F,a['box'])),tuple(map(F,a['limits'])),a['order'],a['J'],a['H'][0],*a['cuts'],mode,v,F(a['gap']))
        except Reject as r:print(mode,'reject',repr(r),flush=True)
        else:print(mode,'PASS',q,flush=True)
if __name__=='__main__':
    for n in sys.argv[1:]:test(Path(n).stem)
