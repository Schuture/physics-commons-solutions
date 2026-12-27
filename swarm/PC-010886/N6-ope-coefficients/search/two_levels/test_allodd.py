"""Try the independent exact polynomial test on all matching no-odd candidates."""
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
import all_odd as a

def check(name):
    q=json.load(open(name))
    if q['order']!=a.L or tuple(map(a.F,q['box']))!=a.BOX:return
    b=tuple(map(a.F,q['limits']))
    print(name,b,flush=True)
    for mode,c in q['rows'].items():
        u=b[2 if mode=='elo' else 3]*1000
        assert u.denominator==1 and mode in ('elo','eup')
        w=a.polynomials(c)
        try:
            s=a.states(w,q['J'])
            n=a.low(w,mode,int(u))
        except ArithmeticError as e:print('failed',mode,e,flush=True)
        else:print('PASS',mode,int(u),s,n,flush=True)
if __name__=='__main__':
    for f in sys.argv[1:]:check(f)
