"""Optional large integer diagonal-dominance checks for dense 10-12 mode QR examples."""
import certify as c
from optics import *
import json,sys
from time import perf_counter

def run(m,k):
    assert m in (10,11,12) and 1<=k<=m
    c.M = m
    c.SCALE = 1<<148
    c.Q = 1<<176
    c.DIO = 1<<224
    c.MARGIN = 1<<168
    path = DATA/f'large_{m}_{k}.json'
    if path.exists():
        spec = json.loads(path.read_text())['qr']
    else:
        r = np.random.default_rng(49100+100*m+k)
        z = r.standard_normal((m,m))+1j*r.standard_normal((m,m))
        spec = c.qr_spec(z)
    start = perf_counter()
    lo,hi = c.qr_probs(spec,k)
    print('all exact input bounds',m,k,round(perf_counter()-start,2),min(lo)/c.SCALE,flush=True)
    res = c.enclose(lo,hi)
    print(res,round(perf_counter()-start,2),flush=True)
    path.write_text(json.dumps(dict(m=m,k=k,**res,qr=spec),indent=1)+'\n')

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Do not disable assertions')
    run(*map(int,sys.argv[1:]))
