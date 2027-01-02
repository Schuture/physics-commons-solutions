"""Integer enclosures at 12 modes for particularly small probabilities.
The selected QR arrays (on disk after generation) are the exact definition.
"""
from optics import *
import certify as c
from time import perf_counter
import json,sys

def run(k):
    assert k in [2,12]
    c.M = m = 12
    c.SCALE = 1<<320
    c.Q = 1<<352
    c.DIO = 1<<480
    c.MARGIN = 1<<396
    path = DATA/f'hard_{m}_{k}.json'
    if path.exists():
        spec = json.loads(path.read_text())['qr']
    else:
        from optimize import search
        rows = json.loads((DATA/'optim_extended.json').read_text())
        row, = [v for v in rows if v['m']==m and v['k']==k and v['nu']==2.]
        info,u = search((m,k,2.,row['selected']['seed'],row['nit'],row['eta']))
        assert abs(info['smoothed']-row['selected']['smoothed'])<1e-10
        spec = c.qr_spec(u)
    start = perf_counter()
    lo,hi = c.qr_probs(spec,k)
    print('all exact input bounds',m,k,round(perf_counter()-start,2),min(lo)/c.SCALE,flush=True)
    print('diagnostic gap',spectrum(np.array([x/c.SCALE for x in lo])),flush=True)
    res = c.enclose(lo,hi)
    print(res,round(perf_counter()-start,2),flush=True)
    path.write_text(json.dumps(dict(m=m,k=k,**res,qr=spec),indent=1)+'\n')

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Do not disable assertions')
    run(int(sys.argv[1]))
