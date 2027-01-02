"""Exact bounds on a deliberately fragile rank-one example and on the
artificial law obtained by adding a uniform 1e-8 floor. See README.
"""
import json
import sys
from math import isqrt
from time import perf_counter
import certify as c
import numpy as np
from optics import DATA, spectrum

M = 12
input_path = DATA/'weak_input.json'

def generate():
    from optimize import search
    rows = json.loads((DATA/'optim_extended.json').read_text())
    row, = [v for v in rows if (v['m'],v['k'],v['nu'])==(M,1,.2)]
    seed = row['selected']['seed']
    info,u = search((M,1,.2,seed,row['nit'],row['eta']))
    assert abs(info['smoothed']-row['selected']['smoothed'])<1e-10
    # The normalized column has exact rational intensities. Its phases
    # do not affect any occupation probability for a single active mode.
    re,im = c.qr_spec(u[:,:1])
    d = [x[0]**2+y[0]**2 for x,y in zip(re,im)]
    input_path.write_text(json.dumps(dict(seed=seed,intensities=d),indent=1)+'\n')

def rank_one(d,scale):
    assert len(d)==M and all(type(x) is int and x>0 for x in d)
    D = sum(d)
    # Containment probability squared = 5/(6 - (d_A/D)^2) at nu=1/5.
    lo,hi = [],[]
    for s in range(1<<M):
        ds = sum(x for i,x in enumerate(d) if s>>i & 1)
        l = isqrt((scale**2*5*D*D)//(6*D*D-ds*ds))
        lo.append(l)
        hi.append(l+1)
    assert lo[-1]==scale
    for bit in range(M):
        for i in range(1<<M):
            if i>>bit&1:
                j = i^(1<<bit)
                lo[i] -= hi[j]
                hi[i] -= lo[j]
    assert min(lo)>0 and sum(lo)<=scale<=sum(hi)
    return lo,hi

def run(tag):
    assert tag in ('true','floor')
    d = json.loads(input_path.read_text())['intensities']
    c.M = M
    c.SCALE = 1<<384
    c.V_BITS = 240
    start = perf_counter()
    lo,hi = rank_one(d,c.SCALE)
    if tag=='floor':
        # eta=1/10^8 exactly. Round down/up integer bounds on SCALE * p.
        n = 10**8
        lo = [((n-1)*x+(c.SCALE>>M))//n for x in lo]
        hi = [c.ceil((n-1)*x+(c.SCALE>>M),n) for x in hi]
        assert min(lo)>0 and sum(lo)<=c.SCALE<=sum(hi)
        c.DIO = 1<<224
        c.MARGIN = 1<<168
    else:
        c.DIO = 1<<512
        c.MARGIN = 1<<420
    print('rank one',tag,'minimum lower bound (approx)',min(lo)/c.SCALE,flush=True)
    print('diagnostic gap',spectrum(np.array([x/c.SCALE for x in lo])),flush=True)
    res = c.enclose(lo,hi)
    print(res,round(perf_counter()-start,2),flush=True)
    out = dict(m=M,k=1,nu='1/5',eta='1/100000000' if tag=='floor' else '0',
               **res,intensities=d)
    (DATA/f'weak_{tag}.json').write_text(json.dumps(out,indent=1)+'\n')

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions are required')
    if sys.argv[1]=='generate':
        generate()
    else:
        run(sys.argv[1])
