"""Cross-check and summarize saved W6 data. The gap tests are separate.
With --masses, recompute intervals for the three smallest-probability examples.
"""
from pathlib import Path
from fractions import Fraction as Q
import csv
import json
import sys

DATA = Path(__file__).resolve().parent/'data'

def table(name):
    with (DATA/(name+'.csv')).open(newline='') as f:
        return list(csv.DictReader(f))

def load(name):
    return json.loads((DATA/(name+'.json')).read_text())

def center(row,step=Q(2,10**11)):
    a,b = Q(row['lower']),Q(row['upper'])
    assert 0<a<b<1 and b-a==step
    return (a+b)/2

def review():
    cert = {(r['k'],r['case']):r for r in load('certified')}
    assert len(cert)==18
    haar = {r['k']:r for r in load('haar')}
    poly = {r['k']:r for r in load('polynomial')}
    opt = {r['k']:r for r in load('optim')}
    print('m=8, nu=2. Trial centers, winning index, batch median and minimum, structured and optimized')
    for k in (2,4,8):
        frames = [center(cert[k,f'review{j}']) for j in (1,2,3)]
        pairs = center(cert[k,'pairs'])
        witness = center(cert[k,'LBFGS'])
        best = center(cert[k,'batch_min'])
        assert center(poly[k])==witness
        r,l = haar[k],opt[k]
        assert r['n']==32768 and l['ns']==64 and len(l['all'])==64
        assert abs(float(best)-r['best']['gap'])<1e-10
        assert abs(float(witness)-l['gap'])<1e-10
        assert abs(min(frames)-Q(str(r['target'])))+Q(1,10**11)<Q(1,200000)
        assert Q(cert[k,'pairs']['rayleigh'])<min(frames)-Q(1,10**11)
        assert best<min(frames) and r['below']>0
        print(k,*(f'{float(z):.11f}' for z in frames),frames.index(min(frames))+1,
              f"{r['quantiles']['0.5']:.5f}",*(f'{float(z):.11f}' for z in (best,pairs,witness)))
    print('old and new rational-choice bounds',opt[2]['draft'],opt[2]['improved'])
    assert abs(opt[2]['improved']-1/408)<1.e-16
    assert len(load('optimized_qr'))==3 and len(load('qr_inputs'))==12

def sweep():
    x = table('sweep')
    y = min(x,key=lambda r:float(r['gap']))
    counts = (len(x),sum(int(r['support'])<1<<int(r['measured']) for r in x),
              sum(int(r['unreachable'])>0 for r in x),sum(int(r['d'])>int(r['measured']) for r in x))
    assert counts==(1086,219,149,66)
    assert all(float(r['gap'])>float(r['improved'])>float(r['draft'])>0 for r in x)
    res = max(float(r['residual']) for r in x)
    assert res<2.8e-12
    print('total, sparse, zero auxiliary columns, unread',*counts)
    print('max residual',res,'smallest reported',y['kind'],y['measured'],y['nu'],y['gap'])
    z = load('forms')
    stayed = [r['max_stay_over_mpi'] for r in z if r['max_stay_over_mpi'] is not None]
    energy = max(r['max_per_click']/r['limit'] for r in z)
    assert len(z)==27 and len(stayed)==18 and energy<.547 and max(stayed)<1.130
    print('energy cases, max ratio, stay cases, max ratio',len(z),energy,len(stayed),max(stayed))
    levels = {(int(r['m']),Q(r['nu'])):center(r,Q(1,10**12)) for r in table('levels')}
    assert len(levels)==77
    assert abs(float(levels[12,1000])-float(y['gap']))<1e-12 and y['kind']=='split'
    for m,g,unif in load('rankone')['summary']:
        assert abs(g-unif)<1e-11 and abs(float(levels[m,Q(1,5)])-unif)<1e-12
        print('rank one',m,'mean 1/5, unsmoothed optimization and uniform',g,unif)

def extended():
    ext = load('optim_extended')
    assert len(ext)==60 and all(r['ns']==len(r['all'])==24 for r in ext)
    assert all(r['gap']>r['improved']>r['draft'] for r in ext)
    bad = [(r['m'],r['k'],r['nu'],r['gap'],r['selected']['smoothed']) for r in ext
           if abs(r['gap']-r['selected']['smoothed'])>1e-4]
    print('smoothed objective discrepancies above 1e-4 (m,k,nu,true,smoothed)')
    assert [s[:3] for s in bad]==[(m,1,.2) for m in (8,10,12)]
    for s in bad:
        print(*s)

def larger():
    print('optional larger certificates')
    for name in ['large_10_2','large_11_4','large_12_6','large_12_12',
                 'hard_12_2','hard_12_12','weak_true','weak_floor']:
        x = load(name)
        assert x['support']==1<<x['m']
        mid = center(x)
        if 'intensities' in x:
            assert x['intensities']==load('weak_input')['intensities']
        if name.startswith('hard') or name=='weak_true':
            row, = [r for r in load('optim_extended')
                    if r['m']==x['m'] and r['k']==x['k'] and
                    r['nu']==(.2 if name=='weak_true' else 2.0)]
            assert abs(float(mid)-row['gap'])<1e-10
        print(name,x['support'],x['lower'],x['upper'])
    assert center(load('weak_true'))>center(load('weak_floor'))+Q(4,100)

def tiny_masses():
    # Recompute the QR and one-column minima without constructing the
    # full spectral tests. Endpoints printed below are integer multiples.
    import certify as c
    from weak_cert import rank_one
    c.M = 12
    c.SCALE = 1<<320
    c.Q = 1<<352
    for k,e in ((2,54),(12,59),(1,70)):
        if k==1:
            scale = 1<<384
            lo,hi = rank_one(load('weak_input')['intensities'],scale)
        else:
            scale = c.SCALE
            lo,hi = c.qr_probs(load(f'hard_12_{k}')['qr'],k)
        low,up = (min(lo)*10**e)//scale,c.ceil(min(hi)*10**e,scale)
        assert 10**6<=low<up<=10**7 and up-low==1
        print(f'12 modes, k={k}, exact minimum probability in [{low},{up}] * 10^(-{e})',flush=True)


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions are required')
    if sys.argv[1:]==['--masses']:
        tiny_masses()
    else:
        if sys.argv[1:]: raise ValueError('Use no arguments or --masses')
        review()
        sweep()
        extended()
        larger()
