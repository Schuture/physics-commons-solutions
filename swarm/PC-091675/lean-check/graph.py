"""Read QS + replay imports from sources in an unmodified QS checkout."""
from pathlib import Path
import re, functools, graphlib, collections
here=Path(__file__).resolve().parent
source={'.'.join(p.with_suffix('').parts):p for p in Path('QS').rglob('*.lean')}
source.update({p.stem:p for p in (here/'replay').glob('*.lean')})
assert not set(source).intersection(p.stem for p in here.glob("*.lean"))
source.update({p.stem:p for p in here.glob('*.lean')})
pat=re.compile(rb'^(?:public )?(?:meta )?import +([.a-zA-Z_0-9]+)',re.M)
deps={}
sizes={}
dec={}
external=set()
for m,p in source.items():
    data=p.read_bytes()
    deps[m]=set()
    for d in pat.findall(data):
        d=d.decode()
        if d.startswith('Mathlib.'): external.add(d)
        else:
            assert d in source, (m,d)
            deps[m].add(d)
    sizes[m]=len(data)
    dec[m]=data.count(b'decide +kernel')
topo=list(graphlib.TopologicalSorter(deps).static_order())
@functools.lru_cache(None)
def upstream(m):
    return frozenset([m]).union(*(upstream(d) for d in deps[m]))
def scope(ms):
    return set().union(*(upstream(m) for m in ms))
def tail(names):
    h=collections.defaultdict(int)
    for m in reversed(topo):
        if m in names:
            for d in deps[m]: h[d]=max(h[d],h[m]+1)
    return h
main='QS.Proofs.Rigidity'
wit=main+'_witness'
if __name__=='__main__':
    print('total',len(deps),len(external))
    for m in [main,wit,'Means','Endpoint']+['QS.Proofs.'+d for d in ['DefiniteCircle','RankOneCircle','PressureP5Rigidity','PressureRows','AlgStarDirect','ClockProfileIdentity','DefiniteBoozerDisk','BinormalMixedRigidity','BinormalSliceRigidity','TransverseKernelRigidity']]:
        names=upstream(m)
        print(m,len(names),max(tail(names).values()),sum(sizes[k] for k in names),sum(dec[k] for k in names),sum(dec[k]>0 for k in names))
    print('in both ranks',len(upstream('QS.Proofs.RankOneCircle') & upstream('QS.Proofs.DefiniteCircle')))
    print('union',len(scope([main,wit,'Endpoint'])))
    print('decide +kernel files (number, downstream count, module)')
    for k in sorted(upstream(main)):
        if dec[k]: print(dec[k],sum(k in upstream(n) for n in upstream(main)),k)
