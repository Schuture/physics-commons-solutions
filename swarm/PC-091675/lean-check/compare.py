"""Inventory a combined proof tree with respect to the original main graph.
Run in QS: python3 -B PATH/compare.py SUM OUTPUT_TSV.
This records the distinction between an unmodified prerequisite, a source
edited for the conditional proof, and a name omitted from the new proof.
"""
from graph import *
import hashlib,sys
out,report=map(lambda p:Path(p).resolve(),sys.argv[1:3])
names=upstream(main)
seen={}
counts=collections.Counter()
with report.open('w') as f:
    print('module','kind','source sha256','group',sep='\t',file=f)
    for m in sorted(names):
        rel=Path(m.replace('.','/'))
        obj=out/rel.with_suffix('.olean')
        category='absent'
        origin='-'
        fingerprint='-'
        if obj.is_file():
            actual=obj.resolve()
            tree=actual.parents[len(rel.parts)-1]
            assert actual==tree/rel.with_suffix('.olean')
            src=tree.parent/'src'/rel.with_suffix('.lean')
            if not src.is_file():
                if m=='QS.Data.QuarticRigidityBoundQ4' and tree.name=='extra':
                    log=(here/'logs/quartic-bounded.log').read_text()
                    assert 'Exit status: 0' in log and 'terminated by signal' not in log
                else:assert (tree/(m+'.ok')).is_file(),m
                src=source[m]
            origin=tree.parent.name+'/'+tree.name
            data=src.read_bytes()
            category='original' if data==source[m].read_bytes() else 'changed'
            fingerprint=hashlib.sha256(data).hexdigest()
            for dep in pat.findall(data):
                k=dep.decode()
                if k.startswith('Mathlib.'):continue
                assert (out/Path(k.replace('.','/')).with_suffix('.olean')).is_file(),(m,k)
        seen[m]=category
        counts[(category,origin)]+=1
        print(m,category,fingerprint,origin,sep='\t',file=f)
print('Root set',len(names),'total')
for k,ct in sorted(counts.items()):print(*k,ct)
print('source categories',collections.Counter(seen.values()))
for m,v in seen.items():
    if v=='absent':print(v,m)
    if v=='original':
        assert all(seen[k]=='original' for k in deps[m]),m
    if v=='changed' and dec[m]:print('original decision sites before transformation',dec[m],m)
print('inventory SHA256',hashlib.sha256(report.read_bytes()).hexdigest())
