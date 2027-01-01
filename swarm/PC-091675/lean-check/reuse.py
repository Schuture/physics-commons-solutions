from graph import *
import os,sys
base=Path('../build').resolve()
small=Path('../small/build').resolve()
out=Path('../newParts/build').resolve()
q='QS.Data.QuarticRigidityBoundQ4'
need={m for m in scope(['Parts','Axioms']) if q not in upstream(m)}
out.mkdir(parents=True,exist_ok=True)
done=set()
for m in topo:
    if m not in need:continue
    if not deps[m]<=done:continue
    origin=small if (small/(m+'.ok')).exists() else base
    if not (origin/(m+'.ok')).exists():continue
    for ext in ('.olean','.olean.private','.olean.server','.ir','.ir.sig'):
        p=Path(m.replace('.','/')).with_suffix(ext)
        if (origin/p).is_file():
            (out/p).parent.mkdir(exist_ok=True,parents=True)
            if not (out/p).is_symlink():(out/p).symlink_to(origin/p)
    (out/(m+'.ok')).write_text('linked '+str(origin))
    done.add(m)
print(len(need),'total',len(done),'reused',sorted(need-done))
