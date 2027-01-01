"""Run from QS. Use a completed or partially completed stock build.
Select all QS submodules outside the earlier root set whose dependencies
inside it have succeeded. Avoid retrying unsuccessful main calculations.
"""
from graph import *
import subprocess as sp,sys,os
base=Path(sys.argv[1]).resolve()
ok={p.stem for p in base.glob('*.ok')}
prior=scope([main,wit,'Endpoint'])
qs={m for m in source if m.startswith('QS.')}
wanted={m for m in qs-prior if not upstream(m)&(prior-ok)}
roots=wanted-set().union(*(deps[m] for m in wanted))
print('all QS submodules',len(qs),'already targeted',len(prior&qs),
      'other targets reachable',len(wanted),'other blocked',len(qs-prior-wanted),flush=True)
assert not scope(roots)&(prior-ok)
assert scope(roots)-prior==wanted
for m in sorted(qs-prior-wanted):print('unavailable',m,flush=True)
# Compile the separate documentation-only root too.
assert not pat.findall(Path('QS.lean').read_bytes())
cmd=['lean','-j1','-DautoImplicit=false','-DrelaxedAutoImplicit=false','-o',str(base/'QS.olean'),'QS.lean']
print('RUN',cmd,flush=True)
sp.run(cmd,check=True)
print('OK QS',flush=True)
if roots:sys.exit(sp.call([sys.executable,'-Bu',str(here/'compile.py'),str(base),*sorted(roots)]))
