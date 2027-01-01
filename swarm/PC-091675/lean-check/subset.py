"""Start another check of stock targets in a new build directory, using only
fully checked stock ancestors. Run in QS under lake env, subset.py BASE OUT TARGET..."""
import os,sys,subprocess as sp
from graph import *
base=Path(sys.argv[1]).resolve()
out=Path(sys.argv[2]).resolve()
assert out!=base
out.mkdir(exist_ok=True,parents=True)
check=scope(sys.argv[3:])
done=set()
for m in topo:
    if m not in check or not deps[m]<=done:continue
    mark=out/(m+'.ok')
    if mark.exists():
        assert (out/Path(m.replace('.','/')).with_suffix('.olean')).is_file()
        done.add(m);continue
    if not (base/(m+'.ok')).exists():continue
    rel=Path(m.replace('.','/'))
    (out/rel).parent.mkdir(exist_ok=True,parents=True)
    for ext in ['.olean','.olean.server','.olean.private','.ir','.ir.sig']:
        src=(base/rel).with_suffix(ext);dst=(out/rel).with_suffix(ext)
        if src.is_file():
            if not dst.is_symlink():dst.symlink_to(src)
            assert dst.resolve()==src.resolve()
    mark.write_text('linked '+str(base)+'\n')
    done.add(m)
print('subset reusing',len(done),'stock ancestors. Need',len(check-done), sorted(check-done)[:15],flush=True)
os.execv(sys.executable,[sys.executable,'-Bu',str(here/'compile.py'),str(out),*sys.argv[3:]])
