"""Check a selected root, reusing only verified modules. See NOTES.
In QS under lake env, arguments are OUT BASE EXTRA PRESSURE [--quartic] [--target NAME].
BASE is stock. EXTRA is a stock build of the two small additional subtrees.
PRESSURE is a separate root containing the PressureP5Assembly outputs.
With --quartic this last input is the output of certificates.py with a
visible hypothesis. In the mixed run it is the output of memo/merge.py.
"""
import sys,os,subprocess as sp,shlex,datetime
from graph import *
out,base,small,branch=(Path(s).resolve() for s in sys.argv[1:5])
assert out not in {base,small,branch}
cond='--quartic' in sys.argv
target=sys.argv[sys.argv.index('--target')+1] if '--target' in sys.argv else 'Parts'
assert target in ('Parts','Resolved','PressurePart')
joblist={'PressurePart':['Moving','PressurePart'],'Parts':['Parts'],'Resolved':['Parts','Resolved']}[target]
if target=='PressurePart':assert not cond
assert not (here/'replay'/(target+'.lean')).exists()
q='QS.Data.QuarticRigidityBoundQ4'
root='QS.Proofs.PressureP5Assembly'
assert q in upstream(root)
cfg=out/'variant'
out.mkdir(exist_ok=True,parents=True)
flavour='Stock + explicit QuarticTest' if cond else 'Supplementary memoization build'
print(datetime.datetime.now(),flavour,base,small,branch,flush=True)
if cfg.exists():assert cfg.read_text()==flavour
cfg.write_text(flavour)
def obj(r,m,ext='.olean'):return r/Path(m.replace('.','/')).with_suffix(ext)
def success(r,m):return (r/(m+'.ok')).is_file() and obj(r,m).is_file()
ready=set()
for m in topo:
    if m not in upstream(target) or m in joblist:continue
    assert deps[m]<=ready|set(joblist)
    if q in upstream(m) and m in upstream(root):
        r=branch
        assert success(r,m) or (cond and (r.parent/(m+'.ok')).is_file() and obj(r,m).is_file())
        print('pressure',m,r)
    elif success(base,m) or (source[m].parent==here and obj(base,m).exists() and
                               (here/'logs/Axioms.log').is_file() and m in upstream('Axioms')):
        r=base
    elif success(small,m):
        r=small
        print('subset',m)
    elif not cond and success(branch,m):
        r=branch
        print('mixed',m)
    else:raise RuntimeError('Missing '+m)
    for ext in ['.olean','.olean.server','.olean.private','.ir','.ir.sig']:
        orig=obj(r,m,ext)
        if not orig.is_file():continue
        dest=obj(out,m,ext)
        dest.parent.mkdir(exist_ok=True,parents=True)
        if not dest.is_symlink():dest.symlink_to(orig)
        # Where more than one stock run checked m, keep the earlier successful input.
        assert dest.resolve()==orig.resolve() or (dest.resolve()==obj(small,m,ext).resolve() and r==base)
    ready.add(m)
print('linked',len(ready),'verified ancestors')
os.environ['LEAN_PATH']=str(out)+':'+os.environ['LEAN_PATH']
os.environ['LEAN_NUM_THREADS']='1'
for m in joblist:
    raw=source[m].read_text()
    if cond:
        i=raw.index('namespace Verification.')
        raw=raw[:i]+'#print QS.Quartic.Tables.QuarticTest\nvariable [testQuartic : QS.Quartic.Tables.QuarticTest]\n'+raw[i:]
    f=out/(m+'.lean')
    f.write_text(raw)
    assert not obj(out,m).is_symlink()
    cmd=['lean','-j1','--root='+str(out),'-o',str(obj(out,m)),str(f)]
    print(datetime.datetime.now(),shlex.join(cmd),flush=True)
    p=sp.run(cmd,text=True,stdout=sp.PIPE,stderr=sp.STDOUT)
    print(p.stdout,flush=True)
    if p.returncode or 'declaration uses `sorry`' in p.stdout or not obj(out,m).exists():
        sys.exit(p.returncode or 1)
    print(datetime.datetime.now(),'OK',m,flush=True)
