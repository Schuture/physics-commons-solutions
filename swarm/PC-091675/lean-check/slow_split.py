"""Supplementary calculation, under lake env, from the pinned QS directory.
Prove the 13 fields of ClockZeroPlaceSlowChecks separately. Usage:
slow_split.py BASE OUTPUT. The output is not written in BASE or the QS tree.
"""
import datetime,os,sys,subprocess as sp,time,re,shlex
from pathlib import Path
base,out=map(lambda f:Path(f).resolve(),sys.argv[1:3])
assert base!=out
out.mkdir(exist_ok=True,parents=True)
os.environ['LEAN_PATH']=str(out)+':'+str(base)+':'+os.environ['LEAN_PATH']
os.environ['LEAN_NUM_THREADS']='1'
ns='QS.ClockCurve.Curve.ZeroPlace.Code.Slow'
code='QS.Lib.ClockZeroPlaceSlowCode'
assert (base/(code+'.ok')).is_file()
raw=Path('QS/Lib/ClockZeroPlaceSlowCode.lean').read_text()
items=re.findall(r'^  (\w+) : (.+ = true)$',raw.split('structure Checks : Prop where')[1],re.M)
assert len(items)==13
roots={n:'SlowCheck_'+n for n,term in items}
def msg(*s):print(datetime.datetime.now().isoformat(timespec='seconds'),*s,flush=True)
def paths(m):return [out/(m+ext) for ext in ('.lean','.olean','.txt','.ok')]
def generate(m,src):
    p,o,log,ok=paths(m)
    if p.exists():assert p.read_text()==src
    else:
        assert not o.exists() and not ok.exists()
        p.write_text(src)
    msg('SOURCE',m,'\n'+src)
for key,term in items:
    generate(roots[key],f"""module
public import {code}
public section
namespace {ns}

open PressurePlace PressurePlace.Face Cert RowLift ActiveClock Formula

set_option maxRecDepth 1000000 in
set_option maxHeartbeats 16000000 in
theorem split_{key} : {term} := by decide +kernel
#print axioms split_{key}
end {ns}
""")
target='SlowFields'
generate(target,'module\n'+''.join('public import '+roots[n]+'\n' for n,t in items)+f"""
public section
namespace {ns}

theorem split_all : Checks :=
  ⟨"""+', '.join('split_'+n for n,t in items)+f"""⟩
#print split_all
#print axioms split_all
end {ns}
""")
def high(bound):
    if 'MEMORY_DIR' not in os.environ:return False
    st=(Path(os.environ['MEMORY_DIR'])/'memory.stat').read_text()
    return int(re.search(r'total_rss (\d+)',st).group(1))>bound*2**20
limit=int(os.getenv('SPLIT_JOBS','5'))
todo=[roots[k] for k in ('e','qe','rb','ra','rc','re','ee','qa','qb','qc','qd','q','r') if not paths(roots[k])[-1].is_file()]
only=set(os.getenv('SLOW_ONLY','').split())
assert only<=set(roots.values())
if only:todo=[m for m in todo if m in only]
active={}; failed=[]
def launch(m):
    p,o,log,ok=paths(m)
    cmd=['lean' if m==target or os.getenv('SPLIT_STOCK') else '../bench/bin/low6',
         '-j1','-DautoImplicit=false','-DrelaxedAutoImplicit=false','--root='+str(out),'-o',str(o),str(p)]
    msg('RUN',m,shlex.join(cmd))
    with log.open('w') as f: active[m]=sp.Popen(cmd,stdout=f,stderr=sp.STDOUT)
def reap():
    for m,w in list(active.items()):
        if w.poll() is None:continue
        p,o,log,ok=paths(m)
        txt=log.read_text()
        print(txt,flush=True)
        if w.returncode or not o.is_file() or 'declaration uses `sorry`' in txt:
            msg('FAIL',m,w.returncode)
            failed.append(m)
        else:
            msg('OK',m)
            ok.write_text(m+'\n')
        del active[m]
while todo or active:
    reap()
    if (out/'stop').exists():
        for w in active.values():
            if w.poll() is None:w.terminate()
        if not active:break
    elif high(55500) and active:
        def mem(m):
            try:return int(re.search(r'RssAnon:\s*(\d+)',Path('/proc',str(active[m].pid),'status').read_text())[1])
            except Exception:return 0
        largest=max(active,key=mem)
        if mem(largest)>500000:
            msg('GUARD',largest)
            active[largest].kill()
    elif todo and len(active)<limit and not high(48500-1900*len(active)):launch(todo.pop(0))
    time.sleep(.9)
if not failed and not todo and all(paths(m)[-1].is_file() for m in roots.values()):
    launch(target)
    while active:
        time.sleep(1)
        reap()
msg('SUMMARY',len(failed),'failed',failed,'unrun',todo)
sys.exit(int(bool(failed or todo)))
