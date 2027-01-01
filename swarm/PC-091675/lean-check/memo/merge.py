"""Assemble *successful* independent runs while the stock job is still running.

In the checkout, under lake env. Usage: merge.py BASE EXTRA MIX [--watch].
Only the extra modules in plan.txt with successful logs and all dependencies
checked are taken from EXTRA. No partial proof or conditional target is input.
For a fresh, single invocation equivalent use build.sh memo.
"""
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
import threading
import sys, os, time, subprocess as sp, shlex, datetime
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from memo.graph_setup import split
split()
from graph import *
base,extra,out=(Path(s).resolve() for s in sys.argv[1:4])
assert len({base,extra,out})==3
watch='--watch' in sys.argv[4:]
targets=[main,wit,'Endpoint','Exact','RowReduction','Closed']
nodes=scope(targets)
out.mkdir(exist_ok=True,parents=True)
lock=threading.Lock()
def msg(*a):
    with lock:print(datetime.datetime.now().isoformat(timespec='seconds'),*a,flush=True)
def mark(root,m):return root/(m+'.ok')
def f(root,m,ext='.olean'):return root/Path(m.replace('.','/')).with_suffix(ext)
logs=here/'logs'
manual={'QS.Proofs.ClockProfileSteps':'clocksteps-bounded','QS.Proofs.AlgStarDirect':'algstar-bounded',
        'QS.Data.QuarticRigidityBoundQ4':'quartic-bounded',
        'FastIdentity':'FastIdentity','LinearIdentity':'LinearIdentity'}
def available(m,success):
    if m not in manual:return m in success
    log=logs/(manual[m]+'.log')
    if not log.exists():return False
    lines=log.read_text().splitlines()
    return (any(s.strip()=='Exit status: 0' for s in lines)
            and all('declaration uses `sorry`' not in s and 'terminated by signal' not in s for s in lines)
            and f(extra,m).is_file())
def link(root,m):
    assert f(root,m).is_file()
    for ext in ('.olean','.olean.private','.olean.server','.ir','.ir.sig'):
        original=f(root,m,ext)
        if not original.is_file():continue
        dest=f(out,m,ext)
        dest.parent.mkdir(exist_ok=True,parents=True)
        if not dest.is_symlink():dest.symlink_to(original)
        assert dest.resolve()==original.resolve()
    mark(out,m).write_text('linked '+str(root)+'\n')
os.environ['LEAN_PATH']=str(out)+':'+os.environ['LEAN_PATH']
os.environ['LEAN_NUM_THREADS']='1'
ver=sp.check_output(['lean','--version'],text=True)
assert '611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9' in ver
def run(m,reduced=False):
    o=f(out,m)
    assert not o.is_symlink()
    path=source[m]
    cmd=['../bench/bin/low6' if reduced else 'lean','-j1']
    if m.startswith('QS.') or path.is_relative_to(here/'split'):
        cmd+=['-DautoImplicit=false','-DrelaxedAutoImplicit=false']
        if path.is_absolute():cmd+=['--root='+str(here/'split')]
    else:cmd+=['--root='+str(path.parent)]
    o.parent.mkdir(exist_ok=True,parents=True)
    cmd+=['-o',str(o),str(path)]
    msg('RUN',m,shlex.join(cmd))
    start=time.monotonic()
    p=sp.run(cmd,stdout=sp.PIPE,stderr=sp.STDOUT,text=True)
    if p.stdout:
        with lock:print(p.stdout,flush=True)
    if p.returncode or 'declaration uses `sorry`' in p.stdout or not o.is_file():
        msg('FAIL',m,p.returncode);return False
    msg('OK',m,'sec',round(time.monotonic()-start,3))
    mark(out,m).write_text('merged '+str(path)+'\n')
    return True
def high(limit=49500):
    if 'MEMORY_DIR' not in os.environ:return False
    v=(Path(os.environ['MEMORY_DIR'])/'memory.stat').read_text()
    return int(re.search(r'total_rss (\d+)',v).group(1))>limit*2**20
order=[m for m in topo if m in nodes]
done=set()
for m in order:
    if mark(out,m).is_file():
        assert f(out,m).is_file() and deps[m]<=done,(m,deps[m]-done)
        done.add(m)
msg(ver.strip(),'from',base,extra,'into',out,'resume',len(done),'of',len(nodes))
failed=set();st=0;last=0
n=int(os.getenv('MAX_MERGE','1'))
pool=ThreadPoolExecutor(n)
active={}
rank=scope(['QS.Proofs.ClockCurveExclusionLocalP5','QS.Proofs.IndependentClockExclusion','QS.Proofs.RankOneCircle','QS.Proofs.FullSpeedTest','QS.Proofs.HalfSpeedTest'])
length=tail(nodes)
def priority(m):
    return (0 if m in rank else 1,-length[m],-sizes[m],m)
msg('simultaneous downstream workers',n)
while True:
    for m,fut in list(active.items()):
        if fut.done():
            if fut.result():done.add(m)
            else:failed.add(m)
            del active[m]
    alt=set((here/'memo/plan.txt').read_text().split())
    runlow=set((here/'memo/downstream.txt').read_text().split())
    stock={p.stem for p in base.glob('*.ok')}
    successes={p.stem for p in extra.glob('*.ok')}
    ready=[]
    for m in order:
        if m in done or m in failed or m in active or not deps[m]<=done:continue
        if m in stock and not upstream(m)&alt:
            link(base,m);done.add(m);st+=1
        elif m in alt:
            if available(m,successes):
                link(extra,m);done.add(m);msg('LINK retry',m)
        elif upstream(m)&alt or not m.startswith('QS.') and m in {p.stem for p in here.glob('*.lean')}:
            ready.append(m)
    if time.monotonic()-last>=120:
        msg('STATUS',len(done),'of',len(nodes),'stock links this run',st,'ready',len(ready),'failed',sorted(failed))
        last=time.monotonic()
    stop=(out/'stop').exists() or len(done)==len(nodes)
    for m in sorted(ready,key=priority):
        if stop or len(active)>=n or high(49000-2200*len(active)):break
        active[m]=pool.submit(run,m,m in runlow)
    if active:
        wait(active.values(),timeout=8,return_when=FIRST_COMPLETED)
    elif stop or not watch:break
    else:time.sleep(7)
pool.shutdown()
msg('SUMMARY',len(done),'of',len(nodes),'failed',sorted(failed))
for m in targets:msg('target',m,'OK' if m in done else 'INCOMPLETE',len(upstream(m)-done),'remaining')
sys.exit(int(done!=nodes))
