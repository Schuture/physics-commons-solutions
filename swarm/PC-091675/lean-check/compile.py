"""Run pinned Lean in a Lake environment. No rewriting or mocking of imports.
Launch inside the QS checkout with lake env python3 -B <path>/compile.py OUT targets...
Use an EMPTY output directory for a fresh check. Resume only with unchanged sources.
A guard for a Linux host stops the largest worker before it exhausts the job.
"""
import subprocess as sp, os, sys, shlex, time, json, heapq, datetime
alternate=set()
serial=set()
if '--memo' in sys.argv:
    sys.argv.remove('--memo')
    from memo.graph_setup import split
    alternate=split()
    serial={"QS.Data.TransverseInvRawNormal","QS.Lib.ClockCurveBranchTest"}
    alternate-=serial
    from graph import here
    alternate.update((here/'memo/downstream.txt').read_text().split())
    alternate.update(os.getenv("EXTRA_LOW","").split())
from graph import *
out=Path(sys.argv[1]).resolve()
out.mkdir(parents=True,exist_ok=True)
targets=sys.argv[2:] or [main,wit,'Endpoint']
nodes=scope(targets)
if alternate:
    print('SUPPLEMENTARY BUILD. Memoization patch and split ClockProfileIdentity. Variant modules',sorted(alternate))
def msg(*args):
    print(datetime.datetime.now().isoformat(timespec='seconds'),*args,flush=True)
p=sp.check_output(['lean','--version'],text=True)
assert '611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9' in p
msg(p.strip(), 'cwd', Path.cwd(), 'targets',targets,'modules',len(nodes))
os.environ['LEAN_PATH']=str(out)+':'+os.environ['LEAN_PATH']
os.environ['LEAN_NUM_THREADS']='1'
msg('LEAN_PATH',os.environ['LEAN_PATH'])
def obj(m): return out / (m.replace('.','/')+'.olean')
def stamp(m): return out / (m+'.ok')
def log(m): return out / (m+'.txt')
done=set()
if any(out.glob('*.ok')):
    files=set(x.stem for x in out.glob('*.ok'))
    for m in topo:
        if m in nodes and m in files and deps[m] <= done and obj(m).exists(): done.add(m)
    msg('already built',len(done))
pending=nodes-done
uses=collections.defaultdict(set)
need={}
for m in pending:
    need[m]=deps[m]-done
    for d in need[m]: uses[d].add(m)
def group(ms):
    return scope(ms)&nodes
ranks=['QS.Proofs.'+m for m in ('RankOneCircle','DefiniteCircle')]
big=['QS.Proofs.'+m for m in ('AlgStarDirect','ClockProfileIdentity')]
height=tail(nodes)
first=group(['Means',wit,'QS.Statements.Rigidity'])
long=group(big)
base=group(['Endpoint'])
rank1=group([ranks[0]])
bridge=group(['QS.Proofs.'+m for m in ('DefiniteCircleAssembly','OneCircleMain','ClosedFrenetCircle','DefiniteBoozerDisk','PressureRows','RadialTransport','RankOneDisk','BinormalMixedRigidity','BinormalSliceRigidity','PressureP5Assembly')])
levels=[first,bridge,long,base,rank1]
def weight(m):
    a=next((i for i,s in enumerate(levels) if m in s), len(levels))
    return (a,-height[m],-len(uses[m]),-sizes[m],m)
ready=[weight(m) for m in pending if not need[m]]
heapq.heapify(ready)
workers={}
fail=set()
peak={}
def launch(m):
    path=source[m]
    args=['../bench/bin/low6' if m in alternate else 'lean','-j1']
    if m in serial: args+=['-DElab.async=false']
    if m.startswith('QS.') or path.is_relative_to(here/'split'):
        args+=['-DautoImplicit=false','-DrelaxedAutoImplicit=false']
        if path.is_absolute(): args+=['--root='+str(here/'split')]
    else: args+=['--root='+str(path.parent)]
    obj(m).parent.mkdir(exist_ok=True,parents=True)
    args+=['-o',str(obj(m)),str(path)]
    msg('RUN',m,shlex.join(args))
    with log(m).open('wb') as f:
        workers[m]=(sp.Popen(args,stdout=f,stderr=sp.STDOUT),time.monotonic())
    peak[m]=0
def mem(p):
    try:
        stat=Path('/proc/%d/status'%p.pid).read_text()
        v=re.search(r'^RssAnon:\s+(\d+)',stat,re.M)
        return int(v.group(1))/1024 if v else 0
    except (OSError,ProcessLookupError): return 0
last=0
conf={'jobs':int(os.environ.get('JOBS',15)),'guard':int(os.environ.get('GUARD',48000)), 'pause':False,'slow':[]}
control=out.parent/'control.json'
msg('limits',conf,'control path',control)
while workers or ready:
    now=time.monotonic()
    if now-last>=10:
        if control.is_file():
            try:
                new=conf|json.loads(control.read_text())
                if new!=conf: msg('limits',new);conf=new
            except ValueError: pass
        msg('STATUS',len(done),'ok',len(fail),'failed',len(ready),'ready',len(workers),'running')
        last=now
    used={}
    for m,(p,start) in list(workers.items()):
        code=p.poll()
        if code is None:
            used[m]=mem(p)
            peak[m]=max(peak[m],used[m])
            continue
        elapsed=now-start
        del workers[m]
        data=log(m).read_text(errors='replace').strip()
        if data:
            print('---',m,'---\n'+data+'\n--- end',m,flush=True)
        if code or 'declaration uses `sorry`' in data or not obj(m).is_file():
            msg('FAIL',m,'exit',code,'sec',round(elapsed,2),'peakAnonMiB',int(peak[m]))
            fail.add(m)
        else:
            done.add(m)
            msg('OK',m,'sec',round(elapsed,2),'peakAnonMiB',int(peak[m]))
            stamp(m).write_text('%s %.3f %d\n'%(m,elapsed,peak[m]))
            for k in sorted(uses[m]):
                need[k].remove(m)
                if not need[k]: heapq.heappush(ready,weight(k))
    total=sum(used.values())
    if conf['guard'] and total>conf['guard']:
        who=max(used,key=used.get)
        msg('GUARD','totalAnonMiB',int(total),'kill',who,'workerAnonMiB',int(used[who]),'workers', {k:int(v) for k,v in used.items() if v>1024})
        workers[who][0].kill()
        time.sleep(.4)
        continue
    if conf['pause'] and not workers: break
    if not conf['pause'] and (not conf['guard'] or total < conf['guard']*.82):
        held=[]
        while ready and len(workers)<conf['jobs']:
            item=heapq.heappop(ready)
            m=item[-1]
            if any(k in m for k in conf['slow']) and workers: held.append(item);continue
            launch(m)
        for item in held: heapq.heappush(ready,item)
    if workers: time.sleep(.24)
msg('SUMMARY',len(done),'of',len(nodes),'ok',len(fail),'failed',len(nodes-done-fail),'blocked/unrun')
for m in sorted(fail): msg('failure',m)
for m in targets: msg('target',m,'OK' if m in done else 'INCOMPLETE',len(upstream(m)-done),'remaining')
sys.exit(int(bool(nodes-done)))
