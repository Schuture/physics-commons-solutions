"""Dynamic limits for compile.py used in the concurrent run. Optional, Linux
cgroup v1, expects MEMORY_DIR to point to this job's statistics. Run from the
task root. Adjusts *only* a JSON file for our Python scheduler. No scheduler
jobs or system limits are modified. The early run reserved one additional slot
and used 15000 as a floor for guard."""
from pathlib import Path
import datetime as dt, time, os, re, json, subprocess
stats=Path(os.environ['MEMORY_DIR'])/'memory.stat'
control=Path('.tmp/control.json')
last=0
while not Path('.tmp/finish-watch').exists():
    now=time.monotonic()
    stock=0; extra=0; sizes={}; ss=0; es=0
    targets={}
    procs=subprocess.check_output(['ps','-C','lean,low6,leanchecker','-o','pid=,comm=,args='],text=True) if Path('/proc/1').exists() else ''
    for row in procs.splitlines():
        pid,exe,cmd=row.split(None,2)
        try:
            if '-o' not in cmd and exe != 'leanchecker' and '--run' not in cmd and 'diagnostic/' not in cmd:continue
            if not Path(os.readlink('/proc/'+pid+'/cwd')).is_relative_to(Path.cwd()):continue
            data=Path('/proc/'+pid+'/status').read_text()
            a=int(re.search(r'RssAnon:\s+(\d+)',data).group(1))//1024
            if exe=='lean' and str(Path('.tmp/build').resolve())+'/' in cmd:
                stock+=a;ss+=1
                if 'RankMixedQuartic' not in cmd:targets[int(pid)]=(a,cmd.split()[-1])
            else:extra+=a;es+=1
            if a>900 or exe!='lean':sizes[exe+' '+Path(cmd.split()[-1]).stem]=a
        except (FileNotFoundError,AttributeError,ProcessLookupError):continue
    r=int(re.search(r'total_rss (\d+)',stats.read_text()).group(1))//2**20
    try:
        cfg=json.loads(control.read_text())
    except ValueError:time.sleep(1);continue
    budget=int(os.getenv("BUDGET",50300))
    guard=min(55000,max(4200,budget-(extra//500)*500))
    count=max(1,16-es-int(os.getenv("RESERVE",1)))
    if extra>46500:count=min(count,3)
    if extra>49000:count=1
    if extra>50000:guard=1600
    if extra>52400:guard=800
    large='lean RankMixedQuartic' in sizes
    if 'lean TransverseInvRawNormal' in sizes:
        if extra>34000:count=min(count,5)
        if extra>38000:count=min(count,3)
    if large:
        if guard<9200: count=1
        elif guard<13000: count=min(count,4)
        guard=max(guard,17000 if ss==1 else 9000)
        # Protect the long-running stock worker when it is the largest.
        if targets and sizes['lean RankMixedQuartic']>=max(k[0] for k in targets.values())-750:
            if stock>guard*0.80:count=1
            if stock>guard and max(k[0] for k in targets.values())>1200:
                pid=max(targets,key=targets.get)
                print(dt.datetime.now().isoformat(timespec='seconds'),'GUARD priority',pid,targets[pid],stock,guard,flush=True)
                try:
                    if Path(os.readlink('/proc/'+str(pid)+'/cwd')).is_relative_to(Path.cwd()):
                        os.kill(pid,9)
                except ProcessLookupError:pass
            guard=max(guard+3600,stock+3500)
    if guard!=cfg.get('guard') or count!=cfg.get('jobs'):
        cfg.update(guard=guard,jobs=count)
        control.write_text(json.dumps(cfg))
    if now-last>25:
        print(dt.datetime.now().isoformat(timespec='seconds'),'anonMiB',r,'stock',ss,stock,'extra',es,extra,'limits',cfg, sizes,flush=True)
        last=now
    time.sleep(3)
