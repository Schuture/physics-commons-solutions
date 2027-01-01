"""In the pristine QS checkout under lake env. Retry a list of pristine files
with the memory variant. Each has *only* stock inputs. Never writes into BASE.
Use --watch with a live build.log to add failures as they occur, or pass a
list of prerequisite-complete upstream modules explicitly.
"""
import re,subprocess as sp,sys,os,time,datetime,shlex
from pathlib import Path
base=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve()
assert base!=out
exe='lean' if os.getenv('RETRY_RELEASE')=='1' else '../bench/bin/low6'
args=sys.argv[3:]
watch=args[0]=='--watch'
todo=[] if watch else args[:]
logfile=Path(args[1]) if watch else None
already={'QS.Data.QuarticRigidityBoundQ4','QS.Proofs.ClockProfileSteps',
         'QS.Proofs.AlgStarDirect','QS.Proofs.ClockProfileIdentity'} if watch else set()
def msg(*a):print(datetime.datetime.now().isoformat(timespec='seconds'),*a,flush=True)
env=os.environ.copy()
env['LEAN_PATH']=str(base)+':'+env['LEAN_PATH']
env['LEAN_NUM_THREADS']='1'
out.mkdir(parents=True,exist_ok=True)
memdir=os.getenv('MEMORY_DIR')
active={}
nfail=0
limit=int(os.getenv('MAX_EXTRA',3))
msg('base',base,'out',out,'variant',exe,'workers',limit)
print(sp.check_output([exe,'--version'],text=True))
def readlog(m):return out/(m+'.log')
while True:
    for m,(p,beg) in list(active.items()):
        code=p.poll()
        if code is None:continue
        text=readlog(m).read_text()
        msg('OUTPUT',m,'\n'+text)
        o=out/Path(m.replace('.','/')).with_suffix('.olean')
        if code or 'declaration uses `sorry`' in text or not o.exists():
            msg('FAIL',m,'exit',code,'sec',round(time.time()-beg,1));nfail+=1
        else:
            msg('OK',m,'sec',round(time.time()-beg,1))
            (out/(m+'.ok')).write_text(m+'\n')
        del active[m]
    if watch:
        old=logfile.read_text(errors='replace')
        for m in re.findall(r'^\S+ FAIL (QS\.\S+) exit -9 ',old,re.M):
            if m not in already and m not in todo:todo.append(m)
        if ' SUMMARY ' in old or (out/'stop').exists():watch=False
    if not todo and not active and not watch:break
    if todo and len(active)<limit:
        if memdir:
            stat=(Path(memdir)/'memory.stat').read_text()
            rss=int(re.search(r'total_rss (\d+)',stat).group(1))//2**20
            if rss>50500: time.sleep(4);continue
        m=todo.pop(0)
        assert re.fullmatch(r'QS(?:\.\w+)+',m)
        already.add(m)
        src=Path(m.replace('.','/')).with_suffix('.lean')
        o=out/src.with_suffix('.olean')
        o.parent.mkdir(parents=True,exist_ok=True)
        mark=out/(m+'.ok')
        if mark.exists() and o.is_file():
            msg('resume',m);continue
        assert not o.is_symlink()
        cmd=['/usr/bin/time','-v',exe,'-j1','-DautoImplicit=false','-DrelaxedAutoImplicit=false',
             '-o',str(o),str(src)]
        if exe=='lean':cmd.insert(4,'-DElab.async=false')
        if os.getenv('RETRY_BUDGET'):cmd.insert(4,'-DmaxHeartbeats='+str(int(os.environ['RETRY_BUDGET'])))
        msg('RUN',m,shlex.join(cmd))
        with readlog(m).open('w') as f:
            active[m]=(sp.Popen(cmd,env=env,stdout=f,stderr=sp.STDOUT),time.time())
    time.sleep(3 if watch else 1)
msg('SUMMARY',nfail,'failed')
sys.exit(int(nfail!=0))
