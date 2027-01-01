"""Check the original line, half and pull finite claims one by one.
Run under lake env in the clean pinned project, with arguments
conditional-place-directory BASE OUTPUT. No edits to the input trees.
"""
from pathlib import Path
import datetime,os,re,sys,shlex,subprocess as sp,time
place,base,out=(Path(f).resolve() for f in sys.argv[1:4])
out.mkdir(exist_ok=True,parents=True)
assert place!=out and base!=out
variant=out/"variant"
if variant.exists():assert variant.read_text().strip()==str(place)
else:variant.write_text(str(place)+"\n")
os.environ['LEAN_PATH']=':'.join(map(str,[out,place/'build',base,os.environ['LEAN_PATH']]))
os.environ['LEAN_NUM_THREADS']='1'
def msg(*s):print(datetime.datetime.now().isoformat(timespec='seconds'),*s,flush=True)
def rel(m,ext):return out/(m+ext)
spec={'Pull':('J',5),'Line':('Line',2),'Half':('Half',3)}
proofs={}
groups={}
def source(m,data):
    p=rel(m,'.lean')
    if p.exists():assert p.read_text()==data
    else:
        assert not rel(m,'.olean').exists()
        p.write_text(data)
    msg('SOURCE',m,'\n'+data)
for k,(f,num) in spec.items():
    name='PlaceMixture'+f+'Check'
    module='QS.Proofs.'+name
    assert (place/(module+'.ok')).is_file()
    # Read the actual declarations from the clean tree. Preserve the
    # namespaces, opened identifiers, statement and decisive proof body.
    text=Path('QS/Proofs',name+'.lean').read_text()
    ns=re.search(r'^namespace (.+)$',text,re.M)[1]
    ops='\n'.join(re.findall('^open .*$',text,re.M))
    fields=re.findall(r'^theorem (\w+)\s*:\s*(.*?)\s*:=\s*by\s+decide \+kernel',text,re.S|re.M)
    assert len(fields)==num and all(p.endswith('= true') for n,p in fields)
    names=[]
    for key,expr in fields:
        m=k+'Claim_'+key
        names.append(m)
        source(m,f"""module
public import {module}
public section
namespace {ns}
{ops}

set_option maxRecDepth 100000 in
set_option maxHeartbeats 1000000000 in
theorem {m} : {expr} := by decide +kernel

#print axioms {m}
end {ns}
""")
    proofs[k]=names
    groups[k]=k+'Fields'
    source(groups[k],'module\n'+''.join('public import '+n+'\n' for n in names)+f"""
public section
namespace {ns}

theorem all_{k} : {k}Test := ⟨"""+', '.join(names)+f"""⟩
#print all_{k}
#print axioms all_{k}
end {ns}
""")
def valid(m):return rel(m,'.ok').is_file() and rel(m,'.olean').is_file()
def rss():
    if 'MEMORY_DIR' not in os.environ:return 0
    return int(re.search(r'total_rss (\d+)',(Path(os.environ['MEMORY_DIR'])/'memory.stat').read_text())[1])//2**20
def workers():
    if 'MEMORY_DIR' not in os.environ:return 0
    return sum(1 for line in sp.run(['ps','-C','lean','-C','low6','-C','leanchecker','-o','stat='],text=True,stdout=sp.PIPE).stdout.splitlines() if 'Z' not in line)
todo=proofs['Pull'][3:]+proofs['Line']+proofs['Half']+proofs['Pull'][:3]
todo=[m for m in todo if not valid(m)]
only=set(os.getenv('PLACE_ONLY_FIELDS','').split())
assert only<=set().union(*proofs.values())
if only:todo=[m for m in todo if m in only]
active={};failed=[]
limit=int(os.getenv('PLACE_CHECK_JOBS','3'))
def run(m):
    cmd=['lean' if m in groups.values() else '../bench/bin/low6','-j1','-DautoImplicit=false',
         '-DrelaxedAutoImplicit=false','--root='+str(out),'-o',str(rel(m,'.olean')),str(rel(m,'.lean'))]
    msg('RUN',m,shlex.join(cmd))
    with rel(m,'.txt').open('w') as f:active[m]=sp.Popen(cmd,stdout=f,stderr=sp.STDOUT)
while True:
    for m,p in list(active.items()):
        if p.poll() is None:continue
        txt=rel(m,'.txt').read_text()
        print(txt,flush=True)
        if p.returncode or 'declaration uses `sorry`' in txt or not rel(m,'.olean').is_file():
            msg('FAIL',m,p.returncode)
            failed.append(m)
        else:
            msg('OK',m)
            rel(m,'.ok').write_text(m+'\n')
        del active[m]
    for k,names in proofs.items():
        m=groups[k]
        if not valid(m) and m not in active and m not in failed and m not in todo and all(map(valid,names)):
            todo.insert(0,m)
    if (out/'stop').exists():
        for p in active.values():
            if p.poll() is None:p.terminate()
        if not active:break
    elif not todo and not active:break
    elif todo and len(active)<limit and workers()<15 and rss()<46500-1200*len(active):run(todo.pop(0))
    time.sleep(1.5)
msg('SUMMARY',failed,'unrun',todo)
sys.exit(int(bool(failed or todo)))
