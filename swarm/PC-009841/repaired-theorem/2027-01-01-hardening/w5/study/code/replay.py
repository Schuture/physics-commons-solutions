"""Rebuild five libraries and replay the first complete configuration per group
in a separate private local tree. Two workers, no edits to original outputs."""
from pathlib import Path
import json,os,shutil,subprocess,sys,time

base=Path(__file__).resolve().parent
root=base.parents[1]
tree=root/'.tmp'/'independent-replay'
out=tree/'submission/code'
tmp=tree/'.tmp'
tmp.mkdir(parents=True,exist_ok=True)
out.mkdir(parents=True,exist_ok=True)
os.environ.update(HOME=str(tree),TMPDIR=str(tmp),OPENBLAS_NUM_THREADS='1',
                  OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
for ext in ('*.cpp','*.py'):
    for p in base.glob(ext):shutil.copyfile(p,out/p.name)
start=time.monotonic()
for f in ('subsets','subsets_hi','character','deletion','sector'):
    subprocess.run(['g++','-std=c++17','-O3','-fPIC','-shared',str(out/(f+'.cpp')),
                    '-o',str(tmp/(f+'.so'))]+(['-lquadmath'] if f in ('subsets','character') else []),
                   cwd=tree,check=True)
print('Compiled five libraries from the copied sources.',flush=True)
groups=('bridge','conditional','deep','edge','fourier','geometry','gradients','haar',
        'high','large','linear','photon','prefix','quenched','regression','sector','sharp','truth')
count=0
for name in groups:
    file=name+'.jsonl'
    original=json.loads((base/file).read_text().splitlines()[0])
    subprocess.run([sys.executable,'-B',str(out/'run.py'),name,'-j','2','--stop','1'],
                    cwd=tree,check=True,stdout=subprocess.PIPE)
    repeat=json.loads((out/file).read_text())
    for f in ('seconds','jobs'):del original[f],repeat[f]
    assert original==repeat, (name,[k for k in original if original[k]!=repeat.get(k)])
    print(name,original['n'],'matches',flush=True)
    count+=original['n']
print(len(groups),'groups,',count,'outer trials incl. replays. Seconds',round(time.monotonic()-start,2))
