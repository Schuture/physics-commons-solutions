"""Smoke-test the actual bodies in Closed.lean on stock Lean.
Run in the checkout under Lake. This stage is explicitly conditional on
both circle statements. No result here can be used as input to Closed.
"""
import subprocess as sp, sys, os, re, difflib, shlex
from pathlib import Path
base,out=map(lambda name:Path(name).resolve(),sys.argv[1:3])
assert out!=base
out.mkdir(exist_ok=True,parents=True)
orig=Path(__file__).with_name('Closed.lean').read_text()
s=orig.replace('import QS.Proofs.Rigidity','import Endpoint')
s=s.replace('namespace Verification','namespace Verification.BodyTest')
s=s.replace('end Verification','end Verification.BodyTest')
s=s.replace('Verification.','Verification.BodyTest.').replace('BodyTest.BodyTest','BodyTest')
s=s.replace('/-- The geometric proof is the pinned theorem, with no geometry premise. -/','/-- Application test with the two circle statements as parameters. -/')
s=s.replace('  complete h','  complete one definite h')
s=re.sub(r'^(theorem \w+) ',r'\1 (one : RankOneCircle) (definite : DefiniteCircle)\n    ',s,flags=re.M)
s=s.replace('apply_rigidity QS.Rigidity.proof','apply_rigidity (Replay.rigidityReduction one definite)')
s=s.replace('QS.Rigidity.proof','Replay.rigidityReduction')
assert s.count('(one : RankOneCircle)')==5
f=out/'TestBody.lean'
f.write_text(s)
print(''.join(difflib.unified_diff(orig.splitlines(True),s.splitlines(True),fromfile='Closed.lean',tofile='TestBody.lean')),flush=True)
args=['lean','-j1','--root='+str(out),str(f)]
print(shlex.join(args),flush=True)
env=dict(os.environ,LEAN_NUM_THREADS='1',LEAN_PATH=str(base)+':'+os.environ['LEAN_PATH'])
p=sp.run(args,env=env,text=True,stdout=sp.PIPE,stderr=sp.STDOUT)
print(p.stdout)
if p.returncode or 'declaration uses `sorry`' in p.stdout:sys.exit(1)
print('Success with the two explicit circle parameters')
