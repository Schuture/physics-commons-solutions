"""Reproduce the stock conditional application in Parts from a fresh checkout.
Run under lake env inside qs. Only QuarticRigidityBoundQ4's boolean theorem
is extracted as a parameter in its PressureP5Assembly branch.
"""
from graph import *
import subprocess as sp,os,sys,shlex
out=Path(sys.argv[1]).resolve()
target=sys.argv[2] if len(sys.argv)>2 else 'Parts'
assert target in ('Parts','Resolved')
def run(*args,env=os.environ):
    cmd=[sys.executable,'-Bu',*map(str,args)]
    print(shlex.join(cmd),flush=True)
    sp.run(cmd,check=True,env=env)
q='QS.Data.QuarticRigidityBoundQ4'
branch='QS.Proofs.PressureP5Assembly'
deferred={m for m in upstream(target) if q in upstream(m)}
assert deferred<=upstream(branch)|{'Parts','Resolved'}
roots=set().union(*(deps[m] for m in deferred))-deferred
assert scope(roots)==upstream(target)-deferred
roots.add('Axioms')
run(here/'compile.py',out/'build',*sorted(roots))
run(here/'certificates.py',out/'build',out/'quartic','quartic',
    env={**os.environ,'PRESSURE_ONLY':'1'})
run(here/'parts.py',out/'parts',out/'build',out/'build',out/'quartic'/'build',
    '--quartic','--target',target)
