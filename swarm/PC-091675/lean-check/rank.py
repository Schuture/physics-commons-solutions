"""Reproduce either conditional compilation of RankOneCircle and its application.
Run under lake env from the pinned checkout with argument WORK, optionally
--memo for the variant which leaves just two finite hypotheses.
The ordinary construction uses stock Lean for all original prerequisites,
including those that were replayed with the stock checker in the reported run.
"""
from graph import *
import os,sys,subprocess as sp,shlex
out=Path(sys.argv[1]).resolve()
memo='--memo' in sys.argv[2:]
four='--four' in sys.argv[2:]
assert not (memo and four)
key={
   'star':'QS.Proofs.AlgStarDirect',
   'shell':'QS.Lib.ShellCutCheck',
   'mixed':'QS.Data.AlgStarMixed',
   'angular':'QS.Proofs.AngularHOneCheck',
   'tilt':'QS.Data.LargeTiltSeries',
   'endpoint':'QS.Proofs.LargeTiltEndpointCheck',
   'right':'QS.Proofs.TransverseCenterRightDirect',
}
if memo:key={k:v for k,v in key.items() if k in {'star','shell'}}
if four:key={k:v for k,v in key.items() if k in {'star','shell','angular','tilt'}}
rank='QS.Proofs.RankOneCircle'
cut=set(key.values())
assert cut<=upstream(rank)
affected={m for m in upstream(rank) if upstream(m)&cut}
parts=set().union(*(deps[m] for m in affected))-affected
assert scope(parts)==upstream(rank)-affected
roots=parts|{'RowReduction','Moving'}
assert not scope(roots)&affected
print('finite premises',len(cut), sorted(cut))
print('base modules',len(scope(roots)),'changed modules',len(affected))
if '--plan' in sys.argv:sys.exit(0)
def run(*args,env=os.environ):
    cmd=[sys.executable,'-Bu',*map(str,args)]
    print(shlex.join(cmd),flush=True)
    sp.run(cmd,env=env,check=True)
base=out/'mixed'/'build' if memo else out/'build'
cond=out/('ranktwo' if memo else 'rankfour' if four else 'rankseven')
run(here/'compile.py',*(['--memo'] if memo else []),base,*sorted(roots))
run(here/'certificates.py',base,cond,*key,env={**os.environ,'RANK_ONLY':'1','SEVEN':str(int(not memo and not four)), 'FOUR':str(int(four))})
