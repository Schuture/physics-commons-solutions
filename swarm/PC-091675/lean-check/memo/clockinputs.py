"""Select unmodified ancestors of the three named conic roots.
Run when the downstream scheduler is idle on these branches.
"""
from pathlib import Path
import os,sys,subprocess as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from graph import *
base=Path(sys.argv[1]).resolve()
ok={p.stem for p in base.glob('*.ok')}
cut={'QS.Proofs.ClockProfileIdentity','QS.Lib.ClockDivergentCheck',
     'QS.Lib.ClockZeroPlaceSlowChecks','QS.Lib.ClockOrdinaryPoleDivergentCheck',
     'QS.Lib.ClockCurveBranchTest','QS.Data.ClockSylvesterTests'}
wanted=scope(['QS.Proofs.CubicPairConic','QS.Proofs.EarlyPairConic','QS.Proofs.ThirdSpeedExclusion'])
unaffected={m for m in wanted if not upstream(m)&cut}
pending=unaffected-ok
print('selected',len(unaffected),'remaining',sorted(pending),flush=True)
assert len(pending)<=25
assert not (pending & {'QS.Lib.ClockDivergentCheck','QS.Lib.ClockZeroPlaceSlowChecks'})
if pending:
    cmd=[sys.executable,'-Bu',str(here/'compile.py'),'--memo',str(base),*sorted(pending)]
    sys.exit(sp.call(cmd))
