"""Run from QS inside lake env. Prioritize original place modules after
checking the original quartic test. Do not use the conditional copies.
"""
from pathlib import Path
import os,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from graph import *
base=Path(sys.argv[1]).resolve()
ok={k.stem for k in base.glob('*.ok')}
place=upstream('QS.Proofs.ParticularPlaces')
pending=place-ok
assert all('QS.Proofs.PlaceZeroSignedQuarticCheck' in upstream(k) for k in pending)
# Keep heavy modules on the bounded-cache compiler for the supplementary tree.
assert 'QS.Proofs.PlaceZeroSignedQuarticCheck' in ok
print('remaining in place branch',len(pending),'of',len(place),flush=True)
sys.argv=[str(here/"compile.py"),"--memo",str(base),"QS.Proofs.ParticularPlaces"]
os.environ["EXTRA_LOW"]=" ".join(sorted(m for m in pending if dec[m]))
import compile as build
