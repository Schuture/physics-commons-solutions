"""Run in QS via lake env with base build and an empty output directory.
Extract four actual applications and make their outstanding inputs explicit.
"""
from pathlib import Path
import os,sys,subprocess as sp,difflib,shlex,datetime
here=Path(__file__).resolve().parent/'conditional'
base,out=map(lambda p:Path(p).resolve(),sys.argv[1:3])
out.mkdir(parents=True,exist_ok=True)
assert base!=out
os.environ['LEAN_PATH']=str(out)+':'+str(base)+':'+os.environ['LEAN_PATH']
os.environ['LEAN_NUM_THREADS']='1'
def run(f):
    obj=out/f.with_suffix('.olean').name
    cmd=['lean','-j1','-DautoImplicit=false','-DrelaxedAutoImplicit=false','--root='+str(f.parent),
         '-o',str(obj),str(f)]
    print(datetime.datetime.now(),shlex.join(cmd),flush=True)
    p=sp.run(cmd,stdout=sp.PIPE,stderr=sp.STDOUT,text=True)
    print(p.stdout,flush=True)
    if p.returncode or 'declaration uses `sorry`' in p.stdout or not obj.is_file():sys.exit(1)
    print(datetime.datetime.now(),'OK',f.stem,flush=True)
print(sp.check_output(['lean','--version'],text=True))
run(here/'ClockCases.lean')
for n in ['ParticularConics','CubicFirstConic','EarlyPairConic','CubicPairConic']:
    f=Path('QS/Proofs')/(n+'.lean')
    orig=s=f.read_text()
    dest=out/('Local'+n+'.lean')
    if n in ('ParticularConics','CubicFirstConic'):
        for d in ['ParticularAlgebraicity','ParticularPlaces','ThirdSpeedExclusion','CubicPairConic']:
            s=s.replace('import QS.Proofs.'+d+'\n','')
        s=s[:s.index('public theorem '+n+'.proof :')]+'end QS\n'
    else:
        s=s.replace('import QS.Proofs.ClockCurveExclusionLocalP5','public import ClockCases')
        s=s.replace(n+'.proof :',n+'.with_clock (table : Verification.ClockCases) :')
        s=s.replace('u.conics5 ','table u ')
        if n=='CubicPairConic':
            s=s.replace('private theorem center (','private theorem center (table : Verification.ClockCases) (')
            s=s.replace(' => center hj hr',' => center table hj hr')
    dest.write_text(s)
    print(''.join(difflib.unified_diff(orig.splitlines(True),s.splitlines(True),fromfile=str(f),tofile=dest.name)))
    run(dest)
run(here/'ConicRows.lean')
