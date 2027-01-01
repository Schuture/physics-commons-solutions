"""Run in QS under lake env. Join conditional proof branches without changing
any of the source or build directories used for their inputs. Usage:
combined.py WORK BASE [Joined|Combined|Narrow|Horizon|Clock|Final]. Run after ranktwo and diagnostics.
"""
from graph import *
import datetime,sys,subprocess as sp,shlex,os,filecmp
work,base=(Path(x).resolve() for x in sys.argv[1:3])
target=sys.argv[3] if len(sys.argv)>3 else 'Joined'
assert target in ('Joined','Combined','Narrow','Horizon','Clock','Final')
clock=target in ('Clock','Final')
horizon=target=='Horizon' or (clock and os.getenv('USE_HORIZON')=='1')
out=work/('sum'+target+os.getenv('RUN_TAG',''))
out.mkdir(exist_ok=True)
rank=work/'ranktwo'
branches=[rank]
roots=['QS.Proofs.RankOneCircle','RowReduction','QS.Data.ClockProfileSteps',
       'QS.Proofs.AlgStarCompute','QS.Lib.ShellCutMatrix']
jobs=['Joined']
if target!='Joined':
    branches.append(work/('horizon' if horizon else 'independent'))
    roots+=['QS.Proofs.IndependentClockExclusion','PressurePart']
    jobs+=['Moving','PressurePart']
    if target=='Combined':jobs+=['Combined']
narrow=clock or target in ('Narrow','Horizon')
if narrow:
    roots+=['QS.Proofs.ParticularAlgebraicity','QS.Proofs.ThirdSpeedExclusion']
    inps={'QS.Lib.ClockCurveExclusionCasesP5','QS.Statements.PressureRows'}
    for k in ['CubicFirstConic','CubicPairConic','EarlyPairConic','ParticularConics']:
        inps.update(deps['QS.Proofs.'+k])
    inps-={'QS.Proofs.'+k for k in ['ParticularAlgebraicity','ThirdSpeedExclusion','ParticularPlaces',
                                   'CubicPairConic','ClockCurveExclusionLocalP5']}
    roots+=sorted(inps)
    jobs+=['Narrow']
clockroot='QS.Proofs.ClockCurveExclusionLocalP5'
placeroot='QS.Proofs.ParticularPlaces'
if clock:
    clockdir=work/os.getenv('CLOCK_VARIANT','clockall')
    branches.append(clockdir)
    roots.append(clockroot)
    deps['QS.Proofs.ClockProfileIdentity']={'QS.Data.ClockProfileSteps'}
    upstream.cache_clear()
    jobs.append('ClockJoin')
if target=='Final':
    placedir=work/os.getenv('PLACE_VARIANT','place')
    branches.append(placedir)
    roots.append(placeroot)
    jobs.append('FiniteConclusion')
def msg(*a):print(datetime.datetime.now().isoformat(timespec='seconds'),*a,flush=True)
def path(r,m,x='.olean'):return r/Path(m.replace('.','/')).with_suffix(x)
def link(r,m):
    p=path(r,m)
    assert p.is_file(),p
    for x in ('.olean','.olean.private','.olean.server','.ir','.ir.sig'):
        orig=path(r,m,x)
        if not orig.is_file():continue
        dest=path(out,m,x)
        dest.parent.mkdir(exist_ok=True,parents=True)
        if not dest.is_symlink():dest.symlink_to(orig)
        assert orig.resolve()==dest.resolve()
marks={r:{k.stem for k in r.glob('*.ok')} for r in branches}
assert 'RankChecks' in marks[rank]
custom=set().union(*marks.values())
assert 'QS.Proofs.AlgStarDirect' in custom and 'QS.Lib.ShellCutCheck' in custom
indep='QS.Proofs.IndependentClockExclusion'
if target!='Joined':assert indep in custom
if clock:assert clockroot in marks[clockdir]
if target=='Final':assert placeroot in marks[placedir]
closure=scope(roots)
used=set(); shared=0;modified=0
msg('target',target,'roots',roots,'branches',branches,'base',base)
for m in topo:
    if m not in closure or m in jobs:continue
    assert deps[m]<=used|set(jobs),m
    if m in custom:
        selected=[r for r in branches if m in marks[r]]
        r=selected[0]
        # Check that the common branch has identical sources, recursive
        # source signatures, and Lean's public module data. Select all
        # associated private/server files together from the same run.
        for other in selected[1:]:
            assert path(r/'src',m,'.lean').read_bytes()==path(other/'src',m,'.lean').read_bytes()
            assert (r/(m+'.ok')).read_bytes()==(other/(m+'.ok')).read_bytes()
            assert filecmp.cmp(path(r/'build',m),path(other/'build',m),shallow=False)
            shared+=1
        link(r/'build',m)
        modified+=1
    else:
        assert not upstream(m)&custom,(m,upstream(m)&custom)
        assert (base/(m+'.ok')).exists(),m
        link(base,m)
    used.add(m)
msg('linked',len(used),'changed',modified,'equal public overlaps',shared)
if narrow:
    for m in ('ClockCases','LocalEarlyPairConic','LocalCubicPairConic',
              'LocalCubicFirstConic','LocalParticularConics','ConicRows'):
        link(work/'conicrows',m)
if target=='Final':
    proofdir=work/os.getenv('PROOF_DIR','place')
    # Check the same PlaceTest declaration was used by PlaceProof.
    m='QS.Proofs.PlaceZeroSignedQuarticCheck'
    for ext,sub in (('.lean','src'),('.olean','build')):
        assert filecmp.cmp(path(proofdir/sub,m,ext),path(placedir/sub,m,ext),shallow=False)
    link(proofdir/'build','PlaceProof')
link(rank/'build','RankChecks')
for m in ('StarPoly','StarTest','StarJet','Calculations'):link(work/'diagnostic-stars',m)
link(work/'diagnostic-shell','ShellTest')
link(work/'diagnostic','ClockTest')
os.environ['LEAN_PATH']=str(out)+':'+os.environ['LEAN_PATH']
os.environ['LEAN_NUM_THREADS']='1'
msg(sp.check_output(['lean','--version'],text=True).strip())
for m in jobs:
    src=source.get(m,here/'conditional'/(m+'.lean'))
    assert src.parent in (here,here/'conditional')
    if (horizon and m=='Narrow') or m in ('ClockJoin','FiniteConclusion'):
        instances=[]
        if horizon:instances.append('QS.IndependentClock.Horizon.Fiber.Test.HorizonTest')
        def add_required(branch,root,provided):
            txt=path(branch/'src',root,'.lean').read_text()
            needed=re.findall(r'^variable \[test[0-9]+ : (QS\.[.\w]+)\]',txt,re.M)
            assert provided in needed
            instances.extend(k for k in needed if k!=provided)
        if m in ('ClockJoin','FiniteConclusion'):
            add_required(clockdir,clockroot,'QS.ClockProfile.Kind.ProfileTest')
        if m=='FiniteConclusion':
            add_required(placedir,placeroot,'QS.PressurePlace.SignedZero.Quartic.PlaceTest')
        old='namespace Verification.'+m
        new=old+'\n'+'\n'.join('#print '+k+'\nvariable ['+k+']' for k in instances)
        txt=src.read_text().replace(old,new)
        src=out/(m+'.lean')
        src.write_text(txt)
        msg('SOURCE',m,'\n'+txt)
    o=path(out,m)
    assert not o.is_symlink()
    cmd=['lean','-j1','--root='+str(src.parent),'-o',str(o),str(src)]
    msg('RUN',m,shlex.join(cmd))
    p=sp.run(cmd,stdout=sp.PIPE,stderr=sp.STDOUT,text=True)
    print(p.stdout,flush=True)
    if p.returncode or 'declaration uses `sorry`' in p.stdout or not o.is_file():sys.exit(1)
    msg('OK',m)
