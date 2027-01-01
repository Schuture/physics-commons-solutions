"""Supplementary, conditional build on the stock toolchain.
Run inside the pinned QS tree. Inputs in BASE must come from compile.py with that
tree. Separate output, including all sources and unified diffs of the changes.
Parameterize a small number of large *closed expressions*, keeping the actual
hypotheses visible in Lean. No substitute module is used by the pristine build.
"""
from graph import *
import os, sys, shlex, subprocess, difflib, time, hashlib, datetime, json
base=Path(sys.argv[1]).resolve()
out=Path(sys.argv[2]).resolve()
cuts=set(sys.argv[3:])
assert cuts and base!=out
out.mkdir(parents=True,exist_ok=True)
def msg(*a):print(datetime.datetime.now().isoformat(timespec='seconds'),*a,flush=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
cfg=out/'config'
data=json.dumps([str(base),sorted(cuts)])
if cfg.exists():
    oldbase,oldcuts=json.loads(cfg.read_text())
    assert oldbase==str(base) and set(oldcuts)<=cuts
cfg.write_text(data)
q='QS.Data.QuarticRigidityBoundQ4'
a='QS.Proofs.AlgStarDirect'
c='QS.Proofs.ClockProfileIdentity'
s='QS.Proofs.ClockProfileSteps'
mx='QS.Data.AlgStarMixed'
ang='QS.Proofs.AngularHOneCheck'
sh='QS.Lib.ShellCutCheck'
placeCheck='QS.Proofs.PlaceZeroSignedQuarticCheck'
horizon='QS.Lib.HorizonSectionCheck'
pulse='QS.Proofs.IndependentClockExclusionPulse'
dk='QS.Lib.ClockDivergentCheck'
slow='QS.Lib.ClockZeroPlaceSlowChecks'
dpk='QS.Lib.ClockOrdinaryPoleDivergentCheck'
lpk='QS.Lib.ClockOrdinaryPoleLinearCheck'
spk='QS.Lib.ClockOrdinaryPoleSignedCheck'
cpk='QS.Lib.ClockOrdinaryPoleComboCheck'
pole='QS.ClockCurve.Curve.OrdinaryPole.'
placeRoot='QS.Proofs.ParticularPlaces'
place=os.getenv('PLACE_ONLY')=='1'
clockOnly=os.getenv('CLOCK_ONLY')=='1'
algOnly=os.getenv('ALG_ONLY')=='1'
lt='QS.Data.LargeTiltSeries'
lep='QS.Proofs.LargeTiltEndpointCheck'
right='QS.Proofs.TransverseCenterRightDirect'
star='QS.ParticularAlg.Fast.Branch.Signed.StarSeries.Compute'
cl='QS.ClockProfile.Kind'
Q='QS.Quartic.Tables'
# Each entry gives an upstream module, namespace, class, and the exact
# theorem name(s) it contains, in order. Each field is a closed proposition.
syl='QS.Data.ClockSylvesterTests'
drop='QS.Proofs.PlaceSpinLiftDropVerify'
mixture='QS.Proofs.PlaceMixture'
press='QS.PressurePlace.'
specs={
    'syl':(syl,'QS.ClockProfile.Witness','SylvesterTest',['fastTests','linearTests']),
    'drop':(drop,press+'LiftJet.Spin.Drop','DropTest',['admissible','checked']),
    'half':(mixture+'HalfCheck',press+'Pole.HalfSeries.Partner','HalfTest',['fast_ok','left_ok','right_ok']),
    'line':(mixture+'LineCheck',press+'LiftJet.Line.Mix.Slope','LineTest',['left_ok','right_ok']),
    'pull':(mixture+'JCheck',press+'LiftJet.Spin.Pull.Branch','PullTest',['qSlow','qMain','qExc','detMain','detExc']),
    'horizon':(horizon,'QS.IndependentClock.Horizon.Fiber.Test','HorizonTest',['verified']),
    'pulse':(pulse,'QS.ClockExclusion.Series.Pulse','PulseTest',['verified']),
    'divergent':(dk,'QS.ClockCurve.Curve.Divergent','DivergentTest',['tests']),
    'slow':(slow,'QS.ClockCurve.Curve.ZeroPlace.Code.Slow','SlowTest',['verified']),
    'divpole':(dpk,pole+'Series.Divergent','PoleTest',['frac_verified','verified']),
    'linear':(lpk,pole+'Linear','LinearTest',['verified']),
    'signed':(spk,pole+'Signed.Row','SignedTest',['verified']),
    'combo':(cpk,pole+'Signed.Combo','ComboTest',['verified']),
    'place':(placeCheck,'QS.PressurePlace.SignedZero.Quartic','PlaceTest',['exceptional_check']),
    'endpoint':(lep,'QS.LargeTilt.Endpoint.Rows','EndpointTest',['first_checked','last_checked']),
    'right':(right,'QS.RankTransverse.V.Fast.Angle.Right.Compute','RightTest',['direct']),
    'mixed':(mx,star.replace('.Compute','.Mixed'),'MixedTest',['withPole_check']),
    'angular':(ang,'QS.AngularHOne.System','AngularTest',['direct']),
    'shell':(sh,'QS.IndependentClock.Shell.CutTest','ShellTest',['verified']),
    'tilt':(lt,'QS.LargeTilt.Series.Data','TiltTest',['flow','pressure']),
    'quartic':(q,Q,'QuarticTest',['bq4_check']),
    'star':(a,star,'StarTest',['direct']),
    'clock':(c,cl,'ProfileTest',['fast_agrees','linear_agrees']),
    'steps':(s,cl,'StepTest',['fast_steps','linear_steps'])
}
labels={m:(ns,title,names) for k,(m,ns,title,names) in specs.items() if k in cuts}
assert len(labels)==len(cuts)
def propvar(m):
    ns,title,_=labels[m]
    return ns+'.'+title
def explicit(m,txt):
    ns,title,names=labels[m]
    # The terminal proofs are replaced by projections of the printed class.
    # Read their types verbatim from the checkout.
    first=None
    if m==syl:
        # Retain both original data definitions above the two terminal checks.
        txt=txt[:txt.index('-- Each minor')]+txt[txt.index('-- Descending',txt.index('theorem fastTests')):]+ '\n'
        orig=source[m].read_text()
        txt=txt[:txt.index('-- Each minor')]+orig[orig.index('theorem fastTests'):orig.index('-- Descending',orig.index('theorem fastTests'))]+txt[txt.index('theorem linearTests'):]
    if m==mx:
        txt=txt[:txt.index('-- The merge traverses')]+txt[txt.index('def withPole4 '):]
    fields=[]; thms=[]
    for name in names:
        found=re.search(r'^(?:public )?theorem '+name+r'\s*:\s*(.*?)\s*:=',txt,re.S|re.M)
        assert found,(m,name)
        if first is None:first=found.start()
        p=found.group(1)
        fields.append('  '+name+' : '+p)
        thms.append('theorem '+name+' [h : '+title+'] : '+p+' := h.'+name)
    if m==mx:
        p='check true 8 7 zeroV = true'
        fields.append('  zeroV_check : '+p)
        thms.append('theorem zeroV_check [h : '+title+'] : '+p+' := h.zeroV_check')
    pos=txt.rindex('\nend\n') if m in (a,q,mx,lt,right) else txt.rindex('\nend ')
    if m in (dk,horizon):first=txt.index('set_option maxHeartbeats')
    elif m in (slow,drop):first=txt.index('set_option maxRecDepth')
    elif m==q: first=txt.index('-- Evaluate all four steps')
    elif m==a: first=txt.index('-- Substitute six jets')
    elif m in (c,s): first=txt.index('-- ',txt.index('namespace '+ns))
    elif m==mx:first=txt.rindex('-- The merge traverses')
    elif m in (ang,placeCheck):first=txt.index('set_option maxRecDepth')
    elif m==sh:first=txt.index('-- Ten integer jets')
    elif m==lep:first=txt.index('set_option maxRecDepth')
    elif m==right:first=txt.index('-- Check the six velocity equations')
    elif m==lt:
        first=txt.index('-- Check all weighted multiplier')
        raw=Path('QS/Lib/LargeTiltSeriesElim.lean').read_text()
        count=0
        body='set_option maxRecDepth 100000 in\ntheorem tests [h : TiltTest] : Tests rows := by\n  constructor\n'
        for name,test in re.findall(r'^  (\w+) : Consequence r (.+)$',raw,re.M):
            fields.append('  check_'+name+' : test rows '+test+' '+name+' = true')
            body+='  · exact ⟨'+name+', h.check_'+name+'⟩\n'
            count+=1
        assert count==9
        thms.append(body)
    if m in (a,sh,right,lpk,spk,cpk,dpk):thms=['public '+t for t in thms]
    pre='public ' if m in (a,sh,right,lpk,spk,cpk,dpk) else ''
    if m==lt:thms.append('theorem verified [h : TiltTest] : Verified rows := ⟨flow, pressure⟩')
    if m==lt:
        pos=txt.rindex('\nend\n')
        pre='open ActiveClock ActiveClock.Packed\n\n'+pre
    return txt[:first]+pre+'class '+title+' : Prop where\n'+'\n'.join(fields)+'\n\n'+'\n'.join(thms)+'\n\n#print '+propvar(m)+'\n'+txt[pos:]
def augment(m,txt):
    if algOnly and m=='QS.Proofs.ParticularAlgebraicity':
        txt=txt.replace('QS.ParticularAlgebraicity.proof','QS.ParticularAlgebraicity.with_tests')
        txt+='\n#print QS.ParticularAlgebraicity.with_tests\n#print axioms QS.ParticularAlgebraicity.with_tests\n'
    if place and m==placeRoot:
        txt=txt.replace('QS.ParticularPlaces.proof','QS.ParticularPlaces.with_test')
        txt+='\n#print QS.ParticularPlaces.with_test\n#print axioms QS.ParticularPlaces.with_test\n'
    if independent and m==indepRoot:
        txt=txt.replace('QS.IndependentClockExclusion.proof','QS.IndependentClockExclusion.with_test')
        txt+='\n#print QS.IndependentClockExclusion.with_test\n#print axioms QS.IndependentClockExclusion.with_test\n'
    if rank or wide:
        for key in ['TransverseKernelRigidity','RankOneCircle']:
            txt=txt.replace('QS.'+key+'.proof','QS.'+key+'.with_tests')
    if m in labels:txt=explicit(m,txt)
    if m=='QS.Proofs.TransverseLargeTiltRowsCheck' and sh in labels:
        txt=txt.replace('set_option maxHeartbeats 32000000 in','set_option maxRecDepth 131072 in\nset_option maxHeartbeats 32000000 in')
        txt=txt.replace(':= by decide +kernel', ":= by\n  dsimp only [input,A,B,A',rowQ,rowC,rowQd,rowM]\n  decide +kernel")

    if m==c and c in labels and s not in labels:
        txt=txt.replace(s,"QS.Data.ClockProfileSteps")
    if m==main:txt=txt.replace('public theorem QS.Rigidity.proof :','public theorem QS.Rigidity.from_finite_tests :')
    others=sorted(labels.keys()&(upstream(m)-{m}))
    if not others:return txt
    prefix=''.join('public import '+k+'\n' for k in others if k not in deps[m])
    for k in others:txt=txt.replace('\nimport '+k+'\n','\npublic import '+k+'\n')
    i=list(re.compile(pat.pattern.decode(),re.M).finditer(txt))[-1].end()
    j=txt.index('\n',i)
    local='\n'.join('variable [test'+str(i)+' : '+propvar(k)+']' for i,k in enumerate(others))
    return txt[:j]+'\n'+prefix+'\n'+local+'\n'+txt[j:]
def endpoint():
    txt=(here/'Closed.lean').read_text()
    txt=txt.replace('QS.Rigidity.proof','QS.Rigidity.from_finite_tests')
    txt=txt.replace('theorem complete','theorem conditional').replace('  complete h','  conditional h')
    txt=txt.replace('Verification.complete','Verification.conditional')
    txt=txt.replace('/-- The geometric proof is the pinned theorem, with no geometry premise. -/','/-- Conditional on the finite tests printed in this file. -/')
    pre='\n'.join('#print '+propvar(m)+'\nvariable [test'+str(i)+' : '+propvar(m)+']' for i,m in enumerate(sorted(labels)))
    txt=txt.replace('namespace Verification','namespace Verification\n'+pre)
    return txt
if c in labels and s not in labels:
    deps[c]={"QS.Data.ClockProfileSteps"}
    upstream.cache_clear()
nodes={m for m in upstream(main) if labels.keys() & upstream(m)}
pressure=os.getenv('PRESSURE_ONLY')=='1'
rank=os.getenv('RANK_ONLY')=='1'
wide=os.getenv('WIDE')=='1'
if wide:assert cuts in ({'star','shell','clock'},{'star','shell','clock','place'})
if place:
    assert 'place' in cuts and cuts<={'place','half','line','pull','drop'}
    nodes &= upstream(placeRoot)
if clockOnly:
    assert 'clock' in cuts and cuts<={'clock','syl','divergent','slow','divpole','linear','signed','combo'}
    nodes &= scope(['QS.Proofs.CubicPairConic','QS.Proofs.EarlyPairConic'])
if algOnly:
    assert cuts=={'star','shell'}
    nodes &= upstream('QS.Proofs.ParticularAlgebraicity')
rankRoot='QS.Proofs.RankOneCircle'
independent=os.getenv('INDEPENDENT_ONLY')=='1'
indepRoot='QS.Proofs.IndependentClockExclusion'
if independent:
    assert 'shell' in cuts and cuts<={'shell','horizon','pulse'} and not rank
    nodes &= upstream(indepRoot)
supplement=os.getenv('RECHECKED_BASE')
four=os.getenv('FOUR')=='1'
several=bool(supplement or os.getenv('SEVEN')=='1' or four)
if rank:
    if four:assert cuts=={'star','shell','angular','tilt'}
    elif several:
        assert cuts-{'quartic','clock'}=={'star','mixed','angular','shell','tilt','endpoint','right'}
    else:assert cuts=={'star','shell'}
    nodes &= upstream(rankRoot)
if pressure:
    assert cuts=={'quartic'}
    nodes &= upstream('QS.Proofs.PressureP5Assembly')
src=out/'src'
build=out/'build'
build.mkdir(exist_ok=True)
def rel(m):return Path(m.replace('.','/'))
def obj(m):return build/rel(m).with_suffix('.olean')
def stamp(m):return out/(m+'.ok')
def signature(m):
    return hashlib.sha256((sha(output(m))+'|'+','.join(stamp(k).read_text()
      for k in sorted(deps.get(m,set())&nodes))).encode()).hexdigest()
def output(m):return src/rel(m).with_suffix('.lean')
supp=set()
if supplement:
    # Proof modules checked with stock leanchecker on stock imports,
    # plus RawNormal (entirely stock). Permit only these and ordinary Lean
    # descendants that have no other memoized module among their imports.
    assert rank
    extra=Path(supplement).resolve()
    checked={'QS.Data.TransverseEndSliceFour','QS.Data.TransverseInvScaledRows'}
    if four:checked.update({mx,lep,right})
    rechecked={line.split()[1] for p in (here/'logs').glob('recheck*.log')
               for line in p.read_text().splitlines() if line.startswith('REPLAYED QS.')}
    assert checked<=rechecked,checked-rechecked
    alts=set((here/'memo/plan.txt').read_text().split())|set((here/'memo/downstream.txt').read_text().split())
    allowed=checked|{'QS.Data.TransverseInvRawNormal'}
    for m in topo:
        if m not in upstream(rankRoot) or m in nodes:continue
        if (base/(m+'.ok')).exists():continue
        if (extra/(m+'.ok')).exists():
            assert upstream(m)&alts<=allowed and not upstream(m)&nodes, m
            assert all(k in supp or (base/(k+'.ok')).exists() for k in deps[m]),m
            supp.add(m)
            msg('supplement',m,'from',extra)
linked=set()
def link(m):
    # Link ONLY unchanged inputs from the specified base outside the changed graph, never its targets.
    assert m not in nodes
    if m in linked:return
    linked.add(m)
    dest=build/rel(m)
    dest.parent.mkdir(exist_ok=True,parents=True)
    for ext in ('.olean','.olean.private','.olean.server','.ir','.ir.sig'):
        source_file=(extra if m in supp else base)/rel(m).with_suffix(ext)
        if source_file.is_file():
            target=dest.with_suffix(ext)
            if not target.is_symlink(): target.symlink_to(source_file)
            assert target.resolve()==source_file.resolve()
def run(m):
    o=obj(m); f=output(m)
    assert not o.is_symlink()
    o.parent.mkdir(exist_ok=True,parents=True)
    low=set(os.getenv('LOW_MODULES','').split())
    if 'CALCULATIONS' in low and dec.get(m,0): low.add(m)
    args=['../bench/bin/low6' if m in low else 'lean','-j1']
    if m.startswith('QS.'):args+=['-DautoImplicit=false','-DrelaxedAutoImplicit=false']
    args+=['--root='+str(src),'-o',str(o),str(f)]
    msg('RUN',m,shlex.join(args))
    start=time.monotonic()
    p=subprocess.run(args,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    if p.stdout:print(p.stdout,flush=True)
    if p.returncode or 'declaration uses `sorry`' in p.stdout or not o.is_file():
        msg('FAIL',m,p.returncode);sys.exit(1)
    msg('OK',m,'sec',round(time.monotonic()-start,3))
    stamp(m).write_text(signature(m))
os.environ['LEAN_PATH']=str(build)+':'+str(base)+':'+os.environ['LEAN_PATH']
os.environ['LEAN_NUM_THREADS']='1'
msg('base',base,'output',out,'cuts',sorted(cuts),'changed graph',len(nodes))
print(subprocess.check_output(['lean','--version'],text=True))
with (out/'conditional.diff').open('w') as diff:
    for m in sorted(nodes if pressure or rank or independent or place or clockOnly or algOnly else nodes|{'Conditional'}):
        orig=source[m] if m in source else here/'Closed.lean'
        raw=orig.read_text()
        new=augment(m,raw) if m in nodes else endpoint()
        path=output(m)
        path.parent.mkdir(exist_ok=True,parents=True)
        if not path.is_file() or path.read_text()!=new:path.write_text(new)
        diff.writelines(difflib.unified_diff(raw.splitlines(True),new.splitlines(True),
          fromfile=str(orig) if m in nodes else 'Closed.lean',tofile='conditional/'+str(path.relative_to(src))))
done=set()
stock=({p.stem for p in base.glob('*.ok')}|supp)-nodes
# Optional input cache for a second conditional target with exactly
# the same unmodified base. Check the recursive signatures and generated
# sources before copying objects. Copies keep the two runs disjoint.
import shutil
for location in os.getenv("CERT_CACHE","").split(os.pathsep):
    if not location:continue
    parent=Path(location).resolve()
    assert parent!=out and json.loads((parent/'config').read_text())[0]==str(base)
    reused=set()
    for m in topo:
        if m not in nodes or stamp(m).exists() or not (deps[m]&nodes)<=reused:continue
        prev=parent/(m+'.ok')
        if not prev.is_file() or prev.read_text()!=signature(m):continue
        if (parent/'src'/rel(m).with_suffix('.lean')).read_bytes()!=output(m).read_bytes():continue
        for k in upstream(m)-nodes:link(k)
        obj(m).parent.mkdir(parents=True,exist_ok=True)
        for ext in ['.olean','.olean.private','.olean.server','.ir','.ir.sig']:
            srcfile=parent/'build'/rel(m).with_suffix(ext)
            newfile=build/rel(m).with_suffix(ext)
            if not srcfile.exists():continue
            assert not newfile.exists() and not newfile.is_symlink()
            shutil.copyfile(srcfile,newfile)
        assert obj(m).is_file()
        stamp(m).write_text(signature(m))
        reused.add(m)
    msg('copied conditional modules',len(reused),parent,sorted(reused))
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
parallel=int(os.environ.get('CERT_JOBS','1'))
if parallel>1:msg('concurrent workers',parallel)
pool=ThreadPoolExecutor(parallel)
active={}
failed=set()
h=tail(nodes)
ordered=sorted([m for m in topo if m in nodes],key=lambda m:-h[m])
def busy():
    if 'MEMORY_DIR' not in os.environ:return False
    st=(Path(os.environ['MEMORY_DIR'])/'memory.stat').read_text()
    return int(re.search(r'total_rss (\d+)',st).group(1))//2**20>51000-len(active)*2600
while True:
    ready=[m for m in ordered if m not in done and m not in active and m not in failed and deps[m]<=stock|done]
    if not ready and not active:break
    stalled=False
    for m in ready:
        if stamp(m).is_file() and stamp(m).read_text()==signature(m):
            assert obj(m).is_file()
            done.add(m)
            continue
        if len(active)>=parallel:continue
        if busy():
            stalled=True
            continue
        for k in upstream(m)-nodes:link(k)
        active[m]=pool.submit(run,m)
    if active:
        wait(active.values(),timeout=5,return_when=FIRST_COMPLETED)
        for m,fut in list(active.items()):
            if not fut.done():continue
            del active[m]
            try:fut.result()
            except SystemExit:failed.add(m);continue
            done.add(m)
    elif stalled:time.sleep(5)
pool.shutdown()
if failed:msg('failed branches',sorted(failed))
msg('compiled',len(done),'of',len(nodes),'pending',sorted(nodes-done))
if pressure or independent or place or clockOnly or algOnly:sys.exit(int(nodes!=done))
if rank:
    if nodes!=done:sys.exit(2)
    for k in upstream('RowReduction')-nodes:link(k)
    entry=(here/'conditional/RankChecks.lean').read_text()
    if several:
        names=sorted(labels.keys()&nodes)
        fields='\n'.join('#print '+propvar(k)+'\nvariable [test'+str(i)+' : '+propvar(k)+']' for i,k in enumerate(names))
        entry=entry[:entry.index('#print ')]+fields+'\n\n'+entry[entry.index('theorem geometry'):]
        entry=entry.replace('two printed','printed')
    output('RankChecks').write_text(entry)
    run('RankChecks')
    msg('RESULT','conditional rank check',sorted(cuts))
    sys.exit(0)
if nodes==done and (base/'Exact.olean').is_file() and (base/'WindingCheck.olean').is_file():
    for k in upstream('Closed')-nodes:link(k)
    run('Conditional')
    msg('RESULT','verified with hypotheses',sorted(cuts))
else:sys.exit(2)
