"""From QS, under lake env. Compile and print one closed Boolean and
the implication from that Boolean to the geometric theorem and application.
Inputs are from combined.py Clock or Final, in their own output directory.
"""
from pathlib import Path
import os,sys,subprocess as sp,re,shlex,datetime
out=Path(sys.argv[1]).resolve()
last='FiniteConclusion' if (out/'FiniteConclusion.olean').is_file() else 'ClockJoin'
assert (out/(last+'.olean')).is_file()
final=last=='FiniteConclusion'
raw=(out/(last+'.lean')).read_text()
instances=re.findall(r'^variable \[(QS\..+)\]$',raw,re.M)
assert len(instances)==len(set(instances))
proofPaths=[]
provided={}
specific=set(os.environ.get('INDIVIDUAL','').split())
imports=[]
if specific:
    assert final
    for mod in sorted(specific):
        assert re.fullmatch(r'(?:SlowCheck|PullClaim|HalfClaim|LineClaim)_\w+',mod),mod
        flag='SLOW_DIR' if mod.startswith('SlowCheck') else 'PLACE_DIR'
        where=Path(os.environ[flag]).resolve()
        assert (where/(mod+'.ok')).exists() and (where/(mod+'.olean')).is_file()
        if str(where) not in proofPaths:proofPaths.append(str(where))
        imports.append('import '+mod)
    if 'PLACE_DIR' in os.environ:
        # Reuse a proof only for the same exact conditional source tree.
        for m in ('J','Line','Half'):
            obj=out/'QS'/'Proofs'/('PlaceMixture'+m+'Check.olean')
            if not any(c.startswith(('Pull' if m=='J' else m)+'Claim_') for c in specific):continue
            orig=Path(os.environ['PLACE_DIR'])/'variant'
            assert Path(orig.read_text().strip()).resolve()/'build' == obj.resolve().parents[2]
pieces=os.getenv('SLOW_FIELDS')
if pieces:
    parts=Path(pieces).resolve()
    assert (parts/'SlowFields.ok').is_file()
    slow='QS.ClockCurve.Curve.ZeroPlace.Code.Slow'
    instances.remove(slow+'.SlowTest')
# Each list contains the actual Bool expressions. No oracle or decide tactic
# is needed, and each supplied expression is checked against its required type.
plain={
    'HorizonTest':['verify'],
    'DivergentTest':['third.test','second.test','seven.test'],
    'PoleTest':['fracTests','checkAll']
}
places={
    'PullTest':'PlaceMixtureJCheck','HalfTest':'PlaceMixtureHalfCheck',
    'LineTest':'PlaceMixtureLineCheck','DropTest':'PlaceSpinLiftDropVerify'
}
def angles(xs):return '⟨'+', '.join(xs)+'⟩'
def conj(bs):
    assert bs
    if len(bs)==1:return '('+bs[0]+')'
    return '('+bs[0]+') && (\n    '+conj(bs[1:])+')'
def split(n):
    st=[]
    for j in range(n-1):
        st.append('  obtain ⟨v%d, h⟩ := Bool.and_eq_true_iff.mp h'%j)
    return st,['v%d'%j for j in range(n-1)]+['h']
source=['import '+last,'''
/-! This file is generated from the printed parameters of the conditional
application. Its one arithmetic antecedent is an explicit Boolean equality.
It contains no proof by native evaluation. -/
noncomputable section
set_option maxRecDepth 16384
set_option maxHeartbeats 1500000
''']
checks=[]
source[1:1]=imports
used=set()
passed=[]
if pieces:source.insert(1,'import SlowFields')
for name in instances:
    ns,k=name.rsplit('.',1)
    op=[]
    mk=angles
    bypass={}
    if k in plain:
        bs=plain[k]
        if k=='DivergentTest':mk=lambda p:angles([angles(p)])
    elif k=='SlowTest':
        rawslow=Path('QS/Lib/ClockZeroPlaceSlowCode.lean').read_text()
        bs=re.findall(r'^  \w+ : (.+) = true$',rawslow.split('structure Checks : Prop where')[1],re.M)
        assert len(bs)==13
        keys=re.findall(r'^  (\w+) : (?:.+) = true$',rawslow.split('structure Checks : Prop where')[1],re.M)
        for i,key in enumerate(keys):
            if 'SlowCheck_'+key in specific:
                bypass[i]='split_'+key
                used.add('SlowCheck_'+key)
        op=['open PressurePlace PressurePlace.Face Cert RowLift ActiveClock Formula']
        mk=lambda p:angles([angles(p)])
    elif k=='SylvesterTest':
        op=['open Kind']
        bs=[]
        for t in ['fast','linear']:
            c=t+'Data'
            bs.extend(t+'.minorTest '+t+'.cachedRow .'+a+' '+c+'.'+a for a in ['f','h','k'])
            bs.extend([t+'.resultTest 25 25 1248 '+c+'.f '+c+'.h '+c+'.P',
                       t+'.resultTest 25 24 1186 '+c+'.f '+c+'.k '+c+'.Q',
                       t+'.lastTest '+c+'.P '+c+'.Q'])
        mk=lambda p:angles([angles(p[:6]),angles(p[6:])])
    elif k in places:
        path=Path('QS/Proofs')/(places[k]+'.lean')
        upstream=path.read_text()
        assert 'namespace '+ns in upstream
        op=re.findall('^open .*$',upstream,re.M)
        bs=[m.strip() for m in re.findall(r'^theorem \w+\s*:\s*(.*?)\s*= true\s*:=',upstream,re.S|re.M)]
        assert len(bs)=={'PullTest':5,'HalfTest':3,'LineTest':2,'DropTest':2}[k]
        for i,key in enumerate(re.findall(r'^theorem (\w+)\s*:',upstream,re.M)):
            mod=k.removesuffix('Test')+'Claim_'+key
            if mod in specific:
                bypass[i]=mod
                used.add(mod)
    else:raise ValueError(k)
    full=len(bs)
    bs=[b for i,b in enumerate(bs) if i not in bypass]
    def fields(v):
        it=iter(v)
        return [bypass[i] if i in bypass else next(it) for i in range(full)]
    if not bs:
        source+=['namespace '+ns,*op,'theorem from_parts : '+k+' := '+mk(fields([])),
                 '#print from_parts','#print axioms from_parts','end '+ns,'']
        provided[name]=ns+'.from_parts'
        continue
    passed.append(name)
    checks.append(ns+'.remainingBool')
    proof,vars=split(len(bs))
    source+=['namespace '+ns,*op,
        'def remainingBool : Bool :=\n    '+conj(bs),
        'theorem of_remaining (h : remainingBool = true) : '+k+' := by',
        '  unfold remainingBool at h',*proof,'  exact '+mk(fields(vars)),'#print remainingBool',
        '#print axioms of_remaining','end '+ns,'']
assert used==specific,(used,specific)
checks+=['Diagnostic.transverseTests','Diagnostic.profileTests']
proof,vars=split(len(checks))
placesArg='' if final else ' (places : ParticularPlaces)'
placesTerm='' if final else ' places'
source+=['open QS','namespace Verification.Boundary',
         'def remaining : Bool :=\n    '+conj(checks),
         'theorem geometry (h : remaining = true)'+placesArg+' : QS.Rigidity := by',
         '  unfold remaining at h',*proof]
for k,v in zip(passed,vars):
    source.append('  letI : '+k+' := '+k.rsplit('.',1)[0]+'.of_remaining '+v)
for k,v in provided.items():source.append('  letI : '+k+' := '+v)
if pieces:source.append('  letI : '+slow+'.SlowTest := ⟨'+slow+'.split_all⟩')
source+=['  exact '+last+'.geometry '+vars[-2]+' '+vars[-1]+placesTerm,
         'theorem application (ok : remaining = true)'+placesArg,
         raw[raw.index('    {U Γ : Set E3}'):raw.index('  cite (geometry')],
         '  cite (geometry ok'+placesTerm+') h law mass moment charge many omni',
         '#print remaining','#print geometry','#print application',
         '#print axioms geometry','#print axioms application','end Verification.Boundary']
dest=Path(os.getenv('CHECK_OUT',str(out))).resolve()
dest.mkdir(exist_ok=True,parents=True)
p=dest/'Boundary.lean'
p.write_text('\n'.join(source)+'\n')
print(p.read_text(),flush=True)
os.environ['LEAN_PATH']=':'.join([str(out)]+proofPaths+([str(parts)] if pieces else [])+[os.environ['LEAN_PATH']])
os.environ['LEAN_NUM_THREADS']='1'
cmd=['lean','-j1','--root='+str(dest),'-o',str(dest/'Boundary.olean'),str(p)]
print(datetime.datetime.now(),sp.check_output(['lean','--version'],text=True),shlex.join(cmd),flush=True)
proc=sp.run(cmd,stdout=sp.PIPE,stderr=sp.STDOUT,text=True)
print(proc.stdout,flush=True)
if proc.returncode or 'declaration uses `sorry`' in proc.stdout or not (dest/'Boundary.olean').exists():
    sys.exit(1)
print(datetime.datetime.now(),'OK Boundary',last,passed,sorted(specific),flush=True)
