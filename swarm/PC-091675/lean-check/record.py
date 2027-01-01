"""Summarize the execution record against the pinned import graph.
Run in qs with python3 -B /absolute/path/to/submission/record.py.
This is a consistency and coverage check, not a Lean proof checker.
"""
import re,collections,sys
from graph import *
log=here/'logs'
def lines(fname):
    return (log/fname).read_text(errors='replace').splitlines()
event=re.compile(r'^(\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d) (RUN|OK|FAIL) (\S+) (.*)')
stock=set()
outstanding={}
attempts=collections.Counter()
failed={}
peak=[]
graph=scope([main,wit,'Endpoint'])
def display(m,names,limit=0):
    left=upstream(m)-names
    blocked=sorted(k for k in left if deps[k]<=names)
    print('target',m,'checked',len(upstream(m))-len(left),'of',len(upstream(m)),'remaining',len(left),
          'unmet with all direct local imports checked',len(blocked))
    if limit and blocked:print('  next',', '.join(blocked[:limit]))
for row in lines('build.log'):
    a=event.match(row)
    if not a:continue
    t,tag,m,info=a.groups()
    assert m in graph,m
    if tag=='RUN':
        assert deps[m]<=stock,(m,deps[m]-stock)
        path=source[m]
        expected=str(path) if not path.is_absolute() else '/submission/'+str(path.relative_to(here))
        assert info.startswith('lean -j1 ') and info.endswith(expected), (m,expected,info)
        if m.startswith('QS.'):assert '-DautoImplicit=false -DrelaxedAutoImplicit=false' in info
        attempts[m]+=1
        outstanding[m]=t
    else:
        assert m in outstanding
        del outstanding[m]
        if tag=='OK':stock.add(m)
        else:failed[m]=info
        if 'peakAnonMiB' in info:peak.append((int(info.split('peakAnonMiB ')[-1]),m))
print('Stock root targets and prerequisites. Order and local import dependencies checked for each RUN.')
print('unique launched',len(attempts),'OK',len(stock),'failed',len(failed),'no result line',len(outstanding),'unlaunched',len(graph-set(attempts)),'total',len(graph))
print('literal decide +kernel sites in successful QS modules',sum(dec[m] for m in stock if m.startswith('QS.')))
for m in (main,wit,'Endpoint','Means','QS.Proofs.RankOneCircle','QS.Proofs.DefiniteCircle','QS.Proofs.TransverseKernelRigidity','QS.Proofs.PressureP5Rigidity'):
    display(m,stock)
guards=set(re.findall(r' GUARD totalAnonMiB \d+ kill (\S+)','\n'.join(lines('build.log'))))
resource='\n'.join(lines('resources.log'))
priority={m.replace('/','.') for m in re.findall(r" GUARD priority [^']+'(QS/[^']+)\.lean'",resource)}
proactive=set(re.findall(r' stop our worker \d+ (QS\.\S+)',resource))
print('stock guards per log',len(guards),'resource watcher',len(priority),'individual',len(proactive))
print('no matching guard in logs',sorted(failed.keys()-(guards|priority|proactive)))
for m,info in sorted(failed.items()):print('stock failure',m,info)
for m,t in sorted(outstanding.items()):print('no result in this record',m,'since',t)
print('largest sampled anon MiB per stock worker',sorted(peak,reverse=True)[:8])
cut={m for m in graph-stock if upstream(m)&failed.keys()}
print('absent with at least one failed ancestor or failed themselves',len(cut),'other absent',len(graph-stock-cut))
print('checked separately in the smaller stock jobs')
extras=set()
for file in ['subset.log','replication.log','replication-complete.log']:
    for row in lines(file):
        a=event.match(row)
        if a and a[2]=='OK':
            m=a[3]
            assert deps[m]<=stock|extras,(m,deps[m]-stock-extras)
            extras.add(m)
print(len(extras),'including duplicates of primary results',len(extras&stock))
display(main,stock|extras)
display('Paper',stock|extras)
if (log/'other.log').exists():
    picked=set()
    restFailed=set()
    for row in lines('other.log'):
        a=event.match(row)
        if a and a[2]=='RUN':
            assert deps[a[3]]<=stock|picked,a[3]
            assert a[4].startswith('lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false')
        if a and a[2]=='OK':
            assert not a[3] in graph,a[3]
            picked.add(a[3])
        if a and a[2]=='FAIL':restFailed.add(a[3])
    allqs={m for m in source if m.startswith('QS.')}
    separately=int('OK QS' in lines('other.log'))
    print('outside original roots, stock',len(picked),'other submodules,',separately,'documentation root')
    print('other failures',sorted(restFailed))
    print('whole QS source count, stock primary plus other targets',len(allqs & (stock|picked))+separately,'of',len(allqs)+1)
print('Supplementary run. This section includes memo-limited Lean and the two split computations.')
originalMain=upstream(main)
from memo.graph_setup import split
alt=split()
verified=set(stock)
success=set()
for f in ['retry.log','priority.log','priority-alg.log','additional.log']:
    if not (log/f).is_file():continue
    for row in lines(f):
        a=event.match(row)
        if a and a[2]=='OK':success.add(a[3])
for m,f in [('QS.Proofs.AlgStarDirect','algstar-bounded'),('QS.Data.QuarticRigidityBoundQ4','quartic-bounded'),('QS.Proofs.ClockProfileSteps','clocksteps-bounded'),('FastIdentity','FastIdentity'),('LinearIdentity','LinearIdentity')]:
    if (log/(f+'-interrupted.log')).is_file():print('resource guard interrupted',m)
    if not (log/(f+'.log')).is_file():continue
    data=lines(f+'.log')
    if any('terminated by signal' in l for l in data):print('interrupted',m)
    if any(l.strip()=='Exit status: 0' for l in data) and not any('terminated by signal' in l for l in data):success.add(m)
for m in sorted(success):
    assert m in alt and deps[m]<=stock,(m,deps[m]-stock)
    verified.add(m)
    print('alternative compiler success',m)
serial='QS.Data.TransverseInvRawNormal'
if (log/'serial.log').is_file() and 'OK '+serial in lines('serial.log'):
    assert deps[serial]<=stock
    verified.add(serial)
    success.add(serial)
    print('serial, stock toolchain success',serial)
serials={serial}
curve='QS.Lib.ClockCurveBranchTest'
for f in ['curve-release.log','curve-budget.log']:
    if not (log/f).exists():continue
    for row in lines(f):
        a=event.match(row)
        if not a or a[2]!='OK':continue
        assert a[3]==curve and deps[curve]<=stock
        success.add(curve)
        verified.add(curve)
        if 'low6' not in (log/f).read_text():
            serials.add(curve)
            print('serial, stock toolchain success',curve)
        else:print('alternative toolchain success, raised budget',curve)
for m in sorted(alt-success):print('no additional success shown here',m)
count=0
replays={r.split()[1] for p in log.glob('recheck*.log') for r in lines(p.name) if r.startswith('REPLAYED QS.')}
usedLow=set()
stockOrReplayed=set(stock)|extras
for m in topo:
    if m in success and (m in replays or m in serials) and deps[m]<=stockOrReplayed:stockOrReplayed.add(m)
merged=lines('merge.log')
for f in ['selected.log','clock-inputs.log','divergent.log','clock-final-inputs.log','supplement.log']:
    if (log/f).is_file():merged+=lines(f)
merged.sort(key=lambda row:row.split(' ',1)[0])
for row in merged:
    a=event.match(row)
    if a and a[2]=='RUN' and 'low6' in a[4]:usedLow.add(a[3])
    if not a or a[2]!='OK':continue
    m=a[3]
    assert deps[m]<=verified,(m,deps[m]-verified)
    verified.add(m);count+=1
    if (m not in usedLow or m in replays) and deps[m]<=stockOrReplayed:stockOrReplayed.add(m)
print('downstream and application successes in merge and selection logs',count)
print('successful main interventions with limited-cache compiler upstream, original source',len(originalMain & (success-serials)))
for m in (main,'Closed','QS.Proofs.RankOneCircle','QS.Proofs.DefiniteCircle','QS.Proofs.TransverseKernelRigidity','QS.Proofs.PressureP5Rigidity'):
    display(m,verified,8 if m==main else 0)
print('Successful modules among the original 4318, excluding the two additional split inputs',len(originalMain&verified))
print('Omissions with complete local imports in this mixed compilation:')
for m in sorted(originalMain-verified):
    if deps[m]<=verified:print('  at boundary',m)
print('Stock including serial elaboration and stock replay of variant modules, with ordinary descendants')
print('standalone stock replays',sorted(replays))
print('successful original main modules',len(originalMain&stockOrReplayed),'out of',len(originalMain))
print('Named collected axiom reports')
for name in ('checklist-side.log','rankfour.log','conics.log','alg.log','slow-split.log','place-tests.log','clockfew.log','clocklast.log','placefront.log','checklist-best.log','checklist-progress.log','checklist-last.log','last-join.log','other.log','best-join.log','checklist-clock.log','checklist-final.log','clock-all.log','clock-more.log','place-small.log','horizon-join.log','narrow-join.log','final-join.log','clock-join.log','place-proof.log','conic-total.log','assembly.log','Slope.log','Moving.log','pressure-part.log','rank-replayed.log','ranktwo.log','independent.log','place.log','joined.log','combined.log','wide.log','calculations.log','Axioms.log','test-body.log','memo-axioms.log','frontier.log','resolved-stock.log','resolved-memo.log','parts-stock.log','parts-memo.log','RowReduction.log','Closed.log','merge.log','build.log','replication-complete.log'):
    p=log/name
    if not p.exists():continue
    found=re.findall(r"^'([^']+)' depends on axioms: \[([^\]]*)\]",p.read_text(),re.M)
    missing=[]
    for decl,axs in found:
        if {x.strip() for x in axs.split(',')}-{'propext','Classical.choice','Quot.sound'}:
            missing.append((decl,axs))
    print('dependencies reported',name,len(found),'outside whitelist',missing)
