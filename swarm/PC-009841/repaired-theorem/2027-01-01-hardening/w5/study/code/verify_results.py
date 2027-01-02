"""Data-integrity and numerical sanity checks, separate from the proofs."""
from pathlib import Path
import json,math,re,subprocess,sys
from run import design

here=Path(__file__).resolve().parent
logs={}
n=kept=cohorts=fields=0
for path in sorted(here.glob('*.jsonl')):
    name=path.stem
    if '_' in name:continue  # ignore smoke tests
    runs=[json.loads(l) for l in path.read_text().splitlines()]
    planned=list(design(name))
    assert len(runs)==len(planned)
    for i,(row,(a,p)) in enumerate(zip(runs,planned)):
        assert row['i']==i and row['n']==a and tuple(row['cfg'])==tuple(p),(name,i)
        assert row['seed']==31122026 and 1<=row['jobs']<=8 and row['seconds']>0
        assert sum(row['reasons'].values())==a and 'ok' in row['reasons']
        n+=a
        kept+=row['reasons']['ok']
        cohorts+=1
        for field,x in row['stats'].items():
            assert all(math.isfinite(v) for v in x.values())
            assert 0<x['n']<=a and x['sd']>=0 and x['se']>=0
            assert x['min']<=x['median']<=x['p90']<=x['p99']<=x['max']
            tol=1.e-13*max(1.,abs(x['min']),abs(x['max']))
            assert x['min']-tol<=x['mean']<=x['max']+tol
            assert math.isclose(x['se']*math.sqrt(x['n']),x['sd'],rel_tol=1.e-12,abs_tol=1.e-15)
            fields+=1
    logs[name]=runs
assert len(logs)==18 and (cohorts,n,kept)==(245,271648,271449)
print('groups, designs, outer attempts, completions, summary fields',len(logs),cohorts,n,kept,fields)
for i in (0,1):
    s=logs['bridge'][i]
    t=logs['sector'][s['cfg'][3]]
    assert s['cfg'][:3]==t['cfg'] and s['n']==t['n']
    for a,b in [('mass','w'),('ref','weighted'),('direct','direct'),('square','second')]:
        assert s['stats'][a]==t['stats'][b]
print('both sector replays matched')
for s in logs['bridge']:
    x=s['stats']
    for c in (10,100,1000,10000,100000):
        below=x[f'below_{c}']['mean']
        assert abs(below+x[f'tail_{c}']['mean']-x[f'norm_{c}']['mean'])<1e-12
        assert abs(below+x[f'tailw_{c}']['mean']-x['mass']['mean'])<1e-12
for s in logs['gradients']:
    x=s['stats']
    for a,b in [('graph','cap'),('Bcost','cap'),('speed','bound'),('score','scorebound')]:
        assert x[a]['max']<x[b]['min']
    assert x['Bcost']['max']<=x['graph']['max']
for name,tests in {
    'fourier':[(f'char_ratio{i}',1) for i in (1,2,4)],
    'prefix':[('ortho',1e-12)],'linear':[('err',1e-12)],
    'haar':[('inv_err',1e-9),('block_diff',1e-12)],
    'conditional':[('root_error',1e-12),('gram_error',1e-12)],
    'large':[('root_error',1e-12),('gram_error',1e-12)],
    'sharp':[('solve_err',1e-8)],'sector':[('trace_err',1e-9)],
    'photon':[('trace_err',1e-9)],'high':[('rev',1e-9)]
    }.items():
    for key,tol in tests:
        peak=max(max(abs(s['stats'][key][q]) for q in ('max','min')) for s in logs[name] if key in s['stats'])
        assert peak<=tol
        print(name,key,'max absolute %.6g'%peak)
for name in ('truth','high','regression','deep','fourier','linear','prefix','photon'):
    for s in logs[name]:
        ok=s['reasons']['ok']
        if name=='truth' or name=='high':
            assert s['stats']['logratio']['n']==ok
        if name=='linear':
            x=s['stats']
            assert abs(sum(x[a]['mean'] for a in ('dark','click','unread'))-1)<1e-12
            assert abs(sum(x[a+'_target']['mean'] for a in ('dark','click','unread'))-1)<1e-12
for name in ('high','truth','fourier'):
    for s in logs[name]:
        assert s['stats']['rev']['max']<5e-6
subprocess.run([sys.executable,'-B',str(here/'tables.py'),'--check'],check=True)
print('tables match the logs')
fresh=json.loads((here/'high_extra.jsonl').read_text())
assert fresh['cfg']==logs['high'][1]['cfg'] and fresh['seed']==916021
assert fresh['n']==1200 and fresh['reasons']=={'cap':19,'ok':1181}
assert fresh['stats']['rev']['max'] < 1e-9
retained=float((here/'directmask.txt').read_text().splitlines()[0].split()[3])
assert abs(retained - (1.-float((here/'tail.txt').read_text().splitlines()[4].split()[0].split('=')[1])))<1e-10
for r in (logs['high'][1],fresh):
    x=r['stats']['maskinfo']
    print('400 mode retained MI seed',r['seed'],'estimate %.9g SE %.5g'%(retained*x['mean'],retained*x['se']))
assert (here/'pairaudit.txt').read_text().count('m k n f N')==8
assert 'through_24' in (here/'directmask.txt').read_text().splitlines()[-1]
assert 'cohort fresh N 6400' in (here/'prefixcap.txt').read_text()
assert 'n > 20' in (here/'zero_strata.txt').read_text()
for doc in list(here.parent.glob('*.md'))+[here/'README.md']:
    for target in re.findall(r'\]\(([^)\n]+)\)',doc.read_text()):
        if target.startswith(('http:','https:','#')) or ' ' in target or '\\' in target:continue
        assert (doc.parent/target).exists(),(doc,target)
print('local document links checked')
