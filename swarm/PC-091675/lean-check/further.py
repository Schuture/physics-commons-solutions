"""Supplementary runs after installing the memory variant. Use via build.sh.
This script reconstructs conditional branches only. No file from a conditional
branch is used for a regular or a memo-limited build of the original theorem.
"""
from graph import *
import os,subprocess as sp,sys,shlex
work=Path(sys.argv[1]).resolve()
mode=sys.argv[2]
assert mode in ('conics','joined','combined','horizon','narrow','clock','final','separate')
def invoke(*args,**kw):
    cmd=list(map(str,args))
    print(shlex.join(cmd),kw,flush=True)
    sp.run(cmd,env={**os.environ,**kw},check=True)
def run(name,*args,**kw):invoke(sys.executable,'-Bu',here/(name+'.py'),*args,**kw)
def cutbase(roots,cut):
    need=scope(roots)
    affected={m for m in need if cut & upstream(m)}
    inputs=set().union(*(deps[m] for m in affected))-affected
    assert scope(inputs)==need-affected
    return inputs
narrow=mode in ('horizon','narrow','clock','final')
if mode=='conics' or narrow:
    inps={'QS.Lib.ClockCurveExclusionCasesP5','QS.Statements.PressureRows'}
    for k in ['CubicFirstConic','CubicPairConic','EarlyPairConic','ParticularConics']:
        inps.update(deps['QS.Proofs.'+k])
    inps-={'QS.Proofs.'+k for k in ['ParticularAlgebraicity','ThirdSpeedExclusion','ParticularPlaces',
                                   'CubicPairConic','ClockCurveExclusionLocalP5']}
    run('compile',work/'build',*sorted(inps))
    run('conics',work/'build',work/'conicrows')
    if mode=='conics':sys.exit(0)
base=work/'mixed'/'build'
if mode=='separate':
    # The places subproblem, under an additional direct test of the integer row.
    roots=cutbase(['QS.Proofs.ParticularPlaces'],{'QS.Proofs.PlaceZeroSignedQuarticCheck'})
    run('compile','--memo',base,*sorted(roots))
    run('certificates',base,work/'place','place',PLACE_ONLY='1',LOW_MODULES='CALCULATIONS')
    sys.exit(0)
run('rank',work,'--memo')
run('compile','--memo',base,'QS.Data.ClockProfileSteps','QS.Lib.ShellCutMatrix','QS.Proofs.AlgStarCompute')
dirs=[work/n for n in ['diagnostic-stars','diagnostic-shell','diagnostic']]
for name,d in zip(['star','shell','clock'],dirs):
    invoke('bash',here/'diagnostic'/('check-'+name+'.sh'),base,d)
invoke('bash',here/'diagnostic'/'join.sh',base,*dirs)
if narrow:
    roots=cutbase(['QS.Proofs.ParticularAlgebraicity'],{'QS.Lib.ShellCutCheck','QS.Proofs.AlgStarDirect'})
    run('compile','--memo',base,'QS.Proofs.ThirdSpeedExclusion',*sorted(inps|roots))
    run('certificates',base,work/'ranktwo','star','shell',ALG_ONLY='1')
if mode=='combined' or narrow:
    horizon=mode=='horizon' or (mode in ('clock','final') and os.getenv('USE_HORIZON')=='1')
    roots=cutbase(['QS.Proofs.IndependentClockExclusion'],{'QS.Lib.ShellCutCheck'} |
                  ({'QS.Lib.HorizonSectionCheck'} if horizon else set()))
    run('compile','--memo',base,'PressurePart',*sorted(roots))
    run('certificates',base,work/('horizon' if horizon else 'independent'),'shell',
        *(['horizon'] if horizon else []),INDEPENDENT_ONLY='1',
        LOW_MODULES='QS.Lib.HorizonSectionCheck QS.Lib.IndependentClockExclusionSeriesCurl')
if mode in ('clock','final'):
    clockdir=work/os.getenv('CLOCK_VARIANT','clockall')
    cuts=os.getenv('CLOCK_CUTS','clock divergent slow divpole syl').split()
    mapping={'clock':'QS.Proofs.ClockProfileIdentity','divergent':'QS.Lib.ClockDivergentCheck',
             'slow':'QS.Lib.ClockZeroPlaceSlowChecks','divpole':'QS.Lib.ClockOrdinaryPoleDivergentCheck',
             'syl':'QS.Data.ClockSylvesterTests'}
    deps['QS.Proofs.ClockProfileIdentity']={'QS.Data.ClockProfileSteps'}
    upstream.cache_clear()
    roots=cutbase(['QS.Proofs.CubicPairConic','QS.Proofs.EarlyPairConic'],{mapping[k] for k in cuts})
    run('compile','--memo',base,*sorted(roots))
    run('certificates',base,clockdir,*cuts,CLOCK_ONLY='1')
if mode=='final':
    roots=cutbase(['QS.Proofs.ParticularPlaces'],{'QS.Proofs.PlaceZeroSignedQuarticCheck'})
    run('compile','--memo',base,*sorted(roots))
    placename=os.getenv('PLACE_VARIANT','place')
    placedir=work/placename
    cuts=os.getenv('PLACE_CUTS','place' if placename=='place' else 'place drop line half pull').split()
    run('certificates',base,placedir,*cuts,PLACE_ONLY='1',LOW_MODULES='CALCULATIONS')
    proofbuild=placedir/'build'
    invoke(work/'bench/bin/low6','-j1','-DautoImplicit=false','-DrelaxedAutoImplicit=false',
           '--root='+str(here/'conditional'),'-o',proofbuild/'PlaceProof.olean',
           here/'conditional/PlaceProof.lean',LEAN_NUM_THREADS='1',
           LEAN_PATH=str(proofbuild)+':'+str(base)+':'+os.environ['LEAN_PATH'])
    os.environ['PROOF_DIR']=placename
run('combined',work,base,mode.capitalize())
if mode in ('clock','final'):
    indiv=os.getenv('INDIVIDUAL','').split()
    if os.getenv('SPLIT_SLOW')=='1' or any(s.startswith('SlowCheck_') for s in indiv):
        subset='' if os.getenv('SPLIT_SLOW')=='1' else ' '.join(s for s in indiv if s.startswith('SlowCheck_'))
        run('slow_split',base,work/'slowsplit',SLOW_ONLY=subset)
        os.environ['SLOW_DIR']=str(work/'slowsplit')
        if os.getenv('SPLIT_SLOW')=='1':os.environ['SLOW_FIELDS']=str(work/'slowsplit')
    if any('Claim_' in s for s in indiv):
        assert mode=='final'
        run('place_checks',placedir,base,work/'placetests',
            PLACE_ONLY_FIELDS=' '.join(s for s in indiv if 'Claim_' in s))
        os.environ['PLACE_DIR']=str(work/'placetests')
    run('checklist',work/('sum'+mode.capitalize()+os.getenv('RUN_TAG','')))
