"""Build the four upstream assembly theorems and the five actual applications
with the two open statements bound as ordinary arguments. No generated output
belongs to the original QS namespace of modules. Print the entire source diff.
Run from QS under lake env, with the build used for RowReduction and an empty OUT.
"""
from pathlib import Path
import difflib,sys,os,shlex,subprocess as sp,re
src=Path(__file__).resolve().parent
base,out=[Path(t).resolve() for t in sys.argv[1:3]]
assert out!=base and (base/'Exact.olean').exists()
out.mkdir(parents=True,exist_ok=True)
os.environ['LEAN_PATH']=str(out)+':'+str(base)+':'+os.environ['LEAN_PATH']
os.environ['LEAN_NUM_THREADS']='1'
print(sp.check_output(['lean','--version'],text=True))
def once(text,a,b):
    assert text.count(a)==1, a
    return text.replace(a,b)
def build(name,orig,txt,app=False):
    f=out/(name+'.lean')
    print(''.join(difflib.unified_diff(orig.read_text().splitlines(True),txt.splitlines(True),
          fromfile=str(orig),tofile=f.name)),flush=True)
    f.write_text(txt)
    obj=f.with_suffix('.olean')
    cmd=['lean','-j1','--root='+str(out)]
    if not app:cmd+=['-DautoImplicit=false','-DrelaxedAutoImplicit=false']
    cmd+=['-o',str(obj),str(f)]
    print(shlex.join(cmd),flush=True)
    p=sp.run(cmd,stdout=sp.PIPE,stderr=sp.STDOUT,text=True)
    print(p.stdout,flush=True)
    if p.returncode or 'declaration uses `sorry`' in p.stdout or not obj.exists():sys.exit(1)
    print('Checked',name,flush=True)
def read(name):
    f=Path('QS/Proofs/'+name+'.lean')
    return f,f.read_text()
a='(transverse : QS.TransverseKernelRigidity)'
b='(fifth : QS.PressureP5Rigidity)'
both=a+' '+b
for key,x,arg,ident,ns in [('RankOneCircle','TransverseKernelRigidity',a,'transverse','QS.'),
                           ('DefiniteCircle','PressureP5Rigidity',b,'fifth','')]:
    f,t=read(key)
    t=once(t,'import QS.Proofs.'+x,'public import QS.Statements.'+x)
    t=once(t,ns+key+'.proof :',ns+key+'.withRows '+arg+' :')
    t=once(t,ns+x+'.proof',ident)
    build('With'+key,f,t)
f,t=read('AngularRigidity')
t=once(t,'import QS.Proofs.RankOneCircle','public import WithRankOneCircle')
t=once(t,'import QS.Proofs.DefiniteCircle','public import WithDefiniteCircle')
t=once(t,'QS.AngularRigidity.proof :','QS.AngularRigidity.withRows '+both+' :')
t=once(t,'QS.RankOneCircle.proof','(QS.RankOneCircle.withRows transverse)')
t=once(t,'QS.DefiniteCircle.proof','(QS.DefiniteCircle.withRows fifth)')
build('WithAngularRigidity',f,t)
f,t=read('Rigidity')
t=once(t,'import QS.Proofs.AngularRigidity','public import WithAngularRigidity')
t=once(t,'QS.Rigidity.proof :','QS.Rigidity.withRows '+both+' :')
t=once(t,'QS.AngularRigidity.proof','(QS.AngularRigidity.withRows transverse fifth)')
build('WithRigidity',f,t)
f=src/'Closed.lean'
t=once(f.read_text(),'import QS.Proofs.Rigidity','import WithRigidity')
t=t.replace('namespace Verification','namespace Verification.WithRows').replace('end Verification','end Verification.WithRows')
t=t.replace('#print Verification.','#print Verification.WithRows.').replace('#print axioms Verification.','#print axioms Verification.WithRows.')
t=once(t,'/-- The geometric proof is the pinned theorem, with no geometry premise. -/',
       '/-- Conditional check of the four pinned upstream applications. -/')
t=t.replace('  complete h','  complete transverse fifth h')
t=re.sub(r'^(theorem \w+) ',r'\1 '+both+'\n    ',t,flags=re.M)
assert t.count(both)==5
t=once(t,'apply_rigidity QS.Rigidity.proof','apply_rigidity (QS.Rigidity.withRows transverse fifth)')
t=t.replace('QS.Rigidity.proof','QS.Rigidity.withRows')
t+='\n#print axioms QS.AngularRigidity.withRows\n#print axioms QS.RankOneCircle.withRows\n#print axioms QS.DefiniteCircle.withRows\n'
build('WithApplication',f,t,True)
print('All four assemblies and five applications checked with ordinary row parameters.')
