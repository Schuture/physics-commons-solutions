"""Static inventory of all tracked QS sources, and of supplied/reconstructed applications.
Run from the pinned QS checkout. This scan is supplementary to Lean's axiom reports.
"""
import re, collections, hashlib, subprocess as sp, unicodedata
from pathlib import Path
base=Path(__file__).resolve().parent
rev='0cf8fd578b51f12e71214f2035cbcd991de359fc'
tree='c249a4ee31818a3a18850ef9f2bf52d330b28fba'
def git(*args): return sp.check_output(['git',*args],text=True).strip()
assert git('rev-parse','HEAD')==rev and git('rev-parse','HEAD^{tree}')==tree
files=[]; kinds=collections.Counter()
for entry in git('ls-tree','-r','HEAD').splitlines():
    mode,kind,digest,name=entry.split(None,3)
    assert (mode,kind)==('100644','blob') and not Path(name).is_symlink()
    data=Path(name).read_bytes()
    assert hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()==digest, name
    kinds[Path(name).suffix or name]+=1
    if name.endswith('.lean'): files.append(Path(name))
assert set(Path('QS').rglob('*.lean')) == set(files)-{Path('QS.lean')}
print('verified Git files',rev,tree,sum(kinds.values()),sorted(kinds.items()))
for n in ('lean-toolchain','lakefile.toml','lake-manifest.json'):
    assert (base/n).read_bytes()==Path(n).read_bytes()
print('manifest and toolchain match copies')
pat=re.compile(r'(?i)\b(?:sorry\w*|admit|axioms?|unsafe|opaque|meta|nonrec|native|bv_decide|ofReduceBool|implementedBy|initialize|partial_fixpoint|register_builtin_option|declare_syntax_cat|macro_rules|simproc|elab_rules|compile_inductive|implemented_by|extern|csimp|run_meta|run_tac|command_elab|builtin_command_elab|deriving_handler|implemented_by|extern|csimp|macro(?:_rules)?|elab(?:_rules)?|builtin_initialize|initialize|syntax|run_tac|run_elab|run_cmd|tactic_extension|set_option|#eval|#reduce|#exit|#guard_msgs|import|register_option|precheck|allowUnsafe|trustLevel|nocheck|unseal|seal|throwAbortCommand)\b|native_?decide|@[ \t]*\[\s*(?:extern|implemented_by|csimp)|ofReduce|reduceBool|reduceNat|Lean\.(?:Kernel|Environment|Expr)|mkSorry|addDecl|addAndCompile|addAxiom|of_decide_eq_true\s+\(by\s+exact\?|\#(?:eval|reduce|exit|guard_msgs)\b')
def scan(title,paths):
    print('\n'+title,len(paths),'Lean files')
    attrs=collections.Counter(); opts=collections.Counter(); imports=collections.Counter()
    pragmas=collections.Counter(); vals=collections.defaultdict(set)
    hits=[]; k=0; bytecount=0; control=collections.Counter()
    for path in sorted(paths):
        data=path.read_bytes()
        bytecount+=len(data)
        text=data.decode()
        k+=text.count('decide +kernel')
        for c in set(text):
            if unicodedata.category(c) in ('Cc','Cf') and c not in '\n\r\t':
                control[repr(c)]+=1
        for attr in re.findall(r'@\[([^\]]*)\]',text): attrs[attr]+=1
        for opt,val in re.findall(r'\bset_option\s+(\S+)\s+(\S+)',text):
            opts[opt]+=1; vals[opt].add(val)
        for p in re.findall(r'^\s*(#\w+)',text,re.M): pragmas[p]+=1
        for m in re.findall(r'^(?:public )?(?:meta )?import (\S+)',text,re.M): imports[m.split('.')[0]]+=1
        for a in pat.finditer(text):
            if a.group() in ('import','set_option','axioms'): continue
            line=text.count('\n',0,a.start())+1
            hits.append((str(path).replace(str(base)+'/',''),line,a.group(),text.splitlines()[line-1][:160]))
    print('bytes',bytecount,'decide +kernel literal matches',k)
    print('imports by prefix',sorted(imports.items()))
    print('attributes',sorted(attrs.items()),'commands',sorted(pragmas.items()))
    print('format/control characters besides tab and line breaks',sorted(control.items()))
    for opt,n in sorted(opts.items()):
        limits=sorted(vals[opt])
        if all(x.isdigit() for x in limits):
            v=list(map(int,limits)); print('option',opt,n,'min',min(v),'max',max(v))
        else: print('option',opt,n,limits)
    print('flags (raw text including comment matches)',len(hits))
    for h in hits: print(*h)
scan('QS',files)
replay=list((base/'replay').glob('*.lean'))
scan('replay',replay)
for p in sorted(replay):
    print('sha256',hashlib.sha256(p.read_bytes()).hexdigest(),p.name)
scan('application',list(base.glob('*.lean'))+list((base/'split').rglob('*.lean')))
scan('memo checks',list((base/'memo').glob('*.lean')))
scan('diagnostics and conditional implications',list((base/'diagnostic').glob('*.lean')))
scan('additional conditional applications',list((base/'conditional').glob('*.lean')))
scan('collected application sources',list((base/'verified').rglob('*.lean')))
print('replay sources on disk',len(replay))
if (base.parent/'files/material/replay').is_dir():
    ref=base.parent/'files/material/replay'
    assert sorted(p.name for p in replay)==sorted(p.name for p in ref.glob('*.lean'))
    for p in replay:assert (ref/p.name).read_bytes()==p.read_bytes(),p
    print('all replay .lean inputs match supplied files byte for byte')
print('End of inventory')
