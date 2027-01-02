"""Check both local TeX builds and patch application without touching the source.
Run after the documented Tectonic builds. Cached/fully offline mode throughout.
"""
import os,re,subprocess,shutil,tempfile
from pathlib import Path
from export import split,labels
sub=Path(__file__).resolve().parents[1]
root=sub.parent
tmp=root/'.tmp'
os.environ.update(HOME=str(tmp),TMPDIR=str(tmp),XDG_CACHE_HOME=str(tmp/'cache'))
src=root/'files/paper'
full=tmp/'proof-paper'
proof=tmp/'tex'

def run(path,*argv):
    data=subprocess.run(argv,cwd=path,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    if data.returncode:
        print(data.stdout[-1500:])
        raise RuntimeError(argv)
    return data.stdout

def check(path,target):
    def capture():
        text=(path/(target+'.aux')).read_text()
        keys=re.findall(r'^\\newlabel\{([^}]+)\}',text,re.M)
        assert len(keys)==len(set(keys)), 'duplicate label'
        assert labels((sub/'writeup.tex').read_text())<=set(keys)
        return {k:(path/(target+'.'+k)).read_bytes() for k in ['aux','out','bbl','toc'] if (path/(target+'.'+k)).exists()}
    clone=tmp/('qa-'+target)
    shutil.copytree(path,clone,dirs_exist_ok=True)
    path=clone
    assert (path/(target+'.pdf')).is_file()
    before=capture()
    pdf0=run(path,'pdftotext','-layout',target+'.pdf','-')
    for j in range(2):
        run(path,'tectonic','-C','--pass','tex','--keep-logs','--keep-intermediates',target+'.tex')
        log=(path/(target+'.log')).read_text()
        flags=re.findall(r'^.*(?:undefined|Overfull|multiply defined|Label\(s\) may have changed).*$',log,re.M)
        assert not flags,flags
        after=capture()
        changed=sorted(k for k in before if before[k]!=after.get(k))
        print(target,'pass',j+1,'auxiliary file changes',changed)
        assert not changed
        before=after
    # TeX-only writes XDV. Require a fresh PDF for the text comparison.
    (path/(target+'.pdf')).replace(path/(target+'.old.pdf'))
    run(path,'tectonic','-C','-r','0','--keep-logs','--keep-intermediates',target+'.tex')
    assert before==capture()
    pdf1=run(path,'pdftotext','-layout',target+'.pdf','-')
    assert pdf0==pdf1
    assert '??' not in pdf0
    print(target,'pages',pdf0.count('\f'),'stable text, no unresolved TeX references or overfull boxes')

assert (sub/'writeup.tex').read_bytes()==(proof/'writeup.tex').read_bytes()
assert (sub/'writeup.pdf').read_bytes()==(proof/'writeup.pdf').read_bytes()
for name,s in split().items():
    t=name.replace('_first.tex','.tex')
    assert (full/t).read_text().startswith(s)
with tempfile.TemporaryDirectory(dir=tmp,ignore_cleanup_errors=True) as d:
    path=Path(d)
    patch=sub/'replacements/editorial.patch'
    names=re.findall(r'^--- a/(\w+\.tex)$',patch.read_text(),re.M)
    assert len(names)==5
    for name in names:shutil.copy2(src/name,path/name)
    run(path,'patch','--batch','--fuzz=0','-p1','-i',str(patch))
    assert all((path/name).read_bytes()==(full/name).read_bytes() for name in names)
    print('zero-fuzz patch reproduces all five companion files')
for path,target in ((proof,'writeup'),(full,'main')):check(path,target)
