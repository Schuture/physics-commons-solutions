"""Isolate the APS style control message with two disjoint single-citation tests."""
from pathlib import Path
from tempfile import TemporaryDirectory
import re, subprocess, shutil

folder=Path(__file__).resolve().parent
base=folder.parent/'paper'
tmp=Path.cwd()/'.tmp'
tmp.mkdir(exist_ok=True)
paper=(base/'main.tex').read_text()
setup=paper.split(r'\begin{document}')[0]
finish=paper[paper.index(r'\makeatletter',paper.index(r'\input{appendix}')):]
def control_log(blg):
    lines=blg.splitlines()
    return [l for l in lines if l.startswith(('control{','Warning--','The style file:'))]
paper_log=(folder/'bibliography.blg').read_text()
reference=control_log(paper_log)
if sum(line.startswith('Warning--') for line in reference)!=1:
    raise ValueError('Unexpected bibliography control log')
for key in ('Aaronson2013','Meckes2019'):
    with TemporaryDirectory(dir=tmp) as name:
        d=Path(name)
        for f in ('refs.bib','macros.tex'):
            shutil.copyfile(base/f,d/f)
        tex=setup+r'''\begin{document}
\title{Style control}
\author{A. Author}
\maketitle
A single citation~\cite{'''+key+'''}.
'''+finish
        (d/'main.tex').write_text(tex)
        res=subprocess.run(['tectonic','--only-cached','--keep-logs','--keep-intermediates','main.tex'],
                           cwd=d,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        if res.returncode!=0:
            raise RuntimeError(res.stdout)
        actual=control_log((d/'main.blg').read_text())
        if actual!=reference:
            raise ValueError(key,actual)
        cited=re.findall(r'^\\bibcite\{([^}]+)\}',(d/'main.aux').read_text(),re.M)
        if cited!=[key] or re.search(r'undefined|multiply defined',(d/'main.log').read_text(),re.I):
            raise ValueError(key,cited)
        print(key,'alone resolved. APS style, control fields and message match the full manuscript.')
print(*[x for x in reference if x.startswith('Warning--')])
