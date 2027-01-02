"""Extract the replacement TeX sections and check coverage of source labels.
Optional --integrate creates a private local build tree under .tmp.
"""
import argparse,re,shutil
from pathlib import Path

sub=Path(__file__).resolve().parents[1]
root=sub.parent
paper=root/'files/paper'
def labels(s): return set(re.findall(r'\\label\{([^}]+)\}',s))
def split():
    src=(sub/'writeup.tex').read_text()
    snippets=re.findall(r'^% BEGIN (\S+)\n(.*?)^% END \1$',src,flags=re.M|re.S)
    assert len(snippets)==5
    return dict(snippets)

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--integrate',action='store_true')
    a.add_argument('--check',action='store_true')
    args=a.parse_args()
    out=sub/'replacements'
    out.mkdir(exist_ok=True)
    dest=root/'.tmp'/'proof-paper'
    if args.integrate:
        shutil.copytree(paper,dest,ignore=shutil.ignore_patterns('main.pdf'),dirs_exist_ok=True)
    for name,new in split().items():
        fname=name.replace('_first.tex','.tex')
        old=(paper/fname).read_text()
        tail=''
        if fname=='app_weight.tex':
            start=old.index(r'\subsection{The windowed amplitude}')
            old,tail=old[:start],old[start:]
        missing=labels(old)-labels(new)
        print(name,'retains',len(labels(old)), 'additional',sorted(labels(new)-labels(old)))
        assert not missing, missing
        if args.check:
            assert (out/name).read_text()==new
        else:
            (out/name).write_text(new)
        if args.integrate: (dest/fname).write_text(new+'\n'+tail)
