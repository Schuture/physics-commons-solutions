"""Compare the confidential originals and exhibits locally. Pass an optional
directory of Tectonic intermediates to check the final TeX and BibTeX passes."""
from pathlib import Path
from collections import Counter
import re, sys, hashlib, json, zipfile

out=Path(__file__).resolve().parents[1]
root=out.parent
p=out/'paper'
data=root/'files'
old=data/'paper'
num=data/'ws/w7'

def need(ok,*what):
    if not ok:
        raise ValueError(what)
def contents(folder):
    txt='\n'.join(f.read_text() for f in sorted(folder.glob('*.tex')))
    return re.sub(r'(?<!\\)%[^\n]*','',txt)
def labels(s):
    return Counter(re.findall(r'\\label\{([^}]+)\}',s))
def cites(s):
    return {k.strip() for group in re.findall(r'\\cite\w*\*?(?:\[[^\]]*\])*\{([^}]+)\}',s) for k in group.split(',')}
def theorem(d):
    txt=(d/'main.tex').read_bytes()
    start=br'\begin{theorem}[Classical sampling on finite strings]'
    stop=br'\end{theorem}'
    need(txt.count(start)==1,'main statement')
    i=txt.index(start)
    return txt[i:txt.index(stop,i)+len(stop)]
def same(a,b):
    need(a.read_bytes()==b.read_bytes(),'file mismatch',a,b)

def manuscript():
    s=contents(p)+'\n'+contents(p/'tables')
    o=contents(old)
    main=(p/'main.tex').read_text()
    block=theorem(p)
    ref=(root/'check_data/thm_main.txt').read_bytes()
    need(block==theorem(old) and ref in main.encode() and block==ref.rstrip(b'\r\n'),'statement changed')
    print('Main theorem bytes',len(block),'SHA-256',hashlib.sha256(block).hexdigest())
    before=r'\begin{abstract}'
    need(main.split(before)[0]==(old/'main.tex').read_text().split(before)[0],'preamble or authors')
    abstract=main.split(before)[1].split(r'\end{abstract}')[0]
    need(len(abstract.split())<=250,'abstract length')
    print('Preamble and authors unchanged. Abstract whitespace tokens',len(abstract.split()))
    for f in ('macros.tex','refs.bib','refs_VERIFIED.md'):
        same(old/f,p/f)
    wanted=labels(o)
    got=labels(s)
    need(not wanted-got and max(got.values())==1,'lost or repeated labels',wanted-got,got-Counter(set(got)))
    refs=set(re.findall(r'\\(?:eqref|pageref|autoref|ref|Kdep)\{([^}]+)\}',s))
    refs.update(re.findall(r'\\hyperref\[([^]]+)\]',s))
    refs.discard('#1')
    need(refs<=got.keys(),'unresolved cross-references',refs-got.keys())
    allkeys=re.findall(r'@\w+\{([^,]+),',(p/'refs.bib').read_text())
    keys=cites(s)
    need(keys==cites(o) and keys<=set(allkeys),'citation keys',keys^cites(o),keys-set(allkeys))
    print(len(wanted),'original labels retained,',len(got),'unique labels,',len(refs),'distinct targets,',len(keys),'cited keys')
    print('Physics Commons keys',sorted(k for k in keys if k.startswith('physicscommons:')))
    todos=Counter()
    for orig in old.glob('*.tex'):
        new=p/orig.name
        for kind in ('review','authors'):
            prefix='% TODO('+kind+')'
            a,b=([t for t in f.read_text().splitlines() if t.startswith(prefix)] for f in (orig,new))
            need(len(a)==len(b) and (kind=='review' or a==b),'TODOs',orig,kind)
            todos[kind]+=len(a)
    print('TODOs retained by file',dict(todos))
    for f in p.rglob('*.tex'):
        txt=f.read_text()
        need(not re.search(r'\\usepackage(?:\[[^]]*\])?\{[^}]*\barray\b|>\{|---|—|\\textemdash',txt),'table or dash rule',f)
        # Math operators such as \ran are not prose.
        need(not re.search(r'(?<!\\)\b(runs?|running|agents?|patch(?:es)?|ledgers?|tasks?|submissions?|repair(?:ed|s)?|hardening|workstreams?|study w3|review file|(?-i:I[1-9]))\b',txt,re.I),'draft wording',f)
    need(s.count(r'\paragraph*{Scope.')==1,'scope paragraphs')
    need((out/'main.pdf').read_bytes()==(p/'main.pdf').read_bytes(),'PDF copies')
    log=(out/'build.log').read_text()
    need(not re.search('undefined|multiply defined|duplicate|^error:',log,re.M|re.I),'build warnings')
    changes=(out/'CHANGES.md').read_text()
    listed=set(re.findall(chr(96)+r'([a-z0-9]+:[A-Za-z0-9._:-]+)'+chr(96),changes))
    need(listed<=got.keys(),'change record labels',listed-got.keys())
    for src in sorted(p.glob('*.tex')):
        for line in src.read_text().splitlines():
            if line.startswith('% TODO'):
                need(line in changes,'unrecorded author/review comment',src.name,line)
    tags=[l.split('|')[1].strip() for l in changes.split('## Adversarial review resolutions')[0].splitlines() if l.startswith('| w')]
    for idx,n in enumerate((12,32,7,18,22,21,7),start=1):
        cov=set()
        for tag in tags:
            for group in re.findall(r'\bw'+str(idx)+r' ([\d,– ]+)',tag):
                for a,b in re.findall(r'(\d+)(?:–(\d+))?',group):
                    cov.update(range(int(a),int(b or a)+1))
        need(cov==set(range(1,n+1)),'edit mapping',idx,cov)
        rev=json.loads((data/f'reviews/w{idx}/issues.json').read_text())
        if isinstance(rev,dict): rev=rev['issues']
        need(all(f'| w{idx} '+r['id']+' |' in changes for r in rev),'review ids',idx)
    print('119 requested changes mapped. The 27 source comments are reproduced in the change record.')
    for idx,n in enumerate((5,7,5,5,5,6,6),start=1):
        issue_ids=[int(i) for i in re.findall(r'^\| w%d I(\d+) \|'%idx,changes,re.M)]
        need(issue_ids==list(range(1,n+1)),'issue numbering',idx,issue_ids)
    print('Table and style checks passed,',len(listed),'distinct documented labels, 39 review resolutions')
    return got,keys

def exhibits():
    with zipfile.ZipFile(out/'paper-source.zip') as z:
        files=[f for f in p.rglob('*') if f.is_file() and f.name!='main.pdf']
        need(sorted(z.namelist())==sorted(f.relative_to(p).as_posix() for f in files),'source ZIP inventory')
        for f in files:
            need(z.read(f.relative_to(p).as_posix())==f.read_bytes(),'source ZIP mismatch',f)
        print('Source archive verified,',len(files),'files')
    for f in (old/'figs').iterdir():
        if f.is_file(): same(f,p/'figs'/f.name)
    figs=list((num/'figures').glob('*.pdf'))
    for f in figs: same(f,p/'figs'/f.name)
    tables=list((num/'tables').glob('*.tex'))
    for f in tables:
        source=f.read_bytes()
        if f.name=='path.tex':
            need(source.count(b'---')==12,'missing cell count')
            source=source.replace(b'---',b'')
        need(source==(p/'tables'/f.name).read_bytes(),'numerical table',f)
    rows=0
    for f in (num/'data').iterdir():
        if f.is_file():
            same(f,out/'numerical/data'/f.name)
            rows+=1
    need(len(figs)==5 and len(tables)==6,'exhibits')
    print('Original figures, 5 numerical figure PDFs, 6 tables and',rows,'archived data files match. Only 12 missing-value dashes became blank cells.')

def intermediates(d,got,keys):
    aux=(d/'main.aux').read_text()
    actual=Counter(re.findall(r'^\\newlabel\{([^}]+)\}',aux,re.M))
    bkeys=Counter(re.findall(r'^\\bibcite\{([^}]+)\}',aux,re.M))
    need(max(actual.values())==1 and got.keys()<=actual.keys(),'labels in PDF',got-actual)
    need(bkeys==Counter(keys),'resolved citations',set(bkeys)^keys)
    sections='app:closed sec:rates app:poly app:sampling app:info sec:conj app:field app:edge app:pilot app:weights app:transfer app:spin app:rect app:cost app:cert sec:data app:context app:status app:w7'.split()
    first=[]
    for c,lab in zip('ABCDEFGHIJKLMNOPQRS',sections,strict=True):
        hit=re.search(r'\\newlabel\{'+lab+r'\}\{\{'+c+r'\}\{(\d+)\}',aux)
        need(hit,'order',c,lab)
        first.append((c,int(hit.group(1))))
    print('Appendix start pages',', '.join(c+' '+str(n) for c,n in first))
    log=(d/'main.log').read_text()
    need(not re.search(r'Warning|^!|Overfull|Underfull|[Mm]issing character',log,re.M),'final TeX log')
    blg=(d/'main.blg').read_text()
    warnings=re.findall(r'^Warning--.*',blg,re.M)
    need(all(line=='Warning--jnrlst (dependency: not reversed) set 1' for line in warnings),'unexpected BibTeX warning',warnings)
    last=re.search(r'\\newlabel\{LastPage\}\{\{\}\{(\d+)\}',aux)
    print('Final aux and TeX checks passed. Last page',last.group(1))
    print('BibTeX style messages',warnings)

if __name__=='__main__':
    sources=manuscript()
    exhibits()
    if len(sys.argv)>1:
        intermediates(Path(sys.argv[1]),*sources)
