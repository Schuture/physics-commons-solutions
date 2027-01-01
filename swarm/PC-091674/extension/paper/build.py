"""Typeset this submission. Python 3.10+, Tectonic, matplotlib for figures.
Run from the workspace root. The proof converter handles the local dialect
of Markdown used here, and is not a general renderer.
"""
from pathlib import Path
import sys, re, os, shutil, subprocess

SRC=Path(__file__).resolve().parent
OUT=SRC.parent
TMP=OUT.parent/".tmp"
BUILD=TMP/"build"
SECTIONS=[
    ("A","Photon laws and calibration",["THEORY","CAMERA","SORTING","DETECTION","CALIBRATION","REGISTRATION","CASCADE","MOTION","JOINT_NULL","DIAGNOSTIC","ABERRATIONS","LOCAL","THERMAL","BRIGHT","BINNING","ANGULAR"]),
    ("B","Counts up to constant factors",["SHARP_TOOLS","SHARP","SKY","HIGH_MODES","CUTOFF","BAND","REFERENCES","TRAINING","SPLIT","WEIGHTED","POINTS","SECTORS","PARITY","RINGS","ENTANGLED","DISK_PILOTS"]),
    ("C","Correlated illumination errors",["PAIRS","PAIR_OPTICS","TIMING","RANK","GROWTH","TRADEOFF","PROJECTIONS","PASSIVE","OVERLAP"]),
    ("D","Experiments and numerical certificates",["EXPERIMENT","FINITE_CAMERA","PREDICTION","PAIR_TEST","ROBUST_PAIR","QUALIFICATION","DRIFT","RECOVERY","AIRY","SQUARE","ZERNIKE","PULSES","AFFINE","HOLDOFF","SOURCE"]),
    ("E","Literature and scope",["PRIOR_ART"])
]
KEYS={name:key+str(i+1) for key,_,names in SECTIONS for i,name in enumerate(names)}

def esc(t):
    return (re.sub(r'([&%$_#{}])', r'\\\1',t)
            .replace("ń",r"'{n}").replace("ő",r'\H{o}').replace("§",r'\S{}')
            .replace("’",chr(39)).replace("–","--").replace("“",chr(96)*2).replace("”","''")
            .replace("~",r'\textasciitilde{}').replace("^",r'\textasciicircum{}'))

tokens=re.compile(r'\$[^$]*\$|\[([^\]]+)\]\(([^) ]+)\)|\x60[^\x60]+\x60|\*\*[^*]+?\*\*|(?<!\*)\*[^*]+?\*(?!\*)')
def inline(t):
    s=""
    i=0
    for m in tokens.finditer(t):
        item=m[0]
        s+=esc(t[i:m.start()])
        i=m.end()
        if item.startswith('$'):
            s+=item
        elif item.startswith('['):
            label=inline(m[1])
            url=m[2]
            if url.endswith('.md') and url[:-3] in KEYS:
                s+=r'\hyperlink{'+KEYS[url[:-3]]+r'}{'+label+'}'
            elif url.startswith("https://"):
                s+=r'\href{'+url.replace('%',r'\%')+r'}{'+label+'}'
            else:
                s+=r'\texttt{'+label+'}'
        elif item.startswith(chr(96)):
            s+=r'\texttt{'+esc(item[1:-1])+'}'
        elif item.startswith('**'):
            s+=r'\textbf{'+inline(item[2:-2])+'}'
        else:
            s+=r'\emph{'+inline(item[1:-1])+'}'
    return s+esc(t[i:])

def table(lines,source):
    rows=[t[1:-1].strip().split(" | ") for k,t in enumerate(lines) if k!=1]
    n=len(rows[0])
    assert all(len(row)==n for row in rows),source
    if source=='PRIOR_ART':
        return '\n\n'.join(r'\labelfont{'+inline(row[0])+'} '+inline(row[1]) for row in rows[1:])
    layout="Y"*n
    if n==4:
        layout=r">{\raggedright\arraybackslash}p{.32\linewidth}YYY" if source=="PREDICTION" else r"lYY>{\raggedright\arraybackslash}p{.31\linewidth}"
    if source=="SQUARE":layout="YllrY"
    if source=="ZERNIKE" and n==4:layout="lYll"
    ans=[r'\par\begingroup\small\setlength{\tabcolsep}{4pt}\begin{tabularx}{\linewidth}{@{}'+layout+r'@{}}\toprule']
    for k,row in enumerate(rows):
        vals=[inline(x.strip()) for x in row]
        if k==0:
            vals=[r"\labelfont{"+v+"}" for v in vals]
        ans.append(' & '.join(vals)+r'\\'+(r'\midrule' if not k else ''))
    ans.append(r'\bottomrule\end{tabularx}\endgroup\par')
    return '\n'.join(ans)

def article(name,group):
    lines=(OUT/(name+'.md')).read_text().splitlines()
    key=KEYS[name]
    title=inline(lines[0][2:])
    out=[r'\clearpage\hypertarget{'+key+'}{}',r'\eyebrow{'+key+r' \quad '+esc(group)+'}',
         r'\section{'+title+r'}',r'\markboth{'+key+r'\quad '+esc(name+'.md')+'}{}']
    i=1
    while i<len(lines):
        t=lines[i].strip()
        i+=1
        if not t: continue
        if t.startswith('$$'):
            buf=[]
            while lines[i].strip()!='$$':
                buf.append(lines[i].strip())
                i+=1
            i+=1
            eq='\n'.join(buf).replace('{split}','{aligned}')
            tags=re.findall(r'\\tag\{([^}]+)\}',eq)
            eq=re.sub(r'\\tag\{([^}]+)\}','',eq)
            label=tags[0] if tags else ''
            out.append(r'\dsp{'+label+'}{'+eq+'}')
        elif t.startswith('|'):
            start=i-1
            while i<len(lines) and lines[i].startswith('|'):i+=1
            out.append(table(lines[start:i],name))
        elif t.startswith('#'):
            parts=t.split(' ',1)
            out.append('\\'+'sub'*(len(parts[0])-1)+'section{'+inline(parts[1])+'}')
        elif t.startswith(chr(96)*3):
            while lines[i]!=chr(96)*3:
                out.append(r'\par{\footnotesize\ttfamily '+esc(lines[i])+'}')
                i+=1
            i+=1
        elif re.match(r'^(?:\d+\.|[-*]) ',t):
            tag,txt=t.split(' ',1)
            tag=r'$\bullet$' if tag in ('-','*') else tag
            out.append(r'\par\hangindent=1.6em\hangafter=1\noindent\makebox[1.6em][l]{\labelfont{'+tag+'}}'+inline(txt))
        else:
            assert t.count('$')%2==0,(name,i,t)
            out.append(r'\par '+inline(t))
    return '\n'.join(out)

def proofs():
    entries=[r'\input{shared.tex}',r'\hypersetup{pdftitle={Photon costs in sub-Rayleigh imaging. Proofs and experimental protocols}}',
             r'\begin{document}\thispagestyle{empty}\begingroup\setlength{\parskip}{0pt}',
             r'\eyebrow{TECHNICAL SUPPLEMENT \quad\textbullet\quad 28 DECEMBER 2026}',
             r'{\sffamily\bfseries\color{navy}\fontsize{24}{27}\selectfont Proofs and experimental protocols\par}',
             r'\medskip The entries below link to the full arguments. The source of each chapter is the corresponding Markdown file. Equation labels are local to a chapter. The proofs include no experimental observations. The bench proposals are independent.\par\smallskip\linespread{0.824}\small']
    docs=[]
    for key,group,names in SECTIONS:
        entries.append(r'\par\smallskip\labelfont{'+key+r'\quad '+esc(group.upper())+'}')
        for name in names:
            headline=inline((OUT/(name+'.md')).read_text().splitlines()[0][2:])
            entries.append(r'\par\hyperlink{'+KEYS[name]+'}{'+r'\makebox[2.2em][l]{\sffamily '+KEYS[name]+'}'+headline+r'\hfill\textsf{\pageref*{ch'+KEYS[name]+'}}}')
            docs.append(article(name,group).replace(r'\markboth{',r'\label{ch'+KEYS[name]+r'}\markboth{',1))
    entries.append(r'\endgroup\clearpage')
    entries.append((SRC/'guide.tex').read_text())
    return '\n'.join(entries+docs+[r'\end{document}'])

def build(which):
    BUILD.mkdir(parents=True,exist_ok=True)
    env=dict(os.environ,HOME=str(TMP/'home'),XDG_CACHE_HOME=str(TMP/'cache'),
             XDG_CONFIG_HOME=str(TMP/'config'),TMPDIR=str(TMP),
             MPLCONFIGDIR=str(TMP/'matplotlib'),OPENBLAS_NUM_THREADS='1',
             OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1',
             SOURCE_DATE_EPOCH="1798437600")
    for path in ('home','cache','config','matplotlib'):
        (TMP/path).mkdir(exist_ok=True)
    shutil.copyfile(SRC/'shared.tex',BUILD/'shared.tex')
    if which=='proofs':
        (BUILD/'proofs.tex').write_text(proofs())
    elif which=='paper':
        shutil.copyfile(SRC/'main.tex',BUILD/'paper.tex')
        subprocess.run([sys.executable,str(SRC/'figures.py')],env=env,cwd=BUILD,check=True)
    elif which=='card':
        shutil.copyfile(SRC/'card.tex',BUILD/'card.tex')
    else:
        raise ValueError(which)
    log=BUILD/(which+'.outlog')
    with log.open('w') as f:
        result=subprocess.run(['tectonic','--keep-logs',which+'.tex'],env=env,cwd=BUILD,
                                  text=True,stdout=f,stderr=subprocess.STDOUT)
    print(log.read_text()[-1400:])
    result.check_returncode()
    shutil.copyfile(BUILD/(which+'.pdf'),OUT/(which+'.pdf'))

if __name__=='__main__':
    for p in (sys.argv[1:] or ['proofs','paper','card']):
        build(p)
