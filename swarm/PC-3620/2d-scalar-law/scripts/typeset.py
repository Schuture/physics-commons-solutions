"""Create a reading copy of the proof from the Markdown files with Tectonic.
Run from the project root with python3 submission/scripts/typeset.py.
Local TeX cache, logs and source are under .tmp/typeset. This optional
utility is independent of the mathematics and of the integer certificates.
"""
from pathlib import Path
import re
import subprocess
import os
import shutil

sub=Path(__file__).resolve().parent.parent
tmp=sub.parent/'.tmp'
out=tmp/'typeset'
out.mkdir(exist_ok=True,parents=True)
docs=[
('NOTES','Main theorem and spectral conventions','Overview','Read first'),
('guide','How the two bounds fit together','Proof guide','Read first'),
('polygon','A coupled lower bound in the plane','Polygon construction','Lower bound'),
('angle','Angular matrix and additional chords','Angular matrix','Lower bound'),
('chord_certificate','Certificate for the chord inequality','Chord certificate','Lower bound'),
('bounded_product','Removing the logarithm by a bounded product','Bounded product','Lower bound'),
('triples','Three shifts near a circle','Three shifts','Lower bound'),
('annulus','Refinement of the contrast range','Annular counts','Lower bound'),
('range17','Extension of the explicit range','Larger contrast','Lower bound'),
('universal','An unrestricted upper bound up to logarithms','Sector argument','Upper bound'),
('sharp','Upper bound without logarithms','Sharp upper bound','Upper bound'),
('gauge','Changing the angular mesh and correcting the tests','Corrected tests','Upper bound'),
('interaction','Estimating the corrected residual','Interactions','Upper bound'),
('disks','Equal disks and two material values','Two materials','Supplements'),
('multiple','Several prescribed gaps in a single medium','Prescribed gaps','Supplements'),
('density','Counting states on shrinking intervals','State count','Supplements'),
('complexity','Necessary Fourier complexity and cell size','Cell area and mode count','Supplements'),
('sparse','A construction with fewer Fourier modes','Sparse construction','Supplements'),
('warp','An optional shorter period','Shorter period','Supplements'),
('warp_angular','A stability estimate for varying the angular grid','Variable angular grid','Supplements'),
('classes','Separation and Fourier obstructions','Class obstructions','Further results'),
('comb','Nearly optimal periods for separable media','Separable periods','Further results'),
('shell','The obstruction for many nearly antipodal gratings','Antipodal gratings','Further results'),
('checks','Reproduction, dependencies and limits','Reproduction and limitations','Further results')
]
preface=r"""
\documentclass[11pt,a4paper]{article}
\usepackage[left=21mm,right=21mm,top=23mm,bottom=22mm,headheight=23pt,headsep=12pt,footskip=27pt]{geometry}
\usepackage{amsmath,amssymb,mathtools,mathrsfs,xcolor,fancyhdr,booktabs,titlesec,graphicx}
\usepackage{tikz}
\usetikzlibrary{arrows.meta}
\usepackage{hyperref}
\definecolor{ink}{HTML}{15304A}
\definecolor{accent}{HTML}{0B6C6A}
\definecolor{muted}{HTML}{526573}
\definecolor{linecolor}{HTML}{A5B7C0}
\definecolor{marker}{HTML}{AC4819}
\definecolor{soft}{HTML}{EDF4F4}
\hypersetup{pdftitle={Gaps in weak two-dimensional scalar media},pdfsubject={Bounds for complete spectral gaps in the periodic scalar equation},colorlinks=true,linkcolor=accent,urlcolor=accent,pdfborder={0 0 0},bookmarksopen=false,pdfpagemode=UseOutlines}
\pagestyle{fancy}
\fancyhf{}
\renewcommand{\headrulewidth}{.4pt}
\renewcommand{\headrule}{\hbox to\headwidth{\color{linecolor}\leaders\hrule height\headrulewidth\hfill}\vskip-\headrulewidth}
\newcommand{\runtitle}{Contents}
\newcommand{\runfile}{}
\fancyhead[L]{\small\sffamily\color{muted}\hyperlink{guide}{Gaps in weak two-dimensional media}}
\fancyhead[R]{\small\sffamily\color{ink}\runtitle}
\fancyfoot[L]{\small\ttfamily\color{muted}\runfile}
\fancyfoot[R]{\small\sffamily\color{ink}\thepage}
\setlength{\parskip}{5.2pt plus 1pt minus .7pt}
\setlength{\parindent}{0pt}
\setlength{\emergencystretch}{32pt}
\tolerance=800
\setlength{\hfuzz}{0.5pt}
\titleformat{\section}{\Large\sffamily\bfseries\color{ink}}{}{0pt}{}
\titleformat{\subsection}{\large\sffamily\bfseries\color{ink}}{}{0pt}{}
\titleformat{\subsubsection}{\normalsize\bfseries\color{ink}}{}{0pt}{}
\titlespacing*{\section}{0pt}{14pt plus 2pt minus 2pt}{4pt}
\titlespacing*{\subsection}{0pt}{10pt plus 2pt minus 2pt}{3pt}
\titlespacing*{\subsubsection}{0pt}{6pt}{2pt}
\setcounter{secnumdepth}{0}
\setcounter{tocdepth}{3}
\raggedbottom
\clubpenalty=8000
\widowpenalty=8000
\displaywidowpenalty=8000
\newcommand{\itemline}[1]{\par\hangindent=1.45em\hangafter=1\noindent\makebox[1.45em][l]{\color{accent}\sffamily\bfseries#1}\ignorespaces}
\newcommand{\proofunit}[5]{\clearpage
  \renewcommand{\runtitle}{#2}\renewcommand{\runfile}{#3}
  \hypertarget{#1}{}\phantomsection\label{chap:#1}\pdfbookmark[1]{#4}{unit-#1}
  {\sffamily\small\color{accent}\bfseries\MakeUppercase{#5}}\par\vspace{2pt}
  {\sffamily\bfseries\fontsize{20}{24}\selectfont\color{ink}#4\par}\vspace{6pt}}
\newcommand{\unitlink}[3]{\par\noindent\hyperlink{#1}{#2}\hfill
  {\footnotesize\ttfamily\color{muted}#3}\hspace{6pt}\makebox[2em][r]{\sffamily\bfseries\pageref{chap:#1}}\par}
\newcommand{\unitgroup}[1]{\vspace{7pt}\par{\color{ink}\sffamily\bfseries\MakeUppercase{#1}}\par}
\begin{document}
\setlength{\abovedisplayskip}{7pt plus 1pt minus 1pt}
\setlength{\belowdisplayskip}{7pt plus 1pt minus 1pt}
\setlength{\abovedisplayshortskip}{3pt plus 2pt}
\setlength{\belowdisplayshortskip}{4pt plus 1pt}
\thispagestyle{empty}
\hypertarget{guide}{}\pdfbookmark[1]{Reading guide}{guidepage}
{\sffamily\bfseries\color{ink}\fontsize{25}{30}\selectfont Gaps in weak two-dimensional media\par}
{\sffamily\large\color{accent}The scalar equation with arbitrary period lattice\par}
\vspace{4pt}
\noindent{\color{linecolor}\rule{\linewidth}{.6pt}}
\begin{center}
\(\displaystyle 1.35\cdot 10^{-4}\delta^{4/3}\ \le\ W_2(\delta)\ \le\ C\delta^{4/3}
\qquad(0<\delta\le 10^{-17})\)
\end{center}
The notes give a computer-assisted lower proof and an analytic upper proof.
For the explicit construction, start with the spectral conventions in \S1.1,
then follow the lower bound chapters. The two finite checks are described in
the angular matrix and chord certificate chapters. The direct polygon estimate
already gives all powers above \(4/3\). The product and three-shift estimate
give the endpoint. For the sharp upper bound, read \S\S1--3 of the sector
argument before the next three chapters.

{\small\color{muted}Chapters preserve the Markdown sources' local section and formula numbers.
The final group covers restricted classes and verification.
Click a chapter or use the PDF outline. The page header returns here.\par}
\begingroup
\setlength{\parskip}{.8pt}
"""
def slug(f):return 'doc'+f.replace('_','')
def plain(s):
    return re.sub('[%&#_]',lambda m: chr(92)+m[0],s).replace('−',r'\(-\)')
def arg(s):return '{'+s+'}'
def folder(f):return 'NOTES.md' if f in ('classes','checks') else f+'.md'
def toc():
    s=''; grp=None
    for f,title,key,g in docs:
        if grp!=g:
            grp=g
            s+=r'\unitgroup'+arg(g)+'\n'
        s+=r'\unitlink'+arg(slug(f))+arg(plain(title))+arg(plain(folder(f)))+'\n'
    return s+r'\endgroup'+'\n'


diagram=r"""
\begin{center}
\begin{tikzpicture}[x=2.31cm,y=2.31cm,>=Stealth,every node/.style={font=\small}]
  \foreach \x/\panel in {0/1,3.18/2}{
    \begin{scope}[xshift=\x*2.31cm]
     \draw[linecolor] (0,0) circle (1);
     \foreach \a in {0,20,...,340}{
       \fill[muted] (\a:1) circle(1.6pt);
     }
     \coordinate (P) at (1,0.14);
     \coordinate (V) at (1,0);
     \coordinate (U) at (200:1);
     \fill[ink] (V) circle(2.2pt) node[right=2pt,below=0pt] {\(v_0\)};
     \fill[ink] (U) circle(2.2pt) node[left=2pt,below=0pt] {\(-v_1\)};
     \ifnum\panel=1
       \coordinate (Q) at ({-cos(20)},{0.14-sin(20)});
       \draw[marker,line width=1pt] (V)--(20:1);
       \fill[marker] (20:1) circle(2pt) node[right=2pt] {\(v_1\)};
       \node[ink] at (0,1.29) {\sffamily\bfseries Shared vertex};
       \draw[accent,line width=1.4pt] (U)--(Q) node[midway,right=2pt] {\(\xi\)};
       \draw[ink,-{Stealth[length=5pt]},line width=.8pt] (P)--(Q) node[above=5pt,pos=.51] {\(-v_0-v_1\)};
     \else
       \coordinate (Q) at ({1-cos(20)-cos(40)},{0.14+sin(20)-sin(40)});
       \draw[marker,line width=1pt] (-20:1)--(40:1);
       \fill[marker] (-20:1) circle(2pt) node[right=1pt] {\(v_{-1}\)};
       \fill[marker] (40:1) circle(2pt) node[above right=0pt] {\(v_2\)};
       \node[ink] at (0,1.29) {\sffamily\bfseries Other pair};
       \draw[accent,line width=1.4pt] (U)--(Q) node[midway,below right=0pt] {\(\xi'\)};
       \draw[ink,-{Stealth[length=5pt]},line width=.8pt] (P)--(Q) node[above=5pt,pos=.54] {\(-v_{-1}-v_2\)};
     \fi
     \draw[accent,line width=1.4pt] (V)--(P) node[midway,right=2pt] {\(\xi\)};
     \fill[accent] (P) circle(2pt) node[above right=0pt] {\(p\)};
     \fill[accent] (Q) circle(2pt) node[above left=0pt] {\(p'\)};
    \end{scope}
  }
\end{tikzpicture}
\end{center}
{\small\color{muted}\textbf{Schematic.} The orange segment joins the two vertices supplying the shift. In both panels \(p=v_0+\xi\), and \(p'\) is measured from \(-v_1\). The diagram uses \(N=9\) before rounding and before applying the offset cutoff, to make the extra displacement visible.\par}
"""
def render(src,unit):
    # Protect mathematics and shell examples before formatting the prose.
    segments=[]
    def mark(body):
        n=len(segments)
        segments.append(body)
        return '@@'+str(n)+'@@'
    def display(m):
        x=m[0][2:-2].strip()
        tags=re.findall(r'\\tag\{([^{}]+)\}',x)
        assert len(tags)<=1
        if tags:
            x=re.sub(r'\\tag\{([^{}]+)\}','',x)
        x=x.replace(r'\begin{split}',r'\begin{aligned}').replace(r'\end{split}',r'\end{aligned}')
        x='\n'.join(line for line in x.splitlines() if line.strip())
        return mark(r'\['+'\n'+x.strip()+('\n'+r'\tag'+arg(tags[0]) if tags else '')+'\n'+r'\]')
    def code(m):
        return mark('\\begingroup\\small\n\\begin{verbatim}\n'+m[1]+'\n\\end{verbatim}\n\\endgroup')
    src=re.sub(r'~~~sh\n(.*?)\n~~~',code,src,flags=re.S)
    src=re.sub(r'\\\[.*?\\\]',display,src,flags=re.S)
    src=re.sub(r'\\\(.*?\\\)',lambda m:mark(m[0]),src,flags=re.S)
    src=re.sub(chr(96)+'([^'+chr(96)+']+)'+chr(96),lambda m:mark(r'{\small\texttt{'+plain(m[1]).replace('/',r'/\allowbreak{}')+'}}'),src)
    def link(m):
        t,d=m[1],m[2]
        if d=='Gaps.pdf':return mark(r'\hyperlink{guide}'+arg(prose(t)))
        if d.startswith('http'):return mark(r'\href'+arg(d)+arg(prose(t)))
        if d.endswith('.md'):
            name=d[:-3]
            assert name in {f for f,_,__,___ in docs}
            return mark(r'\hyperlink'+arg(slug(name))+arg(prose(t)))
        assert (sub/d).exists()
        return mark(r'\textcolor{muted}'+arg(prose(t)))
    def prose(s):
        s=re.sub(r'\[([^]]+)\]\(([^)]+)\)',link,s)
        s=plain(s)
        s=re.sub(r'\*\*(.+?)\*\*',lambda m:r'\textbf'+arg(m[1]),s)
        s=re.sub(r'\*([^*]+?)\*',lambda m:r'\emph'+arg(m[1]),s)
        return s
    text=[]
    i=0
    lines=src.splitlines()
    while i<len(lines):
        line=lines[i]
        i+=1
        if line.startswith('# '):
            continue
        if line.startswith('##'):
            depth=len(line)-len(line.lstrip('#'))
            key=line[depth:].strip()
            if unit=='checks' and key.startswith('8.'):continue
            key=prose(key)
            pdfkey=re.sub('@@([0-9]+)@@',lambda m: re.sub(r'[\\(){}]','',segments[int(m[1])].replace(r'\ge',' >= ').replace(r'\le',' <= ')),key)
            pdfkey=pdfkey.replace('^',' to the power ')
            if pdfkey!=key:
                key=r'\texorpdfstring'+arg(key)+arg(pdfkey)
            text.extend([r'\%ssection%s'%('sub'*(depth-1),arg(key))])
        elif line.startswith('|'):
            text.extend([r'\begin{center}',r'\begin{tabular}'+arg('c '*(line.count('|')-2)+'r'),r'\toprule'])
            while True:
                if '---' in line: text.append(r'\midrule')
                else: text.append(' & '.join(prose(q.strip()) for q in line.split('|')[1:-1])+r'\\')
                if i==len(lines) or not lines[i].startswith('|'):break
                line=lines[i]
                i+=1
            text.extend([r'\bottomrule',r'\end{tabular}',r'\end{center}'])
        elif line.startswith('* '):
            text.append(r'\itemline{\textbullet}'+prose(line[2:]))
        elif re.match(r'^[1-9]\. ',line):
            text.append(r'\itemline'+arg(line[:2])+prose(line[3:]))
        else:
            text.append(prose(line))
    outtext='\n'.join(text)
    while '@@' in outtext:
        outtext=re.sub(r'@@([0-9]+)@@',lambda m:segments[int(m[1])],outtext)
    return outtext

def generate():
    data=[preface,toc()]
    for f,title,key,grp in docs:
        src=(sub/folder(f)).read_text()
        if folder(f)=='NOTES.md':
            a=src.index('\n## 2. Opening')
            b=src.index('\n## 8. Reproduction')
            src=src[:a] if f=='NOTES' else src[a:b] if f=='classes' else src[b:]
        data.append(r'\proofunit'+arg(slug(f))+arg(key)+arg(plain(folder(f)))+arg(title)+arg(grp))
        rendered=render(src.strip(),f)
        if f=='guide':
            i=rendered.index("The shared matrix")
            rendered=rendered[:i]+diagram+'\n'+rendered[i:]
        if f in ('warp_angular','classes','chord_certificate','gauge'):
            rendered=r'\setlength{\parskip}{3.5pt plus 1pt minus 0.6pt}'+'\n'+rendered
        else:
            rendered=r'\setlength{\parskip}{5.2pt plus 1pt minus 0.7pt}'+'\n'+rendered
        data.append(rendered)
    data.append(r'\end{document}')
    path=out/'Gaps.tex'
    path.write_text('\n'.join(data)+'\n')
    print('Formatted',len(docs),'chapters from',len(set(folder(f) for f,_,__,___ in docs)),'files.')
    return path

def main():
    src=generate()
    env=os.environ.copy()
    home=tmp/'texhome'
    home.mkdir(exist_ok=True)
    env.update(HOME=str(home),XDG_CACHE_HOME=str(tmp/'cache'),XDG_DATA_HOME=str(home/'.local'),
               XDG_CONFIG_HOME=str(home/'.config'),TMPDIR=str(tmp))
    with (out/'typeset.log').open('w') as log:
        subprocess.run(['tectonic','--keep-logs','--keep-intermediates',src.name],
                       cwd=out,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    log=src.with_suffix('.log').read_text(errors='replace')
    print('Overfull boxes',len(re.findall('Overfull',log)))
    shutil.copyfile(src.with_suffix('.pdf'),sub/'Gaps.pdf')
    print('Wrote Gaps.pdf')
if __name__=='__main__':
    main()
