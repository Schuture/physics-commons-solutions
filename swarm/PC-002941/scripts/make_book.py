"""Optional typesetting of the proof chapters.  The Markdown files are authoritative.
Run inside submission with pandoc and tectonic on PATH. This uses no proof inputs
other than proofs/*.md, NOTES.md and the figures in NOTES.md. Intermediate
files go in the local build directory.
"""
import os,re,subprocess,shutil,argparse
from pathlib import Path

base=Path(__file__).resolve().parent.parent
cli=argparse.ArgumentParser(description="Typeset the proof chapters with Pandoc and Tectonic.")
cli.add_argument("--core",action="store_true",help="Select only the main counterexample proofs.")
cli.add_argument("--ground",action="store_true",help="Collect the constrained ground-state chart arguments.")
opts=cli.parse_args()
core,ground=opts.core,opts.ground
if core and ground:
    cli.error("Choose a single volume.")
stem='Core' if core else ('GroundStates' if ground else 'Proofs')
out=Path(os.environ.get('BOOK_BUILD',str(base/'build'))).resolve()
out.mkdir(parents=True,exist_ok=True)
os.environ.setdefault('XDG_CACHE_HOME',str(out/'cache'))
os.environ.setdefault('XDG_CONFIG_HOME',str(out/'config'))
pdf=base/(stem+'.pdf')
def prog(var,default):
    v=os.environ.get(var)
    return os.path.abspath(v) if v else default

header=r"""
\documentclass[11pt,letterpaper]{article}
\usepackage[margin=0.90in,top=0.96in,bottom=0.90in,headheight=17pt,headsep=19pt,footskip=28pt]{geometry}
\usepackage{amsmath,amssymb,mathtools,mathrsfs,xcolor,graphicx,longtable,booktabs,fancyhdr,enumitem,bm}
\usepackage{lmodern}
\usepackage{calc,array}
\usepackage{titlesec}
\usepackage{hyperref}
\hypersetup{pdftitle={Waves in stealthy random media. Proofs for PC-2941},
 pdfsubject={One-dimensional localization, coherent transmission and bulk attenuation},
 colorlinks=true,linkcolor=teal,urlcolor=teal,bookmarksopen=true,bookmarksopenlevel=1,
 bookmarksnumbered=false,bookmarksdepth=3,pdfdisplaydoctitle=true}
\definecolor{ink}{HTML}{172C40}
\definecolor{teal}{HTML}{046366}
\definecolor{grayblue}{HTML}{496375}
\definecolor{soft}{HTML}{C9D4D9}
\definecolor{deep}{HTML}{09273C}
\definecolor{accent}{HTML}{68E7D8}
\newcommand{\tightlist}{\setlength{\itemsep}{.28em}\setlength{\parskip}{.2em}}
\newcommand{\guide}[1]{\textsf{\bfseries\color{teal}#1}}
\setlength{\parskip}{5pt plus 1pt minus 1pt}
\setlength{\parindent}{0pt}
\setcounter{secnumdepth}{-1}
\setcounter{tocdepth}{1}
\emergencystretch=3em
\hfuzz=1pt
\raggedbottom
\clubpenalty=3000\widowpenalty=3300
\makeatletter
\renewcommand{\l@section}[2]{\@dottedtocline{1}{0pt}{0pt}{\sffamily\normalsize #1}{{\small #2}}}
\makeatother
\setlist{leftmargin=1.65em,itemsep=.20em,topsep=.25em}
\titleformat{\section}{\sffamily\bfseries\LARGE\color{ink}}{}{0pt}{}
\titleformat{\subsection}{\sffamily\bfseries\large\color{teal}}{}{0pt}{}
\titleformat{\subsubsection}{\sffamily\bfseries\normalsize\color{ink}}{}{0pt}{}
\titlespacing*{\section}{0pt}{2pt}{9pt}
\titlespacing*{\subsection}{0pt}{9pt plus 2pt}{3pt}
\titlespacing*{\subsubsection}{0pt}{5pt plus 1pt}{1pt}
\pagestyle{fancy}\fancyhf{}
\newcommand{\chaptername}{Contents}
\newcommand{\partnamehere}{Proofs}
\fancyhead[L]{\small\sffamily\color{grayblue}PC-2941\hspace{1em} \partnamehere}
\fancyhead[R]{\small\sffamily\color{teal}\chaptername}
\fancyfoot[L]{\footnotesize\sffamily\hyperlink{contents}{Contents}\quad
\textcolor{grayblue}{Waves in stealthy random media}}
\fancyfoot[R]{\sffamily\bfseries\color{ink}\thepage}
\renewcommand{\headrule}{\hbox to\headwidth{\color{soft}\leaders\hrule height .55pt\hfill}}
\newcounter{majorpart}\stepcounter{majorpart}\newcommand{\newpart}[1]{\clearpage\renewcommand{\partnamehere}{#1}
 \pdfbookmark[0]{#1}{bookmark\Alph{majorpart}}\stepcounter{majorpart}\addtocontents{toc}{\protect\par\protect\addvspace{10pt}\protect\guide{#1}\protect\par}}
\newsavebox{\formulabox}
\newcommand{\fitformula}[3]{%
\savebox{\formulabox}{$\displaystyle #3$}%
\ifdim\wd\formulabox>#1\linewidth%
  \typeout{Wide display #2 width \the\wd\formulabox\space at \the\linewidth}%
  \resizebox{#1\linewidth}{!}{\usebox{\formulabox}}%
\else\usebox{\formulabox}\fi}
\begin{document}
\thispagestyle{empty}\pagecolor{deep}\color{white}\sffamily
{\bfseries\large\color{accent} PHYSICS COMMONS\quad / \quad PC-2941}
\vspace*{29pt}

{\fontsize{40}{45}\selectfont\bfseries
Waves in stealthy\\random media\par}
\vspace*{12pt}
{\Large\color{accent} Proofs and constructions}
\vspace{20pt}

{\large
The gap in the density spectrum alone permits both attenuation and transmission in infinite volume.\par}
\vfill
{\large\bfseries \color{accent} Reading paths}\vspace{6pt}

\def\row#1#2{\par\noindent \parbox[t]{.57\linewidth}{\large #1}\hfill\parbox[t]{.4\linewidth}{\raggedleft #2}\vspace{5pt}}
\hypersetup{linkcolor=accent}
\row{Start here}{\hyperlink{secguide}{Results and scope}\quad\hyperlink{contents}{Contents}}
\row{Localization on the line}{\hyperlink{sec1}{1--4D}, \hyperlink{sec4s}{4S--4Y}, \hyperlink{sec15}{15.1}}
\row{Layers versus points}{\hyperlink{sec4e}{4E--4F}, \hyperlink{sec4i}{4I}, \hyperlink{sec4q}{4Q--4R}}
\row{Zero loss, including the all-order test}{\hyperlink{sec4g}{4G--4H}, \hyperlink{sec4j}{4J--4P}}
\row{Extinction and transmission in stacks}{\hyperlink{sec5}{5--7E}, \hyperlink{sec7f}{7F--7I}}
\row{Disorder in every spatial direction}{\hyperlink{sec8}{8--15}, \hyperlink{sec28}{28--37B}}
\row{Bulk linewidths at fixed contrast}{\hyperlink{sec16}{16--27}, \hyperlink{sec45}{45--49}}
\row{General bulk results}{\hyperlink{sec38}{38--44}, \hyperlink{sec50}{50--55}}
\row{Mean power and coherent amplitude}{\hyperlink{sec56}{56--58}, \hyperlink{sec59}{59--60}}
\row{Isotropic, mixing examples}{\hyperlink{sec61}{61--63}, \hyperlink{sec64}{64--68}}
\row{Fluctuations and bulk pair coefficients}{\hyperlink{sec69}{69--70}, \hyperlink{sec71}{71}}
\vspace{14pt}

{\color{accent}\rule{\linewidth}{.75pt}}
\par {\small\textbf{26 December 2026}\hfill \textbf{Literature cutoff 25 December 2026}}
\par {\small See NOTES.md for the scope, numerical results and literature comparison.}
\clearpage\nopagecolor\color{ink}\normalfont\hypersetup{linkcolor=teal}
\hypertarget{contents}{}\pdfbookmark[0]{Contents}{booktoc}
\begingroup\setlength{\parskip}{0pt}\tableofcontents\endgroup
\clearpage
"""
parts={'1':'I. The one-dimensional attenuation result',
       '4g':'II. Designing the one-dimensional response',
       '5':'III. Waves crossing stacks of balls',
       '8':'IV. Bulk media and their long-wave spectra',
       '16':'V. Kinetic linewidths and spatial response',
       '28':'VI. Bulk loss at real frequency',
       '38':'VII. General loss tests',
       '45':'VIII. Periodic tests and anisotropic waves',
       '50':'IX. The first nonzero scalar linewidth',
       '56':'X. Transmission statistics',
       '61':'XI. Mixing, isotropic disorder',
       '69':'XII. Fluctuations and rare events',
       '71':'XIII. The positive-frequency pair coefficient'}
def key(path):
    return path.stem.split('-')[0].lstrip('0')
def disp(m):
    v=m[1].strip().replace(r'{split}',r'{aligned}')
    tag=re.search(r'\\tag\{([a-zA-Z0-9.]+)\}',v)
    if tag:
        name=tag[1]
        v=v.replace(tag[0],'')
        target=r'\hypertarget{eq'+name+'}{}'
        return r'\begin{equation*}'+target+r'\fitformula{.83}{'+name+'}{'+v.strip()+'}'+tag[0]+r'\end{equation*}'
    return r'\begin{equation*}\fitformula{.99}{untagged-' + k +'}{'+v+'}'+r'\end{equation*}'
def fixlink(m):
    path=m[1].split('#')[0]
    if path.endswith('.md') and '-' in path and Path(path).name[:1].isdigit():
        if key(Path(path)) not in {key(p) for p in chapters}:
            return r'\textcolor{teal}{'
        return r'\hyperlink{sec'+key(Path(path))+'}{'
    if not path.startswith(('https:','http:')):
        return r'\textcolor{teal}{'
    return m[0]

chapters=sorted((base/'proofs').glob('*.md'))
if core:
    chapters=[p for p in chapters if key(p) in ('1','2','3','4','4a','4b','4e','5','6','7')]
    parts={'1':'I. Attenuation on the line','5':'II. Extinction in two and three dimensions'}
    first=header.index(r'\row{Start here}')
    last=header.index(r'\vspace{14pt}',first)
    header=header[:first]+r"""
\row{The random point set and the gap}{\hyperlink{sec1}{1}}
\row{The first surviving reflection term}{\hyperlink{sec2}{2}}
\row{Infinite volume and spectral theory}{\hyperlink{sec3}{3}}
\row{Positive quartic and low-frequency rates}{\hyperlink{sec4}{4}, \hyperlink{sec4a}{4A}}
\row{No interval at any fixed contrast}{\hyperlink{sec4b}{4B}}
\row{Four-point sums and layer thickness}{\hyperlink{sec4e}{4E}}
\row{Scalar, Maxwell and elastic waves}{\hyperlink{sec5}{5--7}}
\vspace{12pt}
\par This selection keeps the section numbers of the full volume. For the shortest
line proof of the leading term use 1, 2, 3.1, 4.2, the real normalization in 4.3
and 4A. For the stack proof use 3.1, 4.2, the same normalization and 5--7.
\par The other references, including those on localization, transparent examples
and disorder in every direction, refer to \textbf{Proofs.pdf}.
"""+header[last:]
    header=header.replace('Proofs and constructions','Core counterexamples').replace(
        'The gap in the density spectrum alone permits both attenuation and transmission in infinite volume.',
        'A spectral gap in the density does not guarantee transparency. We give explicit stationary laws and positive rates at fixed contrast.')
    header=header.replace('Proofs for PC-2941','Core counterexamples for PC-2941')
    header=header.replace(r'\newcommand{\partnamehere}{Proofs}',r'\newcommand{\partnamehere}{Core proofs}')
if ground:
    chapters=[p for p in chapters if key(p) in (
        '1','2','3','4','4a','4b','4c','4d','4f','4s','4t','4u','4v','4w','4x','4y')]
    parts={'1':'I. The basic cell and transfer analysis','4s':'II. The ground-state chart laws'}
    first=header.index(r'\row{Start here}')
    last=header.index(r'\vspace{14pt}',first)
    header=header[:first]+r"""
\row{Full chart and biased sampling}{\hyperlink{sec4s}{4S}}
\row{Spectral averaging at fixed energy}{\hyperlink{sec4t}{4T}}
\row{Flat physical position prior}{\hyperlink{sec4u}{4U}}
\row{Exponential dynamical localization}{\hyperlink{sec4v}{4V}}
\row{Full support in the hard box}{\hyperlink{sec4w}{4W}}
\row{One particle per cell}{\hyperlink{sec4x}{4X}, \hyperlink{sec4y}{4Y}}
\vspace{10pt}
\par Start with \hyperlink{sec4s}{S1} for the exact sampling rule, or
\hyperlink{sec4x}{X1} for the single lattice. The chart is restricted to a
patch with every free dimension. For the flat pair law the proof of
\hyperlink{eq4U.3}{(4U.3)} uses T1 and U1--U4 and the estimates in
\hyperlink{sec1}{1--2} and \hyperlink{sec4d}{4D}. For the single lattice, use
\hyperlink{sec4w}{4W}, \hyperlink{sec3}{3}, \hyperlink{sec4b}{4B} and
\hyperlink{sec4f}{4F}. The rest of the volume gives supporting details.
\par Section numbers are those of \textbf{Proofs.pdf}. References outside this
selection discuss other laws and the numerical checks.
"""+header[last:]
    header=header.replace('Proofs and constructions','Ground states on the line').replace(
        'The gap in the density spectrum alone permits both attenuation and transmission in infinite volume.',
        'Positive attenuation in infinite-volume limits of restricted ground-state measures, for point potentials and finite dielectric layers.')
    header=header.replace('Proofs for PC-2941','Ground states for PC-2941')
    header=header.replace(r'\newcommand{\partnamehere}{Proofs}',r'\newcommand{\partnamehere}{Ground states}')
alltags=set(re.findall(r'\\tag\{([a-zA-Z0-9.]+)\}', '\n'.join(p.read_text() for p in chapters)))
def tagref(m):
    return (r'\hyperlink{eq'+m[1]+'}{'+m[0]+'}') if m[1] in alltags else m[0]
def xrefs(v):
    # Don't modify formula bodies or URLs.
    items=re.split(r'(\\\(.*?\\\)|\\\[.*?\\\]|\\href\{[^}]+\})',v,flags=re.S)
    for j in range(0,len(items),2):
        items[j]=re.sub(r'\((\d+[A-Z]?\.[0-9]+)\)',tagref,items[j])
    return ''.join(items)
def convert(p,k):
    md=p.read_text()
    if k=='guide':
        md='# Results and scope\n\n'+md.replace('# Infinite-volume waves in stealthy media\n\n','')
        md=md.replace('[Proofs.pdf](Proofs.pdf) includes','This volume includes')
    s=subprocess.run([prog('PANDOC','pandoc'),'-f','markdown+tex_math_dollars-raw_tex-smart','--wrap=none','-t','latex'],
                     input=md,text=True,stdout=subprocess.PIPE,check=True).stdout
    if k=='guide':
        for figure in (base/'figures').glob('*.png'):
            shutil.copyfile(figure,out/figure.name)
        s=re.sub(r'\\pandocbounded\{\\includegraphics.*?\]\{figures/([^}]+)\}\}',
                 r'\\includegraphics[width=\\linewidth,keepaspectratio]{\1}',s)
        s=s.replace(r'\begin{figure}',r'\begin{figure}[htbp]')
        s=s.replace(r'\begin{longtable}',r'\begingroup\small\renewcommand{\arraystretch}{1.2}\begin{longtable}')
        s=s.replace(r'\end{longtable}',r'\end{longtable}\endgroup')
        s=re.sub(r'\\url\{((?:[A-Za-z]+)\.(?:pdf|md))\}',r'\\texttt{\1}',s)
        s=s.replace(r'\section{Results and scope}',r'\pdfbookmark[0]{Results and scope}{synopsis}\section*{Results and scope}')
    s=re.sub(r'\\label\{[^}]+\}', '',s)
    s=re.sub(r'\\href\{([^}]+)\}\{',fixlink,s)
    s=s.replace(r'\textbf{Proved.}',r'\guide{Proved.}').replace(r'\textbf{Numerical.}',r'\guide{Numerical.}')
    s=xrefs(s)
    s="\n".join(re.sub(r"\\hyperlink\{eq[^}]*\}\{([^}]+)\}",r"\1",line) if line.startswith((r"\section",r"\subsection",r"\subsubsection")) else line for line in s.split("\n"))
    s=re.sub(r'\\\[(.*?)\\\]',disp,s,flags=re.S)
    if s.count(r'\fitformula')!=md.count('$$')//2:
        raise ValueError(('display conversion',p,s.count(r'\fitformula'),md.count('$$')//2))
    if r'\$' in s: print('check math in',p.name)
    head='Section '+k.upper() if k!='guide' else 'Results and scope'
    return (r'\clearpage\renewcommand{\chaptername}{'+head+r'}\hypertarget{sec'+k+'}{}%\n'+s+'\n')
src=header
if not (core or ground):
    k='guide'
    src+=convert(base/'NOTES.md',k)
for p in chapters:
    k=key(p)
    if k in ('7b','28','45'):src+=r'\addtocontents{toc}{\protect\newpage}'+'\n'
    if k in parts:
        src+=r'\newpart{'+parts[k]+'}\n'
    src+=convert(p,k)
src+=r'\end{document}'
(out/(stem+'.tex')).write_text(src)
env=os.environ.copy()
if 'TMPDIR' not in env:env['TMPDIR']=str(out)
subprocess.run([prog('TECTONIC','tectonic'),'-k','--keep-logs',stem+'.tex'],cwd=out,check=True,env=env)
shutil.copyfile(out/(stem+'.pdf'),pdf)
print('Wrote',pdf)
