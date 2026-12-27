#!/usr/bin/env python3
"""Typeset a navigable reading copy. Markdown remains the proof source.
The segment protection and table conversion adapt the supplied
seed2/wg3-lower2d/scripts/typeset.py. Requires Tectonic and its TeX packages.
Uses workspace-local build, configuration and cache directories.
"""
from pathlib import Path
import os,re,shutil,subprocess,sys

sub=Path(__file__).resolve().parent.parent
tmp=sub.parent/'.tmp'
work=tmp/'typeset'
work.mkdir(exist_ok=True,parents=True)
docs=[
   ('guide','Where the exponent comes from','Proof guide','Overview'),
   ('NOTES','The two gap laws and the TE comparison','Main proof','Overview'),
   ('lower','From polygon directions to physical momenta','The polygon lift','Lower bound'),
   ('angles','Angular matrices for the two polarizations','Angular matrices','Lower bound'),
   ('chords','Nonshared chords and the integer certificate','Chord bounds','Lower bound'),
   ('product','Bounded amplitude without a logarithm','Bounded product','Lower bound'),
   ('strip','The scalar strip count','Strip count','Upper bound'),
   ('raw','What can go wrong without the correction','Unmodified polygon','Transfer'),
   ('discrete','Which independent phase laws work?','Phase criterion','Transfer'),
   ('rotation','Obstructions with power bounds','Finer grids','Transfer'),
   ('clipping','A correction of the order of the gap, with phases fixed','Fixed phases','Transfer'),
   ('switch','Removing the TM gap by changing only right-angle transfers','Right-angle changes','Transfer'),
   ('packet','Changing the polarization with two short arcs','Two short arcs','Transfer'),
   ('flow','Deterministic spectral flow through a TE gap','Spectral flow','Transfer'),
   ('tangent','TE displacement of order the square of the gap width','TE displacement','Transfer'),
   ('disks','Two materials and identical disks','Binary dielectrics','Consequences'),
   ('directional','Necessary Fourier mass in backscattering directions','Fourier mass','Consequences'),
   ('area','A necessary period area for gaps of optimal order','Period area','Consequences'),
   ('energies','How many large gaps can one medium open?','Counting large gaps','Consequences'),
   ('arcs','Necessary excitation on the critical angular scale','Angular concentration','Consequences'),
   ('blocks','Counting smaller gaps by angular blocks','Counting smaller gaps','Consequences'),
   ('transmission','How much crosses an angular cutoff?','Crossing a cutoff','Consequences'),
   ('count','Global inverse-cube count up to logarithms','Global count','Consequences'),
   ('sectors','A global count down to smaller widths','Sectors','Consequences'),
   ('velocity','A local count at every width','Velocity estimate','Consequences'),
   ('variance','A sharp law in root-mean-square contrast','Variance bound','Consequences'),
   ('dilute','Counting states with weak and dilute perturbations','Local state counts','Consequences'),
   ('multigap','Prescribing several complete gaps','Multiple gaps','Consequences'),
   ('warped','Shorter periods for the common gap','Shorter periods','Consequences'),
   ('lattice','Prescribed period lattice and material fraction','Lattice and filling','Consequences')
]
front=r"""
\documentclass[11pt,a4paper]{article}
\usepackage[left=21mm,right=21mm,top=23mm,bottom=23mm,headheight=22pt,headsep=11pt,footskip=27pt]{geometry}
\usepackage{amsmath,amssymb,mathtools,xcolor,fancyhdr,booktabs,titlesec,graphicx,tikz}
\usetikzlibrary{arrows.meta}
\usepackage{hyperref}
\definecolor{ink}{HTML}{152E47}
\definecolor{sea}{HTML}{00665F}
\definecolor{mid}{HTML}{495D72}
\definecolor{line}{HTML}{ACBFC5}
\definecolor{rust}{HTML}{AE4822}
\definecolor{soft}{HTML}{E7F3F1}
\definecolor{warm}{HTML}{FCECDF}
\hypersetup{pdftitle={Complete two-dimensional gaps for both polarizations},pdfsubject={Sharp power laws in weakly contrasting periodic dielectrics},colorlinks=true,linkcolor=sea,urlcolor=sea,pdfborder={0 0 0},bookmarksopen=false,pdfpagemode=UseOutlines}
\newcommand{\partnamehere}{Overview}
\newcommand{\origfile}{}
\pagestyle{fancy}
\fancyhf{}
\fancyhead[L]{\small\sffamily\color{sea}\hyperlink{Index}{Complete two-dimensional gaps}}
\fancyhead[R]{\small\sffamily\bfseries\color{ink}\partnamehere}
\fancyfoot[L]{\small\ttfamily\color{mid}\origfile}
\fancyfoot[R]{\small\sffamily\bfseries\color{ink}\thepage}
\renewcommand{\headrule}{\hbox to\headwidth{\color{line}\leaders\hrule height.4pt\hfill}\vskip-.4pt}
\setlength{\parskip}{4.7pt plus 1pt minus 1pt}
\setlength{\parindent}{0pt}
\setlength{\emergencystretch}{3em}
\tolerance=900
\hfuzz=0.3pt
\titleformat{\section}{\Large\sffamily\bfseries\color{ink}}{}{0pt}{}
\titleformat{\subsection}{\large\sffamily\bfseries\color{ink}}{}{0pt}{}
\titleformat{\subsubsection}{\normalsize\sffamily\bfseries\color{sea}}{}{0pt}{}
\titlespacing*{\section}{0pt}{14pt plus 2pt minus 2pt}{5pt}
\titlespacing*{\subsection}{0pt}{10pt plus 2pt minus 2pt}{3pt}
\titlespacing*{\subsubsection}{0pt}{7pt plus 2pt minus 1pt}{2pt}
\setcounter{secnumdepth}{0}
\setcounter{tocdepth}{3}
\raggedbottom
\clubpenalty=9000
\widowpenalty=9000
\displaywidowpenalty=9000
\newcommand{\itemline}[1]{\par\hangindent=1.4em\hangafter=1\noindent\makebox[1.4em][l]{\color{sea}\sffamily\bfseries#1}\ignorespaces}
\newcommand{\proofpart}[5]{\clearpage
  \renewcommand{\partnamehere}{#2}\renewcommand{\origfile}{#3}
  \hypertarget{#1}{}\phantomsection\label{chap:#1}\pdfbookmark[1]{#4}{unit-#1}
  {\sffamily\color{sea}\small\bfseries\MakeUppercase{#5}}\par\vspace{3pt}
  {\sffamily\color{ink}\bfseries\fontsize{20}{24}\selectfont #4\par}\vspace{5pt}}
\newcommand{\tocitem}[4]{\noindent\makebox[83pt][l]{{\color{ink}\sffamily\footnotesize\bfseries\MakeUppercase{#4}}}\hyperlink{#1}{#2}\hfill{\footnotesize\ttfamily\color{mid}#3}\hspace{5pt}
       \makebox[1.8em][r]{\sffamily\bfseries\pageref{chap:#1}}\par}
\begin{document}
\setlength{\abovedisplayskip}{7pt plus 1pt minus 1pt}
\setlength{\belowdisplayskip}{7pt plus 1pt minus 1pt}
\setlength{\abovedisplayshortskip}{3pt plus 1pt}
\setlength{\belowdisplayshortskip}{4pt plus 1pt}
\thispagestyle{empty}
\hypertarget{Index}{}\pdfbookmark[1]{Contents}{Indexbook}
{\large\sffamily\bfseries\color{sea}PERIODIC DIELECTRICS \hfill IN-PLANE PROPAGATION\par}
\vspace{1pt}
{\color{line}\rule{\linewidth}{.6pt}}\par
\vspace{-1pt}
{\sffamily\bfseries\color{ink}\fontsize{27}{31}\selectfont Complete two-dimensional gaps\\ for both polarizations\par}
\vspace{5pt}
\begingroup
\setlength{\fboxsep}{9pt}
\noindent\colorbox{soft}{\parbox{\dimexpr\linewidth-2\fboxsep\relax}{
  \centering\large\color{ink}
  \(\displaystyle W_2^{\rm c}(\delta)\ \asymp\ W_2^{\rm TE}(\delta)\
       \asymp\ W_2^{\rm TM}(\delta)\ \asymp\ \delta^{4/3} \)
  \qquad\(\displaystyle 0<\delta\le\tfrac12\)
}}
\endgroup
\vspace{3pt}

Changing four angular Fourier entries gives a common gap of optimal order.
The lower proof uses integer certificates. The analytic upper bound applies to every admissible dielectric.\par

\begingroup
\small\setlength{\parskip}{0pt}\setlength{\baselineskip}{9.65pt}
"""
backindex=r"""
\endgroup
\setlength{\parskip}{2pt}
\vfill
{\color{ink}\sffamily\bfseries\large\hyperlink{chapterangles}{One of the two angular junctions}\par}
{\small Near the join \(K=(N-1)/2\), TE averages neighbors of the TM list. Shading marks the
sign of the angular level at zero offset, after adding \(\kappa=.259\) to the printed value.\par}
INSERTJUNCTION
{\small\color{mid}The two outlined changes restore one negative TE level here, preserving the TM count.
The reflected join accounts for the other two changes. See \hyperlink{chapterangles}{Angular matrices, \S2}.\par}
\vfill
{\color{line}\rule{\linewidth}{.45pt}}\par
{\small\color{mid}Click a title to open it and the page header to return. The last two groups are optional.\par}
"""
def junction():
    a=[30*(-1)**s*(1 if s<=0 else -1) for s in range(-4,6)]
    mod=[u-30*(s in (-1,1)) for s,u in zip(range(-4,6),a)]
    def avg(x): return [(l+r)//2 for l,r in zip(x,x[2:])]
    rows=[a[1:-1],avg(a),mod[1:-1],avg(mod)]
    titles=['TM original','TE original','TM corrected','TE corrected']
    assert [sum(t<=-26 for t in row) for row in rows]==[4,2,4,3]
    out=[r'\begin{center}\begin{tikzpicture}[x=34pt,y=17pt,inner sep=0pt,font=\small]',
         r'\node[anchor=east,text=mid] at (-.7,0) {\(m-K\)};']
    for j in range(8):
        out.append(r'\node[text=mid] at (%d,0) {\(%s\)};'%(j,j-3))
    for idx,row in enumerate(rows):
        y=-idx-1-.18*(idx>=2)
        out.append(r'\node[anchor=east,text=ink] at (-.7,%g) {\sffamily %s};'%(y,titles[idx]))
        for j,t in enumerate(row):
            tint,col=('warm','rust') if t<=-26 else ('soft','sea')
            edge='draw=ink,line width=.8pt,' if idx==2 and j in (2,4) else ''
            num='0' if not t else ('-' if t<0 else '')+('.%02d'%abs(t)).rstrip('0')
            out.append(r'\node[minimum width=32pt,minimum height=15pt,%sfill=%s,text=%s] at (%d,%g) {\(%s\)};'%(edge,tint,col,j,y,num))
    out.extend([r'\node[anchor=west,text=rust] at (8,-1.52) {\sffamily negative};',
                r'\node[anchor=west,text=sea] at (8,-3.7) {\sffamily positive};',
                r'\fill[warm] (7.65,-1.84) rectangle (7.89,-1.18);',
                r'\fill[soft] (7.65,-4.02) rectangle (7.89,-3.36);',
                r'\end{tikzpicture}\end{center}'])
    return '\n'.join(out)
orientation=r"""
\begin{center}
\begin{tikzpicture}[x=55pt,y=55pt,>=Stealth,inner sep=1pt,font=\small]
  \fill[soft] (-.32,-1.16) rectangle (.32,1.16);
  \draw[line,thick] (0,0) circle (1);
  \draw[sea,very thick] (71.34:1) arc (71.34:108.66:1);
  \draw[sea,very thick] (251.34:1) arc (251.34:288.66:1);
  \draw[line,->] (-1.16,0) -- (1.2,0) node[below,text=mid]{\(p\)};
  \draw[line,->] (0,-1.18) -- (0,1.23) node[right,text=mid]{\(z\)};
  \draw[sea,->,thick] (0,0)--(78:1) node[above right]{\(\xi\)};
  \draw[rust,->,thick] (0,0)--(263:1) node[below left=1pt]{\(\eta\)};
  \draw[rust,->,thick,dashed] (0,0)--(83:1);
  \draw[rust] (83:1) -- (-.68,1.07) node[left]{\(R(\eta)\)};
  \draw[mid,<->] (-.32,-.49) -- node[midway,fill=soft]{\(2b\)} (.32,-.49);
  \begin{scope}[shift={(3.94,0)}]
    \draw[sea,thick] (0,0) circle (1);
    \draw[rust,thick] (1.28,0) circle (1);
    \draw[ink,thick,->] (0,0)--(1.28,0) node[below,midway]{\(-q\)};
    \draw[sea,thick,->] (0,0)--(.64,.76837) node[left,midway]{\(\xi\)};
    \draw[rust,thick,->] (1.28,0)--(.64,.76837) node[right,midway]{\(\eta\)};
    \fill[ink] (.64,.76837) circle (1.6pt);
    \fill[ink] (.64,-.76837) circle (1.6pt);
    \node[left,text=sea] at (-.83,.63) {\(E=0\)};
    \node[right,text=rust] at (2.11,.63) {\(E'=0\)};
  \end{scope}
  \node[anchor=north,text=ink] at (0,-1.31) {\sffamily\bfseries Oriented arcs};
  \node[anchor=north,text=ink] at (4.58,-1.31) {\sffamily\bfseries The two energy circles};
\end{tikzpicture}
\end{center}
{\small\color{mid}Left, the lower vector reverses so both synthesized directions point up.
Right, for a fixed transfer \(q\), the two radii at an intersection are
\(\xi\) and \(\eta=\xi+q\). Their determinant controls both the error and
the absolute Jacobian in \hyperlink{chapterNOTES}{the main proof, \S5}.\par}
"""
def levels():
    vals=[[float(n) for n in s.split()] for s in (sub/'output/levels.txt').read_text().splitlines() if s and s[0]!='#']
    assert len(vals)==161 and len(vals[0])==13
    out=[r'\begin{center}',r'\begin{tikzpicture}[x=1pt,y=1pt,font=\small,inner sep=1.4pt]']
    def coord(x,y):return '(%.4f,%.4f)'%(x,y)
    for j,title in enumerate(['TE original','TE corrected','TM corrected']):
        a=152*j
        out.extend([r'\node[text=ink] at %s {\sffamily\bfseries %s};'%(coord(a+63,166),title),
                    r'\draw[line] %s rectangle %s;'%(coord(a,-25.2),coord(a+126,147))])
        for y in [0,.1,.2,.3]:
            out.append(r'\draw[%s] %s--%s;'%('mid' if not y else 'line,thin,dashed',coord(a,420*y),coord(a+126,420*y)))
            if j==0:out.append(r'\node[text=mid,anchor=east] at %s {\(%s\)};'%(coord(a-2,420*y),str(y).lstrip('0') or '0'))
        for x in [0,.1,.2,.3,.4]:
            out.append(r'\draw[line] %s--%s node[below,text=mid] {\(%s\)};'%(coord(a+315*x,-25.2),coord(a+315*x,-27),str(x).lstrip('0') or '0'))
        out.append(r'\node[text=mid] at %s {\(b\)};'%coord(a+63,-48))
        for k in range(4):
            style=('mid,thick','rust,thick','rust,thick','sea,thick')[k]
            points=' '.join(coord(a+315*row[0],420*row[1+4*j+k]) for row in vals)
            out.append(r'\draw[%s] plot coordinates {%s};'%(style,points))
        if j==0:out.append(r'\fill[rust] %s circle (2pt);'%coord(a+315*.2175,0))
    out.extend([r'\end{tikzpicture}\end{center}',
       r'{\small\color{mid}Numerical angular levels from \texttt{levels.py} in increasing order. ',
       r'\textcolor{mid}{Gray is \(N-3\)}, \textcolor{rust}{orange is \(N-2\) and \(N-1\)}, and ',
       r'\textcolor{sea}{green is \(N\)}. Several curves overlap at this resolution. ',
       r'The dot marks the first negative grid sample of the two crossing levels in the left panel.\par}'])
    return '\n'.join(out)
def arg(s):return '{'+s+'}'
def plain(s):
    return re.sub('[%&#_]',lambda m:chr(92)+m[0],s).replace("′",r"\({}'\)")
def slug(f):return 'chapter'+f
def toc():
    lines=[]
    prev=''
    for name,title,short,group in docs:
        if group!=prev:
            lines.append(r'\par\vspace{4pt}')
        lines.append(r'\tocitem'+arg(slug(name))+arg(plain(title))+arg(name+'.md')+arg(group if group!=prev else ''))
        prev=group
    return '\n'.join(lines)
def render(src,unit):
    seg=[]
    def mark(body):
        seg.append(body)
        return '@@'+str(len(seg)-1)+'@@'
    def display(m):
        x=m[0][2:-2].strip()
        tags=re.findall(r'\\tag\{([^{}]+)\}',x)
        assert len(tags)<=1
        x=re.sub(r'\\tag\{([^{}]+)\}','',x)
        x=x.replace(r'\begin{split}',r'\begin{aligned}').replace(r'\end{split}',r'\end{aligned}')
        tex='\n'.join(t for t in x.splitlines() if t.strip())
        return mark(r'\['+'\n'+tex+('\n'+r'\tag'+arg(tags[0]) if tags else '')+'\n'+r'\]')
    def code(m):
        return mark('\\begingroup\\small\n\\begin{verbatim}\n'+m[1]+'\n\\end{verbatim}\n\\endgroup')
    src=re.sub(r'~~~sh\n(.*?)\n~~~',code,src,flags=re.S)
    src=re.sub(r'\\\[.*?\\\]',display,src,flags=re.S)
    src=re.sub(r'\\\(.*?\\\)',lambda m:mark(m[0]),src,flags=re.S)
    src=re.sub(chr(96)+'([^'+chr(96)+']+)'+chr(96),lambda m:mark(r'{\small\texttt{'+plain(m[1]).replace('/',r'/\allowbreak{}')+'}}'),src)
    def link(m):
        title,d=m[1],m[2]
        if d.startswith('http'):return mark(r'\href'+arg(d)+arg(prose(title)))
        if d=='Gaps.pdf':return mark(r'\hyperlink{Index}'+arg(prose(title)))
        if d.endswith('.md'):
            base=d[:-3]
            assert base in {f for f,_,__,___ in docs},d
            return mark(r'\hyperlink'+arg(slug(base))+arg(prose(title)))
        assert (sub/d).exists(),d
        return mark(r'\textcolor{mid}'+arg(prose(title)))
    def prose(s):
        s=re.sub(r'\[([^]]+)\]\(([^)]+)\)',link,s)
        s=plain(s)
        s=re.sub(r'\*\*(.+?)\*\*',lambda m:r'\textbf'+arg(m[1]),s)
        return re.sub(r'\*([^*]+?)\*',lambda m:r'\emph'+arg(m[1]),s)
    def expand(s):
        for _ in range(len(seg)+1):
            if '@@' not in s:return s
            s=re.sub(r'@@([0-9]+)@@',lambda m:seg[int(m[1])],s)
        raise ValueError('Unexpanded symbol.')
    text=[]
    i=0
    lines=src.splitlines()
    while i<len(lines):
        line=lines[i]
        i+=1
        if line.startswith('# '):continue
        if line.startswith('##'):
            depth=len(line)-len(line.lstrip('#'))
            key=prose(line[depth:].strip())
            if '@@' in key:
                desc=re.sub(r'[\\(){}]','',expand(key))
                key=r'\texorpdfstring'+arg(key)+arg(desc.replace('^',' to the power '))
            text.append(r'\%ssection%s'%('sub'*(depth-1),arg(key)))
        elif line.startswith('|'):
            head=(line.count('|')-1)
            text.extend([r'\begin{center}\small\renewcommand{\arraystretch}{1.2}',r'\begin{tabular}'+arg('@{}'+'l '*head+'@{}'),r'\toprule'])
            while True:
                if '---' in line:text.append(r'\midrule')
                else:
                    vals=[prose(q.strip()) for q in line.split('|')[1:-1]]
                    assert len(vals)==head
                    text.append(' & '.join(vals)+r'\\')
                if i==len(lines) or not lines[i].startswith('|'):break
                line=lines[i]
                i+=1
            text.extend([r'\bottomrule',r'\end{tabular}\end{center}'])
        elif line.startswith('* '):
            text.append(r'\itemline{\textbullet}'+prose(line[2:]))
        elif re.match(r'^[1-9]\. ',line):
            text.append(r'\itemline'+arg(line[:2])+prose(line[3:]))
        else:text.append(prose(line))
    return expand('\n'.join(text))
def write():
    parts=[front,toc(),backindex.replace('INSERTJUNCTION',junction())]
    for f,title,short,group in docs:
        body=render((sub/(f+'.md')).read_text().strip(),f)
        if f=='guide':
            body=body.replace(r'\subsection{2. Upper bound}',r'\clearpage\subsection{2. Upper bound}')
            body=body.replace(r'\subsection{3. Scope',orientation+r'\clearpage\subsection{3. Scope')
        if f in ('chords','guide','warped','count','clipping','sectors'):
            # Allow the equation-heavy chapters to fill their closing page.
            spacing=dict(chords='2.5',guide='3.5',warped='3.5',count='3.3',clipping='3.1',sectors='3.4')[f]
            body=(r'\begingroup\setlength{\parskip}{'+spacing+r'pt plus 1pt minus 1pt}'
                  r'\setlength{\abovedisplayskip}{5.5pt plus 1pt minus 1pt}'
                  r'\setlength{\belowdisplayskip}{5.5pt plus 1pt minus 1pt}'
                  +body+r'\par\endgroup')
        if f=='angles':
            body=body.replace(r'\subsection{8. Literal',r'\clearpage\subsection{8. Literal')
            body+='\n'+levels()
        parts.extend([r'\proofpart'+arg(slug(f))+arg(short)+arg(f+'.md')+arg(title)+arg(group),body])
    parts.append(r'\end{document}')
    path=work/'Gaps.tex'
    path.write_text('\n'.join(parts))
    print(f'Typeset {len(docs)} sources.')
    return path
def main():
    tex=write()
    env=os.environ.copy()
    texhome=tmp/'texhome'
    texhome.mkdir(exist_ok=True)
    cache=tmp/'cache'
    cached=cache/'Tectonic'
    oldcache=Path(env.get('XDG_CACHE_HOME',Path.home()/'.cache'))/'Tectonic'
    if oldcache.is_dir() and not cached.exists():
        shutil.copytree(oldcache,cached)
    env.update(HOME=str(texhome),XDG_CACHE_HOME=str(cache),XDG_DATA_HOME=str(texhome/'.local'),
               XDG_CONFIG_HOME=str(texhome/'.config'),RAYON_NUM_THREADS='1',TMPDIR=str(tmp))
    cmd=['tectonic','--keep-logs','--keep-intermediates']
    if '--offline' in sys.argv:cmd.append('-C')
    with (work/'typeset.log').open('w') as out:
        proc=subprocess.run(cmd+[tex.name],cwd=work,env=env,stdout=out,stderr=subprocess.STDOUT)
    if proc.returncode:
        print((work/'typeset.log').read_text()[-1200:])
        sys.exit(proc.returncode)
    log=tex.with_suffix('.log').read_text(errors='replace')
    warnings=re.findall(r'(?m)^.*(?:Overfull|Missing character|undefined reference|multiply defined).+$',log)
    print('Layout and reference warnings',len(warnings))
    for line in warnings:print(line)
    shutil.copyfile(tex.with_suffix('.pdf'),sub/'Gaps.pdf')
    print('Wrote Gaps.pdf')
if __name__=='__main__':main()
