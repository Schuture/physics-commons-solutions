#!/usr/bin/env python3
"""Optional typeset edition of NOTES.md. Does not run proof checks.
Requires python-flint (to import the data reader) and the Tectonic executable.
"""
import argparse
from decimal import Decimal
import os
from pathlib import Path
import re
import shutil
import subprocess
import make_map
import verify

HERE=Path(__file__).resolve().parent
PREAMBLE=r"""
\documentclass[11pt,a4paper]{article}
\usepackage[T1]{fontenc}
\usepackage{lmodern}
\usepackage{amsmath,amssymb,booktabs,graphicx,xcolor,pict2e}
\usepackage[a4paper,top=24mm,bottom=23mm,left=22mm,right=22mm,headheight=22pt]{geometry}
\usepackage{microtype}
\usepackage{fancyhdr}
\usepackage{hyperref}
\definecolor{body}{HTML}{172431}
\definecolor{navy}{HTML}{17394D}
\definecolor{label}{HTML}{326175}
\definecolor{link}{HTML}{006275}
\definecolor{line}{HTML}{BFCFD2}
\definecolor{soft}{HTML}{EDF4F3}
\definecolor{ref}{HTML}{F05537}
\definecolor{aOne}{HTML}{DCEDEC}
\definecolor{aTwo}{HTML}{ADD5D4}
\definecolor{aThree}{HTML}{69B5B3}
\definecolor{aFour}{HTML}{347788}
\definecolor{aFive}{HTML}{16394F}
\hypersetup{colorlinks,linkcolor=link,urlcolor=link,filecolor=link,
 pdftitle={A mixed scalar bootstrap certificate in three dimensions},
 pdfsubject={3D Ising CFT, block N4}}
\setlength{\parskip}{5pt plus 1pt minus 1pt}
\setlength{\parindent}{0pt}
\setlength{\emergencystretch}{3em}
\linespread{1.045}
\raggedbottom
\widowpenalty=9000
\clubpenalty=9000
\displaywidowpenalty=9000
\setlength{\abovedisplayskip}{6pt plus 2pt minus 2pt}
\setlength{\belowdisplayskip}{6pt plus 2pt minus 2pt}
\setlength{\abovedisplayshortskip}{2pt plus 2pt minus 1pt}
\setlength{\belowdisplayshortskip}{4pt plus 2pt minus 2pt}
\pagestyle{fancy}
\fancyhf{}
\fancyhead[L]{\footnotesize\sffamily\color{label} 3D ISING CFT\hspace{1em}\textbar\hspace{1em}BLOCK N4}
\fancyhead[R]{\footnotesize\sffamily\color{label}Mixed scalar bootstrap}
\fancyfoot[L]{\footnotesize\sffamily\color{label}Certified numerics\hspace{.7em}/\hspace{.7em}Physics Commons}
\fancyfoot[R]{\sffamily\color{navy}\thepage}
\renewcommand{\headrulewidth}{.4pt}
\renewcommand{\headrule}{\hbox to\headwidth{\color{line}\leaders\hrule height \headrulewidth\hfill}}
\newsavebox{\eqpanel}
\newcommand{\fm}[1]{%
  \sbox{\eqpanel}{$\displaystyle #1$}%
  \ifdim\wd\eqpanel>0.93\linewidth
  \resizebox{.93\linewidth}{!}{\usebox{\eqpanel}}%
  \else\usebox{\eqpanel}\fi}
\newcommand{\status}[1]{\textcolor{label}{\sffamily\bfseries\small #1}}
\newcommand{\parthead}[1]{\section{\texorpdfstring{\color{navy}\sffamily #1}{#1}}}
\newcommand{\subhead}[1]{\bigskip\par{\bfseries\large\sffamily\color{navy}#1}\par\nobreak}
\begin{document}
\color{body}
"""
TITLE=r"""
\vspace*{0.6em}
{\sffamily\small\bfseries\color{label}CONFORMAL FIELD THEORY \hspace{.4em}/\hspace{.4em} TRACK 2\par}
\vspace{.2em}
{\fontsize{24pt}{28pt}\selectfont\color{navy} A mixed scalar bootstrap certificate\\in three dimensions\par}
\vspace{.4em}
"""
INLINE=re.compile(r'\$[^$]+\$|`[^`]+`|\[[^\]]+\]\([^)]+\)|\*\*[^*]+\*\*|\*[^*]+\*')


def literal(s):
    return re.sub(r'([&%#_{}])',r'\\\1',s).replace('§',r'\S{}').replace('–','--')


def inline(s):
    # Only the deliberately limited Markdown vocabulary used by the notes.
    out=[]
    i=0
    for tok in INLINE.finditer(s):
        out.append(literal(s[i:tok.start()]))
        x=tok[0]
        if x.startswith('$'):
            out.append(x)
        elif x.startswith('`'):
            st=literal(x[1:-1]).replace('--','-{}-')
            if len(x)>40:st=st.replace(r'\_',r'\_\allowbreak{}')
            out.append(r'{\small\ttfamily '+st+'}')
        elif x.startswith('['):
            title,url=x[1:-1].split('](')
            out.append(r'\href{'+url+'}{'+literal(title)+'}')
        elif x.startswith('**'):
            group=x[2:-2]
            if tok.start()==0 and group.endswith('.'):
                out.append(r'\status{'+literal(group)+'}')
            else:
                out.append(r'\textbf{'+literal(group)+'}')
        else:
            out.append(r'\emph{'+literal(x[1:-1])+'}')
        i=tok.end()
    out.append(literal(s[i:]))
    return ''.join(out)


def formula(raw):
    tag=re.search(r'\\tag\{([0-9]+)\}',raw)
    x=re.sub(r'\\tag\{[0-9]+\}','',raw).strip()
    x=re.sub(r'(\\begin\{aligned\}\s*)\[',r'\1{}[',x)
    # Split the long crossing equation across two lines.
    if tag and tag[1]=='4':
        x=r'\begin{aligned}'+x.replace('0=','0&=').replace(
            r'+\sum_{\rm other\ even}',r'\\ &\quad+\sum_{\rm other\ even}')+r'\end{aligned}'
    endtag='' if tag is None else r'\tag{'+tag[1]+'}'
    return r'\[\fm{'+x+'}'+endtag+r'\]'


def body(text):
    lines=iter(text.splitlines())
    out=[]
    in_list=False
    def close():
        nonlocal in_list
        if in_list:out.append(r'\end{itemize}')
        in_list=False
    for raw in lines:
        row=raw.strip()
        if row=='$$':
            parts=[]
            for sub in lines:
                if sub.strip()=='$$':break
                parts.append(sub)
            out.append(formula('\n'.join(parts)))
        elif row.startswith('```'):
            close()
            out.append(r'\par\noindent\begin{minipage}{\linewidth}\small\begin{verbatim}')
            for sub in lines:
                if sub.startswith('```'):break
                out.append(sub)
            out.append(r'\end{verbatim}')
            out.append(r'\end{minipage}\par\medskip')
        elif row.startswith('### '):
            close()
            out.append(r'\subhead{'+inline(row[4:])+'}')
        elif row.startswith('## '):
            close()
            head=re.sub(r'^## \d+\.\s+','',row)
            out.append(r'\parthead{'+inline(head)+'}')
        elif row.startswith('* '):
            if not in_list:
                in_list=True
                out.append(r'\begin{itemize}\setlength{\itemsep}{3pt}\setlength{\parskip}{2pt}')
            out.append(r'\item '+inline(row[2:]))
        elif row.startswith('# '):
            continue
        elif not row:
            out.append('')
        else:
            close()
            out.append(inline(row))
    close()
    # Keep each table title with the first array below it.
    s='\n'.join(out)
    return re.sub(r'(\\subhead\{[^\n]+\}\s*\\\[\\fm\{\\begin\{array\}.*?\\end\{array\}\}\\\])',
                  r'\\par\\noindent\\begin{minipage}{\\linewidth}\1\\end{minipage}\\par',s,flags=re.S)


def decimal(i):
    return format(Decimal(i)/Decimal(verify.D),'f')


def color(order):
    return ['aOne','aTwo','aThree','aFour','aFive'][sum(order>c for c in [15,19,27,37])]


def cells(data):
    # Merge adjacent rectangles of the same shade, for a compact picture.
    rect=[]
    for a,b,c,d,_,using,_ in data['cells']:
        if not using:continue
        z=color(max(data['tiles'][x]['L'] for x in using))
        if rect and (a,b,c,z)==(rect[-1][0],rect[-1][1],rect[-1][3],rect[-1][4]):
            rect[-1][3]=d
        else:
            rect.append([a,b,c,d,z])
    rect.sort(key=lambda a:(a[2],a[3],a[4],a[0]))
    out=[]
    for a,b,c,d,z in rect:
        if out and (a,c,d,z)==(out[-1][1],out[-1][2],out[-1][3],out[-1][4]):
            out[-1][1]=b
        else:
            out.append([a,b,c,d,z])
    return out


def panel(label,limits,data,rects):
    a,b,c,d=limits
    def X(q):return 2+137*(q-a)/(b-a)
    def Y(q):return 17+95*(q-c)/(d-c)
    def block(x,y,w,h,fill):
        return r'\put(%.4f,%.4f){\color{%s}\rule{%.4fpt}{%.4fpt}}'%(x,y,fill,w,h)
    def text(x,y,where,t):
        return r'\put(%.3f,%.3f){\makebox(0,0)[%s]{%s}}'%(x,y,where,t)
    out=[r'\begin{picture}(141,151)']
    # Minuscule overlaps suppress hairlines in PDF viewers.
    for p,q,r,s,z in rects:
        x0,x1,y0,y1=max(p,a),min(q,b),max(c,r),min(d,s)
        if x0<x1 and y0<y1:
            out.append(block(X(x0),Y(y0),X(x1)-X(x0)+.025,Y(y1)-Y(y0)+.025,z))
    out.extend([block(2,y,137,.35,'navy') for y in [17,112]])
    out.extend([block(x,17,.35,95,'navy') for x in [2,139]])
    x,y=data['reference']
    for w,h in [(7,1.5),(1.5,7)]:
        out.append(block(X(x)-w/2,Y(y)-h/2,w,h,'ref'))
    out.append(text(2,141,'l',r'{\small\sffamily\bfseries\color{navy}'+label+'}'))
    out.append(text(2,124,'l',r'{\scriptsize\color{label} $e\in['+decimal(c)+','+decimal(d)+']$}'))
    out.append(text(2,7,'l',r'{\scriptsize $'+decimal(a)+'$}'))
    out.append(text(139,7,'r',r'{\scriptsize $'+decimal(b)+'$}'))
    out.append(text(70,7,'c',r'{\scriptsize $s$}'))
    out.append(r'\end{picture}')
    return '\n'.join(out)


def picture():
    data=make_map.records()
    rects=cells(data)
    # Tick values chosen to keep the printed last view easy to read.
    s,S,e,E=data['inner']
    dx=S-s
    dy=E-e
    def rounded(i,unit):
        return (i//unit)*unit
    sw=max(100,10**(len(str(dx))-1))
    ew=max(1000,10**(len(str(dy))-1))
    close=(rounded(s-2*dx,sw),rounded(S+2*dx+sw,sw),rounded(e-2*dy,ew),rounded(E+2*dy+ew,ew))
    views=[('Starting box',data['limits']),('Near the island',(516000000,521000000,1390000000,1440000000)),('Final enclosure',close)]
    parts=[r'\subhead{The exclusion map at three scales}',r'{\setlength{\unitlength}{1pt}\noindent']
    parts.append('\\hfill%\n'.join(panel(n,b,data,rects) for n,b in views))
    parts.append(r'}\par')
    legend=[('aOne','11--15'),('aTwo','17--19'),('aThree','21--27'),('aFour','33--37'),('aFive','39 and up')]
    parts.append(r'{\footnotesize\sffamily\color{label} Order $L$\quad '+r'\quad '.join(
        r'{\color{'+z+r'}\rule{10pt}{6pt}} '+name for z,name in legend if z in {r[-1] for r in rects})+r'\par}')
    parts.append(r"""{\small\status{Numerical illustration.} Each shade gives the largest derivative order in one sufficient
set of functionals for a cell. Darker shades correspond to higher orders.
The red cross marks the reference dimensions. The last panel shows the remaining
rectangle in white. Each panel uses its own horizontal and vertical scales.
The exact cover is checked with rational endpoints.\par}""")
    return '\n'.join(parts)


def clipped(controls,ratio):
    # Numerical figure only. Slice the joint half-spaces in projection mode.
    lo,hi=map(float,verify.RATIO)
    z=(2*ratio-lo-hi)/(hi-lo)
    poly=[(-1,-1),(1,-1),(1,1),(-1,1)]
    for c,a,b,d in controls:
        target=[]
        if not poly:break
        x,y=poly[-1]
        f=c+a*x+b*y+d*z
        for u,v in poly:
            g=c+a*u+b*v+d*z
            if f*g<0:target.append(((f*u-g*x)/(f-g),(f*v-g*y)/(f-g)))
            if g<=0:target.append((u,v))
            f,x,y=g,u,v
        poly=target
    if len(poly)<3:raise ValueError('choose interior ratios')
    return poly


def jointpic(filename):
    data=make_map.joint_bounds(filename)
    s,S,e,E=verify.INNER
    def center(a,b):
        return ((2*a-s-S)/(S-s),(2*b-e-E)/(E-e))
    outer=[center(x,y) for x,y in data['edges']]
    def point(x,y):
        return (2+135*(x+1)/2,18+97*(y+1)/2)
    def vertices(w):
        return ''.join('(%.4f,%.4f)'%point(x,y) for x,y in w)
    def panel(r):
        def txt(x,y,side,content):
            return r'\put(%s,%s){\makebox(0,0)[%s]{%s}}'%(x,y,side,content)
        z=[r'\begin{picture}(140,143)']
        if r is None:
            title=r'All ratios'
            z.append(r'{\color{aTwo}\polygon*'+vertices(outer)+'}')
            z.append(r'{\color{aFour}\linethickness{.65pt}\polygon'+vertices(outer)+'}')
            x,y=point(*center(518148806,1412625280))
            z.append(r'{\color{ref}\linethickness{1.3pt}\Line(%.3f,%.3f)(%.3f,%.3f)\Line(%.3f,%.3f)(%.3f,%.3f)}'%(x-3,y,x+3,y,x,y-3,x,y+3))
        else:
            title=r'$b/a='+str(r)+'$'
            chosen=clipped(data['strip'],r)
            z.append(r'{\color{soft}\polygon*'+vertices(outer)+'}')
            z.append(r'{\color{line}\linethickness{.4pt}\polygon'+vertices(outer)+'}')
            z.append(r'{\color{aFour}\polygon*'+vertices(chosen)+'}')
        z.append(r'{\color{navy}\linethickness{.5pt}\polygon(2,18)(137,18)(137,115)(2,115)}')
        z.append(txt(69.5,130,'c',r'\small\bfseries\sffamily\color{navy} '+title))
        z.append(txt(2,8,'l',r'\scriptsize $'+decimal(s)+'$'))
        z.append(txt(137,8,'r',r'\scriptsize $'+decimal(S)+'$'))
        z.append(txt(69.5,8,'c',r'\scriptsize $s$'))
        z.append(r'\end{picture}')
        return '%\n'.join(z)
    out=[r'\par\noindent\begin{minipage}{\linewidth}',r'{\setlength{\unitlength}{1pt}\noindent']
    out.append('\\hfill%\n'.join(panel(r) for r in [None,1.45686,1.45691]))
    out.append(r'}\par')
    out.append(r'{\small\status{Numerical illustration.} Projection of the joint inequalities onto the dimension plane. The red cross marks the reference dimensions. The two darker slices fix the ratio as indicated. All axes use the same scales, with $s$ horizontal and $'+decimal(e)+r'\le e\le '+decimal(E)+r'$ increasing upwards. Only the enclosing inequalities are certified.\par}')
    out.append(r'\end{minipage}\par\medskip')
    return '\n'.join(out)


def build():
    notes=(HERE/'NOTES.md').read_text()
    paragraph,rest=notes.split('\n',1)
    short,other=rest.split('## 1.',1)
    full=body('## 1.'+other)
    poly=HERE/'projection'/'polygon.json'
    if poly.exists():
        marker=r'\status{numerical (timing).}'
        if marker not in full:raise ValueError('projection placement')
        full=full.replace(marker,jointpic(poly)+'\n\n'+marker,1)
    return '\n'.join([PREAMBLE,TITLE,inline(paragraph),picture(),r'\vfill\subhead{Verification}',body(short),r'\clearpage',full,r'\end{document}'])


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--tex-only',action='store_true')
    ap.add_argument('--work',type=Path,default=HERE/'.tmp'/'paper')
    args=ap.parse_args()
    folder=args.work.resolve()
    folder.mkdir(parents=True,exist_ok=True)
    (folder/'NOTES.tex').write_text(build())
    if args.tex_only:return
    env=dict(os.environ)
    env.setdefault('XDG_CACHE_HOME',str(folder/'cache'))
    env.setdefault('TECTONIC_CACHE_DIR',str(folder/'cache'))
    env.setdefault('TMPDIR',str(folder))
    subprocess.run(['tectonic','--keep-logs','NOTES.tex'],cwd=folder,env=env,check=True)
    shutil.copyfile(folder/'NOTES.pdf',HERE/'NOTES.pdf')
    print('Wrote NOTES.pdf',flush=True)


if __name__=='__main__':main()
