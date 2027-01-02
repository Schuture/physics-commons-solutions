"""Extract Section 2 verbatim into a self-contained short note."""
from pathlib import Path

dest = Path(__file__).resolve().parents[1]
s = (dest/'writeup.tex').read_text()
preamble = s[:s.index(r'\makeatletter')]
preamble = preamble.replace('margin=25mm', 'hmargin=25mm,vmargin=22mm')
gap = s.split('%<*gap>\n')[1].split('%</gap>')[0]
gap = gap.replace('\\subsection{An optical variance bound}\n','')
intro = r'''\title{A spectral gap for local sampling of threshold records\\of squeezed vacua}
\author{}
\date{}
\begin{document}
\maketitle
\begin{abstract}
Threshold detectors distinguish empty from occupied optical modes.
For an arbitrary passive interferometer with undisplaced squeezed inputs,
a reversible update changing at most two reported bits has spectral gap
at least $1/(17m\cosh^2 r)$, where $m$ counts the reported modes and
$r$ bounds the squeezing. The order in both parameters is attained up to
absolute constants when $m\ge\max(2,\lfloor1+\sinh^2 r\rfloor)$ and $r>0$,
allowing the active count to vary. The proof uses a norm-preserving
photon subtraction on a space of functions and a number inequality
in the vacuum coordinates.
\end{abstract}

Let a mask record exactly those observed modes with occupation at least one.
The chain below uses the probabilities of adjacent masks and of one intermediate
mask. The result concerns the exact kernel and carries no guarantee on the cost
of computing these probabilities or preparing a suitable starting law.
A passive unitary acts on each photon sector by its symmetric tensor power.
The labels S1 and F12 distinguish this statement within the longer argument.

'''
(dest/'local_gap.tex').write_text(preamble+intro+gap+'\\end{document}\n')
