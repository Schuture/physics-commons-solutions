#!/usr/bin/env python3
"""Build a review copy in a new directory under .tmp, never edit the inputs.
Run in the W2 run root with the original 02918cb paper and submission present.
"""
from pathlib import Path
import argparse
import collections
import re
import shutil

ap = argparse.ArgumentParser()
ap.add_argument("--name", default="w2-paper", help="new leaf name under .tmp")
args = ap.parse_args()
if not re.fullmatch(r"[a-zA-Z0-9_-]+",args.name):
    ap.error("use a single filename without dots")
src = Path("files/paper")
dst = Path(".tmp")/args.name
dst.mkdir(exist_ok=False,parents=True)
writeup = Path("submission/writeup.tex").read_text()
for file in list(src.glob("*.tex"))+list(src.glob("*.bib")):
    shutil.copyfile(file,dst/file.name)
shutil.copytree(src/"figs",dst/"figs")
def unit(name):
    body = writeup.split("% BEGIN "+name+"\n")[1].split("% END "+name+"\n")[0]
    # REVTeX uses run-in paragraphs. Use unnumbered paragraph headings.
    return body.rstrip().replace(r"\paragraph{",r"\paragraph*{")+"\n"
def read(name):
    return (src/name).read_text()
def save(name,text):
    (dst/name).write_text(text)
def change(lines,n,old,new):
    if old not in lines[n-1]:
        raise ValueError((n,old))
    lines[n-1]=lines[n-1].replace(old,new,1)
def save_lines(name,lines):
    save(name,"\n".join(lines)+"\n")

# M and N retain all old identifiers.
save("app_rect.tex",unit("M"))
save("app_cost.tex",unit("N"))

# D keeps the original optical gap, perturbation and rejection statements.
old = read("app_sampling.tex")
prefix = old.split("\n")[0]+r"\label{sec:w2closed}"+"\n"
s1 = old[old.index(r"\subsection{An optical variance bound}"):old.index("% TODO(review): Check the per-size test")]
new = unit("D")
a = new.index(r"\subsection{Reference and projected")
b = new.index(r"\subsection{The finite spin bounds")
save("app_sampling.tex",prefix+"\n"+new[a:b]+s1+new[b:])

# Keep subsequent appendix letters stable.
work = unit("WORK").replace(r"\subsection{",r"\subsubsection{")
work = work.replace(r"\section{",r"\subsection{")
save("app_access.tex",unit("P")+"\n"+work)
m = read("main.tex").splitlines()
change(m,22,"Below the curve",r"On this closed branch the bit cost can also be polynomial jointly in $m$ and both reciprocal tolerances, including arbitrary dyadic precision with its encoding cost. Below the curve")
change(m,22,"through harmonics of logarithmic degree.",r"through harmonics of logarithmic degree. Each signed Gaussian contraction can be performed with five scalar markers.")
change(m,51,r"Polynomial bit cost for any fixed inverse powers.",r"Polynomial for prescribed inverse powers, jointly polynomial in both reciprocals and $m$ on the closed branch, plus encoding cost.")
change(m,67,r"The informative-branch constants and size switch are existential.",r"The informative stability margins and size switch are existential. Appendix~\ref{sec:data} separates them from the explicit precision and loop bounds.")
change(m,93,r"Include integer parts in the encoding.",r"Include integer parts, with ordinary unpadded encodings, and write $L_{\rm enc}$ for the two tolerance lengths combined. In the appendices $a_{\rm acc}$ denotes the tolerance exponent $a$ of the main theorem.")
change(m,120,r"Both $\epsilon$",r"The closed-branch improvement below allows unrestricted dyadic tolerances. In the all-points theorem both $\epsilon$")
replace_degree = r"""In \eqref{eq:closed} for fixed tolerances and every fixed $0<\tau_0<\epsilon\delta/20$, eventually at most $\lceil2m\log(1/\tau_0)\rceil$ online containment series suffice, with a common bit exponent. Apart from tolerance reading and data acquisition, arithmetic and bit degrees in $m$ for inverse powers can be taken $O(1+a)$ in \eqref{eq:closed} and $O((1+a)(1+1/\xi))$ in \eqref{eq:strip}. With the growing-degree tests and exponential-moment fallback, a single program on \eqref{eq:strip} satisfies \eqref{eq:main} at unrestricted dyadic tolerances in time polynomial in $m,1/\epsilon,1/\delta,L_{\rm enc}$. The polynomial may depend on the compact set and strip bounds.

At each fixed strict informative point the degree can be taken $O_{\alpha,\nu}(1+a)$. On each promised domain the adaptive cost is bounded by
\begin{multline*}
 C_{\alpha,\nu,a,c}\left((m+1)/(\epsilon\delta)\right)^{C_{\alpha,\nu}}\\
 {}+O((1+L_{\rm enc})^2).
\end{multline*}
The finite program and size switch may depend on $a,c$. This gives no unrestricted accuracy guarantee there."""
m[136] = replace_degree
m[137:140] = ["","",""]
change(m,153,"in the worst case.",r"in the worst case when the schedule itself supplies no information about the mean. Under this same truncation model, for the mean bound of \eqref{eq:main} with $\epsilon\delta\le\gamma_0<1/2$ and fixed $\gamma_0$, the accuracy term $\log_2(1/(\epsilon\delta))$ in the first bound of \eqref{eq:digit-bounds} is also necessary up to an additive constant, even for mask-only output. See Lemma~\ref{lem:w2mean}.")
change(m,169,"Fixed accuracy overhead and $O(b+1)$ terms and working bits with sufficiently large constants bound the propagated input and factorial tail errors.",r"A fixed number of extra fractional places in the input suffices. The cost of conversion belongs to the internal arithmetic budget unless included by the provider.")
change(m,209,r"in the band \eqref{eq:strip}.",r"in the band \eqref{eq:strip}. Lemmas~\ref{lem:w2grow} and~\ref{lem:w2strip} give a growing-degree version from the positive rectangular expansion and finite plane tests.")
change(m,212,r"At fixed accuracy",r"On \eqref{eq:closed}, at fixed accuracy")
change(m,215,"A finite enumeration covers small sizes at which neither test passes.",r"The finite test adapts the degree and the plane-ratio bounds. If no plan passes, an exponential-moment cutoff makes full enumeration sufficient, with cost $\exp(O(m+\log(1/(\epsilon\delta))))$.")
change(m,263,r"Scalar markers and Gaussian determinant identities evaluate the contracted expression directly.",r"With the signed quadratic exponentials left intact, each product needs just eight scalar markers. The degree array in \eqref{eq:w2extract} has $O((d_0+1)^6(m+1)^2)$ slots per entry. Merging degrees by \eqref{eq:w2five} reduces this to five markers and $O((d_0+1)^4(m+1))$ slots. W11b gives quadratic working precision for these contractions.")
change(m,299,r"The construction gives neither a practical finite-size cost estimate nor one polynomial of absolute degree in $m,1/\epsilon,1/\delta$.",r"The cost bounds are worst-case upper bounds with large exponents. A single joint polynomial in mode count and reciprocal tolerances, plus encoding cost, follows on \eqref{eq:strip}. The all-points theorem retains its prescribed inverse powers. The band example in Appendix~\ref{sec:w2limit} explains a limitation of the informative implementation.")
save_lines("main.tex",m)

g = read("guide.tex").splitlines()
change(g,15,"Finite tests choose between capped rejection, a path of means and enumeration. S1 and S3 also enter the second sampler.",r"Finite tests, S1 and S3. D1--D2 use M for growing degrees on \eqref{eq:strip}. D3 gives effective bounds.")
change(g,25,"Rectangular operators connect counts $r,s$. W9 controls the count difference first, then the harmonic degree.",r"W9 first controls $|r-s|$, then the harmonic degree $i+j$. The flat estimate also enters D1.")
change(g,26,"W11 contracts the retained terms with finite precision. The same error budget covers all retained totals.",r"W11 uses eight markers, reducible to five, and sums signed products up to $k_0$ corrected sites. A common absolute error bound covers all totals.")
change(g,29,"Finite readings give the internal precision for both samplers.",r"Finite readings, program constants and costs. See Sections~\ref{sec:w2table} and~\ref{sec:w2constants}.")
save_lines("guide.tex",g)

s = read("app_status.tex").splitlines()
s[13] = r"""The informative stability tolerances, pilot depths, size switch and compact cover are existential. Given strict quantitative margins the W11 choices are explicit. Appendix~\ref{sec:data} lists the dependencies. For a fixed power promise the adaptive exponent in mode count and reciprocal tolerances can be chosen independently of that power, with a promise-dependent switch. On \eqref{eq:strip} finite tests give a single algorithm at unrestricted dyadic accuracy. D3 gives a computable upper degree from rational strip bounds using the C5 sign. The tests need no onset estimate."""
s[20] += r" Check also the fourth-order remainder and step width in D1--D2, and the factorial and conjugation conventions in \eqref{eq:w2extract}."
change(s,35,r"P1--P2, S4",r"P1--P2, S4, D1--D3")
change(s,35,r"Proved by finite matching and tail bounds, computer-assisted through C5 for the asymptotics.",r"Finite matching, positive trace bounds and tilted tails. Growing degrees use C4a, C4 and computer-assisted C5. D3 uses the strict C5 sign.")
change(s,45,r"Proved on $\mathcal O$ by rotation averages, a weighted norm bound and Gaussian contraction.",r"Rotation averages, Fischer norm and scalar marker contractions on $\mathcal O$. Prototype timings provide no proof input.")
change(s,46,r"Joint sampling, degrees, logarithmic readings and compact sets",r"Joint sampling, bit degrees, finite readings and compact sets")
change(s,46,r"Computer-assisted through C5, F1 and W8. Digit bounds proved analytically.",r"Closed strip through C5. Informative case through F1 and W8 with prescribed powers. Analytic digit bounds.")
save_lines("app_status.tex",s)

def labels(folder):
    return collections.Counter(key for file in folder.glob("*.tex")
                               for key in re.findall(r"\\label\{([^{}]+)\}",file.read_text()))
old_labels,new_labels = labels(src),labels(dst)
assert not (old_labels-new_labels), old_labels-new_labels
assert all(v == 1 for v in new_labels.values()),list(k for k,v in new_labels.items() if v>1)
print("Scratch tree", dst)
print("Original labels preserved",len(old_labels))
print("New labels", " ".join(sorted(new_labels.keys()-old_labels.keys())))

