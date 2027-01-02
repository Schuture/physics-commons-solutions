"""Apply all W6 changes to a NEW scratch copy of the supplied paper.
Only the marked insertions of writeup.tex go into the manuscript.
Run this script at the workspace root. No network access.
"""
from pathlib import Path
import re
import shutil
import tempfile

root = Path.cwd()
source = root/'files/paper'
work = root/'.tmp'
doc = (Path(__file__).resolve().parents[1]/'writeup.tex').read_text()
assert '02918cbcb583369370a82a27917655de3cadcb40' in (root/'files/PROVENANCE.txt').read_text()
work.mkdir(exist_ok=True)
target = Path(tempfile.mkdtemp(dir=work,prefix='integrated-'))/'paper'
shutil.copytree(source,target,ignore=shutil.ignore_patterns('main.pdf'))
edits = {}

def block(name):
    start,end = '%<*'+name+'>\n','%</'+name+'>'
    assert doc.count(start)==doc.count(end)==1
    return doc.split(start)[1].split(end)[0].strip()

def put(file,lo,hi,replacement):
    edits.setdefault(file,[]).append((lo,hi,replacement))

def sub(file,line,old,new):
    x = (source/file).read_text().splitlines()[line-1]
    assert x.count(old)==1,(file,line)
    put(file,line,line,x.replace(old,new))

a = 'main.tex'
# 1--9. Abstract, comparison, introduction, status, corollary, and scope.
sub(a,22,'The sampler also retains the photon total. It uses the active count and logarithmically many fractional bits of the mean occupation and each circuit component.',
    r'The sampler also retains the photon total. It uses the active count and logarithmically many fractional bits of the mean occupation and each circuit component. We can instead prescribe any even total within bounded distance of a fixed positive photon density times $m$ and sample its conditional click law.')
sub(a,51,'Polynomial bit cost for any fixed inverse powers.',
    r'Polynomial bit cost for fixed inverse powers, also at prescribed linear totals (Corollary~\ref{cor:fixed}).')
sub(a,64,'Selecting an unchanged entry from a short circuit-independent list then fails.',
    r'Selecting an unchanged mask from a circuit-independent list then fails below the information rate per mode (Proposition~\ref{thm:transition}).')
sub(a,67,'Three finite lemmas were checked in Lean.',
    r'Lean checks cover selected signs, normalization, conditioning, optical integrals, local updates and selection.')
put(a,176,176,'\n'+r'\subsection{Prescribing a photon total}'+'\n'+block('fixed-statement')+'\n')
sub(a,215,'preserving the conditional law at a fixed total.',
    r'preserving the conditional law at a fixed total (Sec.~\ref{sec:fixed-total}).')
put(a,226,226,r'''Its expectation is the mutual information per mode. The rate is zero for $\beta\le1$ and strictly positive for $\beta>1$. Proposition~\ref{thm:transition} gives an operational meaning to this rate for one class of algorithms. A list is independent of the circuit, its entries may be correlated, and the selector may use the circuit but must return a listed entry unchanged. For fixed $0<b<\mathcal I$, expected length at most $e^{m(\mathcal I-b)}$ forces TV to tend to one in Haar probability. For any fixed $b>0$ and unrestricted computation, $\lceil e^{m(\mathcal I+b)}\rceil$ proposals suffice for vanishing TV. The same exponents apply to the joint output and the prescribed sector of Corollary~\ref{cor:fixed}. Our local updates change masks and need no such list.''')
sub(a,284,'This conditional update is reversible. S1 gives a gap of order at least $1/m$ at bounded squeezing by transferring the number gap above the optical vacuum to a variance inequality for the bits.',
    r'''For any passive unitary and undisplaced squeezed vacua of possibly unequal strengths at most $r$, this kernel on the support is reversible and positive semidefinite, with gap at least $1/[17m(1+\sinh^2 r)]$ (Theorem~\ref{thm:gap}, S1). Here $m$ counts measured modes, and further modes may be unread. The proof transfers the optical number gap to a variance inequality for the bits. Conditioning on a photon total can disconnect this chain.''')
sub(a,299,'It assumes the active count and mean data.',
    r'The joint sampler assumes the active count and mean data. For a prescribed sector the two counts suffice as physical data in addition to circuit readings at the precision of Corollary~\ref{cor:fixed}. The local gap theorem needs no Haar assumption, but it gives no efficient rule to evaluate the ideal weights on every circuit.')
# 10--15. Appendices A, D, E and Q.
put('app_closed.tex',23,23,'\n'+block('fixed-proof')+'\n')
put('app_sampling.tex',20,46,block('gap'))
sub('app_sampling.tex',55,'^l$.',r"^l$. The same bound holds with $G'_r$ from \eqref{eq:nbhd}.")
put('app_sampling.tex',88,88,r"Use the common rational $G=17(1+v_0)/2$ for the constants $G'_r$ in S1 and S3, since every path mean is at most $v_0$. Require the sum")
put('app_info.tex',164,167,block('transition'))
sub('app_context.tex',16,r'The list estimate in Appendix~\ref{app:info} allows dependence among entries but requires returning one entry unchanged.',
    r'Proposition~\ref{thm:transition} restricts selection from a circuit-independent list. Dependence among entries is allowed. The output must be an unchanged listed entry. Edits require a separate bound on an enlarged list. The proposition gives no general computational lower bound.')
# 16--18. Guide entries.
put('guide.tex',12,12,r'\ref{app:closed} & \pageref{app:closed} & Sectors & C1 gives the law of $n=2N$ and $h=|S|$. Sec.~\ref{sec:fixed-total} treats a prescribed total. Two copies have spin $J$. Containment $T$ averages $L$ given a plane $W$.\\')
put('guide.tex',15,15,r'\ref{app:sampling} & \pageref{app:sampling} & First sampler & Finite tests choose rejection, continuation or enumeration. Both samplers use the circuit-uniform gap S1 and perturbation bound S3.\\')
put('guide.tex',17,17,r"\ref{app:info} & \pageref{app:info} & Likelihood & $f,g$ are threshold and heterodyne fractions. At full threshold readout $q=1-e^{-K'(z)}$ at the maximizer. Proposition~\ref{thm:transition} treats selection from lists.\\")
# 19--21. Status text and table rows.
put('app_status.tex',9,9,r'''Three checks in the earlier Lean file use Mathlib. The lemma \texttt{Threshold.fiber} gives the normalization inequality of S3, including the zero-weight case. The lemmas \texttt{Threshold.factor} and \texttt{Threshold.endRow} give the reference polynomial factorization and the cross-multiplied negative bound at the analytic end of W8. Eight further Mathlib proofs in \texttt{W6.lean} cover finite inequalities for conditioning and capped TV, the posterior variance and positivity calculations, a norm comparison, a weighted list inequality and the two one-mode integrals for photon subtraction and lowering. The optical reductions, asymptotics, translation to intervals and arithmetic implementation lie outside these formal checks.''')
put('app_status.tex',36,37,r'''S1--S3, P3 & Circuit-uniform local gap, perturbation and excursions & Optical number gap, photon subtraction isometry, reversal and comparison.\\
F1, F2 and Proposition~\ref{thm:transition} & Scalar crossing, likelihood surface and list exponents & Computer-assisted F1 signs. F2 uses projection and concentration. Selection uses F2, with S1 for prescribed totals.\\''')
sub('app_status.tex',46,r'and~\ref{prop:access} & Joint sampling, degrees, logarithmic readings and compact sets',
    r'and~\ref{prop:access}, Corollary~\ref{cor:fixed} & Joint and prescribed totals, degrees, readings and compact sets')
assert sum(map(len,edits.values()))==21
for file,changes in edits.items():
    path = target/file
    lines = path.read_text().splitlines()
    for lo,hi,rep in sorted(changes,reverse=True):
        if lo==hi and lo in (176,23):
            assert not lines[lo-1].strip()
        lines[lo-1:hi] = [rep]
    path.write_text('\n'.join(lines)+'\n')
labels = re.findall(r'\\label\{([^}]+)\}', '\n'.join(p.read_text() for p in target.glob('*.tex')))
for name in ('fixed-statement','fixed-proof','gap','transition'):
    for label in re.findall(r'\\label\{([^}]+)\}',block(name)):
        assert labels.count(label)==1, label
print(target)
