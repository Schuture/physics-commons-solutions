"""Prepare companion editorial edits without touching files/paper.
First run export.py --integrate. Source line edits refer to 02918cbc."""
from pathlib import Path
from difflib import unified_diff
root=Path(__file__).resolve().parents[2]
paper=root/'files/paper'
dest=root/'.tmp/proof-paper'
out=root/'submission'/'replacements'
documents={}
def lines(name):
    if name not in documents:
        documents[name]=(paper/name).read_text().splitlines(keepends=True)
    return documents[name]
def change(name,i,old,new):
    doc=lines(name)
    assert doc[i-1].count(old)==1,(name,i,doc[i-1][:100])
    doc[i-1]=doc[i-1].replace(old,new)
def line(name,i,prefix,new):
    doc=lines(name)
    assert doc[i-1].startswith(prefix),(name,i,doc[i-1][:100])
    doc[i-1]=new+'\n'

main='main.tex'
change(main,22,'Below the curve a click pattern reveals extensive information about the circuit.',r'''The limiting mutual information per mode between the circuit and the mask is positive precisely below this curve.''')
change(main,64,'Selecting an unchanged entry from a short circuit-independent list then fails.',r'''An unchanged selection from a circuit-independent list below the information rate then fails in total variation. This is a statistical restriction on list selection.''')
change(main,67,'The informative-branch constants and size switch are existential.',r'''The joint choice of informative-branch algorithm constants and size switch is existential.''')
change(main,134,r'Its complement $\beta>1$ is the informative branch.',r'''The informative branch $\beta>1$ is equivalently $\alpha<\alpha_c(\nu)=4/(3+\sqrt{9+8\nu})$. The boundary concerns statistical information. The sampling theorem applies on both sides.''')
change(main,226,'Its expectation is the mutual information per mode.',r'''The expectation of the left side is the mutual information per mode. Proposition~\ref{prop:w5sector} also gives the information limit conditional on prescribed even totals with $n/m\to\rho$.''')
change(main,228,'Rotating the unread modes makes these two increments functions of the same scalar, the squared conditional mean per unread mode.',r'''At interior differentiability points, rotation of the unread modes and an independent conditional copy identify the two limiting increments from the same scalar, the squared conditional mean per unread mode. This calculation only uses heterodyne outcomes on sites disjoint from the threshold measurements.''')
change(main,243,'From this line a fixed number of nonlinear updates gives a starting field, called the pilot.',r'''Use the real positive eigenline of the corresponding antilinear map. For any sufficiently small fixed fitting tolerance take $f$ sufficiently close to one and then a sufficiently large fixed number of nonlinear updates. This gives a starting field, called the pilot, up to an overall sign.''')
line(main,245,'The inverse estimates',r'''The inverse estimates of \hyperref[lem:F7]{F7}--\hyperref[lem:F11]{F11} in Appendix~\ref{app:field} control small-set perturbations. F9 fixes the compression error before the sparse fraction and the exceptional exponent. It uses a reference completion at a prescribed feasible record. F10 transfers the bound to all qualifying fields at a typical observed circuit and mask. For a suitable fixed pilot, F12 gives conditional failure at most $Ce^{-c\sqrt m}$ outside Haar probability $Ce^{-cm}$, for sufficiently large $m$. Damped Newton iteration gives polynomially many bits on internal readings as in Appendix~\ref{sec:data}. Lemma~\ref{lem:F14} adjusts $v$ along a local branch on a polynomial grid, giving the $O(1/m)$ mismatch required in \eqref{eq:align}.''')
change(main,252,'In the input frame, the real and imaginary active parts',r'''At a sufficiently typical root near the central tilt, the real and imaginary active parts''')
change(main,252,'Conditional on their images the remaining rotation has dimension $m-3$.',r'''Once these images are fixed the complementary rotation has dimension $m-3$. Haar completion is used in a reference integral. Appendix~\ref{app:transfer} accounts for the selection of the fit.''')
change(main,295,'At lower filling the mask itself selects a field.',r'''Below the information threshold the procedure fits a local field using the mask and the circuit.''')
for i,key,title,tail in [
(17,'app:info','Likelihood',r'$f,g$ are the bit and heterodyne fractions. F2 is a joint information law. F1 locates the scalar optimum $z$, giving $q=1-e^{-K\prime(z)}$ at full output.'.replace(r'K\prime(z)',"K'(z)")),
(19,'app:field','Inverse',r'$w$ is the scaled field. F9 uses a fixed compression accuracy and conditional Haar completion. F10 transfers the estimate to the observed pair.'),
(20,'app:edge','Initial direction',r'For the diagonal weight $W$, W6 gives the Haar edge. F4 gives a separated first squared singular value $\lambda_1$ under the true prefix law. Here $\lambda=\tanh r$ denotes squeezing.'),
(21,'app:pilot','Data-only pilot',r'Fix the prefix and depth for the desired tolerance. F3 uses disjoint auxiliary data in the proof. F12 amplifies success and gives internal bit bounds.'),
(22,'app:weights','Fit and windows',r'$A=w/\sqrt d$ and $M$ is the click response. Use three modes at typical roots. F14 varies $v$ near $a$ to align the empirical density $x$.')]:
    anchor=r'\ref{'+key+r'}'
    line('guide.tex',i,anchor,anchor+r' & \pageref{'+key+'} & '+title+' & '+tail+r'\\')
change('guide.tex',29,'Finite readings give the internal precision for both samplers.',r'''A coupling supplies high internal precision for a nearby circuit and a dyadic mean from finite readings.''')
change('app_transfer.tex',372,'on any readings of the model','on all sufficiently accurate internal readings of the model as in Appendix~\\ref{sec:data}')
change('app_context.tex',40,'F1 proves the sign and uniqueness results.',r'''F1 proves the sign of the information rate and uniqueness of the maximizing $z$ at fixed physical parameters. The number and positions of the plotted level crossings in $\alpha$ are numerical.''')
st='app_status.tex'
change(st,14,'On the informative side,',r'''On the informative side, the joint choice of''')
change(st,14,'are existential.','is existential.')
lines(st)[13]+=r'''
F2 has a separate quantitative bound on the mean absolute error per mode, and Proposition~\ref{prop:w5sector} treats prescribed positive-density totals. F7 uses qualitative strong convergence for fixed continuous profiles. F9 fixes the requested error before its exponential rate, as required by Appendix~\ref{sec:seven}. A normalized matched frame in Appendix~\ref{app:weights} requires sufficiently typical roots or explicit nondegeneracy tests. Even a nonzero regular root can have missing directions. These refinements give no effective common size switch.

'''
line(st,37,'F1, F2 &',r'''F1, F2 & Scalar crossing, likelihood surface and prescribed totals & F1 has explicit polynomial sign tables. F2 uses conditional copies, concentration and the initial curve. The finite-grid estimate uses the Husimi Fourier bound.\\''')
line(st,38,'F3--F6, F13 &',r'''F3--F6, F13 & Interlaced histories, spectral initialization, residual and sign & Regression in a positive channel, continuation of observable moments, the spectral tilt and comparison on unread sites.\\''')
line(st,39,'F7--F12, F14 &',r'''F7--F12, F14 & Conditional stability, amplification and alignment & GOE norm convergence and rank bounds, augmented compressions, volume transfer, neighborhood estimates and the full count derivative.\\''')

if __name__=='__main__':
    assert (dest/'app_info.tex').is_file(), 'run export.py --integrate first'
    patch=[]
    for name,body in documents.items():
        new=''.join(body)
        (dest/name).write_text(new)
        patch.extend(unified_diff((paper/name).read_text().splitlines(keepends=True),
                                  new.splitlines(keepends=True),'a/'+name,'b/'+name,n=1))
    (out/'editorial.patch').write_text(''.join(patch))
    print('edited in local build tree:',', '.join(documents))
