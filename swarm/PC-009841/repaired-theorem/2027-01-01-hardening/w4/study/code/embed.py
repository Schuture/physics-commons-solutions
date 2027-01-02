"""Prepare a local, disposable REVTeX integration test for the specified paper revision."""
from pathlib import Path
import re, shutil, sys
assert __debug__
base=Path(__file__).resolve().parents[2]
paper=base/'files'/'paper'
source=Path(__file__).resolve().parents[1]/'writeup.tex'
output=base/'.tmp'/'w4-embedded'
output.mkdir(parents=True,exist_ok=True)
assert output.resolve()==output
for f in paper.iterdir():
    if f.is_file() and f.suffix in ('.tex','.bib','.bst','.sty','.cls','.bbl','.pdf') and f.name != 'main.pdf':
        shutil.copyfile(f,output/f.name)
(output/"figs").mkdir(exist_ok=True)
for f in (paper/"figs").glob("*.pdf"):
    shutil.copyfile(f,output/"figs"/f.name)
shutil.copyfile(source,output/source.name)
s=(paper/'app_sampling.tex').read_text().splitlines(keepends=True)
assert r'\label{thm:gap}' in s[21] and s[45].rstrip().endswith(r'\eop')
(output/'w4_shared_gap.tex').write_text(''.join(s[21:46]))
s=(paper/'appendix.tex').read_text()
old=['app_closed','app_rates','app_harmonics','app_sampling']
head=''.join(r'\input{'+stem+'}\n' for stem in old)
assert s.startswith(head)
(output/'appendix.tex').write_text('\\def\\WFourEmbedded{1}\n\\input{writeup}\n'+s[len(head):])
def labels(s):
    return set(re.findall(r'\\label\{([^}]+)\}',s))
before=labels(''.join((paper/(stem+'.tex')).read_text() for stem in old))
now=labels(source.read_text())
main=labels((paper/'main.tex').read_text())
assert not before-now,sorted(before-now)
print(len(before),'A-D labels all present. Additional labels beyond main and A-D:')
print(' '.join(sorted(now-main-before)))
print('Test copy',output.relative_to(base))

if '--front' in sys.argv:
    # Exact author-facing edits from groups 15 through 18. Affect only the test copy.
    def edit(name, edits):
        lines=(paper/name).read_text().splitlines(keepends=True)
        for lineno,old,new in edits:
            line=lines[lineno-1]
            assert line.count(old)==1,(name,lineno,old)
            lines[lineno-1]=line.replace(old,new)
        (output/name).write_text(''.join(lines))
    edit('main.tex',[
      (22,r'At and above $\alpha(3+\alpha\sinh^2 r)=2$, one determinant series per proposal suffices asymptotically at fixed accuracy.',
          r'At each fixed point on or above $\alpha(3+\alpha\sinh^2 r)=2$, one containment determinant series per proposal suffices for all sufficiently large sizes at fixed tolerances.'),
      (64,'A containment probability corrects for the actual circuit.',
          'At fixed accuracy and sufficiently large size a containment probability corrects for the actual circuit.'),
      (117,r'\end{equation}',r"""\end{equation}
For this extension fix the compact set, $C_0,\xi$ and the tolerance bounds before taking $m$ large. One closed-branch program and one polynomial suffice over the family. For bounded deviations of $k$ from $\alpha m$ the polynomial constants may also depend on the deviation bound."""),
      (182,'The desired correction','On feasible positive reference sectors the desired correction'),
      (200,'In a typical sector define','At the limiting central ratios define'),
      (204,'This coefficient vanishes',
           r'For a finite sector use the actual ratios in $\theta_m=1/C_m+1/(2A_m)-1/B_m$ of Appendix~\ref{sec:rates}. The limiting coefficient vanishes'),
      (206,'A direct second-moment estimate then loses the accuracy needed for sampling.',
           r'Even at fixed projected degree the squared residual has a positive leading coefficient on the critical scale, as shown in \eqref{eq:w4criticalgap}.'),
      (209,'finite matching of occupation polynomials (P0 and P1)',
           'finite matching and analytic inversion (P0 and P1a)'),
      (212,'At fixed accuracy and sufficiently large',
           r'At a fixed point of \eqref{eq:closed}, for fixed tolerances and sufficiently large'),
      (215,'a polynomially projected score.','a clipped polynomially projected score.'),
      (215,'using local mask updates at each step.',
           'using local mask updates with positive parts of the projected scores at each step.'),
      (215,'At the final mean draw the total conditionally on the mask.',
           'At the final mean draw the total from the estimated conditional law given the mask, with a fixed fallback at zero mass.'),
      (295,'At high filling a containment',r'On the closed branch a containment'),
      (295,'At lower filling the mask',r'On the informative branch the mask')
    ])
    edit('guide.tex',[
      (3,'The two sampling arguments share the fixed-number law and the local variance bound.',
          'Both arguments use the fixed-number law. The path of means in the first sampler and the local updates in the second use the same variance bound.'),
      (12,r'given a plane $W$',r'given $W=U^\dagger\C^S$'),
      (13,'C5 controls the global rate and C6 its quartic limit.',
           r'C5 controls the global rate. C6 uses the actual mismatch $\theta_m$ in the quartic limit.'),
      (14,'Projection onto low harmonics and tilting the plane law by $T$ bound the absolute error, including at criticality.',
          r'P0 and P1a control projection onto low harmonics. Tilting the plane law by $T$ bounds the absolute error at criticality.'),
      (15,'a path of means and enumeration.',
          'a path of means using positive parts, and enumeration.')
    ])
    edit('app_status.tex',[
      (5,'all positive.',r'all positive. Independent interpolation on a $51\times51$ rational grid and integer polynomial expansion agree coefficient by coefficient.'),
      (14,'at each size.', 'at each size. Its decisions use finite data without an asymptotic size threshold.'),
      (35,'Proved by finite matching and tail bounds, computer-assisted through C5 for the asymptotics.',
          'Matching and tails use C5 for asymptotics. C10 is elementary. S4 also uses S1 and S3.'),
      (46,'Computer-assisted through C5, F1 and W8. Digit bounds proved analytically.',
          'Closed asymptotics use C5. The other branch also uses F1 and W8. Digit bounds are analytic.')
    ])
    print('Applied front matter and guide/status edits to the test copy.')

