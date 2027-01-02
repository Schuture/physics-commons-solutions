#!/usr/bin/env python3
"""Apply the seven integration edits to a private, disposable copy.
The supplied paper input and the submission are read-only here.
"""
from pathlib import Path
import shutil
import tempfile
import argparse

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--paper',type=Path,default=Path('files/paper'))
    args=parser.parse_args()
    out_root=Path('.tmp/w3')
    out_root.mkdir(parents=True,exist_ok=True)
    dest=Path(tempfile.mkdtemp(dir=out_root,prefix='preview-'))
    shutil.copytree(args.paper,dest,dirs_exist_ok=True,ignore=shutil.ignore_patterns('main.pdf'))
    writeup=Path(__file__).parents[1]/'writeup.tex'
    shutil.copyfile(writeup,dest/'w3cert.tex')
    def change(file,line,start,end,replacement):
        path=dest/file
        lines=path.read_text(encoding='utf-8').splitlines(keepends=True)
        old=lines[line-1]
        i=old.index(start)
        j=old.index(end,i+len(start)) if end else len(old.rstrip('\n'))
        lines[line-1]=old[:i]+replacement+old[j:]
        path.write_text(''.join(lines),encoding='utf-8')
    # W8.1
    (dest/'app_cert.tex').write_text(
        '\\def\\WThreePaper{1}\n\\input{w3cert}\n\\let\\WThreePaper\\undefined\n',encoding='utf-8')
    # W8.2
    change('app_spin.tex',55,'The proof is given',None,
           r'The global proof is in Appendix~\ref{app:cert}. W8a and the implication from membership below are independent of the global interval calculation.')
    # W8.3
    change('main.tex',67,'W8 uses',' The informative-branch',
           'W8 uses an independent Arb interval calculation with an exact tiling audit and an analytic endpoint proof. A second calculation using MPFR endpoints checked the same formulas. Selected proof steps were checked in Lean.')
    # W8.4
    change('app_status.tex',7,'W8 combines',' Additional symbolic',
           r'W8 combines trial \eqref{eq:trial}, the identities of Appendix~\ref{sec:cancel} and two charts. The Arb certificate covers 33671 ordinary leaves and 132 derivative boxes, with no unresolved boxes. Exact rational audits check the coverage. A separate MPFR implementation of the arithmetic passed the same tests. The analytic argument in Appendix~\ref{sec:verythin} covers $0<a/q\le2^{-60}$, overlapping the calculation down to $2^{-68}$.')
    # W8.5
    change('app_status.tex',44,'Computer-assisted by C5',r'\\',
           'C5 near the curve. Arb intervals and an analytic endpoint globally, with an MPFR cross-check and exact tiling audits.')
    # W8.6
    change('guide.tex',27,'W8 proves',r'\\',
           r'W8 proves \eqref{eq:spin} throughout the informative region. The spin ratio is $v=y/x$. The charts use $q/a$ and $a/q$.')
    # W8.7
    change('app_status.tex',9,'Three finite statements',None,
           r'The Lean checks with Mathlib include \texttt{Threshold.fiber} for S3 and \texttt{Threshold.factor}, \texttt{Threshold.endRow} for the W8 reference polynomial. The additional file \texttt{W3.lean} checks the signed-vertex coverage criterion, the corner base value, the reference sign with a log comparison conditional on the perturbation bounds, and the final small-ratio inequality under its numerical hypotheses. The optical reduction, hand estimates of the perturbations, actual vertex sums and interval implementation remain outside the formal proofs.')
    print(dest)

if __name__=='__main__':
    main()
